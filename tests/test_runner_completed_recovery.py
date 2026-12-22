"""Runner publication transitions with a local synthetic publisher and attempt."""

import json
import sys
from contextlib import contextmanager
from copy import deepcopy

import nbformat
import pytest

from test_notebook_701_execution import fixture_factory
from test_notebook_702_703_execution import execute, prepare

from pancancer_epigenetics import execution_runner as execution
from pancancer_epigenetics import phase7_publication as publication
from pancancer_epigenetics import runner_operator, runner_publication, runner_recovery

TRANSFER_CELLS = (0, 2, 3, 4, 6, 7)


def make_project(root, monkeypatch, number, *, review=False, legacy_ids=None):
    root = root.resolve()
    (root / "config").mkdir()
    (root / publication.OUTPUT_DIR).mkdir(parents=True)
    (root / "work").mkdir()
    (root / "work/contract.md").write_text("approved", encoding="utf-8")
    module = root / "src/pancancer_epigenetics/synthetic_runner_input.py"
    module.parent.mkdir(parents=True)
    module.write_text("VALUE = 1\n", encoding="utf-8")
    raw_path = root / "config/raw_data_registry.json"
    resources = {}
    for name in ("used.txt", "unrelated.txt"):
        path = root / "work" / name
        path.write_text(name, encoding="utf-8")
        resources[name] = {
            "role": name,
            "size_bytes": path.stat().st_size,
            "sha256": execution.calculate_sha256(path),
        }
    execution.write_json(
        raw_path,
        {
            "synthetic": {
                "provenance_mode": "file_managed",
                "canonical_dir": "work",
                "status": "supporting",
                "files": resources,
            }
        },
    )
    registry_path = root / "config/artifact_registry.json"
    output = f"{publication.OUTPUT_DIR}/{number}.json"
    notebooks = {
        n: f"notebooks/phase_synthetic/{n}_work.ipynb" for n in ("100", "101", number)
    }
    entries = {}
    for key, n, path in (
        ("original", "100", "work/original.json"),
        ("added", "101", "work/added.json"),
        ("unrelated", "101", "work/unrelated.json"),
        ("product", number, output),
    ):
        file = root / path
        execution.write_json(file, {"historical": key})
        inputs = publication.references("original") if key == "product" else []
        entries[key] = {
            "phase": 7 if key == "product" else 1,
            "status": "frozen",
            "artifact_role": "metadata",
            "shape": None,
            "path": path,
            "producer": {"type": "notebook", "path": notebooks[n]},
            "inputs": inputs,
            "size_bytes": file.stat().st_size,
            "sha256": execution.calculate_sha256(file),
        }
        source = root / notebooks[n]
        source.parent.mkdir(parents=True, exist_ok=True)
        cells = [
            nbformat.v4.new_code_cell("pass") for _ in range(77 if n == "701" else 1)
        ]
        if n == "701":
            cells[29].source = (
                "pass\nexecution.require(\n    RUN_OBSERVED_CONNECTIVITY is True, 'disabled'\n)"
            )
        if n == number:
            cells[0].source = "import pancancer_epigenetics.synthetic_runner_input"
        if n == number and legacy_ids is not None:
            cells.extend(
                [
                    nbformat.v4.new_markdown_cell("Markdown\nwith two lines."),
                    nbformat.v4.new_code_cell("print('café')"),
                    nbformat.v4.new_markdown_cell("Another note"),
                    nbformat.v4.new_code_cell("print('last')"),
                    nbformat.v4.new_raw_cell("Raw content"),
                ]
            )
            for index, cell in enumerate(cells):
                cell.metadata["preserve"] = index
                cell.id = f"original-{index}"
            cells[1].source = ["Markdown\n", "with two lines."]
            doc = nbformat.v4.new_notebook(
                cells=cells,
                metadata={
                    "signature": "fixture provenance",
                    "custom": {"tags": ["keep"]},
                },
            )
            if legacy_ids:
                for cell in doc.cells[1:]:
                    del cell["id"]
            # Keep the original legacy bytes, bypassing nbformat's ID repair.
            execution.write_json(source, doc)
        else:
            nbformat.write(nbformat.v4.new_notebook(cells=cells), source)
    execution.write_json(registry_path, {"schema_version": 1, "artifacts": entries})
    plan = {
        "sequence": [100, 101, int(number)],
        "reviews": [int(number)] if review else [],
        "notebooks": {
            number: {
                "operator": number in {"700", "701"},
                "gates": ["execution", "publication"],
                "instructions": "Capture closure.",
                "phase7_recovery": True,
                "code": ["work/contract.md"],
            }
        },
    }
    if legacy_ids is not None:
        plan["notebooks"][number]["overrides"] = {"1": "pass", "4": "pass"}
    execution.write_json(root / "config/definitive_execution.json", plan)
    runner = execution.Runner(
        root, plan, root / "data/interim/definitive_runs", "synthetic"
    )
    runner.open(start=True)
    artifacts, raw = runner.registries()
    graph = runner.graph(artifacts)
    for n in ("100", "101"):
        row = runner.state["notebooks"][n]
        _, prepared = runner.prepare(n, graph, artifacts, raw)
        attempt = runner.start_attempt(n, row, prepared)
        result = runner.outputs(n, graph, attempt)
        runner.finish_attempt(attempt, "VALIDATED")
        kernel = runner.kernel_settings(n)
        attempt.update(accepted=prepared, result=result, kernel=kernel)
        execution.write_json(
            runner.directory / attempt["closure"],
            {
                "attempt": attempt["id"],
                "number": n,
                "outputs": result,
                "kernel": kernel,
            },
        )
        row.update(state="VALIDATED", result=result)
    row = runner.state["notebooks"][number]
    doc, prepared = runner.prepare_next(number)
    if number != "701":
        for gate in plan["notebooks"][number]["gates"]:
            runner.state["approvals"][f"{number}:{gate}"] = {
                "signature": execution.digest(prepared),
                "at": execution.now(),
                "by": "owner",
                "note": f"Approve {gate}",
            }
    attempt = runner.start_attempt(number, row, prepared)
    issued = runner.notebook_for_attempt(number, doc, attempt)
    for index, cell in enumerate(issued.cells, 1):
        if cell.cell_type == "code":
            cell.execution_count = index
    if legacy_ids is not None:
        ordinary = [issued.cells[index] for index in TRANSFER_CELLS]
        collision = execution.digest(
            [
                [notebooks[number], 2, "code", ordinary[2].source],
                0,
            ]
        )[:32]
        for cell, cell_id in zip(
            ordinary,
            (
                "changed-original",
                "executed-markdown",
                "original-0",
                None,
                "executed-markdown",
                collision,
            ),
            strict=True,
        ):
            if cell_id is None:
                cell.pop("id", None)
            else:
                cell.id = cell_id
            if cell.cell_type == "code":
                cell.outputs = [
                    nbformat.v4.new_output(
                        output_type="stream",
                        name="stdout",
                        text=f"Output {cell.execution_count} café\n",
                    )
                ]
        execution.write_json(runner.directory / attempt["notebook"], issued)
    else:
        nbformat.write(issued, runner.directory / attempt["notebook"])
    row.update(state="RUNNING")
    if number in {"700", "701"}:
        row.update(state="AWAITING_OPERATOR", working_copy=attempt["notebook"])
    runner.save()

    args = (runner.directory, root, number, attempt["id"])
    controls = runner_operator.CONTROLS_701
    if number == "701":
        for name in runner_operator.controls(number):
            monkeypatch.delenv(name, raising=False)
        observed = {"observed_sha256": "a" * 64}
        randomized = {"closure_sha256": "b" * 64}
        directory = (
            root / publication.OUTPUT_DIR / ".701-state/spec/calibration/current"
        )
        directory.mkdir(parents=True)
        calibration = {"run": "current"}
        for filename, field in (
            ("envelope.json", "envelope_sha256"),
            ("report.json", "report_sha256"),
        ):
            path = directory / filename
            path.write_bytes(b"{}")
            calibration[field] = execution.calculate_sha256(path)
        native = (calibration, observed, randomized, None)
        for stage, evidence in zip(runner_operator.STAGES[number], native):
            runner.operator_pending(number, row, attempt)
            runner.approve(f"{number}:{stage}", "owner", f"Approve {stage}")
            monkeypatch.setenv(controls[stage], "1")
            session = "calibration" if stage == "calibration" else "observed"
            execution.operator_boundary(
                *args,
                stage,
                session,
                evidence,
                directory if stage == "calibration" else None,
            )
            if stage == "calibration":
                monkeypatch.delenv(controls[stage])
                monkeypatch.setenv(runner_operator.CALIBRATION_ID, "current")
        kernel = {"session": "observed", "kernel_evidence": {**observed, **randomized}}
    else:
        kernel = {}
    legacy = {"product": publication.references("original")}
    approved = {"product": publication.references("original", "added")}
    if number in {"700", "701"}:
        approved["product"].append(
            {"type": "raw_registry", "ref": "/synthetic/files/used.txt"}
        )
    if number == "702":
        approved = legacy
    locations = {"product": (notebooks[number], output)}

    def native_evidence(runner, number, attempt, entries, kernel):
        if execution.read_json(root / output) != {"complete": True}:
            raise ValueError("Incompatible native evidence.")
        return locations, legacy, approved

    monkeypatch.setattr(runner_publication, "declarations", native_evidence)
    transaction = publication.Publication(
        root, int(number), registry_path, raw_path, locations
    )
    with transaction.stage():
        staged = transaction.staged["product"]
        execution.write_json(staged, {"complete": True})
        transaction.commit(
            {
                "product": {
                    **entries["product"],
                    "inputs": approved["product"],
                    "size_bytes": staged.stat().st_size,
                    "sha256": execution.calculate_sha256(staged),
                }
            },
            lambda: None,
        )
    return runner, row, attempt, args, kernel


@pytest.mark.parametrize("number", ["700", "701", "702", "703"])
def test_publication_and_closure(tmp_path, monkeypatch, number):
    runner, row, attempt, args, kernel = make_project(tmp_path, monkeypatch, number)
    if row["state"] == "AWAITING_OPERATOR":
        # Publication is visible, but the kernel has yet to run the closure cell.
        runner.run()
        assert row["state"] == "AWAITING_OPERATOR"
    execution.capture_closure(*args, **kernel)
    receipt = runner.directory / attempt["closure"]
    original = receipt.read_bytes()
    execution.capture_closure(*args, **kernel)
    assert receipt.read_bytes() == original
    if row["state"] == "AWAITING_OPERATOR":
        runner.run()
    else:
        doc = execution.read_notebook(runner.root / row["path"])
        runner.accept(number, row, doc, attempt)
    assert row["state"] == "VALIDATED"
    assert ("101" in attempt["accepted"]["inputs"]["dependencies"]) == (number != "702")
    assert ("work/used.txt" in attempt["accepted"]["inputs"]["fixed"]) == (
        number in {"700", "701"}
    )
    if number == "701":
        assert set(runner.state["approvals"]) == {
            f"701:{stage}" for stage in runner_operator.STAGES["701"]
        }


def test_busy_publication_lock_preserves_operator_attempt(tmp_path, monkeypatch):
    runner, row, _, _, _ = make_project(tmp_path, monkeypatch, "700")
    state = runner.record.read_bytes()

    @contextmanager
    def busy(_path):
        raise PermissionError("publication lock is busy")
        yield

    monkeypatch.setattr(execution, "_lock_artifact_registry", busy)
    with pytest.raises(PermissionError, match="publication lock"):
        runner.invalidate_operator_attempt()
    assert row["state"] == "AWAITING_OPERATOR"
    assert runner.record.read_bytes() == state


def test_native_phase7_publication_adapters(fixture_factory):
    from pancancer_epigenetics import phase7_connectivity as connectivity
    from pancancer_epigenetics import phase7_downstream as downstream
    from pancancer_epigenetics import phase7_execution as signatures

    fixture, native_701 = prepare(fixture_factory, ("Z", "A"))
    execute(702, fixture, publish=True)
    execute(703, fixture, publish=True)
    runner = execution.Runner(
        fixture.root,
        {"sequence": [700, 701, 702, 703], "reviews": []},
        fixture.root / "runs",
        "synthetic",
    )
    kernel = dict(python="synthetic", versions={}, environment={}, runtime={}, controls={})
    attempt = {
        "id": "n701-native-adapter-fixture",
        "prepared": {"settings": {**kernel, "authorization": {}}},
    }
    metadata = native_701["analysis_metadata"]
    stage_evidence = {
        "calibration": metadata["outcome_blind_calibration"],
        "observed": {"observed_sha256": metadata["observed_identity"]},
        "randomization": {
            "closure_sha256": connectivity.identity(
                "runner-validated-closure", metadata
            )
        },
    }
    for stage, native in stage_evidence.items():
        path = runner_operator.receipt_path(runner, attempt, stage)
        path.parent.mkdir(parents=True, exist_ok=True)
        execution.write_json(
            path,
            {"attempt": attempt["id"], "stage": stage, "native": native, "files": {}, "kernel": kernel},
        )
    artifacts, _ = runner.registries()
    for number, locations in (
        ("700", signatures.OUTPUT_LOCATIONS),
        ("701", connectivity.OUTPUT_LOCATIONS),
        ("703", downstream.OUTPUT_LOCATIONS[703]),
    ):
        actual, _, approved = runner_publication.declarations(
            runner, number, attempt, artifacts, {"native_evidence": {}}
        )
        assert actual == locations
        assert approved == {key: artifacts[key]["inputs"] for key in locations}


@pytest.mark.parametrize(
    "change",
    [
        "source",
        "contract",
        "module",
        "runtime",
        "registered",
        "removed",
        "added",
        "raw",
        "declaration",
        "native",
        "foreign",
        "receipt",
        "output",
        "authorization",
        "signature",
        "pending",
        "staged",
    ],
)
def test_reject_invalid_publication(tmp_path, monkeypatch, change):
    number = "701" if change == "staged" else "700"
    runner, row, attempt, args, kernel = make_project(tmp_path, monkeypatch, number)
    execution.capture_closure(*args, **kernel)
    registry = execution.read_json(runner.artifacts)
    entries = registry["artifacts"]
    closure = runner.directory / attempt["closure"]
    if change == "source":
        doc = execution.read_notebook(runner.root / row["path"])
        doc.cells[0].source = "raise AssertionError"
        nbformat.write(doc, runner.root / row["path"])
    elif change == "contract":
        (runner.root / "work/contract.md").write_bytes(b"changed")
    elif change == "module":
        (
            runner.root / "src/pancancer_epigenetics/synthetic_runner_input.py"
        ).write_bytes(b"VALUE = 2\n")
    elif change == "runtime":
        monkeypatch.setenv("OMP_NUM_THREADS", "255")
    elif change == "registered":
        (runner.root / entries["original"]["path"]).write_bytes(b"changed")
    elif change in {"removed", "added", "raw", "declaration"}:
        entries["product"]["inputs"] = {
            "removed": publication.references("added"),
            "added": [
                *entries["product"]["inputs"],
                *publication.references("unrelated"),
            ],
            "raw": [
                *entries["product"]["inputs"],
                {"type": "raw_registry", "ref": "/synthetic/files/unrelated.txt"},
            ],
            "declaration": [
                *publication.references("original", "added"),
                *publication.references("product"),
            ],
        }[change]
        execution.write_json(runner.artifacts, registry)
    elif change == "native":

        def invalid(*_):
            raise ValueError("Incompatible native evidence.")

        monkeypatch.setattr(runner_publication, "declarations", invalid)
    elif change in {"foreign", "receipt"}:
        captured = execution.read_json(closure)
        captured["attempt" if change == "foreign" else "prepared_sha256"] = "foreign"
        execution.write_json(closure, captured)
    elif change == "output":
        (runner.root / entries["product"]["path"]).write_bytes(b"changed")
    elif change == "authorization":
        del runner.state["approvals"]["700:publication"]
    elif change == "signature":
        runner.state["approvals"]["700:execution"]["signature"] = "0" * 64
    elif change == "pending":
        publication.recovery_path(runner.root, 700).mkdir()
    else:
        del runner.state["approvals"]["701:randomization"]
    with pytest.raises((OSError, ValueError, KeyError, RuntimeError)):
        runner.accept(
            number, row, execution.read_notebook(runner.root / row["path"]), attempt
        )
    assert row["state"] == "AWAITING_OPERATOR"


def stale_attempt(tmp_path, monkeypatch, *, legacy_ids=None):
    runner, row, attempt, args, kernel = make_project(
        tmp_path, monkeypatch, "700", review=True, legacy_ids=legacy_ids
    )
    execution.capture_closure(*args, **kernel)
    reason = "Operator code, settings, or inputs changed."
    runner.finish_attempt(attempt, "STALE", reason)
    runner.invalidate("700", row, reason + " Stop the old kernel before resuming.")
    row.pop("working_copy")
    runner.save()
    return runner, attempt["id"]


def fresh_runner(runner):
    return execution.Runner(
        runner.root, runner.plan, runner.directory.parent, runner.directory.name
    )


@pytest.mark.parametrize(
    "legacy_ids", [True, False], ids=["missing-ids", "complete-ids"]
)
def test_recovery_transfer_is_deterministic(tmp_path, monkeypatch, legacy_ids):
    runner, attempt = stale_attempt(tmp_path, monkeypatch, legacy_ids=legacy_ids)
    destination = runner.root / runner.paths["700"]
    before = destination.read_bytes()
    original = json.loads(before)
    assert (original["nbformat"], original["nbformat_minor"]) == (4, 5)
    assert sum("id" not in cell for cell in original["cells"]) == (
        5 if legacy_ids else 0
    )
    executed_path = runner.directory / attempt / "executed.ipynb"
    executed = execution.read_json(executed_path)
    executed_before = executed_path.read_bytes()
    state = runner.record.read_bytes()

    first = runner_recovery.command(runner, "700", attempt)
    assert runner_recovery.command(runner, "700", attempt) == first
    assert runner_recovery.command(fresh_runner(runner), "700", attempt) == first
    assert destination.read_bytes() == before
    assert runner.record.read_bytes() == state

    def reexecution(*args, **kwargs):
        pytest.fail("Recovery tried to execute a notebook.")

    monkeypatch.setattr(execution.NotebookClient, "execute", reexecution)
    audit = runner_recovery.command(
        fresh_runner(runner),
        "700",
        attempt,
        authorization={
            "by": "owner",
            "note": "Reviewed transfer",
            "digest": first["digest"],
        },
    )
    assert audit["evidence_digest"] == first["digest"]
    assert (
        execution.calculate_sha256(destination)
        == audit["basis"]["destination_after_sha256"]
        == first["basis"]["destination_after_sha256"]
    )
    assert executed_path.read_bytes() == executed_before

    saved = execution.read_json(destination)
    assert saved["metadata"] == original["metadata"]
    assert len(saved["cells"]) == len(original["cells"])
    ids = [cell["id"] for cell in saved["cells"]]
    assert len(set(ids)) == len(ids)
    if legacy_ids:
        seed = [runner.paths["700"], 2, "code", original["cells"][2]["source"]]
        assert ids[1] == "executed-markdown"
        assert ids[5] == execution.digest([seed, 0])[:32]
        assert ids[2] == execution.digest([seed, 1])[:32]
    for index, (old, new) in enumerate(
        zip(original["cells"], saved["cells"], strict=True)
    ):
        if "id" in old:
            assert new["id"] == old["id"]
        for key in ("source", "cell_type", "metadata"):
            assert new[key] == old[key]
        if old["cell_type"] == "code":
            output = executed["cells"][TRANSFER_CELLS[index]]
            assert new["outputs"] == output["outputs"]
            assert new["execution_count"] == output["execution_count"]


def test_implementation_change_requires_new_review(tmp_path, monkeypatch):
    runner, attempt = stale_attempt(tmp_path, monkeypatch, legacy_ids=True)
    module = tmp_path / "reviewed_runner_publication.py"
    module.write_text("# reviewed implementation\n", encoding="utf-8")
    monkeypatch.setattr(runner_publication, "__file__", str(module))
    original = runner_recovery.command(runner, "700", attempt)
    state = runner.record.read_bytes()
    destination = runner.root / runner.paths["700"]
    notebook = destination.read_bytes()
    module.write_bytes(module.read_bytes() + b"# implementation changed\n")
    current = runner_recovery.command(fresh_runner(runner), "700", attempt)
    assert current["basis"]["implementation"] != original["basis"]["implementation"]
    assert (
        current["basis"]["destination_after_sha256"]
        == original["basis"]["destination_after_sha256"]
    )
    assert current["basis"]["acceptance"] == original["basis"]["acceptance"]
    assert current["digest"] != original["digest"]
    with pytest.raises(ValueError, match="differs from the authorized digest"):
        runner_recovery.command(
            fresh_runner(runner),
            "700",
            attempt,
            authorization={
                "by": "owner",
                "note": "Reviewed transfer",
                "digest": original["digest"],
            },
        )
    assert runner.record.read_bytes() == state
    assert destination.read_bytes() == notebook
    assert not (runner.directory / runner_recovery.JOURNAL).exists()


def test_recovery_preserves_attempt_and_review(tmp_path, monkeypatch):
    runner, attempt = stale_attempt(tmp_path, monkeypatch)
    prior = deepcopy(runner.state)
    files = {path: path.read_bytes() for path in (runner.directory / attempt).iterdir()}
    state = runner.record.read_bytes()
    inspection = runner_recovery.command(runner, "700", attempt)
    assert runner.record.read_bytes() == state
    assert not (runner.directory / runner_recovery.JOURNAL).exists()
    with pytest.raises(ValueError, match="requires an approver"):
        runner_recovery.command(
            runner,
            "700",
            attempt,
            authorization={
                "by": "",
                "note": "",
                "digest": inspection["digest"],
            },
        )
    approval = {
        "by": "owner",
        "note": "Reviewed exact evidence",
        "digest": inspection["digest"],
    }
    audit = runner_recovery.command(runner, "700", attempt, authorization=approval)
    row = runner.state["notebooks"]["700"]
    assert row["state"] == "AWAITING_REVIEW"
    assert row["gate"]["id"] == "700:review"
    original = prior["notebooks"]["700"]["attempts"][-1]
    assert audit["prior_attempt"] == original
    for key in (
        "id",
        "started",
        "ended",
        "duration_seconds",
        "prepared",
        "notebook",
        "closure",
    ):
        assert row["attempts"][-1][key] == original[key]
    assert runner.state["approval_history"] == prior["approval_history"]
    assert runner.state["approvals"] == prior["approvals"]
    assert runner.state["notebooks"]["100"] == prior["notebooks"]["100"]
    assert all(path.read_bytes() == content for path, content in files.items())
    assert execution.digest(audit["basis"]) == audit["evidence_digest"]
    assert (
        runner_recovery.command(runner, "700", attempt, authorization=approval) == audit
    )
    assert len(runner.state["recovery_history"]) == 1


def test_cli_requires_reviewed_digest_and_explicit_authorization(
    tmp_path, monkeypatch, capsys
):
    runner, attempt = stale_attempt(tmp_path, monkeypatch)
    monkeypatch.setattr(execution.Paths, "root", runner.root)
    monkeypatch.setattr(sys, "prefix", str(runner.root / ".venv"))
    selection = ["--run", "synthetic", "--notebook", "700", "--attempt", attempt]
    before = runner.record.read_bytes()
    assert execution.main(["inspect-recovery", *selection]) == 0
    evidence = json.loads(capsys.readouterr().out)
    assert runner.record.read_bytes() == before
    with pytest.raises(SystemExit) as missing:
        execution.main(["recover", *selection])
    assert missing.value.code == 2
    capsys.readouterr()
    authorization = ["--by", "approver", "--note", "Reviewed exact recovery evidence"]
    assert (
        execution.main(
            ["recover", *selection, *authorization, "--evidence-sha256", "0" * 64]
        )
        == 1
    )
    assert runner.record.read_bytes() == before
    assert (
        execution.main(
            [
                "recover",
                *selection,
                *authorization,
                "--evidence-sha256",
                evidence["digest"],
            ]
        )
        == 0
    )
    assert json.loads(capsys.readouterr().out)["resulting_state"] == "AWAITING_REVIEW"


@pytest.mark.parametrize("change", ["changed", "superseded", "missing"])
def test_recovery_refuses_changed_or_superseded_evidence(tmp_path, monkeypatch, change):
    runner, attempt = stale_attempt(tmp_path, monkeypatch)
    inspection = runner_recovery.command(runner, "700", attempt)
    approval = {
        "by": "owner",
        "note": "Reviewed exact evidence",
        "digest": inspection["digest"],
    }
    closure = runner.directory / attempt / "closure.json"
    if change == "changed":
        closure.write_bytes(closure.read_bytes() + b"\n")
    elif change == "superseded":
        row = runner.state["notebooks"]["700"]
        runner.start_attempt("700", row, row["attempts"][-1]["prepared"])
        runner.save()
    else:
        closure.unlink()
    state = runner.record.read_bytes()
    with pytest.raises((ValueError, FileNotFoundError)):
        runner_recovery.command(runner, "700", attempt, authorization=approval)
    assert runner.record.read_bytes() == state
    assert not (runner.directory / runner_recovery.JOURNAL).exists()


@pytest.mark.parametrize("interrupt", ["transfer", "save", "cleanup"])
@pytest.mark.parametrize(
    "legacy_ids", [True, False], ids=["missing-ids", "complete-ids"]
)
def test_interrupted_recovery_retries_exact_transaction(
    tmp_path, monkeypatch, interrupt, legacy_ids
):
    runner, attempt = stale_attempt(tmp_path, monkeypatch, legacy_ids=legacy_ids)
    review = runner_recovery.command(runner, "700", attempt)
    approval = {
        "by": "owner",
        "note": "Reviewed exact evidence",
        "digest": review["digest"],
    }
    journal = runner.directory / runner_recovery.JOURNAL

    def stop(*_args, **_kwargs):
        raise InterruptedError("simulated stop")

    with monkeypatch.context() as fault:
        if interrupt == "transfer":
            write = execution.atomic_write
            fault.setattr(
                execution,
                "atomic_write",
                lambda path, content: (
                    stop() if path.suffix == ".ipynb" else write(path, content)
                ),
            )
        elif interrupt == "save":
            fault.setattr(runner, "save", stop)
        else:
            unlink = type(journal).unlink
            fault.setattr(
                type(journal),
                "unlink",
                lambda path, *args, **kwargs: (
                    stop() if path == journal else unlink(path, *args, **kwargs)
                ),
            )
        with pytest.raises(InterruptedError):
            runner_recovery.command(runner, "700", attempt, authorization=approval)
    assert journal.is_file()
    assert execution.read_json(journal)["basis"] == review["basis"]
    runner = fresh_runner(runner)
    recovered = runner_recovery.command(runner, "700", attempt, authorization=approval)
    assert recovered["evidence_digest"] == review["digest"]
    assert (
        execution.calculate_sha256(runner.root / runner.paths["700"])
        == review["basis"]["destination_after_sha256"]
    )
    assert len(runner.state["recovery_history"]) == 1
    assert not journal.exists()
