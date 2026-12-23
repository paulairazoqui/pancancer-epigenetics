"""Synthetic execution and interruption through the definitive runner."""

import json
import os
import sys
from contextlib import contextmanager
from pathlib import Path

import nbformat
import pytest

from pancancer_epigenetics import execution_runner as execution
from pancancer_epigenetics import notebook_800_execution as notebook_800
from pancancer_epigenetics import runner_operator
from pancancer_epigenetics.utils.paths import Paths


def publish(notebook, output, content):
    return f"""
from pathlib import Path
from pancancer_epigenetics.utils.artifact_registry import refresh_notebook_artifacts
path = Path({str(output)!r})
path.write_text({content!r}, encoding='utf-8')
count = refresh_notebook_artifacts(
    {notebook!r}, {{path: None}}, root=path.parent.parent,
    registry_path=path.parent.parent / 'config/artifact_registry.json',
)
"""


def write_notebook(path, code):
    path.parent.mkdir(parents=True, exist_ok=True)
    doc = nbformat.v4.new_notebook(cells=[nbformat.v4.new_code_cell(code)])
    nbformat.write(doc, path)


@pytest.fixture
def project(tmp_path):
    root = tmp_path.resolve()
    (root / "config").mkdir()
    (root / "work").mkdir()
    execution.write_json(root / "config/raw_data_registry.json", {})
    producer = "notebooks/phase1_synthetic/100_first.ipynb"
    consumer = "notebooks/phase1_synthetic/101_second.ipynb"
    first, second = root / "work/first.txt", root / "work/second.txt"
    first.write_text("historic", encoding="utf-8")
    execution.write_json(
        root / "config/artifact_registry.json",
        {
            "schema_version": 1,
            "artifacts": {
                "first": {
                    "phase": 1,
                    "artifact_role": "handoff",
                    "status": "frozen",
                    "path": "work/first.txt",
                    "size_bytes": 8,
                    "sha256": "0" * 64,
                    "shape": None,
                    "producer": {"type": "notebook", "path": producer},
                    "inputs": [],
                },
                "second": {
                    "phase": 1,
                    "artifact_role": "handoff",
                    "status": "frozen",
                    "path": "work/second.txt",
                    "size_bytes": 0,
                    "sha256": "0" * 64,
                    "shape": None,
                    "producer": {"type": "notebook", "path": consumer},
                    "inputs": [{"type": "artifact", "artifact_id": "first"}],
                },
            },
        },
    )
    write_notebook(
        root / producer, "isolated_variable = 1\n" + publish(producer, first, "fresh")
    )
    write_notebook(
        root / consumer,
        f"from pathlib import Path\nassert 'isolated_variable' not in globals()\n"
        f"assert Path({str(first)!r}).read_text() == 'fresh'\n"
        + publish(consumer, second, "dependent"),
    )
    write_notebook(
        root / "notebooks/phase1_synthetic/102_independent.ipynb", "assert True"
    )
    return root, {
        "sequence": [100, 101, 102],
        "reviews": [],
        "notebooks": {
            "100": {"registered_count": 1, "closure": "count == 1"},
            "101": {"registered_count": 1, "closure": "count == 1"},
        },
    }


def run_project(project):
    root, plan = project
    runner = execution.Runner(root, plan, root / "runs", "synthetic")
    runner.open(start=True)
    return runner


def states(runner):
    return [row["state"] for row in runner.state["notebooks"].values()]


def execute_cells(doc):
    namespace = {}
    for index, cell in enumerate(doc.cells, 1):
        if cell.cell_type == "code":
            exec(compile(cell.source, "synthetic notebook", "exec"), namespace)
            cell.execution_count = index


@pytest.fixture
def local_executor(monkeypatch):
    def execute(client, **_):
        execute_cells(client.nb)

    monkeypatch.setattr(execution.NotebookClient, "execute", execute)


def pending_rebuilds(project):
    root, plan = project
    plan["notebooks"]["101"]["gates"] = ["rebuild"]
    plan["notebooks"]["102"] = {"gates": ["rebuild"], "depends": [101]}
    execution.write_json(root / "config/definitive_execution.json", plan)
    runner = run_project(project)
    runner.run()
    return runner


def test_interactive_rehashes_across_gates_and_preserves_accepted_identity(
    project, local_executor, monkeypatch
):
    initial = pending_rebuilds(project)
    accepted = initial.state["notebooks"]["100"]
    runner = execution.Runner(
        initial.root, initial.plan, initial.directory.parent, "synthetic"
    )
    runner.open()
    count_hashes = {}
    hash_file = execution.calculate_sha256

    def count(path):
        count_hashes[path] = count_hashes.get(path, 0) + 1
        return hash_file(path)

    monkeypatch.setattr(execution, "calculate_sha256", count)
    gates = []

    def approve(gate, prepared):
        gates.append(gate)
        assert prepared["inputs"]["dependencies"]
        assert count_hashes[runner.root / "work/first.txt"] >= len(gates)
        return "owner", f"Reviewed dependency receipts for {gate['id']}"

    runner.run(approval_prompt=approve)
    assert states(runner) == ["VALIDATED"] * 3
    assert runner.state["notebooks"]["100"] == accepted
    assert [gate["id"] for gate in gates] == ["101:rebuild", "102:rebuild"]
    for gate in gates:
        assert runner.state["approvals"][gate["id"]]["signature"] == gate["signature"]
    assert count_hashes[runner.root / "work/first.txt"] > 2


@pytest.mark.parametrize(
    "changes", ["pending_input", "pending_code", "producer_code", "published"]
)
def test_interactive_reauthenticates_after_the_prompt(project, local_executor, changes):
    root, plan = project
    helper = root / "src/pancancer_epigenetics/helper.py"
    helper.parent.mkdir(parents=True)
    helper.write_text("from pancancer_epigenetics.constants import VALUE\n", encoding="utf-8")
    constants = helper.with_name("constants.py")
    constants.write_text("VALUE = 1\n", encoding="utf-8")
    extra = root / "work/fixed.txt"
    extra.write_text("initial", encoding="utf-8")
    plan["notebooks"]["101"]["inputs"] = ["work/fixed.txt"]
    owner = "100" if changes == "producer_code" else "101"
    path = next(root.glob(f"notebooks/phase*/{owner}_*.ipynb"))
    doc = execution.read_notebook(path)
    # Record the local import without requiring the synthetic package on sys.path.
    doc.cells[0].source += "\nif False:\n    from pancancer_epigenetics.helper import VALUE"
    nbformat.write(doc, path)
    runner = pending_rebuilds(project)

    def approve(_gate, _prepared):
        changed = {
            "pending_input": extra,
            "pending_code": constants,
            "producer_code": constants,
            "published": root / "work/first.txt",
        }[changes]
        changed.write_text("VALUE = 22\n", encoding="utf-8")
        return "owner", "Reviewed the displayed evidence"

    if changes in {"pending_input", "pending_code"}:
        with pytest.raises(execution.InteractiveGateChanged, match="101:rebuild changed"):
            runner.run(approval_prompt=approve)
    else:
        runner.run(approval_prompt=approve)
        assert runner.state["notebooks"]["100"]["state"] == "STALE"
    saved = execution.read_json(runner.record)
    assert "101:rebuild" not in saved["approvals"]
    assert saved["notebooks"]["101"]["attempts"] == []


@pytest.mark.parametrize("changed", ["configuration", "state", "recovery"])
def test_interactive_checks_run_records_and_recovery(project, local_executor, changed):
    root, plan = project
    plan["notebooks"]["101"]["recovery"] = ["work/recovery.json"]
    runner = pending_rebuilds(project)

    def approve(_gate, _prepared):
        if changed == "configuration":
            execution.write_json(root / "config/definitive_execution.json", {})
        elif changed == "state":
            external = execution.read_json(runner.record)
            external["notebooks"]["101"]["blocker"] = "External state change"
            execution.write_json(runner.record, external)
        else:
            execution.write_json(root / "work/recovery.json", {})
        return "owner", "Reviewed the displayed evidence"

    if changed == "recovery":
        runner.run(approval_prompt=approve)
        assert "recovery is pending" in runner.state["notebooks"]["101"]["blocker"]
    else:
        with pytest.raises(execution.InteractiveGateChanged, match="state, configuration"):
            runner.run(approval_prompt=approve)
    saved = execution.read_json(runner.record)
    if changed == "state":
        assert saved["notebooks"]["101"]["blocker"] == "External state change"
    assert "101:rebuild" not in saved["approvals"]
    assert saved["notebooks"]["101"]["attempts"] == []


@pytest.mark.parametrize("boundary", ["review", "operator", "non-rebuild"])
def test_interactive_stops_at_other_boundaries(project, local_executor, boundary):
    _, plan = project
    if boundary == "review":
        plan["reviews"] = [101]
    elif boundary == "operator":
        plan["notebooks"]["101"].update(operator=True, instructions="Run supervised.")
    else:
        plan["notebooks"]["101"]["gates"] = ["publication"]
    plan["notebooks"]["100"]["gates"] = ["rebuild"]
    execution.write_json(project[0] / "config/definitive_execution.json", plan)
    runner = run_project(project)

    def approve(gate, _prepared):
        assert gate["id"] == "100:rebuild"
        return "owner", "Reviewed the fixture inputs"

    runner.run(approval_prompt=approve)
    expected = "AWAITING_OPERATOR" if boundary == "operator" else "AWAITING_REVIEW"
    assert states(runner) == ["VALIDATED", expected, "PENDING"]
    if boundary == "operator":
        assert runner.state["notebooks"]["101"]["working_copy"]
        assert not (runner.root / "work/second.txt").exists()


@pytest.mark.parametrize("response", ["", "wrong gate", EOFError, KeyboardInterrupt])
def test_interactive_prompt_exit_keeps_gate(project, local_executor, monkeypatch, response):
    runner = pending_rebuilds(project)
    original = runner.record.read_bytes()

    def enter():
        if isinstance(response, type):
            raise response
        return response

    monkeypatch.setattr("builtins.input", enter)
    runner.run(approval_prompt=execution.prompt_rebuild)
    assert runner.record.read_bytes() == original
    reopened = execution.Runner(
        runner.root, runner.plan, runner.directory.parent, "synthetic"
    )
    reopened.open()
    assert reopened.state["notebooks"]["101"]["gate"]["id"] == "101:rebuild"
    reopened.approve("101:rebuild", "owner", "Reviewed on resumption")
    reopened.run()
    assert states(reopened) == ["VALIDATED", "VALIDATED", "AWAITING_REVIEW"]


def test_closure_time_utc_boundaries(monkeypatch):
    start = "2026-12-23T11:48:13.621943+00:00"
    end = "2026-12-23T11:48:13.653185+00:00"
    monkeypatch.setattr(execution, "now", lambda: start)
    execution._verify_closure_time(start, start)
    monkeypatch.setattr(execution, "now", lambda: end)
    execution._verify_closure_time(start, end)
    for at in ("2026-12-23T11:48:13.621942+00:00", "2026-12-23T11:48:13.653186+00:00"):
        with pytest.raises(ValueError, match="outside the attempt"):
            execution._verify_closure_time(start, at)
    with pytest.raises(ValueError, match="timezone-aware"):
        execution._verify_closure_time(start, "2026-12-23T11:48:13.621943")


def test_interactive_and_legacy_cli_json_and_lock(project, local_executor, monkeypatch, capsys):
    root, plan = project
    plan["notebooks"]["101"]["gates"] = ["rebuild"]
    execution.write_json(root / "config/definitive_execution.json", plan)
    monkeypatch.setattr(execution.Paths, "root", root)
    monkeypatch.setattr(sys, "prefix", str(root / ".venv"))
    locked = False

    @contextmanager
    def lock(path):
        nonlocal locked
        if path == root / "config/artifact_registry.json":
            assert locked
            yield
            return
        assert path == root / "data/interim/definitive_runs/runner"
        assert not locked
        locked = True
        try:
            yield
        finally:
            locked = False

    monkeypatch.setattr(execution, "_lock_artifact_registry", lock)

    def cli(command, *args, run="synthetic"):
        assert execution.main([command, "--run", run, "--json", *args]) == 0
        captured = capsys.readouterr()
        assert not locked
        return json.loads(captured.out), captured.err

    state, _ = cli("start")
    signature = state["notebooks"]["101"]["gate"]["signature"]
    assert cli("status")[0] == state
    responses = iter(["evidence", "101:rebuild", "owner", "Reviewed handoff hash"])

    def enter():
        assert locked
        return next(responses)

    monkeypatch.setattr("builtins.input", enter)
    resumed, diagnostic = cli("resume", "--interactive")
    assert signature in diagnostic
    assert "cache hits" in diagnostic
    assert "kernel execution completed" in diagnostic
    assert resumed["approvals"]["101:rebuild"]["note"] == "Reviewed handoff hash"
    assert resumed["notebooks"]["102"]["state"] == "VALIDATED"
    cli("start", run="legacy")
    cli(
        "approve", "--gate", "101:rebuild", "--by", "owner", "--note", "Reviewed",
        run="legacy",
    )
    assert cli("resume", run="legacy")[0]["notebooks"]["102"]["state"] == "VALIDATED"


def test_unclean_shutdown_does_not_repeat_disposed_cleanup(monkeypatch):
    callbacks = []
    client = execution.NotebookClient(nbformat.v4.new_notebook())

    def failed_shutdown(**kwargs):
        callbacks.append(client._cleanup_kernel)
        client.km = None
        raise execution.DeadKernelError("Unclean kernel shutdown: 37")

    monkeypatch.setattr(client, "execute", failed_shutdown)
    unregister = execution.atexit.unregister
    monkeypatch.setattr(execution.atexit, "unregister",
                        lambda f: callbacks.remove(f) if f in callbacks else unregister(f))
    with pytest.raises(execution.DeadKernelError, match="37"):
        execution.execute_managed(client)
    assert not callbacks


def test_nbclient_fresh_kernels_first_run_and_review(project):
    if sys.platform == "win32":
        assert execution.VenvKernelManager().shutdown_wait_time == 60
    root, plan = project
    plan["reviews"] = [100, 102]
    runner = run_project(project)
    runner.run()
    assert states(runner) == ["AWAITING_REVIEW", "PENDING", "PENDING"], (
        runner.state["notebooks"]["100"].get("blocker")
    )
    assert (root / "work/first.txt").read_text() == "fresh"
    assert not (root / "work/second.txt").exists()
    runner.approve("100:review", "reviewer", "scientific review complete")
    runner.run()
    assert states(runner) == ["VALIDATED", "VALIDATED", "AWAITING_REVIEW"], {
        n: row.get("blocker") for n, row in runner.state["notebooks"].items()
    }
    assert (root / "work/second.txt").read_text() == "dependent"
    runner.approve("102:review", "reviewer", "final review")
    runner.run()
    assert states(runner) == ["VALIDATED"] * 3
    assert all(len(row["attempts"]) == 1 for row in runner.state["notebooks"].values())


def test_output_only_changes_and_affected_invalidation(project, local_executor):
    root, _ = project
    runner = run_project(project)
    runner.run()
    assert states(runner) == ["VALIDATED"] * 3
    first = root / runner.paths["100"]
    doc = execution.read_notebook(first)
    doc.cells[0].execution_count = 42
    nbformat.write(doc, first)
    runner.inspect_accepted()
    assert states(runner) == ["VALIDATED"] * 3
    doc.cells[0].source += "\nprint('edited source')"
    nbformat.write(doc, first)
    runner.inspect_accepted()
    assert states(runner) == ["STALE", "STALE", "VALIDATED"]
    runner.run()
    assert states(runner) == ["VALIDATED"] * 3
    assert len(runner.state["notebooks"]["102"]["attempts"]) == 1


def test_output_identity_mismatch_marks_producer_and_dependent_stale(
    project, local_executor
):
    root, _ = project
    runner = run_project(project)
    runner.run()
    (root / "work/first.txt").write_text("wrong", encoding="utf-8")
    runner.inspect_accepted()
    assert states(runner) == ["STALE", "STALE", "VALIDATED"]


def test_failure_copy_then_retry(project, local_executor):
    root, _ = project
    runner = run_project(project)
    target = root / runner.paths["100"]
    original = target.read_bytes()
    write_notebook(target, "raise ValueError('synthetic failure')")
    failed_source = target.read_bytes()
    runner.run()
    assert states(runner) == ["FAILED", "PENDING", "PENDING"]
    assert target.read_bytes() == failed_source
    attempt = runner.state["notebooks"]["100"]["attempts"][-1]
    assert (runner.directory / attempt["notebook"]).is_file()
    assert "synthetic failure" in attempt["error"]
    target.write_bytes(original)
    runner.run()
    assert states(runner) == ["VALIDATED"] * 3
    assert len(runner.state["notebooks"]["100"]["attempts"]) == 2


def test_interruption_and_persistent_resumption(project, local_executor, monkeypatch):
    runner = run_project(project)
    with monkeypatch.context() as interrupter:

        def interrupt(*args, **kwargs):
            raise KeyboardInterrupt

        interrupter.setattr(execution.NotebookClient, "execute", interrupt)
        runner.run()
    assert states(runner) == ["INTERRUPTED", "PENDING", "PENDING"]
    resumed = execution.Runner(
        runner.root, runner.plan, runner.directory.parent, "synthetic"
    )
    resumed.open()
    resumed.run()
    assert states(resumed) == ["VALIDATED"] * 3
    assert resumed.state["notebooks"]["100"]["attempts"][0]["status"] == "INTERRUPTED"


def test_orphaned_running_state_stops_at_interrupted_boundary(project, local_executor):
    runner = run_project(project)
    artifacts, raw = runner.registries()
    _, prepared = runner.prepare("100", runner.graph(artifacts), artifacts, raw)
    row = runner.state["notebooks"]["100"]
    runner.start_attempt("100", row, prepared)
    row["state"] = "RUNNING"
    runner.save()
    runner.run()
    assert states(runner) == ["INTERRUPTED", "PENDING", "PENDING"]
    runner.run()
    assert states(runner) == ["VALIDATED"] * 3


def test_operator_requires_native_checks_and_current_receipt(project, local_executor):
    root, plan = project
    prior = root / "work/previous-checkpoint.npz"
    prior.touch()
    plan["notebooks"]["100"].update(
        operator=True,
        instructions="Continue in the issued kernel.",
        gates=["publication"],
        fresh=["work/previous-checkpoint.npz"],
        closure="allowed and count == 1",
        overrides={"0": "allowed = True"},
    )
    runner = run_project(project)
    runner.run()
    assert states(runner) == ["AWAITING_REVIEW", "PENDING", "PENDING"]
    runner.approve("100:publication", "owner", "authorize publication")
    runner.run()
    assert states(runner) == ["AWAITING_OPERATOR", "PENDING", "PENDING"]
    assert not runner.state["notebooks"]["100"]["attempts"]
    prior.unlink()
    runner.run()
    row = runner.state["notebooks"]["100"]
    copy = runner.directory / row["working_copy"]
    runner.run()
    assert states(runner) == ["AWAITING_OPERATOR", "PENDING", "PENDING"]
    doc = execution.read_notebook(copy)
    execute_cells(doc)
    nbformat.write(doc, copy)
    attempt = row["attempts"][-1]
    receipt = runner.directory / attempt["closure"]
    original = receipt.read_bytes()
    stale = json.loads(original)
    stale["attempt"] = "previous-run"
    execution.write_json(receipt, stale)
    runner.run()
    assert states(runner) == ["AWAITING_OPERATOR", "PENDING", "PENDING"]
    assert "different execution attempt" in row["blocker"]
    receipt.write_bytes(original)
    runner.run()
    assert states(runner) == ["VALIDATED"] * 3, {
        n: row.get("blocker") for n, row in runner.state["notebooks"].items()
    }
    assert len(execution.read_notebook(root / runner.paths["100"]).cells) == 1


def test_authoritative_production_plan_is_read_only():
    root = Paths.root
    plan = execution.read_json(root / "config/definitive_execution.json")
    runner = execution.Runner(
        root, plan, root / "data/interim/definitive_runs", "validation-only"
    )
    artifacts, _ = runner.registries()
    graph = runner.graph(artifacts)
    assert plan["sequence"] == [
        *range(100, 107),
        *range(200, 207),
        *range(300, 312),
        400,
        401,
        *range(107, 114),
        402,
        403,
        404,
        450,
        451,
        500,
        501,
        502,
        *range(600, 604),
        *range(700, 704),
        800,
    ]
    assert plan["reviews"] == [
        106,
        203,
        206,
        302,
        311,
        401,
        113,
        451,
        502,
        603,
        703,
        800,
    ]
    assert "108" in graph["450"][2]
    assert "113" in graph["800"][2]
    source = execution.read_notebook(root / runner.paths["108"])
    assert runner.spec("108")["operator_error"] in source.cells[39].source
    assert "verify_current_closure()" in source.cells[55].source
    for number, stages in runner_operator.STAGES.items():
        assert runner.spec(number)["gates"] == list(stages)
        canonical = root / runner.paths[number]
        before = canonical.read_bytes()
        copy = runner.notebook_for_attempt(
            number, execution.read_notebook(canonical), {"id": f"r{number}-test"}
        )
        for cell in copy.cells:
            if cell.cell_type == "code":
                compile(cell.source, f"Notebook {number} working copy", "exec")
        assert canonical.read_bytes() == before


def test_conditional_acquisition_handoff(project, local_executor, monkeypatch):
    root, plan = project
    plan["notebooks"]["100"].update(
        operator_error="Primary payloads are missing",
        instructions="Use the staged manifest in the issued copy.",
    )
    runner = run_project(project)
    execute = execution.NotebookClient.execute

    def missing_payload(client, **_):
        raise execution.CellExecutionError(
            "First attempt requires acquisition.",
            "ValueError",
            "Primary payloads are missing",
        )

    monkeypatch.setattr(execution.NotebookClient, "execute", missing_payload)
    runner.run()
    row = runner.state["notebooks"]["100"]
    assert row["state"] == "AWAITING_OPERATOR"
    assert len(row["attempts"]) == 2 and row["attempts"][0]["status"] == "FAILED"
    copy = runner.directory / row["working_copy"]
    doc = execution.read_notebook(copy)
    execute_cells(doc)
    nbformat.write(doc, copy)
    monkeypatch.setattr(execution.NotebookClient, "execute", execute)
    runner.run()
    assert states(runner) == ["VALIDATED"] * 3
    assert (root / "docs/executions/synthetic.md").is_file()


def test_pending_recovery_blocks_execution(project, local_executor):
    root, plan = project
    plan["notebooks"]["100"]["reconstruction"] = True
    runner = run_project(project)
    journal = execution.Reconstruction.journal_path(
        runner.artifacts, runner.paths["100"]
    )
    journal.write_text("{}", encoding="utf-8")
    runner.run()
    assert states(runner) == ["FAILED", "PENDING", "PENDING"]
    assert not runner.state["notebooks"]["100"]["attempts"]
    journal.unlink()
    runner.run()
    assert states(runner) == ["VALIDATED"] * 3


def test_active_operator_stops_before_rebuilding_changed_dependencies(
    project, local_executor
):
    root, plan = project
    plan["notebooks"]["101"].update(
        operator=True, instructions="Wait for the operator.", gates=["publication"]
    )
    runner = run_project(project)
    runner.run()
    runner.approve("101:publication", "owner", "authorize the prepared input")
    runner.run()
    assert states(runner) == ["VALIDATED", "AWAITING_OPERATOR", "PENDING"]
    first = root / runner.paths["100"]
    doc = execution.read_notebook(first)
    doc.cells[0].source += "\nprint('changed dependency')"
    nbformat.write(doc, first)
    runner.run()
    assert states(runner) == ["STALE", "STALE", "PENDING"]
    assert len(runner.state["notebooks"]["100"]["attempts"]) == 1
    assert runner.state["approval_history"][0]["gate"] == "101:publication"
    assert runner.state["notebooks"]["101"]["attempts"][0]["status"] == "STALE"


def test_operator_can_retire_an_unusable_native_attempt(project, local_executor):
    _, plan = project
    plan["notebooks"]["100"].update(operator=True, instructions="Operator procedure.")
    runner = run_project(project)
    runner.run()
    row = runner.state["notebooks"]["100"]
    previous = runner.directory / row["working_copy"]
    runner.restart_operator()
    assert row["state"] == "INTERRUPTED"
    runner.run()
    assert row["state"] == "AWAITING_OPERATOR"
    assert previous.is_file()
    assert previous != runner.directory / row["working_copy"]


@pytest.mark.parametrize("modified", ["registered", "payload"])
def test_direct_dependency_authenticates_complete_evidence(
    project, local_executor, monkeypatch, modified
):
    root, plan = project
    registry = root / "config/artifact_registry.json"
    contents = execution.read_json(registry)
    contents["artifacts"]["second"]["inputs"] = []
    execution.write_json(registry, contents)
    plan["notebooks"]["101"]["depends"] = [100]
    plan["notebooks"]["100"]["payloads"] = {"work/manifest.tsv": "work/payloads"}
    payload = root / "work/payloads/file/data"
    payload.parent.mkdir(parents=True)
    payload.write_bytes(b"new")
    (root / "work/manifest.tsv").write_text(
        "id\tfilename\tmd5\tsize\nfile\tdata\t22af645d1859cb5ca6da0c484f1f37ea\t3\n", encoding="utf-8"
    )
    runner = run_project(project)
    runner.run()
    assert states(runner) == ["VALIDATED"] * 3
    # Simulate drift after resume validation but before the consumer's preflight.
    if modified == "registered":
        (root / "work/first.txt").write_text("stale", encoding="utf-8")
    else:
        stat = payload.stat()
        payload.write_bytes(b"old")
        os.utime(payload, ns=(stat.st_atime_ns, stat.st_mtime_ns + 10**9))
    artifacts, raw = runner.registries()
    with pytest.raises(
        ValueError, match="Registered identity mismatch|dependency evidence|Payload MD5"
    ):
        runner.inputs("101", artifacts, raw, runner.graph(artifacts))


def staged_project(tmp_path, number):
    root = tmp_path.resolve()
    (root / "config").mkdir()
    execution.write_json(root / "config/raw_data_registry.json", {})
    execution.write_json(
        root / "config/artifact_registry.json", {"schema_version": 1, "artifacts": {}}
    )
    path = root / f"notebooks/phase_synthetic/{number}_stages.ipynb"
    path.parent.mkdir(parents=True)
    cells = [nbformat.v4.new_code_cell("pass") for _ in range(77)]
    if number == "701":
        cells[29].source = (
            'pass\nexecution.require(\n    RUN_OBSERVED_CONNECTIVITY is True, "disabled"\n)'
        )
    nbformat.write(nbformat.v4.new_notebook(cells=cells), path)
    return run_project(
        (
            root,
            {
                "sequence": [int(number)],
                "reviews": [],
                "notebooks": {
                    number: {"operator": True, "instructions": "Continue manually."}
                },
            },
        )
    )


@pytest.mark.parametrize("number", ["701", "702", "703"])
def test_certified_amendment_invalidates_preparation(tmp_path, number):
    from pancancer_epigenetics.phase7_connectivity import DECISION_AMENDMENT

    plan = execution.read_json(Paths.root / "config/definitive_execution.json")
    runner = staged_project(tmp_path, number)
    documents = plan["notebooks"][number]["code"]
    runner.spec(number)["code"] = documents
    for relative in documents:
        path = tmp_path / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes((Paths.root / relative).read_bytes())
    artifacts, raw = runner.registries()
    graph = runner.graph(artifacts)
    _, prepared = runner.prepare(number, graph, artifacts, raw)
    amendment = tmp_path / DECISION_AMENDMENT
    amendment.write_bytes(amendment.read_bytes() + b"\n")
    with pytest.raises(ValueError, match="Operator code"):
        runner.validate_preparation(number, {"prepared": prepared}, artifacts, raw, graph)


def gate(runner, number):
    return runner.state["notebooks"][number].get("gate", {})


def approval(runner, number, stage):
    assert gate(runner, number)["id"] == f"{number}:{stage}"
    runner.approve(f"{number}:{stage}", "owner", f"Approve {stage} evidence")


def boundary_args(runner, number):
    attempt = runner.state["notebooks"][number]["attempts"][-1]
    return (runner.directory, runner.root, number, attempt["id"])


def test_701_approvals_require_preceding_evidence_and_same_observed_kernel(
    tmp_path, monkeypatch
):
    for control in runner_operator.controls("701"):
        monkeypatch.delenv(control, raising=False)
    runner = staged_project(tmp_path, "701")
    runner.run()
    args = boundary_args(runner, "701")
    check = execution.operator_boundary
    with pytest.raises(ValueError, match="not awaiting"):
        runner.approve("701:observed", "owner", "too early")
    approval(runner, "701", "calibration")
    monkeypatch.setenv("PHASE7_701_RUN_CALIBRATION", "1")
    check(*args, "calibration", "calibration-session")
    runner.run()
    assert not gate(runner, "701")
    path = (
        runner.root
        / "data/processed/perturbational_hypotheses/.701-state/spec/calibration/run-current"
    )
    path.mkdir(parents=True)
    native = {"run": path.name}
    for name, field in (
        ("envelope.json", "envelope_sha256"),
        ("report.json", "report_sha256"),
    ):
        (path / name).write_text("{}", encoding="utf-8")
        native[field] = execution.calculate_sha256(path / name)
    check(*args, "calibration", "calibration-session", native, path)
    runner.run()
    assert gate(runner, "701")["evidence"]["native"] == native
    approval(runner, "701", "observed")
    monkeypatch.delenv("PHASE7_701_RUN_CALIBRATION")
    monkeypatch.setenv("PHASE7_701_RUN_OBSERVED", "1")
    monkeypatch.setenv("PHASE7_701_CALIBRATION_RUN_ID", "run-historical")
    with pytest.raises(ValueError, match="unapproved calibration run"):
        check(*args, "observed", "observed-session")
    monkeypatch.setenv("PHASE7_701_CALIBRATION_RUN_ID", path.name)
    with pytest.raises(ValueError, match="fresh Notebook 701 kernel"):
        check(*args, "observed", "calibration-session")
    check(*args, "observed", "observed-session")
    check(*args, "observed", "observed-session", native, path)
    observed = {"observed_sha256": "a" * 64}
    check(*args, "observed", "observed-session", observed)
    runner.run()
    assert gate(runner, "701")["evidence"]["native"] == observed
    approval(runner, "701", "randomization")
    monkeypatch.setenv("PHASE7_701_RUN_RANDOMIZATION", "1")
    with pytest.raises(ValueError, match="approved observed-scoring kernel"):
        check(*args, "randomization", "other-session")
    check(*args, "randomization", "observed-session")
    randomized = {"closure_sha256": "b" * 64}
    check(*args, "randomization", "observed-session", randomized)
    runner.run()
    assert gate(runner, "701")["evidence"]["native"] == randomized
    approval(runner, "701", "publication")
    monkeypatch.setenv("PHASE7_701_PUBLISH", "1")
    check(*args, "publication", "observed-session")
    with pytest.raises(ValueError, match="differs from the authorized"):
        execution.capture_closure(
            *args,
            session="observed-session",
            kernel_evidence={**observed, "closure_sha256": "c" * 64},
        )
    execution.capture_closure(
        *args, session="observed-session", kernel_evidence={**observed, **randomized}
    )


def write_800_bundle(root, attempt, chapter, manifest, names):
    bundle = root / "data/interim/phase8/executions" / attempt / chapter
    bundle.mkdir(parents=True, exist_ok=True)
    for name in names:
        (bundle / name).write_text(f"synthetic {name}", encoding="utf-8")
    path = bundle / ("manifest.json" if chapter == "prepared" else "completion.json")
    execution.write_json(
        path,
        {
            "schema_version": 1,
            "execution_id": attempt,
            **manifest,
            "files": {name: notebook_800.file_record(bundle / name) for name in names},
        },
    )
    return path


def test_800_approves_current_preparation_and_r_completion(tmp_path, monkeypatch):
    runner = staged_project(tmp_path, "800")
    runner.run()
    args = boundary_args(runner, "800")
    attempt = args[-1]
    check = execution.operator_boundary
    approval(runner, "800", "prepare")
    monkeypatch.setenv("NOTEBOOK800_STAGE", "prepare")
    monkeypatch.setenv("NOTEBOOK800_EXECUTION_ID", attempt)
    check(*args, "prepare", "prepare-session")
    script_sha = "f" * 64
    manifest = write_800_bundle(
        runner.root,
        attempt,
        "prepared",
        {"context": {"implementation": {notebook_800.SCRIPT: script_sha}}},
        notebook_800.PREPARED_FILES,
    )
    native = {
        "preparation_sha256": notebook_800.digest_file(manifest),
        "r_script_sha256": script_sha,
    }
    check(*args, "prepare", "prepare-session", native)
    runner.run()
    assert gate(runner, "800")["evidence"]["native"] == native
    normalized = {
        "prepared_sha256": native["preparation_sha256"],
        "r_script_sha256": script_sha,
    }
    completion = write_800_bundle(
        runner.root, attempt, "normalized", normalized, notebook_800.NORMALIZED_FILES
    )
    os.utime(completion, (1, 1))
    approval(runner, "800", "normalize")
    runner.run()
    assert (
        "does not match its authorized preparation"
        in runner.state["notebooks"]["800"]["blocker"]
    )
    assert gate(runner, "800").get("id") != "800:analyze"
    completion = write_800_bundle(
        runner.root, attempt, "normalized", normalized, notebook_800.NORMALIZED_FILES
    )
    runner.run()
    assert gate(runner, "800")["evidence"][
        "normalization_sha256"
    ] == notebook_800.digest_file(completion)
    completion = write_800_bundle(
        runner.root,
        attempt,
        "normalized",
        {**normalized, "updated": True},
        notebook_800.NORMALIZED_FILES,
    )
    with pytest.raises(ValueError, match="Stage evidence changed"):
        runner.approve("800:analyze", "owner", "approval for the earlier completion")
    approval(runner, "800", "analyze")
    monkeypatch.setenv("NOTEBOOK800_STAGE", "analyze")
    monkeypatch.setenv("NOTEBOOK800_PREPARED_SHA256", "0" * 64)
    with pytest.raises(ValueError, match="unapproved preparation digest"):
        check(*args, "analyze", "analyze-session")
    monkeypatch.setenv("NOTEBOOK800_PREPARED_SHA256", native["preparation_sha256"])
    with pytest.raises(ValueError, match="fresh Notebook 800 kernel"):
        check(*args, "analyze", "prepare-session")
    check(*args, "analyze", "analyze-session")
    execution.capture_closure(
        *args,
        session="analyze-session",
        kernel_evidence={
            "preparation_sha256": native["preparation_sha256"],
            "normalization_sha256": notebook_800.digest_file(completion),
        },
    )


def test_operator_closure_rejects_actual_environment_and_control_mismatch(
    project, local_executor, monkeypatch
):
    _, plan = project
    plan["notebooks"]["100"].update(
        operator=True,
        instructions="Operator procedure.",
        authorize={"APPROVED_SETTING": "1"},
    )
    monkeypatch.setenv("OMP_NUM_THREADS", "2")
    runner = run_project(project)
    runner.run()
    row = runner.state["notebooks"]["100"]
    copy = runner.directory / row["working_copy"]
    doc = execution.read_notebook(copy)
    with pytest.raises(ValueError, match="authorized APPROVED_SETTING"):
        execute_cells(doc)
    monkeypatch.setenv("APPROVED_SETTING", "1")
    with monkeypatch.context() as changed:
        changed.setenv("OMP_NUM_THREADS", "4")
        with pytest.raises(ValueError, match="kernel environment differs"):
            execute_cells(doc)
    execute_cells(doc)
    nbformat.write(doc, copy)
    receipt = runner.directory / row["attempts"][-1]["closure"]
    accepted = execution.read_json(receipt)
    accepted["kernel"]["environment"]["OMP_NUM_THREADS"] = "4"
    execution.write_json(receipt, accepted)
    runner.run()
    assert states(runner) == ["AWAITING_OPERATOR", "PENDING", "PENDING"]
    assert "kernel environment differs" in row["blocker"]


def test_205_accepts_only_the_decision_used_by_the_native_kernel(project, monkeypatch):
    root, plan = project
    plan["notebooks"]["205"] = {"authorize": {"PANCANCER_REBUILD_205": "1"}}
    runner = run_project(project)
    attempt = {"prepared": {"settings": runner.settings("205")}}
    decision = {"approved_by": "owner", "evidence_sha256": "a" * 64}
    path = root / "work/approved.json"
    execution.write_json(path, decision)
    monkeypatch.setenv("PANCANCER_REBUILD_205", "1")
    monkeypatch.setenv("PANCANCER_205_SEX_DECISION", str(path))
    kernel = runner.kernel_settings("205", {"decision": decision})
    runner.verify_kernel("205", attempt, kernel, closure=True)
    execution.write_json(path, {**decision, "evidence_sha256": "b" * 64})
    with pytest.raises(ValueError, match="native owner-approved decision"):
        runner.verify_kernel("205", attempt, kernel, closure=True)
