"""Bounded synthetic checks. No analytical notebook execution."""

import json
import os
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import pytest

from test_execution_runner import local_executor, project, run_project
from pancancer_epigenetics import execution_runner as runner
from pancancer_epigenetics import publication_transaction as tx
from pancancer_epigenetics import runtime_identity as runtime
from pancancer_epigenetics import runner_outcomes as outcomes
from pancancer_epigenetics.utils import file_checks


@pytest.mark.parametrize("storage", ["external", "checkout"])
def test_content(storage, project, monkeypatch):
    root, _ = project
    with TemporaryDirectory(
        dir=root if storage == "external" else Path.cwd()
    ) as folder:
        path = Path(folder).resolve() / "probe"
        obj = run_project(project)
        obj.root = path.parent
        path.write_bytes(b"alpha")
        stamp = path.stat()
        approved = {**obj.fingerprint("probe"), "path": "probe"}
        assert obj.registered(approved) == approved
        path.write_bytes(b"bravo")
        os.utime(path, ns=(stamp.st_atime_ns, stamp.st_mtime_ns))
        with pytest.raises(ValueError):
            obj.registered(approved)
        path.write_bytes(b"alpha")
        obj.registered(approved)
        other = path.with_name("new")
        other.write_bytes(b"bravo")
        other.replace(path)
        with pytest.raises(ValueError):
            obj.registered(approved)
        path.write_bytes(b"alpha")
        with obj.pin():
            obj.registered(approved)
            with pytest.raises(PermissionError):
                path.write_bytes(b"bravo")
            assert path.read_bytes() == b"alpha"
        with path.open("wb") as writer:
            writer.write(b"alpha")
            with pytest.raises(PermissionError):
                obj.registered(approved)

        class Mutator:
            def update(self, chunk):
                path.write_bytes(b"bravo")

        with monkeypatch.context() as patch:
            patch.setattr(file_checks.hashlib, "sha256", Mutator)
            with pytest.raises(PermissionError):
                obj.registered(approved)
        assert obj.registered(approved) == approved


def bundle(tmp_path, absent=False):
    root = tmp_path.resolve()
    registry = root / "registry"
    journal = root / "journal"
    files = {}
    for final in (root / "output", root / "companion", registry):
        if not absent or final.name != "companion":
            final.write_bytes(b"previous")
        source = final.with_suffix(".candidate")
        source.write_bytes(b"proposed")
        files[final] = source
    expected = {p: tx.calculate_sha256(f) for p, f in files.items()}
    state = tx.prepare(journal, root, registry, files, expected)
    return journal, state, list(files)


@pytest.mark.parametrize("operation", ["backup", "replace", "cleanup"])
@pytest.mark.parametrize("index", range(3))
@pytest.mark.parametrize("when", ["before", "after"])
def test_interrupt(tmp_path, monkeypatch, operation, index, when):
    journal, state, paths = bundle(tmp_path)
    row = state["files"][index]
    backup = Path(row["backup"])
    original = {"backup": tx.copyfile, "replace": tx.promote, "cleanup": Path.unlink}[
        operation
    ]
    fired = []

    def interrupt(source, *args, **kw):
        selected = {
            "backup": args and args[0] == backup,
            "replace": source == Path(row["candidate"]),
            "cleanup": source == backup,
        }[operation]
        if selected:
            fired.append(True)
            if when == "before":
                raise OSError("disk full")
        result = original(source, *args, **kw)
        if selected:
            raise OSError("storage interrupted")
        return result

    with monkeypatch.context() as patch, pytest.raises(OSError):
        if operation == "backup":
            patch.setattr(tx, "copyfile", interrupt)
        elif operation == "replace":
            patch.setattr(tx, "promote", interrupt)
        else:
            patch.setattr(Path, "unlink", interrupt)
        tx.publish(journal, state, lambda: None, lambda: None)
        tx.recover(journal, tmp_path, paths[-1])
    assert fired and journal.exists()
    for _ in range(2):
        if operation == "backup":
            with pytest.raises(ValueError, match="Unverified backup"):
                tx.recover(journal, tmp_path, paths[-1])
            assert journal.exists()
        else:
            tx.recover(journal, tmp_path, paths[-1])
            assert not journal.exists()
        assert [p.read_bytes() for p in paths] == [
            b"proposed" if operation == "cleanup" else b"previous"
        ] * 3


@pytest.mark.parametrize(
    "case",
    [
        "lost",
        "corrupt",
        "foreign",
        "missing",
        "old_registry",
        "absent",
        "untouched",
        "commit",
        "lock",
        "post_registry",
    ],
)
def test_reconcile(tmp_path, case):
    journal, state, paths = bundle(tmp_path, absent=case == "absent")
    output, companion, registry = paths
    unrelated = tmp_path / "other"
    unrelated.write_bytes(b"keep")

    def fail():
        raise OSError("interrupted")

    if case == "commit":
        tx.publish(journal, state, lambda: None, lambda: None)
    elif case == "lock":
        with file_checks.read_guard(output), pytest.raises(PermissionError):
            tx.publish(journal, state, lambda: None, lambda: None)
    elif case != "untouched":
        with pytest.raises(OSError):
            tx.publish(
                journal,
                state,
                (lambda: None) if case == "post_registry" else fail,
                fail,
            )
        backup = Path(state["files"][0]["backup"])
        if case == "lost":
            backup.unlink()
        if case == "corrupt":
            backup.write_bytes(b"corrupt")
        if case == "foreign":
            output.write_bytes(b"foreign")
        if case == "missing":
            companion.unlink()
    for _ in range(2):
        if case in {"lost", "corrupt", "foreign", "missing"}:
            with pytest.raises(ValueError):
                tx.recover(journal, tmp_path, registry)
            assert journal.exists() and registry.read_bytes() == b"previous"
            if case == "foreign":
                assert output.read_bytes() == b"foreign"
        else:
            tx.recover(journal, tmp_path, registry)
            assert not journal.exists()
            for path in paths:
                if case == "absent" and path == companion:
                    assert not path.exists()
                else:
                    assert path.read_bytes() == (
                        b"proposed" if case == "commit" else b"previous"
                    )
        assert unrelated.read_bytes() == b"keep"


def test_companion(tmp_path):
    journal, state, paths = bundle(tmp_path)
    Path(state["files"][1]["candidate"]).write_bytes(b"mutation")
    with pytest.raises(ValueError):
        tx.publish(journal, state, lambda: None, lambda: None)
    tx.recover(journal, tmp_path, paths[-1])
    assert all(p.read_bytes() == b"previous" for p in paths)


def test_runtime(monkeypatch):
    sample = dict(
        command=["python", "-m", "ipykernel_launcher"],
        executable="actual",
        packages=["statsmodels", "umap-learn", "hdbscan"],
        native=["blas"],
        locale="C",
        threads=1,
        rng="approved",
        flags=[0],
    )
    assert runtime.authenticate(sample, sample) == runtime.digest(sample)
    for name in sample:
        with pytest.raises(ValueError):
            runtime.authenticate(sample, {**sample, name: "changed"})
    software = {"R": "4.3.1", "edgeR": "4.0.16"}
    approved = {
        "approval": "approval",
        "stage": {"r": {"software": software, "sha256": "id"}},
    }
    receipt = dict(approval="approval", stage="800", sha256="id")
    runtime.verify_r(approved, "800", receipt, software)
    for version in ["4.3.2", "", "4.6.1"]:
        with pytest.raises(ValueError):
            runtime.verify_r(approved, "800", receipt, {**software, "R": version})
    with pytest.raises(ValueError):
        runtime.verify_r(approved, "800", {**receipt, "sha256": "stale"}, software)
    monkeypatch.setenv("PYTHONOPTIMIZE", "1")
    with pytest.raises(ValueError):
        runtime.require_validation()


def test_optimized_child():
    source = runtime.unconditional("assert False, 'required'")
    with pytest.raises(AssertionError, match="required"):
        exec(compile(source, "<fixture>", "exec", optimize=2))
    child = subprocess.run(
        [
            sys.executable,
            "-B",
            "-O",
            "-c",
            "from pancancer_epigenetics.runtime_identity import require_validation; require_validation()",
        ],
        capture_output=True,
    )
    assert child.returncode == 1 and b"Optimized Python" in child.stderr


def test_failed_supervised_child(tmp_path, monkeypatch):
    run = subprocess.run

    def child(args, **kwargs):
        return run([sys.executable, "-B", "-c", "raise SystemExit(7)"], **kwargs)

    monkeypatch.setattr(subprocess, "run", child)
    with pytest.raises(subprocess.CalledProcessError) as error:
        runner.supervised_execution(tmp_path / "unused", tmp_path, os.environ.copy())
    assert error.value.returncode == 7


def test_nonexecution(project, local_executor):
    root, plan = project
    contract = root / "docs/contracts/README.md"
    contract.parent.mkdir(parents=True)
    contract.write_text("empty rules")
    source = next(root.glob("notebooks/*/100*.ipynb"))
    source.write_bytes(source.read_bytes().replace(b"'fresh'", b"'{\\\"keys\\\":[]}'"))
    rule = dict(
        parents=["first"],
        evidence="first",
        pointer=["keys"],
        reason="No eligible programs",
        contract="docs/contracts/README.md",
        consequences={"dependent": "skip"},
    )
    plan["notebooks"]["101"].update(nonexecution={"analysis": rule}, gates=["rebuild"])
    obj = run_project(project)
    obj.run()
    receipt = outcomes.nonexecution(obj, "101", "analysis", issue=True)
    assert receipt["numerical_work"] is False and receipt["status"] == "NOT_APPLICABLE"
    assert outcomes.nonexecution(obj, "101", "analysis") == receipt
    assert outcomes.family_status(3, 3, 0) == "TESTED_NO_SIGNIFICANT_RESULTS"
    assert outcomes.family_status(0, 0, 0) == "EMPTY_FAMILY"
    with pytest.raises(ValueError):
        outcomes.family_status(3, 0, 0)
    contract.write_text("changed")
    with pytest.raises(ValueError):
        outcomes.nonexecution(obj, "101", "analysis")
    (root / "work/first.txt").unlink()
    with pytest.raises(OSError):
        outcomes.nonexecution(obj, "101", "analysis", issue=True)


def test_actual_preflight_binding(project, monkeypatch):
    root, plan = project
    obj = run_project(project)
    obj.definitive = True
    for name in runtime.REQUIRED:
        path = root / f"docs/contracts/{name}.md"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(name)
    for name in [
        "docs/DATA_HARMONIZATION_PLAN.md",
        "docs/MODELING_POLICY.md",
        "docs/TERMINOLOGY_GUIDE.md",
        "requirements.txt",
        "pyproject.toml",
        "config/paths.yaml",
        "work/snapshot",
    ]:
        (root / name).write_text("alpha")
    controller = {"python": "approved"}
    kernel = {"python": "approved", "command": ["ipykernel"]}
    stage = dict(
        controller=controller,
        kernel=kernel,
        rng="none",
        annotations={
            "work/snapshot": dict(
                provider="source",
                release="1",
                sha256=obj.fingerprint("work/snapshot")["sha256"],
            )
        },
    )
    manifest = dict(
        method_sha256=runtime.digest(runtime.methods(root, obj.fingerprint)),
        implementation_sha256=runtime.digest(
            runtime.implementation(root, obj.fingerprint)
        ),
        stages={"100": stage},
    )
    path = root / "config/runtime_approval.json"
    runner.write_json(path, manifest)
    plan["runtime_approval_sha256"] = runner.calculate_sha256(path)
    runner.write_json(obj.directory / "configuration.json", plan)
    obj.state["plan"] = runner.digest(plan)
    monkeypatch.setattr(runtime, "observe", lambda kernel=False: controller)
    _, prepared = obj.prepare_next("100")
    row = obj.state["notebooks"]["100"]
    attempt = obj.start_attempt("100", row, prepared)
    row.update(state="RUNNING")
    obj.save()
    args = (obj.directory, root, "100", attempt["id"])
    with pytest.raises(ValueError, match="Runtime differs"):
        runner.preflight(*args)
    monkeypatch.setattr(
        runtime,
        "observe",
        lambda kernel=False: stage["kernel"] if kernel else controller,
    )
    runner.preflight(*args)
    try:
        with pytest.raises(PermissionError):
            (root / "work/snapshot").write_text("bravo")
    finally:
        runner._sessions.pop("100")["leases"].close()
        os.environ.pop("PANCANCER_RUNTIME_APPROVAL", None)
    for name in (
        "work/snapshot",
        "docs/contracts/CONDITIONAL_EVALUATION.md",
        "requirements.txt",
    ):
        file = root / name
        original = file.read_bytes()
        file.write_bytes(b"bravo")
        with pytest.raises(ValueError):
            runner.preflight(*args)
        file.write_bytes(original)
    assert not (obj.directory / attempt["closure"]).exists()


@pytest.mark.parametrize("adapter", ["reconstruction", "phase7"])
@pytest.mark.parametrize("fail", [False, True])
def test_publication_adapters(project, adapter, fail, monkeypatch):
    from pancancer_epigenetics.phase2_reconstruction import Reconstruction
    from pancancer_epigenetics.phase7_publication import Publication
    from pancancer_epigenetics.utils.paths import Paths
    from pancancer_epigenetics.utils.artifact_registry import _lock_artifact_registry

    root, _ = project
    registry = root / "config/artifact_registry.json"
    raw = root / "config/raw_data_registry.json"
    monkeypatch.setattr(Paths, "raw_data_registry", raw)
    original = registry.read_bytes()
    entry = json.loads(original)["artifacts"]["first"]
    notebook = entry["producer"]["path"]
    path = root / entry["path"]

    def check():
        if fail and registry.read_bytes() != original:
            raise ValueError("failure after registry")

    def run():
        if adapter == "reconstruction":
            pub = Reconstruction(notebook, None, registry, root)
            staged = pub.stage(path)
            staged.write_bytes(b"fresh")
            ident = dict(size_bytes=5, sha256=tx.calculate_sha256(staged))
            pub.publish(
                {"first": (path, None)},
                identities={path: ident},
                validate_closure=check,
            )
        else:
            with _lock_artifact_registry(registry):
                pub = Publication(
                    root, 700, registry, raw, {"first": (notebook, entry["path"])}
                )
                with pub.stage():
                    staged = pub.staged["first"]
                    staged.write_bytes(b"fresh")
                    pub.commit(
                        {
                            "first": {
                                **entry,
                                "size_bytes": 5,
                                "sha256": tx.calculate_sha256(staged),
                            }
                        },
                        check,
                    )

    if fail:
        with pytest.raises(ValueError, match="failure after registry"):
            run()
        assert registry.read_bytes() == original and path.read_bytes() == b"historic"
    else:
        run()
        assert json.loads(registry.read_bytes())["artifacts"]["first"][
            "sha256"
        ] == tx.calculate_sha256(path)
        assert path.read_bytes() == b"fresh"
