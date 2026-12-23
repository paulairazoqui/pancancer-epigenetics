"""R2: no analytical code or live kernel."""
import hashlib
import json
import os
from contextlib import ExitStack
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import nbformat
import pytest

from test_execution_runner import project, run_project
from test_computational_integrity import bundle
from pancancer_epigenetics import execution_runner as runner
from pancancer_epigenetics import publication_transaction as tx
from pancancer_epigenetics import runtime_identity as runtime
from pancancer_epigenetics import r_launcher
from pancancer_epigenetics.utils.file_checks import calculate_sha256, lease

REQUEST = "Primary mutation payloads are missing or have incorrect byte sizes"


def test_source_identity(tmp_path, monkeypatch):
    package = tmp_path / "module.py"
    package.write_bytes(b"value=1")
    stamp = package.stat()

    class Installed:
        version = "1.0"
        files = [package]
        requires = []

        def locate_file(self, path):
            return path

    monkeypatch.setattr(runtime.metadata, "distribution", lambda _: Installed())
    expected = runtime.python_sources(["nbclient"])
    package.write_bytes(b"value=2")
    os.utime(package, ns=(stamp.st_atime_ns, stamp.st_mtime_ns))
    with pytest.raises(ValueError, match="Runtime differs"):
        runtime.authenticate(expected, runtime.python_sources(["nbclient"]))


@pytest.mark.parametrize("mode", ["request", "other", "kernel", "native", "broken", "stale"])
def test_supervision(tmp_path, mode, monkeypatch):
    path = tmp_path / "synthetic.ipynb"
    nbformat.write(nbformat.v4.new_notebook(), path)
    run = subprocess.run

    def synthetic(args, **kwargs):
        # Exercise the production child and private pipe with a stubbed client.
        body = """
from pancancer_epigenetics import execution_runner as r
def fake(client):
    r.VenvKernelManager.shutdown_result = 1 if mode == 'kernel' else 0
    raise r.CellExecutionError('trace', 'ValueError', request + (' other' if mode=='other' else '.'))
r.NotebookClient.execute = fake
r.execute_child()
if mode == 'native': raise SystemExit(7)
"""
        command = [sys.executable, "-B", "-c",
                   f"mode={mode!r};request={REQUEST!r}\n" + body, *args[-3:]]
        result = run(command, timeout=60, **kwargs)
        if mode == "broken":
            result.stdout = b'{"status":"cell"'
        if mode == "stale":
            path.write_bytes(b"changed")
        return result

    monkeypatch.setattr(subprocess, "run", synthetic)
    expected = {"kernel": runner.DeadKernelError, "native": subprocess.CalledProcessError,
                "broken": RuntimeError, "stale": RuntimeError}.get(mode, runner.CellExecutionError)
    with pytest.raises(expected) as caught:
        runner.supervised_execution(path, tmp_path, dict(os.environ))
    assert runner.assisted_request(caught.value, {"operator_error": REQUEST}) == (mode == "request")
    if mode == "native":
        assert caught.value.returncode == 7


def test_assisted_transition(project, monkeypatch):
    root, plan = project
    plan["notebooks"]["108"] = {"instructions": "assist", "operator_error": REQUEST}
    obj = run_project(project)
    obj.paths["108"] = obj.paths["100"]
    row = obj.state["notebooks"]["100"]

    def fail(*args, **kwargs):
        raise runner.CellExecutionError("trace", "ValueError", REQUEST + ".")

    monkeypatch.setattr(runner.NotebookClient, "execute", fail)
    obj.execute("108", row, runner.read_notebook(root / obj.paths["108"]), {})
    assert row["state"] == "AWAITING_OPERATOR" and row["operator_required"]
    assert row["attempts"][0]["status"] == "FAILED"
    assert not runner.assisted_request(runner.CellExecutionError("trace", "TypeError", REQUEST),
                                       plan["notebooks"]["108"])


def test_acquired(project, monkeypatch):
    root, plan = project
    plan["notebooks"]["108"] = {"payloads": {"final.tsv": "work"}}
    obj = run_project(project)
    folder = root / "work" / "id"
    folder.mkdir()
    payload = folder / "fixture"
    payload.write_bytes(b"alpha")
    staged = root / "manifest.tsv"
    md5 = hashlib.md5(b"alpha", usedforsecurity=False).hexdigest()
    staged.write_text(f"id\tfilename\tmd5\tsize\nid\tfixture\t{md5}\t5\n")
    expected = obj.fingerprint("manifest.tsv")
    monkeypatch.setattr(runner, "active_attempt", lambda *args: (obj, {}))
    with ExitStack() as guards:
        active = {"attempt": "test", "leases": guards}
        monkeypatch.setitem(runner._sessions, "108", active)
        runner.pin_acquired(None, root, "108", "test", staged, expected)
        staged.rename(root / "final.tsv")
        assert active["acquired"]["final.tsv"] == obj.payload_identity("final.tsv", "work")
        with pytest.raises(PermissionError):
            payload.write_bytes(b"bravo")


def test_consumer_on_project_storage():
    with TemporaryDirectory(dir=Path.cwd()) as folder:
        path = Path(folder) / "companion"
        path.write_bytes(b"alpha")
        with lease(path):
            pin = calculate_sha256(path)
            result = subprocess.run([sys.executable, "-B", "-c", """
import sys,hashlib,pathlib
p=pathlib.Path(sys.argv[1])
other=p.with_suffix('.other')
other.write_bytes(b'bravo')
for action in (lambda: p.write_bytes(b'bravo'),lambda:other.replace(p)):
    try:action()
    except PermissionError:continue
    raise SystemExit(2)
print(hashlib.sha256(p.read_bytes()).hexdigest())
""", str(path)], capture_output=True, timeout=30, check=True)
            assert result.stdout.decode().strip() == pin


@pytest.mark.parametrize("rollback", [True, False])
@pytest.mark.parametrize("member", ["source", "target"])
def test_replace_race(monkeypatch, rollback, member):
    with TemporaryDirectory(dir=Path.cwd()) as tmp:
        root = Path(tmp).resolve()
        journal, state, paths = bundle(root)
        real = tx.promote

        def race(source, target, displaced):
            if target == paths[0] and rollback == (source.suffix == ".bak"):
                (source if member == "source" else target).write_bytes(b"injected")
            real(source, target, displaced)

        monkeypatch.setattr(tx, "promote", race)
        if rollback:
            with pytest.raises(OSError):
                tx.publish(journal, state, lambda: (_ for _ in ()).throw(OSError()), lambda: None)
        else:
            with pytest.raises(ValueError):
                tx.publish(journal, state, lambda: None, lambda: None)
        for _ in range(2):
            with pytest.raises(ValueError):
                tx.recover(journal, root, paths[-1])
            assert journal.exists()


def test_r_route_selection_without_installations(tmp_path, monkeypatch):
    """Check route selection without launching R or reading a user profile."""
    root = tmp_path.resolve()
    config = {}
    for version in ("4.3.1", "4.6.1"):
        home = root / "R" / version
        library = root / "libraries" / version
        (home / "bin").mkdir(parents=True)
        (home / "bin" / "Rscript.exe").touch()
        library.mkdir(parents=True)
        config[version] = {"home": str(home), "library": str(library)}
    config["hub"] = {key: str(root / key) for key in ("EH7317", "EH8558")}
    target = root / r_launcher.LOCATIONS
    target.parent.mkdir(parents=True)
    target.write_text(json.dumps(config), encoding="utf-8")
    monkeypatch.setenv("R_LIBS_USER", "foreign")
    monkeypatch.setenv("R_LIBS", "foreign")
    for stage, version in {"205": "4.3.1", "205-hg19": "4.3.1",
                           "800": "4.3.1", "451": "4.6.1"}.items():
        exe, env = r_launcher.resolve(stage, root=root)
        assert exe == Path(config[version]["home"]) / "bin" / "Rscript.exe"
        assert env["R_LIBS_USER"] == config[version]["library"]
        assert not env["R_LIBS"] and not env["R_LIBS_SITE"]
        assert env["PANCANCER_R_STAGE"] == stage
    assert os.environ["R_LIBS_USER"] == "foreign"


@pytest.mark.local_r
def test_r_independent_resolution(monkeypatch):
    monkeypatch.setenv("R_LIBS", "foreign")
    monkeypatch.setenv("R_LIBS_USER", "foreign")
    for stage in r_launcher.SCRIPTS:
        exe, env = r_launcher.resolve(stage)
        version = "4.6.1" if stage == "451" else "4.3.1"
        assert exe.is_absolute() and version in str(exe)
        assert env["R_LIBS_USER"].endswith(version[:3])
        assert not env["R_LIBS"] and not env["R_LIBS_SITE"]



def test_journal_change(tmp_path):
    journal, state, paths = bundle(tmp_path)

    def overwrite():
        journal.write_bytes(b"replacement")

    with pytest.raises(ValueError, match="journal"):
        tx.publish(journal, state, lambda: None, overwrite)
    for _ in range(2):
        with pytest.raises(ValueError):
            tx.recover(journal, tmp_path, paths[-1])
        assert journal.exists()


def test_recovery_transfer_race(tmp_path, monkeypatch):
    from test_runner_completed_recovery import stale_attempt
    from pancancer_epigenetics import runner_recovery

    obj, attempt = stale_attempt(tmp_path, monkeypatch)
    review = runner_recovery.command(obj, "700", attempt)
    approval = dict(by="fixture", note="synthetic", digest=review["digest"])
    promote = tx.promote

    def interfere(source, target, displaced):
        target.write_bytes(b"foreign")
        promote(source, target, displaced)

    monkeypatch.setattr(tx, "promote", interfere)
    for _ in range(2):
        with pytest.raises(ValueError, match="Foreign recovery destination"):
            runner_recovery.command(obj, "700", attempt, authorization=approval)
        journal = obj.directory / runner_recovery.JOURNAL
        assert journal.is_file() and journal.with_suffix(".prior").read_bytes() == b"foreign"
