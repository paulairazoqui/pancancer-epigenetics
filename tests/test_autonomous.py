"""Disposable policy and runner integration. Never load a production authorization."""
import json
import os
from datetime import datetime, timezone, timedelta
from hashlib import sha256
from pathlib import Path
from types import SimpleNamespace
from uuid import uuid4

import nbformat
import pytest

from test_execution_runner import project, write_notebook, execute_cells, write_800_bundle, states
from pancancer_epigenetics import execution_runner as e, run_policy as p
from pancancer_epigenetics import notebook_800_execution as native

PAIR = "a" * 64
PACKET = {"candidates": [dict(candidate_pair="p", rna_component="x",
                             methylation_component="y", pair_sha256=PAIR)]}
PACKET["evidence_sha256"] = sha256(json.dumps(PACKET, sort_keys=True).encode()).hexdigest()


def issue(project):
    root, plan = project
    e.write_json(root / "config/definitive_execution.json", plan)
    r = e.Runner(root, plan, root / "runs", "fixture")
    r.directory.parent.mkdir(exist_ok=True)
    now = datetime.now(timezone.utc)
    policy = dict(schema=1, run="fixture", issued=now.isoformat(), owner="synthetic",
                  expires=(now + timedelta(hours=2)).isoformat(), scope=p.scope(r),
                  classification401="Synthetic classification applicability",
                  decision205=dict(schema_version=1, approved_by="synthetic",
                                   evidence_sha256=PACKET["evidence_sha256"],
                                   dispositions={PAIR: dict(status="retained_after_sex_sensitivity",
                                                            reason="fixture")}))
    path = r.directory.with_suffix(".policy.json")
    e.write_json(path, policy)
    r.open(start=True, policy_pin=e.calculate_sha256(path))
    return r


@pytest.fixture
def local(monkeypatch):
    real_manager = e.supervised_execution

    def execute(path, root, env):
        if path.parent.name[1:4] in {"205", "701", "800"}:
            env["PYTHONPATH"] = os.pathsep.join(str(Path(d).resolve()) for d in ("src", "tests"))
            return real_manager(path, root, env)
        with monkeypatch.context() as m:
            for name, value in env.items():
                if name.startswith(("PANCANCER_", "PHASE7_", "NOTEBOOK800_")):
                    m.setenv(name, value)
            m.setattr(e, "KERNEL_SESSION", uuid4().hex)
            doc = e.read_notebook(path)
            execute_cells(doc)
            e.atomic_write(path, nbformat.writes(doc) + "\n")
    monkeypatch.setattr(e, "supervised_execution", execute)


def test_real_autonomous_kernels(project, monkeypatch):
    monkeypatch.setenv("PYTHONPATH", str(Path("src").resolve()))
    project[1]["reviews"] = [100, 102]
    project[1]["notebooks"]["101"]["gates"] = ["rebuild"]
    r = issue(project)
    r.run()
    assert states(r) == ["VALIDATED"] * 3
    for row in r.state["notebooks"].values():
        folder = r.directory / row["attempts"][0]["id"]
        assert e.read_json(folder / "kernel.json")["outcome"] == "ok"
        assert len((folder / "cells.jsonl").read_text().splitlines()) == 2
    assert e.read_json(r.directory / "status.json")["state"] == "complete"


@pytest.mark.parametrize("change", ["missing", "revoked", "substitution", "plan", "source"])
def test_block_policy(project, local, change):
    r = issue(project)
    path = r.directory.with_suffix(".policy.json")
    if change == "missing":
        path.unlink()
    if change == "revoked":
        r.directory.with_suffix(".revoked").touch()
    if change == "substitution":
        path.write_bytes(path.read_bytes()+b" ")
    if change == "plan":
        r.plan["reviews"].append(100)
    if change == "source":
        write_notebook(r.root / r.paths["100"], "pass")
    with pytest.raises((PermissionError, FileNotFoundError)):
        r.run()
    assert states(r) == ["PENDING"] * 3


def test_stop_permanently(project, local):
    r = issue(project)
    write = r.root / "work/second.txt"
    with pytest.MonkeyPatch.context() as m:
        m.setattr(e, "supervised_execution", lambda *a: (_ for _ in ()).throw(RuntimeError("failure")))
        with pytest.raises(RuntimeError):
            r.run()
    with pytest.raises(ValueError):
        r.run()
    assert not write.exists() and states(r) == ["FAILED", "PENDING", "PENDING"]
    assert e.read_json(r.directory / "status.json")["state"] == "failed"


@pytest.mark.parametrize("count", [1, 3])
def test_bounded_preparation(project, local, monkeypatch, count):
    r = issue(project)
    original = r.prepare_next
    attempts = []
    def busy(n):
        if len(attempts) < count:
            attempts.append(n)
            exc = OSError("sharing violation")
            exc.winerror = 32
            raise exc
        return original(n)
    monkeypatch.setattr(r, "prepare_next", busy)
    if count == 3:
        with pytest.raises(OSError):
            r.run()
        assert states(r) == ["FAILED", "PENDING", "PENDING"]
    else:
        r.run()
        assert states(r) == ["VALIDATED"] * 3
    assert len(r.state["recovery_events"]) == min(count, 2)


@pytest.mark.parametrize("corrupt", [True, False])
def test_checkpoint(project, local, monkeypatch, corrupt):
    r = issue(project)
    def interrupt(*args):
        raise KeyboardInterrupt
    monkeypatch.setattr(r, "accept", interrupt)
    with pytest.raises(KeyboardInterrupt):
        r.run()
    assert e.read_json(r.directory / "status.json")["state"] == "interrupted"
    resumed = e.Runner(r.root, r.plan, r.directory.parent, "fixture")
    resumed.open(policy_pin=r.policy_pin)
    if corrupt:
        next(r.directory.glob("*/completed.json")).write_text("{}")
        with pytest.raises(ValueError):
            resumed.run()
        assert states(resumed) == ["FAILED", "PENDING", "PENDING"]
    else:
        resumed.run()
        assert states(resumed) == ["VALIDATED"] * 3
        assert len(resumed.state["notebooks"]["100"]["attempts"]) == 1


def stages(root, n):
    path = root / f"notebooks/phase1_synthetic/{n}_fixture.ipynb"
    cells = [nbformat.v4.new_code_cell("pass") for _ in range(77 if n == 701 else 12)]
    if n == 701:
        cells[1].source = f"""
import os
from pathlib import Path
from types import SimpleNamespace
from hashlib import sha256
RUN_OUTCOME_BLIND_CALIBRATION = os.getenv('PHASE7_701_RUN_CALIBRATION') == '1'
RUN_OBSERVED_CONNECTIVITY = os.getenv('PHASE7_701_RUN_OBSERVED') == '1'
execution = SimpleNamespace(require=lambda ok,*a: ok or 1/0, identity=lambda *a: 'c'*64)
calibration_run = 'current' if RUN_OUTCOME_BLIND_CALIBRATION else None
calibration_directory = Path({str(root)!r})/'data/processed/perturbational_hypotheses/.701-state/spec/calibration/current'
if calibration_run:
    calibration_directory.mkdir(parents=True)
    for name in ['envelope.json','report.json']:
        (calibration_directory/name).write_bytes(b'fixture')
h = sha256(b'fixture').hexdigest()
calibration_evidence = dict(run='current', envelope_sha256=h, report_sha256=h)
OBSERVED_PRIMARY_HASH='b'*64
analysis_metadata={{}}
"""
        cells[29].source = "pass\nexecution.require(\n    RUN_OBSERVED_CONNECTIVITY is True, 'guard')"
        cells[34].source = "assert RUN_RANDOMIZATION"
        cells[76].source = "assert PUBLISH_STABLE_ARTIFACTS"
    else:
        cells[1].source = f"""
import os
from pathlib import Path
from test_execution_runner import write_800_bundle
from pancancer_epigenetics import notebook_800_execution as execution
stage = os.environ['NOTEBOOK800_STAGE']
code_identity = {{execution.SCRIPT:'d'*64}}
"""
        cells[10].source = f"""
if stage == 'prepare':
    manifest = write_800_bundle(Path({str(root)!r}), os.environ['NOTEBOOK800_EXECUTION_ID'],
       'prepared', {{'context':{{'implementation':code_identity}}}}, execution.PREPARED_FILES)
    preparation_sha256 = execution.digest_file(manifest)
else:
    preparation_sha256 = os.environ['NOTEBOOK800_PREPARED_SHA256']
    normalized = Path({str(root)!r})/'data/interim/phase8/executions'/os.environ['NOTEBOOK800_EXECUTION_ID']/'normalized/completion.json'
    normalization_sha256 = execution.digest_file(normalized)
"""
    nbformat.write(nbformat.v4.new_notebook(cells=cells), path)


def test_full_order(project, local, monkeypatch):
    root, plan = project
    real = e.read_json(Path("config/definitive_execution.json"))
    plan.update(sequence=real["sequence"], reviews=real["reviews"])
    for n in plan["sequence"][3:]:
        spec = real["notebooks"].get(str(n), {})
        plan["notebooks"][str(n)] = {k: spec[k] for k in ("operator","gates","authorize") if k in spec}
        if n in (701, 800):
            stages(root, n)
            plan["notebooks"][str(n)]["kernel_evidence"] = (
                "dict(observed_sha256=OBSERVED_PRIMARY_HASH,closure_sha256=_runner_closure)" if n == 701
                else "dict(preparation_sha256=preparation_sha256, normalization_sha256=normalization_sha256)")
            continue
        code = "pass"
        if n == 205:
            code = f"""
import pandas as pd
from pancancer_epigenetics.phase2_programs import apply_sex_decision
sex_review_evidence = {PACKET!r}
approved_sex_sensitivity_summary, sex_decision_receipt = apply_sex_decision(
    pd.DataFrame(sex_review_evidence['candidates']),sex_review_evidence)
"""
            plan["notebooks"]["205"]["kernel_evidence"] = "sex_decision_receipt"
        write_notebook(root / f"notebooks/phase1_synthetic/{n}_fixture.ipynb", code)
    declarations = e.Runner(Path.cwd(), real, root / "unused", "graph")
    graph = declarations.graph(declarations.registries()[0])
    for number, (_, _, parents, _) in graph.items():
        plan["notebooks"].setdefault(number, {})["depends"] = sorted(parents)

    def normalize(cmd, cwd, env, check):
        assert cmd[-1].endswith("r_launcher") and env["NOTEBOOK800_STAGE"] == "normalize"
        write_800_bundle(root, env["NOTEBOOK800_EXECUTION_ID"], "normalized",
                         dict(prepared_sha256=env["NOTEBOOK800_PREPARED_SHA256"],
                              r_script_sha256="d"*64), native.NORMALIZED_FILES)
    monkeypatch.setattr(p, "subprocess", SimpleNamespace(run=normalize))
    r = issue(project)
    r.run()
    assert states(r) == ["VALIDATED"] * 52
    for number in ("205", "701", "800"):
        folder = r.directory / r.state["notebooks"][number]["attempts"][0]["id"]
        assert e.read_json(folder / "kernel.json")["outcome"] == "ok"
    assert len(graph) == 52
    assert all(a["policy"] == r.policy_pin for a in r.state["approvals"].values())
    assert list(r.state["notebooks"]) == list(map(str, real["sequence"]))
    r.run()
    assert all(len(row["attempts"]) == 1 for row in r.state["notebooks"].values())


def test_authenticated_skip_and_resume(tmp_path, local):
    from test_integrated_boundaries import branch_project
    legacy = branch_project(tmp_path)
    r = issue((tmp_path, legacy.plan))
    r.run()
    r.run()
    assert states(r) == ["VALIDATED", "VALIDATED", "NOT_APPLICABLE", "NOT_APPLICABLE"]
    last = e.read_json(r.directory / "status.json")
    assert set(last["skipped"]) == {"402", "800"}
    assert all(record["reason"] for record in last["skipped"].values())
    (r.root / "docs/contracts/README.md").write_text("substitution")
    with pytest.raises(ValueError):
        r.run()


def test_cache_scope_and_parent(project, local, monkeypatch):
    root, plan = project
    shared = root / "work/shared"
    shared.write_bytes(b"old")
    for n in plan["sequence"]:
        plan["notebooks"].setdefault(str(n), {})["inputs"] = ["work/shared"]
    r = issue(project)
    r.run()
    original = r.prepare
    def guarded(n, *args, **kwargs):
        result = original(n, *args, **kwargs)
        if n == "101" and os.name == "nt":
            with pytest.raises(PermissionError):
                shared.write_bytes(b"new")
        return result
    with monkeypatch.context() as patch:
        patch.setattr(r, "prepare", guarded)
        assert not r.inspect_accepted()
    if os.name == "nt":
        assert r.cache_hits > 0
    stat = shared.stat()
    shared.write_bytes(b"new")
    os.utime(shared, ns=(stat.st_atime_ns, stat.st_mtime_ns))
    assert r.inspect_accepted()
    assert states(r) == ["STALE"] * 3


def test_attempt_substitution(project, local):
    r = issue(project)
    r.run()
    r.state["notebooks"]["100"]["attempts"][0]["id"] = "r100-" + "5"*32
    with pytest.raises((OSError, ValueError)):
        r.run()
    assert states(r)[1] == "STALE"


def test_ambiguous_exit(project, monkeypatch):
    r = issue(project)
    def interrupt(*args):
        raise KeyboardInterrupt
    monkeypatch.setattr(e, "supervised_execution", interrupt)
    with pytest.raises(KeyboardInterrupt):
        r.run()
    r.open(policy_pin=r.policy_pin)
    with pytest.raises(InterruptedError):
        r.run()
    assert states(r) == ["INTERRUPTED", "PENDING", "PENDING"]
    assert e.read_json(r.directory / "status.json")["state"] == "interrupted"


def test_archive_and_revocation(project, local, monkeypatch):
    root, plan = project
    old = root / "work/old.npz"
    old.write_bytes(b"historical checkpoint")
    plan["notebooks"]["100"]["fresh"] = ["work/old.npz"]
    r = issue(project)
    accept = r.accept
    def revoke(*args):
        accept(*args)
        r.directory.with_suffix(".revoked").touch()
    monkeypatch.setattr(r, "accept", revoke)
    with pytest.raises(PermissionError):
        r.run()
    assert states(r) == ["VALIDATED", "PENDING", "PENDING"]
    saved, = r.directory.glob("*/prior/work/old.npz")
    assert saved.read_bytes() == b"historical checkpoint"


def test_monitor_no_output(project, monkeypatch):
    from pancancer_epigenetics.runner_monitor import Monitor, instrument
    import time
    r = issue(project)
    row = r.state["notebooks"]["100"]
    doc, prepared = r.prepare_next("100")
    attempt = r.start_attempt("100", row, prepared)
    row.update(state="RUNNING")
    monkeypatch.setenv(p.PIN, r.policy_pin)
    client = SimpleNamespace(nb=doc, km=None, kc=None)
    close = instrument(client, r.directory / attempt["notebook"])
    snapshots = []
    r.progress = lambda msg: snapshots.append(json.loads(msg))
    with Monitor(r, interval=0.05) as monitor:
        monitor.stage("execute", notebook="100")
        client.on_cell_execute(doc.cells[0], 0)
        time.sleep(0.5)
        client.on_cell_executed(doc.cells[0], 0, {"content": {"status": "ok"}})
        close(kernel="closed", outcome="ok")
    waiting = [s["last_kernel_observation"] for s in snapshots
               if s.get("last_kernel_observation", {}).get("response") == "awaiting reply"]
    assert len(waiting) >= 2 and waiting[0]["started"] == waiting[-1]["started"]
    assert waiting[-1]["elapsed_since_cell_start"] > waiting[0]["elapsed_since_cell_start"]
    assert all(s["index"] == 1 and s["total"] == 1 for s in waiting)
