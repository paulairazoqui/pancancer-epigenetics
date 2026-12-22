"""Bounded dispatch, projection and portable runtime integration."""
from contextlib import ExitStack, nullcontext
import hashlib
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from pancancer_epigenetics import execution_runner, r_launcher, runner_outcomes as routes
from pancancer_epigenetics import notebook_800_execution as external


def fixture(tmp_path, monkeypatch, k):
    plan = json.loads(Path("config/definitive_execution.json").read_bytes())
    spec = plan["notebooks"]
    records, graph = {}, {}
    rows = {n: dict(state="PENDING", attempts=[]) for n in spec}
    for anchor, branch, source in (("402", "empty_consensus", "401"),
                                    ("700", "empty_perturbagens", "110")):
        rule = spec[anchor]["nonexecution"][branch]
        records.update({key: {} for key in rule["parents"] if key not in records})
        records[rule["evidence"]] = dict(path=source, producer=dict(type="notebook"), shape=[1, 1])
        graph[anchor] = (None, rule["parents"], [source])
        graph[source] = (None, [], [])
        rows[source].update(state="VALIDATED", result=dict(registered=records),
                            attempts=[dict(id=source, accepted=dict(inputs=dict(registered={})))])
    info = dict(schema="shared-transcriptomic-loading.v1", consensus_program_count=k,
                catalog_order=[f"local-{j}" for j in range(k)],
                state="constructed" if k else "no_supported_events")
    (tmp_path / "401").write_text(json.dumps(info))
    monkeypatch.setattr(routes, "_lock_artifact_registry", lambda p: nullcontext())
    monkeypatch.setattr(routes, "read_guard", lambda p: nullcontext())
    return SimpleNamespace(
        plan=plan, directory=tmp_path, root=tmp_path, definitive=False,
        artifacts=tmp_path/"registry", raw=tmp_path/"raw", record=tmp_path/"state",
        state=dict(notebooks=rows), spec=spec.get, pin=ExitStack, save=lambda: None,
        registered=lambda e: e, registries=lambda: (records, {}), graph=lambda a: graph,
        fingerprint=lambda name: dict(sha256=hashlib.sha256(Path(name).read_bytes()).hexdigest()),
        recovery=lambda n: None,
        prepare=lambda n, *_: (None, dict(inputs=dict(registered={i: records[i] for i in graph[n][1]}))),
    )


@pytest.mark.parametrize("k", [0, 1, 2, 4])
def test_dispatch_and_reuse(tmp_path, monkeypatch, k):
    runner = fixture(tmp_path, monkeypatch, k)
    rows = runner.state["notebooks"]
    assert not routes.dispatch(runner, "110", rows["110"])
    assert not routes.dispatch(runner, "113", rows["113"])
    for n in runner.plan["outcome_routes"]:
        assert routes.dispatch(runner, n, rows[n]) == (k == 0)
        if not k:
            assert rows[n]["state"] == "NOT_APPLICABLE" and "result" not in rows[n]
            path = tmp_path / ("branch-" + rows[n]["nonexecution"]["receipt"] + ".json")
            stamp = path.stat().st_mtime_ns
            assert routes.dispatch(runner, n, rows[n], verify=True)
            assert path.stat().st_mtime_ns == stamp
    if not k:
        assert len(list(tmp_path.glob("branch-*.json"))) == 3
        path.write_text("{}")
        with pytest.raises(ValueError):
            routes.dispatch(runner, n, rows[n], verify=True)
        rows["401"]["attempts"][0]["id"] = "another-attempt"
        with pytest.raises(FileNotFoundError):
            routes.dispatch(runner, "402", rows["402"], verify=True)


@pytest.mark.parametrize("defect", ["failed", "stale", "missing", "attempted", "mismatch"])
def test_reject_bad_evidence(tmp_path, monkeypatch, defect):
    runner = fixture(tmp_path, monkeypatch, 0)
    rows = runner.state["notebooks"]
    if defect == "failed":
        rows["401"]["state"] = "FAILED"
    elif defect == "stale":
        rows["401"]["attempts"][0]["accepted"] = {}
    elif defect == "missing":
        (tmp_path/"401").unlink()
    elif defect == "attempted":
        rows["800"]["attempts"].append({})
    else:
        info = json.loads((tmp_path/"401").read_bytes())
        info["consensus_program_count"] = 3
        (tmp_path/"401").write_text(json.dumps(info))
    with pytest.raises((ValueError, FileNotFoundError)):
        routes.dispatch(runner, "800", rows["800"])
    assert not list(tmp_path.glob("branch-*.json"))


@pytest.mark.parametrize("k", [1, 2, 4])
def test_projection(k):
    x = np.array([[1., 3., 5.], [5., 3., 1.]])
    weights = np.tile([[0.6], [-0.8]], (1, k))
    z = external.standardize(x, 1, ["a", "b"], "gene expression").T
    scores = external.standardize(z @ weights, 0, list(range(k)), "program score")
    np.testing.assert_allclose(scores, np.tile([[-1.], [0.], [1.]], (1, k)))


def test_locations(tmp_path, monkeypatch):
    monkeypatch.setenv("R_LIBS_USER", "foreign")
    cfg = {}
    for v in ("4.3.1", "4.6.1"):
        home = tmp_path/v
        (home/"bin").mkdir(parents=True)
        (home/"bin/Rscript.exe").write_bytes(b"fixture")
        lib = tmp_path/v[:3]
        lib.mkdir()
        cfg[v] = dict(home=str(home), library=str(lib))
    cfg["hub"] = {k: str(tmp_path/k) for k in ("EH7317", "EH8558")}
    path = tmp_path/r_launcher.LOCATIONS
    path.parent.mkdir()
    path.write_text(json.dumps(cfg))
    for stage in r_launcher.SCRIPTS:
        exe, env = r_launcher.resolve(stage, tmp_path)
        version = "4.6.1" if stage == "451" else "4.3.1"
        assert exe == tmp_path/version/"bin/Rscript.exe"
        assert env["R_LIBS_USER"] == cfg[version]["library"]
        assert not env["R_LIBS_SITE"] and not env["R_LIBS"]
    cfg["hub"]["EH7317"] += ".changed"
    path.write_text(json.dumps(cfg))
    assert r_launcher.resolve(stage, tmp_path)[1]["PANCANCER_R_LOCATIONS_SHA256"] != env["PANCANCER_R_LOCATIONS_SHA256"]
    cfg["4.3.1"]["library"] = cfg["4.6.1"]["library"]
    path.write_text(json.dumps(cfg))
    with pytest.raises(ValueError):
        r_launcher.resolve("205", tmp_path)



def test_run_skips_before_gates_and_persists(tmp_path, monkeypatch):
    runner = fixture(tmp_path, monkeypatch, 0)
    runner.order = list(runner.plan["outcome_routes"])
    runner.inspect_accepted = lambda: False
    runner.invalidate_operator_attempt = lambda: False
    runner.save = lambda: execution_runner.write_json(runner.record, runner.state)
    runner.write_execution_report = lambda: None
    execution_runner.Runner.run(runner)
    runner.state = execution_runner.read_json(runner.record)
    assert all(runner.state["notebooks"][n]["state"] == "NOT_APPLICABLE" for n in runner.order)
    recorded = runner.record.read_bytes()
    execution_runner.Runner.run(runner)
    assert runner.record.read_bytes() == recorded


def test_empty_perturbagen_dispatch(tmp_path, monkeypatch):
    from pancancer_epigenetics import phase7_execution as upstream
    import pandas as pd

    runner = fixture(tmp_path, monkeypatch, 2)
    rows = runner.state["notebooks"]
    records = runner.registries()[0]
    for name, fields in [
        ("primary_signature_handoff", "sig_id gctx_signature_index cell_iname cell_lineage qc_pass context_category pert_time pert_time_unit pert_dose pert_dose_unit"),
        ("primary_perturbagen_coverage", "n_signatures n_cell_lines n_lineages"),
        ("primary_compound_annotation", "inchi_key canonical_smiles moa target"),
    ]:
        key = upstream.LINCS_PREFIX + name
        producer, rel = upstream.INPUT_LOCATIONS[key]
        path = tmp_path/rel
        path.parent.mkdir(parents=True, exist_ok=True)
        frame = pd.DataFrame(columns=["pert_id", *fields.split()])
        if path.suffix == ".parquet":
            frame.to_parquet(path, index=False)
        else:
            frame.to_csv(path, index=False)
        records[key] = dict(path=rel, producer=dict(type="notebook", path=producer),
                            size_bytes=path.stat().st_size, shape=list(frame.shape),
                            sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    for n in ("700", "701", "702", "703"):
        assert routes.dispatch(runner, n, rows[n])
        assert rows[n]["nonexecution"]["branch"] == "empty_perturbagens"
        assert routes.dispatch(runner, n, rows[n], verify=True)
    assert not routes.dispatch(runner, "800", rows["800"])
    path.write_bytes(b"")
    with pytest.raises(ValueError):
        routes.dispatch(runner, "701", rows["701"], verify=True)


def test_location_approval_rejected_before_process(tmp_path, monkeypatch):
    cfg = json.loads(Path(r_launcher.LOCATIONS).read_bytes())
    home = tmp_path/"R"
    (home/"bin").mkdir(parents=True)
    (home/"bin/Rscript.exe").write_bytes(b"test")
    lib = tmp_path/"library"
    lib.mkdir()
    cfg["4.3.1"] = dict(home=str(home), library=str(lib))
    (tmp_path/"config").mkdir()
    (tmp_path/r_launcher.LOCATIONS).write_text(json.dumps(cfg))
    for rel in (r_launcher.SCRIPTS["800"], "r/runtime_identity.R"):
        script = tmp_path/"scripts"/rel
        script.parent.mkdir(parents=True, exist_ok=True)
        script.write_bytes(b"dummy")
    manifest = tmp_path/"config/runtime_approval.json"
    manifest.write_text(json.dumps(dict(stages={"800": dict(r=dict(locations_sha256="a"*64))})))
    (tmp_path/"config/definitive_execution.json").write_text(json.dumps(
        dict(runtime_approval_sha256=hashlib.sha256(manifest.read_bytes()).hexdigest())))
    monkeypatch.setattr(r_launcher.subprocess, "run", lambda *a, **k: pytest.fail("R started"))
    with pytest.raises(ValueError, match="Changed R locations"):
        r_launcher.invoke(tmp_path, "800")

