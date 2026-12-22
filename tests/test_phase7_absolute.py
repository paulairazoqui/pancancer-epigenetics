"""Small deterministic D05/D06/D08 fixtures. No production inputs."""
from contextlib import ExitStack, nullcontext
from pathlib import Path
from types import SimpleNamespace
import json

import numpy as np
import pandas as pd
import pytest

from pancancer_epigenetics import phase7_connectivity as mc
from pancancer_epigenetics import phase7_execution as upstream
from pancancer_epigenetics import runner_outcomes
from test_notebook_110_publication import files, run_cells
from test_notebook_700_execution import setup_notebook
from test_notebook_701_execution import run_cell


def test_signed_cancellation_before_magnitude():
    env = dict(np=np, execution=mc)
    run_cell(env, 17)
    x = np.array([[-1., .5, -.5], [1., .5, -.5], [np.nan]*3])
    for groups in ([0, 1, 2],)*4 + ([0, 0, 0],):
        plan = env["build_median_reduction_plan"](groups)
        x, valid = env["apply_median_reduction"](x, np.isfinite(x), *plan)
    np.testing.assert_array_equal(x, [[0, .5, -.5]])
    np.testing.assert_array_equal(mc.descriptive_sign(x), [["ZERO", "POSITIVE", "NEGATIVE"]])
    assert mc.absolute_hits(-x, x).all()


def test_both_signs_and_zero_identical_after_reversal(tmp_path):
    scores = np.array([[.75, -.75, 0., .4]])
    eligible = np.array([[True, True, True, False]])
    null = np.resize([-.75, .75, 0., -.5], 43)
    for sign in (-1, 1):
        for batch in (1, 7, 23):
            _, state = mc.run_primary(
                lambda ids, active: np.broadcast_to(sign*null[list(ids), None, None], (len(ids), 1, 4)),
                sign*scores, eligible, h=20, bmax=43, batch_size=batch, interval=13,
                path=tmp_path/f"{sign}.{batch}", checkpoint_id="absolute",
            )
            np.testing.assert_array_equal(state["L"], [[38, 38, 20, 0]])
            np.testing.assert_array_equal(state["g"], [[20, 20, 20, 0]])
            lo, hi = mc.terminal_bounds(state["g"], state["L"], state["stop"], state["active"], 20, 43)
            np.testing.assert_array_equal(lo, [20/38, 20/38, 1., 1.])
            np.testing.assert_array_equal(lo, hi)
    with np.load(tmp_path/"1.7") as data:
        old = dict(data)
    header = json.loads(old["record"].tobytes())
    del header["statistic"]
    old["record"] = np.frombuffer(json.dumps(header).encode(), np.uint8)
    np.savez(tmp_path/"legacy", **old)
    with pytest.raises(ValueError, match="Incompatible"):
        mc.read_state(tmp_path/"legacy.npz", "absolute", set(state))


def test_competitive_signed_ties_and_coverage_loss(tmp_path):
    env = {}
    run_cell(env, 2)
    env.update(
        RUN_RANDOMIZATION=True, COMPETITIVE_DRAWS=3,
        COMPETITIVE_CHECKPOINT_PATH=tmp_path/"competitive",
        competitive_checkpoint_id="small", CHECKPOINT_INTERVAL=2,
        supported_mask=np.array([[True, True, False]]),
        observed_matrix=np.array([[.5, -.5, .1]]),
        score_competitive_pseudoprogram_draw=lambda i: np.array([[-.5, .5 if i else .25, 1.]]),
    )
    run_cell(env, 60)
    np.testing.assert_array_equal(env["competitive_g"], [[3, 2, 0]])
    env.update(
        query_gene_ids=[1], competitive_blocks=[], frozen_weight_matrix=np.ones((1, 3)),
        supported_signature_indices=[0], supported_pert_union=np.array([True]),
        perturbagen_ids=["P"], level_to_perturbagen={"cell_line":[0], "lineage":[0]},
        score_weighted_gene_subset=lambda *args: (None, None),
        aggregate_active_batch_to_perturbagen=lambda *args: (
            {}, {level:np.ones((1, 3),bool) for level in ("cell_line","lineage")}),
        PRIMARY_MIN_CELL_LINES=5, PRIMARY_MIN_LINEAGES=4,
    )
    env["level_to_perturbagen"] = {k:np.array(v) for k,v in env["level_to_perturbagen"].items()}
    run_cell(env, 59)
    with pytest.raises(ValueError, match="loses required coverage"):
        env["score_competitive_pseudoprogram_draw"](0)


def test_recheck_primary_gate(setup_notebook):
    assert upstream.PRIMARY_COVERAGE == (5, 4)
    fixture = setup_notebook(("new",), signature_losses=True)
    build = fixture.run()["build_primary_family"]
    signatures, counts = fixture.signatures, fixture.coverage
    for bad in (signatures.assign(qc_pass=0), signatures.assign(context_category="other"),
                signatures.assign(sig_id="X"), signatures.assign(pert_time=np.nan)):
        with pytest.raises(ValueError):
            build(fixture.ids, bad, counts)
    with pytest.raises(ValueError):
        build(fixture.ids, signatures, counts.assign(n_lineages=3))
    assert build(fixture.ids, signatures.iloc[:0], counts.iloc[:0]) == ((), [])


def test_empty_110_roundtrip_and_receipts(files, tmp_path, monkeypatch):
    files.inputs(["Z"])
    files.audit()
    files.prepare_publication()
    env = files.env
    env.update(
        primary_complete_condition_signatures=env["primary_analysis_signatures"].iloc[:4],
        lincs_compoundinfo=env["primary_compoundinfo"],
        metadata_definitions={"siginfo": pd.DataFrame({"Field Name": ["nsample"]})},
        display=lambda *args: None,
    )
    run_cells(env, 52, 53, 55, 56, 57, 58, 59, 60, 61, 62, 64, 66, 67, 68, 69)
    assert env["primary_analysis_signatures"].empty and env["final_primary_coverage"].empty
    tables = env["build_primary_candidates"]()
    env["validate_primary_candidates"](tables)
    plan = json.loads(Path("config/definitive_execution.json").read_bytes())
    spec = plan["notebooks"]
    records = {}
    for key, table in tables.items():
        if key == env["INVENTORY_ID"]:
            continue
        producer, rel = upstream.INPUT_LOCATIONS[key]
        path = tmp_path / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        if path.suffix == ".csv":
            table.to_csv(path, index=False)
        else:
            table.to_parquet(path, index=False)
        env["verify_staged_candidate"](path, table)
        import hashlib
        records[key] = dict(path=rel, producer=dict(type="notebook", path=producer),
                            shape=list(table.shape), size_bytes=path.stat().st_size,
                            sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    runner = SimpleNamespace(
        directory=tmp_path, root=tmp_path, plan=plan,
        raw=tmp_path/"raw", artifacts=tmp_path/"registry", record=tmp_path/"record",
        spec=spec.get, open=lambda:None, pin=ExitStack, registries=lambda:({}, {}),
        fingerprint=lambda key:{"contract":key},
    )
    monkeypatch.setattr(runner_outcomes, "_lock_artifact_registry", lambda path:nullcontext())
    monkeypatch.setattr(runner_outcomes, "read_guard", lambda path:nullcontext())
    for number, branch in [("402","empty_connectivity"), ("700","empty_perturbagens")]:
        rule = spec[number]["nonexecution"][branch]
        parents = {k:records.get(k, {}) for k in rule["parents"]}
        if number == "402":
            (tmp_path/"metadata").write_text('{"catalog_order":[]}')
            parents[rule["evidence"]] = dict(path="metadata", producer={"type":"notebook"})
        runner.state = {"notebooks":{number:{"state":"PENDING"}}}
        runner.graph = lambda registry:{number:(None,None,[])}
        runner.prepare = lambda *args:(None,{"inputs":{"registered":parents}})
        result = runner_outcomes.nonexecution(runner, number, branch, issue=True)
        assert result == runner_outcomes.nonexecution(runner, number, branch)
        assert not result["numerical_work"] and result["status"] == "NOT_APPLICABLE"
        if number == "402":
            (tmp_path/"metadata").write_text('{"catalog_order":["X"]}')
        else:
            (tmp_path/parents[rule["evidence"]]["path"]).write_bytes(b"pert_id\nX\n")
        with pytest.raises(ValueError):
            runner_outcomes.nonexecution(runner, number, branch)



def test_singleton_calibration_keeps_scientific_cap(tmp_path):
    from pancancer_epigenetics import phase7_calibration as cal

    budget = upstream.by_rank1_budget(1)
    assert budget["final_bmax"] == 19
    spec = {
        "benchmark": {
            "batched_replicate_ids": list(range(20)),
            "cases": {"one": dict(active_hypotheses=1, active_perturbagens=1,
                                  distinct_signatures_scored=5)},
        },
        "sequential_monte_carlo": dict(exceedance_target_h=20, final_bmax=19),
        "rng": {"namespaces": upstream.RNG_NAMESPACES},
    }
    report = dict(execution_fingerprint="synthetic", execution_envelope_sha256="fixture",
                  resource_envelope=dict(namespace=3, null_batch_size=20,
                                         checkpoint_interval_replicates=1000, batched_case="one"))
    envelope = cal.make_envelope(Path.cwd(), "singleton", {}, spec, report)
    assert envelope["timing_cap"] == 20 and envelope["bmax"] == 19
    results = []
    run = SimpleNamespace(directory=tmp_path, envelope=envelope,
                          envelope_bytes=upstream.canonical_json(envelope),
                          measure=lambda label:nullcontext(lambda:None),
                          finish=lambda cases, restart:results.append((cases, restart)))
    def scores(ids, active):
        return np.array([.25 if i % 2 else -.25 for i in ids]).reshape(-1,1,1)
    cal.calibrate(run, scores, [range(5)], 1)
    cases, restart = results.pop()
    assert cases["one"]["scalar"] == restart["sequence"]
    assert restart["sequence"]["replicates"] == list(range(20))
    end, state = mc.run_primary(
        scores, np.array([[.25]]), np.array([[True]]), h=20, bmax=19, batch_size=20,
        interval=1000, checkpoint_id="singleton", path=tmp_path/"independent",
        decision_policy=mc.REFERENCE_FULL_SAMPLING,
    )
    assert end == 19 and state["stop"].item() == 2 and state["g"].item() == 19

