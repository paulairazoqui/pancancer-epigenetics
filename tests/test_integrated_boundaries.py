"""Independent small numerical references and real file-backed runner transitions."""
from pathlib import Path
import json

import numpy as np
import pandas as pd
import pytest

from pancancer_epigenetics import correspondence as match
from pancancer_epigenetics import phase3_reconstruction as discovery
from pancancer_epigenetics import phase7_connectivity as mc
from pancancer_epigenetics import secondary, runner_outcomes as routes
from pancancer_epigenetics import execution_runner as execution
from test_execution_runner import local_executor, publish, write_notebook


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("sparse", [False, True])
def test_signed_extremes(reverse, sparse):
    labels = np.array([f"symbol{i:03}" for i in range(61)])
    x, y = np.zeros((2, len(labels)))
    x[:2], y[:2] = [3, -2], [-3, 2]
    if not sparse:
        x[2:11], y[2:11] = -1, 1
    if reverse:
        labels, x, y = labels[::-1], x[::-1], y[::-1]

    def reference(v, k):
        return sorted(range(len(v)), key=lambda i: (-abs(v[i]), labels[i]))[:k]

    def paired(a, b, k):
        shared = set(reference(a, k)) & set(reference(b, k))
        # Exact zero has neither concordant nor discordant direction.
        return sum(int(a[i]*b[i] > 0) - int(a[i]*b[i] < 0) for i in shared)

    data = match._statistics(pd.DataFrame({"x": x}, index=labels),
                             pd.DataFrame({"y": y}, index=labels), 37)
    rng = np.random.default_rng(match.SEED)
    hits = 0
    for j in range(38):
        v = y if j == 0 else y[rng.permutation(len(y))]
        for k, name in [(4, "signed_top_loading_score_05"), (7, "signed_top_loading_score")]:
            idx = match.extremes(v[:, None], labels, k)[:, 0]
            assert idx.tolist() == reference(v, k)
            assert match.signed(x[:, None], labels, k).T @ match.signed(v[:, None], labels, k) == paired(x, v, k)
            score = np.sign(np.corrcoef(x, v)[0, 1]) * paired(x, v, k) / k
            if j == 0:
                assert data[name].item() == score
            elif k == 7:
                hits += score >= data[name].item()
    assert data["top_loading_exceedances"].item() == hits


@pytest.mark.parametrize("value", [np.nextafter(.05, 0.), .05, np.nextafter(.05, 1.)])
def test_adjacent(value):
    mask, q, _, _ = secondary.adjust([value])
    assert q[0] == value and mask[0] == (value < .05)
    assert (mc.adjust_by([value])[0] <= mc.BY_Q) == (value <= .05)
    evidence = pd.DataFrame(dict(program_id=["newA", "newB"], is_recoverable=[True, False],
        spearman_rho=[.5, np.nan], p_value=[value, np.nan], q_value=[value, np.nan],
        passes_phenotype_fdr=[value < .05, False]))
    meta = dict(n_models=2, n_components=2, ica=dict(n_recoverable=1),
                phenotype_association=dict(n_fdr_candidates=int(value < .05), fdr_threshold=.05))
    scores = pd.DataFrame(dict(ModelID=["a", "b"], newA=[1, 2], newB=[3, 1]))
    assert len(discovery.validate_discovery(scores, evidence, meta, fdr_threshold=.05)) == int(value < .05)
    evidence.loc[0, "p_value"] = np.nan
    with pytest.raises(ValueError):
        discovery.validate_discovery(scores, evidence, meta, fdr_threshold=.05)


@pytest.mark.parametrize("value", [np.nextafter(.05, 0.), .05, np.nextafter(.05, 1.)])
@pytest.mark.parametrize("direction", [-1., 0., 1.])
def test_correspondence_gate(value, direction):
    # Exact dyadic fractions exercise adjacent q values without sampling.
    numerator, denominator = float(value).as_integer_ratio()
    record = {k: 1. for k in match.METRICS}
    record.update(oriented_spearman_r=direction, signed_top_loading_score=direction)
    record.update({prefix+"exceedances": numerator-1 for prefix in match.ROUTES})
    pairs, _ = match.classify(pd.DataFrame([record]), ["axis"], ["cell"], denominator-1)
    for prefix in match.ROUTES:
        assert pairs[prefix+"empirical_q_value"].item() == value
    assert pairs.primary_fdr_supported.item() == (value < .05)
    for field in ("rank_support", "top_loading_support", "supported_pair_candidate"):
        assert pairs[field].item() == (direction > 0 and value < .05)


def test_denominators():
    p = [.01, .04, 1., .01]
    expected = [.02, .16/3, 1., .02]
    for adjusted in (discovery.bh(p), secondary.adjust(p)[1], mc.adjust_bh(p)):
        np.testing.assert_allclose(adjusted, expected, rtol=1e-15)
    np.testing.assert_allclose(mc.adjust_by(p), np.minimum(1., np.array(expected)*25/12))
    for f in (discovery.bh, secondary.adjust, mc.adjust_bh, mc.adjust_by):
        for bad in (np.nan, np.inf, -.001, 1.001):
            with pytest.raises(ValueError):
                f([.01, bad, .02])


def test_r_snapshot_launcher_identity(tmp_path):
    """R canonical() emits forward slashes even for Windows Rscript."""
    from pancancer_epigenetics import runtime_identity as rt, r_launcher
    from pancancer_epigenetics.utils.file_checks import calculate_sha256

    def fingerprint(name):
        return {"sha256": calculate_sha256(tmp_path/name)}

    for name in [*(f"docs/contracts/{x}.md" for x in rt.REQUIRED),
                 "docs/DATA_HARMONIZATION_PLAN.md", "docs/MODELING_POLICY.md",
                 "docs/TERMINOLOGY_GUIDE.md", "requirements.txt", "pyproject.toml",
                 "config/paths.yaml", "R/bin/Rscript.exe"]:
        target = tmp_path/name
        target.parent.mkdir(exist_ok=True, parents=True)
        target.write_text("fixture")
    (tmp_path/"library").mkdir()
    locations = {"4.3.1": dict(home=str(tmp_path/"R"), library=str(tmp_path/"library")),
                 "4.6.1": dict(home=str(tmp_path/"R2"), library=str(tmp_path/"library2")),
                 "hub": {k: str(tmp_path/k) for k in ("EH7317", "EH8558")}}
    execution.write_json(tmp_path/r_launcher.LOCATIONS, locations)
    exe, env = r_launcher.resolve("800", tmp_path)
    snapshot = {"launcher": exe.as_posix(), "launcher_sha256": calculate_sha256(exe),
                "locations_sha256": env["PANCANCER_R_LOCATIONS_SHA256"]}
    path = tmp_path/"config/runtime_approval.json"
    execution.write_json(path, dict(method_sha256=rt.digest(rt.methods(tmp_path, fingerprint)),
        implementation_sha256=rt.digest(rt.implementation(tmp_path, fingerprint)),
        stages={"800": dict(r=snapshot, annotations={}, rng="fixture",
                            controller="fixture", kernel="fixture")}))
    plan = dict(runtime_approval_sha256=calculate_sha256(path))
    assert rt.approval(tmp_path, plan, "800", fingerprint)["stage"]["r"] == snapshot
    exe.write_bytes(b"changed")
    with pytest.raises(ValueError, match="launcher identity"):
        rt.approval(tmp_path, plan, "800", fingerprint)


def branch_project(root):
    producer = "notebooks/phase4_synthetic/401_release.ipynb"
    contract = "docs/contracts/README.md"
    for folder in ("work", "config", "docs/contracts"):
        (root/folder).mkdir(parents=True)
    (root/contract).write_text("approved applicability")
    metadata = dict(schema="shared-transcriptomic-loading.v1", catalog_order=[],
                    consensus_program_count=0, state="no_supported_events")
    write_notebook(root/producer, publish(producer, root/"work/meta.json", json.dumps(metadata)))
    write_notebook(root/"notebooks/phase4_synthetic/402_secondary.ipynb", "raise AssertionError()")
    write_notebook(root/"notebooks/phase8_synthetic/800_external.ipynb", "raise AssertionError()")
    write_notebook(root/"notebooks/phase1_synthetic/110_qc.ipynb", "qc = True")
    entry = dict(phase=4, artifact_role="handoff", status="frozen", path="work/meta.json",
                 size_bytes=0, sha256="0"*64, shape=None,
                 producer=dict(type="notebook", path=producer), inputs=[])
    execution.write_json(root/"config/artifact_registry.json",
                         dict(schema_version=1, artifacts={"meta": entry}))
    execution.write_json(root/"config/raw_data_registry.json", {})
    rule = dict(parents=["meta"], evidence="meta", pointer=["catalog_order"],
                reason="No shared programs", contract=contract,
                consequences=["402 no secondary work", "800 no projection"])
    plan = dict(sequence=[401, 110, 402, 800], reviews=[], notebooks={
        "401": dict(registered_count=1, closure="count == 1"),
        "110": dict(closure="qc", depends=[401]),
        "402": dict(artifacts=["meta"], nonexecution={"empty_consensus": rule})},
        outcome_routes={n: [["402", "empty_consensus"]] for n in ("402", "800")})
    runner = execution.Runner(root, plan, root/"runs", "synthetic")
    runner.open(start=True)
    return runner


@pytest.mark.parametrize("change", ["contract", "receipt", "attempt", "deleted", "upstream"])
def test_file_backed_branch(tmp_path, local_executor, monkeypatch, change):
    runner = branch_project(tmp_path)
    save = runner.save

    def interrupt():
        if runner.state["notebooks"]["402"]["state"] == "NOT_APPLICABLE":
            raise KeyboardInterrupt
        save()

    lock = runner.directory.parent/"runner"
    with monkeypatch.context() as patch:
        patch.setattr(runner, "save", interrupt)
        with routes._lock_artifact_registry(lock), pytest.raises(KeyboardInterrupt):
            runner.run()
            print("Unexpected return before interrupt", {
                n: (row["state"], row.get("blocker"))
                for n, row in runner.state["notebooks"].items()
            })
    receipt, = runner.directory.glob("branch-*.json")
    stamp = receipt.stat().st_mtime_ns
    for _ in range(2):
        with routes._lock_artifact_registry(lock):
            runner.open()
            runner.run()
        rows = runner.state["notebooks"]
        assert rows["110"]["state"] == "VALIDATED"
        for n in ("402", "800"):
            assert rows[n]["state"] == "NOT_APPLICABLE"
            assert not rows[n]["attempts"] and "result" not in rows[n]
            assert rows[n]["nonexecution"]["receipt"] == execution.digest(
                routes.nonexecution(runner, "402", "empty_consensus"))
        assert receipt.stat().st_mtime_ns == stamp
    if change == "contract":
        (tmp_path/"docs/contracts/README.md").write_text("substituted")
    elif change == "receipt":
        receipt.write_text("{}")
    elif change == "deleted":
        receipt.unlink()
        with pytest.raises(ValueError, match="Missing recorded"):
            routes.nonexecution(runner, "402", "empty_consensus", issue=True)
    elif change == "upstream":
        (tmp_path/"work/meta.json").write_text("{}")
    else:
        runner.state["notebooks"]["401"]["attempts"][-1]["id"] += "-changed"
        runner.save()
        with pytest.raises(ValueError, match="recorded nonexecution"):
            routes.nonexecution(runner, "402", "empty_consensus", issue=True)
        assert list(runner.directory.glob("branch-*.json")) == [receipt]
    with routes._lock_artifact_registry(lock):
        runner.open()
        assert runner.inspect_accepted()
    assert runner.state["notebooks"]["402"]["state"] == "STALE"
    with pytest.raises((ValueError, OSError)):
        routes.nonexecution(runner, "402", "empty_consensus", issue=True)



def test_full_graph_zero_catalog(tmp_path, local_executor, monkeypatch):
    """Replay every declared edge with disposable stand-ins and real runner state."""
    root = Path(__file__).resolve().parents[1]
    plan = execution.read_json(root / "config/definitive_execution.json")
    production = execution.Runner(root, plan, tmp_path, "declarations")
    graph = production.graph(production.registries()[0])
    assert len(graph) == 52
    seed = branch_project(tmp_path)
    synthetic = seed.plan
    synthetic["sequence"] = plan["sequence"]
    synthetic["outcome_routes"] = plan["outcome_routes"]
    for n, (_, _, parents, _) in graph.items():
        spec = synthetic["notebooks"].setdefault(n, {})
        spec["depends"] = sorted(parents)
        if n not in ("401", "110", "402", "800"):
            target = tmp_path / f"notebooks/phase{n[0]}_synthetic/{n}_stage.ipynb"
            write_notebook(target, "stage_finished = True")
    decision = {"approved_by": "synthetic", "evidence_sha256": "a"*64}
    approval = tmp_path/"work/synthetic-205.json"
    execution.write_json(approval, decision)
    monkeypatch.setenv("PANCANCER_205_SEX_DECISION", str(approval))
    synthetic["notebooks"]["205"]["kernel_evidence"] = repr({"decision": decision})
    for branch, rule in plan["notebooks"]["402"]["nonexecution"].items():
        synthetic["notebooks"]["402"]["nonexecution"][branch] = {
            **rule, "parents": ["meta"], "evidence": "meta",
        }
        path = tmp_path / rule["contract"]
        if not path.exists():
            path.write_bytes((root / rule["contract"]).read_bytes())
    runner = execution.Runner(tmp_path, synthetic, tmp_path/"integrated", "all")
    runner.open(start=True)
    assert {n: g[2] for n, g in runner.graph(runner.registries()[0]).items()} == {
        n: g[2] for n, g in graph.items()}
    for _ in range(2):
        with routes._lock_artifact_registry(runner.directory.parent/"runner"):
            runner.open()
            runner.run()
        for n, row in runner.state["notebooks"].items():
            expected = "NOT_APPLICABLE" if n in plan["outcome_routes"] else "VALIDATED"
            assert row["state"] == expected, (n, row.get("blocker"))
            assert len(row["attempts"]) == int(expected == "VALIDATED")



def test_zero_catalog_native_kernels(tmp_path):
    runner = branch_project(tmp_path)
    for _ in range(2):
        with routes._lock_artifact_registry(runner.directory.parent/"runner"):
            runner.open()
            runner.run()
        rows = runner.state["notebooks"]
        for n in ("401", "110"):
            assert rows[n]["state"] == "VALIDATED", rows[n].get("blocker")
            assert len(rows[n]["attempts"]) == 1
        for n in ("402", "800"):
            assert rows[n]["state"] == "NOT_APPLICABLE"
            assert not rows[n]["attempts"] and "result" not in rows[n]
        evidence = routes.nonexecution(runner, "402", "empty_consensus")
        assert execution.digest(evidence) == rows["800"]["nonexecution"]["receipt"]


def test_empty_perturbagens_file_backed(tmp_path):
    """Exercise real 110 paths, locks and receipts up to the 800 operator gate."""
    from pancancer_epigenetics import phase7_execution as upstream

    project = branch_project(tmp_path)
    root = tmp_path
    metadata = dict(schema="shared-transcriptomic-loading.v1", catalog_order=["new"],
                    consensus_program_count=1, state="constructed")
    producer = project.paths["401"]
    write_notebook(root / producer, publish(producer, root/"work/meta.json", json.dumps(metadata)))
    registry = execution.read_json(project.artifacts)
    tables = {}
    for name, cols in {
        "primary_signature_handoff": "sig_id gctx_signature_index cell_iname cell_lineage qc_pass context_category pert_time pert_time_unit pert_dose pert_dose_unit",
        "primary_perturbagen_coverage": "n_signatures n_cell_lines n_lineages",
        "primary_compound_annotation": "inchi_key canonical_smiles moa target",
    }.items():
        key = upstream.LINCS_PREFIX + name
        notebook, relative = upstream.INPUT_LOCATIONS[key]
        tables[relative] = ["pert_id", *cols.split()]
        registry["artifacts"][key] = dict(
            phase=1, artifact_role="handoff", status="frozen", path=relative,
            size_bytes=0, sha256="0"*64, shape=[0, len(tables[relative])],
            producer=dict(type="notebook", path=notebook), inputs=[])
    execution.write_json(project.artifacts, registry)
    (root / project.paths["110"]).rename(root / "work/qc-template.ipynb")
    write_notebook(root / notebook, f"""
import pandas as pd
from pathlib import Path
from pancancer_epigenetics.utils.artifact_registry import refresh_notebook_artifacts
root = Path({str(root)!r})
outputs = {{}}
for rel, cols in {tables!r}.items():
    path = root / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    frame = pd.DataFrame(columns=cols)
    if path.suffix == ".parquet":
        frame.to_parquet(path, index=False)
    else:
        frame.to_csv(path, index=False)
    outputs[path] = list(frame.shape)
count = refresh_notebook_artifacts({notebook!r}, outputs, registry_path=root/"config/artifact_registry.json", root=root)
""")
    stages = ["700", "701", "702", "703"]
    for n in stages:
        write_notebook(root / f"notebooks/phase7_synthetic/{n}_stage.ipynb", "raise AssertionError()")
    external = root / project.paths["800"]
    template, = (Path(__file__).resolve().parents[1]/"notebooks").glob("*/800_*.ipynb")
    external.write_bytes(template.read_bytes())
    plan = project.plan
    plan["sequence"] = [401, 110, 700, 701, 702, 703, 800]
    keys = sorted(set(registry["artifacts"]) - {"meta"})
    plan["notebooks"]["110"] = dict(depends=[401], registered_count=3, closure="count == 3")
    plan["notebooks"]["700"] = dict(artifacts=keys, nonexecution=dict(
        empty_perturbagens=dict(parents=keys, evidence=upstream.LINCS_PREFIX+"primary_perturbagen_coverage",
            pointer=["pert_id"], reason="No eligible perturbagens", contract="docs/contracts/README.md",
            consequences=[n+" no connectivity" for n in stages])))
    plan["notebooks"]["800"] = dict(depends=[401], operator=True, instructions="Prepare external cohort")
    plan["outcome_routes"] = {n: [["700", "empty_perturbagens"]] for n in stages}
    runner = execution.Runner(root, plan, root/"coverage", "empty")
    runner.open(start=True)
    for _ in range(2):
        with routes._lock_artifact_registry(runner.directory.parent / "runner"):
            runner.open()
            runner.run()
        rows = runner.state["notebooks"]
        persisted = execution.read_json(runner.record)["notebooks"]
        for number in ("401", "110"):
            assert persisted[number] == rows[number], number
            print("transition", number, rows[number]["state"], rows[number].get("blocker"),
                  [a.get("id") for a in rows[number]["attempts"]])
        assert rows["401"]["state"] == "VALIDATED", rows["401"]
        assert rows["110"]["state"] == "VALIDATED", rows["110"].get("blocker")
        for n in stages:
            assert rows[n]["state"] == "NOT_APPLICABLE", rows[n].get("blocker")
        assert rows["800"]["state"] == "AWAITING_OPERATOR", rows["800"].get("blocker")
        assert routes.nonexecution(runner, "700", "empty_perturbagens")["numerical_work"] is False
    (root / relative).write_bytes(b"substitution")
    with routes._lock_artifact_registry(runner.directory.parent/"runner"):
        assert runner.inspect_accepted()
    assert all(runner.state["notebooks"][n]["state"] == "STALE" for n in stages)

