import json
import math
from collections import defaultdict
from copy import deepcopy
from pathlib import Path
from shutil import copyfile
from statistics import median

import numpy as np
import pandas as pd
import pytest

from pancancer_epigenetics import phase7_calibration as calibration
from pancancer_epigenetics import phase7_connectivity as connectivity
from pancancer_epigenetics import phase7_execution as upstream
from pancancer_epigenetics.utils.file_checks import calculate_sha256
from test_notebook_700_execution import NotebookFixture, ROOT, run_cell as run_700_cell

CELLS = json.loads((ROOT / connectivity.NOTEBOOK_PATH).read_bytes())["cells"]


def run_cell(env, number):
    source = "".join(CELLS[number - 1]["source"])
    exec(compile(source, f"Notebook 701 cell {number}", "exec"), env)


@pytest.fixture
def fixture_factory(tmp_path, monkeypatch):
    fixtures = []

    def create(ids=("Z", "A"), **kwargs):
        fixture = NotebookFixture(tmp_path, monkeypatch, ids, **kwargs)
        fixtures.append(fixture)
        raw = json.loads(fixture.paths.raw_data_registry.read_bytes())
        directory = tmp_path / "data/raw/msigdb"
        directory.mkdir(parents=True)
        hallmark = directory / "h.all.v2026.1.Hs.symbols.gmt"
        hallmark.write_text(
            "\n".join(
                f"HALLMARK_{name}\tsynthetic\tG0\tG1"
                for name in (
                    "E2F_TARGETS",
                    "G2M_CHECKPOINT",
                    "P53_PATHWAY",
                    "APOPTOSIS",
                    "UNFOLDED_PROTEIN_RESPONSE",
                )
            ),
            encoding="utf-8",
        )
        raw["msigdb"] = {
            "provenance_mode": "file_managed",
            "canonical_dir": "data/raw/msigdb",
            "release": "v2026.1.Hs",
            "status": "supporting",
            "files": {
                hallmark.name: {
                    "role": "hallmark_gene_set_annotation",
                    "size_bytes": hallmark.stat().st_size,
                    "sha256": calculate_sha256(hallmark),
                }
            },
        }
        fixture.paths.raw_data_registry.write_bytes(upstream.canonical_json(raw))
        signatures = fixture.signatures.assign(
            is_hiq=0, tas=0.25, ss_ngene=7, cc_q75=0.4
        )
        fixture.add(upstream.LINCS_PREFIX + "primary_signature_handoff", signatures)
        for key, (producer, relative) in connectivity.OUTPUT_LOCATIONS.items():
            path = fixture.root / relative
            if path.suffix == ".json":
                path.write_text("{}", encoding="utf-8")
                shape = None
            else:
                table = pd.DataFrame({"historical": [key]})
                if path.suffix == ".parquet":
                    table.to_parquet(path, index=False)
                else:
                    table.to_csv(path, index=False)
                shape = list(table.shape)
            fixture.registry["artifacts"][key] = {
                "producer": {"type": "notebook", "path": producer},
                "path": relative,
                "phase": 7,
                "status": "frozen",
                "artifact_role": "metadata" if shape is None else "handoff",
                "shape": shape,
                "size_bytes": path.stat().st_size,
                "sha256": calculate_sha256(path),
                "inputs": connectivity.legacy_output_inputs()[key],
            }
        fixture.save_registry()
        for relative in (
            connectivity.NOTEBOOK_PATH,
            "src/pancancer_epigenetics/phase7_connectivity.py",
            calibration.SOURCE_PATH,
            calibration.CONTRACT_PATH,
            connectivity.DECISION_AMENDMENT,
        ):
            copyfile(ROOT / relative, fixture.root / relative)
        return fixture

    yield create
    for fixture in fixtures:
        fixture.cleanup()


def authenticate(fixture):
    return connectivity.load_handoff(
        fixture.root, fixture.paths.artifact_registry, fixture.paths.raw_data_registry
    )


@pytest.mark.parametrize("seconds", [7199, 7200, 7201, 14400, 86400, 5 * 86400])
def test_long_benchmark_handoff_authenticates(fixture_factory, monkeypatch, seconds):
    fixture = fixture_factory()
    env = fixture.run(benchmark=True, authorize=True, stop=56)

    class Clock:
        @staticmethod
        def perf_counter():
            return seconds

    with monkeypatch.context() as patch:
        patch.setitem(env, "time", Clock())
        patch.setitem(env, "benchmark_elapsed_start", 0)
        for cell in range(57, 63):
            run_700_cell(env, cell)
    report = env["benchmark_report"]
    assert report["current_run_resources"]["elapsed_seconds"] == seconds
    assert report["resource_envelope"]["resource_limits"] == {
        "maximum_ram_gib": 12.0,
        "maximum_temporary_storage_gib": 64.0,
    }
    fixture.publish()
    data, _, spec, ids, *_ = authenticate(fixture)
    if seconds == 7200:
        counts = data[connectivity.LINCS_IDS[1]].groupby("pert_id")["sig_id"].size()
        for invalid in (-1, float("inf"), float("nan"), "invalid"):
            malformed = deepcopy(report)
            malformed["current_run_resources"]["elapsed_seconds"] = invalid
            with pytest.raises(ValueError, match="elapsed_seconds"):
                connectivity.verify_benchmark(spec, malformed, ids, counts)
        malformed = deepcopy(report)
        malformed["gctx_block_read_probe"]["elapsed_seconds"] = seconds + 1
        with pytest.raises(ValueError, match="raw probe timing"):
            connectivity.verify_benchmark(spec, malformed, ids, counts)
        incompatible = deepcopy(report)
        limits = incompatible["resource_envelope"]["resource_limits"]
        limits["maximum_total_benchmark_wall_clock_hours"] = 2.0
        spec["engineering"]["resource_limits"] = limits
        with pytest.raises(ValueError, match="resource envelope disagrees"):
            connectivity.verify_benchmark(spec, incompatible, ids, counts)


@pytest.mark.parametrize("ids", [("Z",), ("Z", "A"), ("Z", "M", "A")])
def test_actual_published_700_handoff(fixture_factory, ids):
    fixture = fixture_factory(ids)
    with pytest.raises(ValueError, match="schema v2"):
        authenticate(fixture)
    fixture.run(benchmark=True, authorize=True)
    fixture.publish()
    fixture.cleanup()
    env = {"display": lambda value: None}
    run_cell(env, 2)
    env["Paths"] = fixture.paths
    for index in (3, 4, 5):
        run_cell(env, index)
    with pytest.raises(RuntimeError, match="authorization"):
        run_cell(env, 6)
    for index in (8, 9, 25):
        run_cell(env, index)
    assert tuple(env["PROGRAM_IDS"]) == ids
    assert env["ordered_keys"] == [(p, pert) for p in ids for pert in "ABC"]
    vector = np.arange(3 * len(ids))
    matrix = env["family_to_matrix"](vector)
    for p, program in enumerate(ids):
        for a, pert in enumerate("ABC"):
            assert env["ordered_keys"][matrix[a, p]] == (program, pert)
    np.testing.assert_array_equal(env["matrix_to_family"](matrix), vector)
    pseudo = env["generate_coupled_pseudo_weights"](5, 1)
    for indexes in env["query_stratum_row_indices"].values():
        assert sorted(map(tuple, pseudo[indexes])) == sorted(
            map(tuple, env["frozen_weight_matrix"][indexes])
        )


def test_handoff_rejects_same_shape_and_refingerprinted_report(fixture_factory):
    fixture = fixture_factory()
    fixture.run(benchmark=True, authorize=True)
    fixture.publish()
    registry = json.loads(fixture.paths.artifact_registry.read_bytes())
    path = fixture.files[upstream.QUERY_ID]
    original = path.read_bytes()
    changed = original.replace(b",1.0,", b",2.0,", 1)
    assert len(changed) == len(original) and changed != original
    path.write_bytes(changed)
    with pytest.raises(ValueError, match="byte identity"):
        authenticate(fixture)
    path.write_bytes(original)
    report_path = fixture.files[upstream.BENCHMARK_ID]
    metadata_path = fixture.files[upstream.METADATA_ID]
    report, metadata = (
        json.loads(path.read_bytes()) for path in (report_path, metadata_path)
    )
    report["execution_envelope_sha256"] = "0" * 64
    metadata["benchmark_report_fingerprint"] = upstream.fingerprint(
        "benchmark-report", report
    )
    for key, path, document in (
        (upstream.BENCHMARK_ID, report_path, report),
        (upstream.METADATA_ID, metadata_path, metadata),
    ):
        path.write_bytes(upstream.canonical_json(document))
        registry["artifacts"][key].update(
            size_bytes=path.stat().st_size, sha256=calculate_sha256(path)
        )
    fixture.paths.artifact_registry.write_bytes(upstream.canonical_json(registry))
    with pytest.raises(ValueError, match="envelopes"):
        authenticate(fixture)


def test_exact_primary_restart_and_terminal_rules(tmp_path):
    observed = np.array([[-1.0, -1.0, -1.0, -1.0, 0.0, np.nan]])
    inverse = np.array([[True, True, True, True, False, False]])
    exceedances = np.zeros((23, 1, 6), dtype=bool)
    exceedances[:20, 0, 0] = True
    exceedances[3:, 0, 1] = True
    exceedances[:19, 0, 2] = True

    def scores(ids, active):
        return np.where(exceedances[list(ids)], -1.0, -0.5)

    config = dict(h=20, bmax=23, batch_size=7, interval=11, checkpoint_id="test")
    _, partial = connectivity.run_primary(
        scores,
        observed,
        inverse,
        path=tmp_path / "restart.npz",
        interrupt_after=12,
        **config,
    )
    assert partial["active"].sum() == 4
    boundary, restarted = connectivity.run_primary(
        scores, observed, inverse, path=tmp_path / "restart.npz", **config
    )
    uninterrupted, complete = connectivity.run_primary(
        scores, observed, inverse, path=tmp_path / "full.npz", **config
    )
    assert boundary == uninterrupted == 23
    for key in complete:
        np.testing.assert_array_equal(restarted[key], complete[key])
    np.testing.assert_array_equal(complete["g"], [[20, 20, 19, 0, 0, 0]])
    np.testing.assert_array_equal(complete["L"], [[20, 23, 23, 23, 0, 0]])
    np.testing.assert_array_equal(complete["stop"], [[1, 1, 2, 2, 0, 0]])
    with pytest.raises(ValueError, match="identity"):
        connectivity.read_state(tmp_path / "full.npz", "other", set(complete))
    complete["L"][0, 0] = 19
    with pytest.raises(ValueError, match="Malformed"):
        connectivity.validate_primary_state(boundary, complete, inverse, 20, 23)
    with pytest.raises(ValueError, match="competitive"):
        connectivity.validate_competitive_state(
            3, {"g": np.full(inverse.shape, 4, dtype=np.int32)}, inverse, 10_000
        )


def test_empty_active_and_exact_stop_inside_batch(tmp_path):
    path = tmp_path / "test.npz"
    config = dict(
        h=2, bmax=5, batch_size=5, interval=10, checkpoint_id="test", path=path
    )
    observed = np.array([[-0.25]])
    active = np.ones(observed.shape, dtype=bool)

    def unexpected(*args):
        pytest.fail("Empty active family must perform no scoring")

    boundary, state = connectivity.run_primary(unexpected, observed, ~active, **config)
    assert boundary == 0 and not state["active"].any() and not path.exists()
    boundary, state = connectivity.run_primary(
        lambda ids, mask: np.full((len(ids), 1, 1), -0.25), observed, active, **config
    )
    assert boundary == 2 and state["L"].item() == 2
    assert connectivity.read_state(path, "test", set(state))[0] == 2


def test_matching_recomputes_union_demand_and_resolves_ties():
    strata = pd.DataFrame(
        {
            "gene_id": range(10),
            "stratum_id": [0, 0, 1, 1, 1, 2, 2, 3, 3, 3],
            "mad_decile": [1, 1, 2, 2, 2, 3, 3, 4, 4, 4],
            "feature_space": "landmark",
            "perturbational_mad": [1.0, 1.0, 2.0, 2.0, 2.0, 3.0, 3.0, 8.0, 8.0, 8.0],
        }
    )
    support = strata.iloc[[0, 2, 3]].copy()
    (block,) = connectivity.competitive_matching_blocks(strata, support)
    assert block["stratum_ids"] == [0, 1, 2]
    assert block["query_row_indices"] == [0, 1, 2]
    assert block["eligible_background_gene_ids"] == [1, 4, 5, 6]
    strata.loc[strata["mad_decile"].gt(2), "feature_space"] = "best inferred"
    with pytest.raises(ValueError, match="infeasible"):
        connectivity.competitive_matching_blocks(strata, support)


def add_competitive_background(fixture, *, positive=False):
    """Add BING genes outside the programs before the synthetic 700 run."""
    import h5py

    raw = json.loads(fixture.paths.raw_data_registry.read_bytes())
    gene_path = fixture.raw_files["geneinfo"]
    genes = pd.read_csv(gene_path, sep="\t")
    current = genes[genes["feature_space"].isin(["landmark", "best inferred"])]
    extra = pd.concat([current, current], ignore_index=True)
    provider_index = {int(gene_id): i for i, gene_id in enumerate(fixture.gctx_ids)}
    indexes = [provider_index[key] for key in extra["gene_id"]]
    extra["gene_id"] = np.arange(1001, 1001 + len(extra))
    extra["gene_symbol"] = [f"BG{gene}" for gene in extra["gene_id"]]
    pd.concat([genes, extra], ignore_index=True).to_csv(
        gene_path, sep="\t", index=False
    )
    matrix_path = fixture.raw_files["level5_trt_cp"]
    matrix = fixture.values
    if positive:
        matrix = np.where(matrix == 0, 0, 1).astype(np.float32)
    with h5py.File(matrix_path, "a") as store:
        for path, value in {
            "0/META/ROW/id": np.concatenate(
                [fixture.gctx_ids, extra["gene_id"].astype(str)]
            ).astype("S"),
            "0/DATA/0/matrix": np.concatenate([matrix, matrix[:, indexes]], axis=1),
        }.items():
            del store[path]
            store.create_dataset(path, data=value)
    inventory = pd.read_csv(
        fixture.files[upstream.LINCS_PREFIX + "raw_input_inventory"]
    )
    for role, path in fixture.raw_files.items():
        identity = {"size_bytes": path.stat().st_size, "sha256": calculate_sha256(path)}
        raw["lincs"]["files"][path.name].update(identity)
        for field, value in identity.items():
            inventory.loc[inventory["resource"].eq(role), field] = value
    fixture.paths.raw_data_registry.write_bytes(upstream.canonical_json(raw))
    fixture.add(upstream.LINCS_PREFIX + "raw_input_inventory", inventory)
    fixture.save_registry()


def execute_synthetic(fixture, *, stop=76, competitive_draws=None):
    env = {"display": lambda value: None}
    run_cell(env, 2)
    env.update(
        Paths=fixture.paths,
        RUN_OUTCOME_BLIND_CALIBRATION=True,
        RUN_OBSERVED_CONNECTIVITY=True,
        RUN_RANDOMIZATION=True,
    )
    if competitive_draws is not None:
        env["COMPETITIVE_DRAWS"] = competitive_draws
    for number in range(3, stop + 1):
        if CELLS[number - 1]["cell_type"] == "code":
            run_cell(env, number)
    return env


def output_path(fixture, key):
    return fixture.root / connectivity.OUTPUT_LOCATIONS[key][1]


def test_complete_all_not_evaluable_and_publication(fixture_factory, monkeypatch):
    fixture = fixture_factory(("Z", "A"))
    add_competitive_background(fixture)
    fixture.run(benchmark=True, authorize=True)
    fixture.publish()
    env = execute_synthetic(fixture)
    primary = env["primary_perturbagen_connectivity"]
    assert primary["primary_support_status"].eq("NOT_EVALUABLE").all()
    assert primary["p_conditional"].isna().all()
    assert (
        primary[["p_for_multiplicity", "q_BY_global", "q_BH_global"]].eq(1).all().all()
    )
    assert env["competitive_result"].empty
    assert set(
        ("competitive_draws", "competitive_g", "competitive_null_tail_fraction")
    ) <= set(env["competitive_result"])
    assert not env["sensitivity_connectivity"]["sensitivity_evaluable"].any()
    paths = [output_path(fixture, key) for key in connectivity.OUTPUT_IDS]
    registry = fixture.paths.artifact_registry
    before = {path: path.read_bytes() for path in [*paths, registry]}
    run_cell(env, 77)
    assert env["published_entries"] is None
    assert {path: path.read_bytes() for path in before} == before

    env["PUBLISH_STABLE_ARTIFACTS"] = True
    env["observed_reference_checks_passed"] = False
    with pytest.raises(ValueError, match="incomplete"):
        run_cell(env, 77)
    env["observed_reference_checks_passed"] = True

    from pancancer_epigenetics import publication_transaction as tx
    original = tx.promote
    failing = output_path(fixture, connectivity.OUTPUT_IDS[1])

    def fail_replace(self, target, displaced):
        if target == failing:
            raise OSError("synthetic publication fault")
        return original(self, target, displaced)

    with monkeypatch.context() as patch:
        patch.setattr(tx, "promote", fail_replace)
        with pytest.raises(OSError, match="synthetic publication fault"):
            run_cell(env, 77)
    assert {path: path.read_bytes() for path in before} == before

    run_cell(env, 77)
    assert set(env["published_entries"]) == set(connectivity.OUTPUT_IDS)
    upstream.require_identities(env["published_entries"], fixture.root)
    metadata = json.loads(paths[-1].read_bytes())
    assert set(metadata["output_identities"]) == set(connectivity.OUTPUT_IDS[:-1])
    assert metadata["closure"]["status"] == "validated"

    diagnostic_path = paths[3]
    original_diagnostics = diagnostic_path.read_bytes()
    original_registration = env["published_entries"][connectivity.OUTPUT_IDS[3]]
    run_cell(env, 77)
    assert diagnostic_path.read_bytes() == original_diagnostics
    assert env["published_entries"][connectivity.OUTPUT_IDS[3]] == original_registration

    env["analysis_metadata"]["execution_timestamp_utc"] = "synthetic restart"
    metadata_target = paths[-1]

    def fail_publication_and_restore(self, target, displaced):
        if target == registry or displaced.suffix == ".undo":
            raise OSError("synthetic restoration failure")
        return original(self, target, displaced)

    with monkeypatch.context() as patch:
        patch.setattr(tx, "promote", fail_publication_and_restore)
        with pytest.raises(RuntimeError, match="Publication interrupted"):
            run_cell(env, 77)
    recovery = metadata_target.parent / ".701-publication-recovery"
    assert (recovery / "previous" / metadata_target.name).is_file()
    assert (
        recovery / "previous" / "registry.json"
    ).read_bytes() == registry.read_bytes()
    with pytest.raises(ValueError, match="publication recovery required"):
        run_cell(env, 77)


def test_same_shape_cache_corruption_and_incomplete_marker(tmp_path):
    path = tmp_path / "bing.npy"
    np.save(path, np.ones((2, 3), dtype=np.float32))
    with pytest.raises(ValueError, match="Incomplete"):
        connectivity.verify_cache(path, "cache-id", (2, 3), "float32")
    record = connectivity.cache_record(path, "cache-id", (2, 3), "float32")
    path.with_suffix(".json").write_bytes(upstream.canonical_json(record))
    cached = connectivity.verify_cache(path, "cache-id", (2, 3), "float32")
    np.testing.assert_array_equal(cached, np.ones((2, 3)))
    del cached
    np.save(path, np.zeros((2, 3), dtype=np.float32))
    with pytest.raises(ValueError, match="BING cache content"):
        connectivity.verify_cache(path, "cache-id", (2, 3), "float32")


def test_primary_terminal_pvalues_and_all_zero():
    env = dict(
        PROGRAM_IDS=["Z", "A"],
        perturbagen_ids=["C", "D"],
        FINAL_BMAX=23,
        MC_EXCEEDANCE_TARGET=20,
        PRIMARY_BY_Q=0.05,
    )
    env["family_index"] = pd.MultiIndex.from_product(
        [env["PROGRAM_IDS"], env["perturbagen_ids"]]
    )
    run_cell(env, 2)
    env["MC_EXCEEDANCE_TARGET"] = 20
    for cell in (25, 26):
        run_cell(env, cell)
    states = ["NEGATIVE", "POSITIVE", "ZERO", "UNAVAILABLE"]
    env["primary_family"] = pd.DataFrame(
        {
            "program_id": ["Z", "Z", "A", "A"],
            "pert_id": ["C", "D", "C", "D"],
            "directional_status": states,
            "evaluability_status": ["EVALUABLE"] * 3 + ["NOT_EVALUABLE"],
        }
    )
    env.update(
        EXECUTION_SPEC_HASH="fixture",
        primary_decision=dict(decision_complete=True, sampling_complete=True),
        mc_g=np.array([[20, 20], [0, 0]]),
        mc_L=np.array([[23, 20], [23, 0]]),
        stop_code=np.array([[1, 1], [2, 0]]),
    )
    for cell in (38, 39, 40):
        run_cell(env, cell)
    primary = env["primary_perturbagen_connectivity"]
    np.testing.assert_array_equal(
        primary["p_conditional"], [20 / 23, 1 / 24, 1, np.nan]
    )
    np.testing.assert_array_equal(
        primary["p_for_multiplicity"], [20 / 23, 1 / 24, 1, 1]
    )
    env["primary_family"]["directional_status"] = "ZERO"
    env["primary_family"]["evaluability_status"] = "EVALUABLE"
    for key in ("mc_g", "mc_L", "stop_code"):
        env[key][:] = 1 if key == "stop_code" else 20
    for cell in (38, 39, 40):
        run_cell(env, cell)
    primary = env["primary_perturbagen_connectivity"]
    assert primary["primary_support_status"].eq("EVALUABLE_NOT_BY_SUPPORTED").all()
    assert (
        primary[["p_conditional", "p_for_multiplicity", "q_BY_global", "q_BH_global"]]
        .eq(1)
        .all()
        .all()
    )


@pytest.mark.parametrize(
    ("program", "status"), [("A", "EVALUABLE_NOT_BY_SUPPORTED"), ("Z", "EVALUABLE_NOT_BY_SUPPORTED")]
)
def test_observed_losses_and_scalar_batch_agreement(fixture_factory, program, status):
    fixture = fixture_factory((program,), signature_losses=True)
    add_competitive_background(fixture, positive=True)
    fixture.run(benchmark=True, authorize=True)
    fixture.publish()
    env = execute_synthetic(fixture)
    primary = env["primary_perturbagen_connectivity"].set_index("pert_id")
    assert primary.loc["A", "primary_support_status"] == status
    assert primary.loc["A", "p_conditional"] == 1
    assert primary.loc["A", "n_evaluable_cell_lines"] == 5
    assert primary.loc["A", "n_evaluable_lineages"] == 4
    assert primary.loc["B", "n_evaluable_cell_lines"] == 4
    assert primary.loc["C", "n_evaluable_lineages"] == 3
    assert primary.loc["D", "n_evaluable_signatures"] == 0
    assert np.isnan(primary.loc["D", "C_raw"])
    assert (
        primary.loc[["B", "C", "D"], "primary_support_status"].eq("NOT_EVALUABLE").all()
    )
    assert env["next_replicate_id"] == 20
    assert env["hierarchy_losses"]["signature"] == fixture.zero_norm_rows.sum()
    selected = np.zeros((4, 1), dtype=bool)
    selected[0, 0] = True
    both = env["score_primary_batch"]([0, 1], selected)
    one = env["score_primary_batch"]([0], selected)
    all_perts = env["score_primary_batch"]([0], np.ones_like(selected))
    np.testing.assert_array_equal(both[[0]], one)
    np.testing.assert_array_equal(both[0, 0], all_perts[0, 0])
    assert (
        not env["sensitivity_connectivity"]
        .query("sensitivity_type == 'is_hiq_weighted_cosine'")["sensitivity_evaluable"]
        .any()
    )
    assert (
        not env["sensitivity_connectivity"]
        .query("pert_id == 'D'")["sensitivity_evaluable"]
        .any()
    )


def test_competitive_resumes_fixed_draws_only_for_primary_support(tmp_path):
    from pancancer_epigenetics.utils.artifact_registry import _lock_artifact_registry

    checkpoint = tmp_path / "competitive.npz"
    calls = []

    def score(draw):
        calls.append(draw)
        return np.array([[-0.5 if draw % 2 == 0 else 0.0, -0.5]])

    env = {
        "execution": connectivity,
        "np": np,
        "RUN_RANDOMIZATION": False,
        "_lock_artifact_registry": _lock_artifact_registry,
        "COMPETITIVE_DRAWS": 10_000,
        "COMPETITIVE_CHECKPOINT_PATH": checkpoint,
        "competitive_checkpoint_id": "competitive-test",
        "CHECKPOINT_INTERVAL": 1000,
        "supported_mask": np.array([[True, False]]),
        "observed_matrix": np.array([[-0.5, -0.5]]),
        "score_competitive_pseudoprogram_draw": score,
    }
    with pytest.raises(ValueError, match="authorization"):
        run_cell(env, 60)
    env["RUN_RANDOMIZATION"] = True
    connectivity.write_state(
        checkpoint, "stale", 9000, {"g": np.array([[4500, 0]], dtype=np.int32)}
    )
    with pytest.raises(ValueError, match="identity"):
        run_cell(env, 60)
    connectivity.write_state(
        checkpoint,
        "competitive-test",
        9000,
        {"g": np.array([[4500, 0]], dtype=np.int32)},
    )
    run_cell(env, 60)
    assert calls == list(range(9000, 10_000))
    np.testing.assert_array_equal(env["competitive_g"], [[5000, 0]])
    assert env["competitive_next_draw"] == 10_000


def test_wtcs_enrichment_and_complete_family_multiplicity():
    env = {}
    run_cell(env, 2)
    run_cell(env, 26)
    run_cell(env, 53)
    p = np.array([0.001, 0.9, 1.0, 0.04, 0.04, 1.0, 0.9])
    m = len(p)

    def step_up(factor):
        ordered = sorted(p)
        return [
            min(
                1.0,
                min(
                    factor * value * m / rank
                    for rank, value in enumerate(ordered, 1)
                    if value >= item
                ),
            )
            for item in p
        ]

    np.testing.assert_allclose(env["adjust_bh"](p), step_up(1.0))
    np.testing.assert_allclose(
        env["adjust_by"](p), step_up(sum(1 / i for i in range(1, m + 1)))
    )
    for hit_positions, weights in (
        ([1, 2], [1.0, 1.0]),
        ([4, 1], [3.0, 5.0]),
        ([0, 5], [0.0, 4.0]),
    ):
        n = 6
        hits = dict(zip(hit_positions, weights))
        trajectory = np.cumsum(
            [
                hits[rank] / sum(weights) if rank in hits else -1 / (n - len(hits))
                for rank in range(n)
            ],
            dtype=np.float64,
        )
        (actual,), (evaluable,) = env["enrichment_score_from_hits"](
            [hit_positions], [weights], n
        )
        assert evaluable
        np.testing.assert_allclose(
            actual, trajectory[np.argmax(np.abs(trajectory))], atol=1e-15
        )


def test_calibration_gate_reuses_only_complete_compatible_evidence(
    fixture_factory, monkeypatch
):
    fixture = fixture_factory()
    add_competitive_background(fixture)
    fixture.run(benchmark=True, authorize=True)
    fixture.publish()
    env = {"display": lambda value: None}
    run_cell(env, 2)
    env.update(Paths=fixture.paths, RUN_OBSERVED_CONNECTIVITY=True)
    for i in range(3, 14):
        if CELLS[i - 1]["cell_type"] == "code":
            run_cell(env, i)
    with pytest.raises(ValueError, match="Choose compatible"):
        run_cell(env, 14)

    env.update(RUN_OUTCOME_BLIND_CALIBRATION=True, RUN_OBSERVED_CONNECTIVITY=False)
    for i in range(14, 29):
        if CELLS[i - 1]["cell_type"] == "code":
            run_cell(env, i)

    def forbidden_observed():
        pytest.fail("Outcome-blind calibration crossed the observed-scoring boundary")

    actual = upstream.phase7_uniform_permutation
    namespaces = []

    def record_namespace(n_positions, namespace, replicate_id, stratum_id):
        namespaces.append(namespace)
        return actual(n_positions, namespace, replicate_id, stratum_id)

    monkeypatch.setattr(upstream, "phase7_uniform_permutation", record_namespace)
    env["score_observed_primary"] = forbidden_observed
    with pytest.raises(ValueError, match="Observed execution"):
        run_cell(env, 30)
    assert namespaces and set(namespaces) == {3}
    directory = env["calibration_directory"]
    envelope = env["calibration_envelope"]
    summary = calibration.verify_evidence(directory, envelope)
    assert summary["run"] == directory.name
    assert not env["TEMP_BING_MATRIX_PATH"].exists()
    assert not env["PRIMARY_CHECKPOINT_PATH"].exists()
    report_path = directory / "report.json"
    original = report_path.read_bytes()
    report = json.loads(original)
    assert set(report["cases"]) == set(envelope["cases"])
    assert all(case["scalar"] == case["batched"] for case in report["cases"].values())
    assert set(summary["measurements"]) >= {"cache", "evaluability"}
    for field, value in (
        ("execution_identity", "stale implementation or inputs"),
        ("authority", "stale handoff"),
        ("environment", {}),
    ):
        with pytest.raises(ValueError, match="calibration evidence"):
            calibration.verify_evidence(directory, {**envelope, field: value})
    env.update(
        RUN_OUTCOME_BLIND_CALIBRATION=False,
        RUN_OBSERVED_CONNECTIVITY=True,
        CALIBRATION_RUN_ID=directory.name,
    )
    report_path.unlink()
    with pytest.raises(ValueError, match="calibration evidence"):
        run_cell(env, 14)
    report["measurements"].pop("evaluability")
    report_path.write_bytes(upstream.canonical_json(report) + b"\n")
    with pytest.raises(ValueError, match="calibration evidence"):
        run_cell(env, 14)
    for field in ("peak_sampled_rss_bytes", "peak_sampled_run_storage_bytes"):
        report = json.loads(original)
        report["measurements"]["cache"][field] = 10**15
        report_path.write_bytes(upstream.canonical_json(report) + b"\n")
        with pytest.raises(ValueError, match="calibration evidence"):
            run_cell(env, 14)
    for seconds in (-1, float("inf"), float("nan"), "invalid"):
        report = json.loads(original)
        report["total_elapsed_seconds"] = seconds
        # JSON permits non-finite literals by default, but canonical evidence does not.
        if isinstance(seconds, float) and not math.isfinite(seconds):
            report_path.write_text(json.dumps(report), encoding="utf-8")
        else:
            report_path.write_bytes(upstream.canonical_json(report) + b"\n")
        with pytest.raises(ValueError, match="calibration evidence"):
            calibration.verify_evidence(directory, envelope)
    report = json.loads(original)
    report["measurements"]["cache"]["seconds"] = report["total_elapsed_seconds"] + 1
    report_path.write_bytes(upstream.canonical_json(report) + b"\n")
    with pytest.raises(ValueError, match="calibration evidence"):
        calibration.verify_evidence(directory, envelope)
    for hours in (2, 4, 24, 120):
        report = json.loads(original)
        report["total_elapsed_seconds"] = hours * 3600
        report["measurements"]["cache"]["seconds"] = hours * 3600 - 60
        report_path.write_bytes(upstream.canonical_json(report) + b"\n")
        evidence = calibration.verify_evidence(directory, envelope)
        assert evidence["total_elapsed_seconds"] == hours * 3600
    run_cell(env, 14)
    env["calibration_envelope"] = {**envelope, "execution_identity": "stale"}
    with pytest.raises(ValueError, match="calibration evidence"):
        run_cell(env, 30)
    env["calibration_envelope"] = envelope

    def observed_boundary_reached():
        raise RuntimeError("Synthetic observed boundary reached")

    env["score_observed_primary"] = observed_boundary_reached
    with pytest.raises(RuntimeError, match="Synthetic observed boundary reached"):
        run_cell(env, 30)


def _reference_connectivity(
    block, experimental_keys, weights, multipliers, perturbagens
):
    output = np.full((len(perturbagens), len(multipliers)), np.nan)
    for program, (weights_column, multiplier) in enumerate(zip(weights.T, multipliers)):
        condition_scores = defaultdict(list)
        norm_w = math.sqrt(math.fsum(float(weight) ** 2 for weight in weights_column))
        for key, signature in zip(experimental_keys, block.T, strict=True):
            if not all(map(math.isfinite, signature)):
                continue
            norm_x = math.sqrt(math.fsum(float(value) ** 2 for value in signature))
            if norm_x:
                dot = math.fsum(
                    float(w) * float(x) for w, x in zip(weights_column, signature)
                )
                condition_scores[key].append(dot / (norm_w * norm_x))
        units = {key: median(scores) for key, scores in condition_scores.items()}
        for _ in range(4):
            parents = defaultdict(list)
            for key, score in units.items():
                parents[key[:-1]].append(score)
            units = {key: median(scores) for key, scores in parents.items()}
        for pert_index, pert in enumerate(perturbagens):
            output[pert_index, program] = units.get((pert,), np.nan) * multiplier
    return output


def test_actual_coupled_scoring_and_restart_at_numerical_boundary(tmp_path):
    env = {}
    run_cell(env, 2)
    weights = np.array([[4.0, -2.0], [-3.0, 5.0], [2.0, -4.0], [-1.0, 1.0]])
    multipliers = np.ones(2)
    perturbagens = ["A", "B", "C", "D"]
    delta = 2.0**-40
    values, records, keys = [], [], []
    conditions = [
        ("L0", "C0", 24, 1),
        ("L0", "C0", 24, 1),
        ("L0", "C0", 24, 2),
        ("L0", "C0", 48, 1),
        ("L0", "C1", 24, 1),
        ("L1", "C2", 24, 1),
        ("L1", "C2", 48, 2),
        ("L2", "C3", 24, 1),
        ("L3", "C4", 24, 1),
    ]
    for index, pert in enumerate(perturbagens):
        d0, d1 = [(1, -2), (-1, 2), (1, 2), (0, 0)][index]
        for i, (lineage, cell, hours, dose) in enumerate(conditions):
            keys.append((pert, lineage, cell, hours, dose))
            records.append((pert, cell, lineage, dose, "uM", hours, "h"))
            a, b = -2.0 - 0.25 * (i % 5), -4.0 - 0.125 * (i % 4)
            signature = [a, a + delta * d0, b, b + delta * d1]
            if pert == "D":
                signature = [0.0] * 4
            elif i == 1:
                signature[0] = np.nan
            values.append(signature)
    block = np.asarray(values).T.copy()
    run_cell(env, 15)
    strata = {0: np.array([0, 1]), 1: np.array([2, 3])}
    env.update(
        primary_signature_metadata=pd.DataFrame(records, columns=env["condition_keys"]),
        primary_bing_matrix=block,
        query_bing_row_indices=np.arange(4),
        frozen_weight_matrix=weights,
        frozen_weight_norms=np.linalg.norm(weights, axis=0),
        PROGRAM_IDS=["Z", "A"],
        perturbagen_ids=np.asarray(perturbagens),
        STRATUM_IDS=tuple(strata),
        query_stratum_row_indices=strata,
        RNG_NAMESPACES={"primary_conditional_null": 1},
        SIGNATURE_BLOCK_SIZE=5,
        NUMERICAL_ATOL=1e-12,
    )
    for cell in (9, 16, 17, 18, 20, 21, 22, 23, 25, 26):
        run_cell(env, cell)
    raw, norms = env["score_observed_primary"]()
    hierarchy, masks = env["aggregate_signature_scores"](raw)
    observed = hierarchy["perturbagen"] * multipliers
    env.update(query_signature_norms=norms, observed_masks=masks)
    eligible = np.isfinite(observed)
    assert eligible.sum() == 6
    reference_observed = _reference_connectivity(
        block, keys, weights, multipliers, perturbagens
    )
    np.testing.assert_allclose(observed, reference_observed, atol=1e-15, rtol=0)

    h, bmax = 7, 13
    ids = range(bmax)
    batch = env["score_primary_batch"](ids, eligible)
    scalar = np.concatenate([env["score_primary_batch"]([i], eligible) for i in ids])
    np.testing.assert_array_equal(scalar, batch)
    indicators = np.abs(batch) >= np.abs(observed)
    reference_indicators, identity_replicates = [], []
    for replicate in ids:
        pseudo = weights.copy()
        for stratum, rows in strata.items():
            seed = np.random.SeedSequence(701, spawn_key=(1, replicate, stratum))
            random = np.random.Generator(np.random.PCG64DXSM(seed))
            pseudo[rows] = weights[rows[random.permutation(len(rows))]]
        reference = _reference_connectivity(
            block, keys, pseudo, multipliers, perturbagens
        )
        reference_indicators.append(np.abs(reference) >= np.abs(reference_observed))
        if np.array_equal(pseudo, weights):
            identity_replicates.append(replicate)
            np.testing.assert_array_equal(batch[replicate], observed)
            assert indicators[replicate][eligible].all()
        active = eligible.copy()
        active[replicate % 3, :] = False
        sparse = env["score_primary_batch"]([replicate], active)[0]
        np.testing.assert_array_equal(sparse[active], batch[replicate][active])
        np.testing.assert_array_equal(
            (np.abs(sparse) >= np.abs(observed))[active], indicators[replicate][active]
        )

    gaps = (batch - observed)[:, eligible]
    assert identity_replicates
    assert np.any((gaps > 0) & (gaps < 1e-12))
    assert np.any((gaps < 0) & (gaps > -1e-12))
    np.testing.assert_array_equal(indicators, reference_indicators)

    options = dict(h=h, bmax=bmax, interval=6, checkpoint_id="constructed-boundary")
    scorer = env["score_primary_batch"]
    interrupted = tmp_path / "interrupted.npz"
    end, _ = connectivity.run_primary(
        scorer,
        observed,
        eligible,
        path=interrupted,
        batch_size=4,
        interrupt_after=3,
        **options,
    )
    assert end == 3
    executions = [
        connectivity.run_primary(
            scorer, observed, eligible, path=path, batch_size=size, **options
        )
        for path, size in (
            (interrupted, 4),
            (tmp_path / "full.npz", 4),
            (tmp_path / "scalar.npz", 1),
        )
    ]
    keys = pd.MultiIndex.from_product([env["PROGRAM_IDS"], perturbagens])
    env["family_index"] = keys
    env["primary_family"] = keys.to_frame(index=False).set_axis(
        ["program_id", "pert_id"], axis=1
    )
    env["primary_family"]["evaluability_status"] = np.where(
        eligible.T.ravel(), "EVALUABLE", "NOT_EVALUABLE"
    )
    env.update(FINAL_BMAX=bmax, MC_EXCEEDANCE_TARGET=h, EXECUTION_SPEC_HASH="fixture",
               primary_decision=dict(decision_complete=True, sampling_complete=True))
    expected = {
        "g": np.zeros_like(observed, dtype=int),
        "L": np.zeros_like(observed, dtype=int),
        "stop": np.zeros_like(observed, dtype=int),
    }
    probabilities = np.full_like(observed, np.nan)
    reasons = np.full(observed.shape, "NOT_SAMPLED", dtype=object)
    independent = np.asarray(reference_indicators)
    for a, b in zip(*np.nonzero(eligible)):
        hits = np.flatnonzero(independent[:, a, b]) + 1
        hit = len(hits) >= h
        length = hits[h - 1] if hit else bmax
        count = h if hit else len(hits)
        expected["g"][a, b], expected["L"][a, b], expected["stop"][a, b] = (
            count,
            length,
            1 if hit else 2,
        )
        probabilities[a, b] = h / length if hit else (count + 1) / (bmax + 1)
        reasons[a, b] = "H_EXCEEDANCES" if hit else "BMAX_G_LT_H"
    assert {0, 1, 2} == set(expected["stop"].ravel())
    for boundary, state in executions:
        assert boundary == expected["L"].max()
        assert not state["active"].any()
        for key, value in expected.items():
            np.testing.assert_array_equal(state[key], value)
        env.update(mc_g=state["g"], mc_L=state["L"], stop_code=state["stop"])
        run_cell(env, 38)
        out = env["primary_perturbagen_connectivity"]
        np.testing.assert_array_equal(out["p_conditional"], probabilities.T.ravel())
        np.testing.assert_array_equal(out["mc_stop_reason"], reasons.T.ravel())
