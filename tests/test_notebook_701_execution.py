import json
from pathlib import Path
from shutil import copyfile

import numpy as np
import pandas as pd
import pytest

from pancancer_epigenetics import phase7_connectivity as connectivity
from pancancer_epigenetics import phase7_execution as upstream
from pancancer_epigenetics.utils.file_checks import calculate_sha256
from test_notebook_700_execution import NotebookFixture, ROOT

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
                "artifact_role": "data",
                "shape": shape,
                "size_bytes": path.stat().st_size,
                "sha256": calculate_sha256(path),
                "inputs": [],
            }
        fixture.save_registry()
        for relative in (
            connectivity.NOTEBOOK_PATH,
            "src/pancancer_epigenetics/phase7_connectivity.py",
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


def execute_synthetic(fixture, *, stop=76):
    env = {"display": lambda value: None}
    run_cell(env, 2)
    env.update(
        Paths=fixture.paths, RUN_OBSERVED_CONNECTIVITY=True, RUN_RANDOMIZATION=True
    )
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

    original = Path.replace
    failing = output_path(fixture, connectivity.OUTPUT_IDS[1])

    def fail_replace(self, target):
        if target == failing and self.name == failing.name:
            raise OSError("synthetic publication fault")
        return original(self, target)

    with monkeypatch.context() as patch:
        patch.setattr(Path, "replace", fail_replace)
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

    def fail_publication_and_restore(self, target):
        if target == metadata_target:
            raise OSError("synthetic restoration failure")
        return original(self, target)

    with monkeypatch.context() as patch:
        patch.setattr(Path, "replace", fail_publication_and_restore)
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


def test_primary_terminal_pvalues_and_all_non_inverse():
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
    states = ["INVERSE", "INVERSE", "NON_INVERSE", "NOT_EVALUABLE"]
    env["primary_family"] = pd.DataFrame(
        {
            "program_id": ["Z", "Z", "A", "A"],
            "pert_id": ["C", "D", "C", "D"],
            "directional_status": states,
            "evaluability_status": ["EVALUABLE"] * 3 + ["NOT_EVALUABLE"],
        }
    )
    env.update(
        mc_g=np.array([[20, 0], [0, 0]]),
        mc_L=np.array([[23, 0], [23, 0]]),
        stop_code=np.array([[1, 0], [2, 0]]),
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
    env["primary_family"]["directional_status"] = "NON_INVERSE"
    env["primary_family"]["evaluability_status"] = "EVALUABLE"
    for key in ("mc_g", "mc_L", "stop_code"):
        env[key][:] = 0
    for cell in (38, 39, 40):
        run_cell(env, cell)
    primary = env["primary_perturbagen_connectivity"]
    assert primary["primary_support_status"].eq("NON_INVERSE").all()
    assert (
        primary[["p_conditional", "p_for_multiplicity", "q_BY_global", "q_BH_global"]]
        .eq(1)
        .all()
        .all()
    )


@pytest.mark.parametrize(
    ("program", "status"), [("A", "NON_INVERSE"), ("Z", "INVERSE_NOT_BY_SUPPORTED")]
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
    assert np.isnan(primary.loc["D", "C_RL"])
    assert (
        primary.loc[["B", "C", "D"], "primary_support_status"].eq("NOT_EVALUABLE").all()
    )
    assert env["next_replicate_id"] == (0 if program == "A" else 20)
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
        "observed_rl_matrix": np.array([[-0.5, -0.5]]),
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
