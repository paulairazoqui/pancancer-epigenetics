import ast
import json
from decimal import Decimal
from math import fsum
from pathlib import Path
from shutil import copyfile
from types import SimpleNamespace

import h5py
import numpy as np
import pandas as pd
import pytest

from pancancer_epigenetics import phase7_execution as execution
from pancancer_epigenetics.utils import artifact_registry
from pancancer_epigenetics.utils.file_checks import calculate_sha256

ROOT = Path(__file__).resolve().parents[1]
NOTEBOOK = ROOT / execution.NOTEBOOK_PATH
CELLS = json.loads(NOTEBOOK.read_bytes())["cells"]
PRODUCER_CELLS = json.loads((ROOT / execution.LINCS_PRODUCER).read_bytes())["cells"]


def run_cell(env, number):
    code = "".join(CELLS[number - 1]["source"])
    exec(compile(code, f"{NOTEBOOK.name}:cell {number}", "exec"), env)


def functions(env, numbers, cells=CELLS):
    for number in numbers:
        tree = ast.parse("".join(cells[number - 1]["source"]))
        selected = ast.Module(
            body=[node for node in tree.body if isinstance(node, ast.FunctionDef)],
            type_ignores=[],
        )
        exec(compile(selected, f"definitions:cell {number}", "exec"), env)


class NotebookFixture:
    def __init__(self, root, monkeypatch, ids):
        self.root = root
        self.ids = ids
        self.paths = SimpleNamespace(
            root=root,
            artifact_registry=root / "config/artifact_registry.json",
            raw_data_registry=root / "config/raw_data_registry.json",
        )
        self.paths.artifact_registry.parent.mkdir()
        monkeypatch.setattr(artifact_registry, "Paths", self.paths)
        self.env = {"display": lambda value: None}
        run_cell(self.env, 2)
        self.env["Paths"] = self.paths
        self.registry = {"schema_version": 1, "artifacts": {}}
        self.files = {}
        self.raw_dir = root / "data/raw/lincs"
        self.raw_dir.mkdir(parents=True)
        catalog = pd.DataFrame(
            {
                "consensus_program_id": ids,
                "tumor_rna_axis": [f"T_{key}" for key in ids],
                "cell_line_program": [f"S_{key}" for key in ids],
                "orientation_multiplier": [-1 if key == "Z" else 1 for key in ids],
            }
        )
        self.weights = catalog.iloc[::-1].merge(
            pd.DataFrame(
                {
                    "gene_symbol": [f"G{i}" for i in range(302)],
                    "consensus_weight": [1.0] * 151 + [-2.0] * 151,
                }
            ),
            how="cross",
        )
        # Different programs need independent weight geometry.
        for i, key in enumerate(ids):
            changed = self.weights["consensus_program_id"].eq(key) & self.weights[
                "gene_symbol"
            ].eq(f"G{i}")
            self.weights.loc[changed, "consensus_weight"] += i / 4
        self.robustness = pd.DataFrame(
            {
                "program_id": catalog["cell_line_program"],
                "lineage_adjusted_rho": [-0.08] * len(ids),
                "robustness_category": ["CONTEXT_SENSITIVE_CANDIDATE"] * len(ids),
                "unresolved_confounding": [True] * len(ids),
            }
        )
        self.add(execution.CATALOG_ID, catalog)
        self.add(execution.WEIGHTS_ID, self.weights)
        self.add(execution.ROBUSTNESS_ID, self.robustness)
        self.save_registry()
        self._create_lincs(monkeypatch)
        for key in execution.OUTPUT_IDS:
            candidate = (
                {"historical": key}
                if key in (execution.BENCHMARK_ID, execution.METADATA_ID)
                else pd.DataFrame({"historical": [key]})
            )
            self.add(key, candidate)
        self.save_registry()
        self.historical_checkpoint = (
            root / execution.OUTPUT_DIR / "700_restart_validation_checkpoint.npz"
        )
        self.historical_checkpoint.write_bytes(b"historical checkpoint")
        for name in (
            "700_benchmark_resource_envelope.json",
            "700_benchmark_active_set_manifest.csv",
            "700_benchmark_sparse_tail_manifest.csv",
            "700_bmax_statistical_amendment.json",
        ):
            (self.historical_checkpoint.parent / name).write_bytes(name.encode())
        for relative in (
            execution.NOTEBOOK_PATH,
            execution.CONTRACT_PATH,
            "src/pancancer_epigenetics/phase7_execution.py",
            "src/pancancer_epigenetics/analysis_parameters.py",
            "src/pancancer_epigenetics/utils/artifact_registry.py",
            "src/pancancer_epigenetics/utils/raw_data_registry.py",
        ):
            destination = root / relative
            destination.parent.mkdir(parents=True, exist_ok=True)
            copyfile(ROOT / relative, destination)

    def _create_lincs(self, monkeypatch):
        names = {"geneinfo": "geneinfo_beta.txt", "level5_trt_cp": "synthetic.gctx"}
        geneinfo = pd.DataFrame(
            {
                "gene_id": np.arange(1, 305),
                "gene_symbol": [f"G{i}" for i in range(304)],
                "feature_space": ["landmark"] * 7
                + ["best inferred"] * 296
                + ["inferred"],
            }
        )
        geneinfo.to_csv(self.raw_dir / names["geneinfo"], sep="\t", index=False)
        gctx_ids = np.roll(geneinfo["gene_id"].to_numpy(), 7).astype(str)
        signatures = pd.DataFrame(
            {
                "sig_id": [f"SIG{i}" for i in range(8)],
                "gctx_signature_index": np.arange(8),
                "pert_id": ["B", "A", "A", "C", "B", "A", "C", "B"],
                "cell_iname": ["C1", "C2", "C3", "C1", "C2", "C2", "C3", "C2"],
                "cell_lineage": ["L1", "L2", "L1", "L1", "L2", "L2", "L1", "L2"],
                "pert_dose": [0.5, 1.0, 1.0, 0.5, 1.0, 1.0, 2.0, 1.0],
                "pert_dose_unit": "uM",
                "pert_time": [12, 24, 12, 12, 24, 12, 24, 24],
                "pert_time_unit": "h",
            }
        )
        # Deterministic small numerical reference matrix with repeated MAD values.
        values = ((np.arange(8)[:, None] + 1) * (np.arange(304) % 5 + 1) + 1).astype(
            "float32"
        )
        with h5py.File(self.raw_dir / names["level5_trt_cp"], "w") as store:
            store.create_dataset("0/META/ROW/id", data=gctx_ids.astype("S"))
            store.create_dataset(
                "0/META/COL/id", data=signatures["sig_id"].to_numpy(dtype="S")
            )
            store.create_dataset("0/DATA/0/matrix", data=values)
        self.raw_files = {key: self.raw_dir / file for key, file in names.items()}
        raw = {
            "lincs": {
                "provenance_mode": "file_managed",
                "canonical_dir": "data/raw/lincs",
                "files": {},
            }
        }
        inventory = []
        for key, path in self.raw_files.items():
            identity = {
                "size_bytes": path.stat().st_size,
                "sha256": calculate_sha256(path),
            }
            raw["lincs"]["files"][path.name] = {
                **identity,
                "role": execution.RAW_ROLES[key],
                "status": "acquired_and_used",
            }
            inventory.append(
                {
                    "resource": key,
                    "relative_path": path.relative_to(self.root).as_posix(),
                    **identity,
                }
            )
        self.paths.raw_data_registry.write_bytes(execution.canonical_json(raw))
        self.add(
            execution.LINCS_PREFIX + "raw_input_inventory", pd.DataFrame(inventory)
        )

        programs = execution.load_consensus_programs(
            registry_path=self.paths.artifact_registry,
            root=self.root,
        )
        self.env["consensus_programs"] = programs
        run_cell(self.env, 4)
        self.env.update(
            lincs_geneinfo=geneinfo,
            gctx_gene_ids=gctx_ids,
            phase4_gene_weights=self.weights,
        )
        run_cell(self.env, 8)
        producer = dict(
            self.env,
            GENE_SPACES={
                "landmark": "in_landmark",
                "bing": "in_bing",
                "lincs_all": "in_lincs",
            },
        )
        functions(producer, (21, 22, 23), PRODUCER_CELLS)
        mapped = self.env["mapped_weights"]
        fidelity = producer["summarize_fidelity"](
            producer["measure_representation"](mapped, self.ids)
        )
        self.add(execution.LINCS_PREFIX + "program_representation_fidelity", fidelity)
        self.add(
            execution.LINCS_PREFIX + "bing_gene_handoff",
            mapped.loc[mapped["in_bing"]].iloc[::-1],
        )
        self.add(
            execution.LINCS_PREFIX + "landmark_gene_handoff",
            mapped.loc[mapped["in_landmark"]].iloc[::-1],
        )
        self.add(
            execution.LINCS_PREFIX + "primary_signature_handoff", signatures.iloc[::-1]
        )
        coverage = (
            signatures.groupby("pert_id")
            .agg(
                n_signatures=("sig_id", "size"),
                n_cell_lines=("cell_iname", "nunique"),
                n_lineages=("cell_lineage", "nunique"),
            )
            .reset_index()
        )
        self.add(execution.LINCS_PREFIX + "primary_perturbagen_coverage", coverage)
        self.signatures, self.coverage = signatures, coverage
        self.gctx_ids, self.values = gctx_ids, values
        # Keep the benchmark's production storage requirement out of this tiny test.
        monkeypatch.setattr(
            self.env["shutil"],
            "disk_usage",
            lambda path: SimpleNamespace(free=128 * 1024**3),
        )
        monkeypatch.setattr(self.env["tempfile"], "tempdir", str(self.root))

    def add(self, key, value):
        producer, relative = (
            execution.OUTPUT_LOCATIONS
            if key in execution.OUTPUT_IDS
            else execution.INPUT_LOCATIONS
        )[key]
        path = self.root / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        if isinstance(value, dict):
            path.write_bytes(execution.canonical_json(value))
        elif path.suffix == ".parquet":
            value.to_parquet(path, index=False)
        else:
            value.to_csv(path, index=False)
        self.files[key] = path
        self.registry["artifacts"][key] = {
            "path": relative,
            "phase": int(key[5]),
            "status": "frozen",
            "artifact_role": "data",
            "producer": {"type": "notebook", "path": producer},
            "shape": None if isinstance(value, dict) else list(value.shape),
            "size_bytes": path.stat().st_size,
            "sha256": calculate_sha256(path),
            "inputs": [],
        }

    def save_registry(self):
        self.paths.artifact_registry.write_bytes(
            execution.canonical_json(self.registry)
        )

    def run(self, benchmark=False, stop=62, authorize=False):
        try:
            run_cell(self.env, 3)
            self.env["RUN_OUTCOME_BLIND_BENCHMARK"] = benchmark
            self.env["AUTHORIZE_700_PUBLICATION"] = authorize
            for number in range(4, stop + 1):
                run_cell(self.env, number)
        except Exception:
            # Release run storage when a synthetic reference fails before cell 68.
            self.cleanup()
            raise
        return self.env

    def cleanup(self):
        self.env.pop("primary_bing_matrix", None)
        if "run_directory" in self.env:
            self.env.pop("run_directory").cleanup()

    def publish(self, authorized=True, validate=None):
        return execution.publish_handoff(
            self.env["candidates"],
            authorized=authorized,
            registry_path=self.paths.artifact_registry,
            raw_registry_path=self.paths.raw_data_registry,
            root=self.root,
            input_entries=self.env["input_entries"],
            raw_entries=self.env["raw_entries"],
            verify_sources=self.env["verify_publication_sources"],
            validate_bundle=validate or self.env["verify_publication_bundle"],
        )

    def snapshot(self):
        return {
            str(path): path.read_bytes()
            for path in (
                *self.files.values(),
                self.paths.artifact_registry,
                self.paths.raw_data_registry,
                *self.historical_checkpoint.parent.glob("700_*"),
            )
        }


@pytest.fixture
def setup_notebook(tmp_path, monkeypatch):
    created = []

    def create(ids=("Z", "A")):
        fixture = NotebookFixture(tmp_path, monkeypatch, ids)
        created.append(fixture)
        return fixture

    yield create
    for fixture in created:
        fixture.cleanup()


@pytest.mark.parametrize("ids", [("Z",), ("Z", "A"), ("Z", "M", "A")])
def test_notebook_synthetic_end_to_end(setup_notebook, ids):
    fixture = setup_notebook(ids)
    env = fixture.run()
    query = env["program_query_definitions"]
    assert tuple(query["program_id"].drop_duplicates()) == ids
    assert query.iloc[0]["frozen_weight"] == 1.0
    assert query.iloc[0]["phase4_orientation_multiplier"] == -1
    assert query.iloc[0]["resistance_like_orientation_multiplier"] == 1
    assert query.iloc[0]["gctx_gene_index"] == list(fixture.gctx_ids).index("1")
    assert query.loc[query["gene_id"].isin([151, 302]), "cmap_style_arm"].isna().all()
    assert env["frozen_weight_matrix"].shape == (302, len(ids))
    assert env["execution_specification"]["programs"][0]["robustness_evidence"][
        "unresolved_confounding"
    ]
    assert env["primary_family"] == [
        (program, pert) for program in ids for pert in "ABC"
    ]
    expected_mad = np.median(
        np.abs(fixture.values - np.median(fixture.values, axis=0)), axis=0
    )
    strata = env["null_stratification_manifest"]
    np.testing.assert_array_equal(
        strata["perturbational_mad"], expected_mad[strata["gctx_gene_index"]]
    )
    for _, space in strata.groupby("feature_space", sort=False):
        assert space[["perturbational_mad", "gene_id"]].values.tolist() == sorted(
            space[["perturbational_mad", "gene_id"]].values.tolist()
        )
        size, remainder = divmod(len(space), 10)
        observed = space.groupby("mad_decile").size().to_list()
        assert observed == [
            n for decile in range(10) if (n := size + (decile < remainder))
        ]
    assert env["benchmark_report"]["status"] == "pending"
    assert fixture.publish(authorized=False) is None
    run_cell(env, 63)
    assert env["published_entries"] is None
    with pytest.raises(ValueError, match="completed current"):
        fixture.publish()


def test_benchmark_and_complete_publication(setup_notebook):
    fixture = setup_notebook()
    before = fixture.snapshot()
    env = fixture.run(benchmark=True, authorize=True)
    assert env["benchmark_report"]["status"] == "completed"
    assert fixture.snapshot() == before
    assert env["benchmark_report"]["checkpoint_restart"]["validated"]
    declarations = execution.prospective_declarations(
        fixture.registry["artifacts"], env["raw_entries"]
    )
    assert fixture.registry["artifacts"][execution.QUERY_ID]["inputs"] == []
    run_cell(env, 63)
    result = env["published_entries"]
    assert result.keys() == set(execution.OUTPUT_IDS)
    assert (
        result[execution.QUERY_ID]["inputs"]
        == declarations[execution.QUERY_ID]["inputs"]
    )
    execution.require_identities(result, fixture.root)
    for path, data in before.items():
        if path not in {str(fixture.files[key]) for key in result} | {
            str(fixture.paths.artifact_registry)
        }:
            assert Path(path).read_bytes() == data
    for key in result:
        assert result[key]["sha256"] != fixture.registry["artifacts"][key]["sha256"]
    (archive,) = (
        fixture.historical_checkpoint.parent / "700_publication_history"
    ).iterdir()
    assert (archive / "registry.json").read_bytes() == before[
        str(fixture.paths.artifact_registry)
    ]
    assert (
        archive / fixture.files[execution.BENCHMARK_ID].name
    ).read_bytes() == before[str(fixture.files[execution.BENCHMARK_ID])]
    env["TEMP_DIR"] = fixture.root / "another-run"
    with pytest.raises(ValueError, match="belongs to another run"):
        run_cell(env, 57)


def test_same_size_authenticated_input_change(setup_notebook):
    fixture = setup_notebook()
    path = fixture.files[execution.WEIGHTS_ID]
    before = path.read_bytes()
    path.write_bytes(before.replace(b"G0,1.0", b"G0,2.0", 1))
    assert len(path.read_bytes()) == len(before) and path.read_bytes() != before
    with pytest.raises(ValueError, match="Authenticated byte identity"):
        fixture.run()


@pytest.mark.parametrize(
    "failure", ["historical", "input", "candidate", "late", "interruption"]
)
def test_failed_publication_preserves_prior_bundle(
    setup_notebook, monkeypatch, failure
):
    fixture = setup_notebook()
    env = fixture.run()
    validator = env[
        "validate_execution_bundle"
    ]  # Pending synthetic report is sufficient to exercise the transaction.
    if failure == "historical":
        path = fixture.files[execution.QUERY_ID]
        path.write_bytes(path.read_bytes().replace(b"historical", b"Historical"))
        expected = "sha256_mismatch"
    elif failure == "input":
        path = fixture.files[execution.ROBUSTNESS_ID]
        path.write_bytes(path.read_bytes().replace(b"-0.08", b"-0.09"))
        expected = "sha256_mismatch"
    elif failure == "candidate":
        stale = env["candidates"][execution.QUERY_ID].copy()
        stale.loc[0, "frozen_weight"] *= -1
        env["candidates"][execution.QUERY_ID] = stale
        expected = "DataFrame.iloc"
    elif failure == "late":

        def fail_refresh(*args, **kwargs):
            raise ValueError("controlled late failure")

        monkeypatch.setattr(execution, "refresh_notebook_artifacts", fail_refresh)
        expected = "controlled late failure"
    else:
        (fixture.historical_checkpoint.parent / ".700-publication-recovery").mkdir()
        expected = "publication recovery"
    before = fixture.snapshot()
    with pytest.raises((ValueError, AssertionError, RuntimeError), match=expected):
        fixture.publish(validate=validator)
    assert fixture.snapshot() == before


@pytest.mark.parametrize(
    "rho, rows",
    [(0.0, 1), (np.nan, 1), (float("inf"), 1), ("invalid", 1), (-0.1, 0), (-0.1, 2)],
)
def test_invalid_or_ambiguous_rho(setup_notebook, rho, rows):
    fixture = setup_notebook(("Z",))
    env = fixture.env
    functions(env, (6,))
    robustness = pd.concat(
        [fixture.robustness.assign(lineage_adjusted_rho=rho)] * 2
    ).iloc[:rows]
    with pytest.raises(ValueError, match=r"Z \(S_Z\)"):
        env["derive_program_orientations"](env["consensus_programs"], robustness)


@pytest.mark.parametrize(
    "field",
    [
        "consensus_weight",
        "tumor_rna_axis",
        "cell_line_program",
        "orientation_multiplier",
        "gctx_gene_index",
        "gene_id",
        "feature_space",
        "in_landmark",
    ],
)
@pytest.mark.parametrize("membership", ["in_bing", "in_landmark"])
def test_handoff_field_disagreement(setup_notebook, field, membership):
    fixture = setup_notebook()
    env = fixture.env
    functions(env, (9,))
    mapped = env["mapped_weights"]
    handoff = mapped.loc[mapped[membership]].copy().reset_index(drop=True)
    handoff.loc[0, field] = {
        "consensus_weight": 0.0,
        "tumor_rna_axis": "T_wrong",
        "cell_line_program": "S_wrong",
        "orientation_multiplier": 0,
        "gctx_gene_index": 999,
        "gene_id": 999,
        "feature_space": "wrong",
        "in_landmark": not handoff.loc[0, "in_landmark"],
    }[field]
    with pytest.raises(ValueError, match=field):
        env["reconcile_gene_handoff"](mapped, handoff, membership)


def test_missing_extra_duplicate_and_unequal_keys(setup_notebook):
    fixture = setup_notebook()
    env = fixture.env
    functions(env, (9, 10))
    mapped = env["mapped_weights"]
    bing = mapped.loc[mapped["in_bing"]]
    for wrong in (
        bing.iloc[1:],
        bing.assign(consensus_program_id="X"),
        pd.concat([bing, bing.iloc[:1]]),
    ):
        with pytest.raises(ValueError, match="keys"):
            env["reconcile_gene_handoff"](mapped, wrong, "in_bing")
    with pytest.raises(ValueError, match="unequal common BING support"):
        env["shared_bing_support"](bing.iloc[1:], fixture.ids)
    for wrong in (
        fixture.weights.iloc[:302],
        fixture.weights.assign(consensus_program_id="X"),
        pd.concat([fixture.weights, fixture.weights.iloc[:1]]),
    ):
        with pytest.raises(ValueError, match="keys"):
            env["map_authoritative_weights"](
                wrong, env["consensus_programs"], env["provider_genes"]
            )


def test_norms_and_exact_cmap_boundary(setup_notebook):
    fixture = setup_notebook(("Z",))
    env = fixture.run(stop=14)
    bing, support, metadata = (
        env[key]
        for key in (
            "bing_representation",
            "common_bing_support",
            "program_source_metadata",
        )
    )
    for value in (np.inf, 0.0):
        wrong = bing.assign(consensus_weight=value)
        with pytest.raises(ValueError, match="invalid or zero norm"):
            env["representation_norms"](wrong, fixture.ids, "BING")
    for first, arm, diagnostic in (
        (1, "up", "positive=149, negative=151"),
        (152, "down", "positive=151, negative=149"),
    ):
        at_boundary = bing.copy()
        at_boundary.loc[at_boundary["gene_id"].eq(first), "consensus_weight"] = 0
        found = env["build_queries"](at_boundary, metadata, fixture.ids, support)
        assert found["cmap_style_arm"].eq(arm).sum() == 150
        at_boundary.loc[at_boundary["gene_id"].eq(first + 1), "consensus_weight"] = 0
        with pytest.raises(ValueError, match=diagnostic):
            env["build_queries"](at_boundary, metadata, fixture.ids, support)


@pytest.mark.parametrize("m", [1, 2, 3, 9, 389, 23742])
def test_rank1_reachability_and_minimality(m):
    budget = execution.by_rank1_budget(m)
    bmax = budget["final_bmax"]
    threshold = 0.05 / (m * fsum(1 / i for i in range(1, m + 1)))
    assert 1 / (bmax + 1) <= np.nextafter(threshold, np.inf) < 1 / bmax
    assert Decimal(budget["minimum_attainable_mc_p"]) <= Decimal(
        budget["rank1_critical_p"]
    )
    if m == 23742:
        assert bmax == 5_058_108


@pytest.mark.parametrize("m", [0, -1, True, 1.5])
def test_invalid_family_sizes(m):
    with pytest.raises(ValueError, match="positive integer"):
        execution.by_rank1_budget(m)


def test_family_and_execution_fingerprints(setup_notebook):
    fixture = setup_notebook()
    env = fixture.run()
    build = env["build_primary_family"]
    for coverage in (
        fixture.coverage.iloc[1:],
        fixture.coverage.assign(pert_id=["X", "B", "C"]),
    ):
        with pytest.raises(ValueError, match="Perturbagen universe disagrees"):
            build(fixture.ids, fixture.signatures, coverage)
    with pytest.raises(ValueError, match="nonempty"):
        build((), fixture.signatures, fixture.coverage)
    with pytest.raises(ValueError, match="empty coverage"):
        build(fixture.ids, fixture.signatures, fixture.coverage.iloc[:0])
    spec = env["execution_specification"]
    assert (
        execution.fingerprint("execution-specification", spec)
        == env["execution_fingerprint"]
    )
    assert (
        env["primary_family"]
        != build(
            fixture.ids,
            fixture.signatures.replace({"pert_id": {"C": "D"}}),
            fixture.coverage.replace({"pert_id": {"C": "D"}}),
        )[1]
    )
    for key, value in {
        "primary_family": {
            **spec["primary_family"],
            "ordered_keys": [("Z", "D"), *spec["primary_family"]["ordered_keys"][1:]],
        },
        "queries": {**spec["queries"], "bing_query_fingerprint": "changed"},
        "null_stratification": {
            **spec["null_stratification"],
            "manifest_fingerprint": "changed",
        },
        "programs": [
            {**spec["programs"][0], "resistance_like_orientation_multiplier": -1},
            *spec["programs"][1:],
        ],
    }.items():
        assert (
            execution.fingerprint("execution-specification", {**spec, key: value})
            != env["execution_fingerprint"]
        )


def test_coupled_rows_singletons_and_checkpoint_identity(setup_notebook):
    fixture = setup_notebook(("Z", "M", "A"))
    env = fixture.run()
    before = env["frozen_weight_matrix"]
    actual = env["generate_coupled_pseudo_weights"](4)
    for stratum, rows in env["query_stratum_row_indices"].items():
        independent = np.random.Generator(
            np.random.PCG64DXSM(np.random.SeedSequence(701, spawn_key=(3, 4, stratum)))
        ).permutation(len(rows))
        np.testing.assert_array_equal(actual[rows], before[rows[independent]])
        np.testing.assert_allclose(
            before[rows].T @ before[rows], actual[rows].T @ actual[rows]
        )
    rows = np.array([0, 1])
    original = np.array([[1, 2], [-1, -2]])
    broken = np.array([[1, -2], [-1, 2]])
    with pytest.raises(ValueError, match="complete signed"):
        env["verify_coupled_permutation"](original, broken, {0: rows})
    path = fixture.root / "isolated.npz"
    env["write_phase7_checkpoint"](
        path, "current", 25, [0, 20], [25, 20], [True, False]
    )
    assert env["read_phase7_checkpoint"](path, "current", (2,))[0] == 25
    with pytest.raises(ValueError, match="identity or schema"):
        env["read_phase7_checkpoint"](path, "historical", (2,))
    with pytest.raises(ValueError, match="arrays"):
        env["read_phase7_checkpoint"](path, "current", (2, 1))


def test_persisted_candidate_corruption_blocks_replacement(setup_notebook, monkeypatch):
    fixture = setup_notebook()
    env = fixture.run()
    before = fixture.snapshot()
    to_csv = pd.DataFrame.to_csv

    def corrupt_staged_csv(frame, path, **kwargs):
        to_csv(frame, path, **kwargs)
        if path.name == fixture.files[execution.QUERY_ID].name:
            content = path.read_bytes().replace(b",1.0,", b",3.0,", 1)
            path.write_bytes(content)

    monkeypatch.setattr(pd.DataFrame, "to_csv", corrupt_staged_csv)
    with pytest.raises(AssertionError, match="DataFrame.iloc"):
        fixture.publish(validate=env["validate_execution_bundle"])
    assert fixture.snapshot() == before


def test_rollback_failure_preserves_evidence_and_blocks_retry(
    setup_notebook, monkeypatch
):
    fixture = setup_notebook()
    env = fixture.run()
    before = fixture.snapshot()
    replace = Path.replace

    def fail_refresh(*args, **kwargs):
        raise ValueError("controlled late failure")

    def fail_restore(path, target):
        if path.suffix == ".restore":
            raise OSError("controlled restore failure")
        return replace(path, target)

    monkeypatch.setattr(execution, "refresh_notebook_artifacts", fail_refresh)
    monkeypatch.setattr(Path, "replace", fail_restore)
    validator = env["validate_execution_bundle"]
    with pytest.raises(RuntimeError, match="recovery files"):
        fixture.publish(validate=validator)
    journal = fixture.historical_checkpoint.parent / ".700-publication-recovery"
    assert (journal / "candidate-identities.json").is_file()
    for key in execution.OUTPUT_IDS:
        path = fixture.files[key]
        assert (journal / "previous" / path.name).read_bytes() == before[str(path)]
    assert (
        fixture.paths.artifact_registry.read_bytes()
        == before[str(fixture.paths.artifact_registry)]
    )
    with pytest.raises(RuntimeError, match="publication recovery"):
        fixture.publish(validate=validator)


@pytest.mark.parametrize("source", ["geneinfo", "level5_trt_cp"])
def test_same_size_raw_change_blocks_authentication(setup_notebook, source):
    fixture = setup_notebook()
    path = fixture.raw_files[source]
    content = path.read_bytes()
    path.write_bytes(content[:-1] + bytes([content[-1] ^ 1]))
    with pytest.raises(ValueError, match="byte identity|LINCS identity"):
        fixture.run(stop=7)


def test_stale_fidelity_cannot_be_reused(setup_notebook):
    fixture = setup_notebook()
    key = execution.LINCS_PREFIX + "program_representation_fidelity"
    frame = pd.read_csv(fixture.files[key])
    frame.loc[0, "bing_l2_sq_fraction"] *= 0.9
    fixture.add(key, frame)
    fixture.save_registry()
    with pytest.raises(ValueError, match="Z: Notebook 110 bing_l2_sq_fraction"):
        fixture.run(stop=9)
