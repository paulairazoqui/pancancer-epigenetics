import ast
import json
from collections import Counter
from contextlib import contextmanager, nullcontext
from decimal import Decimal
from functools import wraps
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
    def __init__(self, root, monkeypatch, ids, *, signature_losses=False):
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
        self._create_lincs(monkeypatch, signature_losses)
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
            execution.ABSOLUTE_CONTRACT,
            execution.CONTRACT_PATH,
            "src/pancancer_epigenetics/phase7_execution.py",
            "src/pancancer_epigenetics/analysis_parameters.py",
            "src/pancancer_epigenetics/utils/artifact_registry.py",
            "src/pancancer_epigenetics/phase7_publication.py",
            "src/pancancer_epigenetics/utils/raw_data_registry.py",
        ):
            destination = root / relative
            destination.parent.mkdir(parents=True, exist_ok=True)
            copyfile(ROOT / relative, destination)

    def _create_lincs(self, monkeypatch, signature_losses):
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
        if signature_losses:
            records = [
                (pert, cell, lineage, lost)
                for pert, cells in {
                    # A retains five cell lines and four lineages, with a lost
                    # replicate in C0 and an entirely lost C5.
                    "A": [
                        (0, 0, False),
                        (0, 0, True),
                        (0, 0, False),
                        (1, 0, False),
                        (2, 1, False),
                        (3, 2, False),
                        (4, 3, False),
                        (5, 4, True),
                    ],
                    # B loses the cell-line threshold only.
                    "B": [(i, i, i == 4) for i in range(5)],
                    # C loses the lineage threshold only.
                    "C": [(i, [0, 0, 1, 1, 2, 3][i], i == 5) for i in range(6)],
                    "D": [(i, i, True) for i in range(5)],
                }.items()
                for cell, lineage, lost in cells
            ]
            signatures = pd.DataFrame(
                [
                    {
                        "sig_id": f"SYN{i}",
                        "gctx_signature_index": i,
                        "pert_id": pert,
                        "cell_iname": f"{pert}_C{cell}",
                        "cell_lineage": f"L{lineage}",
                        "pert_dose": 1.0,
                        "pert_dose_unit": "uM",
                        "pert_time": 24,
                        "pert_time_unit": "h",
                    }
                    for i, (pert, cell, lineage, _) in enumerate(records)
                ]
            )
            values = (
                np.random.default_rng(700)
                .normal(size=(len(records), 304))
                .astype(np.float32)
            )
            self.zero_norm_rows = np.array([lost for _, _, _, lost in records])
            values[self.zero_norm_rows] = 0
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
        signatures = signatures.assign(qc_pass=1, context_category="tumor_known_lineage")
        if not signature_losses:
            monkeypatch.setattr(execution, "PRIMARY_COVERAGE", (1, 1))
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
        self.add(execution.LINCS_PREFIX + "primary_compound_annotation", coverage[["pert_id"]])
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
            "artifact_role": (
                ("metadata" if isinstance(value, dict) else "handoff")
                if key in execution.OUTPUT_IDS
                else "data"
            ),
            "producer": {"type": "notebook", "path": producer},
            "shape": None if isinstance(value, dict) else list(value.shape),
            "size_bytes": path.stat().st_size,
            "sha256": calculate_sha256(path),
            "inputs": execution.LEGACY_INPUTS.get(key, []),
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
            if path.is_file()
        }


@pytest.fixture
def setup_notebook(tmp_path, monkeypatch):
    created = []

    def create(ids=("Z", "A"), **kwargs):
        fixture = NotebookFixture(tmp_path, monkeypatch, ids, **kwargs)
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
    assert "resistance_like_orientation_multiplier" not in query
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
    assert (
        fixture.registry["artifacts"][execution.QUERY_ID]["inputs"]
        == execution.LEGACY_INPUTS[execution.QUERY_ID]
    )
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


def test_benchmark_persists_resource_envelope_before_preparation(
    setup_notebook, monkeypatch
):
    env = setup_notebook().run(benchmark=True, stop=15)
    perf_counter = env["time"].perf_counter
    first_tick = []

    def check_first_tick():
        if not first_tick:
            path = env["prospective_resource_envelope_path"]
            assert path.parent == env["TEMP_DIR"]
            payload = json.loads(path.read_bytes())
            assert payload["hardware_and_software"] == env["execution_host_info"]
            assert payload["resource_envelope"] == env["benchmark_resource_envelope"]
            assert calculate_sha256(path) == env["prospective_resource_envelope_sha256"]
            assert (
                execution.fingerprint("benchmark-resource-envelope", payload)
                == env["prospective_resource_envelope_fingerprint"]
            )
            assert not env["benchmark_measurements"]
            assert not (env["TEMP_DIR"] / "phase7_700_primary_bing_matrix.npy").exists()
            assert "execution_fingerprint" not in env
            first_tick.append(path.read_bytes())
        return perf_counter()

    monkeypatch.setitem(env, "time", SimpleNamespace(perf_counter=check_first_tick))
    for number in range(16, 30):
        run_cell(env, number)
    assert first_tick == [env["prospective_resource_envelope_path"].read_bytes()]
    assert list(env["benchmark_measurements"]) == [
        "bing_matrix_preparation",
        "exact_mad_preparation",
        "run_envelope",
    ]
    fingerprint = env["prospective_resource_envelope_fingerprint"]
    assert (
        env["execution_specification"]["engineering"][
            "prospective_resource_envelope_fingerprint"
        ]
        == fingerprint
    )
    binding = json.loads(env["run_envelope_path"].read_bytes())
    assert binding["prospective_resource_envelope_fingerprint"] == fingerprint
    assert binding["execution_fingerprint"] == env["execution_fingerprint"]


def test_benchmark_envelopes_are_rechecked_for_completion_and_publication(
    setup_notebook,
):
    fixture = setup_notebook()
    env = fixture.run(benchmark=True)
    before = fixture.snapshot()
    for key in ("prospective_resource_envelope_path", "run_envelope_path"):
        path = env[key]
        original = path.read_bytes()
        # A byte change that leaves the decoded JSON unchanged must still fail.
        path.write_bytes(original + b"\n")
        with pytest.raises(ValueError, match="Benchmark record changed"):
            fixture.publish()
        with pytest.raises(ValueError, match="Benchmark record changed"):
            run_cell(env, 57)
        assert env["benchmark_report"]["status"] == "pending"
        assert fixture.snapshot() == before
        path.write_bytes(original)
        for number in range(57, 60):
            run_cell(env, number)
    assert env["benchmark_report"]["status"] == "completed"


def test_benchmark_preserves_post_loss_evaluability_and_family(setup_notebook):
    fixture = setup_notebook(signature_losses=True)
    env = fixture.run(benchmark=True)
    full = env["benchmark_replicate_result"]
    assert env["PERTURBAGEN_IDS"] == ("A", "B", "C", "D")
    assert env["primary_family"] == [
        (program, pert) for program in fixture.ids for pert in "ABCD"
    ]
    np.testing.assert_array_equal(full["signature_evaluable"], ~fixture.zero_norm_rows)
    np.testing.assert_array_equal(full["evaluable_cell_line_counts"], [5, 4, 5, 0])
    np.testing.assert_array_equal(full["evaluable_lineage_counts"], [4, 4, 3, 0])
    np.testing.assert_array_equal(
        full["hypothesis_status"][:, 0],
        ["EVALUABLE", "NOT_EVALUABLE", "NOT_EVALUABLE", "NOT_EVALUABLE"],
    )
    assert np.isfinite(full["raw_perturbagen_scores"][0]).all()
    assert np.isnan(full["raw_perturbagen_scores"][1:]).all()
    # Independent, explicitly filtered hierarchy for A. L0 contains two cell
    # lines, and C0 contains two valid signatures plus one unusable signature.
    weights = env["generate_coupled_pseudo_weights"](0)
    support = env["bing_gene_universe"]["gctx_gene_index"].to_numpy()[
        env["query_bing_row_indices"]
    ]
    selected = fixture.values[np.ix_([0, 2, 3, 4, 5, 6], support)]
    z = selected.astype(np.float64)
    scores = (
        z
        @ weights
        / (np.linalg.norm(z, axis=1)[:, None] * np.linalg.norm(weights, axis=0))
    )
    lineage_zero = np.median([np.median(scores[:2], axis=0), scores[2]], axis=0)
    expected = np.median(np.vstack([lineage_zero, scores[3:]]), axis=0)
    np.testing.assert_allclose(
        full["raw_perturbagen_scores"][0], expected, rtol=1e-10, atol=1e-12
    )

    compare = env["compare_benchmark_results"]
    active = env["reduced_50_benchmark_result"]
    assert {"EVALUABLE", "NOT_EVALUABLE", "INACTIVE"} == set(
        active["hypothesis_status"].ravel()
    )
    for result in (
        active,
        *env["tail_benchmark_results"].values(),
        *env["sparse_benchmark_results"].values(),
        env["score_sparse_benchmark_replicate"](0, "maximum_100_percent"),
        env["batch_results"][0],
    ):
        compare(result, full)

    for result in env["score_batched_benchmark_replicates"](
        (0, 1, 2), "maximum_100_percent"
    ):
        compare(result, env["score_benchmark_replicate"](result["replicate_id"]))

    report = env["benchmark_report"]
    assert report["status"] == "completed"
    summary = report["scalar_full_reference"]
    assert summary["zero_norm_signatures"] == 9
    assert summary["hierarchy_loss_counts"] == {
        "condition": 8,
        "timepoint": 8,
        "cell_line": 8,
        "lineage": 8,
    }
    assert summary["hypothesis_counts"] == {
        "EVALUABLE": 2,
        "NOT_EVALUABLE": 6,
        "INACTIVE": 0,
    }
    values = fixture.values.astype(np.float64)
    expected_mad = np.median(np.abs(values - np.median(values, axis=0)), axis=0)
    strata = env["null_stratification_manifest"]
    np.testing.assert_array_equal(
        strata["perturbational_mad"], expected_mad[strata["gctx_gene_index"]]
    )
    fixture.publish()


@pytest.mark.parametrize("n_signatures", [5, 6])
def test_exact_mad_matches_original_and_releases_matrix_handles(
    tmp_path, monkeypatch, n_signatures
):
    source = tmp_path / "synthetic.gctx"
    values = np.resize(
        np.array([-3.5, -1.25, -1.25, 0, 2, 2, 4.5], dtype=np.float32),
        (n_signatures + 2, 37),
    )
    values[:, 36] = -1
    with h5py.File(source, "x") as gctx:
        gctx["0/DATA/0/matrix"] = values
    signatures = np.arange(1, n_signatures + 1)
    genes = np.arange(36, 1, -1)  # 32 genes followed by a short final batch.
    env = {"display": lambda value: None}
    run_cell(env, 2)
    env.update(
        n_bing_genes=len(genes),
        n_primary_signatures=len(signatures),
        bing_gene_universe=pd.DataFrame({"gctx_gene_index": genes}),
        primary_signature_indices=signatures,
        LINCS_LEVEL5_TRT_CP_PATH=source,
        measure_benchmark_workload=nullcontext,
        verify_raw_snapshot=lambda: None,
    )

    writer_handles = []
    reader_files = []
    open_memmap = np.lib.format.open_memmap
    fromfile = np.fromfile

    def capture_writer(*args, **kwargs):
        writer = open_memmap(*args, **kwargs)
        writer_handles.append(writer._mmap)
        return writer

    def capture_reader(file, *args, **kwargs):
        reader_files.append(file)
        return fromfile(file, *args, **kwargs)

    monkeypatch.setattr(np.lib.format, "open_memmap", capture_writer)
    monkeypatch.setattr(np, "fromfile", capture_reader)
    run_directory = env["tempfile"].TemporaryDirectory(dir=tmp_path)
    with run_directory as directory:
        env.update(TEMP_DIR=Path(directory), run_directory=run_directory)
        run_cell(env, 17)
        assert len(writer_handles) == 1
        assert writer_handles[0].closed
        assert "block" not in env
        assert "primary_bing_matrix" not in env

        path = env["TEMP_BING_MATRIX_PATH"]
        parked = path.rename(path.with_suffix(".parked"))
        parked.rename(path)
        run_cell(env, 18)
        assert len(reader_files) == 2
        assert all(file.closed and file.mode == "rb" for file in reader_files)
        matrix = env["primary_bing_matrix"]
        expected_matrix = values[np.ix_(signatures, genes)].T
        np.testing.assert_array_equal(matrix, expected_matrix)
        assert matrix.dtype == np.float32
        assert not matrix.flags.writeable
        original = expected_matrix.astype(np.float64)
        medians = np.median(original, axis=1)
        mads = np.median(np.abs(original - medians[:, None]), axis=1)
        np.testing.assert_array_equal(env["gene_medians"], medians)
        np.testing.assert_array_equal(env["gene_mads"], mads)

        functions(env, [37])
        env.update(
            query_bing_row_indices=np.array([0, 33]), BENCHMARK_SIGNATURE_BLOCK_SIZE=3
        )
        blocks = list(env["benchmark_signature_blocks"](np.arange(n_signatures)))
        scored = np.concatenate([block for _, block in blocks], axis=1)
        assert scored.dtype == np.float64
        np.testing.assert_array_equal(scored, original[[0, 33]])
        run_cell(env, 68)
        assert matrix._mmap.closed
        assert not path.parent.exists()


@pytest.mark.parametrize("nonfinite", [np.nan, np.inf, -np.inf])
def test_nonfinite_values_still_block_exact_mad(setup_notebook, monkeypatch, nonfinite):
    fixture = setup_notebook()
    env = fixture.run(benchmark=True, stop=17)
    path = env["TEMP_BING_MATRIX_PATH"]
    with path.open("r+b") as file:
        file.seek(env["bing_matrix_data_offset"])
        np.array([nonfinite], dtype=np.float32).tofile(file)
    reader_files = []
    fromfile = np.fromfile

    def capture_reader(file, *args, **kwargs):
        reader_files.append(file)
        return fromfile(file, *args, **kwargs)

    monkeypatch.setattr(np, "fromfile", capture_reader)
    with pytest.raises(RuntimeError, match="Non-finite Level 5 values"):
        run_cell(env, 18)
    assert len(reader_files) == 1 and reader_files[0].closed
    assert "primary_bing_matrix" not in env
    assert "exact_mad_preparation" not in env["benchmark_measurements"]
    fixture.cleanup()
    assert not path.parent.exists()


def test_batch_timing_covers_equivalent_end_to_end_work(setup_notebook, monkeypatch):
    fixture = setup_notebook(signature_losses=True)
    env = fixture.run(benchmark=True, stop=51)
    measured = Counter()
    current = None
    measure = env["measure_benchmark_workload"]

    @contextmanager
    def track(label):
        nonlocal current
        with measure(label):
            current = label
            try:
                yield
            finally:
                current = None

    monkeypatch.setitem(env, "measure_benchmark_workload", track)

    def track_calls(name):
        original = env[name]

        @wraps(original)
        def counted(*args, **kwargs):
            measured[current, name] += 1
            return original(*args, **kwargs)

        monkeypatch.setitem(env, name, counted)

    shared = (
        "generate_coupled_pseudo_weights",
        "aggregate_benchmark_scores",
        "benchmark_update_counts",
    )
    for name in (*shared, "benchmark_signature_blocks"):
        track_calls(name)
    for cell in range(52, 60):
        run_cell(env, cell)
    n = env["BENCHMARK_NULL_BATCH_SIZE"]
    for label in ("batched_null_scoring", "scalar_batch_reference"):
        for name in shared:
            assert measured[label, name] == n
    assert measured["batched_null_scoring", "benchmark_signature_blocks"] == 1
    assert measured["scalar_batch_reference", "benchmark_signature_blocks"] == n
    report = env["benchmark_report"]
    batch = report["batched_null_scoring"]
    assert batch["validated_replicate_ids"] == list(range(n))
    assert batch["seconds_per_replicate"] == batch["elapsed_seconds"] / n
    assert (
        batch["scalar_seconds_per_replicate"]
        == batch["scalar_equivalent_elapsed_seconds"] / n
    )
    assert batch["end_to_end_speedup"] == (
        batch["scalar_equivalent_elapsed_seconds"] / batch["elapsed_seconds"]
    )
    resources = report["current_run_resources"]
    assert (
        resources["peak_run_temporary_storage_bytes"]
        == report["checkpoint_restart"]["staged_replacement_run_storage_bytes"]
    )
    assert (
        resources["peak_run_temporary_storage_bytes"]
        < resources["temporary_free_space_preflight_bytes"]
    )


def test_batch_validation_rejects_later_replicate_disagreement(
    setup_notebook, monkeypatch
):
    env = setup_notebook(signature_losses=True).run(benchmark=True, stop=51)
    score = env["score_active_benchmark_replicate"]

    def corrupt_last(replicate, case):
        result = score(replicate, case)
        if replicate == env["BENCHMARK_NULL_BATCH_SIZE"] - 1:
            result["raw_perturbagen_scores"][
                result["hypothesis_evaluable_mask"]
            ] += 0.01
        return result

    monkeypatch.setitem(env, "score_active_benchmark_replicate", corrupt_last)
    with pytest.raises(AssertionError):
        run_cell(env, 52)
    assert "batch_reference_validation" not in env["benchmark_measurements"]


def test_batch_peak_ram_failure_invalidates_completion(setup_notebook, monkeypatch):
    fixture = setup_notebook(signature_losses=True)
    env = fixture.run(benchmark=True)
    before = fixture.snapshot()
    original_weights = env["generate_coupled_pseudo_weights"]
    original_rss = env["current_working_set_bytes"]
    batch_started = False
    ram_limit = env["benchmark_resource_limits"]["maximum_ram_gib"] * 1024**3

    def mark_batch(replicate):
        nonlocal batch_started
        batch_started = True
        return original_weights(replicate)

    def sample():
        return int(ram_limit) + 1 if batch_started else original_rss()

    monkeypatch.setitem(env, "generate_coupled_pseudo_weights", mark_batch)
    monkeypatch.setitem(env, "current_working_set_bytes", sample)
    original_bmax = env["FINAL_BMAX"]
    with pytest.raises(RuntimeError, match="batched_null_scoring.*RAM envelope"):
        run_cell(env, 52)
    assert "batched_null_scoring" not in env["benchmark_measurements"]
    assert env["FINAL_BMAX"] == original_bmax
    with pytest.raises(ValueError, match="measurement evidence changed"):
        fixture.publish()
    with pytest.raises(ValueError, match="evidence is incomplete"):
        run_cell(env, 57)
    assert env["benchmark_report"]["status"] == "pending"
    assert fixture.snapshot() == before


def test_storage_failure_prevents_completed_benchmark(setup_notebook):
    fixture = setup_notebook()
    env = fixture.run(benchmark=True)
    before = fixture.snapshot()
    limit = env["benchmark_resource_limits"]["maximum_temporary_storage_gib"]
    env["benchmark_measurements"]["checkpoint_restart"]["temporary_storage_bytes"] = (
        int(limit * 1024**3) + 1
    )
    with pytest.raises(RuntimeError, match="frozen temporary storage envelope"):
        run_cell(env, 57)
    assert env["benchmark_report"]["status"] == "pending"
    with pytest.raises(
        ValueError, match="lacks validated current measurement evidence"
    ):
        fixture.publish()
    assert fixture.snapshot() == before


def test_invalid_benchmark_timing_prevents_completion(setup_notebook, monkeypatch):
    env = setup_notebook().run(benchmark=True, stop=56)
    valid_start = env["benchmark_elapsed_start"]

    class Clock:
        @staticmethod
        def perf_counter():
            return valid_start + bad

    for bad in (-1, float("nan"), float("inf"), -float("inf")):
        with monkeypatch.context() as patch:
            patch.setitem(env, "time", Clock())
            with pytest.raises(RuntimeError, match="invalid elapsed time"):
                run_cell(env, 57)
        assert env["benchmark_report"]["status"] == "pending"
    env["benchmark_measurements"]["checkpoint_restart"]["elapsed_seconds"] = 10**12
    with pytest.raises(ValueError, match="Workload timing disagrees"):
        run_cell(env, 57)


def test_publication_rejects_incomplete_batch_evidence_with_updated_fingerprint(
    setup_notebook,
):
    fixture = setup_notebook()
    env = fixture.run(benchmark=True)
    before = fixture.snapshot()
    report = env["candidates"][execution.BENCHMARK_ID]
    report["batched_null_scoring"]["validated_replicate_ids"].pop()
    env["candidates"][execution.METADATA_ID]["benchmark_report_fingerprint"] = (
        execution.fingerprint("benchmark-report", report)
    )
    with pytest.raises(
        ValueError, match="lacks validated current measurement evidence"
    ):
        fixture.publish()
    assert fixture.snapshot() == before


def test_same_size_authenticated_input_change(setup_notebook):
    fixture = setup_notebook()
    path = fixture.files[execution.WEIGHTS_ID]
    before = path.read_bytes()
    path.write_bytes(before.replace(b"G0,1.0", b"G0,2.0", 1))
    assert len(path.read_bytes()) == len(before) and path.read_bytes() != before
    with pytest.raises(ValueError, match="Authenticated byte identity"):
        fixture.run()


@pytest.mark.parametrize("failure", ["input", "candidate", "late", "interruption"])
def test_failed_publication_preserves_prior_bundle(
    setup_notebook, monkeypatch, failure
):
    fixture = setup_notebook()
    env = fixture.run()
    validator = env[
        "validate_execution_bundle"
    ]  # Pending synthetic report is sufficient to exercise the transaction.
    if failure == "input":
        path = fixture.files[execution.ROBUSTNESS_ID]
        path.write_bytes(path.read_bytes().replace(b"-0.08", b"-0.09"))
        expected = "sha256_mismatch"
    elif failure == "candidate":
        stale = env["candidates"][execution.QUERY_ID].copy()
        stale.loc[0, "frozen_weight"] *= -1
        env["candidates"][execution.QUERY_ID] = stale
        expected = "DataFrame.iloc"
    elif failure == "late":

        from pancancer_epigenetics import publication_transaction as tx
        replace = tx.promote

        def fail_commit(source, target, displaced):
            if target == fixture.paths.artifact_registry:
                raise ValueError("controlled late failure")
            return replace(source, target, displaced)

        monkeypatch.setattr(tx, "promote", fail_commit)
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
    if rows == 1:
        assert len(env["describe_program_sources"](env["consensus_programs"], robustness)) == 1
        return
    with pytest.raises(ValueError, match=r"Z \(S_Z\)"):
        env["describe_program_sources"](env["consensus_programs"], robustness)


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
            {**spec["programs"][0], "phase4_orientation_multiplier": 0},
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
    from pancancer_epigenetics import publication_transaction as tx
    replace = tx.promote

    def fail_commit_and_restore(path, target, displaced):
        if target == fixture.paths.artifact_registry or displaced.suffix == ".undo":
            raise OSError("controlled commit or restore failure")
        return replace(path, target, displaced)

    monkeypatch.setattr(tx, "promote", fail_commit_and_restore)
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
