import hashlib
import json
import os
import shutil
import subprocess
from pathlib import Path
from types import SimpleNamespace
from uuid import UUID

import h5py
import numpy as np
import pandas as pd
import pytest

from pancancer_epigenetics import notebook_113 as source
from pancancer_epigenetics import notebook_800_execution as run
from pancancer_epigenetics import notebook_800_inputs as inputs
from pancancer_epigenetics.utils import artifact_registry, paths

ROOT = Path(__file__).resolve().parents[1]
NOTEBOOK = ROOT / run.NOTEBOOK
CELLS = json.loads(NOTEBOOK.read_bytes())["cells"]
LINEAGE = "TCGA-LUAD"
GENES = [f"ENSG{i:011d}" for i in range(1, 11)]
PROGRAMS = ["Z", "A", "M"]


@pytest.fixture(autouse=True)
def use_synthetic_raw_registry(tmp_path, monkeypatch):
    raw_registry = tmp_path / "raw-registry.json"
    raw_registry.write_text("{}", encoding="utf-8")
    monkeypatch.setattr(
        artifact_registry, "Paths", SimpleNamespace(raw_data_registry=raw_registry)
    )


def cells(env, *numbers):
    for number in numbers:
        code = "".join(CELLS[number - 1]["source"])
        exec(compile(code, f"{NOTEBOOK.name}:cell {number}", "exec"), env)


class Fixture:
    def __init__(self, root, n_genes=5, n_programs=2):
        self.root = root
        self.n_genes = n_genes
        self.programs = PROGRAMS[:n_programs]
        self.frozen = GENES[:n_genes][::-1]
        self.rng = np.random.default_rng(23)
        self.registry_path = root / "config/artifact_registry.json"
        self.registry_path.parent.mkdir()
        self.registry = {"schema_version": 1, "artifacts": {}}
        self.reference()

    def register(self, key, data):
        producer, relative = inputs.LOCATIONS[key]
        file = self.root / relative
        file.parent.mkdir(parents=True, exist_ok=True)
        if isinstance(data, pd.DataFrame):
            data.to_csv(file, index=False)
            shape = list(data.shape)
        elif isinstance(data, np.ndarray):
            with h5py.File(file, "w") as handle:
                handle.create_dataset("logcpm", data=data).attrs["orientation"] = (
                    "genes_x_samples"
                )
            shape = list(data.shape)
        else:
            file.write_bytes(run.canonical_json(data))
            shape = None
        self.registry["artifacts"][key] = {
            "path": relative,
            "phase": int(key[5]),
            "status": "frozen",
            "artifact_role": "data",
            "producer": {"type": "notebook", "path": producer},
            "shape": shape,
            "inputs": [],
            **run.file_record(file),
        }
        self.registry_path.write_bytes(run.canonical_json(self.registry))
        return file

    def reference(self):
        symbols = [f"gene{i}" for i in range(self.n_genes)]
        self.universe = pd.DataFrame(
            {
                "tumor_gene_id": [f"{gene}.4" for gene in self.frozen],
                "gene_symbol": symbols,
            }
        )
        self.feature = self.register(inputs.UNIVERSE, self.universe)
        rows = [
            {
                "consensus_program_id": program,
                "tumor_rna_axis": f"T{i}",
                "cell_line_program": f"C{i}",
                "orientation_multiplier": (-1) ** (i + 1),
            }
            for i, program in enumerate(self.programs)
        ]
        self.catalog = pd.DataFrame(rows)
        self.register(inputs.CATALOG, self.catalog)
        self.weights = pd.DataFrame(
            [
                {**row, "gene_symbol": symbol, "consensus_weight": weight}
                for row in rows[::-1]
                for symbol, weight in zip(
                    symbols[::-1], self.rng.normal(size=self.n_genes)
                )
            ]
        )
        self.register(inputs.WEIGHTS, self.weights)
        def stats(n):
            return dict(mean=[0] * n, sd=[1] * n)

        entries = self.registry["artifacts"]
        self.construction = dict(
            schema="shared-transcriptomic-loading.v1", state="constructed",
            applicability="qualified", catalog_order=list(self.programs),
            consensus_program_count=len(self.programs), shared_gene_count=self.n_genes,
            gene_axis=symbols,
            gene_map={k: entries[inputs.UNIVERSE][k] for k in ("shape", "size_bytes", "sha256")},
            outputs={key: {k: entries[key][k] for k in ("shape", "path", "size_bytes", "sha256")}
                     for key in (inputs.WEIGHTS, inputs.CATALOG)},
            reference_moments={
                side: dict(ddof=1, genes=stats(self.n_genes), programs=stats(len(self.programs)))
                for side in ("tumor", "cell_line")
            },
        )
        self.register(inputs.CONSTRUCTION, self.construction)

    def load_phase4(self):
        return inputs.phase4_reference(self.root, self.registry, self.registry_path)

    def sources(self, n=9, *, flagged=True):
        self.lineage_counts = {LINEAGE: n}
        self.attrition = {"ACCEPTED": n, "UNMAPPED": 1}
        records = []
        self.star_paths = []
        self.star_matrix = self.rng.integers(30, 600, size=(len(GENES), n + 1))
        self.star_matrix[-1, :] = 0
        for i in range(n + 1):
            identity = {
                key: str(UUID(int=i + 1 + j * 100))
                for j, key in enumerate(source.IDENTITY, 1)
            }
            is_member = i < n
            filename = f"{identity['file_id']}.rna_seq.augmented_star_gene_counts.tsv"
            file = (
                self.root
                / "data/raw/cptac3/rnaseq_star_counts"
                / identity["file_id"]
                / filename
            )
            file.parent.mkdir(parents=True, exist_ok=True)
            payload = (
                "# synthetic STAR Counts\ngene_id\tgene_type\tunstranded\n"
                "N_unmapped\t\t42\n"
                + "".join(
                    f"{gene}.9\tprotein_coding\t{count}\n"
                    for gene, count in zip(GENES, self.star_matrix[:, i])
                )
            ).encode()
            file.write_bytes(payload)
            self.star_paths.append(file)
            records.append(
                {
                    **identity,
                    **source.COHORT_SCOPE,
                    "project_id": "CPTAC-3",
                    "modality": "rnaseq",
                    "workflow_type": "STAR - Counts",
                    "sample_type": "Primary Tumor",
                    "tissue_type": "Tumor",
                    "platform": "Illumina",
                    "filename": filename,
                    "size_bytes": len(payload),
                    "provider_md5": hashlib.md5(
                        payload, usedforsecurity=False
                    ).hexdigest(),
                    "case_submitter_id": f"case{i}",
                    "sample_submitter_id": f"sample{i}",
                    "aliquot_submitter_id": f"aliquot{i}",
                    "primary_site": "lung",
                    "disease_type": "adenocarcinoma",
                    "sample_ancestry_ambiguous": False,
                    "other_ambiguous_rna_flag": flagged and i == 0,
                    "primary_candidate_status": "SIMPLE_PRIMARY_CANDIDATE",
                    "tcga_lineage": LINEAGE if is_member else None,
                    "lineage_mapping_status": "ACCEPTED" if is_member else "UNMAPPED",
                    "source_112_valid_count_vector": True,
                    "source_112_invalid_count_values": 0,
                    "complete_feature_coverage": True if is_member else None,
                    "read_level_qc_status": "QC_UNASSESSED",
                    "external_cohort_eligibility": (
                        "ELIGIBLE" if is_member else "NOT_ELIGIBLE"
                    ),
                    "eligibility_reason": (
                        "ELIGIBLE_SOURCE_CANDIDATE"
                        if is_member
                        else "UNMAPPED_CANCER_LINEAGE"
                    ),
                }
            )
        full = pd.DataFrame(records)
        cohort = full.iloc[:n].copy()
        compatibility = cohort.assign(
            source_112_n_gene_rows=len(GENES),
            n_reference_genes=self.n_genes,
            n_reference_genes_present=self.n_genes,
            n_reference_genes_missing=0,
            raw_count_compatibility_status="COMPATIBLE_RAW_COUNTS",
        )
        self.tables = {
            name: frame[inputs.SCHEMAS[name]]
            for name, frame in zip(source.OUTPUT_NAMES, [cohort, full, compatibility])
        }
        self.manifest_113 = {
            "schema_version": 1,
            "producer": source.PRODUCER,
            "source_project": "CPTAC-3",
            "reference_artifacts": source.REFERENCE_ARTIFACTS,
            "readiness": source.READINESS,
            "cohort": source.cohort_summary(self.tables, self.n_genes),
            "source_inputs": {
                name: {"path": "synthetic", "sha256": "a" * 64}
                for name in source.INPUT_NAMES
            },
        }
        self.manifest_113["source_inputs"]["shared_gene_reference"] = {
            "path": inputs.LOCATIONS[inputs.UNIVERSE][1],
            "sha256": run.digest_file(self.feature),
        }
        self.save_sources()

    def save_sources(self):
        directory = self.root / inputs.METADATA_DIR
        directory.mkdir(parents=True, exist_ok=True)
        outputs = {}
        for name, frame in self.tables.items():
            file = directory / source.OUTPUT_NAMES[name]
            frame.to_csv(file, index=False)
            outputs[name] = {
                "path": file.relative_to(self.root).as_posix(),
                "sha256": run.digest_file(file),
                "rows": len(frame),
                "columns": len(frame.columns),
            }
        self.manifest_113["derived_outputs"] = outputs
        (directory / source.MANIFEST_NAME).write_bytes(
            run.canonical_json(self.manifest_113)
        )

    def load_sources(self, feature):
        return inputs.cohort_113(
            self.root,
            feature,
            lineage_counts=self.lineage_counts,
            attrition=self.attrition,
        )

    def tcga(self, n=14):
        self.tcga_counts = {LINEAGE: n}
        self.tcga_samples = pd.DataFrame(
            {
                "final_sample_column_index": range(n),
                "case_submitter_id": [f"case{i}" for i in range(n)],
                "sample_submitter_id": [f"sample{i}" for i in range(n)],
                "project_id": [LINEAGE] * n,
            }
        )
        self.tcga_genes = pd.DataFrame(
            {
                "matrix_row_index": np.arange(len(GENES)) * 2,
                "gene_id": [f"{gene}.2" for gene in GENES],
            }
        )
        self.tcga_expression = self.rng.normal(size=(len(GENES), n))
        self.register(inputs.TCGA_EXPRESSION, self.tcga_expression)
        self.register(inputs.TCGA_GENES, self.tcga_genes)
        self.register(inputs.TCGA_SAMPLES, self.tcga_samples)
        self.register(
            inputs.COVARIATES,
            self.tcga_samples.drop(columns="final_sample_column_index").assign(
                absolute_purity=0.7,
                leukocyte_fraction=0.2,
                external_panimmune_proliferation_score=0.3,
                tissue_source_site="source",
                rna_plate="plate",
                rna_center="center",
            ),
        )


@pytest.mark.parametrize(("programs", "genes"), [(1, 3), (2, 5), (3, 6)])
def test_phase4_authoritative_order_and_signed_weights(tmp_path, programs, genes):
    fixture = Fixture(tmp_path, genes, programs)
    matrix, symbols, entries, payload = fixture.load_phase4()
    assert matrix.columns.tolist() == PROGRAMS[:programs]
    assert matrix.index.tolist() == fixture.frozen
    assert symbols == fixture.universe["gene_symbol"].tolist()
    pd.testing.assert_frame_equal(
        matrix.set_axis(symbols),
        fixture.weights.pivot(
            index="gene_symbol",
            columns="consensus_program_id",
            values="consensus_weight",
        )
        .rename_axis(None)
        .loc[symbols, PROGRAMS[:programs]],
    )
    assert run.sha256(payload) == entries[inputs.UNIVERSE]["sha256"]


@pytest.mark.parametrize(
    "defect",
    [
        "missing",
        "duplicate",
        "unexpected",
        "orientation",
        "source",
        "axis",
        "metadata",
        "changed_bytes",
        "dimensions",
    ],
)
def test_phase4_rejects_invalid_reference(tmp_path, defect):
    fixture = Fixture(tmp_path)
    weights = fixture.weights.copy()
    if defect == "missing":
        weights = weights.iloc[1:]
    elif defect == "duplicate":
        weights.iloc[0] = weights.iloc[1]
    elif defect == "unexpected":
        weights.loc[0, "gene_symbol"] = "unexpected"
    elif defect in ("orientation", "source", "axis"):
        field = {
            "orientation": "orientation_multiplier",
            "source": "cell_line_program",
            "axis": "tumor_rna_axis",
        }[defect]
        weights.loc[0, field] = (
            -weights.loc[0, field] if defect == "orientation" else "other"
        )
    file = fixture.register(inputs.WEIGHTS, weights)
    if defect == "metadata":
        fixture.register(
            inputs.CONSTRUCTION, {**fixture.construction, "shared_gene_count": 16}
        )
    elif defect == "changed_bytes":
        file.write_bytes(file.read_bytes().replace(b"gene0", b"gene9"))
    elif defect == "dimensions":
        fixture.registry["artifacts"][inputs.WEIGHTS]["shape"][1] += 1
    with pytest.raises(ValueError):
        fixture.load_phase4()


@pytest.mark.parametrize(
    "defect", ["feature", "eligibility", "compatibility", "denominator", "cohort"]
)
def test_notebook_113_rejects_unchanged_shape_inconsistencies(tmp_path, defect):
    fixture = Fixture(tmp_path)
    fixture.sources()
    feature = fixture.load_phase4()[2][inputs.UNIVERSE]
    cohort, identity = fixture.load_sources(feature)
    assert len(cohort) == 9 and identity["readiness"] == source.READINESS
    if defect == "feature":
        fixture.manifest_113["source_inputs"]["shared_gene_reference"]["sha256"] = (
            "0" * 64
        )
    elif defect == "eligibility":
        fixture.tables["candidate_eligibility"].loc[
            0, "external_cohort_eligibility"
        ] = "NOT_ELIGIBLE"
    elif defect == "compatibility":
        fixture.tables["raw_count_compatibility"].loc[0, "case_uuid"] = str(
            UUID(int=987)
        )
    elif defect == "denominator":
        fixture.tables["raw_count_compatibility"].loc[0, "n_reference_genes"] += 1
    else:
        fixture.tables["proposed_cohort"].loc[0, "aliquot_uuid"] = str(UUID(int=987))
    fixture.save_sources()
    with pytest.raises(ValueError):
        fixture.load_sources(feature)


@pytest.mark.parametrize(
    "defect", ["payload", "negative", "fractional", "duplicate", "missing"]
)
def test_star_identity_and_matrix_semantics(tmp_path, defect):
    fixture = Fixture(tmp_path)
    fixture.sources()
    cohort, _ = fixture.load_sources(fixture.load_phase4()[2][inputs.UNIVERSE])
    counts, genes = inputs.build_counts(tmp_path, cohort, fixture.frozen)
    assert counts.index.tolist() == genes["ensembl_gene_id"].tolist() == GENES
    assert counts.columns.tolist() == cohort["file_id"].tolist()
    np.testing.assert_array_equal(counts.to_numpy(), fixture.star_matrix[:, :-1])
    file = fixture.star_paths[0]
    payload = file.read_bytes()
    first = f"{GENES[0]}.9\tprotein_coding\t{fixture.star_matrix[0, 0]}".encode()
    replacement = {
        "payload": first[:-1] + (b"8" if first[-1:] != b"8" else b"9"),
        "negative": first.rsplit(b"\t", 1)[0] + b"\t-1",
        "fractional": first + b".5",
        "duplicate": first + b"\n" + first.replace(b".9", b".10"),
        "missing": first.replace(b"protein_coding", b"other"),
    }[defect]
    changed = payload.replace(first, replacement)
    file.write_bytes(changed)
    if defect != "payload":
        cohort.loc[0, "size_bytes"] = str(len(changed))
        cohort.loc[0, "provider_md5"] = hashlib.md5(
            changed, usedforsecurity=False
        ).hexdigest()
    with pytest.raises(ValueError):
        inputs.build_counts(tmp_path, cohort, fixture.frozen)


@pytest.mark.parametrize("defect", ["genes", "samples", "orientation", "same_shape"])
def test_tcga_axes_and_byte_binding(tmp_path, defect):
    fixture = Fixture(tmp_path)
    fixture.tcga()
    index = pd.Index(fixture.frozen, name="ensembl_gene_id")
    frame, samples, _, _ = inputs.tcga_reference(
        tmp_path, fixture.registry, index, lineage_counts=fixture.tcga_counts
    )
    np.testing.assert_array_equal(
        frame.to_numpy(),
        fixture.tcga_expression[[GENES.index(gene) for gene in index], :],
    )
    assert frame.columns.tolist() == samples["sample_submitter_id"].tolist()
    if defect == "genes":
        fixture.register(inputs.TCGA_GENES, fixture.tcga_genes.iloc[::-1])
    elif defect == "samples":
        fixture.register(inputs.TCGA_SAMPLES, fixture.tcga_samples.iloc[::-1])
    else:
        file = tmp_path / inputs.LOCATIONS[inputs.TCGA_EXPRESSION][1]
        with h5py.File(file, "r+") as handle:
            if defect == "orientation":
                handle["logcpm"].attrs["orientation"] = "samples_x_genes"
            else:
                handle["logcpm"][0, 0] = 0.9
        if defect == "orientation":
            fixture.registry["artifacts"][inputs.TCGA_EXPRESSION].update(
                run.file_record(file)
            )
    with pytest.raises(ValueError):
        inputs.tcga_reference(
            tmp_path, fixture.registry, index, lineage_counts=fixture.tcga_counts
        )


def test_execution_disabled_by_default(tmp_path, monkeypatch):
    monkeypatch.delenv("NOTEBOOK800_STAGE", raising=False)
    monkeypatch.setattr(paths, "Paths", SimpleNamespace(root=tmp_path))
    with pytest.raises(PermissionError, match="disabled"):
        cells({}, 2)
    assert not (tmp_path / "data").exists()


def test_projection_rejects_undefined_variance():
    with pytest.raises(ValueError, match="gene expression variance"):
        run.standardize(
            np.array([[1.0, 1.0, 1.0], [1.0, 2.0, 3.0]]),
            1,
            ["gene", "other"],
            "gene expression",
        )
    with pytest.raises(ValueError, match="program score variance"):
        run.standardize(np.ones((5, 1)), 0, ["Z"], "program score")


def synthetic_statistics():
    generator = np.random.default_rng(19)
    weights = pd.DataFrame(generator.normal(size=(5, 3)), columns=PROGRAMS)
    env = {
        "np": np,
        "pd": pd,
        "execution": run,
        "display": lambda _: None,
        "PROGRAM_IDS": PROGRAMS,
        "consensus_weight_matrix": weights,
        "tcga_lineages": [LINEAGE],
        "lineage_expression": {
            LINEAGE: {
                "TCGA": generator.normal(size=(13, len(weights))),
                "CPTAC-3": generator.normal(size=(10, len(weights))),
            }
        },
    }
    cells(env, 22, 23, 26, 30)
    return env


def independent_statistics(tcga, cptac, weights):
    rows = []
    pairs = [
        (i, j) for i in range(weights.shape[0]) for j in range(i + 1, weights.shape[0])
    ]
    left = np.array([np.corrcoef(tcga[:, i], tcga[:, j])[0, 1] for i, j in pairs])
    right = np.array([np.corrcoef(cptac[:, i], cptac[:, j])[0, 1] for i, j in pairs])
    for name in weights:
        products = np.array(
            [weights[name].iloc[i] * weights[name].iloc[j] for i, j in pairs]
        )
        q = np.abs(products)
        xm, ym = np.average(left, weights=q), np.average(right, weights=q)
        x, y = left - xm, right - ym
        concordance = sum(q * x * y) / np.sqrt(sum(q * x * x) * sum(q * y * y))

        def median(edges):
            running = 0.0
            for value, weight in sorted(zip(edges * np.sign(products), q)):
                running += weight
                if running >= sum(q) / 2:
                    return value
            raise AssertionError("median undefined")

        rows.append(
            (
                concordance,
                np.average(np.abs(right) - np.abs(left), weights=q),
                median(left),
                median(right),
                np.average(left * np.sign(products), weights=q),
                np.average(right * np.sign(products), weights=q),
            )
        )
    return np.array(rows)


def test_gene_correlations_reject_constant_with_positive_centered_norm():
    env = synthetic_statistics()
    values = env["lineage_expression"][LINEAGE]["TCGA"][:7].copy()
    values[:, 0] = 0.1
    centered = values - values.mean(axis=0)
    assert np.linalg.norm(centered[:, 0]) > 0
    with pytest.raises(ValueError, match="constant gene expression"):
        env["gene_pair_correlations"](values)


@pytest.mark.parametrize("shape", [(7,), (0, 5), (1, 5), (7, 1)])
def test_gene_correlations_reject_insufficient_dimensions(shape):
    env = synthetic_statistics()
    with pytest.raises(ValueError, match="at least two tumors and two genes"):
        env["gene_pair_correlations"](np.zeros(shape))


@pytest.mark.parametrize("invalid", [np.nan, np.inf, -np.inf])
def test_gene_correlations_reject_nonfinite_input(invalid):
    env = synthetic_statistics()
    values = env["lineage_expression"][LINEAGE]["TCGA"].copy()
    values[0, 0] = invalid
    with pytest.raises(ValueError, match="Nonfinite gene expression"):
        env["gene_pair_correlations"](values)


@pytest.mark.parametrize("constant_first", [True, False])
def test_weighted_edge_pearson_rejects_constant_on_positive_support(constant_first):
    env = synthetic_statistics()
    weights = np.array([0.2, 0.2, 0.2, 0.2, 0.2, 0.0])
    constant = np.array([0.1, 0.1, 0.1, 0.1, 0.1, -0.8])
    variable = np.array([0.4, -0.3, 0.2, 0.0, -0.5, 0.6])
    reference, comparison = (
        (constant, variable) if constant_first else (variable, constant)
    )
    with pytest.raises(ValueError, match="constant positive-weight edges"):
        env["weighted_edge_pearson"](reference, comparison, weights)


def test_correlations_accept_small_nonzero_variation():
    env = synthetic_statistics()
    values = 1e-30 * env["lineage_expression"][LINEAGE]["TCGA"]
    actual = env["gene_pair_correlations"](values)
    expected = np.corrcoef(values, rowvar=False)[np.triu_indices(values.shape[1], k=1)]
    np.testing.assert_allclose(actual, expected, atol=1e-14)

    reference = 1e-30 * np.array([-2.0, 1.0, 4.0, 3.0])
    weights = np.array([0.2, 0.3, 0.5, 0.0])
    actual = env["weighted_edge_pearson"](reference, -2 * reference, weights)
    assert actual == pytest.approx(-1.0)


def test_constant_gene_rejects_the_entire_joint_bootstrap_attempt():
    env = synthetic_statistics()
    cohorts = env["lineage_expression"][LINEAGE]
    tcga = cohorts["TCGA"]
    cptac = cohorts["CPTAC-3"][:7].copy()
    cptac[:, 0] = 0.1
    cptac[6, 0] = 0.4
    cohorts["CPTAC-3"] = cptac
    env.update(BOOTSTRAP_VALID_DRAWS=2, BOOTSTRAP_MAX_ATTEMPTS=3)

    rng = np.random.default_rng(np.random.SeedSequence([20261112, 0, 0]))
    draws = [
        (tcga[rng.integers(len(tcga), size=len(tcga))], cptac[rng.integers(7, size=7)])
        for _ in range(3)
    ]
    first_gene = draws[0][1][:, 0]
    assert np.all(first_gene == 0.1)
    assert np.linalg.norm(first_gene - first_gene.mean()) > 0

    results, failures, attempts = env["bootstrap_lineage"](LINEAGE)
    assert attempts == 3
    assert failures.to_dict("records") == [
        {
            "lineage": LINEAGE,
            "attempt": 1,
            "reason": "CPTAC-3 / gene correlations: Undefined gene correlations: constant gene expression",
        }
    ]
    run.validate_bootstrap(results, failures, LINEAGE, PROGRAMS, 2, 3, attempts)
    for replicate, (left, right) in enumerate(draws[1:], 1):
        actual = results.loc[results["replicate"].eq(replicate), list(run.STATISTICS)]
        expected = independent_statistics(left, right, env["consensus_weight_matrix"])
        np.testing.assert_allclose(actual, expected, atol=1e-14)


def test_structural_statistics_and_shared_deterministic_joint_draws():
    env = synthetic_statistics()
    tcga, cptac = env["lineage_expression"][LINEAGE].values()
    correlation = env["gene_pair_correlations"]
    structural = env["structural_statistics"]
    weights = env["consensus_weight_matrix"]
    assert env["weighted_median"](np.array([4.0, 2.0]), np.array([0.5, 0.5])) == 2.0
    np.testing.assert_allclose(
        structural(correlation(tcga), correlation(cptac))[list(run.STATISTICS)],
        independent_statistics(tcga, cptac, weights),
        atol=1e-14,
    )
    env.update(BOOTSTRAP_VALID_DRAWS=4, BOOTSTRAP_MAX_ATTEMPTS=8)
    results, failures, attempts = env["bootstrap_lineage"](LINEAGE)
    assert failures.empty and attempts == 4
    rng = np.random.default_rng(np.random.SeedSequence([20261112, 0, 0]))
    for replicate in range(1, 5):
        left = tcga[rng.integers(len(tcga), size=len(tcga))]
        right = cptac[rng.integers(len(cptac), size=len(cptac))]
        actual = results.loc[results["replicate"].eq(replicate), list(run.STATISTICS)]
        np.testing.assert_allclose(
            actual, independent_statistics(left, right, weights), atol=1e-14
        )


def test_joint_rejection_is_logged_and_cap_is_enforced():
    env = synthetic_statistics()
    original = env["structural_statistics"]
    calls = 0

    def force_failures(*args):
        nonlocal calls
        calls += 1
        if calls in (1, 3, 4):
            raise ValueError("M / T: undefined weighted denominator")
        return original(*args)

    env.update(
        BOOTSTRAP_VALID_DRAWS=2,
        BOOTSTRAP_MAX_ATTEMPTS=4,
        structural_statistics=force_failures,
    )
    results, failures, attempts = env["bootstrap_lineage"](LINEAGE)
    assert attempts == 4 and results["replicate"].tolist() == [1] * len(PROGRAMS)
    assert failures["attempt"].tolist() == [1, 3, 4]
    assert failures["reason"].str.startswith("M / T").all()
    run.validate_bootstrap(
        results, failures, LINEAGE, PROGRAMS, 2, 4, attempts, complete=False
    )
    with pytest.raises(ValueError, match="accounting"):
        run.validate_bootstrap(
            results, failures, LINEAGE, PROGRAMS, 2, 4, 3, complete=False
        )


@pytest.mark.parametrize(
    "defect", ["stale", "corrupt_results", "corrupt_failures", "incomplete"]
)
def test_checkpoint_reuse_then_rejects_changed_evidence(tmp_path, defect):
    env = synthetic_statistics()
    env.update(BOOTSTRAP_VALID_DRAWS=4, BOOTSTRAP_MAX_ATTEMPTS=8)
    compute = env["bootstrap_lineage"]
    bundle = tmp_path / "bootstrap"
    lineage_path = bundle / LINEAGE
    historical = tmp_path / f"{LINEAGE}_bootstrap.csv"
    historical.write_text("retrospective", encoding="utf-8")
    abandoned = bundle / f".{LINEAGE}-interrupted"
    abandoned.mkdir(parents=True)
    (abandoned / "results.csv").write_text("partial", encoding="utf-8")
    options = {"programs": PROGRAMS, "budget": 4, "cap": 8}
    original = run.checkpoint(bundle, LINEAGE, "reference1", compute, **options)

    def invalid_compute(_):
        pytest.fail("A verified checkpoint should be reused")

    reused = run.checkpoint(bundle, LINEAGE, "reference1", invalid_compute, **options)
    assert original[3] == reused[3]
    pd.testing.assert_frame_equal(original[0], reused[0], check_exact=True)
    assert historical.read_text(encoding="utf-8") == "retrospective"
    assert abandoned.is_dir()
    identity = "reference2" if defect == "stale" else "reference1"
    if defect in ("corrupt_results", "corrupt_failures"):
        file = lineage_path / (defect.removeprefix("corrupt_") + ".csv")
        file.write_bytes(file.read_bytes() + b"changed")
    elif defect == "incomplete":
        (lineage_path / "completion.json").unlink()
    with pytest.raises((ValueError, FileNotFoundError)):
        run.checkpoint(bundle, LINEAGE, identity, invalid_compute, **options)


def prepare_through_notebook(fixture, monkeypatch):
    root = fixture.root
    for name in run.IMPLEMENTATION:
        local = root / name
        local.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(ROOT / name, local)
    monkeypatch.setattr(paths, "Paths", type("ExternalPaths", (paths.Paths,), {"root": root, "raw_data_registry": root / "raw-registry.json"}))
    monkeypatch.setattr(
        inputs,
        "cohort_113",
        lambda root, feature: cohort_loader(
            root,
            feature,
            lineage_counts=fixture.lineage_counts,
            attrition=fixture.attrition,
        ),
    )
    monkeypatch.setattr(
        inputs,
        "tcga_reference",
        lambda root, registry, ids: tcga_loader(
            root,
            registry,
            ids,
            lineage_counts=fixture.tcga_counts,
        ),
    )
    monkeypatch.setenv("NOTEBOOK800_STAGE", "prepare")
    monkeypatch.setenv("NOTEBOOK800_EXECUTION_ID", "synthetic")
    env = {}
    cells(env, 2)
    env["display"] = lambda _: None
    cells(env, *range(3, 12))
    return env


cohort_loader = inputs.cohort_113
tcga_loader = inputs.tcga_reference


def synthetic_normalized(env):
    """Fabricate consumer-side evidence to exercise corruption checks only."""
    directory = env["execution_dir"] / "normalized"
    directory.mkdir()
    frozen = env["frozen_gene_ids"]
    samples = env["sample_metadata"]["file_id"]
    axes = pd.DataFrame(
        [("gene", i, gene) for i, gene in enumerate(frozen, 1)]
        + [("sample", i, sample) for i, sample in enumerate(samples, 1)],
        columns=["axis", "position", "id"],
    )
    axes.to_csv(directory / "axes.csv", index=False)
    pd.DataFrame(
        {
            "file_id": samples,
            "lib.size": 100,
            "norm.factors": 1.0,
            "effective_library_size": 100,
        }
    ).to_csv(directory / "factors.csv", index=False)
    with h5py.File(directory / "logcpm.h5", "w") as handle:
        dataset = handle.create_dataset(
            "logcpm", data=np.ones((len(frozen), len(samples)))
        )
        dataset.attrs["orientation"] = "genes_x_samples"
    (directory / "session.txt").write_text(
        "synthetic consumer fixture", encoding="utf-8"
    )
    manifest = {
        "schema_version": 1,
        "execution_id": directory.parent.name,
        "prepared_sha256": env["preparation_sha256"],
        "normalization": run.NORMALIZATION,
        "r_script_sha256": env["code_identity"][run.SCRIPT],
        "shape": [len(frozen), len(samples)],
        "filtering": {
            "broad_genes": len(GENES),
            "retained_genes": len(GENES),
            "frozen_retained_genes": len(frozen),
        },
        "software": dict.fromkeys(
            ("R", "edgeR", "rhdf5", "jsonlite", "digest"), "fixture"
        ),
        "files": run.file_records(directory, run.NORMALIZED_FILES),
    }
    (directory / "completion.json").write_bytes(run.canonical_json(manifest))
    return directory, manifest


@pytest.mark.parametrize(
    "defect",
    [
        "no_completion",
        "wrong_input",
        "wrong_axes",
        "changed_output",
        "changed_preparation",
        "replaced_context",
    ],
)
def test_preparation_and_normalized_consumer_fail_closed(tmp_path, monkeypatch, defect):
    fixture = Fixture(tmp_path)
    fixture.sources()
    env = prepare_through_notebook(fixture, monkeypatch)
    with pytest.raises(PermissionError):
        cells(env, 12)
    directory, manifest = synthetic_normalized(env)
    if defect == "no_completion":
        (directory / "completion.json").unlink()
    elif defect == "wrong_input":
        manifest["prepared_sha256"] = "0" * 64
    elif defect == "wrong_axes":
        axes_file = directory / "axes.csv"
        pd.read_csv(axes_file).iloc[::-1].to_csv(axes_file, index=False)
        manifest["files"] = run.file_records(directory, run.NORMALIZED_FILES)
    elif defect == "changed_output":
        with h5py.File(directory / "logcpm.h5", "r+") as handle:
            handle["logcpm"][0, 0] = 1.1
    elif defect == "changed_preparation":
        with h5py.File(env["execution_dir"] / "prepared" / "counts.h5", "r+") as handle:
            handle["counts"][0, 0] += 1
    elif defect == "replaced_context":
        env["exchange_context"]["phase4"][inputs.WEIGHTS]["sha256"] = "0" * 64
    if defect != "no_completion":
        (directory / "completion.json").write_bytes(run.canonical_json(manifest))
    env.update(stage="analyze", prepared_pin=env["preparation_sha256"])
    with pytest.raises((FileNotFoundError, ValueError)):
        cells(env, 12)


def rscript():
    direct = os.environ.get("NOTEBOOK800_TEST_RSCRIPT") or shutil.which("Rscript")
    if direct is None:
        pytest.skip("Rscript unavailable (set NOTEBOOK800_TEST_RSCRIPT)")
    check = subprocess.run(
        [
            direct,
            "--vanilla",
            "-e",
            'quit(status = if (all(sapply(c("edgeR","rhdf5","jsonlite","digest"), requireNamespace, quietly=TRUE))) 0 else 1)',
        ],
        capture_output=True,
    )
    if check.returncode:
        pytest.skip("R packages edgeR, rhdf5, jsonlite or digest unavailable")
    return direct


@pytest.mark.parametrize("flagged", [True, False])
@pytest.mark.local_r
def test_actual_r_and_full_notebook_synthetic_handoff(tmp_path, monkeypatch, flagged):
    from runtime_fixture import authorized_exchange
    from pancancer_epigenetics import r_launcher

    fixture = Fixture(tmp_path)
    fixture.sources(flagged=flagged)
    fixture.tcga()
    historical = {
        tmp_path
        / inputs.EXPRESSION_DIR
        / "800_cptac3_frozen_genes_tmm_logcpm.h5": b"historic expression",
        tmp_path
        / "data/interim/phase8/bootstrap"
        / f"{LINEAGE}_bootstrap.csv": b"historic bootstrap",
    }
    for file, payload in historical.items():
        file.parent.mkdir(parents=True, exist_ok=True)
        file.write_bytes(payload)
    env = prepare_through_notebook(fixture, monkeypatch)
    pin = env["preparation_sha256"]
    interrupted = env["execution_dir"] / ".normalization-interrupted"
    interrupted.mkdir()
    (interrupted / "logcpm.h5").write_bytes(b"partial")
    script = tmp_path / run.SCRIPT
    r, env_r = authorized_exchange(tmp_path, "800")
    command = [r, "--vanilla", str(script)]
    blocked = subprocess.run(command, capture_output=True, text=True, env=env_r, cwd=tmp_path)
    assert blocked.returncode and "disabled" in blocked.stderr
    monkeypatch.setenv("NOTEBOOK800_STAGE", "normalize")
    monkeypatch.setenv("NOTEBOOK800_PREPARED_SHA256", "0" * 64)
    env_r.update(NOTEBOOK800_STAGE="normalize", NOTEBOOK800_PREPARED_SHA256="0" * 64)
    invalid = subprocess.run(command, capture_output=True, text=True, env=env_r, cwd=tmp_path)
    assert invalid.returncode and "SHA-256 mismatch" in invalid.stderr
    monkeypatch.setenv("NOTEBOOK800_PREPARED_SHA256", pin)
    success = r_launcher.invoke(tmp_path, "800")
    assert success.returncode == 0
    monkeypatch.setenv("NOTEBOOK800_STAGE", "analyze")
    env = {}
    cells(env, 2)
    env["display"] = lambda _: None
    cells(env, *range(3, 39))
    assert env["cptac3_logcpm"].shape == (fixture.n_genes, 9)
    directory = env["execution_dir"]
    manifest = json.loads((directory / "normalized/completion.json").read_bytes())
    assert manifest["filtering"]["retained_genes"] < len(GENES)
    factors = pd.read_csv(directory / "normalized/factors.csv")
    counts = fixture.star_matrix[[GENES.index(gene) for gene in fixture.frozen], :-1]
    effective = factors["effective_library_size"].to_numpy()
    prior = 2 * effective / effective.mean()
    expected = np.log2((counts + prior) / (effective + 2 * prior) * 1e6)
    np.testing.assert_allclose(env["cptac3_logcpm"].to_numpy(), expected, atol=1e-12)
    matched = env["matched_n_draws"]
    assert len(matched) == 32 * len(fixture.programs)
    assert (
        matched["n_matched"].eq(9).all()
        and matched["subsampled_cohort"].eq("TCGA").all()
    )
    rng = np.random.default_rng(np.random.SeedSequence(20261112, spawn_key=(800, 1)))
    left, right = env["lineage_expression"][LINEAGE].values()
    indices = rng.choice(len(left), 9, replace=False)
    first = independent_statistics(left[indices], right, env["consensus_weight_matrix"])
    np.testing.assert_allclose(
        matched.loc[matched["draw"].eq(1), "Delta_M"], first[:, 1]
    )
    assert len(env["ancestry_sensitivity"]) == (len(fixture.programs) if flagged else 0)
    if flagged:
        expected = independent_statistics(
            left, right[1:], env["consensus_weight_matrix"]
        )
        np.testing.assert_allclose(
            env["ancestry_sensitivity"]["T_retained"], expected[:, 0]
        )
    receipt = json.loads((directory / "receipts/completed/receipt.json").read_bytes())
    assert receipt["preflight"]["status"] == "passed"
    assert receipt["bootstrap"][0]["valid_draws"] == 1000
    assert receipt["expected_program_lineage_family"] == [
        [LINEAGE, program] for program in fixture.programs
    ]
    assert receipt["sensitivity"]["ancestry"]["status"] == (
        "complete" if flagged else "no_affected_lineages"
    )
    assert interrupted.is_dir()
    for file, payload in historical.items():
        assert file.read_bytes() == payload
