"""Exercise 205 and 206 through their actual cells with isolated TCGA-shaped inputs."""

import json
import os
import re
from pathlib import Path
import shutil
import subprocess

import h5py
import numpy as np
import pandas as pd
import pytest

from pancancer_epigenetics import publication_transaction as tx

from pancancer_epigenetics import phase2_programs as programs
from pancancer_epigenetics.phase2_normalization import (
    build_filtered_counts,
    run_normalization,
    validate_normalization,
)
from pancancer_epigenetics.phase2_matrices import build_m_values, mapped_matrix
from pancancer_epigenetics.phase2_reconstruction import matrix_axis_digest
from pancancer_epigenetics.utils.artifact_registry import load_artifact_registry
from pancancer_epigenetics.utils.paths import Paths

ROOT = Paths.root
R_SCRIPT = Path("scripts/r/205_tcga_rnaseq_tmm_logcpm.R")
CELLS = {
    number: json.loads((ROOT / programs.NOTEBOOKS[number]).read_bytes())["cells"]
    for number in (205, 206)
}


def run_cells(number, context, *, first=0, stop=None):
    for index, cell in enumerate(CELLS[number][first:stop], first):
        if cell["cell_type"] != "code":
            continue
        source = "".join(cell["source"])
        # Reduce model dimensions and bootstrap iterations only in the fixture.
        for constant, historical, reduced in (
            ("RNA_PCA_COMPONENTS", "100", 12),
            ("METHYLATION_PCA_COMPONENTS", "100", 12),
            ("RNA_ICA_PCA_COMPONENTS", "100", 12),
            ("RNA_ICA_PCA_COMPONENTS", "500", 12),
            ("METHYLATION_ICA_PCA_COMPONENTS", "500", 12),
            ("ICA_PCA_COMPONENTS", "500", 12),
            ("RNA_ICA_COMPONENTS", "200", 4),
            ("METHYLATION_ICA_COMPONENTS", "300", 4),
            ("BOOTSTRAP_ITERATIONS", "1000", 12),
        ):
            source = re.sub(
                rf"(?m)^( *){constant} = {historical}$", rf"\g<1>{constant} = {reduced}", source
            )
        # Display-only summaries index the fit at the production ranks.
        source = re.sub(
            r"((?:\w*variance|\w*variance_ratio_)\[)(19|49|99|199|299|399|499)\]",
            r"\g<1>11]",
            source,
        )
        exec(compile(source, f"Notebook {number} cell {index}", "exec"), context)


@pytest.fixture
def r_environment():
    executable = os.environ.get("PANCANCER_RSCRIPT")
    if not executable:
        pytest.skip(
            "Set PANCANCER_RSCRIPT and R_LIBS_USER for R 4.3.1/Bioc 3.18 integration."
        )
    result = subprocess.run(
        [
            executable,
            "--vanilla",
            "-e",
            (
                'stopifnot(getRversion() == "4.3.1", BiocManager::version() == "3.18", '
                'packageVersion("edgeR") == "4.0.16", packageVersion("rhdf5") == "2.46.1", '
                'requireNamespace("digest"), requireNamespace("jsonlite"))'
            ),
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    return executable


@pytest.fixture
def workspace(tmp_path, monkeypatch):
    from pancancer_epigenetics.utils import paths as paths_module

    for attr in (
        "config",
        "artifact_registry",
        "expression",
        "metadata",
        "methylation",
        "tumor_programs",
    ):
        monkeypatch.setattr(
            Paths, attr, tmp_path / getattr(Paths, attr).relative_to(ROOT)
        )
    monkeypatch.setattr(Paths, "root", tmp_path)
    monkeypatch.setattr(paths_module, "PROJECT_ROOT", tmp_path)
    for folder in (
        Paths.config,
        Paths.expression,
        Paths.metadata,
        Paths.methylation,
        Paths.tumor_programs,
    ):
        folder.mkdir(parents=True)
    for script in (R_SCRIPT, Path("scripts/r/export_hm450_probe_annotation.R")):
        (tmp_path / script).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(ROOT / script, tmp_path / script)
    for n in (205, 206):
        monkeypatch.setenv(f"PANCANCER_REBUILD_{n}", "1")
    monkeypatch.delenv("PANCANCER_205_SEX_DECISION", raising=False)
    monkeypatch.setenv("MPLBACKEND", "Agg")

    rng = np.random.default_rng(205)
    projects = 24
    per_project = 65
    genes = 128
    probes = 128
    n = projects * per_project
    i = np.arange(n)
    cases = [f"TCGA-ZZ-{k:04d}" for k in i]
    samples = pd.DataFrame(
        {
            "final_sample_column_index": i,
            "case_submitter_id": cases,
            "sample_submitter_id": [f"{case}-01A" for case in cases],
            "project_id": [f"TCGA-P{k:02d}" for k in i // per_project],
            "methylation_platform": np.where(
                i % per_project < 44, programs.HM450, programs.HM27
            ),
            "shared_matrix_column_index": i,
        }
    )
    covariates = samples[programs.SAMPLE_COLUMNS].assign(
        sex_at_birth=np.where(i % 2, "female", "male"),
        absolute_purity=rng.uniform(0.15, 0.85, n),
        consensus_purity_estimate=rng.uniform(0.15, 0.85, n),
        leukocyte_fraction=rng.uniform(0.05, 0.4, n),
        external_panimmune_proliferation_score=rng.normal(size=n),
        gene_assigned_fraction_of_accounted=rng.uniform(0.7, 0.9, n),
        missing_beta_fraction=rng.uniform(0, 0.03, n),
        rna_plate=np.where(i % 3, "AA", "BB"),
        methylation_plate=np.where(i % 4, "CC", "DD"),
    )
    features = pd.DataFrame(
        {
            "matrix_row_index": np.arange(genes),
            "gene_id": [f"ENSG{k:05d}.1" for k in range(genes)],
            "gene_name": [f"GENE{k:03d}" for k in range(genes)],
            "gene_type": "protein_coding",
        }
    )
    mapping = pd.DataFrame(
        {
            "matrix_row_index": np.arange(probes),
            "probe_id": [f"cg{k:08d}" for k in range(probes)],
            "representation": "shared_hm27_hm450",
            "hm450_missing_beta_fraction": 0.0,
        }
    )
    annotation = pd.DataFrame(
        {
            "probe_id": mapping.probe_id,
            "chr": np.resize(["chr1", "chr2", "chrX", "chrY"], probes),
            "pos": np.arange(probes) + 5000,
            **dict.fromkeys(
                [
                    "strand",
                    "Type",
                    "Probe_rs",
                    "Probe_maf",
                    "CpG_rs",
                    "CpG_maf",
                    "SBE_rs",
                    "SBE_maf",
                    "Islands_Name",
                    "Relation_to_Island",
                    "UCSC_RefGene_Name",
                    "UCSC_RefGene_Accession",
                    "UCSC_RefGene_Group",
                    "Enhancer",
                    "Regulatory_Feature_Name",
                    "Regulatory_Feature_Group",
                    "DHS",
                ],
                "positive",
            ),
        }
    )
    annotation.to_csv(
        Paths.metadata / "illumina_hm450_ilmn12_hg19_probe_annotation.csv", index=False
    )
    latent = rng.laplace(size=(4, n))
    count_load = rng.uniform(-0.22, 0.22, (genes, 4))
    beta_load = rng.uniform(-0.22, 0.22, (probes, 4))
    counts = rng.poisson(np.exp(6 + count_load @ latent)).astype(np.uint32)
    beta = (
        1 / (1 + np.exp(-(beta_load @ latent + rng.normal(0, 0.03, (probes, n)))))
    ).astype(np.float32)
    beta[0, 0] = np.nan
    beta[1, 44] = np.nan
    registry = {"schema_version": 1, "artifacts": {}}

    def save(number, suffix, value=None):
        key = f"phase2.{number}.{suffix}"
        path = programs.artifact_paths(number)[key]
        shape = None
        if isinstance(value, dict):
            path.write_text(json.dumps(value), encoding="utf-8")
        elif isinstance(value, np.ndarray):
            np.save(path, np.asfortranarray(value))
            shape = list(value.shape)
        elif isinstance(value, pd.DataFrame):
            value.to_csv(path, index=False)
            shape = list(value.shape)
        identity = (
            programs.file_record(path)
            if value is not None
            else {
                "path": path.relative_to(tmp_path).as_posix(),
                "sha256": "0" * 64,
                "size_bytes": 0,
            }
        )
        registry["artifacts"][key] = {
            **identity,
            "phase": 2,
            "producer": {"type": "notebook", "path": programs.NOTEBOOKS[number]},
            "status": "frozen",
            "artifact_role": "data",
            "shape": shape,
            "inputs": [],
        }
        return identity

    final_artifacts = {}
    for key, suffix, table in (
        ("sample_mapping", "final_sample_mapping", samples),
        ("probe_mapping", "final_probe_mapping", mapping),
        ("rna_feature_index", "final_rna_feature_index", features),
    ):
        final_artifacts[key] = {
            **save(203, suffix, table),
            "rows": len(table),
            "columns": len(table.columns),
            "column_names": table.columns.tolist(),
        }
    for key, suffix, matrix, row, column in (
        ("rna_matrix", "final_rna_counts", counts, "gene", "final_sample_column_index"),
        (
            "shared_methylation_matrix",
            "final_shared_methylation_betas",
            beta,
            "shared_probe_mapping.matrix_row_index",
            "shared_matrix_column_index",
        ),
    ):
        final_artifacts[key] = {
            **save(203, suffix, matrix),
            "shape": list(matrix.shape),
            "dtype": matrix.dtype.name,
            "row_axis": row,
            "column_axis": column,
            "fortran_order": True,
        }
    save(
        203,
        "final_consumables_metadata",
        {
            "status": "published",
            "notebook": Path(programs.NOTEBOOKS[203]).name,
            "cohort_definition": {
                "primary_case_count": n,
                "selection_unit": "one primary tumor case",
                "methylation_platform_counts": samples.methylation_platform.value_counts().to_dict(),
                "ordered_sample_axis_sha256": matrix_axis_digest(
                    samples,
                    [
                        "case_submitter_id",
                        "sample_submitter_id",
                        "final_sample_column_index",
                    ],
                ),
            },
            "final_artifacts": final_artifacts,
        },
    )
    save(204, "confounder_covariates", covariates)
    for number in (205, 206):
        for key in programs.artifact_paths(number):
            save(number, key.split(".")[-1])
    Paths.artifact_registry.write_text(json.dumps(registry), encoding="utf-8")
    read = programs.read_tcga_inputs
    monkeypatch.setattr(
        programs, "read_tcga_inputs", lambda registry: read(registry, expected_cases=n)
    )
    return counts, beta, samples[programs.SAMPLE_COLUMNS], features


def context():
    return {"display": lambda *_: None}


def release(namespace):
    namespace["rebuild"].release_lock()


def approve(packet, path, monkeypatch, *, exclude_first=False):
    decision = {
        "schema_version": 1,
        "evidence_sha256": packet["evidence_sha256"],
        "approved_by": "Synthetic fixture",
        "dispositions": {
            row["pair_sha256"]: {
                "status": (
                    programs.EXCLUDED
                    if exclude_first and index == 0
                    else programs.RETAINED
                ),
                "reason": "Synthetic disposition exercising the guarded flow.",
            }
            for index, row in enumerate(packet["candidates"])
        },
    }
    path.write_text(json.dumps(decision), encoding="utf-8")
    monkeypatch.setenv("PANCANCER_205_SEX_DECISION", str(path))


def test_unauthorized_and_invalid_inputs(workspace, monkeypatch):
    output = next(iter(programs.artifact_paths(205).values()))
    output.write_bytes(b"prior output")
    monkeypatch.delenv("PANCANCER_REBUILD_205")
    with pytest.raises(PermissionError):
        run_cells(205, context(), stop=3)
    assert output.read_bytes() == b"prior output"
    monkeypatch.delenv("PANCANCER_REBUILD_206")
    with pytest.raises(PermissionError):
        run_cells(206, context(), stop=3)
    upstream = programs.artifact_paths(204)["phase2.204.confounder_covariates"]
    upstream.write_bytes(b"changed")
    monkeypatch.setenv("PANCANCER_REBUILD_205", "1")
    current = context()
    with pytest.raises(ValueError, match="registered size"):
        run_cells(205, current, stop=4)
    release(current)
    journal = programs.Reconstruction.journal_path(
        Paths.artifact_registry, programs.NOTEBOOKS[203]
    )
    journal.write_text("{}")
    current = context()
    with pytest.raises(RuntimeError, match="pending recovery"):
        run_cells(205, current, stop=4)
    release(current)


def test_filtered_count_and_normalization_validation(workspace, tmp_path):
    counts, _, samples, genes = workspace
    genes = genes.iloc[[0, 3, 5]].reset_index(drop=True)
    counts[0, 3] = np.uint32(2**31 + 19)
    path = tmp_path / "counts.h5"
    sizes = build_filtered_counts(counts, path, genes, samples, chunk_rows=2)
    with h5py.File(path) as handle:
        assert handle["counts"].dtype == np.uint32
        np.testing.assert_array_equal(handle["counts"][:], counts[[0, 3, 5]])
    np.testing.assert_array_equal(sizes, counts[[0, 3, 5]].sum(axis=0, dtype=np.uint64))
    with pytest.raises(ValueError, match="row indices"):
        build_filtered_counts(
            counts, tmp_path / "reordered.h5", genes.iloc[::-1], samples, chunk_rows=2
        )
    expression = tmp_path / "bad_expression.h5"
    factors, session = tmp_path / "factors.csv", tmp_path / "session.txt"
    with h5py.File(expression, "w") as handle:
        handle.create_dataset(
            "logcpm", shape=(3, len(samples)), dtype=np.float64
        ).attrs["orientation"] = "genes_x_samples"
    session.write_text("session")
    samples.assign(
        **{
            "lib.size": sizes,
            "norm.factors": -1,
            "effective_library_size": -sizes.astype(float),
        }
    ).to_csv(factors, index=False)
    with pytest.raises(ValueError, match="normalization factors"):
        validate_normalization(
            expression, factors, session, genes, samples, sizes, chunk_rows=2
        )
    with h5py.File(expression, "w") as handle:
        handle.create_dataset("logcpm", shape=(2, len(samples)), dtype=np.float64)
    with pytest.raises(ValueError, match="axes"):
        validate_normalization(
            expression, factors, session, genes, samples, sizes, chunk_rows=2
        )


@pytest.mark.local_r
def test_sequential_reconstruction(workspace, r_environment, tmp_path, monkeypatch):
    from runtime_fixture import authorized_exchange

    authorized_exchange(tmp_path, "205")
    n205 = context()
    from pancancer_epigenetics import method205
    from pancancer_epigenetics.current_evidence import identity
    gate = 99
    initial_registry = Paths.artifact_registry.read_bytes()
    binding = dict(run="synthetic", attempt="fixture", policy=identity("fixture"),
                   preparation=identity("prepared"), stage="205", rules=method205.RULES, branch="primary")
    with pytest.raises(PermissionError, match="Missing current"):
        method205.active(None)
    def fixture_gate(ns):
        folder = tmp_path / ("proof" + str(len(list(tmp_path.glob("proof*")))))
        folder.mkdir()
        monkeypatch.setattr(method205,"active",lambda args:(folder,binding))
        run_cells(205, ns, stop=gate)
        method205.anchor(folder, binding)
    fixture_gate(n205)
    with pytest.raises(RuntimeError, match="Scientific review required"):
        programs.apply_sex_decision(n205["pair_sex_sensitivity_summary"],n205["sex_review_evidence"])
    assert not any(path.exists() for path in programs.artifact_paths(205).values())
    assert Paths.artifact_registry.read_bytes() == initial_registry
    rebuild = n205["rebuild"]
    assert rebuild.release_lock.alive
    assert not rebuild.journal.exists()
    staged = {
        final: programs.file_record(final, candidate=candidate)
        for final, candidate in rebuild.candidates.items()
    }
    assert len(staged) == 8
    assert not any(path.exists() for path in staged)
    packet = n205["sex_review_evidence"]
    decision_file = tmp_path / "approved.json"
    changed_summary = n205["pair_sex_sensitivity_summary"].copy()
    changed_summary["candidate_pair"] = [
        f"CROSS_OMIC_PAIR_{i + 90:02d}" for i in range(len(changed_summary))
    ]
    changed = programs.decision_evidence(
        changed_summary,
        n205["sex_sensitivity_pair_comparison"],
        n205["cross_omic_methylation_chromosome_summary"],
        n205["cross_omic_methylation_sex_summary"],
        tuple(
            n205[name]
            for name in (
                "rna_candidate_score_table",
                "methylation_candidate_score_table",
                "rna_candidate_loading_table",
                "methylation_candidate_loading_table",
            )
        ),
        packet["sources"],
    )
    assert [row["pair_sha256"] for row in changed["candidates"]] == [
        row["pair_sha256"] for row in packet["candidates"]
    ]
    approve(changed, decision_file, monkeypatch)
    with pytest.raises(ValueError, match="current evidence"):
        programs.apply_sex_decision(changed_summary,packet)
    assert n205["sex_review_evidence"] == packet
    assert rebuild.release_lock.alive
    assert Paths.artifact_registry.read_bytes() == initial_registry

    approve(
        packet, decision_file, monkeypatch, exclude_first=len(packet["candidates"]) > 1
    )
    registry = json.loads(initial_registry)
    registry["artifacts"]["phase2.204.confounder_covariates"]["sha256"] = "0" * 64
    try:
        Paths.artifact_registry.write_text(json.dumps(registry), encoding="utf-8")
        with pytest.raises(ValueError, match="upstream registered snapshot changed"):
            run_cells(205, n205, first=gate, stop=gate + 1)
    finally:
        Paths.artifact_registry.write_bytes(initial_registry)

    def unexpected_rebuild(*_args, **_kwargs):
        pytest.fail(
            "Continuation reran normalization, M-value construction or a PCA/ICA fit."
        )

    with monkeypatch.context() as patch:
        patch.setitem(n205, "run_normalization", unexpected_rebuild)
        patch.setitem(n205, "write_m_value_receipt", unexpected_rebuild)
        patch.setattr(n205["PCA"], "fit_transform", unexpected_rebuild)
        patch.setattr(n205["FastICA"], "fit_transform", unexpected_rebuild)
        run_cells(205, n205, first=gate, stop=gate + 1)
        run_cells(205, n205, first=gate)
    assert n205["rebuild"] is rebuild
    assert not rebuild.release_lock.alive
    assert n205["sex_review_evidence"] == packet
    assert {path: programs.file_record(path) for path in staged} == staged
    assert n205["refreshed_output_count"] == 11
    assert len(n205["companion_identities"]) == 5
    for path, record in n205["companion_identities"].items():
        assert programs.file_record(path)["sha256"] == record["sha256"]

    n205["RNA_TMM_LOGCPM_H5_PATH"].write_bytes(b"superseded expression")
    n205["RNA_COUNTS_H5_PATH"].unlink()
    n205 = context()
    fixture_gate(n205)
    run_cells(205, n205, first=gate)
    assert n205["refreshed_output_count"] == 11

    n206 = context()
    run_cells(206, n206)
    assert n206["refreshed_output_count"] == 2
    assert len(n206["companion_identities"]) == 6
    assert len(n206["retained_candidates"]) == n205["retained_candidate_count"]
    registry = load_artifact_registry(Paths.artifact_registry)
    for number in (205, 206):
        programs.registered_bundle(registry, number, inputs=True)
    receipt = n205["methylation_intermediate"]
    scores = n205["methylation_candidate_score_table"]
    loadings = n205["methylation_candidate_loading_table"]
    with pytest.raises((AssertionError, ValueError)):
        programs.authenticate_m_values(
            receipt, n205["tcga"], scores.iloc[::-1].reset_index(drop=True), loadings
        )
    with pytest.raises((AssertionError, ValueError)):
        programs.authenticate_m_values(
            receipt, n205["tcga"], scores, loadings.iloc[::-1].reset_index(drop=True)
        )
    _, axis = programs.methylation_intermediate_paths()
    original_axis = axis.read_bytes()
    ordered_axis = pd.read_csv(axis)
    ordered_axis.iloc[::-1].to_csv(axis, index=False)
    with pytest.raises(ValueError, match="model probe axis is not contiguous"):
        programs.authenticate_m_values(
            {
                **receipt,
                "probe_axis": {
                    **programs.file_record(axis),
                    "shape": list(ordered_axis.shape),
                },
            },
            n205["tcga"],
            scores,
            loadings,
        )
    axis.write_bytes(original_axis)

    def restart_publication():
        run_cells(206, n206, first=2, stop=3)
        run_cells(206, n206, first=79)

    destinations = [
        *programs.artifact_paths(206).values(),
        *n206["companion_identities"],
    ]
    reference = {path: path.read_bytes() for path in destinations}
    for state in ("complete", "stale", "incomplete"):
        if state == "stale":
            destinations[0].write_bytes(b"superseded evidence")
            destinations[2].write_bytes(b"superseded companion")
        if state == "incomplete":
            destinations[0].unlink()
            destinations[2].unlink()
        restart_publication()
        assert all(path.read_bytes() == data for path, data in reference.items())

    from pancancer_epigenetics import phase2_reconstruction as publication

    old_registry = load_artifact_registry(Paths.artifact_registry)
    verify = publication.verify_identity

    def fail_verification(path, record):
        if path == destinations[1]:
            assert load_artifact_registry(Paths.artifact_registry) != old_registry
            raise ValueError("synthetic failure after registry refresh")
        verify(path, record)

    n206["program_robustness_metadata"]["test_revision"] = "synthetic candidate"
    with monkeypatch.context() as patch:
        patch.setattr(publication, "verify_identity", fail_verification)
        with pytest.raises(ValueError, match="after registry refresh"):
            restart_publication()
    del n206["program_robustness_metadata"]["test_revision"]
    assert load_artifact_registry(Paths.artifact_registry) == old_registry
    assert all(path.read_bytes() == data for path, data in reference.items())

    replace = tx.promote
    recover = programs.Reconstruction._recover

    def interrupt_promotion(path, target, displaced):
        if target == destinations[0] and path.name == target.name:
            raise KeyboardInterrupt("synthetic interruption")
        return replace(path, target, displaced)

    def defer_recovery(rebuild):
        if rebuild.journal.exists():
            raise OSError("synthetic kernel termination")
        recover(rebuild)

    with monkeypatch.context() as patch:
        patch.setattr(tx, "promote", interrupt_promotion)
        patch.setattr(programs.Reconstruction, "_recover", defer_recovery)
        with pytest.raises(RuntimeError, match="recovery is pending"):
            restart_publication()
    assert n206["rebuild"].journal.exists()
    restart_publication()
    assert not n206["rebuild"].journal.exists()
    assert all(path.read_bytes() == data for path, data in reference.items())


def test_known_m_values(tmp_path):
    platforms = np.array([programs.HM27, programs.HM450] * 20)
    source = np.array(
        [[0.25, 0.75] * 20, [0.50, 0.50] * 20, [0.75, 0.25] * 20], dtype=np.float32
    )
    source[0, 0] = np.nan
    source[2, 1] = np.nan
    path = tmp_path / "m.npy"
    summary = build_m_values(
        source, path, np.array([0, 2]), platforms, maximum_missing=0.05, chunk_rows=1
    )
    with mapped_matrix(path) as values:
        expected = np.array(
            [[-np.log2(3), np.log2(3)] * 20, [np.log2(3), -np.log2(3)] * 20],
            dtype=np.float32,
        )
        np.testing.assert_allclose(values, expected, rtol=1e-6)
        assert values.dtype == np.float32
    assert summary["imputed_values_by_platform"] == {
        programs.HM27: 1,
        programs.HM450: 1,
    }
    source[0, 0] = 0
    with pytest.raises(ValueError, match="Undefined M-values"):
        build_m_values(
            source,
            tmp_path / "undefined.npy",
            np.array([0]),
            platforms,
            maximum_missing=0.05,
            chunk_rows=1,
        )


@pytest.mark.local_r
def test_r_numerical_agreement_and_stale_exchange(
    workspace, r_environment, tmp_path, monkeypatch
):
    _, _, samples, genes = workspace
    samples = samples.iloc[[0, 1, 2, 44, 45]].reset_index(drop=True)
    samples["final_sample_column_index"] = np.arange(len(samples))
    genes = genes.iloc[[0, 2, 4]].reset_index(drop=True)
    counts = np.array(
        [
            [314, 700, 534, 209, 650],
            [30, 50, 75, 300, 230],
            [45, 61, 72, 29, 81],
            [17, 20, 50, 40, 80],
            [22, 211, 257, 131, 121],
        ],
        dtype=np.uint32,
    )
    counts[0, 2] = np.uint32(2**31 + 19)
    inputs = {
        key: Paths.expression / name
        for key, name in (
            ("counts", "counts.h5"),
            ("genes", "genes.csv"),
            ("samples", "samples.csv"),
        )
    }
    outputs = {
        key: Paths.expression / name
        for key, name in (
            ("expression", "expression.h5"),
            ("factors", "factors.csv"),
            ("session", "session.txt"),
        )
    }
    rebuild = programs.Reconstruction(
        programs.NOTEBOOKS[205],
        "PANCANCER_REBUILD_205",
        Paths.artifact_registry,
        Paths.root,
    )
    from runtime_fixture import authorized_exchange

    _, approved_env = authorized_exchange(tmp_path, "205")
    subprocess_run = subprocess.run
    calls = []

    def observe_exchange(args, **options):
        calls.append((Path(args[3]).read_bytes(), args[4]))
        return subprocess_run(args, **options)

    with monkeypatch.context() as patch:
        patch.setattr(subprocess, "run", observe_exchange)
        run_normalization(
            rebuild,
            Paths.root / R_SCRIPT,
            counts,
            genes,
            samples,
            inputs,
            outputs,
            {"synthetic": "current"},
            {"minimum_cpm": 1},
            chunk_rows=2,
        )
    assert len(calls) == 1
    manifest_bytes, manifest_sha = calls[0]
    expected_script = tmp_path / "expected.R"
    expected_script.write_text(
        "library(edgeR)\n"
        "counts <- matrix(c(314,700,2147483667,209,650,45,61,72,29,81,22,211,257,131,121), "
        "nrow=3, byrow=TRUE)\n"
        'dge <- calcNormFactors(DGEList(counts=counts), method="TMM")\n'
        "value <- cpm(dge, log=TRUE, prior.count=2, normalized.lib.sizes=TRUE)\n"
        'write.table(value, commandArgs(TRUE)[1], sep=",", row.names=FALSE, col.names=FALSE)\n'
        'write.table(dge$samples$norm.factors, commandArgs(TRUE)[2], sep=",", row.names=FALSE, col.names=FALSE)\n',
        encoding="utf-8",
    )
    expected_path, factors_path = (
        tmp_path / "expected.csv",
        tmp_path / "expected-factors.csv",
    )
    subprocess_run(
        [
            r_environment,
            "--vanilla",
            str(expected_script),
            str(expected_path),
            str(factors_path),
        ],
        check=True,
    )
    with h5py.File(rebuild.stage(outputs["expression"])) as handle:
        assert handle["logcpm"].shape == (len(genes), len(samples))
        assert handle["logcpm"].dtype == np.float64
        np.testing.assert_allclose(
            handle["logcpm"][:], np.loadtxt(expected_path, delimiter=","), rtol=1e-13
        )
    factors = pd.read_csv(rebuild.stage(outputs["factors"]))
    np.testing.assert_allclose(
        factors["norm.factors"], np.loadtxt(factors_path), rtol=1e-13
    )
    manifest = tmp_path / "exchange.json"
    manifest.write_bytes(manifest_bytes)
    result = tmp_path / "receipt.json"
    args = [
        r_environment,
        "--vanilla",
        str(Paths.root / R_SCRIPT),
        str(manifest),
        manifest_sha,
        str(result),
    ]
    manifest.write_bytes(manifest_bytes + b"\n")
    rejected = subprocess_run(args, capture_output=True, text=True, env=approved_env, cwd=tmp_path)
    assert rejected.returncode and "does not match its SHA-256" in rejected.stderr
    manifest.write_bytes(manifest_bytes)
    rebuild.stage(inputs["samples"]).write_bytes(b"stale")
    rejected = subprocess_run(args, capture_output=True, text=True, env=approved_env, cwd=tmp_path)
    assert rejected.returncode and "identity differs for samples" in rejected.stderr
    assert not result.exists()
    rebuild.release_lock()


@pytest.mark.parametrize("mode",["no_discovery","no_primary"])
@pytest.mark.local_r
def test_ab_empty(workspace,r_environment,tmp_path,monkeypatch,mode):
    from runtime_fixture import authorized_exchange
    from pancancer_epigenetics import method205 as a
    authorized_exchange(tmp_path,"205")
    folder=tmp_path/"proof"
    folder.mkdir()
    binding=dict(run="fixture",attempt="a",stage="205",rules=a.RULES,branch="strict")
    monkeypatch.setattr(a,"active",lambda args:(folder,binding))
    ns=context()
    run_cells(205,ns,stop=73)
    if mode=="no_discovery":
        ns["cross_omic_candidate_pairs"]=ns["cross_omic_candidate_pairs"].iloc[:0].copy()
    run_cells(205,ns,first=73,stop=84)
    if mode=="no_primary":
        ns["methylation_hm450_sex_metadata"]["sex_at_birth"]="male"
        ns["methylation_hm450_sex_metadata"]["binary_sex_available"]=True
    run_cells(205,ns,first=84,stop=99)
    a.anchor(folder,binding)
    run_cells(205,ns,first=99)
    assert ns["program_discovery_metadata"]["cross_omic_candidates"]["route"]==mode
    ns2=context()
    run_cells(206,ns2)
    assert ns2["program_robustness_metadata"]["profile"]["route"]=="empty"
    assert ns2["refreshed_output_count"]==2
