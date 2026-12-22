"""Authenticated TCGA program-discovery and robustness handoffs."""

import json
import os
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd

from pancancer_epigenetics.phase2_reconstruction import (
    Reconstruction,
    declared_artifact,
    matrix_axis_digest,
    verify_identity,
    verify_shape,
    write_verified_csv,
    write_verified_json,
)
from pancancer_epigenetics.utils.artifact_registry import load_artifact_registry
from pancancer_epigenetics.utils.file_checks import calculate_sha256
from pancancer_epigenetics.utils.paths import Paths

NOTEBOOKS = {
    203: "203_tcga_multiomic_integration",
    204: "204_tcga_confounder_assessment",
    205: "205_tcga_epigenetic_transcriptomic_program_discovery",
    206: "206_tcga_tumor_program_robustness",
}
NOTEBOOKS = {
    number: f"notebooks/phase2_tumor_discovery_layer/{stem}.ipynb"
    for number, stem in NOTEBOOKS.items()
}
SAMPLE_COLUMNS = [
    "final_sample_column_index",
    "case_submitter_id",
    "sample_submitter_id",
    "project_id",
    "methylation_platform",
]
PROBE_COLUMNS = [
    "model_matrix_row_index",
    "shared_matrix_row_index",
    "matrix_row_index",
    "probe_id",
]
PAIR_COLUMNS = ["candidate_pair", "rna_component", "methylation_component"]
HM27 = "Illumina Human Methylation 27"
HM450 = "Illumina Human Methylation 450"
RETAINED = "retained_after_sex_sensitivity"
EXCLUDED = "excluded_sex_at_birth_sensitive"
RNA_STEM = "tcga_primary_tumor_rnaseq_program_discovery"


def artifact_paths(number):
    """Resolve explicit declarations relative to the current project paths."""
    expression, methylation, metadata, programs = (
        Paths.expression,
        Paths.methylation,
        Paths.metadata,
        Paths.tumor_programs,
    )
    declarations = {
        203: {
            "final_rna_counts": expression
            / "tcga_primary_tumor_rnaseq_final_case_level_unstranded_raw_counts.npy",
            "final_rna_feature_index": expression
            / "tcga_primary_tumor_rnaseq_final_case_level_gene_feature_index.csv",
            "final_shared_methylation_betas": methylation
            / "tcga_primary_tumor_methylation_shared_hm27_hm450_final_case_level_beta_values.npy",
            "final_sample_mapping": metadata
            / "tcga_primary_tumor_multiomic_final_case_level_sample_mapping.csv",
            "final_probe_mapping": metadata
            / "tcga_primary_tumor_methylation_final_probe_mapping.csv",
            "final_consumables_metadata": metadata
            / "tcga_primary_tumor_multiomic_final_consumables_metadata.json",
        },
        204: {
            "confounder_covariates": metadata
            / "tcga_primary_tumor_multiomic_confounder_covariates.csv",
        },
        205: {
            "rna_program_discovery_expression": expression
            / f"{RNA_STEM}_tmm_logcpm.h5",
            "rna_program_discovery_gene_metadata": expression
            / f"{RNA_STEM}_filtered_gene_metadata.csv",
            "rna_program_discovery_sample_metadata": expression
            / f"{RNA_STEM}_sample_metadata.csv",
            "candidate_pair_catalog": programs
            / "tcga_primary_tumor_cross_omic_candidate_pair_catalog.csv",
            "rna_candidate_scores": programs
            / "tcga_primary_tumor_rna_ica_candidate_scores.csv",
            "rna_candidate_gene_loadings": programs
            / "tcga_primary_tumor_rna_ica_candidate_gene_loadings.csv",
            "methylation_candidate_scores": programs
            / "tcga_primary_tumor_hm450_ica_candidate_scores.csv",
            "methylation_candidate_probe_loadings": programs
            / "tcga_primary_tumor_hm450_ica_candidate_probe_loadings.csv",
            "project_correlations": programs
            / "tcga_primary_tumor_cross_omic_candidate_project_correlations.csv",
            "sex_sensitivity_correlations": programs
            / "tcga_primary_tumor_cross_omic_matched_sex_sensitivity.csv",
            "program_discovery_metadata": programs
            / "tcga_primary_tumor_program_discovery_metadata.json",
        },
        206: {
            "robustness_evidence": programs
            / "tcga_cross_omic_candidate_program_robustness_evidence.csv",
            "robustness_metadata": programs
            / "tcga_cross_omic_candidate_program_robustness_metadata.json",
        },
    }
    return {
        f"phase2.{number}.{key}": path for key, path in declarations[number].items()
    }


def file_record(path, *, candidate=None):
    observed = path if candidate is None else candidate
    return {
        "path": path.relative_to(Paths.root).as_posix(),
        "size_bytes": observed.stat().st_size,
        "sha256": calculate_sha256(observed),
    }


def check_recovery(numbers):
    for number in numbers:
        journal = Reconstruction.journal_path(
            Paths.artifact_registry, NOTEBOOKS[number]
        )
        if journal.exists():
            raise RuntimeError(
                f"Notebook {number} publication is pending recovery: {journal}"
            )


def registered_bundle(registry, number, *, inputs):
    if inputs:
        check_recovery([number])
    paths = artifact_paths(number)
    records = {
        key: declared_artifact(registry, key, NOTEBOOKS[number], path, Paths.root)
        for key, path in paths.items()
    }
    if inputs:
        for key, path in paths.items():
            verify_identity(path, records[key])
        check_recovery([number])
    elif {
        key
        for key, record in registry["artifacts"].items()
        if record["producer"].get("path") == NOTEBOOKS[number]
    } != paths.keys():
        raise ValueError(f"Unexpected output declarations for Notebook {number}.")
    return records


def read_registered(path, record, **options):
    if path.suffix == ".json":
        value = json.loads(path.read_text(encoding="utf-8"))
    else:
        value = pd.read_csv(path, **options)
    verify_shape(value, record, path)
    return value


def ordered_keys(table, columns, label):
    keys = table[columns]
    if keys.isna().any().any() or keys.duplicated().any():
        raise ValueError(f"Missing or duplicate {label} keys.")


def ordered_rows(values, limit):
    values = np.asarray(values)
    if (
        values.ndim != 1
        or values.dtype.kind not in "ui"
        or not len(values)
        or (values < 0).any()
        or (values >= limit).any()
        or (values[1:] <= values[:-1]).any()
    ):
        raise ValueError("Matrix row indices must be unique, ordered and in range.")
    return values


def validate_samples(samples):
    ordered_keys(samples, SAMPLE_COLUMNS, "sample")
    for key in ("case_submitter_id", "sample_submitter_id"):
        ordered_keys(samples, [key], key)
    if (
        not np.array_equal(samples[SAMPLE_COLUMNS[0]], np.arange(len(samples)))
        or not samples.case_submitter_id.is_monotonic_increasing
        or not samples.sample_submitter_id.str[:12].eq(samples.case_submitter_id).all()
        or set(samples.methylation_platform) != {HM27, HM450}
    ):
        raise ValueError("The TCGA sample axes do not match the cohort definition.")


def read_tcga_inputs(registry, expected_cases=9_965):
    paths = artifact_paths(203) | artifact_paths(204)
    records = registered_bundle(registry, 203, inputs=True) | registered_bundle(
        registry, 204, inputs=True
    )
    handoff_id = "phase2.203.final_consumables_metadata"
    metadata = read_registered(paths[handoff_id], records[handoff_id])
    cohort = metadata["cohort_definition"]
    if (
        metadata["status"] != "published"
        or metadata["notebook"] != Path(NOTEBOOKS[203]).name
        or cohort["primary_case_count"] != expected_cases
        or cohort["selection_unit"] != "one primary tumor case"
    ):
        raise ValueError("Notebook 203 metadata does not describe the accepted cohort.")

    values = {"consumables": metadata}
    specifications = {
        "rna_matrix": (
            "final_rna_counts",
            np.uint32,
            "gene",
            "final_sample_column_index",
        ),
        "shared_methylation_matrix": (
            "final_shared_methylation_betas",
            np.float32,
            "shared_probe_mapping.matrix_row_index",
            "shared_matrix_column_index",
        ),
        "rna_feature_index": ("final_rna_feature_index",),
        "sample_mapping": ("final_sample_mapping",),
        "probe_mapping": ("final_probe_mapping",),
    }
    for key, (suffix, *matrix_spec) in specifications.items():
        artifact_id = f"phase2.203.{suffix}"
        record, path = records[artifact_id], paths[artifact_id]
        handoff = metadata["final_artifacts"][key]
        if any(
            handoff[field] != record[field]
            for field in ("path", "size_bytes", "sha256")
        ):
            raise ValueError(f"Consumables metadata identifies a different {key}.")
        if matrix_spec:
            dtype, row_axis, column_axis = matrix_spec
            matrix = np.load(path, mmap_mode="r", allow_pickle=False)
            try:
                verify_shape(matrix, record, path)
                if (
                    list(matrix.shape) != handoff["shape"]
                    or matrix.dtype != dtype
                    or matrix.dtype.name != handoff["dtype"]
                    or handoff["row_axis"] != row_axis
                    or handoff["column_axis"] != column_axis
                    or (
                        handoff.get("fortran_order") is not None
                        and handoff["fortran_order"] != bool(matrix.flags.f_contiguous)
                    )
                ):
                    raise ValueError(f"Invalid matrix declaration for {key}.")
            finally:
                matrix._mmap.close()
            values[key] = path
        else:
            table = read_registered(path, record, low_memory=False)
            if (
                table.shape != (handoff["rows"], handoff["columns"])
                or table.columns.tolist() != handoff["column_names"]
            ):
                raise ValueError(f"Invalid table declaration for {key}.")
            values[key] = table

    samples = (
        values["sample_mapping"].sort_values(SAMPLE_COLUMNS[0]).reset_index(drop=True)
    )
    validate_samples(samples)
    axis_digest = cohort.get("ordered_sample_axis_sha256")
    if (
        len(samples) != expected_cases
        or not np.array_equal(
            samples["shared_matrix_column_index"], samples[SAMPLE_COLUMNS[0]]
        )
        or samples.methylation_platform.value_counts().to_dict()
        != cohort["methylation_platform_counts"]
        or (
            axis_digest is not None
            and axis_digest
            != matrix_axis_digest(
                samples, ["case_submitter_id", "sample_submitter_id", SAMPLE_COLUMNS[0]]
            )
        )
    ):
        raise ValueError("Sample mappings differ from the 203 consumables metadata.")
    features = (
        values["rna_feature_index"]
        .sort_values("matrix_row_index")
        .reset_index(drop=True)
    )
    probes = values["probe_mapping"]
    shared = (
        probes.loc[probes.representation.eq("shared_hm27_hm450")]
        .sort_values("matrix_row_index")
        .reset_index(drop=True)
    )
    for key, axis, column in (
        ("rna_matrix", features, "gene_id"),
        ("shared_methylation_matrix", shared, "probe_id"),
    ):
        ordered_keys(axis, [column], key)
        if not np.array_equal(
            axis["matrix_row_index"], np.arange(len(axis))
        ) or metadata["final_artifacts"][key]["shape"] != [len(axis), len(samples)]:
            raise ValueError(f"Ordered feature and sample axes do not match {key}.")
    covariate_id = "phase2.204.confounder_covariates"
    covariates = read_registered(paths[covariate_id], records[covariate_id])
    pd.testing.assert_frame_equal(
        covariates[SAMPLE_COLUMNS], samples[SAMPLE_COLUMNS], obj="204 sample axis"
    )
    check_recovery([203, 204])
    return values | {
        "sample_mapping": samples,
        "rna_feature_index": features,
        "shared_probes": shared,
        "covariates": covariates,
        "source_artifacts": records,
    }


def recheck_sources(records):
    check_recovery(sorted({int(key.split(".")[1]) for key in records}))
    registry = load_artifact_registry(Paths.artifact_registry)
    if any(registry["artifacts"].get(key) != record for key, record in records.items()):
        raise ValueError("An upstream registered snapshot changed during execution.")


def stage_metadata_and_publish(
    rebuild, paths, shapes, metadata, companions, records, *, pinned=None
):
    """Stage the consumer handoff last and publish the complete validated bundle."""
    metadata_paths = {path for path in paths.values() if path.suffix == ".json"}
    if (
        len(metadata_paths) != 1
        or shapes.keys() != set(paths.values()) - metadata_paths
    ):
        raise ValueError("Unexpected registered candidate coverage.")
    (metadata_path,) = metadata_paths
    write_verified_json(rebuild.stage(metadata_path), metadata)
    outputs = {key: (path, shapes.get(path)) for key, path in paths.items()}
    identities = {}
    for path in paths.values():
        candidate = rebuild.stage(path)
        if pinned is not None and path in pinned:
            verify_identity(candidate, pinned[path])
            identities[path] = pinned[path]
        else:
            identities[path] = file_record(path, candidate=candidate)
    for path, record in companions.items():
        verify_identity(rebuild.stage(path), record)
    recheck_sources(records)
    return rebuild.publish(
        outputs,
        identities=identities,
        companions=companions,
        companion_identities=companions,
    )


def methylation_intermediate_paths():
    matrix = (
        Paths.methylation
        / "tcga_primary_tumor_shared_methylation_program_discovery_m_values.npy"
    )
    return matrix, matrix.with_suffix(".probe_axis.csv")


def validate_probe_axis(axis, shared):
    ordered_keys(axis, ["probe_id"], "model probe")
    if not np.array_equal(axis[PROBE_COLUMNS[0]], np.arange(len(axis))):
        raise ValueError("The model probe axis is not contiguous.")
    shared_rows = ordered_rows(axis[PROBE_COLUMNS[1]], len(shared))
    pd.testing.assert_frame_equal(
        axis[PROBE_COLUMNS[2:]],
        shared.iloc[shared_rows][PROBE_COLUMNS[2:]].reset_index(drop=True),
        check_dtype=False,
        check_exact=True,
        obj="M-value mapping to shared probes",
    )


def sample_axis_record(samples):
    return {
        "columns": SAMPLE_COLUMNS,
        "count": len(samples),
        "sha256": matrix_axis_digest(samples, SAMPLE_COLUMNS),
    }


def write_m_value_receipt(
    rebuild, source, model, shared, samples, records, *, maximum_missing, chunk_rows
):
    from pancancer_epigenetics.phase2_matrices import build_m_values

    matrix, axis = methylation_intermediate_paths()
    mapping = model[PROBE_COLUMNS]
    validate_probe_axis(mapping, shared)
    validate_samples(samples)
    candidate = rebuild.stage(matrix)
    observed = build_m_values(
        source,
        candidate,
        mapping[PROBE_COLUMNS[1]].to_numpy(),
        samples.methylation_platform.to_numpy(),
        maximum_missing=maximum_missing,
        chunk_rows=chunk_rows,
    )
    staged_axis = rebuild.stage(axis)
    written = write_verified_csv(staged_axis, mapping)
    validate_probe_axis(written, shared)
    hm450 = samples.loc[samples.methylation_platform.eq(HM450)]
    return {
        **file_record(matrix, candidate=candidate),
        "shape": [len(mapping), len(samples)],
        "dtype": "float32",
        "orientation": "probes_x_samples",
        "sample_axis": sample_axis_record(samples),
        "hm450_sample_axis": sample_axis_record(hm450),
        "probe_axis": {
            **file_record(axis, candidate=staged_axis),
            "shape": list(written.shape),
        },
        "sources": methylation_sources(records),
        "settings": {
            "representation": "shared_hm27_hm450",
            "maximum_platform_probe_missing_fraction": maximum_missing,
            "imputation": "probe median within methylation platform",
            "transform": "log2(beta / (1 - beta))",
        },
        "imputation_summary": observed,
    }


def methylation_sources(records):
    return {
        key: {field: records[key][field] for field in ("path", "size_bytes", "sha256")}
        for key in (
            "phase2.203.final_shared_methylation_betas",
            "phase2.203.final_probe_mapping",
            "phase2.203.final_sample_mapping",
            "phase2.203.final_consumables_metadata",
        )
    }


def authenticate_m_values(receipt, tcga, scores, loadings, *, rebuild=None):
    matrix_path, axis_path = methylation_intermediate_paths()
    actual_matrix, actual_axis = (
        (matrix_path, axis_path)
        if rebuild is None
        else (rebuild.stage(matrix_path), rebuild.stage(axis_path))
    )
    if (
        receipt["path"] != matrix_path.relative_to(Paths.root).as_posix()
        or receipt["probe_axis"]["path"] != axis_path.relative_to(Paths.root).as_posix()
        or receipt["sources"] != methylation_sources(tcga["source_artifacts"])
        or receipt["settings"]
        != {
            "representation": "shared_hm27_hm450",
            "maximum_platform_probe_missing_fraction": 0.05,
            "imputation": "probe median within methylation platform",
            "transform": "log2(beta / (1 - beta))",
        }
        or receipt["orientation"] != "probes_x_samples"
    ):
        raise ValueError(
            "The M-value receipt does not match the current input contract."
        )
    verify_identity(actual_matrix, receipt)
    verify_identity(actual_axis, receipt["probe_axis"])
    model = pd.read_csv(actual_axis)
    verify_shape(model, receipt["probe_axis"], actual_axis)
    if model.columns.tolist() != PROBE_COLUMNS:
        raise ValueError("Unexpected M-value probe axis columns.")
    validate_probe_axis(model, tcga["shared_probes"])
    samples = tcga["sample_mapping"][SAMPLE_COLUMNS]
    hm450 = samples.loc[samples.methylation_platform.eq(HM450)].reset_index(drop=True)
    if receipt["sample_axis"] != sample_axis_record(samples) or receipt[
        "hm450_sample_axis"
    ] != sample_axis_record(hm450):
        raise ValueError("The M-value receipt contains a different sample axis.")
    summary = receipt["imputation_summary"]
    imputed = summary["imputed_values_by_platform"]
    sample_counts = samples.methylation_platform.value_counts()
    if (
        set(imputed) != set(sample_counts.index)
        or any(
            type(count) is not int
            or not 0 <= count <= sample_counts[platform] * len(model)
            for platform, count in imputed.items()
        )
        or summary["imputed_values"] != sum(imputed.values())
        or summary["imputed_fraction"]
        != sum(imputed.values()) / (len(model) * len(samples))
        or not np.isfinite(
            [summary["m_value_minimum"], summary["m_value_maximum"]]
        ).all()
        or summary["m_value_minimum"] > summary["m_value_maximum"]
    ):
        raise ValueError("Invalid M-value imputation provenance.")
    pd.testing.assert_frame_equal(
        scores[SAMPLE_COLUMNS], hm450, obj="HM450 sample axis"
    )
    rows = ordered_rows(loadings[PROBE_COLUMNS[0]], len(model))
    pd.testing.assert_frame_equal(
        loadings[PROBE_COLUMNS],
        model.iloc[rows].reset_index(drop=True),
        check_dtype=False,
        check_exact=True,
        obj="HM450 loading axis",
    )
    matrix = np.load(actual_matrix, mmap_mode="r", allow_pickle=False)
    try:
        verify_shape(matrix, receipt, actual_matrix)
        if (
            matrix.shape != (len(model), len(samples))
            or matrix.dtype != np.float32
            or receipt["dtype"] != matrix.dtype.name
        ):
            raise ValueError("Invalid M-value matrix dtype or axes.")
    except BaseException:
        matrix._mmap.close()
        raise
    return matrix


def validate_discovery_tables(
    catalog,
    rna_scores,
    meth_scores,
    rna_loadings,
    meth_loadings,
    projects,
    sex,
    genes,
    samples,
    source_genes,
    *,
    expected_projects,
    expected_sex_projects,
):
    """Validate the published component, gene, sample and candidate/project joins."""
    ordered_keys(catalog, ["candidate_pair"], "candidate")
    ordered_keys(catalog, PAIR_COLUMNS[1:], "component pair")
    indexed = catalog.set_index("candidate_pair")
    statuses = indexed.sex_sensitivity_status
    if not (statuses.isin(["RETAINED","RETAINED_WITH_CAUTION","INDETERMINATE","SEX_SENSITIVE_SECONDARY"]).all()
            or (statuses.isin([RETAINED,EXCLUDED]).all() and statuses.eq(RETAINED).any())):
        raise ValueError("Invalid or empty approved retained candidate universe.")
    for component, scores, loadings, prefix in (
        ("rna_component", rna_scores, rna_loadings, "RNA_IC"),
        ("methylation_component", meth_scores, meth_loadings, "METH_IC"),
    ):
        expected = indexed[component].drop_duplicates().tolist()
        for table in (scores, loadings):
            columns = [column for column in table if column.startswith(prefix)]
            if columns != expected or not np.isfinite(table[columns].to_numpy()).all():
                raise ValueError(f"Invalid candidate exports for {component}.")
    pd.testing.assert_frame_equal(
        rna_scores[SAMPLE_COLUMNS], samples[SAMPLE_COLUMNS], obj="RNA score axis"
    )
    gene_indices = ordered_rows(genes.matrix_row_index, len(source_genes))
    ordered_keys(genes, ["gene_id"], "filtered RNA gene")
    pd.testing.assert_frame_equal(
        genes[source_genes.columns],
        source_genes.iloc[gene_indices].reset_index(drop=True),
        obj="Filtered RNA axis",
    )
    rows = ordered_rows(rna_loadings.filtered_matrix_row_index, len(genes))
    pd.testing.assert_frame_equal(
        rna_loadings[genes.columns],
        genes.iloc[rows].reset_index(drop=True),
        obj="RNA loading axis",
    )
    for table, expected_projects_for_table in (
        (projects, set(expected_projects)),
        (sex, set(expected_sex_projects)),
    ):
        ordered_keys(table, ["candidate_pair", "project_id"], "candidate/project")
        if (
            (set(table.candidate_pair) != set(indexed.index) if expected_projects_for_table else len(table)>0)
            or not expected_projects_for_table.issubset(samples.project_id)
            or not all(
                observed == expected_projects_for_table
                for observed in table.groupby("candidate_pair").project_id.agg(set)
            )
        ):
            raise ValueError("Incomplete candidate/project coverage.")
        columns = [
            *PAIR_COLUMNS[1:],
            "sex_sensitivity_status",
            "sex_sensitivity_reason",
        ]
        pd.testing.assert_frame_equal(
            table[columns].fillna(""),
            indexed.loc[table.candidate_pair, columns]
            .reset_index(drop=True)
            .fillna(""),
            check_dtype=bool(len(table)), obj="Candidate/project identities",
        )
    for table, columns in (
        (projects, ["project_correlation"]),
        (sex, ["matched_baseline_correlation", "sex_adjusted_correlation"]),
    ):
        values = table[columns].to_numpy(dtype=float)
        if (
            np.isinf(values).any()
            or (np.abs(values[np.isfinite(values)]) > 1 + 1e-12).any()
        ):
            raise ValueError("Invalid exported correlation value.")


def candidate_identities(summary, tables):
    rna_scores, meth_scores, rna_loadings, meth_loadings = tables
    axes = [
        matrix_axis_digest(rna_scores, SAMPLE_COLUMNS),
        matrix_axis_digest(meth_scores, SAMPLE_COLUMNS),
        matrix_axis_digest(
            rna_loadings, ["filtered_matrix_row_index", "matrix_row_index", "gene_id"]
        ),
        matrix_axis_digest(meth_loadings, PROBE_COLUMNS),
    ]
    components = {}
    for column, scores, loadings, offset in (
        ("rna_component", rna_scores, rna_loadings, 0),
        ("methylation_component", meth_scores, meth_loadings, 1),
    ):
        for name in summary[column].unique():
            digest = sha256((axes[offset] + axes[offset + 2]).encode())
            for table in (scores, loadings):
                values = table[name].to_numpy(dtype="<f8")
                if not np.isfinite(values).all():
                    raise ValueError(f"Invalid oriented component values for {name}.")
                digest.update(values.tobytes())
            components[name] = digest.hexdigest()
    ordered_keys(summary, ["candidate_pair"], "review candidate")
    rows = [
        {
            **row._asdict(),
            "pair_sha256": sha256(
                (
                    components[row.rna_component]
                    + components[row.methylation_component]
                ).encode()
            ).hexdigest(),
        }
        for row in summary[PAIR_COLUMNS].itertuples(index=False)
    ]
    ordered_keys(pd.DataFrame(rows, columns=[*PAIR_COLUMNS,"pair_sha256"]), ["pair_sha256"], "oriented candidate identity")
    return rows


def decision_evidence(summary, matched, chromosome, sex_effects, tables, sources):
    """Identify oriented programs and bind the decision to current sensitivity evidence."""

    def records(table):
        # JSON null preserves an undefined descriptive statistic in the review packet.
        return table.astype(object).where(table.notna(), None).to_dict("records")

    packet = {
        "schema_version": 1,
        "candidates": candidate_identities(summary, tables),
        "sources": sources,
        "matched_summary": records(summary),
        "matched_project_correlations": records(matched),
        "chromosome_evidence": records(chromosome),
        "sex_effects": records(sex_effects),
    }
    packet["evidence_sha256"] = sha256(
        json.dumps(packet, sort_keys=True, allow_nan=False).encode("utf-8")
    ).hexdigest()
    return packet


def apply_sex_decision(summary, packet):
    """Require an owner-reviewed disposition for every current oriented pair."""
    path = os.environ.get("PANCANCER_205_SEX_DECISION")
    if not path:
        raise RuntimeError(
            "Scientific review required before retained-candidate analysis. "
            "Keep this kernel active. Set PANCANCER_205_SEX_DECISION in this "
            "kernel to the approved JSON path, then run this cell and all "
            "cells below it. See docs/workflow.md for the continuation procedure."
        )
    decision = json.loads(Path(path).read_text(encoding="utf-8"))
    dispositions = decision["dispositions"]
    if (
        decision["schema_version"] != 1
        or decision["evidence_sha256"] != packet["evidence_sha256"]
        or not decision["approved_by"].strip()
        or dispositions.keys() != {row["pair_sha256"] for row in packet["candidates"]}
    ):
        raise ValueError(
            "Sex-sensitivity decision does not identify the current evidence and pairs."
        )
    rows = []
    for row in packet["candidates"]:
        entry = dispositions[row["pair_sha256"]]
        if entry["status"] not in (RETAINED, EXCLUDED) or not entry["reason"].strip():
            raise ValueError(
                "Every candidate requires an approved status and rationale."
            )
        rows.append(
            {
                **{key: row[key] for key in PAIR_COLUMNS},
                "sex_sensitivity_status": entry["status"],
                "sex_sensitivity_reason": (
                    entry["reason"] if entry["status"] == EXCLUDED else ""
                ),
            }
        )
    approved = summary.merge(
        pd.DataFrame(rows), on=PAIR_COLUMNS, validate="one_to_one", how="left"
    )
    if not approved.sex_sensitivity_status.eq(RETAINED).any():
        raise ValueError(
            "The approved decision has no retained candidates for targeted NMF."
        )
    return approved, {"decision": decision, "candidates": packet["candidates"]}


def validate_published_decision(receipt, catalog, tables):
    if receipt["decision"].get("schema_version")==2:
        from .method205 import verify
        return verify(receipt,catalog,tables)
    candidates = pd.DataFrame(receipt["candidates"])
    dispositions = receipt["decision"]["dispositions"]
    ordered_keys(candidates, ["candidate_pair"], "review candidate")
    ordered_keys(candidates, ["pair_sha256"], "oriented candidate identity")
    if dispositions.keys() != set(candidates.pair_sha256):
        raise ValueError("Incomplete published scientific decision.")
    identity = candidates.set_index("candidate_pair").loc[catalog.candidate_pair]
    if len(identity) != len(candidates):
        raise ValueError(
            "The candidate catalog does not match published scientific coverage."
        )
    expected = pd.DataFrame(candidate_identities(catalog, tables)).set_index(
        "candidate_pair"
    )
    if identity.pair_sha256.to_dict() != expected.pair_sha256.to_dict():
        raise ValueError(
            "Published scores or loadings differ from approved candidate fingerprints."
        )
    pd.testing.assert_frame_equal(
        catalog[PAIR_COLUMNS[1:]],
        identity[PAIR_COLUMNS[1:]].reset_index(drop=True),
        obj="Approved candidate identities",
    )
    statuses = [dispositions[key]["status"] for key in identity.pair_sha256]
    reasons = [
        dispositions[key]["reason"] if status == EXCLUDED else ""
        for key, status in zip(identity.pair_sha256, statuses)
    ]
    if (
        statuses != catalog.sex_sensitivity_status.tolist()
        or reasons != catalog.sex_sensitivity_reason.fillna("").tolist()
    ):
        raise ValueError(
            "Catalog sex-sensitivity decisions differ from the approved dispositions."
        )


def validate_robustness_tables(
    retained, evidence, decomposition, diagnostics, *, purity_support
):
    expected = set(retained.candidate_pair)
    if not set(purity_support.index).issubset(expected):
        raise ValueError(
            "Purity support contains a pair outside the retained universe."
        )
    for table in (evidence, decomposition, *diagnostics.values()):
        ordered_keys(table, ["candidate_pair"], "robustness candidate")
        keys = set(purity_support.index) if table is diagnostics["purity"] else expected
        if set(table.candidate_pair) != keys:
            raise ValueError("Incomplete robustness candidate coverage.")
        numeric = table.select_dtypes(include="number")
        if np.isinf(numeric.to_numpy(dtype=float)).any():
            raise ValueError("Infinite robustness diagnostic.")
        for column in numeric:
            if "fraction" in column or "consistency" in column:
                if not numeric[column].dropna().between(0, 1).all():
                    raise ValueError(f"Robustness fraction outside [0, 1]: {column}")
    if not expected:
        for table, template in zip((evidence,decomposition,*(diagnostics[k] for k in
                ("lopo","bootstrap","confounder","purity","plate"))),empty_robustness(),strict=True):
            if list(table)!=list(template) or len(table):
                raise ValueError("Noncanonical empty robustness")
        return
    pd.testing.assert_series_equal(
        diagnostics["purity"].set_index("candidate_pair").matched_projects.sort_index(),
        purity_support.sort_index(),
        check_names=False,
        obj="Matched purity project counts",
    )
    lookup = retained.set_index("candidate_pair")
    for table in (evidence, decomposition):
        pd.testing.assert_frame_equal(
            table[PAIR_COLUMNS[1:]],
            lookup.loc[table.candidate_pair, PAIR_COLUMNS[1:]].reset_index(drop=True),
            obj="Retained robustness components",
        )
    evidence = evidence.set_index("candidate_pair").sort_index()
    for table, columns in (
        (
            decomposition,
            {
                name: name
                for name in (
                    "rna_seed_median",
                    "rna_subsample_median",
                    "methylation_seed_median",
                    "methylation_subsample_median",
                )
            },
        ),
        (
            diagnostics["lopo"],
            {
                "absolute_shift": "lopo_absolute_shift",
                "direction_preserved_all": "lopo_direction_preserved_all",
            },
        ),
        (
            diagnostics["bootstrap"],
            {
                "bootstrap_ci_lower": "bootstrap_ci_lower",
                "bootstrap_ci_upper": "bootstrap_ci_upper",
                "direction_preservation_fraction": "bootstrap_direction_preservation_fraction",
            },
        ),
        (
            diagnostics["confounder"],
            {
                "maximum_absolute_shift": "confounder_maximum_absolute_shift",
                "direction_preserved_all": "confounder_direction_preserved_all",
            },
        ),
        (
            diagnostics["plate"],
            {
                "plate_median_absolute_shift": "plate_median_absolute_shift",
                "project_direction_preservation_fraction": "plate_project_direction_preservation_fraction",
            },
        ),
        (
            retained,
            {
                key: key
                for key in (
                    "median_project_correlation",
                    "direction_consistency",
                    "minimum_nmf_concordance",
                )
            },
        ),
    ):
        observed = (
            table.set_index("candidate_pair")
            .sort_index()[list(columns)]
            .rename(columns=columns)
        )
        pd.testing.assert_frame_equal(
            evidence[observed.columns], observed, obj="Diagnostic correspondence"
        )
    if (evidence.bootstrap_ci_lower > evidence.bootstrap_ci_upper).any():
        raise ValueError("Inverted bootstrap confidence interval.")


def empty_robustness():
    keys = PAIR_COLUMNS
    decomp = ["rna_seed_median","rna_subsample_median","methylation_seed_median","methylation_subsample_median"]
    evidence = ["median_project_correlation","direction_consistency","minimum_nmf_concordance",
                "lopo_absolute_shift","lopo_direction_preserved_all","bootstrap_ci_lower","bootstrap_ci_upper",
                "bootstrap_direction_preservation_fraction","confounder_maximum_absolute_shift",
                "confounder_direction_preserved_all","plate_median_absolute_shift","plate_project_direction_preservation_fraction"]
    return tuple(pd.DataFrame(columns=keys+cols) for cols in (
        decomp+evidence,decomp,["absolute_shift","direction_preserved_all"],
        ["bootstrap_ci_lower","bootstrap_ci_upper","direction_preservation_fraction"],
        ["maximum_absolute_shift","direction_preserved_all"],["matched_projects"],
        ["plate_median_absolute_shift","project_direction_preservation_fraction"]))
