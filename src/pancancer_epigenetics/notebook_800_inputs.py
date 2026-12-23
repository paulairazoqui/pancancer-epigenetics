"""Authoritative inputs for Notebook 800 without rebuilding upstream decisions."""

import csv
import hashlib
import json
import re
from io import BytesIO, StringIO
from os import fstat

import h5py
import numpy as np
import pandas as pd

from pancancer_epigenetics import notebook_113 as source
from pancancer_epigenetics.analysis_parameters import load_consensus_programs
from pancancer_epigenetics.utils.artifact_registry import get_artifact

UNIVERSE = source.SHARED_GENE_ID
WEIGHTS = "phase4.401.consensus_transcriptomic_gene_weights"
CATALOG = "phase4.401.consensus_transcriptomic_program_catalog"
CONSTRUCTION = "phase4.401.consensus_construction_metadata"
TCGA_EXPRESSION = "phase2.205.rna_program_discovery_expression"
TCGA_GENES = "phase2.205.rna_program_discovery_gene_metadata"
TCGA_SAMPLES = "phase2.205.rna_program_discovery_sample_metadata"
COVARIATES = "phase2.204.confounder_covariates"
CONSENSUS_DIR = "data/processed/consensus_programs"
EXPRESSION_DIR = "data/interim/expression"
METADATA_DIR = "data/interim/metadata"
NB401 = "phase4_consensus_programs/401_consensus_program_construction"
NB205 = (
    "phase2_tumor_discovery_layer/205_tcga_epigenetic_transcriptomic_program_discovery"
)
LOCATIONS = {
    UNIVERSE: (
        source.SHARED_GENE_PRODUCER,
        f"{CONSENSUS_DIR}/400_cross_system_shared_gene_universe.csv",
    ),
    WEIGHTS: (
        f"notebooks/{NB401}.ipynb",
        f"{CONSENSUS_DIR}/401_consensus_transcriptomic_gene_weights.csv",
    ),
    CATALOG: (
        f"notebooks/{NB401}.ipynb",
        f"{CONSENSUS_DIR}/401_consensus_transcriptomic_program_catalog.csv",
    ),
    CONSTRUCTION: (
        f"notebooks/{NB401}.ipynb",
        f"{CONSENSUS_DIR}/401_consensus_construction_metadata.json",
    ),
    TCGA_EXPRESSION: (
        f"notebooks/{NB205}.ipynb",
        f"{EXPRESSION_DIR}/tcga_primary_tumor_rnaseq_program_discovery_tmm_logcpm.h5",
    ),
    TCGA_GENES: (
        f"notebooks/{NB205}.ipynb",
        f"{EXPRESSION_DIR}/tcga_primary_tumor_rnaseq_program_discovery_filtered_gene_metadata.csv",
    ),
    TCGA_SAMPLES: (
        f"notebooks/{NB205}.ipynb",
        f"{EXPRESSION_DIR}/tcga_primary_tumor_rnaseq_program_discovery_sample_metadata.csv",
    ),
    COVARIATES: (
        "notebooks/phase2_tumor_discovery_layer/204_tcga_confounder_assessment.ipynb",
        f"{METADATA_DIR}/tcga_primary_tumor_multiomic_confounder_covariates.csv",
    ),
}
LINEAGES = (
    "TCGA-HNSC", "TCGA-LUAD", "TCGA-LUSC", "TCGA-PAAD",
    "TCGA-SKCM", "TCGA-STAD", "TCGA-UCEC",
)
SCHEMAS = {
    "proposed_cohort": (
        "project_id case_uuid case_submitter_id sample_uuid sample_submitter_id "
        "aliquot_uuid aliquot_submitter_id file_id filename size_bytes provider_md5 "
        "modality workflow_type platform sample_type tissue_type primary_site disease_type "
        "tcga_lineage cohort_provenance_status donor_independence_status other_ambiguous_rna_flag"
    ).split(),
    "candidate_eligibility": (
        "project_id case_uuid case_submitter_id sample_uuid sample_submitter_id "
        "aliquot_uuid aliquot_submitter_id file_id filename size_bytes provider_md5 "
        "modality workflow_type sample_type tissue_type primary_site disease_type "
        "sample_ancestry_ambiguous other_ambiguous_rna_flag primary_candidate_status "
        "cohort_provenance_status donor_independence_status tcga_lineage lineage_mapping_status "
        "source_112_valid_count_vector source_112_invalid_count_values complete_feature_coverage "
        "read_level_qc_status external_cohort_eligibility eligibility_reason"
    ).split(),
    "raw_count_compatibility": (
        "case_uuid file_id source_112_n_gene_rows source_112_valid_count_vector "
        "source_112_invalid_count_values n_reference_genes n_reference_genes_present "
        "n_reference_genes_missing complete_feature_coverage raw_count_compatibility_status"
    ).split(),
}


def canonical_path(root, relative):
    path = root.resolve() / relative
    if path.resolve() != path or not path.is_relative_to(root.resolve()):
        raise ValueError(f"Noncanonical input path: {path}")
    return path


def registered(root, registry, artifact_id):
    producer, relative = LOCATIONS[artifact_id]
    entry = get_artifact(registry, artifact_id)
    if (
        entry["producer"] != {"type": "notebook", "path": producer}
        or entry["path"] != relative
        or type(entry["size_bytes"]) is not int
        or not source.valid_digest(entry["sha256"])
    ):
        raise ValueError(f"Unexpected registered declaration for {artifact_id}")
    return canonical_path(root, relative), {
        key: entry[key] for key in ("producer", "path", "size_bytes", "sha256", "shape")
    }


def csv_bytes(payload, **kwargs):
    header = next(csv.reader(StringIO(payload.decode("utf-8-sig"))), [])
    if not header or len(header) != len(set(header)):
        raise ValueError("Missing or duplicate CSV headers")
    frame = pd.read_csv(BytesIO(payload), float_precision="round_trip", **kwargs)
    if not frame.index.equals(pd.RangeIndex(len(frame))):
        raise ValueError("Unexpected implicit CSV index")
    return frame


def registered_table(root, registry, artifact_id, **kwargs):
    path, entry = registered(root, registry, artifact_id)
    payload = path.read_bytes()
    if (
        len(payload) != entry["size_bytes"]
        or hashlib.sha256(payload).hexdigest() != entry["sha256"]
    ):
        raise ValueError(f"Registered identity mismatch for {artifact_id}")
    if path.suffix == ".json":
        value = json.loads(payload)
        if entry["shape"] is not None or not isinstance(value, dict):
            raise ValueError(f"Invalid JSON artifact shape for {artifact_id}")
    else:
        value = csv_bytes(payload, **kwargs)
        check_shape(entry, value.shape, artifact_id)
    return value, entry, payload


def check_shape(entry, shape, label):
    declared = entry["shape"]
    if declared != list(shape) or any(type(value) is not int for value in declared):
        raise ValueError(f"Registered dimensions mismatch for {label}")


def unique_ids(values, label):
    values = values.astype("string")
    if (
        values.empty
        or not values.is_unique
        or values.isna().any()
        or not values.str.fullmatch(r"\S(?:.*\S)?", na=False).all()
    ):
        raise ValueError(f"Invalid or duplicate {label}")
    return values


def ensembl(values, label, *, broad=False):
    values = values.astype("string")
    pattern = r"ENSG[0-9]{11}(?:\.[0-9]+)?"
    if broad:
        # Preserve the upstream terminal-version rule for distinct PAR-Y rows.
        pattern += r"(?:_PAR_Y)?"
    if not values.str.fullmatch(pattern, na=False).all():
        raise ValueError(f"Invalid Ensembl identifier in {label}")
    return unique_ids(source.normalize_gene_ids(values), label)


def phase4_reference(root, registry, registry_path):
    tables, entries, payloads = {}, {}, {}
    for artifact_id in (UNIVERSE, WEIGHTS, CATALOG, CONSTRUCTION):
        tables[artifact_id], entries[artifact_id], payloads[artifact_id] = (
            registered_table(root, registry, artifact_id, keep_default_na=False)
        )
    universe = tables[UNIVERSE]
    ids = ensembl(universe["tumor_gene_id"], "Notebook 400 genes")
    symbols = unique_ids(universe["gene_symbol"], "Notebook 400 symbols")
    programs = load_consensus_programs(registry_path=registry_path, root=root)
    program_ids = tuple(program.program_id for program in programs)
    fields = [
        "consensus_program_id",
        "tumor_rna_axis",
        "cell_line_program",
        "orientation_multiplier",
    ]
    catalog_rows = [
        (
            program.program_id,
            program.tumor_rna_axis,
            program.cell_line_program,
            program.orientation_multiplier,
        )
        for program in programs
    ]
    if list(tables[CATALOG][fields].itertuples(index=False, name=None)) != catalog_rows:
        raise ValueError(
            "Shared program interface disagrees with authenticated catalog"
        )

    metadata = tables[CONSTRUCTION]
    from pancancer_epigenetics.phase4_handoff import SCHEMA, identities

    if not program_ids:
        raise ValueError("Zero consensus requires the structural nonexecution receipt")
    expected = dict(
        schema=SCHEMA, state="constructed", applicability="qualified",
        catalog_order=list(program_ids), consensus_program_count=len(program_ids),
        shared_gene_count=len(ids), gene_axis=list(symbols),
        gene_map=identities(entries)[UNIVERSE],
    )
    if any(metadata.get(k) != v for k, v in expected.items()) or any(
        metadata["outputs"][key] != {
            field: entries[key][field] for field in ("path", "size_bytes", "sha256", "shape")
        } for key in (WEIGHTS, CATALOG)
    ):
        raise ValueError("Notebook 401 construction metadata disagrees with the reference")
    for side in ("tumor", "cell_line"):
        moments = metadata["reference_moments"][side]
        for axis, size in (("genes", len(ids)), ("programs", len(program_ids))):
            values = np.asarray([moments[axis]["mean"], moments[axis]["sd"]], dtype=float)
            if (moments["ddof"] != 1 or values.shape != (2, size)
                    or not np.isfinite(values).all() or (values[1] <= 0).any()):
                raise ValueError("Invalid source reference moments")

    weights = tables[WEIGHTS]
    keys = ["consensus_program_id", "gene_symbol"]
    expected_keys = pd.MultiIndex.from_product((program_ids, symbols), names=keys)
    actual_keys = pd.MultiIndex.from_frame(weights[keys])
    if (
        not actual_keys.is_unique
        or len(actual_keys) != len(expected_keys)
        or not actual_keys.isin(expected_keys).all()
    ):
        raise ValueError(
            "Notebook 401 weights lack exact unique program × gene coverage"
        )
    if set(weights[fields].itertuples(index=False, name=None)) != set(catalog_rows):
        raise ValueError(
            "Notebook 401 weight orientation or source differs from catalog"
        )
    if "tumor_gene_id" in weights:
        normalized = source.normalize_gene_ids(
            weights["tumor_gene_id"].astype("string")
        )
        if not normalized.equals(
            weights["gene_symbol"].map(dict(zip(symbols, ids))).astype("string")
        ):
            raise ValueError(
                "Notebook 401 weight Ensembl identities disagree with Notebook 400"
            )
    matrix = weights.pivot(
        index="gene_symbol", columns="consensus_program_id", values="consensus_weight"
    )
    matrix = matrix.loc[list(symbols), list(program_ids)].astype("float64")
    matrix.index = pd.Index(ids.tolist(), name="ensembl_gene_id")
    values = matrix.to_numpy()
    left, right = np.triu_indices(len(ids), k=1)
    if not np.isfinite(values).all():
        raise ValueError("Nonfinite consensus weights")
    for column, program in enumerate(program_ids):
        products = values[left, column] * values[right, column]
        total = np.abs(products).sum()
        if not np.isfinite(total) or total <= 0 or np.count_nonzero(products) < 2:
            raise ValueError(f"Unusable pair weights for {program}")
    return matrix, symbols.tolist(), entries, payloads[UNIVERSE]


def cohort_113(root, feature, *, lineage_counts=None, attrition=None):
    directory = canonical_path(root, METADATA_DIR)
    for name in (source.MANIFEST_NAME, *source.OUTPUT_NAMES.values()):
        canonical_path(root, f"{METADATA_DIR}/{name}")
    manifest, tables, payload = source.read_bundle(
        directory, root.resolve(), directory, SCHEMAS, set(lineage_counts or LINEAGES)
    )
    expected_feature = {key: feature[key] for key in ("path", "sha256")}
    if (
        manifest["source_inputs"]["shared_gene_reference"] != expected_feature
        or manifest["cohort"]["reference_gene_count"] != feature["shape"][0]
    ):
        raise ValueError(
            "Notebook 113 feature fingerprint or denominator differs from Notebook 400"
        )
    cohort = tables["proposed_cohort"]
    ledger = tables["candidate_eligibility"]
    if (
        manifest["cohort"]["lineage_counts"] != cohort["tcga_lineage"].value_counts().to_dict()
        or set(manifest["cohort"]["lineage_counts"]) != set(lineage_counts or LINEAGES)
        or (lineage_counts is not None and manifest["cohort"]["lineage_counts"] != lineage_counts)
        or (attrition is not None and ledger["lineage_mapping_status"].value_counts().to_dict() != attrition)
        or not ledger["lineage_mapping_status"].isin(["ACCEPTED", "AMBIGUOUS", "UNMAPPED"]).all()
    ):
        raise ValueError("Notebook 113 source population or lineage attrition differs")
    for key in source.IDENTITY:
        identities = unique_ids(ledger[key], key)
        if not identities.str.fullmatch(
            r"[0-9a-f]{8}(?:-[0-9a-f]{4}){3}-[0-9a-f]{12}", na=False
        ).all():
            raise ValueError(f"Malformed Notebook 113 {key}")
    for field, expected in {
        "modality": "rnaseq",
        "workflow_type": "STAR - Counts",
        "sample_type": "Primary Tumor",
        "tissue_type": "Tumor",
        "sample_ancestry_ambiguous": "false",
    }.items():
        source.require_values(ledger, [field], expected, "Notebook 113")
    if ledger["other_ambiguous_rna_flag"].isna().any():
        raise ValueError("Notebook 113 ancestry flags are incomplete")
    if (
        not ledger["provider_md5"].str.fullmatch(r"[0-9a-fA-F]{32}", na=False).all()
        or not ledger["size_bytes"].str.fullmatch(r"[1-9][0-9]*", na=False).all()
    ):
        raise ValueError("Malformed Notebook 113 STAR Counts identity")
    cohort["other_ambiguous_rna_flag"] = (
        cohort["other_ambiguous_rna_flag"]
        .map({"true": True, "false": False})
        .astype("boolean")
    )
    return cohort, {
        "manifest": {
            "path": f"{METADATA_DIR}/{source.MANIFEST_NAME}",
            "sha256": hashlib.sha256(payload).hexdigest(),
        },
        "outputs": manifest["derived_outputs"],
        "cohort": manifest["cohort"],
        "attrition": ledger["lineage_mapping_status"].value_counts().to_dict(),
        "readiness": manifest["readiness"],
        "feature": expected_feature,
    }


def star_counts(root, row):
    filename = row.filename
    if not re.fullmatch(
        r"[A-Za-z0-9_.-]+\.rna_seq\.augmented_star_gene_counts\.tsv", filename
    ):
        raise ValueError(f"Unexpected STAR Counts filename for {row.file_id}")
    if not re.fullmatch(r"[0-9a-f-]{36}", row.file_id):
        raise ValueError("Invalid STAR Counts file identifier")
    relative = f"data/raw/cptac3/rnaseq_star_counts/{row.file_id}/{filename}"
    path = canonical_path(root, relative)
    with path.open("rb") as handle:
        original = file_stamp(fstat(handle.fileno()))
        payload = handle.read()
        if original != file_stamp(fstat(handle.fileno())):
            raise ValueError(
                f"STAR Counts payload changed during reading: {row.file_id}"
            )
    if (
        len(payload) != int(row.size_bytes)
        or hashlib.md5(payload, usedforsecurity=False).hexdigest()
        != row.provider_md5.lower()
    ):
        raise ValueError(f"STAR Counts payload identity mismatch for {row.file_id}")
    # Parse the authenticated in-memory snapshot. A later path change cannot affect it.
    header = next(
        (
            line.rstrip(b"\r\n")
            for line in BytesIO(payload)
            if line.strip() and not line.startswith(b"#")
        ),
        b"",
    )
    columns = header.split(b"\t")
    required = {b"gene_id", b"gene_type", b"unstranded"}
    if len(columns) != len(set(columns)) or not required.issubset(columns):
        raise ValueError(f"Malformed STAR Counts headers for {row.file_id}")
    frame = pd.read_csv(
        BytesIO(payload), sep="\t", comment="#", dtype="string", keep_default_na=False
    )
    if not frame.index.equals(pd.RangeIndex(len(frame))):
        raise ValueError(f"Malformed STAR Counts columns for {row.file_id}")
    genes = frame.loc[
        frame["gene_type"].eq("protein_coding"), ["gene_id", "gene_type", "unstranded"]
    ].copy()
    genes["ensembl_gene_id"] = ensembl(
        genes["gene_id"], f"STAR protein-coding genes {row.file_id}", broad=True
    )
    # A second annotation for a consumed stable identity makes its row ambiguous.
    all_ids = source.normalize_gene_ids(frame["gene_id"])
    if all_ids[all_ids.isin(genes["ensembl_gene_id"])].duplicated().any():
        raise ValueError(f"Duplicate normalized STAR identifier for {row.file_id}")
    text_counts = genes.pop("unstranded")
    if not text_counts.str.fullmatch(r"[0-9]+", na=False).all():
        raise ValueError(f"Invalid unstranded count for {row.file_id}")
    counts = text_counts.map(int)
    if counts.gt(2**53 - 1).any():
        raise ValueError(
            f"Unstranded count cannot be represented exactly in R: {row.file_id}"
        )
    if original != file_stamp(canonical_path(root, relative).stat()):
        raise ValueError(
            f"STAR Counts payload changed during processing: {row.file_id}"
        )
    return genes[["gene_id", "ensembl_gene_id", "gene_type"]], counts.to_numpy(
        dtype="int64"
    )


def file_stamp(stat):
    return (stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns)


def build_counts(root, cohort, frozen):
    gene_metadata = None
    for column, row in enumerate(cohort.itertuples(index=False)):
        genes, counts = star_counts(root, row)
        observed = pd.Index(genes["ensembl_gene_id"])
        if gene_metadata is None:
            gene_metadata = genes.reset_index(drop=True)
            ordered = observed
            values = np.empty((len(ordered), len(cohort)), dtype="int64")
            if not pd.Index(frozen).isin(ordered).all():
                raise ValueError(
                    "Frozen genes are missing from the broad STAR Counts axis"
                )
        positions = observed.get_indexer(ordered)
        if len(ordered) != len(observed) or (positions < 0).any():
            raise ValueError(
                f"Incompatible broad protein-coding axis for {row.file_id}"
            )
        values[:, column] = counts[positions]
    if gene_metadata is None:
        raise ValueError("Empty STAR Counts cohort")
    return (
        pd.DataFrame(
            values, index=ordered, columns=pd.Index(cohort["file_id"], name="file_id")
        ),
        gene_metadata,
    )


def h5_matrix(handle, name, shape):
    dataset = handle[name]
    orientation = np.asarray(dataset.attrs.get("orientation")).reshape(-1).tolist()
    if (
        not isinstance(handle.get(name, getlink=True), h5py.HardLink)
        or not isinstance(dataset, h5py.Dataset)
        or dataset.is_virtual
        or dataset.external
        or orientation not in ([b"genes_x_samples"], ["genes_x_samples"])
        or dataset.shape != tuple(shape)
        or dataset.dtype.kind != "f"
    ):
        raise ValueError(f"Incompatible HDF5 {name} dataset or orientation")
    return dataset


def tcga_reference(root, registry, frozen, *, lineage_counts=None):
    genes, gene_entry, _ = registered_table(
        root, registry, TCGA_GENES, dtype={"gene_id": "string"}
    )
    samples, sample_entry, _ = registered_table(
        root, registry, TCGA_SAMPLES, dtype="string"
    )
    covariates, covariate_entry, _ = registered_table(root, registry, COVARIATES)
    ids = ensembl(genes["gene_id"], "Notebook 205 genes", broad=True)
    rows = genes["matrix_row_index"].to_numpy()
    if (
        rows.dtype.kind not in "iu"
        or (rows < 0).any()
        or not (rows[1:] > rows[:-1]).all()
    ):
        raise ValueError("Notebook 205 gene rows are out of source order")
    for key in ("case_submitter_id", "sample_submitter_id"):
        unique_ids(samples[key], f"Notebook 205 {key}")
    if samples["final_sample_column_index"].tolist() != [
        str(i) for i in range(len(samples))
    ]:
        raise ValueError("Notebook 205 sample columns are out of order")
    selected = samples["project_id"].isin(lineage_counts or LINEAGES)
    matched = samples.loc[selected].reset_index(drop=True)
    counts = matched["project_id"].value_counts().to_dict()
    if set(counts) != set(lineage_counts or LINEAGES) or (lineage_counts is not None and counts != lineage_counts):
        raise ValueError(
            "Notebook 205 lineage denominators differ from the accepted reference"
        )
    positions = pd.Index(ids).get_indexer(frozen)
    if (positions < 0).any():
        raise ValueError("Notebook 205 lacks exact frozen Ensembl identities")
    path, entry = registered(root, registry, TCGA_EXPRESSION)
    shape = (len(genes), len(samples))
    check_shape(entry, shape, TCGA_EXPRESSION)
    with path.open("rb") as raw:

        def verify():
            if raw.seek(0, 2) != entry["size_bytes"]:
                raise ValueError("Notebook 205 expression size mismatch")
            raw.seek(0)
            if hashlib.file_digest(raw, "sha256").hexdigest() != entry["sha256"]:
                raise ValueError("Notebook 205 expression SHA-256 mismatch")
            raw.seek(0)

        verify()
        sort_order = np.argsort(positions)
        with h5py.File(raw, "r") as handle:
            dataset = h5_matrix(handle, "logcpm", shape)
            values = dataset[positions[sort_order], :][np.argsort(sort_order), :][
                :, selected.to_numpy()
            ]
        verify()
    if not np.isfinite(values).all():
        raise ValueError("Nonfinite Notebook 205 frozen expression")
    expression = pd.DataFrame(
        values,
        index=frozen,
        columns=pd.Index(matched["sample_submitter_id"], name="sample_submitter_id"),
    )
    entries = {
        TCGA_EXPRESSION: entry,
        TCGA_GENES: gene_entry,
        TCGA_SAMPLES: sample_entry,
        COVARIATES: covariate_entry,
    }
    return expression, matched, covariates, entries
