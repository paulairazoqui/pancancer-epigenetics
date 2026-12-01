"""Authentication and local handoff for Notebook 113."""

import hashlib
import json
import re
import shutil
from datetime import datetime, timezone
from io import BytesIO

import numpy as np
import pandas as pd

from pancancer_epigenetics.utils.artifact_registry import (
    get_artifact,
    load_artifact_registry,
    resolve_artifact_path,
    verify_artifact_identity,
)
from pancancer_epigenetics.utils.file_checks import calculate_sha256

TCGA_ID = "phase2.203.final_sample_mapping"
SHARED_GENE_ID = "phase4.400.cross_system_shared_gene_universe"
SHARED_GENE_PRODUCER = (
    "notebooks/phase4_consensus_programs/400_cross_system_program_comparison.ipynb"
)
PRODUCER = "113_cptac3_external_cohort_construction"

IDENTITY = ["case_uuid", "file_id", "sample_uuid", "aliquot_uuid"]
OUTPUT_NAMES = {
    "proposed_cohort": "113_proposed_external_source_cohort.csv",
    "candidate_eligibility": "113_primary_candidate_case_eligibility.csv",
    "raw_count_compatibility": "113_raw_count_compatibility.csv",
}
MANIFEST_NAME = "113_source_provenance_manifest.json"
READINESS = {
    "cohort_frozen": False,
    "external_analysis_authorized": False,
    "read_level_qc_status": "QC_UNASSESSED",
    "raw_count_compatibility": "COMPATIBLE_RAW_COUNTS",
    "cross_platform_comparability": "NOT_ESTABLISHED",
}
COHORT_SCOPE = {
    "count_representation": "unstranded",
    "cohort_provenance_status": "COHORT_LEVEL_EXTERNALITY_ASSUMED",
    "donor_independence_status": "NOT_INDIVIDUALLY_VERIFIED",
}
REFERENCE_ARTIFACTS = {"tcga": TCGA_ID, "shared_genes": SHARED_GENE_ID}
INPUT_NAMES = {
    "source_file_index",
    "primary_tumor_candidates",
    "acquisition_audit",
    "gdc_rnaseq_metadata",
    "gdc_provenance_snapshot",
    "technical_inventory",
    "technical_handoff",
    "tcga_reference",
    "shared_gene_reference",
    "artifact_registry",
}

BOOL_FIELDS = [
    "sample_ancestry_ambiguous",
    "other_ambiguous_rna_flag",
    "source_112_valid_count_vector",
    "complete_feature_coverage",
]
INTEGER_FIELDS = [
    "size_bytes",
    "source_112_n_gene_rows",
    "source_112_invalid_count_values",
    "n_reference_genes",
    "n_reference_genes_present",
    "n_reference_genes_missing",
]


def fingerprint(path, root, digest):
    return {"path": path.relative_to(root).as_posix(), "sha256": digest}


def read_input(path, name, root, fingerprints, expected_sha=None):
    """Bind the fingerprint to the exact bytes passed to the parser."""
    payload = path.read_bytes()
    digest = hashlib.sha256(payload).hexdigest()
    if expected_sha is not None and digest != expected_sha:
        raise ValueError(f"{name}: SHA-256 mismatch at {path}")
    fingerprints[name] = fingerprint(path, root, digest)
    return payload


def normalize_gene_ids(values):
    return values.str.replace(r"\.\d+$", "", regex=True).str.strip()


def shared_gene_path(registry, root):
    entry = get_artifact(registry, SHARED_GENE_ID)
    if entry.get("producer") != {"type": "notebook", "path": SHARED_GENE_PRODUCER}:
        raise ValueError("Shared-gene reference must be produced by Notebook 400")
    path = resolve_artifact_path(registry, SHARED_GENE_ID, root)
    if (
        not path.is_relative_to(root.resolve())
        or path != root.resolve() / entry["path"]
    ):
        raise ValueError(
            "Shared-gene reference does not resolve to its registered path"
        )
    findings = verify_artifact_identity({"artifacts": {SHARED_GENE_ID: entry}}, root)
    if findings:
        raise ValueError(
            f"Notebook 400 shared-gene reference identity mismatch: {findings}"
        )
    return path


def load_shared_genes(registry, root, fingerprints):
    path = shared_gene_path(registry, root)
    entry = get_artifact(registry, SHARED_GENE_ID)
    payload = read_input(
        path, "shared_gene_reference", root, fingerprints, entry["sha256"]
    )
    if len(payload) != entry["size_bytes"]:
        raise ValueError("Shared-gene reference size mismatch")
    try:
        table = pd.read_csv(BytesIO(payload), dtype="string", skip_blank_lines=False)
    except pd.errors.EmptyDataError as error:
        raise ValueError("Shared-gene reference is empty") from error
    shape = entry["shape"]
    if list(table.shape) != shape or any(
        type(dimension) is not int for dimension in shape
    ):
        raise ValueError("Shared-gene reference shape mismatch")
    if "tumor_gene_id" not in table:
        raise ValueError("Shared-gene reference is missing tumor_gene_id")
    if table.empty:
        raise ValueError("Shared-gene reference is empty")
    ids = normalize_gene_ids(table["tumor_gene_id"])
    if not ids.str.fullmatch(r"ENSG[0-9]{11}", na=False).all():
        raise ValueError(
            "Shared-gene reference contains missing, blank or invalid Ensembl IDs"
        )
    if not ids.is_unique:
        raise ValueError(
            "Shared-gene reference contains duplicate normalized Ensembl IDs"
        )
    return ids


def load_technical_inventory(root, fingerprints, receipt_path, inventory_path, n_cases):
    handoff = json.loads(
        read_input(receipt_path, "technical_handoff", root, fingerprints)
    )
    if not isinstance(handoff, dict) or (
        type(handoff.get("schema_version")) is not int
        or handoff["schema_version"] != 1
        or handoff.get("notebook") != 112
        or handoff.get("role") != "RNA_SOURCE_TECHNICAL_CHARACTERIZATION"
        or handoff.get("data_access_scope")
        != "AUDITED_NOTEBOOK_111_INPUTS_AND_LOCAL_STAR_COUNTS"
        or handoff.get("source_technical_audit_complete") is not True
    ):
        raise ValueError("Incompatible Notebook 112 receipt schema or scope")

    for flag in (
        "QC_eligibility_authorized",
        "cohort_frozen",
        "program_scores_computed",
        "biological_replication_performed",
    ):
        if handoff.get(flag) is not False:
            raise ValueError(f"Incompatible Notebook 112 receipt declaration: {flag}")

    technical = handoff.get("technical_characterization")
    scope = handoff.get("source_scope")
    if (
        not isinstance(scope, dict)
        or scope.get("simple_primary_cases") != n_cases
        or not isinstance(technical, dict)
        or technical.get("count_column") != "unstranded"
        or technical.get("source_files_characterized") != n_cases
        or any(
            technical.get(flag) is not False
            for flag in (
                "independent_sequencing_qc_performed",
                "empirical_qc_thresholds_applied",
                "qc_based_exclusions_applied",
            )
        )
    ):
        raise ValueError("Incompatible Notebook 112 technical characterization scope")

    upstream = handoff.get("inputs")
    for receipt_key, input_key in (
        ("acquisition_audit", "acquisition_audit"),
        ("file_index", "source_file_index"),
        ("provisional_primary_files", "primary_tumor_candidates"),
    ):
        expected = fingerprints[input_key]
        record = upstream.get(receipt_key) if isinstance(upstream, dict) else None
        if not isinstance(record, dict) or any(
            record.get(key) != value for key, value in expected.items()
        ):
            raise ValueError(
                f"Notebook 112 receipt input fingerprint mismatch: {receipt_key}"
            )
        if calculate_sha256(root / expected["path"]) != expected["sha256"]:
            raise ValueError(f"Notebook 111 input changed after loading: {receipt_key}")

    outputs = handoff.get("outputs")
    receipt = outputs.get("technical_inventory") if isinstance(outputs, dict) else None
    if (
        not isinstance(receipt, dict)
        or receipt.get("path") != inventory_path.relative_to(root).as_posix()
        or receipt.get("rows") != n_cases
        or not valid_digest(receipt.get("sha256"))
    ):
        raise ValueError("Notebook 112 technical inventory fingerprint mismatch")
    payload = read_input(
        inventory_path, "technical_inventory", root, fingerprints, receipt["sha256"]
    )
    return pd.read_csv(BytesIO(payload), dtype="string")


def star_gene_ids(path, size_bytes, provider_md5):
    """Check the STAR payload whose gene identifiers are used for coverage."""
    payload = path.read_bytes()
    if (
        len(payload) != int(size_bytes)
        or hashlib.md5(payload).hexdigest() != provider_md5.lower()
    ):
        raise ValueError("STAR payload size or provider MD5 mismatch")
    genes = pd.read_csv(
        BytesIO(payload), sep="\t", comment="#", usecols=["gene_id"], dtype="string"
    )["gene_id"]
    genes = normalize_gene_ids(genes.loc[~genes.str.startswith("N_", na=False)])
    if genes.empty or genes.isna().any() or genes.eq("").any() or not genes.is_unique:
        raise ValueError("STAR payload has missing or duplicate normalized gene IDs")
    return set(genes)


def valid_digest(value):
    return isinstance(value, str) and re.fullmatch(r"[0-9a-f]{64}", value) is not None


def canonical_table(frame, columns, label):
    """Use identical, lossless field semantics for in-memory and persisted CSVs."""
    if list(frame.columns) != list(columns):
        raise ValueError(f"{label}: unexpected CSV schema")
    result = frame.reset_index(drop=True).astype("string").replace("", pd.NA)
    for column in result.columns.intersection(BOOL_FIELDS):
        values = result[column].str.lower()
        if not values.dropna().isin(["true", "false"]).all():
            raise ValueError(f"{label}: invalid boolean in {column}")
        result[column] = values
    for column in result.columns.intersection(INTEGER_FIELDS):
        values = result[column]
        if not values.dropna().str.fullmatch(r"[0-9]+(?:\.0+)?").all():
            raise ValueError(f"{label}: invalid nonnegative integer in {column}")
        result[column] = (
            values.str.split(".", regex=False)
            .str[0]
            .map(lambda value: str(int(value)), na_action="ignore")
            .astype("string")
        )
    return result


def indexed_rows(frame, fields):
    return frame.set_index("case_uuid")[fields].sort_index()


def require_values(frame, fields, expected, label):
    for field in fields:
        if not frame[field].eq(expected).fillna(False).all():
            raise ValueError(f"{label}: invalid {field}")


def validate_tables(tables, n_genes, supported_lineages):
    cohort = tables["proposed_cohort"]
    ledger = tables["candidate_eligibility"]
    compatibility = tables["raw_count_compatibility"]
    for label, frame, keys in (
        ("Cohort", cohort, IDENTITY),
        ("Ledger", ledger, IDENTITY),
        ("Compatibility", compatibility, IDENTITY[:2]),
    ):
        if frame.empty:
            raise ValueError(f"{label}: empty table")
        for key in keys:
            if frame[key].isna().any() or frame[key].str.strip().eq("").any():
                raise ValueError(f"{label}: missing {key}")
        for key in IDENTITY[:2]:
            if not frame[key].is_unique:
                raise ValueError(f"{label}: duplicated {key}")

    accepted = ledger["lineage_mapping_status"].eq("ACCEPTED").fillna(False)
    mapped = ledger["tcga_lineage"].isin(supported_lineages)
    if (
        not ledger["lineage_mapping_status"]
        .isin(["ACCEPTED", "AMBIGUOUS", "UNMAPPED"])
        .all()
        or not mapped.equals(accepted.astype(bool))
        or ledger.loc[~accepted, "tcga_lineage"].notna().any()
        or ledger.loc[~accepted, "complete_feature_coverage"].notna().any()
    ):
        raise ValueError("Ledger lineage assignment or coverage scope is inconsistent")

    require_values(ledger, ["project_id"], "CPTAC-3", "Ledger")
    for field, value in (
        ("primary_candidate_status", "SIMPLE_PRIMARY_CANDIDATE"),
        ("cohort_provenance_status", COHORT_SCOPE["cohort_provenance_status"]),
        ("donor_independence_status", COHORT_SCOPE["donor_independence_status"]),
        ("read_level_qc_status", READINESS["read_level_qc_status"]),
        ("source_112_valid_count_vector", "true"),
        ("source_112_invalid_count_values", "0"),
    ):
        require_values(ledger, [field], value, "Ledger")
    require_values(
        ledger.loc[accepted], ["complete_feature_coverage"], "true", "Ledger"
    )

    if (
        not ledger["external_cohort_eligibility"]
        .eq(accepted.map({True: "ELIGIBLE", False: "NOT_ELIGIBLE"}))
        .fillna(False)
        .all()
    ):
        raise ValueError("Ledger eligibility dispositions are inconsistent")
    reasons = ledger["lineage_mapping_status"].map(
        {
            "ACCEPTED": "ELIGIBLE_SOURCE_CANDIDATE",
            "AMBIGUOUS": "AMBIGUOUS_CANCER_LINEAGE",
            "UNMAPPED": "UNMAPPED_CANCER_LINEAGE",
        }
    )
    if not ledger["eligibility_reason"].eq(reasons).fillna(False).all():
        raise ValueError("Ledger eligibility reasons are inconsistent")

    common = [
        column
        for column in cohort.columns
        if column in ledger and column != "case_uuid"
    ]
    if not indexed_rows(cohort, common).equals(
        indexed_rows(ledger.loc[accepted], common)
    ):
        raise ValueError(
            "Cohort membership or source metadata differs from the eligibility ledger"
        )
    if not indexed_rows(compatibility, ["file_id"]).equals(
        indexed_rows(cohort, ["file_id"])
    ):
        raise ValueError("Raw-count compatibility membership differs from the cohort")

    for fields, value in (
        (["source_112_valid_count_vector", "complete_feature_coverage"], "true"),
        (["source_112_invalid_count_values", "n_reference_genes_missing"], "0"),
        (["n_reference_genes", "n_reference_genes_present"], str(n_genes)),
        (["raw_count_compatibility_status"], READINESS["raw_count_compatibility"]),
    ):
        require_values(compatibility, fields, value, "Compatibility")
    rows = compatibility["source_112_n_gene_rows"]
    if rows.isna().any() or rows.map(int).lt(n_genes).any():
        raise ValueError(
            "Compatibility gene-row counts cannot support the declared feature coverage"
        )


def validate_current_results(
    candidate, schemas, ledger, technical_inventory, feature_coverage
):
    eligibility = candidate["candidate_eligibility"]
    current = canonical_table(
        ledger[schemas["candidate_eligibility"]],
        schemas["candidate_eligibility"],
        "Current ledger",
    )
    keys = IDENTITY[1:]
    if not indexed_rows(eligibility, keys).equals(
        indexed_rows(technical_inventory[IDENTITY].astype("string"), keys)
    ):
        raise ValueError(
            "Candidate identities differ from the authenticated Notebook 112 inventory"
        )
    if (
        not eligibility.set_index("case_uuid")
        .sort_index()
        .equals(current.set_index("case_uuid").sort_index())
    ):
        raise ValueError(
            "Candidate eligibility differs from the current eligibility ledger"
        )

    eligible = ledger.loc[ledger["external_cohort_eligibility"].eq("ELIGIBLE")]
    for name in ("proposed_cohort", "raw_count_compatibility"):
        fields = schemas[name]
        expected = eligible
        if name == "raw_count_compatibility":
            expected = eligible.assign(
                raw_count_compatibility_status=READINESS["raw_count_compatibility"]
            )
        expected = canonical_table(expected[fields], fields, f"Current {name}")
        if (
            not candidate[name]
            .set_index("case_uuid")
            .sort_index()
            .equals(expected.set_index("case_uuid").sort_index())
        ):
            raise ValueError(
                f"{name} differs from the current eligibility and compatibility results"
            )

    coverage_fields = list(feature_coverage.columns)
    observed = canonical_table(
        candidate["raw_count_compatibility"][coverage_fields],
        coverage_fields,
        "Candidate coverage",
    )
    expected = canonical_table(feature_coverage, coverage_fields, "Current coverage")
    if (
        not observed.set_index("file_id")
        .sort_index()
        .equals(expected.set_index("file_id").sort_index())
    ):
        raise ValueError(
            "Candidate coverage differs from the current STAR feature assessment"
        )


def cohort_summary(tables, n_genes):
    cohort = tables["proposed_cohort"]
    return {
        **COHORT_SCOPE,
        "candidate_cases": len(tables["candidate_eligibility"]),
        "proposed_cases": len(cohort),
        "lineage_counts": cohort["tcga_lineage"].value_counts().sort_index().to_dict(),
        "reference_gene_count": n_genes,
    }


def read_bundle(directory, root, destination, schemas, supported_lineages):
    """Authenticate one local Notebook 113 bundle using its own recorded reference size."""
    manifest_bytes = (directory / MANIFEST_NAME).read_bytes()
    manifest = json.loads(manifest_bytes)
    if (
        type(manifest["schema_version"]) is not int
        or manifest["schema_version"] != 1
        or manifest["producer"] != PRODUCER
        or manifest["source_project"] != "CPTAC-3"
        or manifest["reference_artifacts"] != REFERENCE_ARTIFACTS
        or set(manifest["derived_outputs"]) != set(OUTPUT_NAMES)
        or set(manifest["source_inputs"]) != INPUT_NAMES
        or any(
            type(manifest["readiness"][key]) is not type(value)
            or manifest["readiness"][key] != value
            for key, value in READINESS.items()
        )
    ):
        raise ValueError(
            "Invalid Notebook 113 manifest schema or readiness declarations"
        )
    for name, entry in manifest["source_inputs"].items():
        if (
            not isinstance(entry["path"], str)
            or not entry["path"]
            or not valid_digest(entry["sha256"])
        ):
            raise ValueError(f"Invalid Notebook 113 source fingerprint: {name}")
    n_genes = manifest["cohort"]["reference_gene_count"]
    if type(n_genes) is not int or n_genes <= 0:
        raise ValueError("Invalid Notebook 113 manifest reference gene count")

    tables = {}
    for name, filename in OUTPUT_NAMES.items():
        path = directory / filename
        payload = path.read_bytes()
        receipt = manifest["derived_outputs"][name]
        if receipt["path"] != (destination / filename).relative_to(root).as_posix():
            raise ValueError(f"{name}: output path mismatch")
        if hashlib.sha256(payload).hexdigest() != receipt["sha256"]:
            raise ValueError(f"{name}: output SHA-256 mismatch")
        table = pd.read_csv(
            BytesIO(payload), dtype="string", keep_default_na=False, na_values=[""]
        )
        if table.shape != (receipt["rows"], receipt["columns"]):
            raise ValueError(f"{name}: output dimensions mismatch")
        tables[name] = canonical_table(table, schemas[name], name)

    validate_tables(tables, n_genes, supported_lineages)
    if manifest["cohort"] != cohort_summary(tables, n_genes):
        raise ValueError("Notebook 113 manifest cohort or lineage counts mismatch")
    return manifest, tables, manifest_bytes


def verify_inputs(root, fingerprints, registry, n_genes):
    if set(fingerprints) != INPUT_NAMES:
        raise ValueError("Notebook 113 authenticated input set is incomplete")
    for name, record in fingerprints.items():
        if (
            name != "artifact_registry"
            and calculate_sha256(root / record["path"]) != record["sha256"]
        ):
            raise ValueError(f"Notebook 113 input changed after authentication: {name}")
    current = load_artifact_registry(root / fingerprints["artifact_registry"]["path"])
    for artifact_id in REFERENCE_ARTIFACTS.values():
        if get_artifact(current, artifact_id) != get_artifact(registry, artifact_id):
            raise ValueError(
                f"Registry declaration changed after authentication: {artifact_id}"
            )
    reference = get_artifact(current, SHARED_GENE_ID)
    if (
        reference["shape"][0] != n_genes
        or shared_gene_path(current, root)
        != root / fingerprints["shared_gene_reference"]["path"]
    ):
        raise ValueError(
            "Authenticated shared-gene reference differs from the candidate denominator or path"
        )


def publish_bundle(
    root,
    destination,
    frames,
    schemas,
    fingerprints,
    registry,
    n_genes,
    supported_lineages,
    *,
    ledger,
    technical_inventory,
    feature_coverage,
    authorized,
):
    verify_inputs(root, fingerprints, registry, n_genes)
    candidate = {
        name: canonical_table(frame, schemas[name], name)
        for name, frame in frames.items()
    }
    validate_tables(candidate, n_genes, supported_lineages)
    validate_current_results(
        candidate, schemas, ledger, technical_inventory, feature_coverage
    )
    if authorized is not True:
        return None

    # An exclusive local directory serializes cooperating publishers and keeps recovery copies.
    work = destination / ".113-publication"
    try:
        work.mkdir()
    except FileExistsError as error:
        raise RuntimeError(
            f"Notebook 113 publication active or requires recovery: {work}"
        ) from error
    backup = work / "previous"
    retain_backup = True
    try:
        output_manifest = {}
        for name, filename in OUTPUT_NAMES.items():
            staged = work / filename
            frames[name].to_csv(staged, index=False)
            table = pd.read_csv(
                staged, dtype="string", keep_default_na=False, na_values=[""]
            )
            if not canonical_table(table, schemas[name], name).equals(candidate[name]):
                raise ValueError(f"{name}: staged CSV differs from the candidate")
            output_manifest[name] = {
                **fingerprint(destination / filename, root, calculate_sha256(staged)),
                "rows": table.shape[0],
                "columns": table.shape[1],
            }
        manifest = {
            "schema_version": 1,
            "producer": PRODUCER,
            "created_at_utc": datetime.now(timezone.utc).isoformat(),
            "source_project": "CPTAC-3",
            "reference_artifacts": REFERENCE_ARTIFACTS,
            "source_inputs": fingerprints,
            "derived_outputs": output_manifest,
            "cohort": cohort_summary(candidate, n_genes),
            "readiness": READINESS,
            "software": {"pandas": pd.__version__, "numpy": np.__version__},
        }
        (work / MANIFEST_NAME).write_text(
            json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )
        staged_manifest, staged_tables, staged_manifest_bytes = read_bundle(
            work, root, destination, schemas, supported_lineages
        )
        if staged_manifest != manifest or any(
            not table.equals(candidate[name]) for name, table in staged_tables.items()
        ):
            raise ValueError(
                "Staged Notebook 113 bundle differs from the validated candidate"
            )

        verify_inputs(root, fingerprints, registry, n_genes)
        filenames = [*OUTPUT_NAMES.values(), MANIFEST_NAME]
        backup.mkdir()
        for filename in filenames:
            path = destination / filename
            if path.exists():
                shutil.copyfile(path, backup / filename)
    except BaseException:
        shutil.rmtree(work)
        raise

    replaced = []
    try:
        for filename in filenames:
            (work / filename).replace(destination / filename)
            replaced.append(filename)
        _, _, persisted_manifest = read_bundle(
            destination, root, destination, schemas, supported_lineages
        )
        if persisted_manifest != staged_manifest_bytes:
            raise ValueError(
                "Persisted Notebook 113 manifest differs from the verified candidate"
            )
    except BaseException:
        try:
            for filename in replaced:
                path = destination / filename
                previous = backup / filename
                if previous.exists():
                    restore = work / filename
                    shutil.copyfile(previous, restore)
                    restore.replace(path)
                else:
                    path.unlink()
        except BaseException as error:
            raise RuntimeError(
                f"Notebook 113 rollback failed. Recovery files are in {backup}"
            ) from error
        retain_backup = False
        raise
    else:
        retain_backup = False
        return manifest
    finally:
        if not retain_backup:
            shutil.rmtree(work)
