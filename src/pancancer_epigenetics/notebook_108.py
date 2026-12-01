"""Declaration and closure checks for the TCGA mutation acquisition bundle."""

import json
from hashlib import sha256
from io import BytesIO

import pandas as pd

from pancancer_epigenetics.phase2_reconstruction import (
    Reconstruction,
    declared_artifact,
    verify_identity,
    verify_shape,
)
from pancancer_epigenetics.utils.artifact_registry import (
    get_artifact,
    validate_artifact_registry,
)
from pancancer_epigenetics.utils.file_checks import calculate_sha256
from pancancer_epigenetics.utils.raw_data_registry import validate_raw_data_registry

NOTEBOOK = (
    "notebooks/phase1_data_acquisition_and_auditing/"
    "108_tcga_somatic_mutation_acquisition_and_audit.ipynb"
)
SAMPLE_ID = "phase2.203.final_sample_mapping"
SAMPLE_PRODUCER = (
    "notebooks/phase2_tumor_discovery_layer/203_tcga_multiomic_integration.ipynb"
)
SAMPLE_PATH = "data/interim/metadata/tcga_primary_tumor_multiomic_final_case_level_sample_mapping.csv"
COHORT_ID = "somatic_mutation_wxs_masked_maf"
SOURCE_DIRECTORY = "config/manifests/tcga_mutation"
MANIFEST_NAME = (
    "gdc_manifest_tcga_frozen_multiomic_exact_sample_wxs_masked_somatic_mutation.txt"
)
PREFIX = "phase1.108."
OUTPUTS = {
    "primary_file_handoff": ("genomics", "handoff"),
    "case_eligibility": ("metadata", "metadata"),
    "download_validation": ("genomics", "metadata"),
    "case_payload_status": ("metadata", "metadata"),
}


def file_identity(path):
    return {"size_bytes": path.stat().st_size, "sha256": calculate_sha256(path)}


def artifact_input(key):
    return {"type": "artifact", "artifact_id": key}


def raw_input(name):
    return {"type": "raw_registry", "ref": f"/tcga/cohorts/{COHORT_ID}/files/{name}"}


def expected_declarations():
    source = [
        artifact_input(SAMPLE_ID),
        raw_input("gdc_manifest_tcga_primary_tumor_wxs_masked_somatic_mutation.txt"),
        raw_input(
            "gdc_sample_sheet_tcga_primary_tumor_wxs_masked_somatic_mutation.tsv"
        ),
        raw_input("gdc_metadata_tcga_primary_tumor_wxs_masked_somatic_mutation.json"),
    ]
    inputs = {
        "primary_file_handoff": source,
        "case_eligibility": source,
        "download_validation": [
            artifact_input(PREFIX + "primary_file_handoff"),
            raw_input(MANIFEST_NAME),
        ],
        "case_payload_status": [
            artifact_input(PREFIX + "primary_file_handoff"),
            artifact_input(PREFIX + "download_validation"),
        ],
    }
    return {
        PREFIX
        + key: {
            "path": f"data/interim/{directory}/108_tcga_somatic_mutation_{key}.csv",
            "phase": 1,
            "status": "frozen",
            "artifact_role": role,
            "producer": {"type": "notebook", "path": NOTEBOOK},
            "inputs": inputs[key],
        }
        for key, (directory, role) in OUTPUTS.items()
    }


def read_registries(artifact_path, raw_path):
    if Reconstruction.journal_path(artifact_path, SAMPLE_PRODUCER).exists():
        raise ValueError("Notebook 203 publication recovery is pending.")
    raw = validate_raw_data_registry(json.loads(raw_path.read_bytes()))
    artifacts = validate_artifact_registry(json.loads(artifact_path.read_bytes()), raw)
    return artifacts, raw


def sample_entry(artifacts, root):
    path = root / SAMPLE_PATH
    entry = declared_artifact(artifacts, SAMPLE_ID, SAMPLE_PRODUCER, path, root)
    return path, entry


def load_sample_mapping(artifacts, root):
    path, entry = sample_entry(artifacts, root)
    payload = path.read_bytes()
    if (
        len(payload) != entry["size_bytes"]
        or sha256(payload).hexdigest() != entry["sha256"]
    ):
        raise ValueError(
            "Notebook 203 sample mapping has incorrect registered identity."
        )
    table = pd.read_csv(BytesIO(payload))
    verify_shape(table, entry, path)
    required = ["case_submitter_id", "sample_submitter_id", "project_id"]
    if (
        not set(required).issubset(table)
        or table[required].isna().any(axis=None)
        or not table["case_submitter_id"].is_unique
    ):
        raise ValueError(
            "Notebook 203 sample mapping has an invalid case-sample schema."
        )
    return table, entry


def verify_inputs(artifacts, root, sample_record, sources):
    path, current = sample_entry(artifacts, root)
    if current != sample_record:
        raise ValueError(
            "Notebook 203 sample mapping declaration changed during the audit."
        )
    verify_identity(path, current)
    for source, record in sources.items():
        verify_identity(source, record)


def verify_declarations(artifacts, root, outputs):
    expected = expected_declarations()
    actual = {
        key
        for key, entry in artifacts["artifacts"].items()
        if entry["producer"].get("path") == NOTEBOOK
    }
    if actual != expected.keys() or outputs.keys() != expected.keys():
        raise ValueError("Notebook 108 output declarations are incomplete.")
    identity_fields = {"shape", "size_bytes", "sha256"}
    for key, (path, _) in outputs.items():
        entry = get_artifact(artifacts, key)
        declaration = {k: v for k, v in entry.items() if k not in identity_fields}
        if declaration != expected[key] or path != root / declaration["path"]:
            raise ValueError(f"Incompatible Notebook 108 declaration: {key}")


def verify_raw_cohort(raw, expected):
    if raw["tcga"]["cohorts"].get(COHORT_ID) != expected:
        raise ValueError("Incompatible TCGA mutation raw resource declaration.")


def verify_publication(
    artifacts,
    raw,
    root,
    outputs,
    identities,
    companion_identities,
    expected_raw_cohort,
):
    verify_raw_cohort(raw, expected_raw_cohort)
    verify_declarations(artifacts, root, outputs)
    for key, (path, shape) in outputs.items():
        entry = get_artifact(artifacts, key)
        identity = identities[path]
        if entry["shape"] != list(shape) or any(
            entry[field] != identity[field] for field in identity
        ):
            raise ValueError(
                f"Published identity differs from the validated bundle: {key}"
            )
        verify_identity(path, entry)
    for path, identity in companion_identities.items():
        verify_identity(path, identity)
