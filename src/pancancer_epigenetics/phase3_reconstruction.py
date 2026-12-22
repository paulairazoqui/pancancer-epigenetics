"""Authenticate Phase 3 handoffs and stage complete reconstruction bundles."""

import csv
import json

import numpy as np
import pandas as pd

from pancancer_epigenetics.phase2_reconstruction import (
    Reconstruction,
    declared_artifact,
    verify_identity,
    verify_shape,
)
from pancancer_epigenetics.utils.artifact_registry import (
    _lock_artifact_registry,
    load_artifact_registry,
)
from pancancer_epigenetics.utils.file_checks import calculate_sha256, read_guard
from pancancer_epigenetics.utils.paths import Paths
from pancancer_epigenetics.utils.raw_data_registry import (
    get_dataset,
    load_raw_data_registry,
    resolve_canonical_dir,
)

AUTHORIZATION = "PANCANCER_REBUILD_PHASE3"
NOTEBOOK_DIR = "notebooks/phase3_cell_line_discovery_layer"
PRODUCERS = {
    "300": "300_cross_dataset_overlap_analysis.ipynb",
    "301": "301_identifier_landscape_and_harmonization_strategy.ipynb",
    "302": "302_integrated_modeling_cohort_construction.ipynb",
    "303": "303_expression_matrix_integration.ipynb",
    "306": "306_gdsc_pharmacology_integration.ipynb",
    "307": "307_pharmacological_phenotype_framework.ipynb",
    "308": "308_model_level_transcriptome_phenotype_integration.ipynb",
    "309": "309_phenotype_sensitivity_analysis.ipynb",
    "310": "310_program_discovery.ipynb",
    "311": "311_program_robustness.ipynb",
}

# These paths and producer names are the notebook interfaces.
OUTPUT_PATHS = {
    "phase3.300.shared_depmap_gdsc_models": "data/interim/metadata/300_shared_depmap_gdsc_models.csv",
    "phase3.301.harmonized_model_universe": "data/interim/metadata/301_harmonized_model_universe.csv",
    "phase3.302.integrated_modeling_cohort": "data/interim/metadata/302_integrated_modeling_cohort.csv",
    "phase3.303.harmonized_expression": "data/interim/expression/303_expression_harmonized.parquet",
    "phase3.306.drug_metadata": "data/interim/pharmacology/306_drug_metadata.csv",
    "phase3.306.gdsc_drug_response": "data/interim/pharmacology/306_gdsc_drug_response.csv",
    "phase3.306.integrated_pharmacology_cohort": "data/interim/pharmacology/306_integrated_pharmacology_cohort.csv",
    "phase3.307.drug_specific_phenotypes": "data/interim/pharmacology/307_drug_specific_phenotypes.parquet",
    "phase3.308.analysis_cohort": "data/interim/pharmacology/308_analysis_cohort.csv",
    "phase3.308.transcriptome_phenotype_dataset": "data/interim/pharmacology/308_transcriptome_phenotype_dataset.parquet",
    "phase3.309.phenotype_sensitivity_representations": "data/interim/pharmacology/309_phenotype_sensitivity_representations.parquet",
    "phase3.310.ica_program_loadings": "data/processed/cellline_programs/310_ica_program_loadings.parquet",
    "phase3.310.ica_program_scores": "data/processed/cellline_programs/310_ica_program_scores.parquet",
    "phase3.310.program_discovery_metadata": "data/processed/cellline_programs/310_program_discovery_metadata.json",
    "phase3.310.program_phenotype_associations": "data/processed/cellline_programs/310_program_phenotype_associations.csv",
    "phase3.311.program_robustness_metadata": "data/processed/cellline_programs/311_program_robustness_metadata.json",
    "phase3.311.program_robustness_summary": "data/processed/cellline_programs/311_program_robustness_summary.csv",
}

COMPANIONS = {
    "308": tuple("data/interim/pharmacology/308_" + n for n in (
        "drug_locations.csv", "model_coverage.csv", "phenotype_reference.json",
    )),
    "309": ("data/interim/pharmacology/309_sensitivity_reference.json",),
    "302": (
        "data/interim/metadata/302_model_layer_coverage.csv",
        "data/interim/metadata/302_cohort_summary.csv",
    )
}

KEYS = {
    "phase3.306.drug_metadata": ("DRUG_ID",),
    "phase3.306.gdsc_drug_response": ("SANGER_MODEL_ID", "DRUG_ID"),
    "phase3.307.drug_specific_phenotypes": ("ModelID", "DRUG_ID"),
    "phase3.310.ica_program_loadings": ("gene",),
    "phase3.310.program_phenotype_associations": ("program_id",),
    "phase3.311.program_robustness_summary": ("program_id",),
}
MODEL_BRIDGES = {
    "phase3.300.shared_depmap_gdsc_models",
    "phase3.301.harmonized_model_universe",
    "phase3.302.integrated_modeling_cohort",
    "phase3.306.integrated_pharmacology_cohort",
    "phase3.308.analysis_cohort",
    "phase3.309.phenotype_sensitivity_representations",
}


def require_key(table, *columns):
    if table[list(columns)].isna().any().any() or table.duplicated(list(columns)).any():
        raise ValueError(f"Missing or duplicate identifiers on axis {columns}")


def require_same_rows(actual, expected, *, check_dtype=True):
    pd.testing.assert_frame_equal(
        actual.reset_index(drop=True),
        expected.reset_index(drop=True),
        check_dtype=check_dtype,
        check_exact=True,
    )


def require_membership(actual, expected):
    if set(actual) != set(expected):
        raise ValueError(f"Different identifier sets for {actual.name}")


def verify_axes(artifact_id, value):
    if isinstance(value, dict):
        return
    if not value.columns.is_unique:
        raise ValueError(f"Duplicate column identifiers for {artifact_id}")
    require_key(value, *KEYS.get(artifact_id, ("ModelID",)))
    if artifact_id in MODEL_BRIDGES:
        require_key(value, "ModelID", "SangerModelID")
        # The shared and harmonized universes retain ambiguous Sanger mappings
        # for the eligibility decision made in Notebook 302.
        if artifact_id.split(".")[1] not in {"300", "301"}:
            require_key(value, "SangerModelID")


def notebook_path(producer):
    return f"{NOTEBOOK_DIR}/{PRODUCERS[producer]}"


def read_csv(path, **options):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        header = next(csv.reader(handle))
    if len(set(header)) != len(header) or not all(header):
        raise ValueError(f"Missing or duplicate CSV column identifiers: {path}")
    return pd.read_csv(
        path,
        keep_default_na=False,
        na_values=[""],
        float_precision="round_trip",
        low_memory=False,
        **options,
    )


def verify_csv(path, expected):
    dtypes = {}
    for column, series in expected.items():
        kind = pd.api.types.infer_dtype(series, skipna=True)
        if kind == "boolean" or pd.api.types.is_bool_dtype(series):
            dtypes[column] = "boolean"
        elif kind in {"string", "unicode"} or isinstance(series.dtype, pd.StringDtype):
            dtypes[column] = "string"
        elif pd.api.types.is_integer_dtype(series) and isinstance(
            series.dtype, pd.api.extensions.ExtensionDtype
        ):
            dtypes[column] = series.dtype
    written = read_csv(path, dtype=dtypes)
    reference = expected.reset_index(drop=True).copy(deep=False)
    for column, dtype in dtypes.items():
        if dtype == "string":
            reference[column] = reference[column].astype("string").replace("", pd.NA)
        elif dtype == "boolean":
            reference[column] = reference[column].astype("boolean")
    if not written.columns.equals(reference.columns):
        raise ValueError(f"Incorrect CSV column axis: {path}")
    for column in reference.select_dtypes(include=["float32"]):
        written[column] = written[column].astype("float32")
    pd.testing.assert_frame_equal(written.isna(), reference.isna())
    require_same_rows(written, reference, check_dtype=False)
    return written


def read_artifact(artifact_id, path, *, root=None, registry_path=None):
    """Authenticate the producer, bytes and analytical axes before consumption."""
    root = Paths.root if root is None else root
    registry_path = Paths.artifact_registry if registry_path is None else registry_path
    producer = notebook_path(artifact_id.split(".")[1])
    journal = Reconstruction.journal_path(registry_path, producer)
    if journal.exists():
        raise RuntimeError(f"Publication recovery is pending at {journal}.")
    with _lock_artifact_registry(journal), read_guard(registry_path), read_guard(path):
        if journal.exists():
            raise RuntimeError(f"Publication recovery is pending at {journal}.")
        registry = load_artifact_registry(registry_path)
        canonical = root / OUTPUT_PATHS[artifact_id]
        if path != canonical:
            raise ValueError(f"Noncanonical input path for {artifact_id}: {path}")
        record = declared_artifact(registry, artifact_id, producer, canonical, root)
        verify_identity(path, record)
        if path.suffix == ".json":
            value = json.loads(path.read_text(encoding="utf-8"))
            if not isinstance(value, dict):
                raise ValueError(f"Expected a metadata object: {path}")
        elif path.suffix == ".parquet":
            value = pd.read_parquet(path)
        else:
            value = read_csv(path, dtype={
                name: str for name in ("DRUG_ID", "DRUG_NAME", "SANGER_MODEL_ID",
                                       "ModelID", "SangerModelID", "OncotreeLineage")
            })
            # Keep noncanonical decimal labels (including leading zeros) as text.
            if "DRUG_ID" in value:
                ids = value.DRUG_ID
                if ids.str.fullmatch(r"0|[1-9][0-9]*").all() and ids.notna().all():
                    parsed = ids.map(int)
                    if pd.api.types.is_integer_dtype(parsed):
                        value["DRUG_ID"] = parsed
        verify_shape(value, record, path)
        verify_axes(artifact_id, value)
        return value


def authenticate_raw(dataset_id, *paths, root=None, registry_path=None):
    """Check audited local inputs against the approved provider snapshot."""
    root = Paths.root if root is None else root
    registry_path = Paths.raw_data_registry if registry_path is None else registry_path
    release = {"depmap": "Public 24Q4", "gdsc": "GDSC2"}[dataset_id]
    dataset = get_dataset(load_raw_data_registry(registry_path), dataset_id)
    if (
        dataset.get("release") != release
        or dataset.get("provenance_mode") != "file_managed"
        or dataset.get("canonical_dir") != f"data/raw/{dataset_id}"
    ):
        raise ValueError(f"Unexpected source declaration for {dataset_id}")
    directory = resolve_canonical_dir(dataset, root)
    for path in paths:
        if path != directory / path.name or path.resolve() != path:
            raise ValueError(f"Noncanonical raw input: {path}")
        record = dataset["files"][path.name]
        if record["status"] not in {"acquired_and_used", "acquired_not_used"}:
            raise ValueError(f"Raw input has no acquired provenance: {path}")
        verify_identity(path, record)


def verify_pair_exclusions(exclusions):
    if not (
        exclusions["ModelID"].eq("ACH-000837")
        & exclusions["SangerModelID"].eq("SIDM00117")
    ).any():
        raise ValueError("The approved ACH-000837 / SIDM00117 exclusion is missing.")


def _program_ids(table):
    require_key(table, "program_id")
    ids = table["program_id"]
    if not ids.map(lambda value: isinstance(value, str) and bool(value.strip())).all():
        raise ValueError("Missing or invalid ICA program identifiers.")
    return ids


def _recoverability(programs):
    flags = programs["is_recoverable"]
    if not pd.api.types.is_bool_dtype(flags) or flags.isna().any():
        raise ValueError(
            "ICA program recoverability flags must be nonmissing booleans."
        )
    return flags


def _validate_association_statistics(associations, *, adjusted):
    bounds = {"spearman_rho": (-1, 1), "p_value": (0, 1)}
    if adjusted:
        bounds["q_value"] = (0, 1)
    invalid = {}
    for column, (lower, upper) in bounds.items():
        valid = associations[column].map(
            lambda value: isinstance(value, (int, float, np.integer, np.floating))
            and not isinstance(value, bool)
            and lower <= value <= upper
        )
        if not valid.all():
            invalid[column] = associations.loc[~valid, "program_id"].tolist()
    if invalid:
        raise ValueError(
            f"Undefined or invalid association evidence for recoverable ICA programs: "
            f"{invalid}"
        )


def validate_association_family(programs, associations):
    """Require one valid Spearman result per recoverable program before BH."""
    expected = set(_program_ids(programs)[_recoverability(programs)])
    actual = set(_program_ids(associations))
    if actual != expected:
        raise ValueError(
            "ICA association testing family disagrees with recoverability. "
            f"Missing programs: {sorted(expected - actual)}. "
            f"Unexpected programs: {sorted(actual - expected)}."
        )
    _validate_association_statistics(associations, adjusted=False)


def validate_discovery(scores, associations, metadata, *, fdr_threshold):
    """Check the program axis and candidate evidence shared by 310 and 311."""
    association_ids = _program_ids(associations)
    if not scores.columns.is_unique or "ModelID" not in scores:
        raise ValueError("Missing or duplicate discovery score column identifiers.")
    program_ids = scores.columns.drop("ModelID").tolist()
    if (
        len(scores) != metadata["n_models"]
        or len(program_ids) != metadata["n_components"]
        or set(program_ids) != set(association_ids)
    ):
        raise ValueError("Discovery scores, associations and metadata disagree.")
    if not np.isfinite(scores[program_ids].to_numpy()).all():
        raise ValueError("Nonfinite ICA scores.")

    recoverable = _recoverability(associations)
    evaluated = associations.loc[recoverable]
    n_recoverable = metadata["ica"]["n_recoverable"]
    if type(n_recoverable) is not int or len(evaluated) != n_recoverable:
        raise ValueError("Discovery recoverable program count disagrees with metadata.")
    statistic_columns = ["spearman_rho", "p_value", "q_value"]
    if "absolute_spearman_rho" in associations:
        statistic_columns.append("absolute_spearman_rho")
    unexpected = associations.loc[~recoverable, statistic_columns].notna().any(axis=1)
    if unexpected.any():
        unexpected_ids = association_ids.loc[~recoverable][unexpected].tolist()
        raise ValueError(
            f"Unexpected association evidence for nonrecoverable ICA programs: "
            f"{unexpected_ids}"
        )
    _validate_association_statistics(evaluated, adjusted=True)

    phenotype = metadata["phenotype_association"]
    n_candidates = phenotype["n_fdr_candidates"]
    reported_selection = associations["passes_phenotype_fdr"]
    selected = recoverable & associations["q_value"].lt(fdr_threshold)
    if (
        phenotype["fdr_threshold"] != fdr_threshold
        or not pd.api.types.is_bool_dtype(reported_selection)
        or reported_selection.isna().any()
        or not np.array_equal(selected, reported_selection)
        or type(n_candidates) is not int
        or int(selected.sum()) != n_candidates
    ):
        raise ValueError("Discovery candidates disagree with the FDR evidence.")
    if not evaluated.empty:
        expected_q = bh(evaluated.p_value)
        if not np.array_equal(expected_q, evaluated.q_value):
            raise ValueError("BH values disagree with the complete recoverable family")
    return associations.loc[selected].copy()


def bh(values):
    p = np.asarray(values, dtype=float)
    if p.ndim != 1 or not len(p) or not np.isfinite(p).all() or ((p < 0) | (p > 1)).any():
        raise ValueError("Invalid or empty BH family")
    order = np.argsort(p)
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    q = np.empty_like(p)
    q[order] = np.minimum.accumulate(ranked[::-1])[::-1].clip(0, 1)
    return q


class Phase3Publication:
    """Validate each serialized candidate and close one producer transaction."""

    def __init__(self, producer, *, root=None, registry_path=None):
        root = Paths.root if root is None else root
        registry_path = (
            Paths.artifact_registry if registry_path is None else registry_path
        )
        notebook = notebook_path(producer)
        self.transaction = Reconstruction(
            notebook, AUTHORIZATION, registry_path, root, phase=3
        )
        try:
            registry = load_artifact_registry(registry_path)
            self.paths = {
                key: root / path
                for key, path in OUTPUT_PATHS.items()
                if key.split(".")[1] == producer
            }
            declared_ids = {
                key
                for key, record in registry["artifacts"].items()
                if record["producer"].get("path") == notebook
            }
            if declared_ids != self.paths.keys():
                raise ValueError(
                    f"Unexpected output declarations for Notebook {producer}"
                )
            for key, path in self.paths.items():
                declared_artifact(registry, key, notebook, path, root)
        except BaseException:
            self.transaction.release_lock()
            raise
        self.companions = tuple(root / path for path in COMPANIONS.get(producer, ()))
        self.outputs = {}
        self.identities = {}

    def stage_artifact(self, artifact_id, expected):
        final = self.paths[artifact_id]
        self.outputs.pop(artifact_id, None)
        written = self._stage(final, expected)
        verify_axes(artifact_id, written)
        self.outputs[artifact_id] = (
            final,
            written.shape if isinstance(written, pd.DataFrame) else None,
        )

    def stage_companion(self, final, expected):
        if final not in self.companions:
            raise ValueError(f"Unexpected companion: {final}")
        self._stage(final, expected)

    def _stage(self, final, expected):
        path = self.transaction.stage(final)
        self.identities.pop(final, None)
        if path.suffix == ".json":
            with path.open("w", encoding="utf-8") as handle:
                json.dump(expected, handle, indent=2, allow_nan=False)
        elif path.suffix == ".parquet":
            expected.to_parquet(path, index=False)
        else:
            expected.to_csv(path, index=False)
        identity = {"size_bytes": path.stat().st_size, "sha256": calculate_sha256(path)}
        if path.suffix == ".json":
            written = json.loads(path.read_text(encoding="utf-8"))
            if written != expected:
                raise ValueError(f"JSON round trip failed: {path}")
        elif path.suffix == ".parquet":
            written = pd.read_parquet(path)
            require_same_rows(written, expected)
        else:
            written = verify_csv(path, expected)
        self.identities[final] = identity
        return written

    def publish(self):
        for final, identity in self.identities.items():
            verify_identity(self.transaction.candidates[final], identity)
        return self.transaction.publish(
            self.outputs,
            identities={
                final: self.identities[final] for final, _ in self.outputs.values()
            },
            companions=self.companions,
            companion_identities={
                final: self.identities[final] for final in self.companions
            },
        )
