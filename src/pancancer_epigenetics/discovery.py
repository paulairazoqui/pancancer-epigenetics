"""D01. Sparse observations, frozen reference and selection evidence."""

from hashlib import sha256
import json
from importlib.metadata import version

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from pancancer_epigenetics import phase3_reconstruction as p3
from pancancer_epigenetics.utils.file_checks import calculate_sha256, read_guard
from pancancer_epigenetics.utils.paths import Paths
from pancancer_epigenetics.utils.pharmacology_identity import (
    excluded_model_mask,
    load_pair_exclusions,
)

DEFINITION = "D01.v1/median_by_model(LN_IC50-median_by_DRUG_ID(LN_IC50))"
EXCLUSIONS = "config/pharmacology_pair_exclusions.csv"
COHORT = "phase3.302.integrated_modeling_cohort"
EXPRESSION = "phase3.303.harmonized_expression"
OBSERVED = "phase3.307.drug_specific_phenotypes"
ANALYSIS = "phase3.308.analysis_cohort"
MATRIX = "phase3.308.transcriptome_phenotype_dataset"
SENSITIVITY = "phase3.309.phenotype_sensitivity_representations"
PRIMARY = "selected_phenotype"


def digest(value):
    return sha256(
        json.dumps(value, sort_keys=True, allow_nan=False).encode()
    ).hexdigest()


def identifiers(series):
    if series.isna().any() or not all(
        isinstance(v, str) and v and v == v.strip() for v in series
    ):
        raise ValueError(f"Missing or ambiguous identifiers in {series.name}")


def finite(frame):
    if (
        any(d.kind not in "iuf" for d in frame.dtypes)
        or not np.isfinite(frame.to_numpy(dtype=float)).all()
    ):
        raise ValueError("Required observations must be finite numeric values")


def bridge(cohort, exclusions):
    p3.verify_pair_exclusions(exclusions)
    p3.require_key(exclusions, "ModelID", "SangerModelID")
    for name in ("ModelID", "SangerModelID"):
        p3.require_key(cohort, name)
        identifiers(cohort[name])
    identifiers(cohort.OncotreeLineage)
    if cohort.empty or excluded_model_mask(cohort, exclusions).any():
        raise ValueError("Empty reference or excluded pharmacology mapping")


def check_pairs(cohort, pairs):
    p3.require_key(pairs, "ModelID", "DRUG_ID")
    identifiers(pairs.ModelID)
    if not pd.api.types.is_integer_dtype(pairs.DRUG_ID):
        identifiers(pairs.DRUG_ID)
    if not all(isinstance(v, str) and v.strip() for v in pairs.DRUG_NAME):
        raise ValueError("Missing drug annotation")
    if pairs.groupby("DRUG_ID", observed=True).DRUG_NAME.nunique().ne(1).any():
        raise ValueError("Inconsistent drug annotation")
    finite(pairs[["LN_IC50", "AUC", "Z_SCORE"]])
    p3.require_membership(cohort.ModelID, pairs.ModelID)
    shared = cohort.columns.intersection(pairs.columns)
    expected = cohort.set_index("ModelID").loc[pairs.ModelID].reset_index()
    p3.require_same_rows(pairs[shared], expected[shared], check_dtype=False)
    if "SANGER_MODEL_ID" in pairs and not np.array_equal(
        pairs.SANGER_MODEL_ID, expected.SangerModelID
    ):
        raise ValueError("Incompatible Sanger linkage")


def centered(cohort, expression, pairs, exclusions):
    bridge(cohort, exclusions)
    check_pairs(cohort, pairs)
    p3.require_key(expression, "ModelID")
    p3.require_membership(cohort.ModelID, expression.ModelID)
    if not expression.columns.is_unique or len(expression.columns) < 2:
        raise ValueError("Invalid expression axis")
    finite(expression.drop(columns="ModelID"))
    y = pairs.LN_IC50.astype("float64")
    locations = y.groupby(pairs.DRUG_ID, observed=True).agg(
        median_ln_ic50="median", n_observed_models="size"
    )
    z = y - pairs.DRUG_ID.map(locations.median_ln_ic50)
    finite(z.to_frame())
    models = (
        z.groupby(pairs.ModelID, observed=True)
        .agg(selected_phenotype="median", n_unique_drug_ids="size")
        .loc[cohort.ModelID]
    )
    finite(locations)
    finite(models)
    if not (
        locations.n_observed_models.sum()
        == len(pairs)
        == models.n_unique_drug_ids.sum()
    ):
        raise ValueError("Sparse pair accounting failed")
    return locations.reset_index(), models.reset_index()


def artifact(key):
    return p3.read_artifact(key, Paths.root / p3.OUTPUT_PATHS[key])


def parents(*keys):
    with read_guard(Paths.artifact_registry):
        registry = p3.load_artifact_registry(Paths.artifact_registry)
        result = {}
        for key in keys:
            path = Paths.root / p3.OUTPUT_PATHS[key]
            producer = p3.notebook_path(key.split(".")[1])
            record = p3.declared_artifact(registry, key, producer, path, Paths.root)
            p3.verify_identity(path, record)
            result[key] = {k: record[k] for k in ("sha256", "size_bytes", "shape")}
        return result


def reference(cohort, expression, pairs):
    path = Paths.root / EXCLUSIONS
    with read_guard(path):
        locations, models = centered(
            cohort, expression, pairs, load_pair_exclusions(path)
        )
        exclusion = calculate_sha256(path)
    bridge_key = "phase3.306.integrated_pharmacology_cohort"
    raw_key = "phase3.306.gdsc_drug_response"
    p3.require_same_rows(artifact(bridge_key), cohort)
    raw = artifact(raw_key)
    mapped = raw.merge(
        cohort[["ModelID", "SangerModelID"]],
        how="left",
        left_on="SANGER_MODEL_ID",
        right_on="SangerModelID",
        validate="many_to_one",
    )
    p3.require_same_rows(pairs, mapped[pairs.columns])
    mask = pairs[["ModelID", "DRUG_ID"]].sort_values(["ModelID", "DRUG_ID"])
    evidence = {
        "definition": DEFINITION,
        "exclusion_sha256": exclusion,
        "numeric_policy": "float64, midpoint median, observed pairs only, singleton included",
        "parents": parents(COHORT, EXPRESSION, OBSERVED, bridge_key, raw_key),
        "versions": {name: version(name) for name in ("numpy", "pandas", "pyarrow")},
        "model_axis": expression.ModelID.tolist(),
        "gene_axis": expression.columns.drop("ModelID").tolist(),
        "cohort_sha256": digest(
            cohort[["ModelID", "SangerModelID", "OncotreeLineage"]].values.tolist()
        ),
        "mask_sha256": digest(list(mask.itertuples(index=False, name=None))),
        "pairs": len(mask),
        "drugs": len(locations),
        "models": len(models),
    }
    return locations, models, evidence


def staged(publication):
    return {
        key: dict(publication.identities[path], shape=list(shape))
        for key, (path, shape) in publication.outputs.items()
        if shape is not None
    }


def stage_reference(publication, locations, models, evidence):
    center, coverage, manifest = publication.companions
    for path, table in ((center, locations), (coverage, models)):
        publication.stage_companion(path, table)
        evidence[path.name] = dict(
            publication.identities[path], shape=list(table.shape)
        )
    evidence["outputs"] = staged(publication)
    publication.stage_companion(manifest, evidence)


def receipt(path, expected):
    with read_guard(path):
        if json.loads(path.read_bytes()) != expected:
            raise ValueError(f"Stale phenotype provenance: {path.name}")
        return calculate_sha256(path)


def authenticate_reference(*, sensitivity=None, matrix=None, analysis=None):
    """Reconcile both published 308 products against current sparse source bytes."""
    cohort, expression, pairs = map(artifact, (COHORT, EXPRESSION, OBSERVED))
    locations, models, evidence = reference(cohort, expression, pairs)
    center, coverage, manifest = [Paths.root / n for n in p3.COMPANIONS["308"]]
    for path, table in ((center, locations), (coverage, models)):
        with read_guard(path):
            p3.verify_csv(path, table)
            evidence[path.name] = dict(
                sha256=calculate_sha256(path),
                size_bytes=path.stat().st_size,
                shape=list(table.shape),
            )
    evidence["outputs"] = parents(ANALYSIS, MATRIX)
    for key, source, supplied in (
        (ANALYSIS, cohort, analysis),
        (MATRIX, expression, matrix),
    ):
        observed = artifact(key)
        if supplied is not None:
            p3.require_same_rows(observed, supplied)
        aligned = models.set_index("ModelID").loc[source.ModelID, PRIMARY].to_numpy()
        p3.require_same_rows(observed, source.assign(selected_phenotype=aligned))
    binding = {
        "definition": DEFINITION,
        "reference_sha256": receipt(manifest, evidence),
        "outputs": evidence["outputs"],
        "centers_sha256": evidence[center.name]["sha256"],
    }
    if sensitivity is not None:
        p3.require_same_rows(sensitivity[models.columns], models)
        p3.require_same_rows(
            sensitivity[["ModelID", "SangerModelID", "OncotreeLineage"]],
            cohort[["ModelID", "SangerModelID", "OncotreeLineage"]],
        )
        expected = {"reference": binding, "outputs": parents(SENSITIVITY)}
        receipt(Paths.root / p3.COMPANIONS["309"][0], expected)
    return binding


def validate_screen(scores, table, metadata, reference_binding, phenotype):
    selected = p3.validate_discovery(scores, table, metadata, fdr_threshold=0.05)
    if metadata["reference"] != reference_binding:
        raise ValueError("Incompatible primary phenotype identity")
    p3.require_key(scores, "ModelID")
    p3.require_key(phenotype, "ModelID")
    p3.require_membership(scores.ModelID, phenotype.ModelID)
    y = phenotype.set_index("ModelID").loc[scores.ModelID, PRIMARY]
    cols = ["median_loading_correlation", "median_score_correlation"]
    finite(table[cols])
    if (
        metadata["ica"]["stability_threshold"] != 0.70
        or table[cols].abs().gt(1).any().any()
        or not table[cols].ge(0.70).all(axis=1).equals(table.is_recoverable)
        or scores.columns.tolist() != ["ModelID", *table.program_id]
    ):
        raise ValueError("Inconsistent recovery evidence or score order")
    screen = metadata["phenotype_association"]
    family = table.loc[table.is_recoverable, "program_id"].tolist()
    if (
        screen["family"] != family
        or screen["candidates"] != selected.program_id.tolist()
        or screen["alternative"] != "two-sided"
        or screen["method"] != "spearman"
        or screen["fdr_method"] != "BH"
        or screen["phenotype"] != PRIMARY
        or not np.array_equal(
            table.family_role,
            np.where(
                table.is_recoverable, "tested", "excluded_below_recovery_threshold"
            ),
        )
    ):
        raise ValueError("Incompatible screening family or method")
    for row in table.loc[table.is_recoverable].itertuples():
        rho, p = spearmanr(scores[row.program_id], y, alternative="two-sided")
        if (rho, p, abs(rho)) != (
            row.spearman_rho,
            row.p_value,
            row.absolute_spearman_rho,
        ):
            raise ValueError(f"Incompatible association: {row.program_id}")
    return selected


def selection_inputs(metadata):
    records = parents(
        *(key for key in p3.OUTPUT_PATHS if key.startswith("phase3.310."))
    )
    if metadata["outputs"] != {
        k: v for k, v in records.items() if not k.endswith("_metadata")
    }:
        raise ValueError("Stale discovery selection outputs")
    return records | parents(SENSITIVITY)
