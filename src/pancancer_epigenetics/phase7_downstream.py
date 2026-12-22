"""Authenticated registered handoffs for Phase 7 descriptive consolidation."""

import csv
import hashlib
import io
import itertools
import json
import re

import numpy as np
import pandas as pd

from pancancer_epigenetics import phase7_connectivity as connectivity
from pancancer_epigenetics import phase7_execution as phase7
from pancancer_epigenetics import phase7_publication as publication
from pancancer_epigenetics.phase7_calibration import CONTRACT_PATH as CALIBRATION_PATH
from pancancer_epigenetics.phase7_connectivity import require
from pancancer_epigenetics.utils.artifact_registry import load_artifact_registry
from pancancer_epigenetics.utils.file_checks import calculate_sha256

ANNOTATION = "phase1.110.primary_compound_annotation"
ANNOTATION_LOCATION = (
    "notebooks/phase1_data_acquisition_and_auditing/"
    "110_lincs_cmap_acquisition_and_audit.ipynb",
    "data/interim/perturbational/110_lincs_primary_compound_annotation_handoff.csv",
)
LINEAGE, PRIMARY, SENSITIVITY, DIAGNOSTICS, METADATA_701 = connectivity.OUTPUT_IDS
MAP = "phase7.702.perturbagen_structure_map"
STRUCTURES = "phase7.702.structure_connectivity_summary"
CATALOG = "phase7.702.perturbational_hypothesis_catalog"
METADATA_702 = "phase7.702.analysis_metadata"
RELATIONS = "phase7.703.mechanism_annotation_map"
MECHANISMS = "phase7.703.mechanism_summary"
METADATA_703 = "phase7.703.analysis_metadata"
NOTEBOOKS = {
    702: "702_compound_prioritization",
    703: "703_mechanism_of_action_aggregation",
}
OUTPUT_IDS = {
    702: (MAP, STRUCTURES, CATALOG, METADATA_702),
    703: (RELATIONS, MECHANISMS, METADATA_703),
}
SUFFIXES = {
    702: ("csv", "csv", "parquet", "json"),
    703: ("csv", "parquet", "json"),
}
NOTEBOOK_PATHS = {
    number: f"notebooks/phase7_perturbational_hypotheses/{name}.ipynb"
    for number, name in NOTEBOOKS.items()
}
OUTPUT_LOCATIONS = {
    number: {
        key: (
            NOTEBOOK_PATHS[number],
            f"{phase7.OUTPUT_DIR}/{number}_{key.rsplit('.', 1)[1]}.{suffix}",
        )
        for key, suffix in zip(keys, SUFFIXES[number])
    }
    for number, keys in OUTPUT_IDS.items()
}
INPUT_IDS = {
    702: (PRIMARY, SENSITIVITY, DIAGNOSTICS, METADATA_701, ANNOTATION),
    703: (*OUTPUT_IDS[702], ANNOTATION),
}
DEPENDENCIES = {
    MAP: (ANNOTATION, PRIMARY),
    STRUCTURES: (MAP, PRIMARY, METADATA_701),
    CATALOG: (PRIMARY, SENSITIVITY, DIAGNOSTICS, MAP, STRUCTURES, METADATA_701),
    METADATA_702: (*INPUT_IDS[702], MAP, STRUCTURES, CATALOG),
    RELATIONS: (ANNOTATION, MAP),
    MECHANISMS: (ANNOTATION, MAP, STRUCTURES, CATALOG, METADATA_702),
    METADATA_703: (*INPUT_IDS[703], METADATA_701, RELATIONS, MECHANISMS),
}
KEYS = ["program_id", "pert_id"]
STRUCTURE_KEYS = ["program_id", "exact_structure_id"]
SENSITIVITY_TYPES = {
    "landmark_weighted_cosine": "landmark",
    "pooled_cell_line_weighted_cosine": "pooled_cell_line",
    "is_hiq_weighted_cosine": "is_hiq",
    "cmap_style_raw_wtcs": "cmap_style",
}
COMPETITIVE = "competitive_matched_pseudoprogram"
PROVIDER = ("tas", "ss_ngene", "cc_q75")
HALLMARKS = (
    "HALLMARK_E2F_TARGETS",
    "HALLMARK_G2M_CHECKPOINT",
    "HALLMARK_P53_PATHWAY",
    "HALLMARK_APOPTOSIS",
    "HALLMARK_UNFOLDED_PROTEIN_RESPONSE",
)
DIAGNOSTIC_COLUMNS = {
    name: f"diagnostic_{name.lower()}" for name in (*PROVIDER, *HALLMARKS)
}
RESOLVED_BASES = {
    "FULL_INCHIKEY",
    "SMILES_TO_UNIQUE_INCHIKEY",
    "CANONICAL_SMILES_FALLBACK",
}
TEXT_FIELDS = {
    "pert_id",
    "program_id",
    "cmap_name",
    "compound_aliases",
    "target",
    "moa",
    "canonical_smiles",
    "inchi_key",
    "full_inchi_key",
    "resolved_full_inchi_key",
    "inchi_connectivity_block",
    "exact_structure_id",
    "structure_identity_basis",
    "direction_concordance",
    "annotation_type",
    "annotation_status",
    "annotation_value",
    "mc_stop_reason",
}


def references(keys):
    return [{"type": "artifact", "artifact_id": key} for key in keys]


def identity_fields(entry):
    return {key: entry[key] for key in ("path", "shape", "size_bytes", "sha256")}


def read_table(content, path, entry):
    if path.suffix != ".csv":
        return phase7.read_artifact(content, path, entry)
    header = next(csv.reader(io.StringIO(content.decode("utf-8-sig"))), [])
    require(len(header) == len(set(header)), f"Duplicate CSV columns in {path}")
    dtype = {
        col: str
        for col in header
        if col in TEXT_FIELDS or col.endswith(("_json", "_status"))
    }
    frame = pd.read_csv(
        io.BytesIO(content),
        dtype=dtype,
        float_precision="round_trip",
        keep_default_na=False,
        na_values=[""],
    )
    require(
        frame.index.equals(pd.RangeIndex(len(frame)))
        and list(frame.shape) == entry["shape"],
        f"Unexpected CSV index or declared dimensions in {path}",
    )
    return frame


def authenticate(registry, locations, root, *, read=True):
    paths = phase7.registered_paths(registry, locations, root)
    entries = {key: registry["artifacts"][key] for key in paths}
    data = {}
    if read:
        for key, path in paths.items():
            data[key] = read_table(
                phase7.checked_bytes(path, entries[key], key), path, entries[key]
            )
    return data, entries


def rows(frame, columns):
    return list(frame[columns].itertuples(index=False, name=None))


def exact_keys(frame, columns, expected, label, *, ordered=False):
    actual = rows(frame, columns)
    match = actual == expected if ordered else set(actual) == set(expected)
    require(
        len(actual) == len(expected) and match and len(set(actual)) == len(actual),
        f"Unexpected, missing or duplicate {label} keys",
    )


def check_program_index(frame, programs):
    require(
        pd.api.types.is_integer_dtype(frame["program_index"])
        and frame["program_index"]
        .eq(frame["program_id"].map({program: i for i, program in enumerate(programs)}))
        .all(),
        "Program indices differ from the authoritative order",
    )


def contract(root):
    return {
        "absolute": phase7.absolute_identity(root),
        "path": phase7.CONTRACT_PATH,
        "sha256": calculate_sha256(root / phase7.CONTRACT_PATH),
        "prospective_amendment": phase7.AMENDMENT,
    }


def calibration_amendment(root):
    return {
        "path": CALIBRATION_PATH,
        "sha256": calculate_sha256(root / CALIBRATION_PATH),
    }


def digest(value):
    return isinstance(value, str) and re.fullmatch(r"[0-9a-f]{64}", value) is not None


def family_from_axes(programs, perturbagens, family):
    require(
        isinstance(programs, list)
        and isinstance(perturbagens, list)
        and all(
            isinstance(value, str) and value and value == value.strip()
            for value in [*programs, *perturbagens]
        )
        and programs
        and perturbagens
        and len(programs) == len(set(programs))
        and perturbagens == sorted(set(perturbagens)),
        "Invalid ordered program or perturbagen axis",
    )
    keys = list(itertools.product(programs, perturbagens))
    ordered = [list(key) for key in keys]
    require(
        family["perturbagen_ids"] == perturbagens
        and family["ordered_keys"] == ordered
        and family["order"] == "program-major catalog order, then pert_id ascending"
        and family["fingerprint"] == phase7.fingerprint("primary-family", ordered),
        "Incompatible authoritative primary family",
    )
    return keys


def check_output_links(metadata, keys, entries):
    require(
        metadata["output_identities"]
        == {key: identity_fields(entries[key]) for key in keys},
        "Producer metadata output identities differ from the registry",
    )


def check_701(root, registry, data, entries):
    metadata = data[METADATA_701]
    require(
        metadata.get("schema_version") == 2
        and metadata.get("notebook") == connectivity.NOTEBOOK_PATH
        and metadata.get("closure")
        == {"status": "validated", "reference_checks_passed": True},
        "Notebook 702 requires validated Notebook 701 schema-v2 closure",
    )
    registered = registry["artifacts"]
    # Verify lineage independently and retain its immutable link through 701 metadata.
    _, lineage = authenticate(
        registry, {LINEAGE: connectivity.OUTPUT_LOCATIONS[LINEAGE]}, root, read=False
    )
    check_output_links(metadata, connectivity.OUTPUT_IDS[:-1], {**entries, **lineage})
    phase7.require_identities({**entries, **lineage}, root)
    execution = metadata["execution"]
    axes, family = metadata["ordered_axes"], metadata["ordered_primary_family"]
    programs, perturbagens = axes["programs"], axes["perturbagens"]
    keys = family_from_axes(programs, perturbagens, family)
    authority = execution["authority"]
    source_entries = execution["inputs"]
    source_locations = {
        **phase7.OUTPUT_LOCATIONS,
        **{key: phase7.INPUT_LOCATIONS[key] for key in connectivity.LINCS_IDS},
    }
    _, registered_sources = authenticate(registry, source_locations, root, read=False)
    phase7.require_identities(registered_sources, root)
    frozen = registered_sources[phase7.METADATA_ID]
    handoff = json.loads(phase7.checked_bytes(root / frozen["path"], frozen, phase7.METADATA_ID))
    linked = handoff["execution_specification"]["upstream_artifacts"]
    require(set(linked) == set(phase7.INPUT_ARTIFACT_IDS)
            and all(registered.get(k) == v for k, v in linked.items()),
            "Stale 700 source declarations")
    phase7.require_identities(linked, root)
    require(
        metadata["contract"] == execution["contract"] == contract(root)
        and metadata["evaluability"]["minimum_cell_lines"] == 5
        and metadata["evaluability"]["minimum_lineages"] == 4
        and execution["implementation"] == connectivity.implementation_identity(root)
        and execution["decision_policy"] == connectivity.decision_policy(root)
        and metadata["execution_identity"]
        == connectivity.identity("execution", execution)
        and execution["axes"] == connectivity.identity("axes", axes)
        and execution["family"] == family["fingerprint"]
        and digest(metadata["observed_identity"])
        and source_entries == registered_sources
        and authority["handoff"]
        == {key: source_entries[key] for key in phase7.OUTPUT_IDS}
        and authority["execution_fingerprint"] == handoff["execution_fingerprint"]
        == phase7.fingerprint("execution-specification", handoff["execution_specification"])
        and handoff["execution_specification"]["contract"] == execution["contract"]
        and handoff["execution_specification"]["primary_family"] == family
        and handoff["execution_specification"]["programs"] == metadata["programs"],
        "Notebook 701 execution, contract or declared upstream linkage differs",
    )
    raw = execution["raw_sources"]
    raw_ref = lambda name: {"type": "raw_registry", "ref": raw[name]["registry_ref"]}
    lincs = connectivity.LINCS_IDS
    lineage_refs = [
        *references(
            [
                phase7.QUERY_ID,
                phase7.STRATA_ID,
                phase7.METADATA_ID,
                lincs[0],
                lincs[1],
                lincs[4],
            ]
        ),
        raw_ref("level5_trt_cp"),
        raw_ref("geneinfo"),
    ]
    declared = {
        LINEAGE: lineage_refs,
        PRIMARY: [*references([LINEAGE, phase7.BENCHMARK_ID, lincs[2]]), *lineage_refs],
        SENSITIVITY: [*references([PRIMARY, lincs[3]]), *lineage_refs],
        DIAGNOSTICS: [
            *references([*lincs[:3], phase7.STRATA_ID]),
            raw_ref("hallmark"),
            raw_ref("geneinfo"),
            raw_ref("level5_trt_cp"),
        ],
        METADATA_701: [
            *references([*connectivity.OUTPUT_IDS[:-1], *source_entries]),
            *map(raw_ref, raw),
        ],
    }
    require(
        all(
            sorted(map(phase7.canonical_json, registered[key]["inputs"]))
            == sorted(map(phase7.canonical_json, deps))
            for key, deps in declared.items()
        ),
        "Notebook 701 output dependency declarations differ",
    )
    check_calibration(metadata["outcome_blind_calibration"], execution["engineering"])
    require(
        [item["program_id"] for item in metadata["programs"]] == programs,
        "Notebook 701 program specifications differ from the ordered axis",
    )
    return programs, perturbagens, family, keys


def check_calibration(evidence, engineering):
    # Notebook 701 verifies the run-scoped envelope and report before scoring.
    # Validate the published attestation against the workload engineering it records.
    measurements = evidence["measurements"]
    limits = engineering["resource_limits"]
    total = evidence["total_elapsed_seconds"]
    expected_cases = {
        "maximum_100_percent",
        "reduced_50_percent",
        "reduced_10_percent_ceiling",
        "tail_1_percent",
        "tail_0_1_percent",
        "tail_0_01_percent",
    }
    require(
        isinstance(evidence["run"], str)
        and re.fullmatch(r"run-[a-zA-Z0-9_-]+", evidence["run"])
        and all(digest(evidence[key]) for key in ("envelope_sha256", "report_sha256"))
        and limits == phase7.BENCHMARK_RESOURCE_LIMITS
        and phase7.valid_elapsed_seconds(total)
        and measurements.keys()
        == {
            "cache",
            "evaluability",
            f'{engineering["batched_case"]}/restart',
            *(
                f"{case}/{mode}"
                for case in expected_cases
                for mode in ("scalar", "batched")
            ),
        }
        and all(
            phase7.valid_elapsed_seconds(record["seconds"])
            and record["seconds"] <= total
            and 0
            < record["peak_sampled_rss_bytes"]
            <= limits["maximum_ram_gib"] * 1024**3
            and 0
            < record["peak_sampled_run_storage_bytes"]
            <= limits["maximum_temporary_storage_gib"] * 1024**3
            and record["process_io_deltas"]
            and all(
                type(n) is int and n >= 0 for n in record["process_io_deltas"].values()
            )
            for record in measurements.values()
        ),
        "Missing compatible Notebook 701 calibration provenance",
    )


PRIMARY_COLUMNS = {
    *KEYS,
    "program_index",
    "perturbagen_index",
    "T_observed",
    "native_stop_code", "execution_identity", "decision_complete", "sampling_complete",
    "C_raw",
    *(
        f"n_evaluable_{level}s"
        for level in ("signature", "condition", "timepoint", "cell_line", "lineage")
    ),
    "lineage_q25_C_raw",
    "lineage_q75_C_raw",
    "lineage_iqr_C_raw",
    "fraction_negative_lineages",
    "evaluability_status",
    "directional_status",
    "p_conditional",
    "p_lower",
    "p_upper",
    "q_BY_global_lower",
    "q_BH_global_lower",
    "q_BY_program_descriptive_lower",
    "q_BH_program_descriptive_lower",
    "p_for_multiplicity",
    "mc_L",
    "mc_g",
    "mc_stop_reason",
    "Bmax",
    "q_BY_global",
    "q_BH_global",
    "q_BY_program_descriptive",
    "q_BH_program_descriptive",
    "primary_support_status",
}


def primary_reporting(data, *, catalog=None):
    metadata = data[METADATA_701]
    primary = data[PRIMARY] if catalog is None else catalog
    return {
        "primary_identity": phase7.frame_fingerprint(
            "inherited-primary", primary[sorted(PRIMARY_COLUMNS)]
        ),
        "policy": metadata["execution"]["decision_policy"],
        "decision": metadata["primary_randomization"]["decision"],
        "adjusted_values": connectivity.ADJUSTED_VALUES,
        "display_order": "may differ from reference completion",
    }


def validate_primary_evidence(primary, metadata, programs, perturbagens):
    """Rebuild native arrays and endpoint inference from ordered persisted fields."""
    evidence = metadata["primary_randomization"]
    execution = metadata["execution"]
    budget = phase7.by_rank1_budget(len(primary))
    h, bmax = phase7.SEQUENTIAL_EXCEEDANCE_TARGET, budget["final_bmax"]
    boundary = evidence["committed_boundary"]
    require(
        type(boundary) is int
        and execution["engineering"]["checkpoint_interval_replicates"] == 1000
        and execution["decision_policy"]["name"]
        in (connectivity.REFERENCE_FULL_SAMPLING, connectivity.BY_DECISION_CERTIFIED_V1)
        and execution["decision_policy"]["q"] == budget["q"]
        and evidence["final_bmax"] == bmax
        and evidence["exceedance_target_h"] == h
        and all(evidence[k] == v for k, v in execution["stopping"].items())
        and all(metadata["multiplicity"][k] == v for k, v in budget.items())
        and metadata["multiplicity"]["adjusted_values"] == connectivity.ADJUSTED_VALUES
        and evidence["checkpoint_identity"]
        == connectivity.identity(
            "primary-checkpoint",
            [metadata["execution_identity"], metadata["observed_identity"]],
        )
        and primary["Bmax"].eq(bmax).all()
        and all(
            pd.api.types.is_integer_dtype(primary[k])
            and primary[k].between(0, bmax).all()
            for k in ("mc_g", "mc_L")
        ),
        "Incompatible primary sampling evidence",
    )
    covered = (
        primary["n_evaluable_cell_lines"].ge(
            metadata["evaluability"]["minimum_cell_lines"]
        )
        & primary["n_evaluable_lineages"].ge(
            metadata["evaluability"]["minimum_lineages"]
        )
    ).to_numpy()
    reason = primary["mc_stop_reason"]
    active = reason.eq("BY_DECISION_CERTIFIED").to_numpy()
    require(
        np.isfinite(primary.loc[covered, "C_raw"]).all()
        and np.array_equal(
            primary["evaluability_status"],
            np.where(covered, "EVALUABLE", "NOT_EVALUABLE"),
        )
        and np.array_equal(
            primary["directional_status"],
            connectivity.descriptive_sign(primary["C_raw"]),
        )
        and reason.isin(
            ["BY_DECISION_CERTIFIED", "H_EXCEEDANCES", "BMAX_G_LT_H", "NOT_SAMPLED"]
        ).all()
        and (not active.any() or (boundary > 0 and boundary % 1000 == 0)),
        "Invalid primary eligibility or sampling status",
    )

    def matrix(values):
        return np.asarray(values).reshape(len(programs), len(perturbagens)).T

    arrays = {
        "g": matrix(primary["mc_g"].to_numpy(np.int32)),
        "L": matrix(primary["mc_L"].to_numpy(np.int32)),
        "active": matrix(active),
        "stop": matrix(
            np.select(
                [reason.eq("H_EXCEEDANCES"), reason.eq("BMAX_G_LT_H")],
                [1, 2],
                default=0,
            ).astype(np.int8)
        ),
    }
    decision = connectivity.primary_certificate(
        boundary,
        arrays,
        matrix(covered),
        h,
        bmax,
        policy=execution["decision_policy"]["name"],
    )
    require(
        decision["decision_complete"]
        and (
            decision["sampling_complete"]
            or decision["policy"] == connectivity.BY_DECISION_CERTIFIED_V1
        )
        and decision == evidence["decision"]
        and primary["execution_identity"].eq(metadata["execution_identity"]).all()
        and primary["decision_complete"].eq(True).all()
        and primary["sampling_complete"].eq(decision["sampling_complete"]).all()
        and np.array_equal(primary["native_stop_code"], arrays["stop"].T.ravel())
        and np.array_equal(reason.eq("NOT_SAMPLED"), ~covered)
        and np.array_equal(primary.loc[primary.C_raw.eq(0), "mc_g"],
                           primary.loc[primary.C_raw.eq(0), "mc_L"])
        and evidence["arrays"]
        == {k: connectivity.array_identity(v) for k, v in arrays.items()}
        and evidence["native_stop_counts"]
        == {str(i): int((arrays["stop"] == i).sum()) for i in range(3)},
        "Primary certificate or native state differs",
    )
    lower, upper = connectivity.terminal_bounds(
        arrays["g"], arrays["L"], arrays["stop"], arrays["active"], h, bmax
    )
    expected = {
        "p_conditional": np.where(active | ~covered, np.nan, upper),
        "p_lower": lower,
        "p_upper": upper,
        "p_for_multiplicity": upper,
    }
    for method, adjust in (
        ("BY", connectivity.adjust_by),
        ("BH", connectivity.adjust_bh),
    ):
        for suffix, values in (("", upper), ("_lower", lower)):
            expected[f"q_{method}_global{suffix}"] = adjust(values)
            expected[f"q_{method}_program_descriptive{suffix}"] = np.concatenate(
                [adjust(block) for block in matrix(values).T]
            )
    expected["primary_support_status"] = np.select(
        [~covered, expected["q_BY_global"] <= budget["q"]],
        ["NOT_EVALUABLE", "PRIMARY_BY_SUPPORTED"],
        default="EVALUABLE_NOT_BY_SUPPORTED",
    )
    for key, values in expected.items():
        np.testing.assert_array_equal(primary[key], values, err_msg=key)


def validate_701_tables(data, programs, perturbagens, keys):
    primary = data[PRIMARY]
    require(PRIMARY_COLUMNS <= set(primary), "Incomplete Notebook 701 primary schema")
    exact_keys(primary, KEYS, keys, "primary", ordered=True)
    check_program_index(primary, programs)
    metadata = data[METADATA_701]
    validate_primary_evidence(primary, metadata, programs, perturbagens)
    scores = primary["C_raw"].to_numpy(dtype=float)
    require(
        pd.api.types.is_integer_dtype(primary["perturbagen_index"])
        and primary["perturbagen_index"]
        .eq(primary["pert_id"].map({pert: i for i, pert in enumerate(perturbagens)}))
        .all()
        and np.array_equal(primary["T_observed"], np.abs(scores), equal_nan=True)
        and not np.isinf(scores).any()
        and primary["primary_support_status"].value_counts().to_dict()
        == metadata["evaluability"]["primary_status"],
        "Notebook 701 primary score, status, orientation or index differs",
    )
    require(
        {
            "sensitivity_score_raw",
            "sensitivity_evaluable",
            "competitive_draws",
            "competitive_g",
            "competitive_null_tail_fraction",
        }
        <= set(data[SENSITIVITY])
        and "diagnostic_value" in data[DIAGNOSTICS],
        "Incomplete Notebook 701 sensitivity or diagnostic schema",
    )
    supported = rows(
        primary.loc[primary["primary_support_status"].eq("PRIMARY_BY_SUPPORTED")], KEYS
    )
    expected = [(kind, *key) for kind in SENSITIVITY_TYPES for key in keys] + [
        (COMPETITIVE, *key) for key in supported
    ]
    exact_keys(data[SENSITIVITY], ["sensitivity_type", *KEYS], expected, "sensitivity")
    competitive = metadata["sensitivities"]["competitive"]
    plan = competitive["plan"]
    draws = connectivity.COMPETITIVE_DRAWS
    mask = primary["primary_support_status"].eq("PRIMARY_BY_SUPPORTED").to_numpy()
    require(
        plan["draws"] == draws
        and plan["namespace"] == phase7.RNG_NAMESPACES["competitive_null_sensitivity"]
        and plan["execution_fingerprint"]
        == metadata["execution"]["authority"]["execution_fingerprint"]
        and competitive["committed_draws"] == (draws if supported else 0)
        and competitive["plan_identity"]
        == metadata["execution"]["matching_plan"]
        == connectivity.identity("matching-plan", plan)
        and competitive["checkpoint_identity"]
        == connectivity.identity(
            "competitive-checkpoint",
            {
                "execution": metadata["execution_identity"],
                "observed": metadata["observed_identity"],
                "supported": connectivity.array_identity(
                    mask.reshape(len(programs), -1).T
                ),
                "matching_plan": competitive["plan_identity"],
                "draws": draws,
                "namespace": plan["namespace"],
            },
        ),
        "Incompatible competitive plan, checkpoint or draw count",
    )
    validate_competitive(
        data[SENSITIVITY], data[SENSITIVITY]["sensitivity_type"].eq(COMPETITIVE)
    )
    diagnostics = data[METADATA_701]["diagnostics"]
    require(
        diagnostics["provider_fields"] == list(PROVIDER)
        and [record["hallmark"] for record in diagnostics["hallmarks"]]
        == list(HALLMARKS),
        "Notebook 701 diagnostic metadata differs from the frozen panel",
    )
    groups = {
        "provider_activity_reproducibility": PROVIDER,
        "hallmark_mean_signed_z": HALLMARKS,
    }
    exact_keys(
        data[DIAGNOSTICS],
        ["diagnostic_type", "diagnostic_name", "pert_id"],
        [
            (kind, name, pert)
            for kind, names in groups.items()
            for name in names
            for pert in perturbagens
        ],
        "diagnostic",
    )


def validate_competitive(frame, supported):
    draws = connectivity.COMPETITIVE_DRAWS
    fields = ["competitive_draws", "competitive_g", "competitive_null_tail_fraction"]
    matched = frame.loc[supported, fields]
    g = matched["competitive_g"]
    require(
        frame.loc[~supported, fields].isna().all().all()
        and matched.notna().all().all()
        and matched["competitive_draws"].eq(draws).all()
        and g.between(0, draws).all()
        and g.eq(g.round()).all()
        and matched["competitive_null_tail_fraction"].eq((g + 1) / (draws + 1)).all(),
        "Incompatible competitive membership, counts or tail fractions",
    )


def check_annotation(frame, perturbagens):
    require(
        {
            "pert_id",
            "target",
            "moa",
            "cmap_name",
            "compound_aliases",
            "canonical_smiles",
            "inchi_key",
        }
        <= set(frame)
        and set(frame["pert_id"]) == set(perturbagens),
        "Notebook 110 compound annotation differs from the authoritative perturbagen universe",
    )


def implementation(root, number):
    path = NOTEBOOK_PATHS[number]
    sources = json.loads((root / path).read_bytes())["cells"]
    paths = (
        "src/pancancer_epigenetics/phase7_downstream.py",
        "src/pancancer_epigenetics/phase7_downstream_publication.py",
        "src/pancancer_epigenetics/phase7_publication.py",
        "src/pancancer_epigenetics/phase7_execution.py",
        "src/pancancer_epigenetics/phase7_connectivity.py",
        "src/pancancer_epigenetics/utils/artifact_registry.py",
    )
    return {
        "notebook_source": connectivity.identity(
            "notebook-source",
            [[cell["cell_type"], "".join(cell["source"])] for cell in sources],
        ),
        "project_sources": {path: calculate_sha256(root / path) for path in paths},
    }


def load_702(root, registry_path, *, registry=None):
    publication.require_clear(root, registry_path, 700)
    publication.require_clear(root, registry_path, 701)
    registry = load_artifact_registry(registry_path) if registry is None else registry
    locations = {
        **{
            key: connectivity.OUTPUT_LOCATIONS[key]
            for key in INPUT_IDS[702]
            if key != ANNOTATION
        },
        ANNOTATION: ANNOTATION_LOCATION,
    }
    data, entries = authenticate(registry, locations, root)
    programs, perturbagens, family, keys = check_701(root, registry, data, entries)
    check_annotation(data[ANNOTATION], perturbagens)
    validate_701_tables(data, programs, perturbagens, keys)
    publication.require_clear(root, registry_path, 700)
    publication.require_clear(root, registry_path, 701)
    return data, entries, programs, perturbagens, family, keys


def assign_structure(pert, full, smiles, matching_keys):
    """Apply the full-InChIKey-first hierarchy with perturbagen-specific unknowns."""
    if pd.notna(full):
        basis, key, resolved, conflict = (
            "FULL_INCHIKEY",
            f"INCHIKEY::{full}",
            full,
            len(matching_keys) > 1,
        )
    elif pd.isna(smiles):
        basis, key, resolved, conflict = (
            "UNKNOWN_PERT_ID",
            f"UNKNOWN_PERT_ID::{pert}",
            None,
            False,
        )
    elif len(matching_keys) == 1:
        resolved = next(iter(matching_keys))
        basis, key, conflict = (
            "SMILES_TO_UNIQUE_INCHIKEY",
            f"INCHIKEY::{resolved}",
            False,
        )
    elif matching_keys:
        basis, key, resolved, conflict = (
            "SMILES_AMBIGUOUS_UNRESOLVED",
            f"UNRESOLVED_SMILES::{pert}",
            None,
            True,
        )
    else:
        basis, key, resolved, conflict = (
            "CANONICAL_SMILES_FALLBACK",
            f"SMILES::{smiles}",
            None,
            False,
        )
    return {
        "structure_identity_basis": basis,
        "exact_structure_id": key,
        "resolved_full_inchi_key": resolved if resolved is not None else pd.NA,
        "smiles_inchi_conflict": conflict,
    }


def validate_structure_map(frame, perturbagens):
    exact_keys(frame, ["pert_id"], [(pert,) for pert in perturbagens], "structure map")
    pairs = (
        frame.dropna(subset=["full_inchi_key", "canonical_smiles"])
        .groupby("canonical_smiles")["full_inchi_key"]
        .agg(set)
        .to_dict()
    )
    multiplicity = frame.groupby("exact_structure_id")["pert_id"].transform("size")
    require(
        frame["n_pert_ids_exact_structure"].eq(multiplicity).all()
        and frame["shared_exact_structure"].eq(multiplicity.gt(1)).all(),
        "Exact structure multiplicity differs from mapping membership",
    )
    resolved = frame["resolved_full_inchi_key"].astype("string")
    blocks = resolved.str.slice(0, 14)
    counts = resolved.groupby(blocks).transform("nunique").fillna(0)
    require(
        frame["inchi_connectivity_block"]
        .astype("string")
        .fillna("")
        .equals(blocks.fillna(""))
        and frame["n_full_inchi_keys_in_connectivity_block"].eq(counts).all()
        and frame["shared_connectivity"].eq(counts.gt(1)).all(),
        "Descriptive InChIKey connectivity-block diagnostics differ",
    )
    for row in frame.itertuples(index=False):
        for column in ("full_inchi_key", "canonical_smiles"):
            value = getattr(row, column)
            require(
                pd.isna(value)
                or (value == value.strip() and value.casefold() != "restricted"),
                f"Unnormalized chemical identifier for {row.pert_id}",
            )
        expected = assign_structure(
            row.pert_id,
            row.full_inchi_key,
            row.canonical_smiles,
            pairs.get(row.canonical_smiles, ()),
        )
        for key, value in expected.items():
            actual = getattr(row, key)
            equal = (
                pd.isna(actual)
                if pd.isna(value)
                else pd.notna(actual) and actual == value
            )
            require(equal, f"Inconsistent {key} for {row.pert_id}")


def compare_keyed(actual, expected, keys):
    pd.testing.assert_frame_equal(
        actual.sort_values(keys).reset_index(drop=True),
        expected.sort_values(keys).reset_index(drop=True),
        check_exact=True,
    )


def validate_702_tables(data, programs, perturbagens, keys, *, primary=None):
    mapping, structures, catalog = (data[key] for key in (MAP, STRUCTURES, CATALOG))
    validate_structure_map(mapping, perturbagens)
    exact_keys(
        structures,
        STRUCTURE_KEYS,
        list(itertools.product(programs, mapping["exact_structure_id"].unique())),
        "structure summary",
    )
    check_program_index(structures, programs)
    exact_keys(catalog, KEYS, keys, "primary catalog")
    check_program_index(catalog, programs)
    supported = catalog["primary_support_status"].eq("PRIMARY_BY_SUPPORTED")
    validate_competitive(catalog, supported)
    require(
        np.array_equal(catalog["competitive_null_evaluated"], supported)
        and catalog.loc[~supported, "competitive_sensitivity_evaluable"].isna().all()
        and catalog.loc[supported, "competitive_sensitivity_evaluable"]
        .fillna(False)
        .all(),
        "Competitive evaluation flags differ from primary support",
    )
    if primary is not None:
        compare_keyed(catalog[primary.columns], primary, KEYS)
    expected_structures = catalog["pert_id"].map(
        mapping.set_index("pert_id")["exact_structure_id"]
    )
    require(
        catalog["exact_structure_id"].eq(expected_structures).all(),
        "Catalog structure assignment differs from the authenticated mapping",
    )
    grouped = catalog.groupby(STRUCTURE_KEYS, sort=False)
    members = grouped["pert_id"].agg(lambda s: sorted(s)).to_dict()
    numerical = grouped["C_raw"].agg(["count", "min", "max", "median"])
    by_key = structures.set_index(STRUCTURE_KEYS).loc[numerical.index]
    counts = grouped.agg(
        n_negative=("C_raw", lambda scores: scores.lt(0).sum()),
        n_positive=("C_raw", lambda scores: scores.gt(0).sum()),
        n_zero=("C_raw", lambda scores: scores.eq(0).sum()),
        n_evaluable=("evaluability_status", lambda status: status.eq("EVALUABLE").sum()),
        n_not_evaluable=("evaluability_status", lambda status: status.eq("NOT_EVALUABLE").sum()),
        n_primary_by_supported=("primary_support_status", lambda status: status.eq("PRIMARY_BY_SUPPORTED").sum()),
        n_evaluable_not_by_supported=("primary_support_status", lambda status: status.eq("EVALUABLE_NOT_BY_SUPPORTED").sum()),
        median_abs_connectivity=("T_observed", "median"),
    )
    for field in counts:
        np.testing.assert_array_equal(by_key[field], counts[field])
    for source, target in (
        ("count", "n_available_pert_ids"),
        ("min", "C_raw_min"),
        ("max", "C_raw_max"),
        ("median", "C_raw_median"),
    ):
        np.testing.assert_array_equal(by_key[target], numerical[source])
    status = {
        key: dict(zip(block["pert_id"], block["primary_support_status"]))
        for key, block in grouped
    }
    for row in structures.itertuples(index=False):
        key = row.program_id, row.exact_structure_id
        require(
            json.loads(row.pert_ids_json) == members[key]
            and row.n_pert_ids == len(members[key])
            and json.loads(row.pert_id_primary_status_json) == status[key],
            f"Structure summary membership or inherited statuses differ for {key}",
        )


def metadata_payload(
    root, number, entries, programs, perturbagens, family, upstream_identity, context
):
    payload = {
        "schema_version": 2,
        "notebook": NOTEBOOK_PATHS[number],
        "contract": contract(root),
        "calibration_amendment": calibration_amendment(root),
        "implementation": implementation(root, number),
        "input_entries": entries,
        "program_order": programs,
        "perturbagen_order": perturbagens,
        "ordered_primary_family": family,
        "upstream": upstream_identity,
        "analysis": context,
        "closure": {"status": "validated"},
    }
    return {
        **payload,
        "execution_identity": connectivity.identity(f"execution-{number}", payload),
    }


def upstream_701(data):
    m = data[METADATA_701]
    return {
        "execution_identity": m["execution_identity"],
        "ordered_program_specifications": m["programs"],
        "outcome_blind_calibration": m["outcome_blind_calibration"],
        "observed_identity": m["observed_identity"],
    }


def load_703(root, registry_path, *, registry=None):
    publication.require_clear(root, registry_path, 700)
    publication.require_clear(root, registry_path, 702)
    publication.require_clear(root, registry_path, 701)
    registry = load_artifact_registry(registry_path) if registry is None else registry
    data, entries = authenticate(
        registry, {**OUTPUT_LOCATIONS[702], ANNOTATION: ANNOTATION_LOCATION}, root
    )
    m = data[METADATA_702]
    require(
        m.get("schema_version") == 2
        and m.get("notebook") == NOTEBOOK_PATHS[702]
        and m.get("closure") == {"status": "validated"}
        and m.get("analysis", {}).get("primary_fields_preserved") is True,
        "Notebook 703 requires the validated Notebook 702 schema-v2 bundle",
    )
    check_output_links(m, OUTPUT_IDS[702][:-1], entries)
    payload = {
        k: v
        for k, v in m.items()
        if k not in {"execution_identity", "output_identities", "artifact_disposition"}
    }
    require(
        m["contract"] == contract(root)
        and m["calibration_amendment"] == calibration_amendment(root)
        and m["implementation"] == implementation(root, 702)
        and m["execution_identity"] == connectivity.identity("execution-702", payload)
        and set(m["input_entries"]) == set(INPUT_IDS[702])
        and all(
            registry["artifacts"].get(key) == entry
            for key, entry in m["input_entries"].items()
        )
        and all(
            entries[key]["inputs"] == references(DEPENDENCIES[key])
            for key in OUTPUT_IDS[702]
        ),
        "Notebook 702 execution, contract or upstream lineage differs",
    )
    programs, perturbagens, family = (
        m["program_order"],
        m["perturbagen_order"],
        m["ordered_primary_family"],
    )
    keys = family_from_axes(programs, perturbagens, family)
    # The compact 701 metadata is the authority for 702's recorded lineage.
    # The analytical 701 tables are not read by 703.
    authority, authority_entries = authenticate(
        registry, {METADATA_701: connectivity.OUTPUT_LOCATIONS[METADATA_701]}, root
    )
    upstream_programs, upstream_perts, upstream_family, _ = check_701(
        root, registry, authority, m["input_entries"]
    )
    require(
        authority_entries[METADATA_701] == m["input_entries"][METADATA_701]
        and upstream_701(authority) == m["upstream"]
        and (programs, perturbagens, family)
        == (upstream_programs, upstream_perts, upstream_family),
        "Notebook 702 authoritative axes or Notebook 701 execution linkage differ",
    )
    check_annotation(data[ANNOTATION], perturbagens)
    validate_702_tables(data, programs, perturbagens, keys)
    ordered = data[CATALOG].set_index(KEYS).loc[keys].reset_index()
    require(
        primary_reporting(authority, catalog=ordered)
        == m["analysis"]["primary_reporting"],
        "Notebook 702 inherited primary fields or reporting differ",
    )
    validate_primary_evidence(ordered, authority[METADATA_701], programs, perturbagens)
    publication.require_clear(root, registry_path, 700)
    publication.require_clear(root, registry_path, 702)
    publication.require_clear(root, registry_path, 701)
    return data, {**entries, **authority_entries}, programs, perturbagens, family, keys


def validate_mechanisms(bundle, programs, perturbagens, structures):
    relations, summary = bundle[RELATIONS], bundle[MECHANISMS]
    relation_keys = [
        "pert_id",
        "annotation_type",
        "annotation_value",
        "annotation_status",
    ]
    require(
        not relations.duplicated(relation_keys).any()
        and set(rows(relations, ["pert_id", "annotation_type"]))
        == set(itertools.product(perturbagens, ["MOA", "TARGET"]))
        and relations["annotation_status"]
        .eq(np.where(relations["annotation_value"].notna(), "ANNOTATED", "MISSING"))
        .all()
        and relations["eligible_unique_structure"]
        .eq(relations["structure_identity_basis"].isin(RESOLVED_BASES))
        .all(),
        "Invalid annotation relation coverage, missingness or structure eligibility",
    )
    by_moa = relations.loc[
        relations["annotation_type"].eq("MOA")
        & relations["annotation_status"].eq("ANNOTATED")
    ].groupby("annotation_value")
    axis = sorted(by_moa.groups)
    exact_keys(
        summary,
        ["program_id", "moa"],
        list(itertools.product(programs, axis)),
        "program × MoA",
        ordered=True,
    )
    memberships = {}
    for moa, block in by_moa:
        eligible = block["eligible_unique_structure"]
        memberships[moa] = (
            sorted(block["pert_id"].unique()),
            sorted(block.loc[~eligible, "pert_id"].unique()),
            sorted(block.loc[eligible, "exact_structure_id"].unique()),
        )
    indexed = structures.set_index(STRUCTURE_KEYS)
    medians = indexed["C_raw_median"]
    for row in summary.itertuples(index=False):
        ids, unresolved, resolved = memberships[row.moa]
        values = [
            {
                "exact_structure_id": key,
                "C_raw_median": float(value) if pd.notna(value) else None,
            }
            for key in resolved
            for value in [medians.at[(row.program_id, key)]]
        ]
        finite = np.array([item["C_raw_median"] for item in values if item["C_raw_median"] is not None])
        negative, positive = int((finite < 0).sum()), int((finite > 0).sum())
        direction = (
            "NOT_EVALUABLE" if not finite.size else
            "DISCORDANT" if negative and positive else
            "NEGATIVE_OR_ZERO" if negative else
            "POSITIVE_OR_ZERO" if positive else "ZERO_ONLY"
        )
        details = json.loads(row.within_structure_heterogeneity_json)
        require(
            row.n_negative_structures == negative and row.n_positive_structures == positive
            and row.n_zero_structures == int((finite == 0).sum())
            and row.direction_concordance == direction
            and sorted(item["exact_structure_id"] for item in details) == resolved
            and all(item[key] == indexed.at[(row.program_id, item["exact_structure_id"]), key]
                    for item in details for key in ("n_positive", "n_zero", "n_negative"))
            and json.loads(row.pert_ids_json) == ids
            and row.n_pert_ids == len(ids)
            and json.loads(row.unresolved_pert_ids_json) == unresolved
            and row.n_unresolved_pert_ids == len(unresolved)
            and json.loads(row.exact_structure_ids_json) == resolved
            and row.n_unique_structures == len(resolved)
            and json.loads(row.structure_C_raw_medians_json) == values
            and row.structure_evaluable_count
            == sum(v["C_raw_median"] is not None for v in values),
            f"Invalid mechanism membership or score linkage for {(row.program_id, row.moa)}",
        )
