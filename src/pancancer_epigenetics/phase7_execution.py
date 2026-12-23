"""Authentication and publication for the Phase 7 Notebook 700 handoff."""

from __future__ import annotations

import csv
import hashlib
import io
import json
import math
import os
from decimal import ROUND_CEILING, ROUND_FLOOR, Decimal, localcontext
from fractions import Fraction
from pathlib import Path

import numpy as np
import pandas as pd

from pancancer_epigenetics import phase7_publication as publication
from pancancer_epigenetics.analysis_parameters import load_consensus_programs
from pancancer_epigenetics.utils.artifact_registry import (
    _lock_artifact_registry,
    get_artifact,
    load_artifact_registry,
    resolve_artifact_path,
    verify_artifact_identity,
)
from pancancer_epigenetics.utils.file_checks import calculate_sha256
from pancancer_epigenetics.utils.raw_data_registry import (
    get_file_by_role,
    load_raw_data_registry,
    resolve_canonical_dir,
    validate_file_identity,
)

NOTEBOOK_PATH = (
    "notebooks/phase7_perturbational_hypotheses/"
    "700_program_signature_construction.ipynb"
)
PRIMARY_COVERAGE = (5, 4)
ABSOLUTE_CONTRACT = "docs/contracts/ABSOLUTE_CONNECTIVITY.md"
ABSOLUTE_SPEC = {
    "version": "ABSOLUTE_CONNECTIVITY_V1",
    "statistic": "abs(C_raw)",
    "tail": "abs(null_score) >= abs(observed_score)",
    "order": "signed float64 signature/condition/time/line/lineage/perturbagen then magnitude",
    "biological_pole": "unresolved",
}


def absolute_identity(root):
    return {**ABSOLUTE_SPEC, "contract_sha256": calculate_sha256(root / ABSOLUTE_CONTRACT)}


CONTRACT_PATH = "docs/contracts/phase7/PHASE7_ANALYSIS_CONTRACT.md"
AMENDMENT = "Notebook 700 execution specification"
CATALOG_ID = "phase4.401.consensus_transcriptomic_program_catalog"
WEIGHTS_ID = "phase4.401.consensus_transcriptomic_gene_weights"
ROBUSTNESS_ID = "phase3.311.program_robustness_summary"
LINCS_PREFIX = "phase1.110."
LINCS_FILES = {
    "raw_input_inventory": "raw_input_inventory.csv",
    "program_representation_fidelity": "program_representation_fidelity.csv",
    "bing_gene_handoff": "bing_consensus_gene_handoff.csv",
    "landmark_gene_handoff": "landmark_consensus_gene_handoff.csv",
    "primary_signature_handoff": "primary_signature_handoff.parquet",
    "primary_perturbagen_coverage": "primary_perturbagen_coverage.csv",
    "primary_compound_annotation": "primary_compound_annotation_handoff.csv",
}
INPUT_ARTIFACT_IDS = (CATALOG_ID, WEIGHTS_ID, ROBUSTNESS_ID) + tuple(
    LINCS_PREFIX + name for name in LINCS_FILES
)
CONSENSUS_PRODUCER = (
    "notebooks/phase4_consensus_programs/401_consensus_program_construction.ipynb"
)
LINCS_PRODUCER = (
    "notebooks/phase1_data_acquisition_and_auditing/"
    "110_lincs_cmap_acquisition_and_audit.ipynb"
)
INPUT_LOCATIONS = {
    key: (
        CONSENSUS_PRODUCER,
        f"data/processed/consensus_programs/401_{key.split('.')[-1]}.csv",
    )
    for key in (CATALOG_ID, WEIGHTS_ID)
}
INPUT_LOCATIONS[ROBUSTNESS_ID] = (
    "notebooks/phase3_cell_line_discovery_layer/311_program_robustness.ipynb",
    "data/processed/cellline_programs/311_program_robustness_summary.csv",
)
INPUT_LOCATIONS.update(
    {
        LINCS_PREFIX
        + name: (LINCS_PRODUCER, f"data/interim/perturbational/110_lincs_{file}")
        for name, file in LINCS_FILES.items()
    }
)
OUTPUT_DIR = publication.OUTPUT_DIR
QUERY_ID, STRATA_ID, BENCHMARK_ID, METADATA_ID = OUTPUT_IDS = tuple(
    f"phase7.700.{name}"
    for name in (
        "program_query_definitions",
        "null_stratification_manifest",
        "benchmark_report",
        "analysis_metadata",
    )
)
OUTPUT_LOCATIONS = {
    key: (
        NOTEBOOK_PATH,
        f"{OUTPUT_DIR}/700_{key.split('.')[-1]}{'.csv' if key in (QUERY_ID, STRATA_ID) else '.json'}",
    )
    for key in OUTPUT_IDS
}
RAW_ROLES = {"geneinfo": "gene_metadata", "level5_trt_cp": "level5_compound_signatures"}
RNG_ENTROPY = 701
RNG_NAMESPACES = {
    "primary_conditional_null": 1,
    "competitive_null_sensitivity": 2,
    "outcome_blind_benchmark": 3,
}
PRIMARY_BY_Q = Decimal("0.05")
SEQUENTIAL_EXCEEDANCE_TARGET = 20
BENCHMARK_RESOURCE_LIMITS = {
    "maximum_ram_gib": 12.0,
    "maximum_temporary_storage_gib": 64.0,
}


def valid_elapsed_seconds(value):
    return (type(value) is int or type(value) is float and math.isfinite(value)) and (
        value >= 0
    )


def canonical_json(value):
    return json.dumps(
        value,
        sort_keys=True,
        separators=(",", ":"),
        ensure_ascii=False,
        allow_nan=False,
    ).encode("utf-8")


def fingerprint(domain, value):
    return hashlib.sha256(
        canonical_json([f"phase7.700/{domain}/v1", value])
    ).hexdigest()


def frame_records(frame):
    """Convert pandas extension and NumPy scalar data to JSON values."""
    return frame.astype(object).where(frame.notna(), None).to_dict("records")


def frame_fingerprint(domain, frame):
    return fingerprint(domain, [frame.columns.tolist(), frame_records(frame)])


def phase7_uniform_permutation(n_positions, namespace, replicate_id, stratum_id):
    seed = np.random.SeedSequence(
        entropy=RNG_ENTROPY, spawn_key=(namespace, replicate_id, stratum_id)
    )
    return np.random.Generator(np.random.PCG64DXSM(seed)).permutation(n_positions)


def by_rank1_budget(m):
    """Enclose mH_m/q by directed rounding and prove the selected ceiling."""
    if type(m) is not int or m < 1:
        raise ValueError("The complete BY family must have positive integer size")
    bounds = []
    for rounding in (ROUND_FLOOR, ROUND_CEILING):
        with localcontext() as ctx:
            ctx.prec, ctx.rounding = 50, rounding
            harmonic = sum((Decimal(1) / i for i in range(1, m + 1)), Decimal(0))
            bounds.append((harmonic, harmonic * m / PRIMARY_BY_Q))
    (harmonic, lower), (_, upper) = bounds
    ceiling = upper.to_integral_value(rounding=ROUND_CEILING)
    budget = int(ceiling) - 1
    # Small families can land exactly on an integer, e.g. m=3.
    if not (budget < lower <= upper <= ceiling):
        exact = sum((Fraction(1, i) for i in range(1, m + 1)), Fraction())
        inverse = m * exact / Fraction(PRIMARY_BY_Q)
        ceiling = Decimal(-(-inverse.numerator // inverse.denominator))
        budget = int(ceiling) - 1
        if not (Fraction(1, budget + 1) <= 1 / inverse < Fraction(1, budget)):
            raise ValueError("Cannot establish BY rank-1 reachability and minimality")
        with localcontext() as ctx:
            ctx.prec = 50
            harmonic = Decimal(exact.numerator) / exact.denominator
            lower = Decimal(inverse.numerator) / inverse.denominator
    with localcontext() as ctx:
        ctx.prec = 45
        return {
            "method": "Benjamini-Yekutieli",
            "scope": "complete primary family",
            "q": float(PRIMARY_BY_Q),
            "family_size": m,
            "harmonic_factor": str(+harmonic),
            "rank1_critical_p": str(Decimal(1) / lower),
            "final_bmax": budget,
            "minimum_attainable_mc_p": str(Decimal(1) / ceiling),
            "previous_bmax_floor": str(Decimal(1) / budget),
            "selection_rule": "ceil(m * H_m / q) - 1",
            "rank1_reachable": True,
            "minimal": True,
        }


def registered_paths(registry, locations, root):
    paths = {}
    for key, (producer, relative) in locations.items():
        entry = get_artifact(registry, key)
        path = resolve_artifact_path(registry, key, root)
        if (
            entry["producer"] != {"type": "notebook", "path": producer}
            or entry["path"] != relative
            or path != root.resolve() / relative
        ):
            raise ValueError(f"Unexpected registered producer or path for {key}")
        paths[key] = path
    return paths


def require_identities(entries, root):
    findings = verify_artifact_identity({"artifacts": entries}, root=root)
    if findings:
        raise ValueError(
            f"Registered artifact identity verification failed: {findings}"
        )


def checked_bytes(path, entry, label):
    content = path.read_bytes()
    if (
        len(content) != entry["size_bytes"]
        or hashlib.sha256(content).hexdigest() != entry["sha256"]
    ):
        raise ValueError(f"Authenticated byte identity differs for {label}")
    return content


def read_artifact(content, path, entry):
    if path.suffix == ".json":
        value = json.loads(content)
        if not isinstance(value, dict) or entry["shape"] is not None:
            raise ValueError(f"Unexpected JSON schema or dimensions for {path}")
        return value
    if path.suffix == ".parquet":
        frame = pd.read_parquet(io.BytesIO(content))
    else:
        header = next(csv.reader(io.StringIO(content.decode("utf-8-sig"))), [])
        if len(header) != len(set(header)):
            raise ValueError(f"Duplicate CSV columns in {path}")
        identifiers = {
            "cell_line_program",
            "consensus_program_id",
            "feature_space",
            "gene_symbol",
            "pert_id",
            "program_id",
            "robustness_category",
            "sig_id",
            "tumor_rna_axis",
        }
        frame = pd.read_csv(
            io.BytesIO(content),
            float_precision="round_trip",
            keep_default_na=False,
            dtype={column: str for column in header if column in identifiers},
        )
        if not frame.index.equals(pd.RangeIndex(len(frame))):
            raise ValueError(f"Unexpected implicit CSV index in {path}")
    if not frame.columns.is_unique or list(frame.shape) != entry["shape"]:
        raise ValueError(f"Declared dimensions differ for {path}: {frame.shape}")
    return frame


def load_artifact_inputs(registry_path, root):
    registry = load_artifact_registry(registry_path)
    paths = registered_paths(registry, INPUT_LOCATIONS, root)
    entries = {key: get_artifact(registry, key) for key in paths}
    frames = {
        key: read_artifact(checked_bytes(path, entries[key], key), path, entries[key])
        for key, path in paths.items()
    }
    programs = load_consensus_programs(registry_path=registry_path, root=root)
    catalog = frames[CATALOG_ID]
    fields = [
        "consensus_program_id",
        "tumor_rna_axis",
        "cell_line_program",
        "orientation_multiplier",
    ]
    if list(catalog[fields].itertuples(index=False, name=None)) != [
        (p.program_id, p.tumor_rna_axis, p.cell_line_program, p.orientation_multiplier)
        for p in programs
    ]:
        raise ValueError(
            "Shared program interface disagrees with authenticated catalog"
        )
    return entries, programs, frames


def source_stamp(stat):
    return stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns


def authenticate_raw_sources(raw_registry, inventory, root):
    dataset = raw_registry["lincs"]
    if (
        dataset["provenance_mode"] != "file_managed"
        or inventory["resource"].duplicated().any()
    ):
        raise ValueError("Invalid LINCS source registry or inventory")
    indexed = inventory.set_index("resource")
    paths, entries = {}, {}
    geneinfo = None
    for name, role in RAW_ROLES.items():
        filename, entry = get_file_by_role(dataset, role)
        validate_file_identity(entry, required=True)
        relative = f"{dataset['canonical_dir']}/{filename}"
        path = resolve_canonical_dir(dataset, root=root) / filename
        if not path.is_relative_to(root.resolve()) or path.resolve() != path:
            raise ValueError(f"Invalid LINCS path for {name}")
        registered = [relative, entry["size_bytes"], entry["sha256"]]
        if (
            indexed.loc[name, ["relative_path", "size_bytes", "sha256"]].tolist()
            != registered
        ):
            raise ValueError(
                f"LINCS inventory disagrees with raw registration for {name}"
            )
        before = source_stamp(path.stat())
        if name == "geneinfo":
            content = checked_bytes(path, entry, name)
            geneinfo = pd.read_csv(
                io.BytesIO(content),
                sep="\t",
                keep_default_na=False,
                dtype={"gene_symbol": str, "feature_space": str},
            )
        elif (
            before[2] != entry["size_bytes"]
            or calculate_sha256(path, chunk_size=2**23) != entry["sha256"]
        ):
            raise ValueError(
                f"Registered LINCS identity verification failed for {name}"
            )
        if source_stamp(path.stat()) != before:
            raise ValueError(f"LINCS source changed during authentication: {name}")
        paths[name] = path
        entries[name] = {
            "path": relative,
            "size_bytes": entry["size_bytes"],
            "sha256": entry["sha256"],
            "registry_ref": f"/lincs/files/{filename}",
        }
        if name == "level5_trt_cp":
            gctx_stamp = before
    return paths, entries, geneinfo, gctx_stamp


def prospective_declarations(entries, raw_entries):
    raw = [
        {"type": "raw_registry", "ref": entry["registry_ref"]}
        for entry in raw_entries.values()
    ]
    upstream = lambda ids: [{"type": "artifact", "artifact_id": key} for key in ids]
    query_inputs = (
        upstream(
            [CATALOG_ID, WEIGHTS_ID, ROBUSTNESS_ID]
            + [
                LINCS_PREFIX + name
                for name in (
                    "raw_input_inventory",
                    "program_representation_fidelity",
                    "bing_gene_handoff",
                    "landmark_gene_handoff",
                )
            ]
        )
        + raw
    )
    universe = upstream(
        [
            LINCS_PREFIX + name
            for name in ("primary_signature_handoff", "primary_perturbagen_coverage")
        ]
    )
    inputs = {
        QUERY_ID: query_inputs,
        STRATA_ID: upstream(
            [
                QUERY_ID,
                LINCS_PREFIX + "raw_input_inventory",
                LINCS_PREFIX + "primary_signature_handoff",
            ]
        )
        + raw,
        BENCHMARK_ID: upstream([QUERY_ID, STRATA_ID]) + universe,
        METADATA_ID: upstream([QUERY_ID, STRATA_ID, BENCHMARK_ID, *INPUT_ARTIFACT_IDS])
        + raw,
    }
    return {key: {**entries[key], "inputs": inputs[key]} for key in OUTPUT_IDS}


def _stage_candidate(key, candidate, path, previous):
    if isinstance(candidate, pd.DataFrame):
        candidate.to_csv(path, index=False, lineterminator="\n")
        columns = {
            col: candidate[col].dtype
            for col in candidate
            if pd.api.types.is_extension_array_dtype(candidate[col])
        }
        columns.update(
            {
                col: str
                for col in candidate
                if col not in columns and pd.api.types.is_string_dtype(candidate[col])
            }
        )
        # Empty cells represent nullable values only in columns that allow them.
        missing = {col: [""] for col in candidate if candidate[col].isna().any()}
        persisted = pd.read_csv(
            path,
            dtype=columns,
            float_precision="round_trip",
            keep_default_na=False,
            na_values=missing,
        )
        pd.testing.assert_frame_equal(
            candidate, persisted, check_dtype=False, check_exact=True
        )
        shape = list(persisted.shape)
    else:
        path.write_bytes(canonical_json(candidate) + b"\n")
        persisted = json.loads(path.read_bytes())
        if canonical_json(persisted) != canonical_json(candidate):
            raise ValueError(f"Persisted candidate differs for {key}")
        shape = None
    return persisted, {
        **previous,
        "shape": shape,
        "size_bytes": path.stat().st_size,
        "sha256": calculate_sha256(path),
    }


LEGACY_INPUTS = {
    QUERY_ID: publication.references(
        CATALOG_ID, WEIGHTS_ID, ROBUSTNESS_ID, LINCS_PREFIX + "bing_gene_handoff"
    ),
    STRATA_ID: publication.references(
        QUERY_ID,
        LINCS_PREFIX + "primary_signature_handoff",
        LINCS_PREFIX + "raw_input_inventory",
    ),
    BENCHMARK_ID: publication.references(
        QUERY_ID,
        STRATA_ID,
        LINCS_PREFIX + "primary_signature_handoff",
        LINCS_PREFIX + "primary_perturbagen_coverage",
    ),
    METADATA_ID: publication.references(QUERY_ID, STRATA_ID, BENCHMARK_ID),
}


def _declared_publication(registry_path, raw_registry_path, root, raw_entries):
    publication.require_clear(root, registry_path, 700)
    transaction = publication.Publication(
        root, 700, registry_path, raw_registry_path, OUTPUT_LOCATIONS
    )
    declarations = prospective_declarations(transaction.entries, raw_entries)
    approved = {key: entry["inputs"] for key, entry in declarations.items()}
    publication.check_declarations(
        transaction.entries, transaction.paths, approved, LEGACY_INPUTS
    )
    return transaction, approved


def verify_publication_baseline(registry_path, raw_registry_path, root, raw_entries):
    """Verify output declarations and publication readiness before benchmarking."""
    with _lock_artifact_registry(registry_path):
        _declared_publication(registry_path, raw_registry_path, root, raw_entries)


def publish_handoff(
    candidates,
    *,
    authorized,
    registry_path,
    raw_registry_path,
    root,
    input_entries,
    raw_entries,
    verify_sources,
    validate_bundle,
):
    """Publish the verified current Notebook 700 handoff."""
    if authorized is not True:
        return None
    if set(input_entries) != set(INPUT_ARTIFACT_IDS) or set(raw_entries) != set(
        RAW_ROLES
    ):
        raise ValueError("Publication requires the complete authenticated inputs")
    if set(candidates) != set(OUTPUT_IDS):
        raise ValueError("Expected the complete four-output Notebook 700 bundle")
    with _lock_artifact_registry(registry_path):
        transaction, declarations = _declared_publication(
            registry_path, raw_registry_path, root, raw_entries
        )

        def verify_inputs():
            if any(
                transaction.entries.get(key) != entry
                for key, entry in input_entries.items()
            ):
                raise ValueError(
                    "Input declarations changed during Notebook 700 execution"
                )
            require_identities(input_entries, root)
            verify_sources()

        verify_inputs()
        validate_bundle(candidates)
        with transaction.stage():
            identities, persisted = {}, {}
            for key, path in transaction.staged.items():
                persisted[key], identities[key] = _stage_candidate(
                    key, candidates[key], path, transaction.entries[key]
                )
                identities[key]["inputs"] = declarations[key]
            validate_bundle(persisted)
            transaction.commit(identities, verify_inputs)
    return identities


def empty_universe(root, records, rule):
    """Verify the three current-run empty 110 tables before issuing a receipt."""
    if (rule["pointer"] != ["pert_id"]
            or rule["evidence"] != LINCS_PREFIX + "primary_perturbagen_coverage"):
        raise ValueError("Invalid empty universe evidence")
    for name, fields in {
        "primary_perturbagen_coverage": {"n_signatures", "n_cell_lines", "n_lineages"},
        "primary_signature_handoff": {"sig_id", "gctx_signature_index", "cell_iname",
                                      "cell_lineage", "qc_pass", "context_category",
                                      "pert_time", "pert_time_unit", "pert_dose", "pert_dose_unit"},
        "primary_compound_annotation": {"inchi_key", "canonical_smiles", "moa", "target"},
    }.items():
        key = LINCS_PREFIX + name
        record = records[key]
        producer, relative = INPUT_LOCATIONS[key]
        if record["producer"] != {"type": "notebook", "path": producer} or record["path"] != relative:
            raise ValueError("Unexpected primary handoff producer or path")
        path = root / relative
        table = read_artifact(checked_bytes(path, record, key), path, record)
        if not table.empty or not fields.union({"pert_id"}).issubset(table.columns):
            raise ValueError("Missing schema or nonempty primary handoff")
    return []

