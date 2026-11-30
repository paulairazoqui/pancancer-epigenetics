"""Authentication and publication for the Phase 7 Notebook 700 handoff."""

from __future__ import annotations

import csv
import hashlib
import io
import json
import os
from decimal import ROUND_CEILING, ROUND_FLOOR, Decimal, localcontext
from fractions import Fraction
from pathlib import Path
from shutil import copyfile, copytree, rmtree

import numpy as np
import pandas as pd

from pancancer_epigenetics.analysis_parameters import load_consensus_programs
from pancancer_epigenetics.utils.artifact_registry import (
    _lock_artifact_registry,
    get_artifact,
    load_artifact_registry,
    refresh_notebook_artifacts,
    register_artifacts,
    resolve_artifact_path,
    validate_artifact_registry,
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
CONTRACT_PATH = "docs/contracts/phase7/PHASE7_ANALYSIS_CONTRACT.md"
AMENDMENT = "Prospective reconstruction amendment for Notebook 700"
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
OUTPUT_DIR = "data/processed/perturbational_hypotheses"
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


def _publication_recovery_paths(registry_path, root):
    paths = (
        root / OUTPUT_DIR / ".700-publication-recovery",
        registry_path.with_name(".700-publication-registry"),
    )
    if any(path.exists() for path in paths):
        raise RuntimeError("Notebook 700 publication recovery is required")
    return paths


def _authenticated_historical_outputs(registry, root):
    paths = registered_paths(registry, OUTPUT_LOCATIONS, root)
    entries = registry["artifacts"]
    if set(paths) != {
        key
        for key, entry in entries.items()
        if entry["producer"].get("path") == NOTEBOOK_PATH
    }:
        raise ValueError("Expected the complete four-output Notebook 700 bundle")
    historical = {key: entries[key] for key in paths}
    require_identities(historical, root)
    for key, path in paths.items():
        read_artifact(checked_bytes(path, historical[key], key), path, historical[key])
    return paths, historical


def verify_publication_baseline(registry_path, root):
    """Authenticate the prior bundle before constructing a replacement."""
    with _lock_artifact_registry(registry_path):
        _publication_recovery_paths(registry_path, root)
        _authenticated_historical_outputs(load_artifact_registry(registry_path), root)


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
    """Publish all four outputs, retaining recovery files after an interrupted write."""
    if not authorized:
        return None
    if set(input_entries) != set(INPUT_ARTIFACT_IDS) or set(raw_entries) != set(
        RAW_ROLES
    ):
        raise ValueError("Publication requires the complete authenticated inputs")
    with _lock_artifact_registry(registry_path):
        output_recovery, registry_recovery = _publication_recovery_paths(
            registry_path, root
        )
        registry = load_artifact_registry(registry_path)
        raw_registry = load_raw_data_registry(raw_registry_path)
        entries = registry["artifacts"]
        if set(candidates) != set(OUTPUT_IDS):
            raise ValueError("Expected the complete four-output Notebook 700 bundle")

        def verify_inputs():
            if any(entries.get(key) != entry for key, entry in input_entries.items()):
                raise ValueError(
                    "Input declarations changed during Notebook 700 execution"
                )
            require_identities(input_entries, root)
            verify_sources()

        verify_inputs()
        paths, historical = _authenticated_historical_outputs(registry, root)
        validate_bundle(candidates)
        declarations = prospective_declarations(historical, raw_entries)
        validate_artifact_registry(
            {**registry, "artifacts": {**entries, **declarations}},
            raw_registry=raw_registry,
        )

        output_recovery.mkdir()
        registry_staging_created = False
        keep_recovery = False
        replaced = []
        try:
            registry_recovery.mkdir()
            registry_staging_created = True
            staged_registry = registry_recovery / registry_path.name
            live_registry_bytes = registry_path.read_bytes()
            staged_registry.write_bytes(live_registry_bytes)
            previous = output_recovery / "previous"
            previous.mkdir()
            (previous / "registry.json").write_bytes(live_registry_bytes)
            archive = (
                output_recovery.parent
                / "700_publication_history"
                / hashlib.sha256(live_registry_bytes).hexdigest()
            )
            staged, identities, persisted, backups = {}, {}, {}, {}
            for key, path in paths.items():
                staged[key] = output_recovery / path.name
                backups[key] = previous / path.name
                copyfile(path, backups[key])
                checked_bytes(backups[key], historical[key], key)
                persisted[key], identities[key] = _stage_candidate(
                    key, candidates[key], staged[key], historical[key]
                )
            validate_bundle(persisted)
            for key, path in staged.items():
                checked_bytes(path, identities[key], key)
            (output_recovery / "candidate-identities.json").write_bytes(
                canonical_json(identities)
            )
            if archive.exists():
                if (archive / "registry.json").read_bytes() != live_registry_bytes:
                    raise ValueError(
                        "Historical publication archive differs from registry"
                    )
                for key, path in paths.items():
                    checked_bytes(archive / path.name, historical[key], key)

            try:
                for key, path in paths.items():
                    # Record the attempted replacement before the call so a signal
                    # between rename and Python's next instruction can be rolled back.
                    replaced.append(key)
                    staged[key].replace(path)
                require_identities(identities, root)
                count = refresh_notebook_artifacts(
                    NOTEBOOK_PATH,
                    {
                        paths[k]: tuple(v["shape"]) if v["shape"] is not None else None
                        for k, v in identities.items()
                    },
                    registry_path=staged_registry,
                    root=root,
                    require_unchanged=False,
                )
                final = {
                    key: {**entry, "inputs": declarations[key]["inputs"]}
                    for key, entry in identities.items()
                }
                register_artifacts(
                    final, registry_path=staged_registry, allow_declaration_change=True
                )
                if count != len(paths) or load_artifact_registry(staged_registry) != {
                    **registry,
                    "artifacts": {**entries, **final},
                }:
                    raise ValueError("Staged registry differs from the verified bundle")
                require_identities(final, root)
                verify_inputs()
                if registry_path.read_bytes() != live_registry_bytes:
                    raise ValueError("Live registry changed during publication")
                if not archive.exists():
                    archive_staging = output_recovery / "archive"
                    copytree(previous, archive_staging)
                    for key, path in paths.items():
                        checked_bytes(archive_staging / path.name, historical[key], key)
                    if (
                        archive_staging / "registry.json"
                    ).read_bytes() != live_registry_bytes:
                        raise ValueError("Staged historical registry snapshot differs")
                    archive.parent.mkdir(exist_ok=True)
                    archive_staging.rename(archive)
                staged_registry.replace(registry_path)
            except BaseException:
                try:
                    if registry_path.read_bytes() != live_registry_bytes:
                        raise RuntimeError("Registry commit state changed")
                    for key in reversed(replaced):
                        # Retain the original backup even if a later restore fails.
                        restore = backups[key].with_suffix(".restore")
                        copyfile(backups[key], restore)
                        restore.replace(paths[key])
                    require_identities(historical, root)
                except BaseException as error:
                    keep_recovery = True
                    raise RuntimeError(
                        f"Publication interrupted; recovery files are in {output_recovery}"
                    ) from error
                raise
        finally:
            if not keep_recovery:
                if registry_staging_created:
                    rmtree(registry_recovery)
                rmtree(output_recovery)
    return final
