"""Persisted Notebook 700 interface consumed by Notebook 701."""

import csv
import hashlib
import io
import itertools
import json
import os
import tempfile
from shutil import copyfile
from pathlib import Path

import numpy as np
import pandas as pd

from pancancer_epigenetics import phase7_execution as upstream
from pancancer_epigenetics import phase7_publication as publication
from pancancer_epigenetics.utils.artifact_registry import (
    _lock_artifact_registry,
    load_artifact_registry,
)
from pancancer_epigenetics.utils.file_checks import calculate_sha256
from pancancer_epigenetics.utils.raw_data_registry import (
    get_file_by_role,
    load_raw_data_registry,
    resolve_canonical_dir,
    validate_file_identity,
)

NOTEBOOK_PATH = upstream.NOTEBOOK_PATH.replace(
    "700_program_signature_construction", "701_connectivity_analysis"
)
LINCS_NAMES = (
    "raw_input_inventory",
    "primary_signature_handoff",
    "primary_perturbagen_coverage",
    "landmark_gene_handoff",
    "bing_gene_handoff",
)
LINCS_IDS = tuple(upstream.LINCS_PREFIX + name for name in LINCS_NAMES)
QUERY_COLUMNS = (
    "program_id gene_id gene_symbol feature_space gctx_gene_index frozen_weight "
    "source_cell_line_program phase4_orientation_multiplier "
    "phase3_robustness_category "
    "primary_bing_member landmark_sensitivity_member query_gene_order cmap_style_arm "
    "cmap_style_member"
).split()
STRATA_COLUMNS = (
    "gene_id gene_symbol feature_space gctx_gene_index perturbational_median "
    "perturbational_mad mad_decile stratum_id stratum_gene_order "
    "query_permutation_position primary_query_member"
).split()
LANDMARK_COLUMNS = (
    "consensus_program_id gene_symbol tumor_rna_axis cell_line_program "
    "orientation_multiplier consensus_weight gene_id feature_space gctx_gene_index "
    "in_lincs in_landmark in_bing"
).split()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_handoff_table(content, columns, nullable, dtype):
    header = next(csv.reader(io.StringIO(content.decode("utf-8-sig"))), [])
    require(header == columns, "Unexpected canonical Notebook 700 columns")
    frame = pd.read_csv(
        io.BytesIO(content),
        dtype=dtype,
        keep_default_na=False,
        na_values={nullable: [""]},
        float_precision="round_trip",
    )
    require(
        frame.index.equals(pd.RangeIndex(len(frame))),
        "Unexpected implicit Notebook 700 CSV index",
    )
    return frame


def verify_benchmark(spec, report, ids, counts):
    """Verify the report and reconstruct the two canonical persisted envelopes."""
    envelope = report["resource_envelope"]
    engineering = spec["engineering"]
    benchmark = spec["benchmark"]
    divisors = {
        "maximum_100_percent": 1,
        "reduced_50_percent": 2,
        "reduced_10_percent_ceiling": 10,
        "tail_1_percent": 100,
        "tail_0_1_percent": 1000,
        "tail_0_01_percent": 10000,
    }
    burden = counts.rename("signature_count").rename_axis("pert_id").reset_index()
    burden["perturbagen_id"] = np.arange(len(burden))
    programs = pd.DataFrame({"program_id": ids, "program_index": np.arange(len(ids))})
    workload = burden.merge(programs, how="cross").sort_values(
        ["signature_count", "pert_id", "program_index"],
        ascending=[False, True, True],
        kind="stable",
        ignore_index=True,
    )
    workload["computational_burden_rank"] = workload.index
    cases = {}
    for label, divisor in divisors.items():
        case = workload.head((len(workload) + divisor - 1) // divisor).assign(
            case_label=label, active_hypothesis_rank=lambda frame: frame.index
        )
        cases[label] = {
            "active_hypotheses": len(case),
            "active_perturbagens": int(case["pert_id"].nunique()),
            "distinct_signatures_scored": int(
                case.drop_duplicates("pert_id")["signature_count"].sum()
            ),
            "fingerprint": upstream.frame_fingerprint("benchmark-case", case),
        }
    require(
        report["benchmark_role"] == "outcome_blind_phase7_computational_calibration"
        and benchmark["outcome_blind"] is True
        and report["planned_cases"] == benchmark["cases"] == cases
        and all(engineering.get(key) == value for key, value in envelope.items())
        and envelope["resource_limits"] == upstream.BENCHMARK_RESOURCE_LIMITS
        and envelope["absolute"] == spec["contract"]["absolute"]
        and envelope["namespace"] == upstream.RNG_NAMESPACES["outcome_blind_benchmark"],
        "Benchmark workload or resource envelope disagrees with execution specification",
    )
    prospective = {
        "hardware_and_software": spec["software"],
        "resource_envelope": envelope,
        "memory_sample_interval_seconds": 0.05,
    }
    prospective_id = upstream.fingerprint("benchmark-resource-envelope", prospective)
    execution_envelope = {
        "execution_fingerprint": report["execution_fingerprint"],
        "prospective_resource_envelope_fingerprint": prospective_id,
        "hardware_and_software": spec["software"],
        "engineering": engineering,
        "benchmark_workloads": benchmark,
    }
    digest = lambda record: hashlib.sha256(
        upstream.canonical_json(record) + b"\n"
    ).hexdigest()
    require(
        prospective_id
        == engineering["prospective_resource_envelope_fingerprint"]
        == report["prospective_resource_envelope_fingerprint"]
        and report["prefrozen_envelope_sha256"] == digest(prospective)
        and report["execution_envelope_sha256"] == digest(execution_envelope),
        "Persisted benchmark envelopes do not match their declared identities",
    )
    reduced = "reduced_10_percent_ceiling"
    full = "maximum_100_percent"
    singles = {full, "reduced_50_percent", reduced}
    tails = set(benchmark["cases"]) - singles
    batch = report["batched_null_scoring"]
    case = envelope["batched_case"]
    batch_plan = benchmark["cases"][case]
    restart = report["checkpoint_restart"]
    require(
        batch["case"] == case
        and batch["replicates"] == envelope["null_batch_size"]
        and batch["validated_replicate_ids"]
        == benchmark["batched_replicate_ids"]
        == list(range(batch["replicates"]))
        and batch["active_hypotheses_per_replicate"] == batch_plan["active_hypotheses"]
        and batch["signatures_scored_per_replicate"]
        == batch_plan["distinct_signatures_scored"]
        and restart["validated"] is True
        and restart["replicate_boundary"] == envelope["checkpoint_interval_replicates"]
        and restart["identity"]
        == upstream.fingerprint(
            "benchmark-checkpoint", [report["execution_fingerprint"], reduced]
        )
        and report["sequential_reference_validation"]
        == "passed_exact_stopping_and_terminal_boundary",
        "Benchmark batch, restart, or sequential validation is incomplete",
    )
    sparse = report["sparse_tail"]
    terminal = report["sparse_terminal_only"]
    require(
        set(report["measured_cases"]) == singles
        and all(
            len(rows) == len(tails) and {r["case_label"] for r in rows} == tails
            for rows in (sparse, terminal)
        ),
        "Missing measured benchmark workloads",
    )
    family_size = len(spec["primary_family"]["ordered_keys"])
    resources = report["current_run_resources"]
    total = resources["elapsed_seconds"]
    workloads = resources["workloads"]
    for key, label, measured in [
        *((key, key, row) for key, row in report["measured_cases"].items()),
        (full, "scalar_full_reference", report["scalar_full_reference"]),
        *(
            (row["case_label"], f"{mode}/{row['case_label']}", row)
            for mode, rows in (("active_sparse", sparse), ("terminal_only", terminal))
            for row in rows
        ),
    ]:
        planned = benchmark["cases"][key]
        counts = measured["hypothesis_counts"]
        require(
            set(counts) == {"EVALUABLE", "NOT_EVALUABLE", "INACTIVE"}
            and all(type(n) is int and n >= 0 for n in counts.values())
            and sum(counts.values()) == family_size
            and counts["INACTIVE"] == family_size - planned["active_hypotheses"]
            and measured["active_hypotheses"] == planned["active_hypotheses"]
            and measured["signatures_scored"] == planned["distinct_signatures_scored"],
            f"Measured benchmark case differs from plan: {key}",
        )
        require(
            label in workloads
            and upstream.valid_elapsed_seconds(measured["elapsed_seconds"])
            and measured["elapsed_seconds"] == workloads[label]["elapsed_seconds"],
            f"Invalid benchmark timing evidence: {label}",
        )
    require(
        upstream.valid_elapsed_seconds(total),
        "Invalid benchmark resource evidence: elapsed_seconds",
    )
    limits = envelope["resource_limits"]
    for actual, limit in (
        ("peak_sampled_working_set_bytes", limits["maximum_ram_gib"] * 1024**3),
        (
            "peak_run_temporary_storage_bytes",
            limits["maximum_temporary_storage_gib"] * 1024**3,
        ),
    ):
        require(
            0 < resources[actual] <= limit,
            f"Invalid benchmark resource evidence: {actual}",
        )
    expected = (
        singles
        | {
            "bing_matrix_preparation",
            "exact_mad_preparation",
            "run_envelope",
            "frozen_hierarchy",
            "hierarchy_reduction_plans",
            "synthetic_hierarchy_reference",
            "coupled_permutation_reference",
            "smoke_and_raw_probe",
            "benchmark_hierarchy_maps",
            "scalar_full_reference",
            "signature_membership",
            "active_plans",
            "checkpoint_restart",
            "tail_plans",
            "batched_null_scoring",
            "scalar_batch_reference",
            "batch_reference_validation",
            "sequential_reference",
        }
        | {
            f"{mode}/{key}"
            for mode in ("active_sparse", "terminal_only")
            for key in tails
        }
    )
    # Sparse cases are timed under their scoring modes.
    workload_labels = set(workloads)
    require(
        workload_labels == set(report["process_io_by_workload"])
        and workload_labels == expected
        and all(
            record["process_io_counter_deltas"]
            == report["process_io_by_workload"][label]
            and upstream.valid_elapsed_seconds(record["elapsed_seconds"])
            and record["elapsed_seconds"] <= total
            and 0
            < record["peak_working_set_bytes"]
            <= resources["peak_sampled_working_set_bytes"]
            and 0
            <= record["temporary_storage_bytes"]
            <= resources["peak_run_temporary_storage_bytes"]
            for label, record in workloads.items()
        ),
        "Incomplete benchmark workload evidence",
    )
    batched = batch["elapsed_seconds"]
    scalar = batch["scalar_equivalent_elapsed_seconds"]
    require(
        upstream.valid_elapsed_seconds(batched)
        and upstream.valid_elapsed_seconds(scalar)
        and 0 < batched == workloads["batched_null_scoring"]["elapsed_seconds"]
        and 0 < scalar == workloads["scalar_batch_reference"]["elapsed_seconds"]
        and batch["seconds_per_replicate"] == batched / batch["replicates"]
        and batch["scalar_seconds_per_replicate"] == scalar / batch["replicates"]
        and upstream.valid_elapsed_seconds(batch["end_to_end_speedup"])
        and batch["end_to_end_speedup"] == scalar / batched,
        "Invalid matched benchmark timing evidence",
    )
    require(
        all(
            upstream.valid_elapsed_seconds(seconds)
            and seconds <= workloads[label]["elapsed_seconds"]
            for label, seconds in (
                ("checkpoint_restart", restart["write_seconds"]),
                ("checkpoint_restart", restart["read_seconds"]),
                ("smoke_and_raw_probe", report["gctx_block_read_probe"]["elapsed_seconds"]),
            )
        ),
        "Invalid benchmark checkpoint or raw probe timing evidence",
    )


def verify_representation(query, strata, landmark, bing, spec):
    programs = spec["programs"]
    ids = [program["program_id"] for program in programs]
    require(ids and len(ids) == len(set(ids)), "Invalid ordered program identifiers")
    order = {key: index for index, key in enumerate(ids)}
    by_catalog = lambda frame, key: (
        frame.assign(_order=frame[key].map(order))
        .sort_values(["_order", "gene_id"], kind="stable", ignore_index=True)
        .drop(columns="_order")
    )
    require(
        query.equals(by_catalog(query, "program_id")),
        "Query order differs from catalog",
    )
    require(
        strata.equals(
            strata.sort_values(
                ["stratum_id", "perturbational_mad", "gene_id"],
                kind="stable",
                ignore_index=True,
            )
        ),
        "Noncanonical stratum manifest order",
    )
    queries = spec["queries"]
    null = spec["null_stratification"]
    for frame, columns in (
        (query, ("gene_id", "gctx_gene_index", "query_gene_order")),
        (
            strata,
            (
                "gene_id",
                "gctx_gene_index",
                "mad_decile",
                "stratum_id",
                "stratum_gene_order",
            ),
        ),
    ):
        require(
            all(
                pd.api.types.is_integer_dtype(frame[col]) and frame[col].ge(0).all()
                for col in columns
            ),
            "Invalid gene index or order fields",
        )
    support = strata.loc[
        strata["primary_query_member"],
        [
            "gene_id",
            "gctx_gene_index",
            "feature_space",
            "mad_decile",
            "stratum_id",
            "query_permutation_position",
        ],
    ].sort_values(["stratum_id", "query_permutation_position"], kind="stable")
    stratum_keys = strata[
        ["stratum_id", "feature_space", "mad_decile"]
    ].drop_duplicates()
    require(
        strata["gene_id"].is_unique
        and strata["gctx_gene_index"].is_unique
        and strata["primary_query_member"].equals(
            strata["query_permutation_position"].notna()
        )
        and strata["feature_space"].isin(["landmark", "best inferred"]).all()
        and strata["mad_decile"].between(1, 10).all()
        and np.isfinite(strata[["perturbational_mad", "perturbational_median"]])
        .all()
        .all()
        and strata["perturbational_mad"].ge(0).all()
        and stratum_keys["stratum_id"].is_unique
        and not stratum_keys.duplicated(["feature_space", "mad_decile"]).any()
        and support["query_permutation_position"].tolist()
        == support.groupby("stratum_id", sort=False).cumcount().tolist()
        and upstream.frame_records(support) == queries["exact_common_bing_support"]
        and upstream.frame_records(stratum_keys) == null["stratum_keys"],
        "Invalid common BING support or stratum coordinates",
    )
    require(
        strata["stratum_gene_order"].tolist()
        == strata.groupby("stratum_id", sort=False).cumcount().tolist()
        and stratum_keys[["feature_space", "mad_decile"]].values.tolist()
        == sorted(stratum_keys[["feature_space", "mad_decile"]].values.tolist())
        and stratum_keys["stratum_id"].tolist() == list(range(len(stratum_keys)))
        and support["gene_id"].tolist()
        == support.sort_values(["stratum_id", "gene_id"], kind="stable")[
            "gene_id"
        ].tolist(),
        "Invalid manifest stratum or within-stratum ordering",
    )
    for _, space in strata.groupby("feature_space"):
        size, remainder = divmod(len(space), 10)
        ordered = space.sort_values(["perturbational_mad", "gene_id"], kind="stable")
        require(
            np.array_equal(
                ordered["mad_decile"],
                np.repeat(
                    np.arange(1, 11), [size + (i < remainder) for i in range(10)]
                ),
            ),
            "Persisted MAD deciles disagree with the frozen allocation",
        )
    require(
        list(query[["program_id", "gene_id"]].itertuples(index=False, name=None))
        == list(itertools.product(ids, sorted(support["gene_id"])))
        and query["primary_bing_member"].eq(True).all()
        and query["landmark_sensitivity_member"].equals(
            query["feature_space"].eq("landmark")
        )
        and query["query_gene_order"].tolist()
        == query.groupby("program_id", sort=False).cumcount().tolist(),
        "Query keys or membership differ from the common BING support",
    )
    fields = ["gene_id", "gene_symbol", "feature_space", "gctx_gene_index"]
    expected = query.merge(strata[fields], on=fields, validate="many_to_one")
    require(len(expected) == len(query), "Query genes do not map to manifest")
    canonical_bing = by_catalog(bing, "consensus_program_id")
    comparisons = {
        "consensus_program_id": "program_id",
        "consensus_weight": "frozen_weight",
        **{column: column for column in fields},
    }
    require(
        all(
            canonical_bing[left].tolist() == query[right].tolist()
            for left, right in comparisons.items()
        ),
        "Authenticated Notebook 110 BING representation disagrees with the query",
    )
    require(
        queries["landmark_fingerprint_columns"] == LANDMARK_COLUMNS,
        "Unexpected canonical landmark fingerprint columns",
    )
    landmark = by_catalog(landmark[LANDMARK_COLUMNS], "consensus_program_id")
    require(
        queries["landmark_handoff"] == upstream.LINCS_PREFIX + "landmark_gene_handoff"
        and queries["bing_query_fingerprint"]
        == upstream.frame_fingerprint("query", query)
        and null["manifest_fingerprint"] == upstream.frame_fingerprint("strata", strata)
        and queries["landmark_fingerprint"]
        == upstream.frame_fingerprint("landmark", landmark),
        "Query, stratum, or landmark semantic fingerprint disagrees",
    )
    query_landmarks = query.loc[query["landmark_sensitivity_member"]]
    require(
        all(
            landmark[left].tolist() == query_landmarks[right].tolist()
            for left, right in comparisons.items()
        )
        and landmark[["in_lincs", "in_landmark", "in_bing"]].eq(True).all().all(),
        "Landmark representation is incompatible with the authoritative BING query",
    )
    arms = queries["signed_sensitivity"]
    require(
        arms == {"positive": 150, "negative": 150, "ties": "gene_id ascending"},
        "Unsupported CMap arm policy",
    )
    for program in programs:
        key = program["program_id"]
        rows = query.loc[query["program_id"].eq(key)]
        landmarks = landmark.loc[landmark["consensus_program_id"].eq(key)]
        for block, weight, norm in (
            (rows, "frozen_weight", "bing_norm"),
            (landmarks, "consensus_weight", "landmark_norm"),
        ):
            calculated = np.linalg.norm(block[weight].to_numpy(dtype=np.float64))
            require(
                np.isfinite(calculated)
                and calculated > 0
                and np.isclose(calculated, program[norm], rtol=1e-10, atol=1e-12),
                f"Invalid {norm} for {key}",
            )
        evidence = program["robustness_evidence"]
        phase4 = program["phase4_orientation_multiplier"]
        require(
            phase4 in (-1, 1)
            and evidence["program_id"] == program["source_cell_line_program"]
            and evidence["robustness_category"] == program["phase3_robustness_category"]
            and landmarks["tumor_rna_axis"].eq(program["tumor_rna_axis"]).all()
            and landmarks["cell_line_program"]
            .eq(program["source_cell_line_program"])
            .all()
            and landmarks["orientation_multiplier"].eq(phase4).all()
            and all(
                rows[field].eq(program[field]).all()
                for field in (
                    "source_cell_line_program",
                    "phase4_orientation_multiplier",
                    "phase3_robustness_category",
                )
            ),
            f"Inconsistent program evidence: {key}",
        )
        for arm, sign, size in (
            ("up", 1, arms["positive"]),
            ("down", -1, arms["negative"]),
        ):
            candidates = rows.loc[rows["frozen_weight"] * sign > 0].sort_values(
                ["frozen_weight", "gene_id"], ascending=[sign < 0, True]
            )
            require(
                len(candidates) >= size
                and set(candidates.head(size)["gene_id"])
                == set(
                    rows.loc[rows["cmap_style_arm"].eq(arm).fillna(False), "gene_id"]
                ),
                f"Invalid CMap membership for {key}/{arm}",
            )
    require(
        query["cmap_style_arm"].dropna().isin(["up", "down"]).all()
        and query["cmap_style_member"].equals(query["cmap_style_arm"].notna()),
        "Invalid CMap arm labels",
    )
    return ids, support, landmark


def load_handoff(root, registry_path, raw_registry_path):
    root = Path(root).resolve()
    publication.require_clear(root, registry_path, 700)
    registry = load_artifact_registry(registry_path)
    locations = {
        **upstream.OUTPUT_LOCATIONS,
        **{key: upstream.INPUT_LOCATIONS[key] for key in LINCS_IDS},
    }
    paths = upstream.registered_paths(registry, locations, root)
    entries = {key: registry["artifacts"][key] for key in paths}
    data = {}
    for key in (
        upstream.METADATA_ID,
        upstream.BENCHMARK_ID,
        *upstream.OUTPUT_IDS[:2],
        *LINCS_IDS,
    ):
        path, entry = paths[key], entries[key]
        content = upstream.checked_bytes(path, entry, key)
        if key == upstream.QUERY_ID:
            value = read_handoff_table(
                content,
                QUERY_COLUMNS,
                "cmap_style_arm",
                {
                    **dict.fromkeys(
                        (
                            "program_id",
                            "gene_symbol",
                            "feature_space",
                            "source_cell_line_program",
                            "phase3_robustness_category",
                        ),
                        str,
                    ),
                    "cmap_style_arm": "string",
                    "frozen_weight": "float64",
                },
            )
        elif key == upstream.STRATA_ID:
            value = read_handoff_table(
                content,
                STRATA_COLUMNS,
                "query_permutation_position",
                {
                    "query_permutation_position": "Int64",
                    "gene_symbol": str,
                    "feature_space": str,
                    "perturbational_mad": "float64",
                    "perturbational_median": "float64",
                },
            )
        else:
            value = upstream.read_artifact(content, path, entry)
        if isinstance(value, pd.DataFrame):
            require(
                list(value.shape) == entry["shape"],
                f"Declared dimensions differ: {key}",
            )
        data[key] = value
        if key in (upstream.METADATA_ID, upstream.BENCHMARK_ID):
            require(
                value.get("schema_version") == 2,
                "Notebook 701 requires Notebook 700 schema v2",
            )
    metadata, report = data[upstream.METADATA_ID], data[upstream.BENCHMARK_ID]
    spec = metadata["execution_specification"]
    identity = upstream.fingerprint("execution-specification", spec)
    require(
        metadata["notebook"] == upstream.NOTEBOOK_PATH
        and metadata["execution_fingerprint_algorithm"]
        == "phase7.700/execution-specification/v1"
        and identity
        == metadata["execution_fingerprint"]
        == report["execution_fingerprint"]
        and metadata["benchmark_report_fingerprint"]
        == upstream.fingerprint("benchmark-report", report)
        and metadata["benchmark_status"] == report["status"] == "completed"
        and all(
            doc["observed_program_perturbagen_connectivity_inspected"] is False
            for doc in (metadata, report)
        ),
        "Missing completed outcome-blind benchmark for this execution specification",
    )
    contract = spec["contract"]
    require(
        contract
        == {
            "absolute": upstream.absolute_identity(root),
            "path": upstream.CONTRACT_PATH,
            "sha256": calculate_sha256(root / upstream.CONTRACT_PATH),
            "prospective_amendment": upstream.AMENDMENT,
        },
        "Notebook 700 specification uses a different Phase 7 contract",
    )
    linked = spec["upstream_artifacts"]
    require(
        set(linked) == set(upstream.INPUT_ARTIFACT_IDS)
        and all(
            registry["artifacts"].get(key) == entry for key, entry in linked.items()
        ),
        "Registered upstream identities differ from Notebook 700",
    )
    upstream.require_identities(linked, root)
    producer = spec["executables"]
    producer_code = json.loads((root / upstream.NOTEBOOK_PATH).read_bytes())
    require(
        producer["notebook_source_sha256"]
        == upstream.fingerprint(
            "notebook-source",
            [
                [cell["cell_type"], "".join(cell["source"])]
                for cell in producer_code["cells"]
            ],
        )
        and set(producer["project_sources"])
        == {
            "src/pancancer_epigenetics/phase7_execution.py",
            "src/pancancer_epigenetics/phase7_publication.py",
            "src/pancancer_epigenetics/analysis_parameters.py",
            "src/pancancer_epigenetics/utils/artifact_registry.py",
            "src/pancancer_epigenetics/utils/raw_data_registry.py",
        }
        and all(
            calculate_sha256(root / name) == digest
            for name, digest in producer["project_sources"].items()
        ),
        "Notebook 700 producer implementation differs from the benchmarked specification",
    )
    ids, support, landmark = verify_representation(
        data[upstream.QUERY_ID],
        data[upstream.STRATA_ID],
        data[LINCS_IDS[3]],
        data[LINCS_IDS[4]],
        spec,
    )
    signatures, coverage = data[LINCS_IDS[1]], data[LINCS_IDS[2]]
    family = spec["primary_family"]
    perturbagens = family["perturbagen_ids"]
    keys = [list(pair) for pair in itertools.product(ids, perturbagens)]
    counts = signatures.groupby("pert_id")["sig_id"].size()
    require(
        perturbagens
        and perturbagens == sorted(set(perturbagens))
        and sorted(counts.index) == perturbagens
        and sorted(coverage["pert_id"]) == perturbagens
        and counts.eq(coverage.set_index("pert_id")["n_signatures"]).all()
        and signatures["sig_id"].is_unique
        and signatures["gctx_signature_index"].is_unique
        and pd.api.types.is_integer_dtype(signatures["gctx_signature_index"])
        and signatures["gctx_signature_index"].ge(0).all()
        and keys == family["ordered_keys"]
        and family["order"] == "program-major catalog order, then pert_id ascending"
        and family["fingerprint"] == upstream.fingerprint("primary-family", keys),
        "Incompatible primary perturbagen universe or ordered family",
    )
    mc = spec["sequential_monte_carlo"]
    require(
        spec["multiplicity"] == upstream.by_rank1_budget(len(keys))
        and mc
        == {
            "exceedance_target_h": upstream.SEQUENTIAL_EXCEEDANCE_TARGET,
            "final_bmax": spec["multiplicity"]["final_bmax"],
            "extremeness": "abs(null_score) >= abs(observed_score)",
            "twentieth_exceedance_at_L": "h / L, including L == Bmax",
            "terminal_with_fewer_than_h_exceedances": "(g + 1) / (Bmax + 1)",
            "multiplicity_input_for_not_evaluable": 1,
        }
        and spec["rng"]
        == {
            "bit_generator": "numpy.random.PCG64DXSM",
            "permutation": "numpy.random.Generator.permutation",
            "entropy": upstream.RNG_ENTROPY,
            "namespaces": upstream.RNG_NAMESPACES,
            "spawn_key": ["namespace", "zero-based replicate_id", "stratum_id"],
            "identity_and_repeats_permitted": True,
        },
        "Unsupported Monte Carlo, RNG or multiplicity specification",
    )
    engineering = spec["engineering"]
    require(
        engineering["matrix_dtype"] == "float32"
        and engineering["score_and_reduction_dtype"] == "float64"
        and engineering["checkpoint_array_order"] == ["perturbagen", "program"]
        and engineering["atol"] == 1e-12
        and engineering["rtol"] == 1e-10
        and all(
            type(engineering[key]) is int and engineering[key] > 0
            for key in (
                "null_batch_size",
                "signature_block_size",
                "raw_read_block_rows",
                "checkpoint_interval_replicates",
            )
        ),
        "Unsupported numeric or engineering policy",
    )
    verify_benchmark(spec, report, ids, counts.reindex(perturbagens))
    raw_registry = load_raw_data_registry(raw_registry_path)
    raw_paths, raw_entries, geneinfo, stamp = upstream.authenticate_raw_sources(
        raw_registry, data[LINCS_IDS[0]], root
    )
    require(
        raw_entries == spec["raw_sources"], "Consumed LINCS raw identities disagree"
    )
    approved = upstream.prospective_declarations(entries, raw_entries)
    require(
        all(
            sorted(map(upstream.canonical_json, entries[key]["inputs"]))
            == sorted(map(upstream.canonical_json, approved[key]["inputs"]))
            for key in upstream.OUTPUT_IDS
        ),
        "Notebook 700 output dependency declarations differ from the execution handoff",
    )
    dataset = raw_registry["msigdb"]
    filename, entry = get_file_by_role(dataset, "hallmark_gene_set_annotation")
    validate_file_identity(entry, required=True)
    relative = f"{dataset['canonical_dir']}/{filename}"
    path = resolve_canonical_dir(dataset, root=root) / filename
    require(
        dataset["release"] == "v2026.1.Hs"
        and filename == "h.all.v2026.1.Hs.symbols.gmt"
        and path.resolve() == root / relative,
        "Unexpected Hallmark diagnostic resource",
    )
    hallmark = upstream.checked_bytes(path, entry, "Hallmark GMT").decode("utf-8")
    raw_entries["hallmark"] = {
        "path": relative,
        "size_bytes": entry["size_bytes"],
        "sha256": entry["sha256"],
        "registry_ref": f"/msigdb/files/{filename}",
    }
    publication.require_clear(root, registry_path, 700)
    return (
        data,
        entries,
        spec,
        ids,
        support,
        landmark,
        raw_paths,
        raw_entries,
        geneinfo,
        stamp,
        hallmark,
    )


def identity(domain, value):
    return hashlib.sha256(
        upstream.canonical_json([f"phase7.701/{domain}/v1", value])
    ).hexdigest()


def array_identity(array):
    array = np.ascontiguousarray(array)
    return {
        "dtype": array.dtype.str,
        "shape": list(array.shape),
        "sha256": hashlib.sha256(memoryview(array).cast("B")).hexdigest(),
    }


def atomic_write(path, writer, verify):
    """Validate a temporary sibling before replacement; retain any prior commit."""
    fd, temporary = tempfile.mkstemp(prefix=f".{path.name}.", dir=path.parent)
    staged = Path(temporary)
    try:
        with os.fdopen(fd, "wb") as handle:
            writer(handle)
            handle.flush()
            os.fsync(handle.fileno())
        verify(staged)
        staged.replace(path)
    finally:
        staged.unlink(missing_ok=True)


def cache_record(path, cache_identity, shape, dtype):
    matrix = np.load(path, mmap_mode="r", allow_pickle=False)
    require(
        matrix.shape == shape and matrix.dtype == np.dtype(dtype),
        "BING cache shape or dtype differs",
    )
    del matrix
    return {
        "status": "complete",
        "identity": cache_identity,
        "shape": list(shape),
        "dtype": dtype,
        "size_bytes": path.stat().st_size,
        "sha256": calculate_sha256(path, chunk_size=2**23),
    }


def verify_cache(path, cache_identity, shape, dtype):
    marker = path.with_suffix(".json")
    require(path.is_file() and marker.is_file(), "Incomplete BING cache")
    require(
        json.loads(marker.read_bytes())
        == cache_record(path, cache_identity, shape, dtype),
        "BING cache content or implementation identity differs",
    )
    return np.load(path, mmap_mode="r", allow_pickle=False)


def write_state(path, checkpoint_id, boundary, arrays):
    record = {
        "identity": checkpoint_id,
        "statistic": upstream.ABSOLUTE_SPEC,
        "boundary": boundary,
        "arrays": {key: array_identity(value) for key, value in arrays.items()},
    }
    def verify_staged(staged):
        read_state(staged, checkpoint_id, set(arrays))
        if path.name in ("primary.npz","competitive.npz"):
            from .fresh_lifecycle import checkpoint
            checkpoint(path,checkpoint_id,boundary,staged)

    atomic_write(
        path,
        lambda handle: np.savez(
            handle,
            record=np.frombuffer(upstream.canonical_json(record), dtype=np.uint8),
            **arrays,
        ),
        verify_staged,
    )
    if path.name in ("primary.npz","competitive.npz"):
        from .fresh_lifecycle import checkpoint
        checkpoint(path, checkpoint_id, boundary)


def read_state(path, checkpoint_id, keys):
    with np.load(path, allow_pickle=False) as checkpoint:
        require(
            set(checkpoint.files) == {"record", *keys}
            and checkpoint["record"].dtype == np.uint8
            and checkpoint["record"].ndim == 1,
            "Invalid checkpoint schema",
        )
        record = json.loads(checkpoint["record"].tobytes())
        require(
            record.get("statistic") == upstream.ABSOLUTE_SPEC
            and record["identity"] == checkpoint_id and type(record["boundary"]) is int,
            "Incompatible checkpoint identity or boundary",
        )
        arrays = {key: checkpoint[key] for key in keys}
        require(
            record["arrays"]
            == {key: array_identity(value) for key, value in arrays.items()},
            "Corrupted checkpoint arrays",
        )
    return record["boundary"], arrays


def validate_primary_state(boundary, arrays, eligible, h, bmax):
    g, length, active, stop = (arrays[key] for key in ("g", "L", "active", "stop"))
    require(
        0 <= boundary <= bmax
        and all(value.shape == eligible.shape for value in arrays.values())
        and (g.dtype, length.dtype, active.dtype, stop.dtype)
        == (np.int32, np.int32, np.bool_, np.int8)
        and np.all((g >= 0) & (g <= length) & (length <= boundary))
        and np.all(np.isin(stop, [0, 1, 2])),
        "Malformed primary checkpoint arrays",
    )
    hit, capped = stop == 1, stop == 2
    require(
        np.array_equal(active | hit | capped, eligible)
        and not np.any(active & (stop != 0))
        and np.all(g[~eligible] == 0)
        and np.all(length[~eligible] == 0)
        and np.all(length[active] == boundary)
        and np.all(g[active] < h)
        and (boundary < bmax or not active.any())
        and np.all(g[hit] == h)
        and np.all(length[capped] == bmax)
        and np.all(g[capped] < h)
        and boundary == length.max(initial=0),
        "Primary checkpoint state disagrees with the committed replicate",
    )


BY_DECISION_CERTIFIED_V1 = "BY_DECISION_CERTIFIED_V1"
REFERENCE_FULL_SAMPLING = "REFERENCE_FULL_SAMPLING"
# Prospective owner decision, 2026-12-16. See DECISION_AMENDMENT.
PRIMARY_POLICY = BY_DECISION_CERTIFIED_V1
COMPETITIVE_DRAWS = 10_000
DECISION_AMENDMENT = "docs/contracts/phase7/NOTEBOOK_701_BY_DECISION_CERTIFIED_V1.md"
BY_Q = float(upstream.PRIMARY_BY_Q)
ADJUSTED_VALUES = "conservative upper endpoints, _lower gives lower bounds"


def decision_policy(root):
    require(
        PRIMARY_POLICY in (REFERENCE_FULL_SAMPLING, BY_DECISION_CERTIFIED_V1),
        "Unknown decision policy",
    )
    return {
        "name": PRIMARY_POLICY,
        "amendment": DECISION_AMENDMENT,
        "sha256": calculate_sha256(root / DECISION_AMENDMENT),
        "q": BY_Q,
    }


def adjust_bh(p_values):
    """Preserve the reference notebook's float64 operation order."""
    p = np.asarray(p_values, dtype=np.float64)
    if p.ndim != 1 or not len(p) or not ((p >= 0) & (p <= 1)).all():
        raise ValueError("Expected a complete nonempty multiplicity family")
    order = np.argsort(p, kind="mergesort")
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1, dtype=np.float64)
    adjusted = np.empty_like(p)
    adjusted[order] = np.minimum(np.minimum.accumulate(ranked[::-1])[::-1], 1.0)
    return adjusted


def adjust_by(p_values):
    harmonic = np.sum(1.0 / np.arange(1, len(p_values) + 1, dtype=np.float64))
    return np.minimum(adjust_bh(p_values) * harmonic, 1.0)


def terminal_bounds(g, length, stop, active, h, bmax):
    """Return full multiplicity vectors in authenticated program-major order."""
    g, length, stop, active = (x.T.ravel() for x in (g, length, stop, active))
    lower = np.ones(g.size)
    hit = stop == 1
    lower[hit] = h / length[hit].astype(float)
    pending = active | (stop == 2)
    lower[pending] = (g[pending] + 1.0) / (bmax + 1.0)
    upper = lower.copy()
    upper[active] = np.minimum(1.0, h / (length[active] + 1.0))
    require(np.all((0 < lower) & (lower <= upper) & (upper <= 1)), "Invalid bounds")
    return lower, upper


def primary_certificate(
    boundary, arrays, eligible, h, bmax, *, policy=BY_DECISION_CERTIFIED_V1
):
    """Evaluate a validated native prefix without sampling or changing its state."""
    validate_primary_state(boundary, arrays, eligible, h, bmax)
    require(
        policy in (REFERENCE_FULL_SAMPLING, BY_DECISION_CERTIFIED_V1),
        "Unknown decision policy",
    )
    active = arrays["active"].T.ravel()
    lower, upper = terminal_bounds(
        arrays["g"], arrays["L"], arrays["stop"], arrays["active"], h, bmax
    )
    possible = adjust_by(lower) <= BY_Q
    guaranteed = adjust_by(upper) <= BY_Q
    nominal_agreement = np.array_equal(possible, guaranteed)
    complete = nominal_agreement
    # Guard against an active endpoint rounding onto a step-up boundary.
    # Never widen a completed value or relax the inclusive reference cutoff.
    if complete and active.any():
        lower[active] = np.nextafter(lower[active], 0.0)
        upper[active] = np.nextafter(upper[active], 1.0)
        complete = np.array_equal(adjust_by(lower) <= BY_Q, adjust_by(upper) <= BY_Q)
    return {
        "policy": policy,
        "sampling_complete": not active.any(),
        "nominal_masks_agree": nominal_agreement,
        "boundary": int(boundary),
        "outward_guard": bool(complete) if nominal_agreement and active.any() else None,
        "decision_complete": complete,
        "unfinished": int(active.sum()),
        "guaranteed": int(guaranteed.sum()),
        "possible": int(possible.sum()),
        "unresolved": int(np.count_nonzero(guaranteed != possible)),
        "guaranteed_mask": array_identity(guaranteed),
        "possible_mask": array_identity(possible),
    }


def descriptive_sign(values):
    scores = np.asarray(values, dtype=np.float64)
    return np.select(
        [scores < 0, scores > 0, scores == 0],
        ["NEGATIVE", "POSITIVE", "ZERO"], default="UNAVAILABLE",
    )


def absolute_hits(reference, observed):
    return np.abs(reference) >= np.abs(observed)


def run_primary(
    score_batch,
    observed,
    eligible,
    *,
    h,
    bmax,
    batch_size,
    interval,
    path,
    checkpoint_id,
    interrupt_after=None,
    decision_policy=None,
):
    require(
        decision_policy in (None, REFERENCE_FULL_SAMPLING, BY_DECISION_CERTIFIED_V1),
        "Unknown decision policy",
    )

    require(observed.shape == eligible.shape and np.isfinite(observed[eligible]).all(),
            "Invalid observed scores on eligible family")

    def certified(resume=False):
        return (
            decision_policy == BY_DECISION_CERTIFIED_V1
            and (resume or boundary % interval == 0 or not arrays["active"].any())
            and primary_certificate(boundary, arrays, eligible, h, bmax)[
                "decision_complete"
            ]
        )

    keys = {"g", "L", "active", "stop"}
    resumed = path.exists()
    if resumed:
        boundary, arrays = read_state(path, checkpoint_id, keys)
    else:
        boundary = 0
        arrays = {
            "g": np.zeros(eligible.shape, dtype=np.int32),
            "L": np.zeros(eligible.shape, dtype=np.int32),
            "active": eligible.copy(),
            "stop": np.zeros(eligible.shape, dtype=np.int8),
        }
    validate_primary_state(boundary, arrays, eligible, h, bmax)
    g, length, active, stop = (arrays[key] for key in ("g", "L", "active", "stop"))
    zero = eligible & (observed == 0)
    require(np.array_equal(g[zero], length[zero]), "Incompatible zero-score counters")
    if resumed and certified(resume=True):
        return boundary, arrays
    end = bmax if interrupt_after is None else min(bmax, interrupt_after)
    while active.any() and boundary < end:
        checkpoint_boundary = (boundary // interval + 1) * interval
        batch_end = min(end, boundary + batch_size, checkpoint_boundary)
        scores = score_batch(range(boundary, batch_end), active.copy())
        require(
            scores.shape == (batch_end - boundary, *eligible.shape),
            "Invalid primary null score shape",
        )
        for index, null in enumerate(scores, start=boundary + 1):
            require(
                np.isfinite(null[active]).all(),
                "Primary null lost an active hypothesis",
            )
            g[active] += absolute_hits(null[active], observed[active]).astype(np.int32)
            length[active] = index
            hit = active & (g == h)
            stop[hit] = 1
            active[hit] = False
            if index == bmax:
                stop[active] = 2
                active[:] = False
            boundary = index
            if not active.any():
                break
        if boundary in (bmax, end, checkpoint_boundary) or not active.any():
            validate_primary_state(boundary, arrays, eligible, h, bmax)
            write_state(path, checkpoint_id, boundary, arrays)
            if certified():
                break
    return boundary, arrays


def validate_competitive_state(boundary, arrays, supported, draws):
    g = arrays["g"]
    require(
        0 <= boundary <= draws
        and g.shape == supported.shape
        and g.dtype == np.int32
        and np.all((g >= 0) & (g <= boundary))
        and np.all(g[~supported] == 0),
        "Invalid competitive checkpoint boundary or counts",
    )


def competitive_matching_blocks(strata, support):
    """Join deficient contiguous same-space blocks in ascending stratum order."""
    background = set(strata["gene_id"]) - set(support["gene_id"])
    blocks = {int(key): group for key, group in strata.groupby("stratum_id", sort=True)}
    members = {key: [key] for key in blocks}
    result = []
    while True:
        deficient = next(
            (
                key
                for key, rows in sorted(blocks.items())
                if sum(rows["gene_id"].isin(background))
                < sum(~rows["gene_id"].isin(background))
            ),
            None,
        )
        if deficient is None:
            break
        rows = blocks[deficient]
        space = rows["feature_space"].iloc[0]
        low, high = rows["mad_decile"].min(), rows["mad_decile"].max()
        median = rows["perturbational_mad"].median()
        adjacent = []
        for key, candidate in blocks.items():
            first, last = candidate["mad_decile"].min(), candidate["mad_decile"].max()
            if candidate["feature_space"].iloc[0] == space and (
                last == low - 1 or first == high + 1
            ):
                neighbor = last if last == low - 1 else first
                neighbor_mad = candidate.loc[
                    candidate["mad_decile"].eq(neighbor), "perturbational_mad"
                ].median()
                adjacent.append((abs(median - neighbor_mad), neighbor, key))
        require(
            adjacent,
            f"Competitive matching is infeasible in {space}, MAD deciles {low}–{high}",
        )
        other = min(adjacent)[2]
        keep, remove = sorted((deficient, other))
        blocks[keep] = pd.concat([blocks[keep], blocks.pop(remove)], ignore_index=True)
        members[keep] = sorted(members[keep] + members.pop(remove))
    for key, rows in sorted(blocks.items()):
        demand = np.flatnonzero(support["gene_id"].isin(rows["gene_id"])).tolist()
        if demand:
            eligible = sorted(set(rows["gene_id"]) & background)
            result.append(
                {
                    "stratum_ids": members[key],
                    "rng_stratum_id": key,
                    "query_row_indices": demand,
                    "demand": len(demand),
                    "eligible_background_gene_ids": eligible,
                    "eligible_background_size": len(eligible),
                }
            )
    return result


OUTPUT_NAMES = (
    "lineage_connectivity",
    "primary_perturbagen_connectivity",
    "sensitivity_connectivity",
    "perturbational_context_diagnostics",
    "analysis_metadata",
)
OUTPUT_IDS = tuple(f"phase7.701.{name}" for name in OUTPUT_NAMES)
OUTPUT_LOCATIONS = {
    key: (NOTEBOOK_PATH, f"{upstream.OUTPUT_DIR}/701_{name}.{suffix}")
    for key, name, suffix in zip(
        OUTPUT_IDS, OUTPUT_NAMES, ("parquet", "csv", "parquet", "parquet", "json")
    )
}


def stage_table(key, candidate, path, historical):
    if path.suffix == ".parquet":
        candidate.to_parquet(path, index=False)
        restored = pd.read_parquet(path)
        pd.testing.assert_frame_equal(candidate, restored, check_exact=True)
        return restored, {
            **historical,
            "shape": list(restored.shape),
            "sha256": calculate_sha256(path),
            "size_bytes": path.stat().st_size,
        }
    return upstream._stage_candidate(key, candidate, path, historical)


def _compatible_diagnostic_provenance(historical, previous, current, declarations):
    diagnostic_key = OUTPUT_IDS[3]
    if (
        sorted(map(upstream.canonical_json, historical["inputs"]))
        != sorted(map(upstream.canonical_json, declarations))
        or previous.get("schema_version") != 2
        or previous.get("notebook") != NOTEBOOK_PATH
        or previous.get("closure")
        != {"status": "validated", "reference_checks_passed": True}
    ):
        return False

    def direct_sources(execution):
        raw_sources = execution["raw_sources"]
        by_ref = {record["registry_ref"]: record for record in raw_sources.values()}
        require(len(by_ref) == len(raw_sources), "Ambiguous raw source provenance")
        return [
            (
                execution["inputs"][ref["artifact_id"]]
                if ref["type"] == "artifact"
                else by_ref[ref["ref"]]
            )
            for ref in declarations
        ]

    try:
        return (
            previous["output_identities"][diagnostic_key]
            == {
                field: historical[field]
                for field in ("path", "shape", "size_bytes", "sha256")
            }
            and previous["execution_identity"]
            == identity("execution", previous["execution"])
            and direct_sources(previous["execution"])
            == direct_sources(current["execution"])
        )
    except (KeyError, TypeError, AttributeError, ValueError):
        return False


def approved_output_inputs(raw_entries, input_entries):
    """Declare the approved execution inputs for each Notebook 701 output."""
    ref = publication.references
    raw = lambda name: {
        "type": "raw_registry",
        "ref": raw_entries[name]["registry_ref"],
    }
    lineage, primary, sensitivity, diagnostics, metadata = OUTPUT_IDS
    lineage_inputs = [
        *ref(
            upstream.QUERY_ID,
            upstream.STRATA_ID,
            upstream.METADATA_ID,
            LINCS_IDS[0],
            LINCS_IDS[1],
            LINCS_IDS[4],
        ),
        raw("level5_trt_cp"),
        raw("geneinfo"),
    ]
    return {
        lineage: lineage_inputs,
        primary: [*ref(lineage, upstream.BENCHMARK_ID, LINCS_IDS[2]), *lineage_inputs],
        sensitivity: [*ref(primary, LINCS_IDS[3]), *lineage_inputs],
        diagnostics: [
            *ref(*LINCS_IDS[:3], upstream.STRATA_ID),
            raw("hallmark"),
            raw("geneinfo"),
            raw("level5_trt_cp"),
        ],
        metadata: [*ref(*OUTPUT_IDS[:-1], *input_entries), *map(raw, raw_entries)],
    }


def legacy_output_inputs():
    lineage, primary, sensitivity, diagnostics, metadata = OUTPUT_IDS
    signatures = upstream.LINCS_PREFIX + "primary_signature_handoff"
    previous_hallmark = "/msigdb/files/h.all.v2026.1.Hs.symbols.gmt"
    ref = publication.references
    return {
        lineage: ref(upstream.QUERY_ID, signatures),
        primary: ref(
            lineage,
            upstream.STRATA_ID,
            upstream.BENCHMARK_ID,
            upstream.METADATA_ID,
            signatures,
        ),
        sensitivity: ref(
            primary,
            upstream.QUERY_ID,
            upstream.STRATA_ID,
            upstream.LINCS_PREFIX + "landmark_gene_handoff",
            signatures,
        ),
        diagnostics: [
            *ref(signatures, upstream.QUERY_ID),
            {"type": "raw_registry", "ref": previous_hallmark},
        ],
        metadata: ref(*OUTPUT_IDS[:-1]),
    }


def publish_bundle(
    candidates,
    *,
    authorized,
    root,
    registry_path,
    raw_registry_path,
    verify_inputs,
    validate_bundle,
    declarations,
):
    """Publish the verified current Notebook 701 bundle."""
    if authorized is not True:
        return None
    require(set(candidates) == set(OUTPUT_IDS), "Incomplete Notebook 701 output bundle")
    diagnostic_key, metadata_key = OUTPUT_IDS[-2:]
    execution = candidates[metadata_key]["execution"]
    approved = approved_output_inputs(execution["raw_sources"], execution["inputs"])
    require(
        declarations == approved, "Unexpected prospective Notebook 701 dependencies"
    )
    with _lock_artifact_registry(registry_path):
        publication.require_clear(root, registry_path, 701)
        transaction = publication.Publication(
            root, 701, registry_path, raw_registry_path, OUTPUT_LOCATIONS
        )
        publication.check_declarations(
            transaction.entries, transaction.paths, approved, legacy_output_inputs()
        )

        def verify():
            verify_inputs(transaction.registry)

        verify()
        validate_bundle(candidates)
        with transaction.stage():
            retain = set()
            diagnostic = transaction.authenticated_backup(diagnostic_key)
            metadata = transaction.authenticated_backup(metadata_key)
            if diagnostic is not None and metadata is not None:
                historical = transaction.entries[diagnostic_key]
                previous = publication.read_optional(
                    upstream.read_artifact, metadata, transaction.entries[metadata_key]
                )
                if isinstance(previous, dict) and _compatible_diagnostic_provenance(
                    historical,
                    previous,
                    candidates[metadata_key],
                    approved[diagnostic_key],
                ):
                    table = publication.read_optional(
                        upstream.read_artifact, diagnostic, historical
                    )
                    if candidates[diagnostic_key].equals(table):
                        retain.add(diagnostic_key)
            persisted, identities = {}, {}
            for key in OUTPUT_IDS[:-1]:
                path = transaction.staged[key]
                entry = transaction.entries[key]
                if key in retain:
                    copyfile(diagnostic, path)
                    persisted[key], identities[key] = table, entry
                else:
                    persisted[key], identities[key] = stage_table(
                        key, candidates[key], path, entry
                    )
                    identities[key]["inputs"] = approved[key]
            final_metadata = {
                **candidates[metadata_key],
                "output_identities": {
                    key: {
                        field: identities[key][field]
                        for field in ("path", "shape", "size_bytes", "sha256")
                    }
                    for key in OUTPUT_IDS[:-1]
                },
            }
            persisted[metadata_key], identities[metadata_key] = stage_table(
                metadata_key,
                final_metadata,
                transaction.staged[metadata_key],
                transaction.entries[metadata_key],
            )
            identities[metadata_key]["inputs"] = approved[metadata_key]
            validate_bundle(persisted)
            transaction.commit(identities, verify, retain=retain)
    return identities


def implementation_identity(root):
    document = json.loads((root / NOTEBOOK_PATH).read_bytes())
    return {
        "notebook_source": identity(
            "notebook-source",
            [
                [cell["cell_type"], "".join(cell["source"])]
                for cell in document["cells"]
            ],
        ),
        "project_sources": {
            relative: calculate_sha256(root / relative)
            for relative in (
                "src/pancancer_epigenetics/phase7_connectivity.py",
                "src/pancancer_epigenetics/phase7_execution.py",
                "src/pancancer_epigenetics/phase7_publication.py",
                "src/pancancer_epigenetics/utils/artifact_registry.py",
                "src/pancancer_epigenetics/utils/raw_data_registry.py",
            )
        },
    }
