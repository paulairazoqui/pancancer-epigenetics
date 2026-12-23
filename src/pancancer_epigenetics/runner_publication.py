"""Authenticate the Phase 7 declaration changes recognized by the runner."""

import re

from pancancer_epigenetics import phase7_publication, runner_operator
from pancancer_epigenetics.utils.artifact_registry import validate_artifact_registry


def declarations(runner, number, attempt, entries, kernel):
    """Use the native producer definitions and verify the published evidence."""
    from pancancer_epigenetics import phase7_connectivity as connectivity
    from pancancer_epigenetics import phase7_downstream as downstream
    from pancancer_epigenetics import phase7_execution as signature
    from pancancer_epigenetics.phase7_downstream_publication import LEGACY_DEPENDENCIES

    if number == "700":
        spec = signature_evidence(runner, entries, kernel)
        approved = signature.prospective_declarations(entries, spec["raw_sources"])
        return (
            signature.OUTPUT_LOCATIONS,
            signature.LEGACY_INPUTS,
            {key: value["inputs"] for key, value in approved.items()},
        )

    registry = {"artifacts": entries}
    if number == "701":
        data, published = downstream.authenticate(
            registry, connectivity.OUTPUT_LOCATIONS, runner.root
        )
        programs, perturbagens, _, keys = downstream.check_701(
            runner.root, registry, data, published
        )
        downstream.validate_701_tables(data, programs, perturbagens, keys)
        metadata = data[downstream.METADATA_701]
        execution = metadata["execution"]
        _, handoff, _, _, _, _, _, sources, _, _, _ = connectivity.load_handoff(
            runner.root, runner.artifacts, runner.raw
        )
        observed = runner_operator.read_receipt(runner, attempt, "observed")["native"]
        calibration = runner_operator.read_receipt(runner, attempt, "calibration")[
            "native"
        ]
        randomization = runner_operator.read_receipt(runner, attempt, "randomization")[
            "native"
        ]
        payload = {
            key: value for key, value in metadata.items() if key != "output_identities"
        }
        if (
            execution["raw_sources"] != sources
            or execution["inputs"] != handoff
            or metadata["observed_identity"] != observed["observed_sha256"]
            or metadata["outcome_blind_calibration"] != calibration
            or connectivity.identity("runner-validated-closure", payload)
            != randomization["closure_sha256"]
        ):
            raise ValueError("Notebook 701 native evidence disagrees with closure.")
        return (
            connectivity.OUTPUT_LOCATIONS,
            connectivity.legacy_output_inputs(),
            connectivity.approved_output_inputs(sources, handoff),
        )

    locations = downstream.OUTPUT_LOCATIONS[703]
    bundle, published = downstream.authenticate(registry, locations, runner.root)
    metadata = bundle[downstream.METADATA_703]
    data, inputs, programs, perturbagens, family, _ = downstream.load_703(
        runner.root, runner.artifacts, registry=registry
    )
    # Reconstruct the native metadata without the publisher's output annotations.
    upstream = data[downstream.METADATA_702]
    native = downstream.metadata_payload(
        runner.root,
        703,
        inputs,
        programs,
        perturbagens,
        family,
        {
            "execution_702": upstream["execution_identity"],
            "execution_701": upstream["upstream"]["execution_identity"],
        },
        metadata["analysis"],
    )
    if any(metadata.get(key) != value for key, value in native.items()):
        raise ValueError("Notebook 703 native completion evidence is incompatible.")
    downstream.check_output_links(metadata, downstream.OUTPUT_IDS[703][:-1], published)
    downstream.validate_mechanisms(
        bundle, programs, perturbagens, data[downstream.STRUCTURES]
    )
    return (
        locations,
        {key: downstream.references(LEGACY_DEPENDENCIES[key]) for key in locations},
        {key: downstream.references(downstream.DEPENDENCIES[key]) for key in locations},
    )


def signature_evidence(runner, entries, kernel):
    import json
    import sys
    from pathlib import Path

    from pancancer_epigenetics import phase7_connectivity as connectivity
    from pancancer_epigenetics import phase7_execution as native
    from pancancer_epigenetics.execution_runner import read_json
    from pancancer_epigenetics.utils.file_checks import calculate_sha256
    from pancancer_epigenetics.utils.raw_data_registry import load_raw_data_registry

    def content(key):
        return native.checked_bytes(
            runner.root / entries[key]["path"], entries[key], key
        )

    def table(key):
        return native.read_artifact(
            content(key), runner.root / entries[key]["path"], entries[key]
        )

    metadata = json.loads(content(native.METADATA_ID))
    report = json.loads(content(native.BENCHMARK_ID))
    spec = metadata["execution_specification"]
    identity = native.fingerprint("execution-specification", spec)
    linked = {key: runner.registered(entries[key]) for key in native.INPUT_ARTIFACT_IDS}
    executables = spec["executables"]
    producer = read_json(runner.root / native.NOTEBOOK_PATH)
    source = [
        [cell["cell_type"], "".join(cell["source"])] for cell in producer["cells"]
    ]
    raw = load_raw_data_registry(runner.raw)
    _, raw_entries, _, _ = native.authenticate_raw_sources(
        raw, table(connectivity.LINCS_IDS[0]), runner.root
    )
    expected_sources = {
        "src/pancancer_epigenetics/phase7_execution.py",
        "src/pancancer_epigenetics/phase7_publication.py",
        "src/pancancer_epigenetics/analysis_parameters.py",
        "src/pancancer_epigenetics/utils/artifact_registry.py",
        "src/pancancer_epigenetics/utils/raw_data_registry.py",
    }
    if (
        metadata["schema_version"] != 2
        or report["schema_version"] != 2
        or metadata["notebook"] != native.NOTEBOOK_PATH
        or metadata["benchmark_status"] != "completed"
        or metadata["execution_fingerprint_algorithm"]
        != "phase7.700/execution-specification/v1"
        or metadata["execution_fingerprint"] != identity
        or report["execution_fingerprint"] != identity
        or metadata["benchmark_report_fingerprint"]
        != native.fingerprint("benchmark-report", report)
        or any(
            doc["observed_program_perturbagen_connectivity_inspected"] is not False
            for doc in (metadata, report)
        )
        or spec["upstream_artifacts"] != linked
        or spec["raw_sources"] != raw_entries
        or spec["contract"]
        != {
            "absolute": native.absolute_identity(runner.root),
            "path": native.CONTRACT_PATH,
            "sha256": runner.fingerprint(native.CONTRACT_PATH)["sha256"],
            "prospective_amendment": native.AMENDMENT,
        }
        or executables["notebook_source_sha256"]
        != native.fingerprint("notebook-source", source)
        or set(executables["project_sources"]) != expected_sources
        or any(
            runner.fingerprint(path)["sha256"] != value
            for path, value in executables["project_sources"].items()
        )
        or (kernel is not None and kernel["native_evidence"] != {})
    ):
        raise ValueError("Notebook 700 native completion evidence is incompatible.")
    python = executables["python_executable"]
    expected_python = str(Path(sys.executable).resolve())
    if (
        str(Path(python["path"]).resolve()) != expected_python
        or calculate_sha256(expected_python) != python["sha256"]
    ):
        raise ValueError("Notebook 700 native Python executable identity changed.")
    query = connectivity.read_handoff_table(
        content(native.QUERY_ID),
        connectivity.QUERY_COLUMNS,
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
    strata = connectivity.read_handoff_table(
        content(native.STRATA_ID),
        connectivity.STRATA_COLUMNS,
        "query_permutation_position",
        {
            "query_permutation_position": "Int64",
            "gene_symbol": str,
            "feature_space": str,
            "perturbational_mad": "float64",
            "perturbational_median": "float64",
        },
    )
    ids, _, _ = connectivity.verify_representation(
        query,
        strata,
        table(connectivity.LINCS_IDS[3]),
        table(connectivity.LINCS_IDS[4]),
        spec,
    )
    counts = table(connectivity.LINCS_IDS[1]).groupby("pert_id")["sig_id"].size()
    connectivity.verify_benchmark(
        spec, report, ids, counts.reindex(spec["primary_family"]["perturbagen_ids"])
    )
    return spec


SUPPORTED = {"700", "701", "703"}


def approvals(runner, number, attempt, records):
    """Authenticate the original approvals without restoring archived approvals."""
    from pancancer_epigenetics.execution_runner import digest

    staged = runner_operator.STAGES.get(number, ())
    for gate in staged or runner.spec(number)["gates"]:
        approval = records.get(f"{number}:{gate}", {})
        evidence = (
            runner_operator.basis(runner, number, attempt, gate) if staged else None
        )
        expected = digest(
            [attempt["id"], gate, evidence] if staged else attempt["prepared"]
        )
        if (
            approval.get("signature") != expected
            or not approval.get("by", "").strip()
            or not approval.get("note", "").strip()
            or not approval.get("at")
            or (staged and approval.get("evidence") != evidence)
        ):
            raise ValueError(
                f"Missing or incompatible original authorization for {number}:{gate}."
            )


def publication_archive(runner, number, artifacts, raw, locations, legacy, baseline):
    from pancancer_epigenetics.execution_runner import read_json, _sessions

    history = (
        runner.root / phase7_publication.OUTPUT_DIR / f"{number}_publication_history"
    )
    matches = []
    for folder in sorted(history.glob("*")):
        snapshot = folder / "registry.json"
        manifest = folder / "historical-identities.json"
        if not snapshot.is_file() or not manifest.is_file():
            continue
        saved = validate_artifact_registry(read_json(snapshot), raw)["artifacts"]
        if (
            saved.keys() != artifacts.keys()
            or any(
                saved[key] != artifacts[key]
                for key in artifacts.keys() - locations.keys()
            )
            or any(
                declaration_order(saved[key]["inputs"])
                != declaration_order(legacy[key])
                for key in locations
            )
        ):
            continue
        _, original = runner.prepare(number, runner.graph(saved), saved, raw, kernel=number in _sessions)
        if original != baseline:
            continue
        identities = read_json(manifest)
        if set(identities) != set(locations):
            raise ValueError("Incomplete historical publication identities.")
        evidence = {}
        for path in (snapshot, manifest):
            evidence[path.relative_to(runner.root).as_posix()] = runner.fingerprint(
                path.relative_to(runner.root).as_posix()
            )
        prefix = evidence[snapshot.relative_to(runner.root).as_posix()]["sha256"]
        if any(item["state"] != "authenticated" for item in identities.values()):
            prefix += (
                "-" + evidence[manifest.relative_to(runner.root).as_posix()]["sha256"]
            )
        if not re.fullmatch(prefix + r"(?:-[0-9a-f]{32})?", folder.name):
            raise ValueError(
                "Historical publication archive name disagrees with its contents."
            )
        for key, (_, path) in locations.items():
            member = folder / runner.root.joinpath(path).name
            item = identities[key]
            identity = item["identity"]
            registered = {
                field: saved[key][field] for field in ("size_bytes", "sha256")
            }
            expected = (
                "absent"
                if identity is None
                else "authenticated" if identity == registered else "identity_mismatch"
            )
            if item["state"] != expected:
                raise ValueError("Historical publication manifest is inconsistent.")
            if identity is None:
                if member.exists() or member.is_symlink():
                    raise ValueError("Unexpected historical publication member.")
            else:
                relative = member.relative_to(runner.root).as_posix()
                evidence[relative] = runner.fingerprint(relative)
                if evidence[relative] != identity:
                    raise ValueError("Historical publication member changed.")
        matches.append(evidence)
    if len(matches) != 1:
        raise ValueError("Expected one authenticated legacy publication archive.")
    return matches[0]


def declaration_order(refs):
    from pancancer_epigenetics.execution_runner import digest

    return sorted(map(digest, refs))


def validate(runner, number, attempt, prepared, artifacts, raw, kernel, records):
    """Require equality or authenticate the complete, producer-specific transition."""
    baseline = attempt["prepared"]
    if baseline == prepared:
        return None
    if (
        number not in SUPPORTED
        or baseline["code"] != prepared["code"]
        or baseline["settings"] != prepared["settings"]
        or any(
            prepared["inputs"][family].get(key) != value
            for family, original in baseline["inputs"].items()
            for key, value in original.items()
        )
    ):
        raise ValueError("Operator code, settings, or inputs changed.")
    runner.recovery(number)
    approvals(runner, number, attempt, records)
    locations, legacy, approved = declarations(
        runner, number, attempt, artifacts, kernel
    )
    graph = runner.graph(artifacts)
    if set(graph[number][0]) != set(locations) or any(
        declaration_order(artifacts[key]["inputs"]) != declaration_order(approved[key])
        or artifacts[key]["path"] != path
        or artifacts[key]["producer"] != {"type": "notebook", "path": notebook}
        for key, (notebook, path) in locations.items()
    ):
        raise ValueError(
            "Published declaration differs from the authoritative producer declaration."
        )
    metadata_path = runner.root / locations[next(reversed(locations))][1]
    if metadata_path.stat().st_mtime < attempt["started_unix"]:
        raise ValueError("Native publication metadata predates this attempt.")
    runner.recovery(number)
    phase7_publication.check_declarations(
        artifacts,
        {key: runner.root / path for key, (_, path) in locations.items()},
        approved,
        approved,
    )
    runner.outputs(number, graph, attempt)
    # The exact legacy registry must reproduce the original preparation. The
    # exact prospective registry produces the current preparation through graph().
    return publication_archive(
        runner, number, artifacts, raw, locations, legacy, baseline
    )
