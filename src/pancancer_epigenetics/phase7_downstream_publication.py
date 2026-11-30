"""Controlled publication for the registered Notebook 702 and 703 interfaces."""

import hashlib
from shutil import copyfile, copytree, rmtree

import pandas as pd

from pancancer_epigenetics import phase7_downstream as downstream
from pancancer_epigenetics import phase7_execution as phase7
from pancancer_epigenetics.phase7_connectivity import require, stage_table
from pancancer_epigenetics.utils.artifact_registry import (
    _lock_artifact_registry,
    load_artifact_registry,
    refresh_notebook_artifacts,
    register_artifacts,
    validate_artifact_registry,
)
from pancancer_epigenetics.utils.raw_data_registry import load_raw_data_registry

MAP_KEYS = {
    downstream.MAP: ["pert_id"],
    downstream.RELATIONS: [
        "pert_id",
        "annotation_type",
        "annotation_value",
        "annotation_status",
    ],
}


def semantically_equal_map(key, actual, expected):
    if list(actual.columns) != list(expected.columns):
        return False
    keys = MAP_KEYS[key]
    return (
        actual.sort_values(keys)
        .reset_index(drop=True)
        .equals(expected.sort_values(keys).reset_index(drop=True))
    )


def can_preserve(key, historical, historical_metadata, input_entries):
    """Require compatible direct sources and equality of the complete CSV content."""
    deps = downstream.DEPENDENCIES[key]
    if historical["inputs"] != downstream.references(deps):
        return False
    if historical_metadata.get("schema_version") == 2 and historical_metadata.get(
        "output_identities", {}
    ).get(key) != downstream.identity_fields(historical):
        return False
    previous_entries = historical_metadata.get("input_entries", {})
    previous_hashes = historical_metadata.get(
        "input_artifact_hashes", historical_metadata.get("input_hashes", {})
    )
    return all(
        previous_entries.get(dep) == input_entries[dep]
        or previous_hashes.get(dep) == input_entries[dep]["sha256"]
        for dep in deps
    )


def publish(
    number,
    candidates,
    *,
    authorized,
    root,
    registry_path,
    raw_registry_path,
    verify_inputs,
    validate_bundle,
):
    """Verify and replace one complete producer bundle. Commit the registry last."""
    if authorized is not True:
        return None
    output_ids = downstream.OUTPUT_IDS[number]
    metadata_key = output_ids[-1]
    require(set(candidates) == set(output_ids), f"Incomplete Notebook {number} bundle")
    locations = downstream.OUTPUT_LOCATIONS[number]
    producer = downstream.NOTEBOOK_PATHS[number]
    with _lock_artifact_registry(registry_path):
        recovery = root / phase7.OUTPUT_DIR / f".{number}-publication-recovery"
        require(
            not recovery.exists(),
            f"Notebook {number} publication recovery required: {recovery}",
        )
        live_bytes = registry_path.read_bytes()
        registry = load_artifact_registry(registry_path)
        registered = registry["artifacts"]
        paths = phase7.registered_paths(registry, locations, root)
        require(
            set(paths)
            == {
                key
                for key, entry in registered.items()
                if entry["producer"].get("path") == producer
            },
            f"Unexpected Notebook {number} producer registration",
        )
        previous_tables, historical = downstream.authenticate(registry, locations, root)
        verify_inputs(registry)
        validate_bundle(candidates)
        recovery.mkdir()
        replaced = []
        keep_recovery = False
        try:
            previous = recovery / "previous"
            previous.mkdir()
            (previous / "registry.json").write_bytes(live_bytes)
            staged_registry = recovery / registry_path.name
            staged_registry.write_bytes(live_bytes)
            staging_root = recovery / "candidate"
            staged, identities, persisted = {}, {}, {}
            for key, file in paths.items():
                backup = previous / file.name
                copyfile(file, backup)
                phase7.checked_bytes(backup, historical[key], key)
                staged[key] = staging_root / historical[key]["path"]
                staged[key].parent.mkdir(parents=True, exist_ok=True)

            disposition = dict.fromkeys(output_ids, "reconstructed_after_verification")
            for key in output_ids[:-1]:
                persisted[key], identities[key] = stage_table(
                    key, candidates[key], staged[key], historical[key]
                )
                if key not in MAP_KEYS:
                    continue
                current_map = downstream.read_table(
                    staged[key].read_bytes(), staged[key], identities[key]
                )
                equivalent = semantically_equal_map(
                    key, current_map, previous_tables[key]
                )
                if equivalent and can_preserve(
                    key,
                    historical[key],
                    previous_tables[metadata_key],
                    candidates[metadata_key]["input_entries"],
                ):
                    copyfile(previous / paths[key].name, staged[key])
                    identities[key] = historical[key]
                    disposition[key] = "preserved_authenticated_equivalent"

            final_metadata = {
                **candidates[metadata_key],
                "output_identities": {
                    key: downstream.identity_fields(identities[key])
                    for key in output_ids[:-1]
                },
                "artifact_disposition": disposition,
            }
            persisted[metadata_key], identities[metadata_key] = stage_table(
                metadata_key,
                final_metadata,
                staged[metadata_key],
                historical[metadata_key],
            )
            for key in output_ids:
                if disposition.get(key) != "preserved_authenticated_equivalent":
                    identities[key]["inputs"] = downstream.references(
                        downstream.DEPENDENCIES[key]
                    )
                content = phase7.checked_bytes(staged[key], identities[key], key)
                # CSV contracts have an explicit reader independent of candidate dtypes.
                # Stage validation above also checks every value against its typed candidate.
                if staged[key].suffix == ".csv":
                    typed_reread = downstream.read_table(
                        content, staged[key], identities[key]
                    )
                    if disposition[key] == "preserved_authenticated_equivalent":
                        require(
                            semantically_equal_map(
                                key, typed_reread, previous_tables[key]
                            ),
                            f"Staged preserved map differs for {key}",
                        )
                    else:
                        pd.testing.assert_frame_equal(
                            typed_reread,
                            persisted[key],
                            check_dtype=False,
                            check_exact=True,
                        )
            downstream.check_output_links(final_metadata, output_ids[:-1], identities)
            validate_bundle(persisted)
            final = {**registry, "artifacts": {**registered, **identities}}
            validate_artifact_registry(
                final, raw_registry=load_raw_data_registry(raw_registry_path)
            )
            (recovery / "candidate-identities.json").write_bytes(
                phase7.canonical_json(identities)
            )

            archive = (
                recovery.parent
                / f"{number}_publication_history"
                / hashlib.sha256(live_bytes).hexdigest()
            )
            if not archive.exists():
                archive_stage = recovery / "archive"
                copytree(previous, archive_stage)
                for key, file in paths.items():
                    phase7.checked_bytes(
                        archive_stage / file.name, historical[key], key
                    )
                archive.parent.mkdir(exist_ok=True)
                archive_stage.rename(archive)
            require(
                (archive / "registry.json").read_bytes() == live_bytes,
                "Historical archive registry differs",
            )
            for key, file in paths.items():
                phase7.checked_bytes(archive / file.name, historical[key], key)
            count = refresh_notebook_artifacts(
                producer,
                {staged[key]: entry["shape"] for key, entry in identities.items()},
                registry_path=staged_registry,
                root=staging_root,
                require_unchanged=False,
            )
            register_artifacts(
                identities, registry_path=staged_registry, allow_declaration_change=True
            )
            require(
                count == len(paths)
                and load_artifact_registry(staged_registry) == final,
                "Staged registry differs from candidate identities",
            )
            for key, file in paths.items():
                if disposition[key] != "preserved_authenticated_equivalent":
                    replaced.append(key)
                    staged[key].replace(file)
            phase7.require_identities(identities, root)
            verify_inputs(registry)
            require(
                registry_path.read_bytes() == live_bytes,
                "Live registry changed during publication",
            )
            staged_registry.replace(registry_path)
        except BaseException:
            try:
                require(
                    registry_path.read_bytes() == live_bytes,
                    "Registry commit state changed",
                )
                for key in reversed(replaced):
                    restore = recovery / (paths[key].name + ".restore")
                    copyfile(previous / paths[key].name, restore)
                    restore.replace(paths[key])
                phase7.require_identities(historical, root)
            except BaseException as error:
                keep_recovery = True
                raise RuntimeError(
                    f"Publication interrupted; recover from {recovery}"
                ) from error
            raise
        finally:
            if not keep_recovery:
                rmtree(recovery)
    return identities


def validate_candidates(bundle, candidates, metadata_key):
    require(set(bundle) == set(candidates), "Incomplete candidate bundle")
    for key, candidate in candidates.items():
        if key != metadata_key:
            pd.testing.assert_frame_equal(
                bundle[key],
                candidate,
                check_exact=True,
                check_dtype=key not in {*MAP_KEYS, downstream.STRUCTURES},
            )
    payload = {
        key: value
        for key, value in bundle[metadata_key].items()
        if key not in {"output_identities", "artifact_disposition"}
    }
    require(
        phase7.canonical_json(payload)
        == phase7.canonical_json(candidates[metadata_key]),
        "Candidate metadata failed canonical round trip",
    )
