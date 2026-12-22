"""Controlled publication for the registered Notebook 702 and 703 interfaces."""

from shutil import copyfile

import pandas as pd

from pancancer_epigenetics import phase7_downstream as downstream
from pancancer_epigenetics import phase7_execution as phase7
from pancancer_epigenetics.phase7_connectivity import require, stage_table
from pancancer_epigenetics import phase7_publication as publication
from pancancer_epigenetics.utils.artifact_registry import _lock_artifact_registry
from pancancer_epigenetics.utils.file_checks import read_guard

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


LEGACY_DEPENDENCIES = {
    **downstream.DEPENDENCIES,
    downstream.STRUCTURES: (downstream.MAP, downstream.PRIMARY),
    downstream.CATALOG: downstream.DEPENDENCIES[downstream.CATALOG][:-1],
    downstream.METADATA_702: (
        downstream.METADATA_701,
        *downstream.OUTPUT_IDS[702][:-1],
    ),
    downstream.MECHANISMS: downstream.DEPENDENCIES[downstream.MECHANISMS][:-1],
    downstream.METADATA_703: downstream.INPUT_IDS[703],
}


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
    """Verify and replace one complete downstream producer bundle."""
    if authorized is not True:
        return None
    output_ids = downstream.OUTPUT_IDS[number]
    metadata_key = output_ids[-1]
    require(set(candidates) == set(output_ids), f"Incomplete Notebook {number} bundle")
    approved = {
        key: downstream.references(downstream.DEPENDENCIES[key]) for key in output_ids
    }
    legacy = {
        key: downstream.references(LEGACY_DEPENDENCIES[key]) for key in output_ids
    }
    with _lock_artifact_registry(registry_path), read_guard(raw_registry_path):
        publication.require_clear(root, registry_path, number)
        transaction = publication.Publication(
            root,
            number,
            registry_path,
            raw_registry_path,
            downstream.OUTPUT_LOCATIONS[number],
        )
        publication.check_declarations(
            transaction.entries, transaction.paths, approved, legacy
        )

        def verify():
            verify_inputs(transaction.registry)

        verify()
        validate_bundle(candidates)
        with transaction.stage():
            retained = {}
            identities, persisted = {}, {}
            metadata = transaction.authenticated_backup(metadata_key)
            for key in output_ids[:-1]:
                path = transaction.staged[key]
                entry = transaction.entries[key]
                persisted[key], identities[key] = stage_table(
                    key, candidates[key], path, entry
                )
                identities[key]["inputs"] = approved[key]
                if key not in MAP_KEYS or metadata is None:
                    continue
                backup = transaction.authenticated_backup(key)
                if backup is None:
                    continue
                previous_metadata = publication.read_optional(
                    downstream.read_table, metadata, transaction.entries[metadata_key]
                )
                previous_table = publication.read_optional(
                    downstream.read_table, backup, entry
                )
                current_map = downstream.read_table(
                    path.read_bytes(), path, identities[key]
                )
                if (
                    isinstance(previous_metadata, dict)
                    and isinstance(previous_table, pd.DataFrame)
                    and semantically_equal_map(key, current_map, previous_table)
                    and can_preserve(
                        key,
                        entry,
                        previous_metadata,
                        candidates[metadata_key]["input_entries"],
                    )
                ):
                    copyfile(backup, path)
                    identities[key] = entry
                    retained[key] = current_map

            final_metadata = {
                **candidates[metadata_key],
                "output_identities": {
                    key: downstream.identity_fields(identities[key])
                    for key in output_ids[:-1]
                },
                "artifact_disposition": {
                    key: (
                        "preserved_authenticated_equivalent"
                        if key in retained
                        else "reconstructed_after_verification"
                    )
                    for key in output_ids
                },
            }
            persisted[metadata_key], identities[metadata_key] = stage_table(
                metadata_key,
                final_metadata,
                transaction.staged[metadata_key],
                transaction.entries[metadata_key],
            )
            identities[metadata_key]["inputs"] = approved[metadata_key]
            for key, path in transaction.staged.items():
                if path.suffix != ".csv":
                    continue
                content = phase7.checked_bytes(path, identities[key], key)
                typed_reread = downstream.read_table(content, path, identities[key])
                if key in retained:
                    require(
                        semantically_equal_map(key, typed_reread, retained[key]),
                        f"Staged preserved map differs for {key}",
                    )
                else:
                    pd.testing.assert_frame_equal(
                        typed_reread,
                        persisted[key],
                        check_dtype=False,
                        check_exact=True,
                    )
            downstream.check_output_links(
                persisted[metadata_key], output_ids[:-1], identities
            )
            validate_bundle(persisted)
            transaction.commit(identities, verify, retain=retained)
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
