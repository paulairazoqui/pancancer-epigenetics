import hashlib
import json
from pathlib import Path
from shutil import copyfile
from time import perf_counter

import numpy as np
import pandas as pd
import pytest

from pancancer_epigenetics import phase7_calibration as calibration
from pancancer_epigenetics import phase7_downstream as downstream
from pancancer_epigenetics import phase7_downstream_publication as publication
from pancancer_epigenetics import phase7_execution as upstream
from pancancer_epigenetics import phase7_publication as recovery
from pancancer_epigenetics.utils.file_checks import calculate_sha256
from test_notebook_700_execution import ROOT
from test_notebook_701_execution import (
    add_competitive_background,
    execute_synthetic,
    fixture_factory,
    run_cell as run_701_cell,
)

CELLS = {
    number: json.loads((ROOT / path).read_bytes())["cells"]
    for number, path in downstream.NOTEBOOK_PATHS.items()
}


def run_cell(number, cell, env):
    source = "".join(CELLS[number][cell - 1]["source"])
    exec(compile(source, f"Notebook {number} cell {cell}", "exec"), env)


def execute(number, fixture, *, publish=False):
    env = {"display": lambda value: None}
    run_cell(number, 2, env)
    env.update(Paths=fixture.paths, RUN_ANALYSIS=True, PUBLISH_STABLE_ARTIFACTS=publish)
    for cell, content in enumerate(CELLS[number], 1):
        if cell > 2 and content["cell_type"] == "code":
            run_cell(number, cell, env)
    return env


def add(fixture, key, location, obj, deps=()):
    producer, relative = location
    path = fixture.root / relative
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.suffix == ".json":
        path.write_bytes(upstream.canonical_json(obj))
        shape = None
    else:
        if path.suffix == ".csv":
            obj.to_csv(path, index=False)
        else:
            obj.to_parquet(path, index=False)
        shape = list(obj.shape)
    fixture.registry["artifacts"][key] = {
        "producer": {"type": "notebook", "path": producer},
        "path": relative,
        "phase": int(key[5]),
        "status": "frozen",
        "artifact_role": "metadata" if shape is None else "handoff",
        "shape": shape,
        "size_bytes": path.stat().st_size,
        "sha256": calculate_sha256(path),
        "inputs": downstream.references(deps),
    }
    return path


def annotation_rows(perturbagens, *, all_missing=False):
    inchi = "AAAAAAAAAAAAAA-BBBBBBBBBB-C"
    values = {
        "A": [(inchi, "C", "target A", "joint"), (inchi, "C", "target B", "other")],
        "B": [(None, "C", "target C", "joint")] * 2,
        "C": [(None, "CC", "combined label; preserved", "joint")],
        "D": [(None, "restricted", None, "unresolved")],
    }
    return pd.DataFrame(
        [
            {
                "pert_id": pert,
                "inchi_key": key,
                "canonical_smiles": smiles,
                "target": target,
                "moa": None if all_missing else moa,
                "cmap_name": "same name",
                "compound_aliases": None,
            }
            for pert in perturbagens
            for key, smiles, target, moa in values[pert]
        ]
    )


def prepare(fixture_factory, ids, *, losses=False, all_missing=False):
    fixture = fixture_factory(ids, signature_losses=losses)
    add_competitive_background(fixture)
    fixture.run(benchmark=True, authorize=True)
    fixture.publish()
    env701 = execute_synthetic(fixture)
    env701["PUBLISH_STABLE_ARTIFACTS"] = True
    run_701_cell(env701, 77)
    fixture.registry = json.loads(fixture.paths.artifact_registry.read_bytes())
    for relative in (
        *downstream.NOTEBOOK_PATHS.values(),
        "src/pancancer_epigenetics/phase7_downstream.py",
        "src/pancancer_epigenetics/phase7_downstream_publication.py",
    ):
        copyfile(ROOT / relative, fixture.root / relative)
    add(
        fixture,
        downstream.ANNOTATION,
        downstream.ANNOTATION_LOCATION,
        annotation_rows(env701["AXES"]["perturbagens"], all_missing=all_missing),
    )
    for locations in downstream.OUTPUT_LOCATIONS.values():
        for key, location in locations.items():
            add(
                fixture,
                key,
                location,
                (
                    {"historical": True}
                    if key.endswith(".analysis_metadata")
                    else pd.DataFrame({"historical": [key]})
                ),
                deps=publication.LEGACY_DEPENDENCIES[key],
            )
    fixture.save_registry()
    return fixture, env701


def test_701_diagnostic_retention_requires_compatible_provenance(
    fixture_factory, monkeypatch
):
    fixture, env = prepare(fixture_factory, ("Z",))
    registry_path = fixture.paths.artifact_registry
    key, metadata_key = downstream.DIAGNOSTICS, downstream.METADATA_701
    locations = downstream.connectivity.OUTPUT_LOCATIONS
    diagnostic_path = fixture.root / locations[key][1]
    metadata_path = fixture.root / locations[metadata_key][1]
    candidate = env["candidates"][key]
    prospective = env["prospective_inputs"][key]
    baseline_bytes = diagnostic_path.read_bytes()
    baseline_metadata = metadata_path.read_bytes()
    signatures = upstream.LINCS_PREFIX + "primary_signature_handoff"
    legacy_declaration = [
        *downstream.references([signatures, upstream.QUERY_ID]),
        {"type": "raw_registry", "ref": "/msigdb/files/h.all.v2026.1.Hs.symbols.gmt"},
    ]
    assert legacy_declaration != prospective

    replacements = []
    replace = Path.replace

    def track_diagnostic_replacement(source, target):
        if target == diagnostic_path:
            replacements.append(source)
        return replace(source, target)

    monkeypatch.setattr(Path, "replace", track_diagnostic_replacement)
    for history in (
        "legacy declaration",
        "changed artifact",
        "changed raw",
        "compatible",
    ):
        fixture.registry = json.loads(registry_path.read_bytes())
        registered = fixture.registry["artifacts"][key]
        previous = json.loads(baseline_metadata)
        if history == "legacy declaration":
            # Rebuild even when the verified candidate serializes to identical bytes.
            diagnostic_path.write_bytes(baseline_bytes)
            registered["inputs"] = legacy_declaration
        else:
            candidate.to_parquet(diagnostic_path, index=False, compression="gzip")
            assert diagnostic_path.read_bytes() != baseline_bytes
            registered["inputs"] = prospective
        if history == "changed artifact":
            previous["execution"]["inputs"][signatures]["sha256"] = "0" * 64
        if history == "changed raw":
            previous["execution"]["raw_sources"]["hallmark"]["sha256"] = "0" * 64
        previous["execution_identity"] = downstream.connectivity.identity(
            "execution", previous["execution"]
        )
        registered.update(
            size_bytes=diagnostic_path.stat().st_size,
            sha256=calculate_sha256(diagnostic_path),
        )
        previous["output_identities"][key] = downstream.identity_fields(registered)
        metadata_path.write_bytes(upstream.canonical_json(previous) + b"\n")
        fixture.registry["artifacts"][metadata_key].update(
            size_bytes=metadata_path.stat().st_size,
            sha256=calculate_sha256(metadata_path),
        )
        fixture.save_registry()
        pd.testing.assert_frame_equal(pd.read_parquet(diagnostic_path), candidate)
        historical_bytes = diagnostic_path.read_bytes()
        historical_metadata = metadata_path.read_bytes()
        historical_registry = registry_path.read_bytes()
        if history == "legacy declaration":
            with pytest.raises(
                ValueError, match="output dependency declarations differ"
            ):
                downstream.load_702(fixture.root, registry_path)

        replacements.clear()
        run_701_cell(env, 77)
        data, entries, *_ = downstream.load_702(fixture.root, registry_path)
        pd.testing.assert_frame_equal(data[key], candidate, check_exact=True)
        assert entries[key]["inputs"] == prospective
        if history == "compatible":
            assert not replacements
            assert entries[key] == registered
            assert diagnostic_path.read_bytes() == historical_bytes
        else:
            assert len(replacements) == 1, history
            assert diagnostic_path.read_bytes() == baseline_bytes

        archive = (
            diagnostic_path.parent
            / "701_publication_history"
            / hashlib.sha256(historical_registry).hexdigest()
        )
        assert (archive / diagnostic_path.name).read_bytes() == historical_bytes
        assert (archive / metadata_path.name).read_bytes() == historical_metadata
        assert (archive / "registry.json").read_bytes() == historical_registry


@pytest.mark.parametrize("ids", [("Z",), ("Z", "A"), ("Z", "M", "A")])
def test_actual_701_702_703_publications(fixture_factory, monkeypatch, ids):
    elapsed = {1: 4 * 3600, 2: 86400, 3: 5 * 86400}[len(ids)]
    offsets = iter([0])

    class CalibrationClock:
        @staticmethod
        def perf_counter():
            return perf_counter() + next(offsets, elapsed)

    monkeypatch.setattr(calibration, "time", CalibrationClock())
    fixture, e701 = prepare(
        fixture_factory, ids, losses=len(ids) == 2, all_missing=len(ids) == 1
    )
    registry_path = fixture.paths.artifact_registry
    before = registry_path.read_bytes()
    unpub = execute(702, fixture)
    assert unpub["published_entries"] is None
    assert registry_path.read_bytes() == before
    with pytest.raises(ValueError, match="validated Notebook 702"):
        downstream.load_703(fixture.root, registry_path)
    e702 = execute(702, fixture, publish=True)
    e703 = execute(703, fixture, publish=True)
    data, *_ = downstream.load_702(fixture.root, registry_path)
    attestation = data[downstream.METADATA_701]["outcome_blind_calibration"]
    assert attestation == e701["calibration_evidence"]
    assert attestation["total_elapsed_seconds"] >= elapsed
    assert e702["PROGRAM_IDS"] == e703["PROGRAM_IDS"] == list(ids)
    assert set(e702["published_entries"]) == set(downstream.OUTPUT_IDS[702])
    assert set(e703["published_entries"]) == set(downstream.OUTPUT_IDS[703])
    assert e702["competitive_context"].empty
    primary = e702["primary_connectivity"]
    downstream.compare_keyed(
        e702["perturbational_hypothesis_catalog"][primary.columns],
        primary,
        downstream.KEYS,
    )
    np.testing.assert_array_equal(
        primary["C_RL"], e701["primary_perturbagen_connectivity"]["C_RL"]
    )
    mapping = e702["perturbagen_structure_map"].set_index("pert_id")
    assert mapping.at["B", "structure_identity_basis"] == "SMILES_TO_UNIQUE_INCHIKEY"
    assert (
        mapping.at["A", "exact_structure_id"] == mapping.at["B", "exact_structure_id"]
    )
    assert mapping.at["C", "structure_identity_basis"] == "CANONICAL_SMILES_FALLBACK"
    relations = e703["mechanism_annotation_map"]
    assert json.loads(
        relations.loc[
            relations["pert_id"].eq("A"), "source_target_moa_pairs_json"
        ].iloc[0]
    ) == [
        {"target": "target A", "moa": None if len(ids) == 1 else "joint"},
        {"target": "target B", "moa": None if len(ids) == 1 else "other"},
    ]
    summary = e703["mechanism_summary"]
    if len(ids) == 1:
        assert summary.empty
        assert summary["n_unresolved_pert_ids"].dtype == np.dtype("int64")
        assert summary["C_RL_median_across_structures"].dtype == np.dtype("float64")
        assert (
            relations.loc[relations["annotation_type"].eq("MOA"), "annotation_status"]
            .eq("MISSING")
            .all()
        )
    else:
        joined = summary.loc[summary["moa"].eq("joint")]
        assert joined["n_unique_structures"].eq(2).all()
        assert joined["n_pert_ids"].eq(3).all()
        for row in joined.itertuples():
            observed = [
                record["C_RL_median"]
                for record in json.loads(row.structure_C_RL_medians_json)
                if record["C_RL_median"] is not None
            ]
            assert row.structure_evaluable_count == len(observed)
            assert row.C_RL_median_across_structures == np.median(observed)
            assert row.fraction_negative_structures == np.mean(np.array(observed) < 0)
    if len(ids) == 2:
        unresolved = summary.loc[summary["moa"].eq("unresolved")]
        assert unresolved["n_pert_ids"].eq(1).all()
        assert unresolved["n_unresolved_pert_ids"].eq(1).all()
        assert unresolved["direction_concordance"].eq("NOT_EVALUABLE").all()
        assert primary.loc[primary["pert_id"].eq("B"), "C_RL"].notna().all()
        assert (
            primary.loc[primary["pert_id"].eq("B"), "primary_support_status"]
            .eq("NOT_EVALUABLE")
            .all()
        )
        missing = e702["structure_connectivity_summary"].loc[
            lambda frame: frame["exact_structure_id"].eq("UNKNOWN_PERT_ID::D")
        ]
        assert missing["n_available_pert_ids"].eq(0).all()
        assert missing["fraction_negative_pert_ids"].isna().all()
        assert missing["direction_concordance"].eq("NOT_EVALUABLE").all()


def rewrite(fixture, key, location, obj):
    fixture.registry = json.loads(fixture.paths.artifact_registry.read_bytes())
    old = fixture.registry["artifacts"][key]
    path = add(fixture, key, location, obj)
    fixture.registry["artifacts"][key]["inputs"] = old["inputs"]
    fixture.save_registry()
    return path


def test_downstream_rejects_700_recovery_markers(fixture_factory, monkeypatch):
    fixture, _ = prepare(fixture_factory, ("Z",))
    registry = fixture.paths.artifact_registry
    check_701 = downstream.check_701

    for number, load, publish_cell in (
        (702, downstream.load_702, 48),
        (703, downstream.load_703, 18),
    ):
        env = execute(number, fixture)
        env["PUBLISH_STABLE_ARTIFACTS"] = True
        baseline = registry.read_bytes()
        registered = json.loads(baseline)["artifacts"]
        upstream.require_identities(
            {key: registered[key] for key in upstream.OUTPUT_IDS}, fixture.root
        )
        for marker, create, clear in (
            (recovery.recovery_path(fixture.root, 700), Path.mkdir, Path.rmdir),
            (
                registry.with_name(".700-publication-registry"),
                Path.touch,
                Path.unlink,
            ),
        ):
            create(marker)
            with pytest.raises(RuntimeError, match="Notebook 700 publication recovery"):
                load(fixture.root, registry)
            with pytest.raises(RuntimeError, match="Notebook 700 publication recovery"):
                run_cell(number, publish_cell, env)
            clear(marker)

            def mark_during_authentication(*args, **kwargs):
                authenticated = check_701(*args, **kwargs)
                create(marker)
                return authenticated

            with monkeypatch.context() as patch:
                patch.setattr(downstream, "check_701", mark_during_authentication)
                with pytest.raises(
                    RuntimeError, match="Notebook 700 publication recovery"
                ):
                    load(fixture.root, registry)
                clear(marker)
            assert registry.read_bytes() == baseline
            assert not recovery.recovery_path(fixture.root, number).exists()
        run_cell(number, publish_cell, env)


def test_701_same_shape_refingerprint_and_key_corruption(fixture_factory):
    fixture, _ = prepare(fixture_factory, ("Z", "A"))
    root, registry = fixture.root, fixture.paths.artifact_registry
    data, entries, programs, perturbagens, _, keys = downstream.load_702(root, registry)
    path = root / entries[downstream.PRIMARY]["path"]
    original = path.read_bytes()
    path.write_bytes(original.replace(b"NOT_EVALUABLE", b"NOT_EVALUABLF", 1))
    with pytest.raises(ValueError, match="Authenticated byte identity"):
        downstream.load_702(root, registry)
    path.write_bytes(original)
    for key, column in (
        (downstream.PRIMARY, "pert_id"),
        (downstream.SENSITIVITY, "program_id"),
        (downstream.DIAGNOSTICS, "diagnostic_name"),
    ):
        original_table = data[key]
        missing = original_table.iloc[:-1]
        duplicate = pd.concat([missing, original_table.iloc[[0]]], ignore_index=True)
        unexpected = original_table.copy()
        unexpected.loc[unexpected.index[-1], column] = "unexpected"
        for changed in (missing, duplicate, unexpected):
            with pytest.raises(ValueError, match="keys"):
                downstream.validate_701_tables(
                    {**data, key: changed}, programs, perturbagens, keys
                )
    locations = downstream.connectivity.OUTPUT_LOCATIONS
    altered = data[downstream.PRIMARY].copy()
    altered.loc[altered.index[0], "C_RL"] += 0.01
    rewrite(fixture, downstream.PRIMARY, locations[downstream.PRIMARY], altered)
    with pytest.raises(ValueError, match="metadata output identities"):
        downstream.load_702(root, registry)


def test_chemical_ambiguity_and_full_key_conflict():
    first = "AAAAAAAAAAAAAA-BBBBBBBBBB-C"
    second = "AAAAAAAAAAAAAA-DDDDDDDDDD-E"
    perts = ["001", "002", "003", "004", "005", "006"]
    annotation = pd.DataFrame(
        {
            "pert_id": perts,
            "canonical_smiles": ["C", "C", "C", "123", "restricted", None],
            "inchi_key": [first, second, None, None, "restricted", None],
            "cmap_name": "same",
            "compound_aliases": None,
        }
    )
    env = {
        "pd": pd,
        "np": np,
        "json": json,
        "downstream": downstream,
        "display": lambda value: None,
        "compound_annotation": annotation,
        "primary_perturbagen_ids": set(perts),
        "perturbagen_order": perts,
        "PRIMARY_PERTURBAGEN_COUNT": len(perts),
    }
    for cell in range(7, 17):
        run_cell(702, cell, env)
    mapping = env["perturbagen_structure_map"].set_index("pert_id")
    assert mapping.at["003", "exact_structure_id"] == "UNRESOLVED_SMILES::003"
    assert mapping.at["004", "exact_structure_id"] == "SMILES::123"
    assert mapping.at["005", "exact_structure_id"] == "UNKNOWN_PERT_ID::005"
    assert mapping.at["006", "exact_structure_id"] == "UNKNOWN_PERT_ID::006"
    assert mapping.at["001", "shared_connectivity"]
    assert (
        mapping.at["001", "exact_structure_id"]
        != mapping.at["002", "exact_structure_id"]
    )
    env["compound_annotation"] = pd.concat(
        [annotation, annotation.iloc[[0]].assign(inchi_key=second)]
    )
    run_cell(702, 8, env)
    with pytest.raises(RuntimeError, match="[Ii]nChIKey"):
        run_cell(702, 9, env)


def test_structure_direction_uses_available_score_denominator():
    env = {"np": np}
    run_cell(702, 20, env)
    for values, fraction, label, iqr in (
        ([np.nan, -0.25, 0.75], 0.5, "MIXED", 0.5),
        ([np.nan, -0.25], 1.0, "SINGLETON", np.nan),
        ([np.nan, np.nan], np.nan, "NOT_EVALUABLE", np.nan),
    ):
        assert env["summarize_direction"](values) == label
        np.testing.assert_equal(env["fraction_negative"](values), fraction)
        np.testing.assert_equal(
            env["quantile_if_replicated"](values, 0.75)
            - env["quantile_if_replicated"](values, 0.25),
            iqr,
        )


def test_preservation_stale_structure_keys_and_recovery(fixture_factory, monkeypatch):
    fixture, _ = prepare(fixture_factory, ("Z",))
    for number in (702, 703):
        locations = downstream.OUTPUT_LOCATIONS[number]
        map_key, *_, metadata_key = downstream.OUTPUT_IDS[number]
        publish_cell = 48 if number == 702 else 18
        valid = execute(number, fixture, publish=True)
        registry = fixture.paths.artifact_registry
        mapping_path = fixture.root / locations[map_key][1]
        metadata_path = fixture.root / locations[metadata_key][1]

        # Distinct historical bytes with the same keyed content and source lineage.
        alternate = (
            mapping_path.read_bytes().replace(b"\r\n", b"\n").replace(b"\n", b"\r\n")
        )
        assert alternate != mapping_path.read_bytes()
        mapping_path.write_bytes(alternate)
        fixture.registry = json.loads(registry.read_bytes())
        fixture.registry["artifacts"][map_key].update(
            sha256=calculate_sha256(mapping_path), size_bytes=len(alternate)
        )
        fixture.save_registry()
        historical_metadata = json.loads(metadata_path.read_bytes())
        historical_metadata["output_identities"][map_key] = downstream.identity_fields(
            fixture.registry["artifacts"][map_key]
        )
        rewrite(fixture, metadata_key, locations[metadata_key], historical_metadata)
        valid = execute(number, fixture, publish=True)
        assert mapping_path.read_bytes() == alternate
        assert (
            json.loads(metadata_path.read_bytes())["artifact_disposition"][map_key]
            == "preserved_authenticated_equivalent"
        )

        # Same keys and shape with different substantive content.
        stale = valid["candidates"][map_key].copy()
        col = "cmap_names_json" if number == 702 else "source_target_moa_pairs_json"
        stale.loc[stale.index[0], col] = "[]"
        rewrite(fixture, map_key, locations[map_key], stale)
        before = {p: p.read_bytes() for p in (registry, mapping_path, metadata_path)}
        env = execute(number, fixture)
        env["PUBLISH_STABLE_ARTIFACTS"] = True
        original_replace = Path.replace

        def fail_commit(self, target):
            if Path(target) == registry:
                raise OSError("synthetic commit fault")
            return original_replace(self, target)

        with monkeypatch.context() as patch:
            patch.setattr(Path, "replace", fail_commit)
            with pytest.raises(OSError, match="synthetic commit fault"):
                run_cell(number, publish_cell, env)
        assert {p: p.read_bytes() for p in before} == before

        def fail_restore(self, target):
            if self.suffix == ".restore":
                raise OSError("synthetic restoration fault")
            return fail_commit(self, target)

        # Save the expected bytes so the independent producer can also be tested.
        with monkeypatch.context() as patch:
            patch.setattr(Path, "replace", fail_restore)
            with pytest.raises(RuntimeError, match="Publication interrupted"):
                run_cell(number, publish_cell, env)
        directory = mapping_path.parent / f".{number}-publication-recovery"
        assert (directory / "previous" / "registry.json").read_bytes() == before[
            registry
        ]
        assert (directory / "candidate-identities.json").exists()
        with pytest.raises(ValueError, match="publication recovery required"):
            run_cell(number, publish_cell, env)
        # Simulate reviewed recovery in the disposable fixture only.
        from shutil import rmtree

        for key, (_, relative) in locations.items():
            path = fixture.root / relative
            copyfile(directory / "previous" / path.name, path)
        rmtree(directory)
        run_cell(number, publish_cell, env)
        assert (
            json.loads(metadata_path.read_bytes())["artifact_disposition"][map_key]
            == "reconstructed_after_verification"
        )
        if number == 702:
            data, _, programs, perturbagens, _, keys = downstream.load_703(
                fixture.root, registry
            )
            table = data[downstream.STRUCTURES]
            unexpected = table.copy()
            unexpected.loc[unexpected.index[-1], "exact_structure_id"] = "absent"
            for changed in (
                table.iloc[:-1],
                pd.concat([table.iloc[:-1], table.iloc[[0]]]),
                unexpected,
            ):
                with pytest.raises(ValueError, match="structure summary keys"):
                    downstream.validate_702_tables(
                        {**data, downstream.STRUCTURES: changed},
                        programs,
                        perturbagens,
                        keys,
                    )


@pytest.mark.parametrize("number", [702, 703])
def test_default_disabled_execution(number, monkeypatch):
    for option in ("RUN", "PUBLISH"):
        monkeypatch.delenv(f"PHASE7_{number}_{option}", raising=False)
    env = {}
    run_cell(number, 2, env)
    assert not env["RUN_ANALYSIS"] and not env["PUBLISH_STABLE_ARTIFACTS"]
    # Disabled execution stops before looking at the registry.
    env["Paths"] = None
    with pytest.raises(RuntimeError, match="unexecuted"):
        run_cell(number, 3, env)


def test_mechanism_mapped_structures_with_missing_medians():
    relations = pd.DataFrame(
        {
            "pert_id": ["A", "B", "C", "D"],
            "annotation_type": "MOA",
            "annotation_status": "ANNOTATED",
            "annotation_value": ["mixed", "mixed", "mixed", "absent"],
            "eligible_unique_structure": True,
            "exact_structure_id": ["SMILES::A", "SMILES::B", "SMILES::C", "SMILES::D"],
        }
    )
    structure_summary = pd.DataFrame(
        {
            "program_id": "Z",
            "exact_structure_id": relations["exact_structure_id"],
            "C_RL_median": [-0.6, np.nan, 0.2, np.nan],
            "C_RL_iqr": [np.nan] * 4,
            "n_pert_ids": 1,
            "n_available_pert_ids": [1, 0, 1, 0],
            "direction_concordance": [
                "SINGLETON",
                "NOT_EVALUABLE",
                "SINGLETON",
                "NOT_EVALUABLE",
            ],
        }
    )
    env = {
        "pd": pd,
        "np": np,
        "json": json,
        "PROGRAM_IDS": ["Z"],
        "mechanism_annotation_map": relations,
        "structure_summary": structure_summary,
        "json_sorted": lambda values: json.dumps(sorted(set(values))),
    }
    for cell in (9, 10, 11):
        run_cell(703, cell, env)
    summary = env["mechanism_summary"].set_index("moa")
    assert summary.at["mixed", "n_unique_structures"] == 3
    assert summary.at["mixed", "structure_evaluable_count"] == 2
    assert summary.at["mixed", "fraction_negative_structures"] == 0.5
    assert summary.at["mixed", "direction_concordance"] == "DISCORDANT"
    assert summary.at["mixed", "C_RL_median_across_structures"] == pytest.approx(-0.2)
    assert summary.at["mixed", "C_RL_iqr_across_structures"] == pytest.approx(0.4)
    assert summary.at["absent", "n_unique_structures"] == 1
    assert summary.at["absent", "structure_evaluable_count"] == 0
    assert summary.at["absent", "direction_concordance"] == "NOT_EVALUABLE"
    assert np.isnan(summary.at["absent", "C_RL_median_across_structures"])
    assert np.isnan(summary.at["absent", "fraction_negative_structures"])


def test_round_trip_csv_retains_identifier_and_missing_value_semantics():
    content = (
        b"program_id,pert_id,C_RL,annotation_value\n"
        b"NA,0001,-0.12345678901234566,NULL\n"
        b"None,0002,,\n"
    )
    restored = downstream.read_table(content, Path("synthetic.csv"), {"shape": [2, 4]})
    assert restored["program_id"].tolist() == ["NA", "None"]
    assert restored["pert_id"].tolist() == ["0001", "0002"]
    assert restored.at[0, "annotation_value"] == "NULL"
    assert restored.at[0, "C_RL"] == -0.12345678901234566
    assert pd.isna(restored.at[1, "C_RL"])
    assert pd.isna(restored.at[1, "annotation_value"])
