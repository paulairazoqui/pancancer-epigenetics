"""Synthetic reconstruction and fault injection at the Phase 7 notebook boundaries."""

import json
from pathlib import Path

import pandas as pd
import pytest

from pancancer_epigenetics import publication_transaction as tx

from pancancer_epigenetics import phase7_connectivity as connectivity
from pancancer_epigenetics import phase7_downstream as downstream
from pancancer_epigenetics import phase7_execution as execution
from pancancer_epigenetics import phase7_publication as publication
from test_notebook_700_execution import run_cell as run_700_cell, setup_notebook
from test_notebook_701_execution import fixture_factory, run_cell as run_701_cell
from test_notebook_702_703_execution import execute, prepare, run_cell


def verify_historical_reconstruction(fixture, number, locations, publish):
    registry = fixture.paths.artifact_registry
    outputs = {key: fixture.root / relative for key, (_, relative) in locations.items()}
    for history in ("absent", "partial", "mismatched"):
        if history == "absent":
            for path in outputs.values():
                path.unlink(missing_ok=True)
        elif history == "partial":
            next(iter(outputs.values())).unlink()
        else:
            for key, path in outputs.items():
                data = path.read_bytes() if path.exists() else b""
                # Exercise both size and same-size SHA-256 mismatches.
                path.write_bytes(
                    bytes([data[0] ^ 1]) + data[1:] if data else key.encode()
                )
        before = {
            key: path.read_bytes() if path.exists() else None
            for key, path in outputs.items()
        }
        prior_registry = registry.read_bytes()
        publish()
        current = json.loads(registry.read_bytes())["artifacts"]
        execution.require_identities(
            {key: current[key] for key in outputs}, fixture.root
        )
        history_root = (
            next(iter(outputs.values())).parent / f"{number}_publication_history"
        )
        manifests = []
        for archive in history_root.iterdir():
            manifest = archive / "historical-identities.json"
            if (
                manifest.is_file()
                and (archive / "registry.json").read_bytes() == prior_registry
            ):
                manifests.append((archive, json.loads(manifest.read_bytes())))
        expected = {
            key: (
                "absent"
                if content is None
                else (
                    "identity_mismatch" if history == "mismatched" else "authenticated"
                )
            )
            for key, content in before.items()
        }
        archive, status = next(
            (archive, states)
            for archive, states in manifests
            if {key: record["state"] for key, record in states.items()} == expected
        )
        for key, path in outputs.items():
            evidence = archive / path.name
            if before[key] is None:
                assert not evidence.exists()
                assert status[key]["identity"] is None
            else:
                assert evidence.read_bytes() == before[key]


def test_700_rebuilds_without_historical_specification(setup_notebook):
    fixture = setup_notebook()
    for key in execution.OUTPUT_IDS:
        fixture.files[key].unlink()
    env = fixture.run(benchmark=True, authorize=True)
    verify_historical_reconstruction(
        fixture, 700, execution.OUTPUT_LOCATIONS, lambda: run_700_cell(env, 63)
    )
    metadata = json.loads(fixture.files[execution.METADATA_ID].read_bytes())
    assert (
        metadata["execution_fingerprint"]
        == env["benchmark_report"]["execution_fingerprint"]
    )


def test_701_702_703_rebuild_independently_and_publish_empty(fixture_factory):
    fixture, env = prepare(fixture_factory, ("Z",), all_missing=True)

    for locations in downstream.OUTPUT_LOCATIONS.values():
        for _, relative in locations.values():
            (fixture.root / relative).unlink()
    verify_historical_reconstruction(
        fixture, 701, connectivity.OUTPUT_LOCATIONS, lambda: run_701_cell(env, 77)
    )
    for number in (702, 703):
        notebook = execute(number, fixture)
        notebook["PUBLISH_STABLE_ARTIFACTS"] = True
        cell = 48 if number == 702 else 18
        verify_historical_reconstruction(
            fixture,
            number,
            downstream.OUTPUT_LOCATIONS[number],
            lambda: run_cell(number, cell, notebook),
        )
    summary = fixture.root / downstream.OUTPUT_LOCATIONS[703][downstream.MECHANISMS][1]
    actual = pd.read_parquet(summary)
    assert actual.empty
    assert list(actual.columns) == list(
        notebook["candidates"][downstream.MECHANISMS].columns
    )


@pytest.mark.parametrize("fault", ["output", "registry", "postcommit", "rollback"])
def test_700_mixed_state_rollback_and_recovery(setup_notebook, monkeypatch, fault):
    fixture = setup_notebook()
    env = fixture.run(benchmark=True, authorize=True)
    registry = fixture.paths.artifact_registry
    absent = fixture.files[execution.QUERY_ID]
    absent.unlink()
    mismatched = fixture.files[execution.STRATA_ID]
    mismatched.write_bytes(b"unverified previous bytes")
    paths = [fixture.files[key] for key in execution.OUTPUT_IDS]
    before = {
        path: (path.read_bytes() if path.exists() else None)
        for path in [registry, *paths]
    }
    replace = tx.promote

    def fail(source, target, displaced):
        if fault == "output" and target == paths[-1] and source.name == target.name:
            raise OSError("controlled failure")
        if target == registry:
            # Only the initial registry replacement; rollback uses the previous bytes.
            if source.read_bytes() != before[registry]:
                assert all(path.exists() for path in paths)
                assert registry.read_bytes() == before[registry]
                if fault == "postcommit":
                    replace(source, target, displaced)
                raise OSError("controlled failure")
        if fault == "rollback" and target == mismatched and source.suffix == ".bak":
            raise OSError("controlled failure")
        return replace(source, target, displaced)

    with monkeypatch.context() as patch:
        patch.setattr(tx, "promote", fail)
        error = RuntimeError if fault == "rollback" else OSError
        with pytest.raises(error, match="recovery files|controlled failure"):
            run_700_cell(env, 63)
    journal = publication.recovery_path(fixture.root, 700)
    if fault == "rollback":
        assert (journal / "state.json").is_file()
        assert (journal / "previous" / mismatched.name).read_bytes() == before[
            mismatched
        ]
        with pytest.raises(RuntimeError, match="publication recovery"):
            run_700_cell(env, 63)
        with pytest.raises(RuntimeError, match="publication recovery"):
            connectivity.load_handoff(
                fixture.root, registry, fixture.paths.raw_data_registry
            )
        kwargs = dict(
            root=fixture.root,
            registry_path=registry,
            raw_registry_path=fixture.paths.raw_data_registry,
        )
        with pytest.raises(PermissionError):
            publication.recover_publication(700, authorized=False, **kwargs)
        publication.recover_publication(700, authorized=True, **kwargs)
    assert not journal.exists()
    assert {
        path: (path.read_bytes() if path.exists() else None) for path in before
    } == before
    run_700_cell(env, 63)
    assert absent.is_file()


@pytest.mark.parametrize("originally_present", [True, False])
def test_700_rollback_rejects_unknown_destination(
    setup_notebook, monkeypatch, originally_present
):
    fixture = setup_notebook()
    env = fixture.run(benchmark=True, authorize=True)
    registry = fixture.paths.artifact_registry
    paths = {key: fixture.files[key] for key in execution.OUTPUT_IDS}
    key = execution.QUERY_ID
    destination = paths[key]
    if not originally_present:
        destination.unlink()
    before = {path: path.read_bytes() for path in paths.values() if path.exists()}
    registry_before = registry.read_bytes()
    unknown = b"unrecognized bytes written during publication"
    replaced = {}
    original_replace = tx.promote

    def inject_unknown(source, target, displaced):
        if target == registry:
            destination.write_bytes(unknown)
            replaced.update({path: path.read_bytes() for path in paths.values()})
            raise OSError("synthetic registry commit failure")
        return original_replace(source, target, displaced)

    with monkeypatch.context() as patch:
        patch.setattr(tx, "promote", inject_unknown)
        with pytest.raises(RuntimeError, match="recovery files") as failure:
            run_700_cell(env, 63)
    assert (
        str(failure.value.__cause__) == f"Blocked by foreign or missing destination: {destination}"
    )
    assert replaced[destination] == unknown
    assert any(replaced[path] != before[path] for path in before)
    assert {path: path.read_bytes() for path in paths.values()} == replaced
    assert registry.read_bytes() == registry_before

    recovery = publication.recovery_path(fixture.root, 700)
    evidence = {
        path: path.read_bytes() for path in recovery.rglob("*") if path.is_file()
    }
    assert recovery / "state.json" in evidence
    assert recovery / "candidate-registry.json" in evidence
    assert evidence[recovery / "previous" / "registry.json"] == registry_before
    for path in paths.values():
        assert evidence.get(recovery / "previous" / path.name) == before.get(path)
    with pytest.raises(ValueError, match="Blocked by foreign or missing destination"):
        publication.recover_publication(
            700,
            authorized=True,
            root=fixture.root,
            registry_path=registry,
            raw_registry_path=fixture.paths.raw_data_registry,
        )
    with pytest.raises(RuntimeError, match="publication recovery required"):
        run_700_cell(env, 63)
    assert {path: path.read_bytes() for path in paths.values()} == replaced
    assert {path: path.read_bytes() for path in evidence} == evidence


@pytest.mark.parametrize(
    "fault",
    [
        "missing upstream",
        "dependencies",
        "role",
        "incomplete",
        "changed registry",
        "changed upstream",
    ],
)
def test_700_rejects_invalid_publication(setup_notebook, monkeypatch, fault):
    fixture = setup_notebook()
    env = fixture.run(benchmark=True, authorize=True)
    registry = fixture.paths.artifact_registry
    if fault == "missing upstream":
        fixture.files[execution.ROBUSTNESS_ID].unlink()
    elif fault in {"dependencies", "role"}:
        entry = fixture.registry["artifacts"][execution.QUERY_ID]
        entry.update(inputs=[] if fault == "dependencies" else entry["inputs"])
        if fault == "role":
            entry["artifact_role"] = "data"
        fixture.save_registry()
    elif fault == "incomplete":
        env["candidates"].pop(execution.STRATA_ID)
    else:
        stage = execution._stage_candidate

        def mutate(*args, **kwargs):
            result = stage(*args, **kwargs)
            if fault == "changed registry":
                registry.write_bytes(registry.read_bytes() + b" ")
            else:
                fixture.files[execution.ROBUSTNESS_ID].write_bytes(b"changed")
            return result

        monkeypatch.setattr(execution, "_stage_candidate", mutate)
    outputs = [fixture.files[key] for key in execution.OUTPUT_IDS]
    before = [path.read_bytes() for path in outputs]
    with pytest.raises(
        ValueError, match="missing|dependencies|role|complete|changed|size_mismatch"
    ):
        run_700_cell(env, 63)
    assert [path.read_bytes() for path in outputs] == before
