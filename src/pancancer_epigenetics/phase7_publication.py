"""Registry-last publication and recovery for the four Phase 7 producers."""

import hashlib
import json
import os
from contextlib import contextmanager
from pathlib import Path
from shutil import copyfile, copytree, rmtree
from tempfile import NamedTemporaryFile
from uuid import uuid4

from pancancer_epigenetics.utils.artifact_registry import (
    _lock_artifact_registry,
    validate_artifact_registry,
)
from pancancer_epigenetics.utils.file_checks import calculate_sha256
from pancancer_epigenetics.utils.raw_data_registry import load_raw_data_registry

OUTPUT_DIR = "data/processed/perturbational_hypotheses"


def recovery_path(root, number):
    return root / OUTPUT_DIR / f".{number}-publication-recovery"


def require_clear(root, registry_path, number):
    recovery = recovery_path(root, number)
    legacy = registry_path.with_name(".700-publication-registry")
    if recovery.exists() or (number == 700 and legacy.exists()):
        error = RuntimeError if number == 700 else ValueError
        raise error(f"Notebook {number} publication recovery required: {recovery}")


def _identity(path):
    if path.is_symlink():
        raise ValueError(f"Expected a regular publication file: {path}")
    if not path.exists():
        return None
    if not path.is_file():
        raise ValueError(f"Expected a regular publication file: {path}")
    return {"size_bytes": path.stat().st_size, "sha256": calculate_sha256(path)}


def _matches(path, record):
    return _identity(path) == (
        None if record is None else {k: record[k] for k in ("size_bytes", "sha256")}
    )


def _sync(path):
    with path.open("r+b") as handle:
        os.fsync(handle.fileno())


def _write_json(path, data):
    path.write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    _sync(path)


def _replace_from(source, target):
    # The temporary file and target share a filesystem even when data and config do not.
    with NamedTemporaryFile(
        dir=target.parent, prefix=f".{target.name}.", suffix=".restore", delete=False
    ) as handle:
        temporary = Path(handle.name)
    try:
        copyfile(source, temporary)
        _sync(temporary)
        temporary.replace(target)
    finally:
        temporary.unlink(missing_ok=True)


def _load(path, raw_registry):
    return validate_artifact_registry(json.loads(path.read_bytes()), raw_registry)


def check_declarations(entries, paths, approved, legacy):
    if set(paths) != set(approved) or set(paths) != set(legacy):
        raise ValueError("Incomplete Phase 7 output declarations")
    for key, path in paths.items():
        entry = entries[key]
        metadata = path.suffix == ".json"
        if (
            entry["phase"] != 7
            or entry["artifact_role"] != ("metadata" if metadata else "handoff")
            or (entry["shape"] is None if not metadata else entry["shape"] is not None)
            or (not metadata and len(entry["shape"]) != 2)
        ):
            raise ValueError(f"Incompatible Phase 7 role or shape declaration: {key}")
        order = lambda refs: sorted(json.dumps(ref, sort_keys=True) for ref in refs)
        if order(entry["inputs"]) not in (order(approved[key]), order(legacy[key])):
            raise ValueError(f"Incompatible Phase 7 dependencies: {key}")


def references(*keys):
    return [{"type": "artifact", "artifact_id": key} for key in keys]


def read_optional(reader, backup, entry):
    """Ignore unusable historical content when evaluating optional retention."""
    content = backup.read_bytes()
    try:
        return reader(content, backup, entry)
    except (ValueError, TypeError):
        return None


class Publication:
    """Stage one producer under the registry lock and journal its previous state."""

    def __init__(self, root, number, registry_path, raw_registry_path, locations):
        self.root = root
        self.number = number
        self.registry_path = registry_path
        self.raw_registry_path = raw_registry_path
        self.raw_bytes = raw_registry_path.read_bytes()
        self.raw_registry = load_raw_data_registry(raw_registry_path)
        self.registry_bytes = registry_path.read_bytes()
        self.registry = validate_artifact_registry(
            json.loads(self.registry_bytes), self.raw_registry
        )
        self.entries = self.registry["artifacts"]
        self.directory = recovery_path(root, number)
        self.previous = self.directory / "previous"
        self.candidate_registry = self.directory / "candidate-registry.json"
        self.journal = self.directory / "state.json"
        self.paths = self._declared_paths(locations)
        self.staged = {
            key: self.directory / "candidate" / self.entries[key]["path"]
            for key in self.paths
        }
        self.prior = {}

    def _declared_paths(self, locations):
        producer = next(iter(locations.values()))[0]
        if set(locations) != {
            key
            for key, entry in self.entries.items()
            if entry["producer"].get("path") == producer
        }:
            raise ValueError(f"Unexpected Notebook {self.number} producer registration")
        paths = {}
        for key, (notebook, relative) in locations.items():
            entry = self.entries[key]
            path = self.root.resolve() / relative
            if (
                entry["path"] != relative
                or entry["producer"] != {"type": "notebook", "path": notebook}
                or path.resolve() != path
                or path.is_symlink()
            ):
                raise ValueError(f"Unexpected registered producer or path for {key}")
            paths[key] = path
        return paths

    @contextmanager
    def stage(self):
        self.directory.mkdir(parents=True)
        try:
            self.previous.mkdir()
            snapshot = self.previous / "registry.json"
            snapshot.write_bytes(self.registry_bytes)
            _sync(snapshot)
            for key, path in self.paths.items():
                self.staged[key].parent.mkdir(parents=True, exist_ok=True)
                actual = _identity(path)
                state = "absent"
                if actual is not None:
                    backup = self.previous / path.name
                    copyfile(path, backup)
                    _sync(backup)
                    if not _matches(backup, actual) or not _matches(path, actual):
                        raise ValueError(
                            f"Historical file changed during snapshot: {key}"
                        )
                    state = (
                        "authenticated"
                        if _matches(backup, self.entries[key])
                        else "identity_mismatch"
                    )
                self.prior[key] = {"state": state, "identity": actual}
            yield
        finally:
            # A prepared journal is retained unless publication or rollback closes it.
            if not self.journal.exists():
                rmtree(self.directory)

    def authenticated_backup(self, key):
        if self.prior[key]["state"] == "authenticated":
            return self.previous / self.paths[key].name
        return None

    def _archive(self):
        manifest = self.previous / "historical-identities.json"
        _write_json(manifest, self.prior)
        complete = all(
            record["state"] == "authenticated" for record in self.prior.values()
        )
        archive_id = hashlib.sha256(self.registry_bytes).hexdigest()
        if not complete:
            archive_id += "-" + calculate_sha256(manifest)
        archive = (
            self.directory.parent / f"{self.number}_publication_history" / archive_id
        )

        def matches_history(directory):
            saved_registry = directory / "registry.json"
            saved_manifest = directory / manifest.name
            return (
                saved_registry.is_file()
                and saved_registry.read_bytes() == self.registry_bytes
                and all(
                    _matches(directory / path.name, self.prior[key]["identity"])
                    for key, path in self.paths.items()
                )
                and (
                    complete
                    and not saved_manifest.exists()
                    or saved_manifest.is_file()
                    and saved_manifest.read_bytes() == manifest.read_bytes()
                )
            )

        if archive.exists() and not matches_history(archive):
            # Preserve conflicting archival evidence alongside this observed snapshot.
            archive = archive.with_name(f"{archive_id}-{uuid4().hex}")
        if not archive.exists():
            staged_archive = self.directory / "archive"
            copytree(self.previous, staged_archive)
            for path in staged_archive.iterdir():
                _sync(path)
            archive.parent.mkdir(exist_ok=True)
            staged_archive.rename(archive)
        if not matches_history(archive):
            raise ValueError(f"Publication history evidence differs: {archive}")

    def _verify_baseline(self):
        if self.registry_path.read_bytes() != self.registry_bytes:
            raise ValueError("Live registry changed during publication")
        if self.raw_registry_path.read_bytes() != self.raw_bytes:
            raise ValueError("Raw registry changed during publication")

    def commit(self, identities, verify_inputs, *, retain=()):
        if identities.keys() != self.paths.keys():
            raise ValueError("Incomplete staged identities")
        for key, path in self.staged.items():
            if not _matches(path, identities[key]):
                raise ValueError(f"Staged candidate identity differs: {key}")
            _sync(path)
        final = {**self.registry, "artifacts": {**self.entries, **identities}}
        validate_artifact_registry(final, self.raw_registry)
        _write_json(self.candidate_registry, final)
        if _load(self.candidate_registry, self.raw_registry) != final:
            raise ValueError("Staged registry differs from candidate declarations")
        _write_json(self.directory / "candidate-identities.json", identities)
        self._archive()
        verify_inputs()
        self._verify_baseline()
        if any(
            not _matches(path, self.prior[key]["identity"])
            for key, path in self.paths.items()
        ):
            raise ValueError("Historical destinations changed during staging")
        state = {
            "schema_version": 1,
            "registry_before": hashlib.sha256(self.registry_bytes).hexdigest(),
            "registry_after": calculate_sha256(self.candidate_registry),
            "outputs": self.prior,
        }
        temporary = self.journal.with_suffix(".tmp")
        _write_json(temporary, state)
        temporary.replace(self.journal)
        attempted = []
        try:
            for key, path in self.paths.items():
                if key not in retain:
                    attempted.append(key)
                    self.staged[key].replace(path)
            if any(
                not _matches(path, identities[key]) for key, path in self.paths.items()
            ):
                raise ValueError("Final files differ from staged identities")
            verify_inputs()
            self._verify_baseline()
            _replace_from(self.candidate_registry, self.registry_path)
            if _load(self.registry_path, self.raw_registry) != final or any(
                not _matches(path, identities[key]) for key, path in self.paths.items()
            ):
                raise ValueError("Published registry or artifact identities differ")
        except BaseException:
            try:
                self._rollback(state, attempted)
            except BaseException as error:
                raise RuntimeError(
                    f"Publication interrupted; recovery files are in {self.directory}"
                ) from error
            raise
        self.journal.unlink()

    def _rollback(self, state, keys):
        snapshot = self.previous / "registry.json"
        if (
            calculate_sha256(snapshot) != state["registry_before"]
            or calculate_sha256(self.candidate_registry) != state["registry_after"]
            or calculate_sha256(self.registry_path)
            not in (state["registry_before"], state["registry_after"])
        ):
            raise ValueError("Registry recovery evidence differs from the journal")
        candidate = _load(self.candidate_registry, self.raw_registry)["artifacts"]
        for key, path in self.paths.items():
            if not (
                _matches(path, state["outputs"][key]["identity"])
                or _matches(path, candidate[key])
            ):
                raise ValueError(f"Destination changed since publication: {key}")
        for key, record in state["outputs"].items():
            if not _matches(self.previous / self.paths[key].name, record["identity"]):
                raise ValueError(f"Backup differs from recovery journal: {key}")
        for key in reversed(keys):
            path = self.paths[key]
            if state["outputs"][key]["identity"] is None:
                path.unlink(missing_ok=True)
            else:
                _replace_from(self.previous / path.name, path)
        if any(
            not _matches(path, state["outputs"][key]["identity"])
            for key, path in self.paths.items()
        ):
            raise ValueError("Restored files differ from recovery journal")
        if self.registry_path.read_bytes() != snapshot.read_bytes():
            _replace_from(snapshot, self.registry_path)
        if self.registry_path.read_bytes() != snapshot.read_bytes():
            raise ValueError("Prior registry could not be restored")
        self.journal.unlink()


def recover_publication(number, *, authorized, root, registry_path, raw_registry_path):
    """Roll back a prepared Phase 7 publication after explicit operator approval."""
    if authorized is not True:
        raise PermissionError("Explicit Phase 7 recovery authorization is required")
    from pancancer_epigenetics import (
        phase7_connectivity,
        phase7_downstream,
        phase7_execution,
    )

    locations = {
        700: phase7_execution.OUTPUT_LOCATIONS,
        701: phase7_connectivity.OUTPUT_LOCATIONS,
        **phase7_downstream.OUTPUT_LOCATIONS,
    }[number]
    with _lock_artifact_registry(registry_path):
        transaction = Publication(
            root, number, registry_path, raw_registry_path, locations
        )
        state = json.loads(transaction.journal.read_bytes())
        if state["schema_version"] != 1 or state["outputs"].keys() != locations.keys():
            raise ValueError("Unexpected Phase 7 recovery journal")
        transaction._rollback(state, list(transaction.paths))
        rmtree(transaction.directory)
