"""Staging and recoverable publication for analytical notebook bundles."""

import json
import os
import shutil
import weakref
from contextlib import ExitStack
from pathlib import Path
from tempfile import mkdtemp

import numpy as np
import pandas as pd

from pancancer_epigenetics.utils.artifact_registry import (
    _lock_artifact_registry,
    get_artifact,
    load_artifact_registry,
    refresh_notebook_artifacts,
    register_artifacts,
    resolve_artifact_path,
)
from pancancer_epigenetics.utils.file_checks import calculate_sha256


def verify_identity(path, record):
    if not path.is_file() or path.stat().st_size != record["size_bytes"]:
        raise ValueError(f"Missing file or incorrect registered size: {path}")
    if calculate_sha256(path) != record["sha256"]:
        raise ValueError(f"Incorrect registered SHA-256: {path}")


def declared_artifact(registry, artifact_id, producer, canonical_path, root):
    record = get_artifact(registry, artifact_id)
    if (
        record["producer"] != {"type": "notebook", "path": producer}
        or record["path"] != canonical_path.relative_to(root).as_posix()
        or resolve_artifact_path(registry, artifact_id, root) != canonical_path
    ):
        raise ValueError(f"Unexpected declaration for {artifact_id}")
    return record


def verify_shape(value, record, path):
    observed = None if isinstance(value, dict) else list(value.shape)
    if observed != record["shape"]:
        raise ValueError(f"Incorrect registered shape for {path}: {observed}")


def write_verified_json(path, value):
    path.write_text(
        json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    if json.loads(path.read_text(encoding="utf-8")) != value:
        raise ValueError(f"JSON round trip failed: {path}")


def write_verified_csv(path, table, *, sep=",", **options):
    table.to_csv(path, index=False, sep=sep, **options)
    dtypes = {}
    expected = table.copy(deep=False)
    for column in table:
        series = table[column]
        kind = pd.api.types.infer_dtype(series, skipna=True)
        if kind in {"string", "unicode"}:
            dtypes[column] = "string"
            # Empty text and missing values share the CSV's blank representation.
            expected[column] = series.astype("string").replace("", pd.NA)
        elif kind == "boolean":
            dtypes[column] = "boolean"
            expected[column] = series.astype("boolean")
        elif isinstance(series.dtype, pd.api.extensions.ExtensionDtype):
            dtypes[column] = series.dtype
    written = pd.read_csv(
        path,
        sep=sep,
        dtype=dtypes,
        keep_default_na=False,
        na_values=[""],
        low_memory=False,
        float_precision="round_trip",
    )
    pd.testing.assert_frame_equal(
        written, expected, check_dtype=False, check_exact=True
    )
    return written


class Reconstruction:
    """Publish a validated bundle with a journal that survives kernel termination."""

    def __init__(self, notebook, setting, registry_path, root, *, phase=2):
        if setting is not None and os.environ.get(setting) != "1":
            raise PermissionError(f"Set {setting}=1 before starting the kernel.")
        self.notebook = notebook
        self.registry_path = registry_path
        self.root = root
        self.journal = self.journal_path(registry_path, notebook)
        self.candidates = {}
        self.candidate_prefix = f".phase{phase}-{Path(notebook).stem[:3]}-candidate-"
        self.staging_parents = set()
        lock = ExitStack()
        lock.enter_context(_lock_artifact_registry(self.journal))
        self.release_lock = weakref.finalize(self, lock.close)
        try:
            self._recover()
        except BaseException:
            self.release_lock()
            raise

    @staticmethod
    def journal_path(registry_path, notebook):
        return registry_path.with_name(f".{Path(notebook).stem}.publication.json")

    def stage(self, final):
        if not self.release_lock.alive:
            raise RuntimeError(
                "Start a new notebook kernel to reconstruct this bundle."
            )
        if not final.is_relative_to(self.root) or final.resolve() != final:
            raise ValueError(f"Noncanonical reconstruction output: {final}")
        if final not in self.candidates:
            parent = final.parent
            if parent not in self.staging_parents:
                parent.mkdir(exist_ok=True, parents=True)
                # The producer lock prevents a restart from deleting an active candidate.
                for abandoned in parent.glob(f"{self.candidate_prefix}*"):
                    if (
                        abandoned.is_dir()
                        and not abandoned.is_symlink()
                        and abandoned.resolve().parent == parent.resolve()
                    ):
                        shutil.rmtree(abandoned)
                self.staging_parents.add(parent)
            directory = Path(mkdtemp(prefix=self.candidate_prefix, dir=parent))
            self.candidates[final] = directory / final.name
        return self.candidates[final]

    def _recover(self):
        if not self.journal.exists():
            return
        state = json.loads(self.journal.read_text(encoding="utf-8"))
        # A prepared publication is rolled back even if registry refresh already ran.
        if not state["committed"]:
            closure = state["files"][-1]
            if Path(closure["backup"]).exists() or not closure["existed"]:
                Path(closure["final"]).unlink(missing_ok=True)
            for record in state["files"]:
                final, backup = Path(record["final"]), Path(record["backup"])
                if backup.exists():
                    backup.replace(final)
                elif not record["existed"]:
                    final.unlink(missing_ok=True)
            registry = load_artifact_registry(self.registry_path)
            previous = state["registry"]
            if any(get_artifact(registry, key) != old for key, old in previous.items()):
                register_artifacts(previous, registry_path=self.registry_path)
        for record in state["files"]:
            backup = Path(record["backup"])
            backup.unlink(missing_ok=True)
            candidate = Path(record["candidate"])
            candidate.unlink(missing_ok=True)
            if candidate.parent.exists():
                candidate.parent.rmdir()
        self.journal.unlink()

    def _write_journal(self, state):
        temporary = self.journal.with_suffix(".tmp")
        with temporary.open("w", encoding="utf-8") as file:
            json.dump(state, file)
            file.flush()
            os.fsync(file.fileno())
        temporary.replace(self.journal)

    def publish(
        self,
        outputs,
        *,
        identities,
        companions=(),
        companion_identities=None,
        validate_closure=None,
    ):
        """Publish candidates in staging order, with the consumer handoff last."""
        if not self.release_lock.alive:
            raise RuntimeError("Start a new notebook kernel to publish this bundle.")
        try:
            registry = load_artifact_registry(self.registry_path)
            previous = {
                key: record
                for key, record in registry["artifacts"].items()
                if record["producer"].get("path") == self.notebook
            }
            expected = {
                final: declared_artifact(registry, key, self.notebook, final, self.root)
                for key, (final, _) in outputs.items()
            }
            if previous.keys() != outputs.keys() or len(expected) != len(outputs):
                raise ValueError(
                    "Candidate bundle differs from the declared output set."
                )
            if self.candidates.keys() != expected.keys() | set(companions):
                raise ValueError(
                    "The complete output and companion bundle must be staged."
                )
            if identities.keys() != expected.keys():
                raise ValueError(
                    "Every registered output must have a validated candidate identity."
                )
            if companion_identities is not None and companion_identities.keys() != set(
                companions
            ):
                raise ValueError("Every companion must have a validated identity.")
            files = []
            for final, candidate in self.candidates.items():
                if not candidate.is_file():
                    raise FileNotFoundError(f"Missing validated candidate: {candidate}")
                if final.exists() and not final.is_file():
                    raise ValueError(f"Output path is not a file: {final}")
                files.append(
                    {
                        "final": str(final),
                        "candidate": str(candidate),
                        "backup": str(candidate.parent / "previous"),
                        "existed": final.exists(),
                    }
                )
            state = {"files": files, "registry": previous, "committed": False}
            self._write_journal(state)
            try:
                # Withdraw the closure file first. Restore it last during rollback.
                for record in reversed(files):
                    if record["existed"]:
                        Path(record["final"]).replace(record["backup"])
                for final, candidate in self.candidates.items():
                    candidate.replace(final)
                count = refresh_notebook_artifacts(
                    self.notebook,
                    {final: shape for final, shape in outputs.values()},
                    registry_path=self.registry_path,
                    root=self.root,
                    require_unchanged=False,
                )
                current = load_artifact_registry(self.registry_path)
                if count != len(outputs):
                    raise ValueError("Unexpected registry refresh count.")
                for key, (final, shape) in outputs.items():
                    record = declared_artifact(
                        current, key, self.notebook, final, self.root
                    )
                    if record["shape"] != (None if shape is None else list(shape)):
                        raise ValueError(f"Incorrect published shape for {key}")
                    if any(
                        record[field] != identities[final][field]
                        for field in ("size_bytes", "sha256")
                    ):
                        raise ValueError(
                            f"Published identity differs from candidate: {key}"
                        )
                    verify_identity(final, record)
                for final, record in (companion_identities or {}).items():
                    verify_identity(final, record)
                if validate_closure is not None:
                    validate_closure()
                state["committed"] = True
                self._write_journal(state)
            except BaseException:
                try:
                    self._recover()
                except Exception as recovery_error:
                    raise RuntimeError(
                        f"Publication recovery is pending at {self.journal}. "
                        "Restart this authorized notebook to retry recovery."
                    ) from recovery_error
                raise
            self._recover()
            return count
        finally:
            self.release_lock()


def validate_matrix(matrix, shape, dtype):
    if matrix.shape != shape or matrix.dtype != dtype or not matrix.flags.f_contiguous:
        raise ValueError(f"Invalid matrix layout: {matrix.shape}, {matrix.dtype}")


def matrix_axis_digest(table, columns):
    from hashlib import sha256

    return sha256(
        table[columns].to_csv(index=False, lineterminator="\n").encode()
    ).hexdigest()
