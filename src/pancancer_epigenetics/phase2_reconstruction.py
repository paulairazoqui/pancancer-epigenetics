"""Staging and recoverable publication for analytical notebook bundles."""

import json
import os
from uuid import uuid4
import weakref
from contextlib import ExitStack
from pathlib import Path
from tempfile import mkdtemp

import numpy as np
import pandas as pd

from pancancer_epigenetics import publication_transaction as transaction
from pancancer_epigenetics.utils.artifact_registry import (
    _lock_artifact_registry,
    get_artifact,
    load_artifact_registry,
    validate_artifact_registry,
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
            with _lock_artifact_registry(self.registry_path):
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
                self.staging_parents.add(parent)
            directory = Path(mkdtemp(prefix=self.candidate_prefix, dir=parent))
            self.candidates[final] = directory / final.name
            from .fresh_lifecycle import track_stage
            track_stage(self.candidates[final])
        return self.candidates[final]

    def _recover(self):
        transaction.recover(self.journal, self.root, self.registry_path)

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
            with _lock_artifact_registry(self.registry_path):
                return self._publish(
                    outputs,
                    identities,
                    companions,
                    companion_identities,
                    validate_closure,
                )
        finally:
            self.release_lock()

    def _publish(
        self, outputs, identities, companions, companion_identities, validate_closure
    ):
        baseline = transaction.identity(self.registry_path)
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
            raise ValueError("Candidate bundle differs from the declared output set.")
        if self.candidates.keys() != expected.keys() | set(companions):
            raise ValueError("The complete output and companion bundle must be staged.")
        if identities.keys() != expected.keys():
            raise ValueError(
                "Every registered output must have a validated candidate identity."
            )
        if companion_identities is not None and companion_identities.keys() != set(
            companions
        ):
            raise ValueError("Every companion must have a validated identity.")
        entries = registry["artifacts"].copy()
        for key, (final, shape) in outputs.items():
            entries[key] = {
                **entries[key],
                "shape": None if shape is None else list(shape),
                **{
                    field: identities[final][field]
                    for field in ("size_bytes", "sha256")
                },
            }
        proposed = validate_artifact_registry({**registry, "artifacts": entries})
        staged = self.registry_path.with_name(f".{uuid4().hex}.registry")
        with staged.open("x", encoding="utf-8") as stream:
            json.dump(proposed, stream, indent=2, ensure_ascii=False, allow_nan=False)
            stream.write("\n")
        expected_hashes = {}
        for final, candidate in self.candidates.items():
            record = identities.get(final, (companion_identities or {}).get(final))
            if record is not None:
                verify_identity(candidate, record)
            expected_hashes[final] = (
                calculate_sha256(candidate) if record is None else record["sha256"]
            )
        if load_artifact_registry(staged) != proposed:
            raise ValueError("Invalid proposed registry")
        expected_hashes[self.registry_path] = calculate_sha256(staged)
        state = transaction.prepare(
            self.journal,
            self.root,
            self.registry_path,
            {**self.candidates, self.registry_path: staged},
            expected_hashes,
            retain={
                p
                for p in self.candidates
                if p == self.root / "config/raw_data_registry.json"
                and p.is_file()
                and calculate_sha256(p) == expected_hashes[p]
            },
        )

        def validate():
            if load_artifact_registry(self.registry_path) != proposed:
                raise ValueError("Registry changed during publication")
            for key, (final, _) in outputs.items():
                verify_identity(final, entries[key])
            if validate_closure is not None:
                validate_closure()

        try:
            if state["files"][-1]["old"] != baseline:
                raise ValueError("Registry changed before publication")
            transaction.publish(self.journal, state, lambda: None, validate)
        except BaseException:
            try:
                self._recover()
            except Exception as recovery_error:
                raise RuntimeError(
                    f"Publication recovery is pending at {self.journal}."
                ) from recovery_error
            raise
        self._recover()
        for final, candidate in self.candidates.items():
            if (
                candidate.exists()
                and calculate_sha256(candidate) == expected_hashes[final]
            ):
                candidate.unlink()
            if not any(candidate.parent.iterdir()):
                candidate.parent.rmdir()
        return len(outputs)


def validate_matrix(matrix, shape, dtype):
    if matrix.shape != shape or matrix.dtype != dtype or not matrix.flags.f_contiguous:
        raise ValueError(f"Invalid matrix layout: {matrix.shape}, {matrix.dtype}")


def matrix_axis_digest(table, columns):
    from hashlib import sha256

    return sha256(
        table[columns].to_csv(index=False, lineterminator="\n").encode()
    ).hexdigest()
