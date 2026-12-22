"""Local, execution-specific evidence for Notebook 800."""

import hashlib
import json
import os
import platform
import re
import tempfile
from contextlib import contextmanager
from io import BytesIO
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

from pancancer_epigenetics.notebook_800_inputs import (
    UNIVERSE,
    canonical_path,
    csv_bytes,
    h5_matrix,
)

NOTEBOOK = "notebooks/phase8_orthogonal_validation/800_external_bulk_cohorts.ipynb"
SCRIPT = "scripts/r/800_cptac3_tmm_logcpm.R"
CONTRACT = "docs/contracts/phase8/NOTEBOOK_800_CPTAC3_EXTERNAL_TRANSCRIPTOMIC_REPLICATION_CONTRACT.md"
IMPLEMENTATION = (
    NOTEBOOK,
    SCRIPT,
    CONTRACT,
    "config/r_locations.json",
    "scripts/r/runtime_identity.R",
    "src/pancancer_epigenetics/r_launcher.py",
    "src/pancancer_epigenetics/phase4_handoff.py",
    "src/pancancer_epigenetics/notebook_800_inputs.py",
    "src/pancancer_epigenetics/notebook_800_execution.py",
    "src/pancancer_epigenetics/notebook_113.py",
    "src/pancancer_epigenetics/analysis_parameters.py",
    "src/pancancer_epigenetics/utils/artifact_registry.py",
    "src/pancancer_epigenetics/utils/file_checks.py",
    "src/pancancer_epigenetics/utils/paths.py",
)
NORMALIZATION = {
    "representation": "unstranded",
    "reference": "broad_protein_coding",
    "filter": "filterByExpr",
    "group": "tcga_lineage",
    "filter_defaults": {
        "min.count": 10,
        "min.total.count": 15,
        "large.n": 10,
        "min.prop": 0.7,
    },
    "keep_lib_sizes": False,
    "method": "TMM",
    "log": True,
    "prior_count": 2,
    "output": "all_frozen_genes",
}
PREPARED_FILES = ("counts.h5", "genes.csv", "samples.csv", "frozen_reference.csv")
NORMALIZED_FILES = ("logcpm.h5", "axes.csv", "factors.csv", "session.txt")
STATISTICS = (
    "T",
    "Delta_M",
    "signed_median_tcga",
    "signed_median_cptac",
    "signed_mean_tcga",
    "signed_mean_cptac",
)
RESULT_COLUMNS = ("lineage", "replicate", "program", *STATISTICS)
FAILURE_COLUMNS = ("lineage", "attempt", "reason")


def sha256(payload):
    return hashlib.sha256(payload).hexdigest()


def digest_file(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def canonical_json(value):
    return (
        json.dumps(value, sort_keys=True, allow_nan=False, indent=2).encode("utf-8")
        + b"\n"
    )


def implementation(root):
    notebook = json.loads((root / NOTEBOOK).read_bytes())
    code = [
        "".join(cell["source"])
        for cell in notebook["cells"]
        if cell["cell_type"] == "code"
    ]
    identities = {
        name: digest_file(root / name) for name in IMPLEMENTATION if name != NOTEBOOK
    }
    return {NOTEBOOK: sha256(canonical_json(code)), **identities}


def python_environment():
    blas = getattr(np.__config__, "CONFIG", {})
    return {
        "python": platform.python_version(),
        "platform": platform.platform(),
        "machine": platform.machine(),
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "h5py": h5py.__version__,
        "hdf5": h5py.version.hdf5_version,
        "numpy_build": blas,
        "thread_settings": {
            name: os.environ.get(name)
            for name in (
                "OMP_NUM_THREADS",
                "OPENBLAS_NUM_THREADS",
                "MKL_NUM_THREADS",
                "BLIS_NUM_THREADS",
                "VECLIB_MAXIMUM_THREADS",
            )
        },
    }


def stage_settings(root):
    stage = os.environ.get("NOTEBOOK800_STAGE")
    if stage not in ("prepare", "analyze"):
        raise PermissionError(
            "Notebook 800 is disabled. Owner must authorize prepare or analyze."
        )
    run_id = os.environ.get("NOTEBOOK800_EXECUTION_ID", "")
    if not re.fullmatch(r"[a-z0-9][a-z0-9_-]{0,63}", run_id):
        raise ValueError("Set a lowercase Notebook 800 execution ID")
    run = canonical_path(root, f"data/interim/phase8/executions/{run_id}")
    return stage, run


def require_analysis(stage):
    if stage != "analyze":
        raise PermissionError(
            "Preparation finished. Authorize normalization and analysis separately."
        )
    pin = os.environ.get("NOTEBOOK800_PREPARED_SHA256", "")
    if not re.fullmatch(r"[0-9a-f]{64}", pin):
        raise ValueError(
            "Analysis requires the authorized preparation manifest SHA-256"
        )
    return pin


def member(directory, name):
    path = directory / name
    if path.resolve() != path.absolute():
        raise ValueError(f"Noncanonical execution member: {path}")
    return path


def file_record(path):
    return {"size_bytes": path.stat().st_size, "sha256": digest_file(path)}


def file_records(directory, names):
    return {name: file_record(member(directory, name)) for name in names}


@contextmanager
def staged_bundle(final):
    """Publish one complete directory. Interrupted staging is never consumed."""
    member(final.parent, final.name)
    final.parent.mkdir(parents=True, exist_ok=True)
    if final.exists():
        raise FileExistsError(f"Execution bundle already exists: {final}")
    with tempfile.TemporaryDirectory(
        prefix=f".{final.name}-", dir=final.parent
    ) as scratch:
        staging = Path(scratch)
        yield staging
        # A competing writer may stage independently. A nonempty final directory
        # cannot be replaced by rename, and readers see only completed bundles.
        if final.exists():
            raise FileExistsError(f"Execution bundle already exists: {final}")
        staging.rename(final)


@contextmanager
def lineage_writer(directory, lineage):
    """Hold an operating-system lock that is released even if a kernel dies."""
    directory.mkdir(parents=True, exist_ok=True)
    with member(directory, f".{lineage}.lock").open("a+b") as handle:
        if os.name == "nt":
            from msvcrt import LK_NBLCK, LK_UNLCK, locking

            handle.seek(0)
            locking(handle.fileno(), LK_NBLCK, 1)
            try:
                yield
            finally:
                handle.seek(0)
                locking(handle.fileno(), LK_UNLCK, 1)
        else:
            from fcntl import LOCK_EX, LOCK_NB, flock

            flock(handle.fileno(), LOCK_EX | LOCK_NB)
            yield


def prepare(run, counts, genes, samples, frozen, frozen_bytes, context):
    validate_count_axes(counts, genes, samples, frozen)
    with staged_bundle(run / "prepared") as staging:
        genes.to_csv(staging / "genes.csv", index=False)
        samples.to_csv(staging / "samples.csv", index=False)
        (staging / "frozen_reference.csv").write_bytes(frozen_bytes)
        with h5py.File(staging / "counts.h5", "x") as handle:
            dataset = handle.create_dataset(
                "counts", data=counts.to_numpy(), compression="gzip", shuffle=True
            )
            dataset.attrs["orientation"] = "genes_x_samples"
        files = file_records(staging, PREPARED_FILES)
        check_frozen(files, context)
        manifest = {
            "schema_version": 1,
            "execution_id": run.name,
            "context": context,
            "normalization": NORMALIZATION,
            "axes": {
                "genes": counts.index.tolist(),
                "samples": counts.columns.tolist(),
                "frozen_genes": list(frozen),
            },
            "files": files,
        }
        payload = canonical_json(manifest)
        (staging / "manifest.json").write_bytes(payload)
    return sha256(payload)


def check_frozen(files, context):
    feature = context["phase4"][UNIVERSE]
    if files["frozen_reference.csv"] != {
        key: feature[key] for key in ("size_bytes", "sha256")
    }:
        raise ValueError("Exchange frozen reference identity differs from Notebook 400")


def check_record(payload, record, label):
    if record != {"size_bytes": len(payload), "sha256": sha256(payload)}:
        raise ValueError(f"Execution bundle identity mismatch for {label}")
    return payload


def manifest_at(directory, name):
    payload = member(directory, name).read_bytes()
    manifest = json.loads(payload)
    if type(manifest["schema_version"]) is not int or manifest["schema_version"] != 1:
        raise ValueError(f"Unsupported execution schema in {name}")
    return manifest, sha256(payload)


def checked_member(directory, manifest, name):
    return check_record(
        member(directory, name).read_bytes(), manifest["files"][name], name
    )


def validate_count_axes(counts, genes, samples, frozen):
    values = counts.to_numpy()
    if (
        counts.index.tolist() != genes["ensembl_gene_id"].tolist()
        or counts.columns.tolist() != samples["file_id"].tolist()
        or not counts.index.is_unique
        or not counts.columns.is_unique
        or not pd.Index(frozen).is_unique
        or not pd.Index(frozen).isin(counts.index).all()
        or not genes["gene_type"].eq("protein_coding").all()
        or values.dtype != np.dtype("int64")
        or (values < 0).any()
        or (values > 2**53 - 1).any()
    ):
        raise ValueError("Incompatible broad count matrix and ordered metadata")


def load_prepared(run, pin, context, samples, frozen):
    directory = run / "prepared"
    manifest, digest = manifest_at(directory, "manifest.json")
    if (
        digest != pin
        or manifest["execution_id"] != run.name
        or canonical_json(manifest["context"]) != canonical_json(context)
        or canonical_json(manifest["normalization"]) != canonical_json(NORMALIZATION)
        or set(manifest["files"]) != set(PREPARED_FILES)
        or manifest["axes"]["samples"] != samples["file_id"].tolist()
        or manifest["axes"]["frozen_genes"] != list(frozen)
    ):
        raise ValueError(
            "Preparation manifest is incompatible with the authorized execution"
        )
    check_frozen(manifest["files"], context)
    genes, saved_samples = (
        csv_bytes(
            checked_member(directory, manifest, name),
            dtype="string",
            keep_default_na=False,
        )
        for name in ("genes.csv", "samples.csv")
    )
    checked_member(directory, manifest, "frozen_reference.csv")
    if (
        not saved_samples.equals(samples.astype("string"))
        or genes["ensembl_gene_id"].tolist() != manifest["axes"]["genes"]
    ):
        raise ValueError("Prepared metadata axes disagree with the authorized axes")
    payload = checked_member(directory, manifest, "counts.h5")
    with h5py.File(BytesIO(payload), "r") as handle:
        dataset = handle["counts"]
        if (
            not isinstance(handle.get("counts", getlink=True), h5py.HardLink)
            or not isinstance(dataset, h5py.Dataset)
            or dataset.is_virtual
            or dataset.external
            or dataset.attrs.get("orientation") != "genes_x_samples"
            or dataset.shape != (len(genes), len(samples))
        ):
            raise ValueError("Unexpected prepared HDF5 count axes")
        counts = pd.DataFrame(
            dataset[:],
            index=pd.Index(genes["ensembl_gene_id"]),
            columns=pd.Index(samples["file_id"], name="file_id"),
        )
    validate_count_axes(counts, genes, samples, frozen)
    return counts, manifest


def load_normalized(run, prepared_pin, prepared, frozen, sample_ids):
    directory = run / "normalized"
    manifest, digest = manifest_at(directory, "completion.json")
    if (
        manifest["execution_id"] != run.name
        or manifest["prepared_sha256"] != prepared_pin
        or manifest["r_script_sha256"] != prepared["context"]["implementation"][SCRIPT]
        or canonical_json(manifest["normalization"]) != canonical_json(NORMALIZATION)
        or set(manifest["files"]) != set(NORMALIZED_FILES)
    ):
        raise ValueError(
            "Normalized completion refers to incompatible preparation or configuration"
        )
    axes = csv_bytes(checked_member(directory, manifest, "axes.csv"), dtype="string")
    n_genes, n_samples = len(frozen), len(sample_ids)
    expected = [("gene", i, value) for i, value in enumerate(frozen, 1)]
    expected += [("sample", i, value) for i, value in enumerate(sample_ids, 1)]
    if list(axes.columns) != ["axis", "position", "id"] or list(
        zip(axes["axis"], axes["position"], axes["id"])
    ) != [(axis, str(i), value) for axis, i, value in expected]:
        raise ValueError("Reordered or incompatible normalized axes")
    shape = (n_genes, n_samples)
    if manifest["shape"] != list(shape):
        raise ValueError("Normalized manifest shape mismatch")
    with h5py.File(
        BytesIO(checked_member(directory, manifest, "logcpm.h5")), "r"
    ) as handle:
        values = h5_matrix(handle, "logcpm", shape)[:]
    if not np.isfinite(values).all():
        raise ValueError("Nonfinite normalized expression")

    factors = csv_bytes(
        checked_member(directory, manifest, "factors.csv"), dtype={"file_id": "string"}
    )
    columns = ["lib.size", "norm.factors", "effective_library_size"]
    metrics = factors[columns].to_numpy(dtype=float)
    if (
        factors["file_id"].tolist() != list(sample_ids)
        or not np.isfinite(metrics).all()
        or (metrics <= 0).any()
        or not np.allclose(
            metrics[:, 0] * metrics[:, 1], metrics[:, 2], rtol=1e-12, atol=0
        )
    ):
        raise ValueError("Invalid or reordered normalization factors")
    diagnostics = manifest["filtering"]
    broad, kept, frozen_kept = (
        diagnostics[key]
        for key in ("broad_genes", "retained_genes", "frozen_retained_genes")
    )
    if (
        any(type(value) is not int for value in (broad, kept, frozen_kept))
        or broad != len(prepared["axes"]["genes"])
        or not 0 < kept <= broad
        or not 0 <= frozen_kept <= min(kept, n_genes)
        or n_genes - frozen_kept > broad - kept
    ):
        raise ValueError("Invalid normalization filtering diagnostics")
    from pancancer_epigenetics.runtime_identity import active_r

    active_r("800", manifest["runtime"], manifest["software"])
    session = checked_member(directory, manifest, "session.txt").decode("utf-8")
    if (
        set(manifest["software"]) != {"R", "edgeR", "rhdf5", "jsonlite", "digest"}
        or any(
            not isinstance(v, str) or not v.strip()
            for v in manifest["software"].values()
        )
        or not session.strip()
    ):
        raise ValueError("Missing R environment provenance")
    return pd.DataFrame(
        values, index=frozen, columns=pd.Index(sample_ids, name="file_id")
    ), {
        "manifest_sha256": digest,
        "manifest": manifest,
    }


def standardize(values, axis, labels, label):
    if values.shape[axis] < 2 or not np.isfinite(values).all():
        raise ValueError(f"Insufficient or nonfinite {label} values")
    means = values.mean(axis=axis, keepdims=True)
    sds = values.std(axis=axis, ddof=1, keepdims=True)
    bad = (
        ~np.isfinite(sds.ravel())
        | (sds.ravel() <= 0)
        | (np.ptp(values, axis=axis) == 0)
    )
    if bad.any():
        raise ValueError(
            f"Undefined {label} variance for {list(pd.Index(labels)[bad])}"
        )
    result = (values - means) / sds
    if not np.isfinite(result).all():
        raise ValueError(f"Nonfinite standardized {label} values")
    return result


def matrix_identity(values):
    values = np.ascontiguousarray(values)
    return {
        "shape": list(values.shape),
        "dtype": values.dtype.str,
        "sha256": hashlib.sha256(memoryview(values).cast("B")).hexdigest(),
    }


def validate_bootstrap(
    results, failures, lineage, programs, budget, cap, attempts, *, complete=True
):
    if list(results.columns) != list(RESULT_COLUMNS) or list(failures.columns) != list(
        FAILURE_COLUMNS
    ):
        raise ValueError(f"{lineage}: incompatible bootstrap schema")
    accepted = budget if complete else len(results) // len(programs)
    valid_attempts = (
        type(attempts) is int
        and 0 < attempts <= cap
        and attempts == accepted + len(failures)
    )
    if not valid_attempts or (not complete and (attempts != cap or accepted >= budget)):
        raise ValueError(f"{lineage}: invalid bootstrap attempt accounting")
    if (
        not results["lineage"].eq(lineage).all()
        or not failures["lineage"].eq(lineage).all()
    ):
        raise ValueError(f"{lineage}: wrong bootstrap lineage")
    keys = list(zip(results["program"], results["replicate"]))
    expected = [
        (program, replicate)
        for replicate in range(1, accepted + 1)
        for program in programs
    ]
    if keys != expected or (keys and results["replicate"].dtype.kind not in "iu"):
        raise ValueError(f"{lineage}: invalid program × replicate membership or order")
    metrics = results[list(STATISTICS)].to_numpy(dtype=float)
    if not np.isfinite(metrics).all() or (np.abs(metrics) > 1 + 1e-10).any():
        raise ValueError(f"{lineage}: invalid bootstrap statistics")
    bad_attempts = failures["attempt"].tolist()
    if (
        (bad_attempts and failures["attempt"].dtype.kind not in "iu")
        or sorted(set(bad_attempts)) != bad_attempts
        or any(
            not 1 <= n <= attempts or (complete and n == attempts) for n in bad_attempts
        )
        or not failures["reason"]
        .astype("string")
        .str.strip()
        .ne("")
        .fillna(False)
        .all()
    ):
        raise ValueError(f"{lineage}: invalid bootstrap failure records")


def checkpoint(directory, lineage, identity, compute, *, programs, budget, cap):
    final = member(directory, lineage)
    names = ("results.csv", "failures.csv")
    with lineage_writer(directory, lineage):
        if final.exists():
            manifest, digest = manifest_at(final, "completion.json")
            if (
                manifest["lineage"] != lineage
                or manifest["identity"] != identity
                or set(manifest["files"]) != set(names)
            ):
                raise ValueError(f"{lineage}: stale or incompatible checkpoint")
            results, failures = [
                csv_bytes(
                    checked_member(final, manifest, name),
                    dtype={"lineage": str, "program": str, "reason": str},
                    keep_default_na=False,
                )
                for name in names
            ]
            complete = manifest["status"] == "complete"
            if manifest["status"] not in ("complete", "technically_non_evaluable"):
                raise ValueError(f"{lineage}: invalid checkpoint status")
            validate_bootstrap(
                results,
                failures,
                lineage,
                programs,
                budget,
                cap,
                manifest["attempts"],
                complete=complete,
            )
            return results, failures, manifest, digest

        results, failures, attempts = compute(lineage)
        complete = len(results) == budget * len(programs)
        validate_bootstrap(
            results,
            failures,
            lineage,
            programs,
            budget,
            cap,
            attempts,
            complete=complete,
        )
        with staged_bundle(final) as staging:
            for name, table in zip(names, (results, failures)):
                table.to_csv(staging / name, index=False, float_format="%.17g")
            manifest = {
                "schema_version": 1,
                "lineage": lineage,
                "identity": identity,
                "status": "complete" if complete else "technically_non_evaluable",
                "attempts": attempts,
                "files": file_records(staging, names),
            }
            payload = canonical_json(manifest)
            (staging / "completion.json").write_bytes(payload)
        return results, failures, manifest, sha256(payload)


def write_receipt(run, receipt):
    """Record a named milestone without overwriting an earlier execution record."""
    final = run / "receipts" / receipt["status"]
    payload = canonical_json({"schema_version": 1, "execution_id": run.name, **receipt})
    if final.exists():
        if member(final, "receipt.json").read_bytes() != payload:
            raise ValueError(f"Existing execution receipt disagrees: {final}")
        return
    with staged_bundle(final) as staging:
        (staging / "receipt.json").write_bytes(payload)


def require_family(frame, expected, extra_keys=()):
    columns = ["lineage", "program", *extra_keys]
    actual = list(frame[columns].itertuples(index=False, name=None))
    if len(actual) != len(expected) or set(actual) != set(expected):
        raise ValueError(f"Incomplete or duplicated reporting family: {columns}")
