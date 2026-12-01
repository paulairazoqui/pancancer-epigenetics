"""Build and authenticate the Notebook 205 Python–R normalization exchange."""

import json
import os
import subprocess
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

import h5py
import numpy as np
import pandas as pd

from pancancer_epigenetics.phase2_programs import (
    SAMPLE_COLUMNS,
    file_record,
    ordered_keys,
    ordered_rows,
    sample_axis_record,
    validate_samples,
)
from pancancer_epigenetics.phase2_reconstruction import (
    matrix_axis_digest,
    verify_identity,
    write_verified_csv,
    write_verified_json,
)
from pancancer_epigenetics.utils.paths import Paths

NORMALIZATION = {
    "method": "TMM",
    "log": True,
    "prior_count": 2,
    "normalized_lib_sizes": True,
}
R_VERSIONS = {
    "R": "4.3.1",
    "Bioconductor": "3.18",
    "edgeR": "4.0.16",
    "rhdf5": "2.46.1",
}


def build_filtered_counts(source, target, genes, samples, *, chunk_rows):
    validate_samples(samples)
    ordered_keys(genes, ["gene_id"], "filtered gene")
    rows = ordered_rows(genes.matrix_row_index, source.shape[0])
    shape = (len(rows), len(samples))
    if source.dtype != np.uint32 or source.shape[1] != shape[1]:
        raise ValueError("Invalid source count matrix axes or dtype.")
    with h5py.File(target, "x") as handle:
        dataset = handle.create_dataset(
            "counts",
            shape=shape,
            dtype=np.uint32,
            chunks=(min(chunk_rows, shape[0]), min(256, shape[1])),
        )
        dataset.attrs["orientation"] = "genes_x_samples"
        for start in range(0, shape[0], chunk_rows):
            stop = min(start + chunk_rows, shape[0])
            dataset[start:stop] = source[rows[start:stop], :]
    sizes = np.zeros(shape[1], dtype=np.uint64)
    with h5py.File(target, "r") as handle:
        dataset = handle["counts"]
        if (
            dataset.shape != shape
            or dataset.dtype != np.uint32
            or dataset.attrs["orientation"] != "genes_x_samples"
        ):
            raise ValueError("Invalid staged filtered count layout.")
        for start in range(0, shape[0], chunk_rows):
            stop = min(start + chunk_rows, shape[0])
            block = dataset[start:stop]
            if not np.array_equal(block, source[rows[start:stop], :]):
                raise ValueError(
                    f"Count block differs from source at rows {start}:{stop}."
                )
            sizes += block.sum(axis=0, dtype=np.uint64)
    if not np.all(sizes > 0):
        raise ValueError("Filtered count libraries must be positive.")
    return sizes


def check_rna_matrix(path, shape, *, chunk_rows=None):
    with h5py.File(path, "r") as handle:
        dataset = handle["logcpm"]
        orientation = np.asarray(dataset.attrs.get("orientation")).reshape(-1).tolist()
        if (
            dataset.shape != shape
            or dataset.dtype != np.float64
            or orientation not in ([b"genes_x_samples"], ["genes_x_samples"])
        ):
            raise ValueError("Invalid log-CPM matrix axes, dtype or orientation.")
        if chunk_rows is not None:
            for start in range(0, shape[0], chunk_rows):
                if not np.isfinite(dataset[start : start + chunk_rows]).all():
                    raise ValueError("Nonfinite staged log-CPM values.")


def authenticate_rna_handoff(receipt, records, source_records, genes, samples):
    identities = {
        "expression": receipt["outputs"]["expression"],
        "gene_metadata": receipt["exchange_files"]["genes"],
        "sample_metadata": receipt["exchange_files"]["samples"],
    }
    for name, identity in identities.items():
        record = records[f"phase2.205.rna_program_discovery_{name}"]
        if any(
            record[field] != identity[field]
            for field in ("path", "size_bytes", "sha256")
        ):
            raise ValueError(f"RNA {name} differs from the normalization receipt.")
    shape = (len(genes), len(samples))
    if (
        receipt["source_artifacts"] != source_records
        or receipt["normalization"] != NORMALIZATION
        or receipt["shape"] != list(shape)
        or receipt["dtype"] != "float64"
        or receipt["orientation"] != "genes_x_samples"
        or receipt["axes"] != exchange_axes(genes, samples)
        or records["phase2.205.rna_program_discovery_expression"]["shape"]
        != list(shape)
        or any(receipt["versions"][key] != value for key, value in R_VERSIONS.items())
    ):
        raise ValueError(
            "RNA normalization provenance differs from the current inputs and axes."
        )
    return shape


def exchange_axes(genes, samples):
    return {
        "genes": {
            "count": len(genes),
            "sha256": matrix_axis_digest(genes, ["matrix_row_index", "gene_id"]),
        },
        "samples": sample_axis_record(samples),
    }


def validate_normalization(
    expression, factors, session, genes, samples, sizes, *, chunk_rows
):
    check_rna_matrix(expression, (len(genes), len(samples)), chunk_rows=chunk_rows)
    table = pd.read_csv(factors, float_precision="round_trip")
    pd.testing.assert_frame_equal(
        table[SAMPLE_COLUMNS],
        samples[SAMPLE_COLUMNS],
        check_dtype=False,
        check_exact=True,
        obj="TMM sample axis",
    )
    if not np.array_equal(table["lib.size"], sizes):
        raise ValueError("TMM library sizes differ from the filtered counts.")
    values = table["norm.factors"].to_numpy()
    effective = table.effective_library_size.to_numpy()
    if not (
        np.isfinite(values) & (values > 0) & np.isfinite(effective) & (effective > 0)
    ).all():
        raise ValueError(
            "Invalid TMM normalization factors or effective library sizes."
        )
    np.testing.assert_allclose(effective, sizes * values, rtol=1e-12, atol=0)
    if not session.read_text(encoding="utf-8").strip():
        raise ValueError("Missing actual R session information.")


def run_normalization(
    rebuild,
    script,
    source,
    genes,
    samples,
    input_paths,
    output_paths,
    records,
    filtering,
    *,
    chunk_rows,
):
    """Stage counts and axes, call R synchronously, then validate its exact outputs."""
    executable = os.environ.get("PANCANCER_RSCRIPT")
    if (
        not executable
        or not Path(executable).is_absolute()
        or not Path(executable).is_file()
    ):
        raise ValueError(
            "Set PANCANCER_RSCRIPT to the configured R 4.3.1 Rscript executable."
        )
    inputs = {key: rebuild.stage(path) for key, path in input_paths.items()}
    outputs = {key: rebuild.stage(path) for key, path in output_paths.items()}
    gene_table = write_verified_csv(inputs["genes"], genes)
    sample_table = write_verified_csv(inputs["samples"], samples)
    sizes = build_filtered_counts(
        source, inputs["counts"], gene_table, sample_table, chunk_rows=chunk_rows
    )
    inputs_identity = {
        key: file_record(path, candidate=inputs[key])
        for key, path in input_paths.items()
    }
    configuration = {
        "normalization": NORMALIZATION,
        "filtering": filtering,
        "axes": exchange_axes(gene_table, sample_table),
        "source_artifacts": records,
    }
    script_identity = file_record(script)
    with TemporaryDirectory(prefix="phase2-205-r-") as temporary:
        manifest_path = Path(temporary) / "exchange.json"
        receipt_path = Path(temporary) / "normalized.json"
        manifest = {
            "schema_version": 1,
            **configuration,
            "shape": [len(genes), len(samples)],
            "counts_dtype": "uint32",
            "orientation": "genes_x_samples",
            "library_sizes": sizes.tolist(),
            "inputs": {
                key: {**inputs_identity[key], "candidate": str(path)}
                for key, path in inputs.items()
            },
            "outputs": {key: str(path) for key, path in outputs.items()},
            "script": script_identity,
        }
        write_verified_json(manifest_path, manifest)
        digest = sha256(manifest_path.read_bytes()).hexdigest()
        subprocess.run(
            [
                executable,
                "--vanilla",
                str(script),
                str(manifest_path),
                digest,
                str(receipt_path),
            ],
            check=True,
        )
        receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
        if (
            receipt["exchange_sha256"] != digest
            or receipt["shape"] != manifest["shape"]
            or receipt["normalization"] != NORMALIZATION
            or any(
                receipt["versions"][key] != value for key, value in R_VERSIONS.items()
            )
            or set(receipt["outputs"]) != outputs.keys()
        ):
            raise ValueError(
                "R normalization receipt is incompatible with the exchange."
            )
        for key, path in inputs.items():
            verify_identity(path, inputs_identity[key])
        verify_identity(script, script_identity)
        for key, path in outputs.items():
            verify_identity(path, receipt["outputs"][key])

    validate_normalization(
        outputs["expression"],
        outputs["factors"],
        outputs["session"],
        gene_table,
        sample_table,
        sizes,
        chunk_rows=chunk_rows,
    )
    return {
        **configuration,
        "exchange_sha256": digest,
        "shape": manifest["shape"],
        "dtype": "float64",
        "orientation": manifest["orientation"],
        "script": script_identity,
        "versions": receipt["versions"],
        "exchange_files": inputs_identity,
        "outputs": {
            key: {
                "path": output_paths[key].relative_to(Paths.root).as_posix(),
                **receipt["outputs"][key],
            }
            for key in outputs
        },
    }
