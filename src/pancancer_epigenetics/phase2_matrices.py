"""Matrix construction for the ordered TCGA integration axes."""

from contextlib import contextmanager, ExitStack
from hashlib import file_digest

import numpy as np
import pandas as pd

from pancancer_epigenetics.phase2_reconstruction import validate_matrix


@contextmanager
def mapped_matrix(path, *, shape=None, dtype=None):
    if shape is None:
        matrix = np.load(path, mmap_mode="r", allow_pickle=False)
    else:
        matrix = np.lib.format.open_memmap(
            path, mode="w+", shape=shape, dtype=dtype, fortran_order=True
        )
    try:
        yield matrix
        if shape is not None:
            matrix.flush()
    finally:
        matrix._mmap.close()


def build_rna_matrix(source_path, target_path, source_indices, shape, chunk_columns):
    with mapped_matrix(source_path) as source:
        with mapped_matrix(target_path, shape=shape, dtype=np.uint32) as target:
            for start in range(0, shape[1], chunk_columns):
                stop = min(start + chunk_columns, shape[1])
                target[:, start:stop] = source[:, source_indices[start:stop]]
        with mapped_matrix(target_path) as target:
            validate_matrix(target, shape, np.uint32)
            for start in range(0, shape[1], chunk_columns):
                stop = min(start + chunk_columns, shape[1])
                if not np.array_equal(
                    target[:, start:stop], source[:, source_indices[start:stop]]
                ):
                    raise ValueError(
                        "RNA matrix columns differ from the source matrix."
                    )


def build_platform_matrix(
    target_path,
    samples,
    probes,
    reference,
    eligible,
    file_index,
    root,
    read_payload,
    *,
    column,
):
    if samples[column].tolist() != list(range(len(samples))):
        raise ValueError("Methylation sample-column order is incomplete.")
    if probes["probe_id"].tolist() != reference.take(eligible).tolist():
        raise ValueError(
            "Methylation probe identity or order differs from the reference."
        )
    shape = (len(probes), len(samples))
    ordered_reference = reference.tolist()
    missing_count = 0
    with mapped_matrix(target_path, shape=shape, dtype=np.float32) as matrix:
        for position, record in enumerate(samples.itertuples(index=False)):
            source = file_index.loc[record.methylation_file_id]
            path = root / record.methylation_local_path
            try:
                with path.open("rb") as handle:
                    if (
                        path.stat().st_size != int(source["file_size_bytes"])
                        or file_digest(handle, "md5").hexdigest()
                        != source["md5"].lower()
                    ):
                        raise ValueError(
                            "Payload identity differs from the frozen file index."
                        )
                    handle.seek(0)
                    payload = read_payload(handle)
                if payload["probe_id"].tolist() != ordered_reference:
                    raise ValueError(
                        "Payload probe identity or order differs from the reference."
                    )
                beta = payload["beta_value"].to_numpy(dtype=np.float32, na_value=np.nan)
                missing = np.isnan(beta)
                if not ((beta[~missing] >= 0) & (beta[~missing] <= 1)).all():
                    raise ValueError("Payload contains beta values outside [0, 1].")
                if not np.isclose(
                    missing.mean(), record.missing_beta_fraction, rtol=0, atol=1e-12
                ):
                    raise ValueError("Payload missingness differs from the QC metric.")
                expected = beta[eligible]
                matrix[:, position] = expected
                if not np.array_equal(matrix[:, position], expected, equal_nan=True):
                    raise ValueError("Written column differs from the source payload.")
                missing_count += int(np.isnan(expected).sum())
            except (OSError, ValueError) as error:
                raise ValueError(
                    f"{record.methylation_file_id} ({path}): {error}"
                ) from error
    return missing_count


def validate_beta_matrix(path, shape, missing_count, *, chunk_columns=32):
    observed_missing = 0
    with mapped_matrix(path) as matrix:
        validate_matrix(matrix, shape, np.float32)
        for start in range(0, shape[1], chunk_columns):
            block = matrix[:, start : start + chunk_columns]
            missing = np.isnan(block)
            observed_missing += int(missing.sum())
            if ((block < 0) | (block > 1)).any():
                raise ValueError(f"Beta values outside [0, 1]: {path}")
    if observed_missing != missing_count:
        raise ValueError(
            f"Beta missingness differs from the constructed matrix: {path}"
        )


def build_shared_matrix(target_path, shape, sources, *, chunk_columns):
    """Copy ordered shared probes and columns from the two platform candidates."""
    columns = np.concatenate([target for _, _, _, target in sources])
    if not np.array_equal(np.sort(columns), np.arange(shape[1])):
        raise ValueError(
            "Shared target columns must cover the sample axis exactly once."
        )
    missing_counts = []
    with ExitStack() as handles:
        matrices = [handles.enter_context(mapped_matrix(path)) for path, *_ in sources]
        target = handles.enter_context(
            mapped_matrix(target_path, shape=shape, dtype=np.float32)
        )
        for source, (_, rows, source_columns, target_columns) in zip(matrices, sources):
            missing = 0
            for start in range(0, len(source_columns), chunk_columns):
                stop = start + chunk_columns
                destination = target_columns[start:stop]
                expected = source[np.ix_(rows, source_columns[start:stop])]
                target[:, destination] = expected
                if not np.array_equal(target[:, destination], expected, equal_nan=True):
                    raise ValueError("Shared block differs from the platform source.")
                missing += int(np.isnan(expected).sum())
            missing_counts.append(missing)

    validate_beta_matrix(target_path, shape, sum(missing_counts))
    with mapped_matrix(target_path) as target:
        for path, rows, source_columns, target_columns in sources:
            with mapped_matrix(path) as source:
                for pos in {0, len(source_columns) // 2, len(source_columns) - 1}:
                    if not np.array_equal(
                        target[:, target_columns[pos]],
                        source[rows, source_columns[pos]],
                        equal_nan=True,
                    ):
                        raise ValueError(
                            "Shared validation column differs from its source."
                        )
    return missing_counts


def build_m_values(
    source, target_path, rows, platforms, *, maximum_missing, chunk_rows
):
    """Persist platform-median-imputed M-values in the selected source row order."""
    platform_columns = {
        label: np.flatnonzero(platforms == label) for label in np.unique(platforms)
    }
    shape = (len(rows), source.shape[1])
    imputed = dict.fromkeys(platform_columns, 0)

    def transformed(start, stop, *, count):
        beta = source[rows[start:stop], :].copy()
        for platform, columns in platform_columns.items():
            values = beta[:, columns]
            missing = ~np.isfinite(values)
            if (missing.mean(axis=1) > maximum_missing).any():
                raise ValueError(f"Ineligible methylation probe in {platform}.")
            medians = np.nanmedian(values, axis=1)
            rr, cc = np.where(missing)
            values[rr, cc] = medians[rr]
            beta[:, columns] = values
            if count:
                imputed[platform] += int(missing.sum())
        with np.errstate(divide="ignore", invalid="ignore"):
            result = np.log2(beta / (1.0 - beta)).astype(np.float32)
        if not np.isfinite(result).all():
            raise ValueError(f"Undefined M-values at model rows {start}:{stop}.")
        return result

    starts = range(0, shape[0], chunk_rows)
    minimum, maximum = np.inf, -np.inf
    with mapped_matrix(target_path, shape=shape, dtype=np.float32) as target:
        for start in starts:
            stop = min(start + chunk_rows, shape[0])
            block = transformed(start, stop, count=True)
            target[start:stop] = block
            minimum = min(minimum, float(block.min()))
            maximum = max(maximum, float(block.max()))
    with mapped_matrix(target_path) as target:
        validate_matrix(target, shape, np.float32)
        for start in starts:
            stop = min(start + chunk_rows, shape[0])
            if not np.array_equal(
                target[start:stop], transformed(start, stop, count=False)
            ):
                raise ValueError(
                    f"Persisted M-values differ at model rows {start}:{stop}."
                )
    return {
        "imputed_values_by_platform": imputed,
        "imputed_values": sum(imputed.values()),
        "imputed_fraction": sum(imputed.values()) / np.prod(shape).item(),
        "m_value_minimum": minimum,
        "m_value_maximum": maximum,
    }
