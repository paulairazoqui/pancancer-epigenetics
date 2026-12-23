"""400. Conditional correspondence on the complete shared loading axis."""

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from pancancer_epigenetics.discovery import finite, identifiers
from pancancer_epigenetics.phase3_reconstruction import bh, require_key

SEED = 20260818
DRAWS = 10_000
AXIS = "tumor_rna_axis"
CELL = "cell_line_program"
SIGN = "orientation_multiplier"
FULL = "SUPPORTED_CORRESPONDENCE"
ROUTES = ("", "spearman_", "top_loading_")
LIMITS = (
    "Conditional on selected variable genes and screened candidates. Gene-label "
    "exchangeability can fail through coexpression, dependence, detectability and "
    "feature selection. Competition can change with the candidate set. Separate "
    "BH families give no joint guarantee for the combined decision."
)


def unit(x, center=True):
    x = np.asarray(x, dtype=float)
    if center:
        x = x - x.mean(axis=0)
    norm = np.linalg.norm(x, axis=0)
    if not np.isfinite(norm).all() or (norm == 0).any():
        raise ValueError("Nonfinite or degenerate loading axis")
    return x / norm


def align(tumor, cell, axes, programs):
    left = tumor[["gene_id", "gene_name"]].rename(
        columns={"gene_id": "tumor_gene_id", "gene_name": "tumor_gene_name"}
    )
    left["gene_symbol"] = left.tumor_gene_name
    right = cell[["gene"]].rename(columns={"gene": "cell_line_gene_id"})
    identifiers(right.cell_line_gene_id)
    right["gene_symbol"] = right.cell_line_gene_id.str.replace(
        r"\s+\([0-9]+\)$", "", regex=True
    )
    for table in (left, right):
        for col in table:
            identifiers(table[col])
            require_key(table, col)
    shared = left.merge(right, on="gene_symbol", validate="one_to_one", sort=True)
    shared = shared[
        ["gene_symbol", "tumor_gene_id", "tumor_gene_name", "cell_line_gene_id"]
    ]
    if len(shared) < 2:
        raise ValueError("Insufficient shared gene space")
    matrices = []
    for source, labels, names in ((tumor, left, axes), (cell, right, programs)):
        if not source.columns.is_unique or len(set(names)) != len(names):
            raise ValueError("Duplicate component")
        finite(source[names])
        matrix = source[names].set_axis(labels.gene_symbol).loc[shared.gene_symbol]
        if names:
            unit(matrix)
        matrices.append(matrix)
    return shared, *matrices


def extremes(x, symbols, k):
    """Return exact-k indices, including any selected zero loadings."""
    if not 0 < k <= len(symbols) or len(x) != len(symbols):
        raise ValueError("Invalid extreme-gene cutoff")
    # The symbol stays at the destination when a cell row is reassigned.
    return np.lexsort(
        (np.broadcast_to(np.asarray(symbols)[:, None], x.shape), -np.abs(x)), axis=0
    )[:k]


def signed(x, symbols, k):
    rows = extremes(x, symbols, k)
    out = np.zeros_like(x, dtype=float)
    cols = np.arange(x.shape[1])
    out[rows, cols] = np.sign(x[rows, cols])
    return out


def _statistics(tumor, cell, draws):
    if not tumor.index.equals(cell.index) or not tumor.index.is_unique:
        raise ValueError("Unaligned gene symbols")
    symbols = tumor.index.to_numpy()
    x, y = tumor.to_numpy(float), cell.to_numpy(float)
    a, b = unit(x), unit(y)
    ar, br = unit(rankdata(x, axis=0)), unit(rankdata(y, axis=0))
    r = a.T @ b
    sign = np.sign(r)
    rank = ar.T @ br
    k = (len(x) + 9) // 10
    small = (len(x) + 19) // 20
    top = signed(x, symbols, k)
    observed = (abs(r), sign * rank, sign * (top.T @ signed(y, symbols, k)) / k)
    result = dict(
        pearson_r=r,
        abs_pearson_r=abs(r),
        orientation_multiplier=sign,
        spearman_r=rank,
        oriented_spearman_r=observed[1],
        signed_top_loading_score=observed[2],
        signed_top_loading_score_05=sign
        * (signed(x, symbols, small).T @ signed(y, symbols, small))
        / small,
    )
    if draws is None:
        return {key: value.ravel() for key, value in result.items()}
    if type(draws) is not int or draws < 1:
        raise ValueError("Incomplete reference")
    for route, target in zip(ROUTES, observed):
        rng = np.random.default_rng(SEED)
        count = np.zeros(r.shape, dtype=int)
        for _ in range(draws):
            order = rng.permutation(len(x))
            perm = a.T @ b[order]
            if route == "spearman_":
                test = np.sign(perm) * (ar.T @ br[order])
            elif route == "top_loading_":
                test = np.sign(perm) * (top.T @ signed(y[order], symbols, k)) / k
            else:
                test = abs(perm)
            count += test >= target
        result[route + "exceedances"] = count
    return {key: value.ravel() for key, value in result.items()}


def observed(tumor, cell):
    return _statistics(tumor, cell, None)


METRICS = [
    "pearson_r",
    "abs_pearson_r",
    SIGN,
    "spearman_r",
    "oriented_spearman_r",
    "signed_top_loading_score",
    "signed_top_loading_score_05",
    *(route + "exceedances" for route in ROUTES),
]


def classify(metrics, axes, programs, draws):
    pairs = pd.MultiIndex.from_product([axes, programs], names=[AXIS, CELL]).to_frame(
        index=False
    )
    if len(pairs) != len(metrics):
        raise ValueError("Incomplete Cartesian family")
    for name in METRICS:
        pairs[name] = metrics[name].to_numpy() if len(metrics) else np.empty(0)
    finite(pairs[METRICS])
    for route in ROUTES:
        count = pairs[route + "exceedances"]
        if len(count) and (
            draws < 1
            or count.dtype.kind not in "iu"
            or not count.between(0, draws).all()
        ):
            raise ValueError("Invalid reference counts")
        p = (1 + count) / (draws + 1)
        pairs[route + "empirical_p_value"] = p
        pairs[route + "empirical_q_value"] = bh(p) if len(p) else np.empty(0)
    mag = pairs.abs_pearson_r
    pairs["tumor_nearest_neighbor"] = mag.eq(mag.groupby(pairs[AXIS]).transform("max"))
    pairs["cell_line_nearest_neighbor"] = mag.eq(
        mag.groupby(pairs[CELL]).transform("max")
    )
    pairs["mutual_nearest_neighbor"] = (
        pairs.tumor_nearest_neighbor & pairs.cell_line_nearest_neighbor
    )
    pairs["primary_fdr_supported"] = pairs.empirical_q_value.lt(0.05)
    pairs["rank_support"] = pairs.oriented_spearman_r.gt(
        0
    ) & pairs.spearman_empirical_q_value.lt(0.05)
    pairs["top_loading_support"] = pairs.signed_top_loading_score.gt(
        0
    ) & pairs.top_loading_empirical_q_value.lt(0.05)
    pairs["secondary_structural_support"] = (
        pairs.rank_support | pairs.top_loading_support
    )
    pairs["supported_pair_candidate"] = (
        pairs.primary_fdr_supported
        & pairs.mutual_nearest_neighbor
        & pairs.secondary_structural_support
    )
    pairs["partial_pair_candidate"] = (
        pairs.primary_fdr_supported & ~pairs.supported_pair_candidate
    )
    pairs["no_primary_support"] = ~pairs.primary_fdr_supported
    rows = []
    details = [
        CELL,
        SIGN,
        "pearson_r",
        "abs_pearson_r",
        "empirical_q_value",
        "mutual_nearest_neighbor",
        "rank_support",
        "top_loading_support",
    ]
    for axis in axes:
        group = pairs.loc[pairs[AXIS].eq(axis)]
        full = group.loc[group.supported_pair_candidate]
        hits = int(group.primary_fdr_supported.sum())
        if len(full) == 1:
            label = FULL
        elif len(full) > 1:
            label = "UNCLASSIFIED"
        elif not len(group):
            label = "NOT_APPLICABLE"
        elif hits > 1:
            label = "AMBIGUOUS_CORRESPONDENCE"
        elif hits:
            label = "PARTIAL_CORRESPONDENCE"
        else:
            label = "NOT_RECOVERABLE"
        best = group.abs_pearson_r.nlargest(2).tolist()
        rows.append(
            [
                axis,
                label,
                hits,
                len(full),
                best[0] - best[1] if len(best) == 2 else None,
                *(
                    full.iloc[0][details].tolist()
                    if label == FULL
                    else [None] * len(details)
                ),
            ]
        )
    summary = pd.DataFrame(
        rows,
        columns=[
            AXIS,
            "correspondence_class",
            "primary_supported_count",
            "supported_pair_count",
            "nearest_neighbor_margin",
            *details,
        ],
    )
    for rank, label in enumerate(("best", "second")):
        names, magnitudes = [], []
        for axis in axes:
            group = pairs.loc[pairs[AXIS].eq(axis)]
            best = group.abs_pearson_r.nlargest(2).tolist()
            magnitude = best[rank] if rank < len(best) else None
            tied = group.loc[group.abs_pearson_r.eq(magnitude), CELL]
            names.append(tied.iloc[0] if len(tied) == 1 else None)
            magnitudes.append(magnitude)
        summary[label + "_cell_line_program"] = names
        summary[label + "_abs_pearson_r"] = magnitudes
    return pairs, summary


def compare(tumor, cell, *, draws=DRAWS):
    axes, programs = list(tumor), list(cell)
    if axes and programs:
        metrics = pd.DataFrame(_statistics(tumor, cell, draws))
    else:
        metrics = pd.DataFrame(columns=METRICS, dtype=float)
    return classify(metrics, axes, programs, draws)
