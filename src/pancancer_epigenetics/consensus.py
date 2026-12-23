"""401. Catalog-local signed transcriptomic representations."""

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

from pancancer_epigenetics.correspondence import AXIS, CELL, FULL, SIGN, unit
from pancancer_epigenetics.discovery import finite, identifiers
from pancancer_epigenetics.phase2_programs import PAIR_COLUMNS
from pancancer_epigenetics.phase3_reconstruction import require_key, require_same_rows

ID = "consensus_program_id"
LABELS = [
    "structural_family",
    "final_audit_status",
    "scientific_priority",
    "strict_hm27_status",
    "relationship_form",
    "primary_limitation",
    "consensus_handling",
    "source_provenance",
]
FLAGS = [
    "robustness_category",
    "program_status",
    "context_sensitive",
    "association_unstable",
    "unresolved_confounding",
    "cross_method_convergent",
]
FIDELITY = [
    f"{side}_native_score_{method}"
    for side in ("tumor", "cell_line")
    for method in ("pearson", "spearman")
]


def annotate(arms, labels, reviewed):
    """One gate applies to the exact manifest and the complete signed arm inventory."""
    keys = [*PAIR_COLUMNS, "pair_sha256"]
    for frame in (arms, labels, reviewed):
        require_key(frame, "candidate_pair")
        require_key(frame, *PAIR_COLUMNS[1:])
        for col in PAIR_COLUMNS:
            identifiers(frame[col])
    for col in LABELS:
        identifiers(labels[col])
    for frame in (arms, reviewed):
        require_key(frame, "pair_sha256")
        if not frame.pair_sha256.str.fullmatch("[0-9a-f]{64}").all():
            raise ValueError("Invalid oriented pair identity")
    current = arms[keys].sort_values("candidate_pair")
    require_same_rows(
        current, reviewed[keys].sort_values("candidate_pair"), check_dtype=False
    )
    require_same_rows(
        current[PAIR_COLUMNS],
        labels[PAIR_COLUMNS].sort_values("candidate_pair"),
        check_dtype=False,
    )
    return arms.merge(
        labels[PAIR_COLUMNS + LABELS], on=PAIR_COLUMNS, validate="one_to_one"
    )


def project(expression, weights):
    """Rows are samples. Save the reference moments before each standardization."""

    def scale(x):
        mean, sd = x.mean(axis=0), x.std(axis=0, ddof=1)
        if not np.isfinite([mean, sd]).all() or (sd <= 0).any():
            raise ValueError("Degenerate projection reference")
        return (x - mean) / sd, {"mean": mean.tolist(), "sd": sd.tolist()}

    if expression.shape[1] != weights.shape[0] or len(expression) < 2:
        raise ValueError("Invalid projection dimensions")
    z, genes = scale(np.asarray(expression, dtype=float))
    scores, programs = scale(z @ weights)
    if not np.isfinite(scores).all():
        raise ValueError("Nonfinite projection")
    return scores, {"genes": genes, "programs": programs, "ddof": 1}


def construct(
    summary, arms, mapping, tumor, cell, tumor_full, cell_full, systems, robustness
):
    """Systems supply keyed metadata, native scores and mapped expression in that order."""
    require_key(summary, AXIS)
    require_key(arms, "candidate_pair")
    symbols = mapping.gene_symbol.tolist()
    if symbols != sorted(set(symbols)) or any(
        m.index.tolist() != symbols for m in (tumor, cell)
    ):
        raise ValueError("Mismatched shared gene order")
    if list(tumor) != summary[AXIS].tolist() or set(arms.rna_component) != set(tumor):
        raise ValueError("Incomplete tumor axes")
    require_key(robustness, "program_id")
    if robustness.program_id.tolist() != list(cell):
        raise ValueError("Incomplete cell evidence")
    events = summary.loc[summary.correspondence_class.eq(FULL)].sort_values(AXIS).copy()
    events.insert(0, ID, [f"CONSENSUS_TX_{i+1:02d}" for i in range(len(events))])
    programs = events[ID].tolist()
    if (
        not events[SIGN].isin([-1, 1]).all()
        or not events[CELL].isin(cell.columns).all()
    ):
        raise ValueError("Invalid supported orientation or component")
    catalog = events[
        [ID, AXIS, CELL, SIGN, "pearson_r", "abs_pearson_r", "empirical_q_value"]
    ].copy()
    catalog[SIGN] = catalog[SIGN].astype(int)
    for flag in FLAGS:
        catalog["cell_line_" + flag] = catalog[CELL].map(
            robustness.set_index("program_id")[flag]
        )
    context = arms.merge(
        events[[ID, AXIS]],
        left_on="rna_component",
        right_on=AXIS,
        how="inner",
        validate="many_to_one",
        suffixes=("", "_event"),
    )
    context = context.sort_values([ID, "candidate_pair"]).reset_index(drop=True)
    context[CELL] = context[AXIS].map(events.set_index(AXIS)[CELL])
    context[SIGN] = context[AXIS].map(events.set_index(AXIS)[SIGN]).astype(int)
    if not context.empty:
        for column in LABELS:
            identifiers(context[column])
        if (
            not context.groupby(AXIS)
            .size()
            .sort_index()
            .equals(events.set_index(AXIS).tumor_arm_count.sort_index())
        ):
            raise ValueError("Inconsistent arm counts by axis")
    if len(context) != int(events.tumor_arm_count.sum()):
        raise ValueError("Inconsistent supported arm counts")
    weights = []
    energy = []
    for pid, axis, component, sign in catalog[[ID, AXIS, CELL, SIGN]].itertuples(
        index=False, name=None
    ):
        u, v = tumor[axis].to_numpy(float), cell[component].to_numpy(float)
        a, b = unit(u), unit(v)
        if np.sign(a @ b) != sign:
            raise ValueError("Incompatible Pearson orientation")
        w = unit((a + sign * b) / 2, center=False)
        weights.append(
            pd.DataFrame(
                {
                    ID: pid,
                    "gene_symbol": symbols,
                    AXIS: axis,
                    CELL: component,
                    SIGN: sign,
                    "tumor_loading": u,
                    "cell_line_loading": v,
                    "consensus_weight": w,
                }
            )
        )
        energy.append(
            [
                np.sum(x * x) / np.sum(table[name].to_numpy(float) ** 2)
                for x, table, name in ((u, tumor_full, axis), (v, cell_full, component))
            ]
        )
    weight_table = (
        pd.concat(weights, ignore_index=True)
        if weights
        else pd.DataFrame(
            columns=[
                ID,
                "gene_symbol",
                AXIS,
                CELL,
                SIGN,
                "tumor_loading",
                "cell_line_loading",
                "consensus_weight",
            ]
        )
    )
    matrix = (
        np.column_stack([frame.consensus_weight for frame in weights])
        if weights
        else None
    )
    for i, name in enumerate(("tumor", "cell_line")):
        catalog[name + "_shared_loading_energy"] = [row[i] for row in energy]
    groups = context.groupby(ID, sort=False)
    catalog["tumor_arm_count"] = catalog[ID].map(groups.size())
    for field, output in (
        ("candidate_pair", "candidate_pairs"),
        ("methylation_component", "methylation_components"),
        ("structural_family", "structural_families"),
    ):
        catalog["tumor_" + output] = catalog[ID].map(
            groups[field].agg(lambda values: ";".join(dict.fromkeys(values)))
        )
    catalog["representation_scope"] = (
        "candidate_shared_transcriptomic_loading_with_tumor_methylation_context"
    )
    scores, moments = {}, {}
    for side, key, source in (
        ("tumor", "case_submitter_id", AXIS),
        ("cell_line", "ModelID", CELL),
    ):
        metadata, native, expression = systems[side]
        require_key(metadata, key)
        identifiers(metadata[key])
        require_same_rows(metadata, native[metadata.columns])
        if (
            metadata.empty
            or expression.index.tolist() != metadata[key].tolist()
            or (expression.columns.tolist() != symbols)
        ):
            raise ValueError("Incompatible expression or sample order")
        scores[side] = metadata.reset_index(drop=True).rename_axis(columns=None)
        values = []
        if programs:
            finite(expression)
            projected, moments[side] = project(expression, matrix)
            scores[side][programs] = projected
            for i, (_, event) in enumerate(catalog.iterrows()):
                original = native[event[source]].to_numpy(float)
                if side == "cell_line":
                    original = event[SIGN] * original
                if not np.isfinite(original).all() or np.ptp(original) == 0:
                    raise ValueError("Invalid native score")
                values.append(
                    [
                        metric(projected[:, i], original).statistic
                        for metric in (pearsonr, spearmanr)
                    ]
                )
        for j, method in enumerate(("pearson", "spearman")):
            catalog[f"{side}_native_score_{method}"] = [row[j] for row in values]
    finite(catalog[FIDELITY])
    info = {
        "consensus_program_count": len(programs),
        "catalog_order": programs,
        "shared_gene_count": len(symbols),
        "gene_axis": symbols,
        "reference_moments": moments,
        "arm_count": len(context),
        "methylation_count": context.methylation_component.nunique(),
        "family_count": context.structural_family.nunique(),
        "state": "constructed" if programs else "no_supported_events",
        "construction": "N((N(center(u))+N(center(sign*v)))/2), within-system sample z before and after projection",
        "limitations": "Fidelity is descriptive. Intersection, averaging and separate scales can alter activity. No native state reconstruction or common calibration.",
    }
    return catalog, weight_table, scores["tumor"], scores["cell_line"], context, info
