"""Pair-local complete-case support for Notebook 451."""

import numpy as np
import pandas as pd
import statsmodels.api as sm


def sample_axis(samples, rna):
    keys = ["final_sample_column_index", "case_submitter_id", "sample_submitter_id", "project_id"]
    if (samples[keys].isna().any().any()
            or any(not samples[key].is_unique for key in keys[:-1])
            or samples[keys[0]].tolist() != list(range(len(samples)))):
        raise ValueError("Ambiguous final sample axis")
    pd.testing.assert_frame_equal(samples[keys].reset_index(drop=True),
                                  rna[keys].reset_index(drop=True), check_exact=True)


def fit_pair(pair, x, y, axis, ledger, analysis="primary", adjustment=None):
    """Track unsupported strata too. No common project mask across pairs."""
    cols = ["final_sample_column_index", "project_id"]
    if (axis[cols].isna().any().any() or not axis[cols[0]].is_unique
            or any(np.shape(a) != (len(axis),) for a in (x, y))):
        raise ValueError("Invalid pair axis")
    complete = np.isfinite(x) & np.isfinite(y)
    if adjustment is not None:
        if np.shape(adjustment) != x.shape:
            raise ValueError("Adjustment axis mismatch")
        complete &= np.isfinite(adjustment)
    mask = np.zeros(len(x), dtype=bool)
    key = dict(probe_id=pair.probe_id, rna_gene_id_base=pair.rna_gene_id_base)
    supported = []
    for project, indices in axis.groupby("project_id", observed=True).indices.items():
        rows = indices[complete[indices]]
        reason = ("below_20" if len(rows) < 20 else
                  "constant_methylation" if not np.ptp(x[rows]) else
                  "constant_expression" if not np.ptp(y[rows]) else "supported")
        if reason == "supported":
            mask[rows] = True
            supported.append(project)
        ledger.append(dict(**key, analysis=analysis, project_id=project,
                           available=len(indices), complete=len(rows), status=reason))
    if analysis == "primary" and len(supported) != pair.n_supported_projects:
        raise ValueError("Support ledger disagreement")
    if len(supported) < 3:
        return None
    groups = axis.project_id.to_numpy()[mask]
    design = pd.get_dummies(pd.Categorical(groups), drop_first=True, dtype=float)
    design.insert(0, "intercept", 1.)
    design["cpg_methylation"] = x[mask]
    if adjustment is not None:
        design[analysis] = adjustment[mask]
    if (set(groups) != set(supported) or len(design) <= design.shape[1]
            or np.linalg.matrix_rank(design) != design.shape[1]):
        raise ValueError("Invalid pair design")
    fit = sm.OLS(y[mask], design, missing="raise").fit(cov_type="HC3")
    term = "cpg_methylation"
    lo, hi = fit.conf_int().loc[term]
    beta, se = fit.params[term], fit.bse[term]
    t, p = fit.tvalues[term], fit.pvalues[term]
    if (fit.df_resid != len(groups) - design.shape[1] or se <= 0
            or not np.isfinite([beta, se, t, p, lo, hi]).all()):
        raise ValueError("Invalid pair inference")
    result = dict(**key, n_complete=len(groups), n_supported_projects=len(supported),
                  methylation_coefficient=beta, hc3_standard_error=se,
                  ci_95_lower=lo, ci_95_upper=hi)
    if analysis == "primary":
        return dict(**result, test_statistic=t, p_value=p)
    return dict(**result, direction_preserved=np.sign(beta) == np.sign(pair.methylation_coefficient),
                magnitude_ratio_to_primary=abs(beta / pair.methylation_coefficient))


def fit_family(pairs, x, y, axis, ledger, analysis="primary", adjustment=None):
    if pairs.duplicated(["probe_id", "rna_gene_id_base"]).any():
        raise ValueError("Repeated hypothesis")
    rows = []
    for pair in pairs.itertuples(index=False):
        row = fit_pair(pair, x[int(pair.resolved_hm450_row_index)],
                       y[int(pair.resolved_rna_row_index)], axis, ledger, analysis, adjustment)
        if row is not None:
            rows.append(row)
    if analysis == "primary" and len(rows) != len(pairs):
        raise ValueError("Incomplete primary family")
    return estimates(rows, analysis)


def estimates(rows, analysis):
    fields = ["probe_id", "rna_gene_id_base", "n_complete", "n_supported_projects",
              "methylation_coefficient", "hc3_standard_error", "ci_95_lower", "ci_95_upper"]
    fields += (["test_statistic", "p_value"] if analysis == "primary"
               else ["direction_preserved", "magnitude_ratio_to_primary"])
    return pd.DataFrame(rows, columns=fields).astype(dict.fromkeys(fields[4:8], float))
