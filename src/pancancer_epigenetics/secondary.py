"""Release checks and conditional evaluation boundaries for 402–603."""

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

from pancancer_epigenetics import consensus
from pancancer_epigenetics.phase4_handoff import current_release
from pancancer_epigenetics.utils.paths import Paths


def check_release(bundle):
    catalog, weights, tumor, cell, arms, info = bundle
    key = consensus.ID
    ids, genes = info["catalog_order"], info["gene_axis"]
    if (not pd.Index(ids).is_unique or not pd.Index(genes).is_unique
            or catalog[key].tolist() != ids or set(arms[key]) != set(ids)
            or weights.gene_symbol.tolist() != genes * len(ids)
            or weights[key].tolist() != [p for p in ids for _ in genes]):
        raise ValueError("Invalid release axes")
    for frame, sample in ((tumor, "case_submitter_id"), (cell, "ModelID")):
        if (not frame[sample].is_unique or frame[sample].isna().any()
                or (ids and list(frame)[-len(ids):] != ids)
                or not np.isfinite(frame[ids].to_numpy(float)).all()):
            raise ValueError("Invalid score transport")
    if not ids:
        if info["state"] != "no_supported_events":
            raise ValueError("Invalid empty release")
        return False
    if (catalog[["cell_line_" + f for f in consensus.FLAGS]].isna().any().any()
            or arms[[*consensus.LABELS, "pair_sha256", "methylation_component"]].isna().any().any()
            or not arms.candidate_pair.is_unique):
        raise ValueError("Missing biological context")
    for row in catalog.itertuples(index=False):
        a = arms.loc[arms[key].eq(row.consensus_program_id)]
        w = weights.loc[weights[key].eq(row.consensus_program_id)]
        if (len(a) != row.tumor_arm_count or row.orientation_multiplier not in (-1, 1)
                or not a.rna_component.eq(row.tumor_rna_axis).all()
                or not w.tumor_rna_axis.eq(row.tumor_rna_axis).all()
                or not np.isfinite(w.consensus_weight).all()
                or any(not f.cell_line_program.eq(row.cell_line_program).all()
                       or not f.orientation_multiplier.eq(row.orientation_multiplier).all()
                       for f in (a, w))):
            raise ValueError("Inconsistent component links")
    return True


def require_release():
    bundle = current_release()
    if not check_release(bundle):
        raise ValueError("Issue the 402 empty_consensus branch receipt before dispatch")
    return bundle


def adjust(pvals, alpha=0.05, method="fdr_bh"):
    values = np.asarray(pvals, dtype=float)
    if values.ndim != 1 or not ((values >= 0) & (values <= 1)).all():
        raise ValueError("Incomplete inferential family")
    if not len(values):
        return np.array([], bool), values, None, None
    _, q, sidak, bonf = multipletests(values, alpha=alpha, method=method)
    return q < alpha, q, sidak, bonf


def companion(relative, table):
    path = Paths.root / relative
    path.parent.mkdir(exist_ok=True, parents=True)
    table.to_parquet(path, index=False)
    pd.testing.assert_frame_equal(pd.read_parquet(path), table.reset_index(drop=True),
                                  check_exact=True, check_dtype=False)


def platform_overlap(crispr, rnai):
    keys = ["ModelID", "OncotreeLineage"]
    union = crispr[keys].merge(rnai[keys], on="ModelID", how="outer",
                               validate="one_to_one", indicator=True)
    left, right = union.OncotreeLineage_x, union.OncotreeLineage_y
    shared = union._merge.eq("both")
    if (union.ModelID.isna().any() or (left[shared] != right[shared]).any()
            or left.fillna(right).isna().any()):
        raise ValueError("Platform model identity or lineage mismatch")
    return union.assign(membership=union._merge.map(
        {"both": "shared", "left_only": "CRISPR_only", "right_only": "RNAi_only"}))


def projection_parameters(info, genes, programs):
    moments = info["reference_moments"]["cell_line"]
    if (list(genes) != info["gene_axis"] or list(programs) != info["catalog_order"]
            or moments["ddof"] != 1):
        raise ValueError("Stale projection axes")
    result = []
    for name, width in (("genes", len(genes)), ("programs", len(programs))):
        for field in ("mean", "sd"):
            a = np.asarray(moments[name][field], float)
            if (a.shape != (width,) or not np.isfinite(a).all()
                    or (field == "sd" and (a <= 0).any())):
                raise ValueError("Invalid frozen scaling")
            result.append(a[None, :])
    return result



def resource_overlap(manifest, discovery):
    """Preserve drug-specific and full-reference overlap on distinct denominators."""
    import json

    cohorts = {}
    for row in manifest.itertuples():
        if row.primary_evaluable:
            models = set(json.loads(row.external_model_ids))
            reference = set(json.loads(row.gdsc_model_ids))
            if not reference <= discovery or len(models) != row.external_primary_models:
                raise ValueError("Stale resource membership")
            cohorts[row.gdsc_drug_id, row.external_resource] = (models, reference)
    rows = []
    for (drug, screen), (models, reference) in cohorts.items():
        other = "CTRP" if screen == "PRISM" else "PRISM"
        peer = cohorts.get((drug, other))
        for analysis, members in (("primary", models), ("after_drug_subtraction", models - reference)):
            rows.append(dict(drug=drug, screen=screen, analysis=analysis, available=len(members),
                             discovery_shared=len(members & discovery),
                             drug_shared=len(members & reference), other_evaluable=peer is not None,
                             shared_with_other_primary=len(members & peer[0]) if peer else None,
                             model_ids=json.dumps(sorted(members))))
    return pd.DataFrame(rows, columns=["drug", "screen", "analysis", "available",
                                       "discovery_shared", "drug_shared", "other_evaluable",
                                       "shared_with_other_primary", "model_ids"])


def verify_folds(partitions, predictions, parameters, effects, programs):
    """Reconcile every saved fold with the exact assessment population."""
    keys = ["DRUG_ID", "repeat", "fold"]
    units = [*keys, "ModelID"]
    if (partitions.duplicated(["DRUG_ID", "repeat", "ModelID"]).any()
            or partitions[units].isna().any().any()
            or parameters.duplicated(keys).any()
            or effects.duplicated([*keys, "OncotreeLineage"]).any()):
        raise ValueError("Ambiguous fold identities")
    pd.testing.assert_frame_equal(
        partitions[units].sort_values(units).reset_index(drop=True),
        predictions[units].sort_values(units).reset_index(drop=True), check_exact=True)
    if predictions.empty:
        if not parameters.empty or not effects.empty:
            raise ValueError("Unexplained fitted state")
        return
    for frame, fields in (
        (predictions, [*programs, "prediction_program", "prediction_lineage", "response_value"]),
        (parameters, ["program_intercept", "train_mean_lineage_effect",
                      *(f"{prefix}_{p}" for p in programs for prefix in ("beta", "train_mean"))]),
        (effects, ["lineage_effect", "train_lineage_fraction"]),
    ):
        if not np.isfinite(frame[fields].to_numpy(float)).all():
            raise ValueError("Nonfinite fitted state")
    for frame in (parameters, effects):
        if set(map(tuple, frame[keys].values)) != set(map(tuple, partitions[keys].values)):
            raise ValueError("Incomplete fitted state")
    for drug, data in predictions.groupby("DRUG_ID"):
        if (set(data.repeat) != set(range(1, 6))
                or not data.groupby("ModelID").size().eq(5).all()
                or data.groupby("ModelID")[[*programs, "response_value", "OncotreeLineage"]]
                .nunique().ne(1).any().any()):
            raise ValueError("Incomplete or inconsistent repeated predictions")
        for repeat, block in data.groupby("repeat"):
            if set(block.fold) != set(range(1, 6)):
                raise ValueError("Incomplete split")
            for fold, test in block.groupby("fold"):
                train = block.loc[block.fold.ne(fold)]
                def subset(frame):
                    return frame.loc[frame.DRUG_ID.eq(drug) & frame.repeat.eq(repeat)
                                     & frame.fold.eq(fold)]
                params = subset(parameters).iloc[0]
                state = subset(effects).set_index("OncotreeLineage")
                counts = train.OncotreeLineage.value_counts()
                if (params.n_train != len(train) or params.n_test != len(test)
                        or set(counts.index) != set(test.OncotreeLineage)
                        or set(counts.index) != set(state.index)
                        or not counts.eq(state.n_train_lineage).all()):
                    raise ValueError("Inconsistent training membership")
                np.testing.assert_allclose(state.train_lineage_fraction,
                                           counts.loc[state.index] / len(train), rtol=1e-12)
                np.testing.assert_allclose(params.train_mean_lineage_effect,
                                           state.train_lineage_fraction @ state.lineage_effect,
                                           rtol=1e-12, atol=1e-12)
                for program in programs:
                    np.testing.assert_allclose(params["train_mean_" + program], train[program].mean(),
                                               rtol=1e-12, atol=1e-12)

