"""Independent D01 arithmetic and failure cases."""

import numpy as np
import pandas as pd
import pytest

from pancancer_epigenetics.discovery import centered


@pytest.fixture
def panel():
    cohort = pd.DataFrame(
        dict(
            ModelID=list("ABC"), SangerModelID=list("abc"), OncotreeLineage=list("xyz")
        )
    )
    expression = pd.DataFrame(dict(ModelID=list("CBA"), G=[2, 3, 4]))
    pairs = pd.DataFrame(
        dict(
            ModelID=list("ABCABA"),
            DRUG_ID=["01"] * 3 + ["1"] * 2 + ["7"],
            DRUG_NAME="same",
            LN_IC50=[1.0, 5.0, 11.0, 100.0, 106.0, -2.0],
            AUC=0.5,
            Z_SCORE=0.0,
        )
    )
    excluded = pd.DataFrame(dict(ModelID=["ACH-000837"], SangerModelID=["SIDM00117"]))
    return cohort, expression, pairs, excluded


def test_sparse_odd_even_and_singleton(panel):
    original = panel[2].copy()
    centers, models = centered(*panel)
    pd.testing.assert_frame_equal(panel[2], original)
    assert centers.DRUG_ID.tolist() == ["01", "1", "7"]
    assert centers.median_ln_ic50.tolist() == [5.0, 103.0, -2.0]
    assert centers.n_observed_models.tolist() == [3, 2, 1]
    assert models.n_unique_drug_ids.tolist() == [3, 2, 1]
    assert models.selected_phenotype.tolist() == [-3.0, 1.5, 6.0]
    assert (
        models.n_unique_drug_ids.sum()
        == centers.n_observed_models.sum()
        == len(original)
    )


@pytest.mark.parametrize(
    "defect",
    [
        "duplicate",
        "ambiguous",
        "excluded",
        "lineage",
        "missing",
        "axis",
        "key",
        "lossy",
        "empty",
        "nan",
        "inf",
        "bool",
    ],
)
def test_reject_incompatible(panel, defect):
    cohort, expression, pairs, excluded = panel
    if defect == "duplicate":
        pairs = pd.concat([pairs, pairs.iloc[:1]])
    elif defect == "ambiguous":
        cohort.loc[1, "SangerModelID"] = "a"
    elif defect == "excluded":
        excluded.loc[1] = ["B", "b"]
    elif defect == "lineage":
        pairs["OncotreeLineage"] = "x"
    elif defect == "missing":
        pairs = pairs[pairs.ModelID != "C"]
    elif defect == "axis":
        expression.loc[1, "ModelID"] = "D"
    elif defect == "key":
        pairs.loc[1, "DRUG_ID"] = ""
    elif defect == "lossy":
        pairs["DRUG_ID"] = np.arange(6, dtype=float)
    elif defect == "empty":
        cohort = cohort.iloc[:0]
    elif defect == "bool":
        pairs["LN_IC50"] = True
    else:
        pairs.loc[1, "LN_IC50"] = float(defect)
    with pytest.raises((AssertionError, ValueError)):
        centered(cohort, expression, pairs, excluded)


def test_constant_drug_shift_invariance(panel):
    locations, original = centered(*panel)
    panel[2].loc[panel[2].DRUG_ID.eq("1"), "LN_IC50"] += 1000
    shifted, models = centered(*panel)
    assert shifted.median_ln_ic50.tolist() == [5.0, 1103.0, -2.0]
    pd.testing.assert_frame_equal(original, models)
