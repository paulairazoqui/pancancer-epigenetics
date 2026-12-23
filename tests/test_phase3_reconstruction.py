"""Exercise the Phase 3 notebook handoffs with disposable data and registries."""

import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from pancancer_epigenetics import publication_transaction as tx

from pancancer_epigenetics import phase3_reconstruction as phase3
from pancancer_epigenetics.utils import paths as paths_module
from pancancer_epigenetics.utils.artifact_registry import load_artifact_registry
from pancancer_epigenetics.utils.file_checks import calculate_sha256
from pancancer_epigenetics.utils.paths import Paths

ROOT = Paths.root
DECLARATIONS = {
    key: entry
    for key, entry in load_artifact_registry(Paths.artifact_registry)[
        "artifacts"
    ].items()
    if key.startswith("phase3.")
}
NOTEBOOKS = {
    p.name[:3]: json.loads(p.read_bytes())["cells"]
    for p in (ROOT / phase3.NOTEBOOK_DIR).glob("3[01]*.ipynb")
}
SETUP = {
    "300": (2, 4, 8, 19, 23, 25),
    "301": (1, 2, 3, 4),
    "302": (1, 3, 6, 14, 20, 35, 38, 41, 42),
    "303": (1, 2, 3, 6, 9, 22),
    "306": (2, 3, 7, 8, 9, 21),
    "307": (2, 3),
    "308": (1, 2, 3, 5, 8, 9, 10),
    "309": (1, 2, 3, 4, 5, 6, 9, 10, 12),
    "310": (1, 2, 3, 4),
    "311": tuple(range(1, 36)) + (37,),
}
STAGES = {
    "300": (54,),
    "301": (22,),
    "302": (43,),
    "303": (24,),
    "306": (22,),
    "307": (14,),
    "308": (11,),
    "309": (25,),
    "310": (42, 43),
    "311": (38, 39, 40),
}
CLOSURES = dict(zip(STAGES, (55, 23, 45, 25, 23, 15, 14, 27, 45, 42)))


def run_cells(producer, indices, namespace):
    for index in indices:
        cell = NOTEBOOKS[producer][index]
        if cell["cell_type"] == "code":
            source = "".join(cell["source"])
            if producer == "311" and index in (11, 31):
                source = source.replace(" = 2000", " = 8")
            exec(
                compile(source, f"Notebook {producer} cell {index}", "exec"), namespace
            )


def identity(path):
    return {"size_bytes": path.stat().st_size, "sha256": calculate_sha256(path)}


def write_json(path, data):
    path.write_text(json.dumps(data), encoding="utf-8")


def write_raw_fixture(offset):
    rng = np.random.default_rng(18)
    n_models = 30
    model_ids = ["ACH-000837", *[f"TEST-{i:03d}" for i in range(n_models)]]
    # The known ambiguous Sanger ID remains attached to the other eligible model.
    sanger_ids = ["SIDM00117", "SIDM00117", *[f"SIDM{i:05d}" for i in range(29)]]
    labels = ["Lung", "Breast", "Ovary"]
    metadata = pd.DataFrame(
        {
            "ModelID": model_ids,
            "SangerModelID": sanger_ids,
            "COSMICID": [np.nan, *range(n_models)],
            "CellLineName": [f"Cell-{i}-{offset}" for i in range(n_models + 1)],
            "CCLEName": [f"CCLE-{i}" for i in range(n_models + 1)],
            "OncotreeLineage": [labels[i % 3] for i in range(n_models + 1)],
            "OncotreePrimaryDisease": "Synthetic disease",
            "OncotreeSubtype": "NA",
            "Age": rng.integers(20, 70, n_models + 1),
        }
    )
    for field in (
        "Sex",
        "PrimaryOrMetastasis",
        "SampleCollectionSite",
        "SourceType",
        "GrowthPattern",
        "FormulationID",
    ):
        metadata[field] = rng.choice(["first", "second"], n_models + 1)
    profiles = pd.DataFrame(
        {
            "ModelID": model_ids,
            "ProfileID": [f"PROFILE-{i}" for i in range(n_models + 1)],
            "Datatype": "rna",
            "Stranded": rng.choice(["stranded", "unstranded"], n_models + 1),
            "Source": "one source",
        }
    )
    expression = pd.DataFrame(
        rng.normal(size=(n_models + 1, 3)) + offset,
        columns=["G1 (1)", "G2 (2)", "G3 (3)"],
    )
    expression.insert(0, "", model_ids)
    expression = expression.iloc[::-1]
    for name, frame in {
        "Model.csv": metadata,
        "OmicsProfiles.csv": profiles,
        "OmicsDefaultModelProfiles.csv": profiles[["ModelID", "ProfileID"]].assign(
            ProfileType="rna"
        ),
        "OmicsExpressionProteinCodingGenesTPMLogp1.csv": expression,
        "OmicsSomaticMutations.csv": pd.DataFrame({"ModelID": model_ids}),
    }.items():
        frame.to_csv(Paths.depmap / name, index=False)

    response = pd.DataFrame(
        [
            {
                "SANGER_MODEL_ID": model_id,
                "DRUG_ID": drug_id,
                "DRUG_NAME": f"Drug-{drug_id}",
                "PUTATIVE_TARGET": "NA",
                "PATHWAY_NAME": None,
                "LN_IC50": i + offset + drug_id / 10,
                "AUC": i / 100 + drug_id / 1000,
                "Z_SCORE": i / 10 + drug_id / 100,
                "RMSE": np.nan if i % 2 else 0.25,
            }
            for i, model_id in enumerate(sanger_ids[1:])
            for drug_id in range(1, 3 + i % 2)
        ]
    )
    response.to_excel(
        Paths.gdsc / "GDSC2_fitted_dose_response_27Oct23.xlsx", index=False
    )
    raw = json.loads(
        (ROOT / "config/raw_data_registry.json").read_text(encoding="utf-8")
    )
    for dataset, directory in (("depmap", Paths.depmap), ("gdsc", Paths.gdsc)):
        for file in directory.iterdir():
            raw[dataset]["files"][file.name].update(identity(file))
    write_json(Paths.raw_data_registry, raw)


@pytest.fixture
def workspace(tmp_path, monkeypatch):
    monkeypatch.setattr(paths_module, "PROJECT_ROOT", tmp_path)
    for name in (
        "root",
        "config",
        "artifact_registry",
        "raw_data_registry",
        "metadata",
        "expression",
        "pharmacology",
        "cellline_programs",
        "qc",
        "depmap",
        "gdsc",
    ):
        monkeypatch.setattr(
            Paths, name, tmp_path / getattr(Paths, name).relative_to(ROOT)
        )
    for path in (Paths.config, Paths.depmap, Paths.gdsc):
        path.mkdir(parents=True, exist_ok=True)
    monkeypatch.setenv(phase3.AUTHORIZATION, "1")
    write_raw_fixture(offset=0)
    (Paths.config / "pharmacology_pair_exclusions.csv").write_text(
        "ModelID,SangerModelID,reason\nACH-000837,SIDM00117,ambiguous\n",
        encoding="utf-8",
    )
    previous = {
        key: {
            **entry,
            "shape": None if entry["path"].endswith(".json") else [1, 1],
            "size_bytes": 0,
            "sha256": "0" * 64,
        }
        for key, entry in DECLARATIONS.items()
    }
    write_json(Paths.artifact_registry, {"schema_version": 1, "artifacts": previous})
    return tmp_path


def supply_discovery_fit(namespace, *, n_candidates=2, recoverability=(True, True)):
    # Supply oriented arrays and structural evidence. The notebook still performs
    # Spearman testing, BH adjustment, selection, metadata assembly and publication.
    phenotype = namespace["selected_phenotype"].to_numpy()
    genes = namespace["expression"]
    unrelated = np.resize([1.0, -1.0], len(phenotype))
    scores = (phenotype, -phenotype)
    if n_candidates < 2:
        scores = (phenotype if n_candidates else -unrelated, unrelated)
    namespace.update(
        ica_scores=np.column_stack(scores),
        ica_loadings=np.array([[1.0, -0.2], [-0.1, 1.0], [0.4, 0.3]]),
        discovery_expression=genes,
        N_DISCOVERY_GENES=genes.shape[1],
        N_COMPONENTS=2,
        N_ICA_RUNS=2,
        RANDOM_SEED=31,
        ICA_STABILITY_THRESHOLD=0.70,
        N_NMF_RUNS=2,
        NMF_STABILITY_THRESHOLD=0.70,
        reference_ica_run={"seed": 31},
        reference_nmf_run={"seed": 31},
        nmf_program_metadata=pd.DataFrame({"is_recoverable": [True]}),
        ica_component_stability=pd.DataFrame(
            {
                "component_index": [0, 1],
                "median_loading_correlation": [0.9 if r else 0.69 for r in recoverability],
                "minimum_loading_correlation": [0.8, 0.7],
                "median_score_correlation": [0.9, 0.8],
                "minimum_score_correlation": [0.8, np.nan],
                "is_recoverable": list(recoverability),
            }
        ),
        cross_method_match_summary=pd.DataFrame(
            {
                "ica_program": ["ICA_PROGRAM_01", "ICA_PROGRAM_02"],
                "cross_method_convergent": [True, False],
            }
        ),
        recoverable_ica_programs=[
            f"ICA_PROGRAM_{index:02d}"
            for index, recoverable in enumerate(recoverability, start=1)
            if recoverable
        ],
    )
    run_cells("310", (17, 18, 36, 37, 38, 39, 40, 41), namespace)


def prepare(producer, *, n_candidates=2):
    namespace = {"display": lambda *args: None}
    try:
        run_cells(producer, SETUP[producer], namespace)
        if producer == "310":
            supply_discovery_fit(namespace, n_candidates=n_candidates)
        return namespace
    except BaseException:
        if "publication" in namespace:
            namespace["publication"].transaction.release_lock()
        raise


def run_producer(producer, *, n_candidates=2):
    namespace = prepare(producer, n_candidates=n_candidates)
    try:
        run_cells(producer, (*STAGES[producer], CLOSURES[producer]), namespace)
        return namespace
    finally:
        namespace["publication"].transaction.release_lock()


def run_chain():
    return {producer: run_producer(producer) for producer in STAGES}


def test_exact_declarations():
    assert phase3.OUTPUT_PATHS == {
        key: entry["path"] for key, entry in DECLARATIONS.items()
    }
    assert len(DECLARATIONS) == 17
    assert {phase3.notebook_path(producer) for producer in SETUP} == {
        entry["producer"]["path"] for entry in DECLARATIONS.values()
    }


@pytest.mark.parametrize("prior", ["absent", "complete", "stale", "incomplete"])
def test_phase3_publication_chain(workspace, prior):
    if prior != "absent":
        run_chain()
    previous = load_artifact_registry(Paths.artifact_registry)["artifacts"]
    if prior in {"stale", "incomplete"}:
        # Each producer starts with at least one stale or missing published file.
        for producer in STAGES:
            artifacts = [key for key in previous if key.split(".")[1] == producer]
            path = workspace / previous[artifacts[0]]["path"]
            if prior == "incomplete":
                path.unlink()
            else:
                path.write_bytes(b"superseded bytes")
    if prior != "absent":
        write_raw_fixture(offset=3)

    results = run_chain()
    after = load_artifact_registry(Paths.artifact_registry)["artifacts"]
    for key, entry in after.items():
        assert entry["sha256"] == calculate_sha256(workspace / entry["path"])
        assert entry["sha256"] != "0" * 64
        for field in entry.keys() - {"shape", "size_bytes", "sha256"}:
            assert entry[field] == previous[key][field]
    assert (
        after["phase3.300.shared_depmap_gdsc_models"]["sha256"]
        != previous["phase3.300.shared_depmap_gdsc_models"]["sha256"]
    )
    assert "ACH-000837" in set(results["301"]["shared_depmap_models"]["ModelID"])
    assert "ACH-000837" not in results["302"]["final_integrated_model_ids"]
    cohort = results["306"]["integrated_pharmacology_cohort"]
    assert cohort.loc[cohort["SangerModelID"].eq("SIDM00117"), "ModelID"].tolist() == [
        "TEST-000"
    ]
    assert results["311"]["candidate_program_ids"] == [
        "ICA_PROGRAM_01",
        "ICA_PROGRAM_02",
    ]
    assert set(results["311"]["robustness_metadata"]["program_categories"]) == set(
        results["311"]["candidate_program_ids"]
    )
    assert not list(workspace.rglob(".phase3-*-candidate-*"))
    assert not list(Paths.config.glob(".*.publication.json"))


def test_unauthorized_notebook_entrypoints(workspace, monkeypatch):
    run_chain()
    registry_before = Paths.artifact_registry.read_bytes()
    files_before = {
        key: identity(workspace / path) for key, path in phase3.OUTPUT_PATHS.items()
    }
    monkeypatch.delenv(phase3.AUTHORIZATION)
    for producer in STAGES:
        with pytest.raises(PermissionError, match=phase3.AUTHORIZATION):
            prepare(producer)
    assert Paths.artifact_registry.read_bytes() == registry_before
    assert files_before == {
        key: identity(workspace / path) for key, path in phase3.OUTPUT_PATHS.items()
    }


@pytest.mark.parametrize("n_candidates", [0, 1])
def test_311_consumes_only_current_selected_candidates(workspace, n_candidates):
    for producer in STAGES:
        results = run_producer(producer, n_candidates=n_candidates)
    candidate_ids = ["ICA_PROGRAM_01"] if n_candidates else []
    assert results["candidate_program_ids"] == candidate_ids
    metadata = results["robustness_metadata"]
    assert metadata["analysis_scope"]["candidate_program_count"] == n_candidates
    assert metadata["analysis_scope"]["candidate_program_ids"] == candidate_ids
    assert sorted(metadata["program_categories"]) == candidate_ids


@pytest.fixture
def discovery_inputs():
    scores = pd.DataFrame(
        {"ModelID": ["TEST-000"], "ICA_PROGRAM_01": [0.1], "ICA_PROGRAM_02": [0.2]}
    )
    associations = pd.DataFrame(
        {
            "program_id": ["ICA_PROGRAM_01", "ICA_PROGRAM_02"],
            "is_recoverable": [True, True],
            "spearman_rho": [1.0, -1.0],
            "p_value": [0.025, 1.0],
            "q_value": [0.05, 1.0],
            "passes_phenotype_fdr": [False, False],
        }
    )
    metadata = {
        "n_models": 1,
        "n_components": 2,
        "ica": {"n_recoverable": 2},
        "phenotype_association": {"fdr_threshold": 0.05, "n_fdr_candidates": 0},
    }
    return scores, associations, metadata


def test_discovery_accepts_complete_zero_candidate_evidence(discovery_inputs):
    assert phase3.validate_discovery(*discovery_inputs, fdr_threshold=0.05).empty


@pytest.mark.parametrize(
    ("column", "value"),
    [
        ("spearman_rho", np.nan),
        ("spearman_rho", -np.inf),
        ("spearman_rho", 1.01),
        ("p_value", np.nan),
        ("p_value", np.inf),
        ("p_value", -0.01),
        ("q_value", np.nan),
        ("q_value", np.inf),
        ("q_value", 1.01),
    ],
)
def test_discovery_rejects_invalid_recoverable_statistics(
    discovery_inputs, column, value
):
    _, associations, _ = discovery_inputs
    associations.loc[1, column] = value
    with pytest.raises(ValueError, match=rf"{column}.*ICA_PROGRAM_02"):
        phase3.validate_discovery(*discovery_inputs, fdr_threshold=0.05)


@pytest.mark.parametrize(
    ("defect", "message"),
    [
        ("missing_program_id", "Missing or duplicate identifiers"),
        ("blank_program_id", "Missing or invalid ICA program identifiers"),
        ("duplicate_program_id", "Missing or duplicate identifiers"),
        ("missing_program_row", "scores, associations and metadata disagree"),
        ("duplicate_score_id", "Missing or duplicate discovery score column"),
        ("missing_recoverability", "nonmissing booleans"),
        ("invalid_recoverability", "nonmissing booleans"),
        ("nonrecoverable_evidence", "nonrecoverable ICA programs.*ICA_PROGRAM_02"),
        ("recoverable_count", "recoverable program count disagrees"),
        ("selection_flag", "candidates disagree"),
        ("candidate_count", "candidates disagree"),
    ],
)
def test_discovery_rejects_incompatible_handoffs(discovery_inputs, defect, message):
    scores, associations, metadata = discovery_inputs
    if defect == "missing_program_id":
        associations.loc[1, "program_id"] = None
    elif defect == "blank_program_id":
        associations.loc[1, "program_id"] = " "
    elif defect == "duplicate_program_id":
        associations.loc[1, "program_id"] = associations.loc[0, "program_id"]
    elif defect == "missing_program_row":
        associations.drop(index=1, inplace=True)
    elif defect == "duplicate_score_id":
        scores.columns = ["ModelID", "ICA_PROGRAM_01", "ICA_PROGRAM_01"]
    elif defect == "missing_recoverability":
        associations["is_recoverable"] = pd.array([True, pd.NA], dtype="boolean")
    elif defect == "invalid_recoverability":
        associations["is_recoverable"] = [True, 0]
    elif defect == "nonrecoverable_evidence":
        associations.loc[1, "is_recoverable"] = False
        metadata["ica"]["n_recoverable"] = 1
    elif defect == "recoverable_count":
        metadata["ica"]["n_recoverable"] = 1
    elif defect == "selection_flag":
        associations.loc[0, "passes_phenotype_fdr"] = True
    elif defect == "candidate_count":
        metadata["phenotype_association"]["n_fdr_candidates"] = 1
    with pytest.raises(ValueError, match=message):
        phase3.validate_discovery(*discovery_inputs, fdr_threshold=0.05)


@pytest.mark.parametrize(
    ("family", "p_values", "message"),
    [
        ([True, True], [0.4, np.nan], r"p_value.*ICA_PROGRAM_02"),
        ([True, True], [np.inf, 0.4], r"p_value.*ICA_PROGRAM_01"),
        ([True, True], [0.4], r"Missing programs.*ICA_PROGRAM_02"),
        ([True, False], [0.4, 0.4], r"Unexpected programs.*ICA_PROGRAM_02"),
        ([True, True], [0.4, 0.4, 0.4], "Missing or duplicate identifiers"),
    ],
)
def test_310_validates_testing_family_before_bh(
    discovery_inputs, family, p_values, message
):
    scores, programs, _ = discovery_inputs
    programs["is_recoverable"] = family
    results = iter((0.2, p_value) for p_value in p_values)
    namespace = {
        "np": np,
        "pd": pd,
        "ica_program_metadata": programs,
        "ica_program_scores": scores,
        "selected_phenotype": [0.2],
        "recoverable_ica_programs": [
            "ICA_PROGRAM_01",
            "ICA_PROGRAM_02",
            "ICA_PROGRAM_02",
        ][: len(p_values)],
        "spearmanr": lambda *_: next(results),
        "validate_association_family": phase3.validate_association_family,
    }
    with pytest.raises(ValueError, match=message):
        run_cells("310", (37, 38, *STAGES["310"], CLOSURES["310"]), namespace)
    assert "q_value" not in namespace["phenotype_associations"]


@pytest.fixture
def discovery_workspace(workspace):
    for producer in list(STAGES)[:-2]:
        run_producer(producer)
    return workspace


def test_310_rejects_undefined_association_before_publication(
    discovery_workspace, monkeypatch
):
    namespace = {"display": lambda *args: None}
    run_cells("310", SETUP["310"], namespace)
    spearmanr = namespace["spearmanr"]

    def undefined_p_value(scores, phenotype):
        rho, p_value = spearmanr(scores, phenotype)
        return rho, np.nan if scores.name == "ICA_PROGRAM_02" else p_value

    monkeypatch.setitem(namespace, "spearmanr", undefined_p_value)
    before = Paths.artifact_registry.read_bytes()
    try:
        with pytest.raises(ValueError, match=r"p_value.*ICA_PROGRAM_02"):
            supply_discovery_fit(namespace, n_candidates=0)
            run_cells("310", (*STAGES["310"], CLOSURES["310"]), namespace)
        assert "q_values" not in namespace
        assert namespace["publication"].outputs == {}
        assert Paths.artifact_registry.read_bytes() == before
        assert not Paths.cellline_programs.exists()
    finally:
        namespace["publication"].transaction.release_lock()


def test_310_and_311_preserve_missing_nonrecoverable_statistics(discovery_workspace):
    namespace = {"display": lambda *args: None}
    run_cells("310", SETUP["310"], namespace)
    try:
        supply_discovery_fit(namespace, n_candidates=0, recoverability=(True, False))
        run_cells("310", (*STAGES["310"], CLOSURES["310"]), namespace)
    finally:
        namespace["publication"].transaction.release_lock()
    associations = namespace["program_discovery_summary"]
    assert associations["is_recoverable"].tolist() == [True, False]
    assert associations[["spearman_rho", "p_value", "q_value"]].isna().all(
        axis=1
    ).tolist() == [False, True]
    assert run_producer("311")["candidate_program_ids"] == []


@pytest.mark.parametrize(
    ("column", "value"), [("p_value", np.nan), ("q_value", np.inf)]
)
def test_311_rejects_authenticated_undefined_handoff(
    discovery_workspace, column, value
):
    run_producer("310", n_candidates=0)
    registry = load_artifact_registry(Paths.artifact_registry)
    record = registry["artifacts"]["phase3.310.program_phenotype_associations"]
    path = discovery_workspace / record["path"]
    associations = phase3.read_csv(path)
    associations.loc[1, column] = value
    associations.to_csv(path, index=False)
    record.update(identity(path))
    write_json(Paths.artifact_registry, registry)
    before = Paths.artifact_registry.read_bytes()

    namespace = {"display": lambda *args: None}
    try:
        with pytest.raises(ValueError, match=rf"{column}.*ICA_PROGRAM_02"):
            run_cells("311", (*SETUP["311"], *STAGES["311"]), namespace)
        assert "robustness_data" not in namespace
        assert namespace["publication"].outputs == {}
        assert Paths.artifact_registry.read_bytes() == before
    finally:
        namespace["publication"].transaction.release_lock()


def test_input_corruption_rejected_by_notebook_load_cell(workspace):
    run_producer("300")
    path = workspace / phase3.OUTPUT_PATHS["phase3.300.shared_depmap_gdsc_models"]
    with path.open("r+b") as handle:
        handle.seek(-3, os.SEEK_END)
        handle.write(b"x")
    before = Paths.artifact_registry.read_bytes()
    with pytest.raises(ValueError, match="registered SHA-256"):
        prepare("301")
    assert Paths.artifact_registry.read_bytes() == before


@pytest.mark.parametrize(
    ("defect", "message"),
    [
        ("producer", "Unexpected declaration"),
        ("path", "Unexpected declaration"),
        ("shape", "Incorrect registered shape"),
        ("keys", "Missing or duplicate identifiers"),
    ],
)
def test_input_declaration_and_axes_checked(workspace, defect, message):
    run_producer("300")
    registry = load_artifact_registry(Paths.artifact_registry)
    artifact = registry["artifacts"]["phase3.300.shared_depmap_gdsc_models"]
    if defect == "producer":
        artifact["producer"]["path"] = phase3.notebook_path("301")
    elif defect == "path":
        artifact["path"] = "data/interim/metadata/incorrect.csv"
    elif defect == "shape":
        artifact["shape"][0] += 1
    else:
        path = workspace / artifact["path"]
        frame = phase3.read_csv(path)
        frame.loc[1, "ModelID"] = frame.loc[0, "ModelID"]
        frame.to_csv(path, index=False)
        artifact.update(identity(path))
    write_json(Paths.artifact_registry, registry)
    # Producer 301's own declaration check would also reject an extra 301 entry.
    with pytest.raises(ValueError, match=message):
        phase3.read_artifact(
            "phase3.300.shared_depmap_gdsc_models",
            workspace / phase3.OUTPUT_PATHS["phase3.300.shared_depmap_gdsc_models"],
        )


def test_csv_numeric_missingness_and_literal_tokens(tmp_path):
    original = pd.DataFrame(
        {
            "label": ["001", "NA", "", None],
            "statistic": [0.12345678901234568, np.nan, np.inf, -np.inf],
            "optional_flag": pd.array([True, False, pd.NA, False], dtype="boolean"),
            "integer": pd.array([2**61 + 1, None, 0, 1], dtype="Int64"),
        }
    )
    path = tmp_path / "candidate.csv"
    original.to_csv(path, index=False)
    restored = phase3.verify_csv(path, original)
    assert restored.loc[0, "label"] == "001"
    assert restored.loc[1, "label"] == "NA"
    assert restored["label"].isna().tolist() == [False, False, True, True]
    assert restored.loc[0, "integer"] == 2**61 + 1


def test_raw_authentication_and_pair_exclusion_fail_closed(workspace):
    raw = Paths.depmap / "Model.csv"
    with raw.open("ab") as handle:
        handle.write(b"unexpected")
    with pytest.raises(ValueError, match="registered size"):
        prepare("300")
    write_raw_fixture(offset=0)
    run_producer("300")
    run_producer("301")
    (Paths.config / "pharmacology_pair_exclusions.csv").write_text(
        "ModelID,SangerModelID,reason\nother,SIDM00117,fixture\n", encoding="utf-8"
    )
    with pytest.raises(ValueError, match="ACH-000837"):
        prepare("302")


@pytest.fixture
def expression_workspace(workspace):
    for producer in ("300", "301", "302"):
        run_producer(producer)
    return workspace


def test_303_publishes_rounded_float32_expression(expression_workspace):
    namespace = run_producer("303")
    source = namespace["expression"]
    expected = source.loc[source["ModelID"].isin(namespace["cohort"]["ModelID"])]
    expected_features = expected.drop(columns="ModelID").to_numpy()
    rounded_features = expected_features.astype("float32")
    assert expected_features.dtype == np.dtype("float64")
    assert (expected_features != rounded_features.astype("float64")).any()

    artifact_id = "phase3.303.harmonized_expression"
    path = expression_workspace / phase3.OUTPUT_PATHS[artifact_id]
    published = phase3.read_artifact(artifact_id, path)
    pd.testing.assert_index_equal(published.columns, expected.columns)
    pd.testing.assert_series_equal(
        published["ModelID"], expected["ModelID"].reset_index(drop=True)
    )
    features = published.drop(columns="ModelID")
    assert features.dtypes.eq(np.dtype("float32")).all()
    np.testing.assert_array_equal(features.to_numpy(), rounded_features)


@pytest.mark.parametrize(
    ("defect", "error", "message"),
    [
        ("value", AssertionError, "values are different"),
        ("dtype", AssertionError, "dtype"),
        ("model_order", AssertionError, "values are different"),
        ("model_membership", ValueError, "Different identifier sets"),
        ("gene_order", AssertionError, "columns"),
        ("missing_value", AssertionError, "values are different"),
    ],
)
def test_303_rejects_invalid_expression(expression_workspace, defect, error, message):
    namespace = prepare("303")
    publication = namespace["publication"]
    before = Paths.artifact_registry.read_bytes()
    try:
        expression = namespace["expression_harmonized"]
        first_row = expression.index[0]
        gene = "G1 (1)"
        if defect == "value":
            expression.at[first_row, gene] = np.nextafter(
                expression.at[first_row, gene], np.float32(np.inf)
            )
        elif defect == "dtype":
            expression[gene] = expression[gene].astype("float64")
        elif defect == "model_order":
            expression = expression.iloc[::-1]
        elif defect == "model_membership":
            expression = expression.iloc[1:]
        elif defect == "gene_order":
            expression = expression[["ModelID", "G2 (2)", gene, "G3 (3)"]]
        else:
            expression.at[first_row, gene] = np.nan
        namespace["expression_harmonized"] = expression
        with pytest.raises(error, match=message):
            run_cells("303", STAGES["303"], namespace)
        assert not publication.transaction.candidates
    finally:
        publication.transaction.release_lock()
    assert Paths.artifact_registry.read_bytes() == before


def test_303_rejects_corrupted_staged_expression(expression_workspace):
    namespace = prepare("303")
    publication = namespace["publication"]
    before = Paths.artifact_registry.read_bytes()
    try:
        run_cells("303", STAGES["303"], namespace)
        candidate = next(iter(publication.transaction.candidates.values()))
        candidate.write_bytes(b"corrupt staged output")
        with pytest.raises(ValueError, match="registered size"):
            run_cells("303", [CLOSURES["303"]], namespace)
    finally:
        publication.transaction.release_lock()
    assert Paths.artifact_registry.read_bytes() == before


@pytest.mark.parametrize("interrupt_at", ["promotion", "after_refresh"])
def test_interrupted_bundle_recovery(workspace, interrupt_at):
    for producer in ("300", "301", "302", "303", "306"):
        run_producer(producer)
    before = load_artifact_registry(Paths.artifact_registry)["artifacts"]
    namespace = prepare("306")
    namespace["gdsc_eligible"]["RMSE"] = 0.5
    namespace["drug_response"]["RMSE"] = 0.5
    run_cells("306", STAGES["306"], namespace)
    transaction = namespace["publication"].transaction
    response_id = "phase3.306.gdsc_drug_response"
    with pytest.MonkeyPatch.context() as injected:
        if interrupt_at == "promotion":
            replace = tx.promote
            first_candidate = next(iter(transaction.candidates.values()))

            def interrupt(path, target, displaced):
                result = replace(path, target, displaced)
                if path == first_candidate:
                    raise KeyboardInterrupt
                return result

            injected.setattr(tx, "promote", interrupt)
        else:
            replace = tx.promote

            def interrupt_refresh(path, target, displaced):
                result = replace(path, target, displaced)
                if target == transaction.registry_path:
                    raise KeyboardInterrupt
                return result

            injected.setattr(tx, "promote", interrupt_refresh)

        # Emulate process loss by interrupting the attempted in-kernel rollback.
        def lost_kernel():
            raise OSError("process stopped during publication")

        injected.setattr(transaction, "_recover", lost_kernel)
        with pytest.raises(RuntimeError, match="recovery is pending"):
            run_cells("306", [CLOSURES["306"]], namespace)
        current = load_artifact_registry(Paths.artifact_registry)["artifacts"]
        assert (current[response_id] != before[response_id]) == (
            interrupt_at == "after_refresh"
        )
        assert transaction.journal.exists()
        with pytest.raises(RuntimeError, match="recovery is pending"):
            prepare("307")

    restarted = prepare("306")
    restarted["publication"].transaction.release_lock()
    assert load_artifact_registry(transaction.registry_path)["artifacts"] == before
    assert not transaction.journal.exists()
    for key in namespace["publication"].outputs:
        entry = before[key]
        assert identity(workspace / entry["path"]) == {
            field: entry[field] for field in ("size_bytes", "sha256")
        }


def test_empty_recoverable_family_and_stale_provenance(discovery_workspace):
    from pancancer_epigenetics import discovery

    namespace = {"display": lambda *args: None}
    run_cells("310", SETUP["310"], namespace)
    try:
        supply_discovery_fit(namespace, n_candidates=0, recoverability=(False, False))
        run_cells("310", (*STAGES["310"], CLOSURES["310"]), namespace)
    finally:
        namespace["publication"].transaction.release_lock()
    metadata = namespace["program_discovery_metadata"]
    assert metadata["phenotype_association"]["state"] == "no_recoverable_components"
    assert metadata["phenotype_association"]["family"] == []
    assert run_producer("311")["robustness_metadata"]["resampling"]["bootstrap_iterations"] == 0
    manifest = Paths.root / phase3.COMPANIONS["308"][2]
    original = json.loads(manifest.read_bytes())
    for field in ("definition", "mask_sha256", "exclusion_sha256", "gene_axis", "outputs"):
        write_json(manifest, dict(original, **{field: "stale"}))
        with pytest.raises(ValueError, match="Stale phenotype"):
            discovery.authenticate_reference()
    write_json(manifest, original)
    center = Paths.root / phase3.COMPANIONS["308"][0]
    center.write_bytes(center.read_bytes() + b"\n")
    with pytest.raises(ValueError, match="Stale phenotype"):
        discovery.authenticate_reference()


def test_response_blind_recovery_and_dynamic_family():
    import ast
    for i in range(5, 37):
        source = "".join(NOTEBOOKS["310"][i]["source"])
        names = {n.id for n in ast.walk(ast.parse(source)) if isinstance(n, ast.Name)}
        assert not names.intersection({"selected_phenotype", "transcriptome_phenotype"})
    stability = pd.DataFrame({"median_loading_correlation": [.70, .69, .81, .92],
                              "median_score_correlation": [.70, .94, .69, .85]})
    run_cells("310", [15], {"ica_component_stability": stability})
    assert stability.is_recoverable.tolist() == [True, False, False, True]
    np.testing.assert_allclose(phase3.bh([.04, .9, .01]), [.06, .9, .03])


def test_outcome_only_perturbation():
    from pancancer_epigenetics import discovery
    from scipy.stats import spearmanr

    terms = ["new_axis", "other", "excluded"]
    scores = pd.DataFrame({"new_axis": range(48), "other": np.tile([1, 2], 24),
                           "excluded": range(48), "ModelID": [str(i) for i in range(48)]})
    metadata = pd.DataFrame({"program_id": terms, "is_recoverable": [True, True, False]})
    chosen = []
    for y in (scores.new_axis, scores.other):
        namespace = dict(ica_program_scores=scores.copy(), ica_program_metadata=metadata.copy(),
                         selected_phenotype=y, recoverable_ica_programs=terms[:2], discovery=discovery,
                         np=np, pd=pd, spearmanr=spearmanr, ica_program_discovery_summary=metadata.assign(program_status="fixture"),
                         validate_association_family=phase3.validate_association_family)
        run_cells("310", range(37, 41), namespace)
        result = namespace["program_discovery_summary"]
        pd.testing.assert_frame_equal(scores, namespace["ica_program_scores"])
        pd.testing.assert_frame_equal(metadata, namespace["ica_program_metadata"])
        chosen.append(result.loc[result.passes_phenotype_fdr, "program_id"].tolist())
        assert np.isnan(result.q_value.iloc[-1])
    assert chosen == [["new_axis"], ["other"]]


def test_production_configuration_and_empty_cross_method():
    namespace = dict(pd=pd, np=np, recoverable_ica_programs=[], recoverable_nmf_programs=[])
    run_cells("310", [6, *range(31, 36)], namespace)
    assert namespace["N_COMPONENTS"] == 50 and namespace["N_DISCOVERY_GENES"] == 5000
    assert namespace["N_ICA_RUNS"] == 20 and namespace["RANDOM_SEED"] == 20260812
    assert namespace["cross_method_match_summary"].empty
    for n, i, key in (("309", 17, "N_BOOTSTRAP"), ("311", 11, "N_BOOTSTRAP"),
                      ("311", 31, "N_PERMUTATIONS")):
        assert f"{key} = 2000" in "".join(NOTEBOOKS[n][i]["source"])


def test_cell_to_structural_handoff(discovery_workspace, monkeypatch):
    """Fifty supplied score columns, one recoverable. No decomposition or production inputs."""
    from pancancer_epigenetics import phase4_handoff as h

    ns = {"display": lambda *args: None}
    run_cells("310", SETUP["310"], ns)
    try:
        supply_discovery_fit(ns)
        rng = np.random.default_rng(118)
        scores = rng.normal(size=(30, 50))
        scores[:, 4] = ns["selected_phenotype"].to_numpy()
        stable = np.arange(50) == 4
        ns.update(N_COMPONENTS=50, ica_scores=scores,
                  ica_loadings=rng.normal(size=(3, 50)),
                  ica_component_stability=pd.DataFrame(dict(
                      component_index=np.arange(50), median_loading_correlation=np.where(stable, .8, .6),
                      minimum_loading_correlation=.3, median_score_correlation=.75,
                      minimum_score_correlation=.5, is_recoverable=stable)),
                  recoverable_ica_programs=["ICA_PROGRAM_05"],
                  cross_method_match_summary=pd.DataFrame(dict(
                      ica_program=["ICA_PROGRAM_05"], cross_method_convergent=[False])))
        run_cells("310", (17, 18, *range(36,44), 45), ns)
    finally:
        ns["publication"].transaction.release_lock()
    result = run_producer("311")
    assert result["candidate_program_ids"] == ["ICA_PROGRAM_05"]
    robust, loadings, scores, expression, parents = h.cell_inputs()
    assert loadings.shape == (3, 51) and scores.shape == (30, 51)
    assert robust.program_id.tolist() == ["ICA_PROGRAM_05"]
    assert parents["phase3.310.ica_program_scores"]["shape"] == [30, 51]
    path = Paths.root / phase3.OUTPUT_PATHS["phase3.311.program_robustness_summary"]
    path.write_bytes(path.read_bytes() + b"\n")
    with pytest.raises(ValueError, match="registered size"):
        h.cell_inputs()
