"""Exercise the Phase 3 notebook handoffs with disposable data and registries."""

import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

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
    "303": (1, 2, 3, 6, 9),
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


def supply_discovery_fit(namespace, *, n_candidates=2):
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
                "median_loading_correlation": [0.9, 0.8],
                "minimum_loading_correlation": [0.8, 0.7],
                "median_score_correlation": [0.9, 0.8],
                "minimum_score_correlation": [0.8, np.nan],
                "is_recoverable": [True, True],
            }
        ),
        cross_method_match_summary=pd.DataFrame(
            {
                "ica_program": ["ICA_PROGRAM_01", "ICA_PROGRAM_02"],
                "cross_method_convergent": [True, False],
            }
        ),
        recoverable_ica_programs=["ICA_PROGRAM_01", "ICA_PROGRAM_02"],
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


def test_candidate_values_axes_and_serialized_bytes_rejected(workspace):
    for producer in ("300", "301", "302"):
        run_producer(producer)
    namespace = prepare("303")
    publication = namespace["publication"]
    before = Paths.artifact_registry.read_bytes()
    original = namespace["expression_harmonized"]
    try:
        namespace["expression_harmonized"] = original.iloc[::-1]
        with pytest.raises(AssertionError):
            run_cells("303", STAGES["303"], namespace)
        namespace["expression_harmonized"] = original.assign(**{"G1 (1)": np.nan})
        with pytest.raises(AssertionError):
            run_cells("303", STAGES["303"], namespace)
        namespace["expression_harmonized"] = original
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
            replace = Path.replace
            first_candidate = next(iter(transaction.candidates.values()))

            def interrupt(path, target):
                result = replace(path, target)
                if path == first_candidate:
                    raise KeyboardInterrupt
                return result

            injected.setattr(Path, "replace", interrupt)
        else:
            from pancancer_epigenetics import (
                phase2_reconstruction as publication_module,
            )

            refresh = publication_module.refresh_notebook_artifacts

            def interrupt_refresh(*args, **kwargs):
                refresh(*args, **kwargs)
                raise KeyboardInterrupt

            injected.setattr(
                publication_module, "refresh_notebook_artifacts", interrupt_refresh
            )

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
