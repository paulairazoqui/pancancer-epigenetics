"""Synthetic execution of the TCGA integration and covariate notebooks."""

import json
from hashlib import md5, sha256
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from pancancer_epigenetics import publication_transaction as tx

from pancancer_epigenetics.phase2_reconstruction import Reconstruction
from pancancer_epigenetics.utils.artifact_registry import load_artifact_registry
from pancancer_epigenetics.utils.paths import Paths

NOTEBOOKS = {
    number: next(Paths.root.glob(f"notebooks/phase2*/{number}*.ipynb"))
    for number in (203, 204)
}
CELLS = {
    number: json.loads(path.read_bytes())["cells"] for number, path in NOTEBOOKS.items()
}
HM27 = "Illumina Human Methylation 27"
HM450 = "Illumina Human Methylation 450"
SCALED_CONSTANTS = {
    203: {
        34: {
            "9_973": "3",
            "COUNT = 44": "COUNT = 2",
            "COUNT = 88": "COUNT = 4",
            "COUNT = 36": "COUNT = 1",
            "COUNT = 8": "COUNT = 1",
            "9_965": "2",
        },
        46: {"== 1_620": "== 1"},
        50: {"8_345": "1", "407_696": "2"},
    },
    204: {3: {"9_965": "2"}},
}
OUTPUTS_203 = {
    "final_rna_counts": "expression/tcga_primary_tumor_rnaseq_final_case_level_unstranded_raw_counts.npy",
    "final_rna_feature_index": "expression/tcga_primary_tumor_rnaseq_final_case_level_gene_feature_index.csv",
    "final_hm27_methylation_betas": "methylation/tcga_primary_tumor_methylation_hm27_final_case_level_beta_values.npy",
    "final_hm450_methylation_betas": "methylation/tcga_primary_tumor_methylation_hm450_final_case_level_beta_values.npy",
    "final_shared_methylation_betas": "methylation/tcga_primary_tumor_methylation_shared_hm27_hm450_final_case_level_beta_values.npy",
    "final_sample_mapping": "metadata/tcga_primary_tumor_multiomic_final_case_level_sample_mapping.csv",
    "final_probe_mapping": "metadata/tcga_primary_tumor_methylation_final_probe_mapping.csv",
    "final_consumables_metadata": "metadata/tcga_primary_tumor_multiomic_final_consumables_metadata.json",
}


def run_cells(number, namespace, cells):
    for index in cells:
        cell = CELLS[number][index - 1]
        if cell["cell_type"] != "code":
            continue
        source = "".join(cell["source"])
        for literal, scaled in SCALED_CONSTANTS[number].get(index, {}).items():
            assert literal in source
            source = source.replace(literal, scaled)
        exec(compile(source, f"Notebook {number} cell {index}", "exec"), namespace)


# Exercise file authentication, policy selection, mapping and every output stage.
# The intermediate descriptive provenance audits require no inputs to these stages.
INTEGRATION_CELLS = [*range(2, 10), *range(18, 60)]
# Descriptive coverage and correlation summaries do not feed the covariate joins.
COVARIATE_CELLS = [*range(2, 31), 42, *range(49, 55), *range(57, 68)]


@pytest.fixture
def workspace(tmp_path, monkeypatch):
    for key in ("PANCANCER_REBUILD_203", "PANCANCER_REBUILD_204"):
        monkeypatch.setenv(key, "1")
    for key, relative in {
        "root": "",
        "config": "config",
        "artifact_registry": "config/artifact_registry.json",
        "raw_data_registry": "config/raw_data_registry.json",
        "tcga": "raw/tcga",
        "metadata": "interim/metadata",
        "expression": "interim/expression",
        "qc": "interim/qc",
        "methylation": "interim/methylation",
    }.items():
        monkeypatch.setattr(Paths, key, tmp_path / relative)
    import pancancer_epigenetics.utils.paths as project_paths

    monkeypatch.setattr(project_paths, "PROJECT_ROOT", tmp_path)
    for p in (
        Paths.config,
        Paths.metadata,
        Paths.expression,
        Paths.qc,
        Paths.methylation,
    ):
        p.mkdir(parents=True)
    Paths.raw_data_registry.write_text("{}", encoding="utf8")

    namespace = {"display": lambda _value: None}
    run_cells(203, namespace, [2, 3])
    input_names = {
        "RNA_FILE_INDEX_PATH": ("phase1.102.rnaseq_file_index", "102"),
        "RNA_COHORT_FREEZE_PATH": ("phase1.102.rnaseq_cohort_freeze", "102"),
        "METHYLATION_FILE_INDEX_PATH": ("phase1.105.methylation_file_index", "105"),
        "METHYLATION_COHORT_FREEZE_PATH": (
            "phase1.105.methylation_cohort_freeze",
            "105",
        ),
        "RAW_COUNT_MATRIX_PATH": ("phase2.201.candidate_raw_rna_counts", "201"),
        "RNA_GENE_FEATURE_INDEX_PATH": ("phase2.201.rna_gene_feature_index", "201"),
        "RNA_FILE_QC_INVENTORY_PATH": ("phase2.201.rna_file_qc_inventory", "201"),
        "RNA_RAW_COUNTS_METADATA_PATH": ("phase2.201.rna_raw_counts_metadata", "201"),
        "METHYLATION_QC_ANNOTATED_PAIR_INVENTORY_PATH": (
            "phase2.202.qc_annotated_candidate_pair_inventory",
            "202",
        ),
        "METHYLATION_FILE_QC_METRICS_PATH": (
            "phase2.202.methylation_file_qc_metrics",
            "202",
        ),
        "PROBE_LEVEL_QC_METRICS_PATH": ("phase2.202.probe_level_qc_metrics", "202"),
        "SHARED_PROBE_QC_INVENTORY_PATH": (
            "phase2.202.shared_probe_qc_inventory",
            "202",
        ),
    }
    registry = {"schema_version": 1, "artifacts": {}}

    def declare(artifact_id, number, path, shape=None):
        producer = next(
            os_path
            for os_path in Paths_original_notebooks
            if os_path.name.startswith(str(number))
        )
        contents = path.read_bytes() if path.exists() else b"superseded"
        registry["artifacts"][artifact_id] = {
            "path": path.relative_to(tmp_path).as_posix(),
            "phase": int(artifact_id[5]),
            "producer": {"type": "notebook", "path": producer.as_posix()},
            "status": "frozen",
            "artifact_role": "data",
            "size_bytes": len(contents),
            "sha256": sha256(contents).hexdigest(),
            "shape": shape,
            "inputs": [],
        }

    paths = {name: namespace[name] for name in input_names}

    def save_input(name, value):
        path = paths[name]
        path.parent.mkdir(parents=True, exist_ok=True)
        shape = None
        if isinstance(value, dict):
            path.write_text(json.dumps(value), encoding="utf8")
        elif path.suffix == ".npy":
            np.save(path, value)
            shape = list(value.shape)
        else:
            value.to_csv(path, index=False, sep="\t" if path.suffix == ".tsv" else ",")
            shape = list(value.shape)
        declare(*input_names[name], path, shape)
        return {
            "path": path.relative_to(tmp_path).as_posix(),
            "sha256": sha256(path.read_bytes()).hexdigest(),
        }

    pairs, rna_qc, methylation_qc, rna_index, methylation_index = [], [], [], [], []
    specs = [
        (2, "01A", 0.8, 1, HM450),
        (1, "01B", 0.6, 1, HM27),
        (3, "01A", 0.9, 1, HM450),
        (1, "01A", 0.95, 0, HM27),
        (3, "01B", 0.8, 0, HM450),
        (1, "01A", 0.7, 1, HM27),
    ]
    references = {HM27: ["cg2", "cg1", "cg_drop"], HM450: ["cg1", "cg_other", "cg2"]}
    for i, (case_no, sample_no, rna_metric, missing, platform) in enumerate(specs):
        case = f"TCGA-AB-{case_no:04d}"
        sample = f"{case}-{sample_no}"
        rna_id = f"rna-{i}"
        methyl_id = f"methyl-{i}"
        case_uuid = f"uuid-{case}"
        rna_aliquot = f"{sample}-01R-{i:04d}-01"
        methylation_aliquot = f"{sample}-01D-{i:04d}-02"
        pair = {
            "case_submitter_id": case,
            "sample_submitter_id": sample,
            "project_id": "TCGA-TEST",
            "rna_file_id": rna_id,
            "rna_file_name": "counts.tsv",
            "rna_case_uuid": case_uuid,
            "rna_aliquot_uuid": f"aliquot-{rna_id}",
            "rna_aliquot_submitter_id": rna_aliquot,
            "methylation_file_id": methyl_id,
            "methylation_file_name": "beta.tsv",
            "methylation_case_uuid": case_uuid,
            "methylation_aliquot_uuid": f"aliquot-{methyl_id}",
            "methylation_aliquot_submitter_id": methylation_aliquot,
            "methylation_platform": platform,
            "rna_qc_eligible_for_downstream_selection": True,
            "methylation_qc_eligible_for_downstream_selection": True,
            "pair_eligible_after_rna_qc": True,
            "pair_eligible_after_methylation_qc": True,
            "pair_rna_qc_status": "eligible",
            "pair_methylation_qc_status": "Eligible candidate pair after RNA-seq and methylation QC",
            "severe_qc_signal_count": 0,
            "methylation_qc_review_flag": False,
        }
        pairs.append(pair)
        rna_path = Paths.tcga / "star_counts" / rna_id / "counts.tsv"
        rna_path.parent.mkdir(parents=True)
        rna_path.write_text("synthetic", encoding="utf8")
        rna_qc.append(
            {
                "rna_file_id": rna_id,
                "case_submitter_id": case,
                "matrix_column_index": i,
                "rna_local_path": rna_path.relative_to(tmp_path).as_posix(),
                "gene_assigned_fraction_of_accounted": rna_metric,
                "rna_qc_eligible_for_downstream_selection": True,
                "rna_qc_eligibility_status": "eligible",
                "rna_qc_ineligibility_reason": "",
            }
        )
        rna_index.append(
            dict(
                file_id=rna_id,
                file_name="counts.tsv",
                project_id="TCGA-TEST",
                case_id=case,
                sample_id=sample,
            )
        )
        beta_text = ["NA" if missing else "0.125", "0.5", "0.75"]
        beta_bytes = "".join(
            f"{probe}\t{beta}\n" for probe, beta in zip(references[platform], beta_text)
        ).encode()
        beta_path = Paths.tcga / "methylation" / methyl_id / "beta.tsv"
        beta_path.parent.mkdir(parents=True)
        beta_path.write_bytes(beta_bytes)
        methylation_index.append(
            dict(
                file_id=methyl_id,
                file_name="beta.tsv",
                platform=platform,
                project_id="TCGA-TEST",
                case_uuid=case_uuid,
                case_submitter_id=case,
                sample_submitter_id=sample,
                aliquot_uuid=f"aliquot-{methyl_id}",
                aliquot_submitter_id=methylation_aliquot,
                file_size_bytes=len(beta_bytes),
                md5=md5(beta_bytes).hexdigest(),
            )
        )
        methylation_qc.append(
            dict(
                methylation_file_id=methyl_id,
                methylation_platform=platform,
                row_count=3,
                probe_ids_complete=True,
                probe_ids_unique=True,
                probe_count_matches_reference=True,
                probe_order_matches_reference=True,
                missing_beta_count=missing,
                missing_beta_fraction=missing / 3,
                numeric_beta_count=3 - missing,
                beta_values_finite=True,
                beta_below_zero_count=0,
                beta_above_one_count=0,
                **{
                    f"beta_{key}": 0.5
                    for key in "min q01 q05 median mean q95 q99 max sd".split()
                },
            )
        )

    # Alternative RNA and methylation payloads can pair with each other within sample.
    pairs.extend(
        [
            {
                **pairs[3],
                **{
                    key: value
                    for key, value in pairs[5].items()
                    if key.startswith("methylation_")
                },
            },
            {
                **pairs[5],
                **{
                    key: value
                    for key, value in pairs[3].items()
                    if key.startswith("methylation_")
                },
            },
        ]
    )
    save_input("METHYLATION_QC_ANNOTATED_PAIR_INVENTORY_PATH", pd.DataFrame(pairs))
    qc = save_input("RNA_FILE_QC_INVENTORY_PATH", pd.DataFrame(rna_qc))
    save_input("METHYLATION_FILE_QC_METRICS_PATH", pd.DataFrame(methylation_qc))
    save_input("RNA_FILE_INDEX_PATH", pd.DataFrame(rna_index))
    methylation = save_input(
        "METHYLATION_FILE_INDEX_PATH", pd.DataFrame(methylation_index)
    )
    save_input(
        "RNA_COHORT_FREEZE_PATH",
        {
            "derived_outputs": {
                "file_index": paths["RNA_FILE_INDEX_PATH"]
                .relative_to(tmp_path)
                .as_posix()
            },
            "cohort_counts": {"n_files": len(rna_index)},
        },
    )
    save_input(
        "METHYLATION_COHORT_FREEZE_PATH",
        {
            "versioned_outputs": {
                "file_index": {**methylation, "n_rows": len(methylation_index)}
            }
        },
    )
    features = save_input(
        "RNA_GENE_FEATURE_INDEX_PATH",
        pd.DataFrame(
            {
                "matrix_row_index": [0, 1],
                "gene_id": ["ENSG2.1", "ENSG1.1"],
                "gene_name": ["G2", "G1"],
                "gene_type": ["protein_coding"] * 2,
                "gene_id_base": ["ENSG2", "ENSG1"],
                "gene_id_is_versioned": [True] * 2,
            }
        ),
    )
    rna_counts = np.asfortranarray(np.arange(12, dtype=np.uint32).reshape(2, 6))
    matrix = save_input("RAW_COUNT_MATRIX_PATH", rna_counts)
    save_input(
        "RNA_RAW_COUNTS_METADATA_PATH",
        {
            "matrix": {**matrix, "shape": list(rna_counts.shape)},
            "gene_feature_index": features,
            "file_qc_inventory": qc,
            "integrity": {
                "raw_count_matrix_sha256": matrix["sha256"],
                "gene_feature_index_file_sha256": features["sha256"],
                "file_qc_inventory_sha256": qc["sha256"],
            },
        },
    )
    save_input(
        "PROBE_LEVEL_QC_METRICS_PATH",
        pd.DataFrame(
            [
                dict(
                    methylation_platform=platform,
                    platform_probe_order=i,
                    probe_id=probe,
                    probe_space_status=(
                        "shared" if probe in {"cg1", "cg2"} else "unique"
                    ),
                    missing_beta_fraction=0.01,
                    probe_qc_eligible_within_platform=probe
                    not in {"cg_other", "cg_drop"},
                )
                for platform, probes in references.items()
                for i, probe in enumerate(probes)
            ]
        ),
    )
    save_input(
        "SHARED_PROBE_QC_INVENTORY_PATH",
        pd.DataFrame(
            {
                "shared_probe_order": [0, 1],
                "probe_id": ["cg2", "cg1"],
                "hm27_probe_qc_eligible": True,
                "hm450_probe_qc_eligible": True,
                "shared_probe_qc_eligible": True,
                "hm27_missing_beta_fraction": 0.01,
                "hm450_missing_beta_fraction": 0.01,
            }
        ),
    )

    output_paths = {key: tmp_path / "interim" / rel for key, rel in OUTPUTS_203.items()}
    for key, path in output_paths.items():
        declare(
            f"phase2.203.{key}", 203, path, [99, 99] if path.suffix != ".json" else None
        )
    covariates = (
        Paths.metadata / "tcga_primary_tumor_multiomic_confounder_covariates.csv"
    )
    declare("phase2.204.confounder_covariates", 204, covariates, [99, 99])

    def write_registry():
        Paths.artifact_registry.write_text(json.dumps(registry), encoding="utf8")

    write_registry()
    return SimpleNamespace(
        root=tmp_path,
        paths=paths,
        outputs=output_paths,
        covariates=covariates,
        counts=rna_counts,
        registry=registry,
        write_registry=write_registry,
        save_input=save_input,
        pairs=pairs,
        methylation_qc=methylation_qc,
    )


Paths_original_notebooks = [
    p.relative_to(Paths.root) for p in Paths.root.glob("notebooks/phase*/*.ipynb")
]


def execute_203():
    namespace = {"display": lambda _value: None}
    run_cells(203, namespace, INTEGRATION_CELLS)
    return namespace


def write_covariate_sources(workspace, first_sex="female", *, invalid_cases=False):
    directory = Paths.tcga / "confounders"
    directory.mkdir(exist_ok=True)
    a, b = "TCGA-AB-0001", "TCGA-AB-0002"
    sample_a, sample_b = f"{a}-01A", f"{b}-01A"
    pd.DataFrame(
        [[sample_a, "TEST", 0.6, 0.5, 0.4, 0.3, 0.27]],
        columns=[
            "Sample ID",
            "Cancer type",
            "ESTIMATE",
            "ABSOLUTE",
            "LUMP",
            "IHC",
            "CPE",
        ],
    ).to_excel(
        directory / "41467_2015_BFncomms9971_MOESM1236_ESM.xlsx",
        sheet_name="Supp Data 1",
        startrow=3,
        index=False,
    )
    pd.DataFrame(
        {
            "sample": [f"{sample_a}-01D-0003-02"],
            "array": [sample_a[:15]],
            "call status": ["called"],
            "purity": [0.73],
            "ploidy": [2.0],
        }
    ).to_csv(
        directory / "TCGA_mastercalls.abs_tables_JSedit.fixed.txt",
        sep="\t",
        index=False,
    )
    (directory / "TCGA_all_leuk_estimate.masked.20170107.tsv").write_text(
        f"TEST\t{sample_b}-01D-0000-02\t0.1\nTEST\t{sample_b}-01D-0001-02\t0.2\n",
        encoding="utf8",
    )
    pd.DataFrame({"SetName": ["Module11_Prolif_score"], "Gene": ["G1"]}).to_excel(
        directory / "PanImmune_GeneSet_Definitions.xlsx",
        sheet_name="Genes",
        index=False,
    )
    (directory / "Scores_160_Signatures.tsv").write_text(
        f"Source\tSetName\t{sample_a}-01R-0003-01\nTEST\tModule11_Prolif_score\t0.43\n",
        encoding="utf8",
    )
    name = "gdc_tcga_case_demographics_2026-08-06.json"
    endpoint = "https://api.gdc.cancer.gov/cases"
    retrieval_time = "2026-08-06T12:20:09+00:00"
    release = "synthetic release"
    # GDC hits can arrive in any order. The covariate axis must follow 203.
    contents = json.dumps(
        {
            "endpoint": endpoint,
            "gdc_status": {"data_release": release},
            "retrieved_at_utc": retrieval_time,
            "requested_case_count": 2,
            "response": {
                "data": {
                    "hits": [
                        {"submitter_id": a if invalid_cases else b},
                        {"submitter_id": a, "demographic": {"sex_at_birth": first_sex}},
                    ]
                }
            },
        }
    ).encode()
    snapshot = directory / name
    snapshot.write_bytes(contents)
    Paths.raw_data_registry.write_text(
        json.dumps(
            {
                "tcga": {
                    "external_resources": {
                        "gdc_case_demographics": {
                            "canonical_dir": directory.relative_to(
                                workspace.root
                            ).as_posix(),
                            "endpoint_url": endpoint,
                            "data_release": release,
                            "query_scope": {
                                "requested_case_count": 2,
                                "entity": "cases",
                                "identifier": "submitter_id",
                                "requested_field": "demographic.sex_at_birth",
                            },
                            "files": {
                                name: {
                                    "role": "case_level_demographic_confounder_input",
                                    "size_bytes": len(contents),
                                    "sha256": sha256(contents).hexdigest(),
                                    "retrieved_at_utc": retrieval_time,
                                }
                            },
                        }
                    }
                },
            }
        ),
        encoding="utf8",
    )
    return snapshot


def execute_204():
    namespace = {"display": lambda _value: None}
    run_cells(204, namespace, COVARIATE_CELLS)
    return namespace


def test_reconstruct_and_handoff(workspace):
    state = execute_203()
    outputs = workspace.outputs
    assert set(state["unresolved_case_ids"]) == {"TCGA-AB-0003"}
    assert state["final_sample_mapping"]["rna_file_id"].tolist() == ["rna-3", "rna-0"]
    np.testing.assert_array_equal(
        np.load(outputs["final_rna_counts"]), workspace.counts[:, [3, 0]]
    )
    assert pd.read_csv(outputs["final_rna_feature_index"])["gene_id"].tolist() == [
        "ENSG2.1",
        "ENSG1.1",
    ]
    expected = {
        "final_hm27_methylation_betas": [[0.125], [0.5]],
        "final_hm450_methylation_betas": [[np.nan], [0.75]],
        "final_shared_methylation_betas": [[0.125, 0.75], [0.5, np.nan]],
    }
    for name, values in expected.items():
        matrix = np.load(outputs[name])
        np.testing.assert_array_equal(matrix, np.array(values, dtype=np.float32))
        assert matrix.dtype == np.float32 and matrix.flags.f_contiguous
    assert state["final_sample_mapping"][
        "hm450_matrix_column_index"
    ].isna().tolist() == [True, False]
    updated = load_artifact_registry(Paths.artifact_registry)["artifacts"]
    changed = {
        key
        for key, record in updated.items()
        if record != workspace.registry["artifacts"][key]
    }
    assert changed == {f"phase2.203.{key}" for key in outputs}

    write_covariate_sources(workspace, " FEMALE ")
    first = execute_204()["written_confounder_covariates"]
    assert first.columns.tolist() == [
        "final_sample_column_index",
        "case_submitter_id",
        "sample_submitter_id",
        "project_id",
        "methylation_platform",
        "absolute_call_status",
        "absolute_purity",
        "consensus_purity_estimate",
        "purity_availability",
        "leukocyte_fraction",
        "external_panimmune_proliferation_score",
        "gene_assigned_fraction_of_accounted",
        "missing_beta_fraction",
        "tissue_source_site",
        "rna_plate",
        "rna_center",
        "methylation_plate",
        "sex_at_birth",
    ]
    assert first["case_submitter_id"].tolist() == ["TCGA-AB-0001", "TCGA-AB-0002"]
    assert first.loc[0, "sex_at_birth"] == "female"
    assert first.loc[0, "absolute_purity"] == 0.73
    assert first.loc[0, "external_panimmune_proliferation_score"] == 0.43
    assert first.loc[1, "leukocyte_fraction"] == 0.1
    assert (
        first.loc[
            1,
            [
                "sex_at_birth",
                "absolute_purity",
                "external_panimmune_proliferation_score",
            ],
        ]
        .isna()
        .all()
    )
    assert b"\r\n" in workspace.covariates.read_bytes()
    current = load_artifact_registry(Paths.artifact_registry)["artifacts"]
    assert [key for key in current if current[key] != updated[key]] == [
        "phase2.204.confounder_covariates"
    ]

    write_covariate_sources(workspace, "male")
    assert (
        execute_204()["written_confounder_covariates"].loc[0, "sex_at_birth"] == "male"
    )
    workspace.covariates.write_bytes(b"stale superseded CSV")
    write_covariate_sources(workspace, "unknown")
    assert (
        execute_204()["written_confounder_covariates"].loc[0, "sex_at_birth"]
        == "unknown"
    )


@pytest.mark.parametrize("previous", ["complete", "stale", "incomplete"])
def test_replaces_previous_integration_bundle(workspace, previous):
    execute_203()
    paths = workspace.outputs
    old = paths["final_hm27_methylation_betas"]
    if previous == "stale":
        old.write_bytes(b"invalid previous artifact")
    if previous == "incomplete":
        old.unlink()
        paths["final_sample_mapping"].unlink()
    stale = old.with_name(f"{old.stem}.tmp{old.suffix}")
    stale.write_bytes(b"interrupted temporary matrix")
    stale_metadata = old.with_suffix(".build_metadata.tmp.json")
    stale_metadata.write_bytes(b'{"status":"constructed"}')
    abandoned = old.parent / ".phase2-203-candidate-abandoned"
    abandoned.mkdir()
    (abandoned / old.name).write_bytes(b"interrupted staged matrix")

    execute_203()
    assert (abandoned / old.name).read_bytes() == b"interrupted staged matrix"
    np.testing.assert_array_equal(np.load(old), [[0.125], [0.5]])
    assert paths["final_sample_mapping"].is_file()
    assert stale.read_bytes() == b"interrupted temporary matrix"
    assert stale_metadata.read_bytes() == b'{"status":"constructed"}'
    build = json.loads(old.with_suffix(".build_metadata.json").read_bytes())
    assert build["matrix_sha256"] == sha256(old.read_bytes()).hexdigest()
    assert build["status"] == "published"


@pytest.mark.parametrize(
    "fault",
    ["bytes", "shape", "producer", "payload", "probe_order", "rna_feature_order"],
)
def test_rejects_invalid_integration_inputs(workspace, fault):
    path = workspace.paths["RNA_FILE_QC_INVENTORY_PATH"]
    expected = "size"
    if fault == "bytes":
        path.write_bytes(path.read_bytes() + b"#")
    elif fault == "shape":
        workspace.registry["artifacts"]["phase2.201.rna_file_qc_inventory"]["shape"] = [
            1,
            1,
        ]
        workspace.write_registry()
        expected = "shape"
    elif fault == "producer":
        entry = workspace.registry["artifacts"]["phase2.201.rna_file_qc_inventory"]
        entry["producer"]["path"] = Paths_original_notebooks[0].as_posix()
        workspace.write_registry()
        expected = "declaration"
    elif fault in {"payload", "probe_order"}:
        payload = Paths.tcga / "methylation/methyl-3/beta.tsv"
        if fault == "payload":
            payload.write_bytes(payload.read_bytes().replace(b"0.125", b"0.135"))
            expected = "Payload identity"
        else:
            written = b"".join(reversed(payload.read_bytes().splitlines(keepends=True)))
            payload.write_bytes(written)
            key = "METHYLATION_FILE_INDEX_PATH"
            index = pd.read_csv(workspace.paths[key], sep="\t")
            index.loc[index.file_id.eq("methyl-3"), "md5"] = md5(written).hexdigest()
            record = workspace.save_input(key, index)
            workspace.save_input(
                "METHYLATION_COHORT_FREEZE_PATH",
                {
                    "versioned_outputs": {
                        "file_index": {**record, "n_rows": len(index)}
                    },
                },
            )
            workspace.write_registry()
            expected = "probe identity or order"
    else:
        key = "RNA_GENE_FEATURE_INDEX_PATH"
        features = pd.read_csv(workspace.paths[key]).iloc[::-1]
        record = workspace.save_input(key, features)
        receipt_path = workspace.paths["RNA_RAW_COUNTS_METADATA_PATH"]
        receipt = json.loads(receipt_path.read_bytes())
        receipt["integrity"]["gene_feature_index_file_sha256"] = record["sha256"]
        workspace.save_input("RNA_RAW_COUNTS_METADATA_PATH", receipt)
        workspace.write_registry()
        expected = "feature or sample axes"
    with pytest.raises(ValueError, match=expected):
        execute_203()
    assert not any(path.exists() for path in workspace.outputs.values())


def test_replacement_interruption_and_recovery(workspace, monkeypatch):
    first = execute_203()
    old_registry = Paths.artifact_registry.read_bytes()
    old_outputs = {name: path.read_bytes() for name, path in workspace.outputs.items()}
    state = {"display": lambda _value: None}
    run_cells(203, state, INTEGRATION_CELLS[:-1])
    closure = workspace.outputs["final_consumables_metadata"]
    journal = first["rebuild"].journal
    real_replace = tx.promote
    real_recover = Reconstruction._recover
    stale_path = workspace.outputs["final_hm450_methylation_betas"]

    def interrupted_rename(source, target, displaced):
        if target == stale_path:
            assert closure.read_bytes() == old_outputs["final_consumables_metadata"]
            raise KeyboardInterrupt("synthetic termination")
        return real_replace(source, target, displaced)

    def abandon_recovery(rebuild):
        if journal.exists():
            # An abruptly terminated kernel cannot enter its exception handler.
            raise KeyboardInterrupt("synthetic termination")
        real_recover(rebuild)

    with monkeypatch.context() as patch:
        patch.setattr(tx, "promote", interrupted_rename)
        patch.setattr(Reconstruction, "_recover", abandon_recovery)
        with pytest.raises(KeyboardInterrupt, match="synthetic termination"):
            run_cells(203, state, [59])
    assert journal.exists()
    assert closure.read_bytes() == old_outputs["final_consumables_metadata"]
    assert Paths.artifact_registry.read_bytes() == old_registry
    with pytest.raises(RuntimeError, match="pending recovery"):
        run_cells(204, {"display": lambda _value: None}, [2, 3])

    # The next authorized kernel restores the exact previous set before building.
    run_cells(203, {}, [2, 3])
    assert not journal.exists()
    assert {
        name: path.read_bytes() for name, path in workspace.outputs.items()
    } == old_outputs
    execute_203()
    assert closure.exists()


def test_failed_verification_restores_registry_and_outputs(workspace, monkeypatch):
    from pancancer_epigenetics import phase2_reconstruction

    execute_203()
    old_registry = load_artifact_registry(Paths.artifact_registry)
    old = {name: path.read_bytes() for name, path in workspace.outputs.items()}
    real_verify = phase2_reconstruction.verify_identity

    def fail_final_identity(path, record):
        if path == workspace.outputs["final_sample_mapping"]:
            raise ValueError("synthetic post-refresh verification failure")
        real_verify(path, record)

    monkeypatch.setattr(phase2_reconstruction, "verify_identity", fail_final_identity)
    with pytest.raises(ValueError, match="post-refresh"):
        execute_203()
    assert load_artifact_registry(Paths.artifact_registry) == old_registry
    assert {name: path.read_bytes() for name, path in workspace.outputs.items()} == old


@pytest.mark.parametrize(
    "fault",
    [
        "mapping_bytes",
        "metadata_bytes",
        "snapshot_bytes",
        "demographic_cases",
        "mapping_duplicate",
        "mapping_missing",
        "mapping_order",
    ],
)
def test_rejects_invalid_covariate_inputs(workspace, fault):
    execute_203()
    snapshot = write_covariate_sources(
        workspace, invalid_cases=fault == "demographic_cases"
    )
    mapping = workspace.outputs["final_sample_mapping"]
    metadata_path = workspace.outputs["final_consumables_metadata"]
    if fault.endswith("_bytes"):
        path = {
            "mapping_bytes": mapping,
            "metadata_bytes": metadata_path,
            "snapshot_bytes": snapshot,
        }[fault]
        path.write_bytes(path.read_bytes() + b" ")
    elif fault.startswith("mapping"):
        registry = load_artifact_registry(Paths.artifact_registry)
        metadata = json.loads(metadata_path.read_bytes())
        samples = pd.read_csv(mapping)
        if fault == "mapping_duplicate":
            samples.loc[1, "case_submitter_id"] = samples.loc[0, "case_submitter_id"]
        elif fault == "mapping_missing":
            samples = samples.iloc[:1]
        else:
            samples = samples.iloc[::-1].reset_index(drop=True)
            samples["final_sample_column_index"] = [0, 1]
        samples.to_csv(mapping, index=False)
        contents = mapping.read_bytes()
        fields = {"size_bytes": len(contents), "sha256": sha256(contents).hexdigest()}
        metadata["final_artifacts"]["sample_mapping"].update(fields, rows=len(samples))
        registry["artifacts"]["phase2.203.final_sample_mapping"].update(
            fields, shape=list(samples.shape)
        )
        contents = json.dumps(metadata).encode()
        metadata_path.write_bytes(contents)
        registry["artifacts"]["phase2.203.final_consumables_metadata"].update(
            size_bytes=len(contents), sha256=sha256(contents).hexdigest()
        )
        Paths.artifact_registry.write_text(json.dumps(registry), encoding="utf8")

    expected = {
        "demographic_cases": "GDC case correspondence",
        "mapping_duplicate": "axes are inconsistent",
        "mapping_missing": "axes are inconsistent",
        "mapping_order": "axes are inconsistent",
    }.get(fault, "Registered input identity")
    with pytest.raises(ValueError, match=expected):
        execute_204()
    assert not workspace.covariates.exists()


def test_unauthorized_runs_leave_previous_outputs_untouched(workspace, monkeypatch):
    execute_203()
    write_covariate_sources(workspace)
    execute_204()
    originals = {
        path: path.read_bytes()
        for path in [
            *workspace.outputs.values(),
            workspace.covariates,
            Paths.artifact_registry,
        ]
    }
    monkeypatch.delenv("PANCANCER_REBUILD_203")
    monkeypatch.delenv("PANCANCER_REBUILD_204")
    with pytest.raises(PermissionError, match="PANCANCER_REBUILD_203"):
        execute_203()
    with pytest.raises(PermissionError, match="PANCANCER_REBUILD_204"):
        execute_204()
    assert {path: path.read_bytes() for path in originals} == originals


def test_current_rna_input_can_change_published_identity(workspace):
    execute_203()
    key = "phase2.203.final_rna_counts"
    previous = load_artifact_registry(Paths.artifact_registry)["artifacts"][key]
    # Carry forward the published registry, then update the synthetic upstream receipt.
    workspace.registry["artifacts"].update(
        load_artifact_registry(Paths.artifact_registry)["artifacts"]
    )
    counts = workspace.counts.copy(order="F")
    counts[:, 3] += 20
    record = workspace.save_input("RAW_COUNT_MATRIX_PATH", counts)
    receipt_path = workspace.paths["RNA_RAW_COUNTS_METADATA_PATH"]
    receipt = json.loads(receipt_path.read_bytes())
    receipt["integrity"]["raw_count_matrix_sha256"] = record["sha256"]
    workspace.save_input("RNA_RAW_COUNTS_METADATA_PATH", receipt)
    workspace.write_registry()
    execute_203()
    current = load_artifact_registry(Paths.artifact_registry)["artifacts"][key]
    assert current["sha256"] != previous["sha256"]
    np.testing.assert_array_equal(
        np.load(workspace.outputs["final_rna_counts"]), counts[:, [3, 0]]
    )


def test_reordered_integration_sample_axis_is_rejected(workspace):
    state = {"display": lambda _value: None}
    run_cells(203, state, [cell for cell in INTEGRATION_CELLS if cell < 44])
    state["final_sample_mapping"] = state["final_sample_mapping"].iloc[::-1]
    with pytest.raises(ValueError, match="feature or sample axes"):
        run_cells(203, state, [44])
    assert not workspace.outputs["final_rna_counts"].exists()


def test_covariate_csv_candidate_must_round_trip(workspace, monkeypatch):
    execute_203()
    write_covariate_sources(workspace)
    state = {"display": lambda _value: None}
    run_cells(204, state, [cell for cell in COVARIATE_CELLS if cell < 65])
    original_write = Path.write_bytes

    def corrupt_covariate_candidate(path, contents):
        return original_write(path, contents.replace(b",female", b",male"))

    monkeypatch.setattr(Path, "write_bytes", corrupt_covariate_candidate)
    with pytest.raises(ValueError, match="did not round-trip"):
        run_cells(204, state, [65])
    assert not workspace.covariates.exists()
