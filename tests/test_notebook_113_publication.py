import hashlib
import json
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest

from pancancer_epigenetics import notebook_113 as handoff
from pancancer_epigenetics import notebook_800_inputs as downstream
from pancancer_epigenetics.utils import artifact_registry, paths
from pancancer_epigenetics.utils.file_checks import calculate_sha256

ROOT = Path(__file__).resolve().parents[1]
NOTEBOOK = next(
    (ROOT / "notebooks/phase1_data_acquisition_and_auditing").glob("113*.ipynb")
)
CELLS = json.loads(NOTEBOOK.read_text(encoding="utf-8"))["cells"]
GENES = [f"ENSG{i:011d}" for i in range(1, 5)]
LINEAGES = ["TCGA-LUAD", "TCGA-LUSC"]


def run_cells(env, *numbers):
    for number in numbers:
        source = "".join(CELLS[number - 1]["source"])
        exec(compile(source, f"{NOTEBOOK.name}:cell {number}", "exec"), env)


def write_json(path, document):
    path.write_text(json.dumps(document), encoding="utf-8")


def registry_entry(root, path, producer, shape, phase):
    return {
        "path": path.relative_to(root).as_posix(),
        "phase": phase,
        "status": "frozen",
        "artifact_role": "data",
        "producer": {"type": "notebook", "path": producer},
        "shape": list(shape),
        "size_bytes": path.stat().st_size,
        "sha256": calculate_sha256(path),
        "inputs": [],
    }


class LocalHandoff:
    def __init__(self, root, monkeypatch):
        self.root = root
        self.meta = root / downstream.METADATA_DIR
        self.meta.mkdir(parents=True)
        self.config = root / "config"
        self.config.mkdir()
        self.registry_path = self.config / "artifact_registry.json"
        raw_registry = self.config / "raw_data_registry.json"
        write_json(raw_registry, {})
        test_paths = SimpleNamespace(
            root=root,
            metadata=self.meta,
            config=self.config,
            raw_data_registry=raw_registry,
        )
        monkeypatch.setattr(paths, "Paths", test_paths)
        monkeypatch.setattr(artifact_registry, "Paths", test_paths)
        self.env = {}
        run_cells(self.env, 2)
        self.env["display"] = lambda value: None

        self.ledger = self.make_ledger()
        for name in ("SOURCE_FILE_INDEX", "PRIMARY_TUMOR_CANDIDATES"):
            self.ledger[handoff.IDENTITY].to_csv(self.env[name], index=False)
        tcga_path = self.meta / "tcga.csv"
        pd.DataFrame({"project_id": [LINEAGES[0]] * 9965}).to_csv(
            tcga_path, index=False
        )
        self.registry = {
            "schema_version": 1,
            "artifacts": {
                handoff.TCGA_ID: registry_entry(
                    root, tcga_path, "notebooks/203.ipynb", (9965, 1), 2
                )
            },
        }
        self.reference_path = self.meta / "shared.csv"
        self.set_reference(GENES[:2])
        gdc = self.config / "manifests/cptac3/gdc_metadata_cptac3_rnaseq.json"
        gdc.parent.mkdir(parents=True)
        write_json(gdc, {"data": {"hits": []}})
        gdc_sha = calculate_sha256(gdc)
        self.audit = self.meta / "111_cptac3_acquisition_audit_summary.json"
        write_json(
            self.audit,
            {"source_fingerprints": {"rnaseq": {"metadata": {"sha256": gdc_sha}}}},
        )
        snapshot = self.meta / "pilot.json"
        write_json(
            snapshot,
            {
                "query_sha256": hashlib.sha256(b"{}").hexdigest(),
                "originating_111_rnaseq_metadata_sha256": gdc_sha,
            },
        )
        self.env.update(
            GDC_PILOT_SNAPSHOT_PATH=snapshot,
            gdc_query_contract={},
            lineage_rules=pd.DataFrame({"tcga_lineage": LINEAGES}),
        )
        self.inventory = (
            self.meta / "112_cptac3_rna_simple_primary_technical_inventory.csv"
        )
        self.receipt = self.meta / "112_cptac3_qc_provenance_handoff.json"
        self.prepare_receipt()
        self.load_inputs()

    def make_ledger(self):
        records = []
        for index in range(3):
            case_id = f"00000000-0000-0000-0000-{index:012d}"
            file_id = f"00000000-0000-0001-0000-{index:012d}"
            filename = f"{file_id}.tsv"
            star = self.root / "data/raw/cptac3/rnaseq_star_counts" / file_id / filename
            star.parent.mkdir(parents=True)
            payload = (
                "gene_id\tunstranded\n" + "".join(f"{gene}.12\t5\n" for gene in GENES)
            ).encode()
            star.write_bytes(payload)
            records.append(
                {
                    "case_uuid": case_id,
                    "file_id": file_id,
                    "sample_uuid": f"00000000-0000-0002-0000-{index:012d}",
                    "aliquot_uuid": f"00000000-0000-0003-0000-{index:012d}",
                    "project_id": "CPTAC-3",
                    "case_submitter_id": f"000{index}",
                    "sample_submitter_id": "NA",
                    "aliquot_submitter_id": None,
                    "filename": filename,
                    "size_bytes": str(len(payload)),
                    "provider_md5": hashlib.md5(payload).hexdigest(),
                    "modality": "rnaseq",
                    "workflow_type": "STAR - Counts",
                    "platform": "Illumina",
                    "sample_type": "Primary Tumor",
                    "tissue_type": "Tumor",
                    "primary_site": "Bronchus and lung",
                    "disease_type": "Adenomas and Adenocarcinomas",
                    "sample_ancestry_ambiguous": "False",
                    "other_ambiguous_rna_flag": index == 1,
                    "primary_candidate_status": "SIMPLE_PRIMARY_CANDIDATE",
                    "cohort_provenance_status": "COHORT_LEVEL_EXTERNALITY_ASSUMED",
                    "donor_independence_status": "NOT_INDIVIDUALLY_VERIFIED",
                    "tcga_lineage": LINEAGES[0] if index < 2 else None,
                    "lineage_mapping_status": "ACCEPTED" if index < 2 else "UNMAPPED",
                }
            )
        return pd.DataFrame(records)

    def set_reference(self, ids, *, column="tumor_gene_id"):
        table = pd.DataFrame({column: ids})
        table.to_csv(self.reference_path, index=False)
        self.registry["artifacts"][handoff.SHARED_GENE_ID] = registry_entry(
            self.root, self.reference_path, handoff.SHARED_GENE_PRODUCER, table.shape, 4
        )
        self.save_registry()

    def save_registry(self):
        write_json(self.registry_path, self.registry)

    def prepare_receipt(self):
        self.ledger[handoff.IDENTITY].assign(
            n_gene_rows=len(GENES),
            n_duplicate_versionless_ids=0,
            unstranded_nonnegative_integer_vector=True,
            n_invalid_unstranded_gene_values=0,
            unstranded_gene_count_total=20,
            n_detected_star_genes=len(GENES),
        ).to_csv(self.inventory, index=False)
        self.receipt_data = {
            "schema_version": 1,
            "notebook": 112,
            "role": "RNA_SOURCE_TECHNICAL_CHARACTERIZATION",
            "data_access_scope": "AUDITED_NOTEBOOK_111_INPUTS_AND_LOCAL_STAR_COUNTS",
            "source_technical_audit_complete": True,
            "QC_eligibility_authorized": False,
            "cohort_frozen": False,
            "program_scores_computed": False,
            "biological_replication_performed": False,
            "source_scope": {"simple_primary_cases": len(self.ledger)},
            "technical_characterization": {
                "count_column": "unstranded",
                "source_files_characterized": len(self.ledger),
                "independent_sequencing_qc_performed": False,
                "empirical_qc_thresholds_applied": False,
                "qc_based_exclusions_applied": False,
            },
            "inputs": {
                name: self.fingerprint(path)
                for name, path in {
                    "acquisition_audit": self.audit,
                    "file_index": self.env["SOURCE_FILE_INDEX"],
                    "provisional_primary_files": self.env["PRIMARY_TUMOR_CANDIDATES"],
                }.items()
            },
            "outputs": {
                "technical_inventory": {
                    **self.fingerprint(self.inventory),
                    "rows": len(self.ledger),
                }
            },
        }
        self.save_receipt()

    def fingerprint(self, path):
        return {
            "path": path.relative_to(self.root).as_posix(),
            "sha256": calculate_sha256(path),
        }

    def save_receipt(self):
        write_json(self.receipt, self.receipt_data)

    def load_inputs(self):
        self.env["ledger"] = self.ledger.copy()
        run_cells(self.env, 3, 20, 46)

    def construct(self):
        self.load_inputs()
        run_cells(self.env, 61, 62, 63, *range(72, 78), *range(79, 84))

    def write_historical(self):
        self.construct()
        frames = self.env["candidate_tables"]
        cohort = frames["proposed_cohort"]
        output_receipts = {}
        for name, filename in handoff.OUTPUT_NAMES.items():
            frame = frames[name]
            path = self.meta / filename
            frame.to_csv(path, index=False)
            output_receipts[name] = {
                **self.fingerprint(path),
                "rows": frame.shape[0],
                "columns": frame.shape[1],
            }
        self.historical = {
            "schema_version": 1,
            "producer": "113_cptac3_external_cohort_construction",
            "created_at_utc": "2026-11-01T00:00:00+00:00",
            "source_project": "CPTAC-3",
            "reference_artifacts": {
                "tcga": handoff.TCGA_ID,
                "shared_genes": handoff.SHARED_GENE_ID,
            },
            "source_inputs": self.env["input_fingerprints"].copy(),
            "derived_outputs": output_receipts,
            "cohort": {
                "candidate_cases": len(self.ledger),
                "proposed_cases": len(cohort),
                "lineage_counts": {LINEAGES[0]: len(cohort)},
                "count_representation": "unstranded",
                "reference_gene_count": 2,
                "cohort_provenance_status": "COHORT_LEVEL_EXTERNALITY_ASSUMED",
                "donor_independence_status": "NOT_INDIVIDUALLY_VERIFIED",
            },
            "readiness": {
                "cohort_frozen": False,
                "external_analysis_authorized": False,
                "read_level_qc_status": "QC_UNASSESSED",
                "raw_count_compatibility": "COMPATIBLE_RAW_COUNTS",
                "cross_platform_comparability": "NOT_ESTABLISHED",
            },
            "software": {"pandas": "synthetic", "numpy": "synthetic"},
        }
        self.manifest_path = self.meta / handoff.MANIFEST_NAME
        write_json(self.manifest_path, self.historical)

    def bundle_bytes(self):
        return {
            name: (self.meta / name).read_bytes()
            for name in [*handoff.OUTPUT_NAMES.values(), handoff.MANIFEST_NAME]
            if (self.meta / name).is_file()
        }

    def publish(self):
        self.env["AUTHORIZE_SOURCE_BUNDLE_PUBLICATION"] = True
        run_cells(self.env, 84)


@pytest.fixture
def local(tmp_path, monkeypatch):
    return LocalHandoff(tmp_path, monkeypatch)


@pytest.fixture
def publication(local):
    local.write_historical()
    local.set_reference(GENES[:3])
    local.construct()
    return local


@pytest.mark.parametrize("n_genes", [1, 3, 4])
def test_reference_denominator_and_complete_coverage(local, n_genes):
    local.set_reference([f"{gene}.12" for gene in GENES[:n_genes]])
    local.construct()
    assert local.env["shared_gene_ids"].tolist() == GENES[:n_genes]
    assert local.env["compatibility_export"]["n_reference_genes"].eq(n_genes).all()


@pytest.mark.parametrize(
    ("field", "value", "message"),
    [
        ("sha256", "a" * 64, "sha256_mismatch"),
        ("size_bytes", 1, "size_mismatch"),
        ("shape", [7, 1], "shape mismatch"),
        (
            "producer",
            {"type": "notebook", "path": "notebooks/401.ipynb"},
            "Notebook 400",
        ),
        ("path", "metadata/absent.csv", "'missing'"),
    ],
)
def test_rejects_registered_identity_discrepancy(local, field, value, message):
    local.env["registry"]["artifacts"][handoff.SHARED_GENE_ID][field] = value
    with pytest.raises(ValueError, match=message):
        run_cells(local.env, 72)


@pytest.mark.parametrize(
    ("ids", "message"),
    [
        ([], "empty"),
        ([GENES[0], None], "missing, blank or invalid"),
        ([GENES[0], "   "], "missing, blank or invalid"),
        (["TP53"], "missing, blank or invalid"),
        ([GENES[0]] * 2, "duplicate normalized"),
        ([f"{GENES[0]}.1", f"{GENES[0]}.2"], "duplicate normalized"),
    ],
)
def test_rejects_malformed_gene_ids(local, ids, message):
    local.set_reference(ids)
    local.load_inputs()
    with pytest.raises(ValueError, match=message):
        run_cells(local.env, 72)


def test_rejects_missing_gene_id_column(local):
    local.set_reference(GENES, column="symbol")
    local.load_inputs()
    with pytest.raises(ValueError, match="missing tumor_gene_id"):
        run_cells(local.env, 72)


def test_incomplete_coverage_reports_case_file_and_gene(local):
    absent = "ENSG00000009999"
    local.set_reference([GENES[0], absent])
    local.load_inputs()
    run_cells(local.env, 61, 62, 63, *range(72, 77))
    assert not local.env["feature_coverage"]["complete_feature_coverage"].any()
    first, second = local.ledger.iloc[:2].itertuples(index=False)
    with pytest.raises(
        ValueError, match=f"Case {first.case_uuid}, file {first.file_id}: {absent}"
    ) as error:
        run_cells(local.env, 77)
    assert f"Case {second.case_uuid}, file {second.file_id}: {absent}" in str(
        error.value
    )
    assert (
        local.env["ledger"].loc[0, "eligibility_reason"]
        == "INCOMPLETE_FEATURE_COVERAGE"
    )


@pytest.mark.parametrize("issue", ["missing", "corrupt"])
def test_source_payload_failure_has_separate_diagnostic(local, issue):
    run_cells(local.env, 72)
    row = local.ledger.iloc[0]
    star = (
        local.root / "data/raw/cptac3/rnaseq_star_counts" / row.file_id / row.filename
    )
    if issue == "missing":
        star.unlink()
        with pytest.raises(FileNotFoundError, match="Missing STAR source files"):
            run_cells(local.env, 73)
    else:
        star.write_bytes(star.read_bytes().replace(b"\t5", b"\t6"))
        run_cells(local.env, 73)
        with pytest.raises(
            ValueError, match=f"STAR source processing failure.*{row.file_id}.*MD5"
        ):
            run_cells(local.env, 74)


def test_technical_receipt_and_exact_source_match(local):
    run_cells(local.env, 61, 62, 63)
    assert local.env["ledger"]["source_112_valid_count_vector"].eq("True").all()


@pytest.mark.parametrize(
    "name", ["acquisition_audit", "file_index", "provisional_primary_files"]
)
@pytest.mark.parametrize("field", ["sha256", "path"])
def test_stale_notebook_112_input_receipt(local, name, field):
    local.receipt_data["inputs"][name][field] = "altered"
    local.save_receipt()
    with pytest.raises(ValueError, match=f"input fingerprint mismatch: {name}"):
        run_cells(local.env, 61)


@pytest.mark.parametrize(
    ("section", "field", "value"),
    [
        (None, "schema_version", 2),
        (None, "source_technical_audit_complete", False),
        ("source_scope", "simple_primary_cases", 7),
        ("technical_characterization", "count_column", "stranded"),
        ("technical_characterization", "independent_sequencing_qc_performed", True),
    ],
)
def test_incompatible_notebook_112_scope(local, section, field, value):
    receipt = local.receipt_data[section] if section else local.receipt_data
    receipt[field] = value
    local.save_receipt()
    with pytest.raises(ValueError, match="Incompatible Notebook 112"):
        run_cells(local.env, 61)


def test_inventory_fingerprint_mismatch(local):
    local.inventory.write_bytes(local.inventory.read_bytes() + b"\n")
    with pytest.raises(ValueError, match="technical_inventory: SHA-256 mismatch"):
        run_cells(local.env, 61)


@pytest.mark.parametrize("identity", handoff.IDENTITY)
def test_rejects_technical_source_identity_mismatch(local, identity):
    local.env["ledger"][identity] = local.env["ledger"][identity].astype("string")
    local.env["ledger"].loc[0, identity] = "different"
    with pytest.raises(ValueError, match="identities differ from source candidates"):
        run_cells(local.env, 61, 62)


@pytest.mark.parametrize(
    ("column", "bad_value", "message"),
    [
        ("unstranded_nonnegative_integer_vector", pd.NA, "invalid vectors"),
        ("n_invalid_unstranded_gene_values", "1", "invalid vectors"),
        ("n_duplicate_versionless_ids", "1", "Duplicate version-normalized"),
    ],
)
def test_technical_count_diagnostics(local, column, bad_value, message):
    run_cells(local.env, 61, 62)
    local.env["tech_112"].loc[0, column] = bad_value
    with pytest.raises(ValueError, match=message):
        run_cells(local.env, 63)


def test_publication_disabled(local):
    publication = local
    publication.construct()
    before = publication.bundle_bytes()
    assert not before
    run_cells(publication.env, 84)
    assert publication.env["manifest"] is None
    assert publication.bundle_bytes() == before


@pytest.mark.parametrize("prior", ["absent", "stale", "incomplete"])
def test_authorized_reconstruction_is_consumable_by_notebook_800(publication, prior):
    if prior == "absent":
        for name in publication.bundle_bytes():
            (publication.meta / name).unlink()
    elif prior == "incomplete":
        publication.manifest_path.write_bytes(b"invalid manifest")
        (publication.meta / handoff.OUTPUT_NAMES["proposed_cohort"]).unlink()
    else:
        # A complete old bundle can authenticate with a different exclusion.
        name = "candidate_eligibility"
        path = publication.meta / handoff.OUTPUT_NAMES[name]
        historical = pd.read_csv(path, dtype="string", keep_default_na=False)
        historical.loc[2, ["lineage_mapping_status", "eligibility_reason"]] = [
            "AMBIGUOUS",
            "AMBIGUOUS_CANCER_LINEAGE",
        ]
        historical.to_csv(path, index=False)
        publication.historical["derived_outputs"][name]["sha256"] = calculate_sha256(
            path
        )
        write_json(publication.manifest_path, publication.historical)
        handoff.read_bundle(
            publication.meta,
            publication.root,
            publication.meta,
            downstream.SCHEMAS,
            set(LINEAGES),
        )

    for name, table in publication.env["candidate_tables"].items():
        publication.env["candidate_tables"][name] = table.iloc[::-1]
    registry_hash = publication.env["input_fingerprints"]["artifact_registry"]["sha256"]
    unrelated = publication.registry["artifacts"][handoff.TCGA_ID].copy()
    unrelated["path"] = "unrelated.csv"
    publication.registry["artifacts"]["unrelated"] = unrelated
    publication.save_registry()
    assert registry_hash != calculate_sha256(publication.registry_path)

    publication.publish()
    manifest = json.loads(publication.manifest_path.read_bytes())
    assert publication.env["output_schemas"] == downstream.SCHEMAS
    cohort, receipt = downstream.cohort_113(
        publication.root,
        publication.registry["artifacts"][handoff.SHARED_GENE_ID],
        lineage_counts={"TCGA-LUAD": 2},
        attrition={"ACCEPTED": 2, "UNMAPPED": 1},
    )
    assert set(cohort["case_uuid"]) == set(publication.ledger["case_uuid"].iloc[:2])
    assert receipt["readiness"] == handoff.READINESS
    assert "unrelated" in publication.registry["artifacts"]
    assert (
        len(
            artifact_registry.load_artifact_registry(publication.registry_path)[
                "artifacts"
            ]
        )
        == 3
    )
    assert publication.env["manifest"] == manifest
    assert manifest["source_inputs"]["artifact_registry"]["sha256"] == registry_hash
    assert manifest["source_inputs"]["shared_gene_reference"][
        "sha256"
    ] == calculate_sha256(publication.reference_path)
    assert manifest["cohort"]["reference_gene_count"] == 3
    assert manifest["cohort"]["lineage_counts"] == {"TCGA-LUAD": 2}
    assert (
        manifest["cohort"]["donor_independence_status"] == "NOT_INDIVIDUALLY_VERIFIED"
    )
    assert manifest["readiness"] == publication.historical["readiness"]
    for name, receipt in manifest["derived_outputs"].items():
        path = publication.root / receipt["path"]
        table = pd.read_csv(path, dtype="string", keep_default_na=False)
        assert calculate_sha256(path) == receipt["sha256"]
        assert table.shape == (receipt["rows"], receipt["columns"])
        assert table.iloc[0]["case_uuid"].startswith("000")
        if name == "proposed_cohort":
            assert table["sample_submitter_id"].eq("NA").all()
            assert table["aliquot_submitter_id"].eq("").all()
            assert table["other_ambiguous_rna_flag"].tolist() == ["True", "False"]
        if name == "raw_count_compatibility":
            assert pd.to_numeric(table["n_reference_genes_present"]).eq(3).all()
    assert not (publication.meta / ".113-publication").exists()


@pytest.mark.parametrize(
    "field",
    [
        *handoff.IDENTITY,
        "tcga_lineage",
        "lineage_mapping_status",
        "external_cohort_eligibility",
    ],
)
def test_membership_changes_block_even_with_authorization(publication, field):
    before = publication.bundle_bytes()
    tables = publication.env["candidate_tables"]
    ledger = tables["candidate_eligibility"]
    if field == "lineage_mapping_status":
        ledger.loc[2, field] = "AMBIGUOUS"
        ledger.loc[2, "eligibility_reason"] = "AMBIGUOUS_CANCER_LINEAGE"
    elif field == "external_cohort_eligibility":
        ledger.loc[0, "lineage_mapping_status"] = "UNMAPPED"
        ledger.loc[0, "tcga_lineage"] = None
        ledger.loc[0, "complete_feature_coverage"] = None
        ledger.loc[0, field] = "NOT_ELIGIBLE"
        ledger.loc[0, "eligibility_reason"] = "UNMAPPED_CANCER_LINEAGE"
        for name in ("proposed_cohort", "raw_count_compatibility"):
            tables[name] = tables[name].iloc[1:]
    else:
        for table in tables.values():
            if field in table:
                table.loc[0, field] = (
                    LINEAGES[1] if field == "tcga_lineage" else "changed"
                )
    with pytest.raises(
        ValueError, match="Candidate identities differ|Candidate eligibility differs"
    ):
        publication.publish()
    assert publication.bundle_bytes() == before


@pytest.mark.parametrize(
    "issue", ["excluded_case", "raw_count_rows", "cohort_metadata"]
)
def test_candidate_must_match_complete_current_results(publication, issue):
    before = publication.bundle_bytes()
    tables = publication.env["candidate_tables"]
    if issue == "excluded_case":
        tables["candidate_eligibility"] = tables["candidate_eligibility"].iloc[:2]
        message = "Candidate identities differ"
    elif issue == "raw_count_rows":
        tables["raw_count_compatibility"].loc[0, "source_112_n_gene_rows"] = 999
        message = "raw_count_compatibility differs"
    else:
        tables["proposed_cohort"].loc[0, "platform"] = "unexpected"
        message = "proposed_cohort differs"
    with pytest.raises(ValueError, match=message):
        publication.publish()
    assert publication.bundle_bytes() == before


def test_candidate_validation_failure_leaves_bundle_untouched(publication):
    before = publication.bundle_bytes()
    publication.env["candidate_tables"]["raw_count_compatibility"].loc[
        0, "complete_feature_coverage"
    ] = False
    with pytest.raises(ValueError, match="invalid complete_feature_coverage"):
        publication.publish()
    assert publication.bundle_bytes() == before


def test_inconsistent_candidate_disposition_is_rejected(
    publication,
):
    before = publication.bundle_bytes()
    ledger = publication.env["candidate_tables"]["candidate_eligibility"]
    ledger.loc[0, "external_cohort_eligibility"] = "NOT_ELIGIBLE"
    with pytest.raises(
        ValueError, match="Ledger eligibility dispositions are inconsistent"
    ):
        publication.publish()
    assert publication.bundle_bytes() == before


def test_unauthenticated_input_change_cannot_be_refingerprinted(publication):
    before = publication.bundle_bytes()
    publication.receipt.write_bytes(publication.receipt.read_bytes() + b"\n")
    with pytest.raises(
        ValueError, match="input changed after authentication: technical_handoff"
    ):
        publication.publish()
    assert publication.bundle_bytes() == before


def test_changed_relevant_registry_entry_blocks_publication(publication):
    before = publication.bundle_bytes()
    publication.registry["artifacts"][handoff.SHARED_GENE_ID]["sha256"] = "7" * 64
    publication.save_registry()
    with pytest.raises(
        ValueError, match="Registry declaration changed after authentication"
    ):
        publication.publish()
    assert publication.bundle_bytes() == before


def test_reread_of_same_size_reference_requires_new_coverage(publication):
    before = publication.bundle_bytes()
    publication.set_reference(GENES[1:])
    run_cells(publication.env, 3, 72)
    with pytest.raises(ValueError, match="inputs changed since the candidate handoff"):
        publication.publish()
    assert publication.bundle_bytes() == before


def test_staged_csv_semantic_mismatch_leaves_historical_bundle_untouched(
    publication, monkeypatch
):
    before = publication.bundle_bytes()
    to_csv = pd.DataFrame.to_csv

    def change_staged_csv(frame, path, **kwargs):
        to_csv(frame, path, **kwargs)
        if path.name == handoff.OUTPUT_NAMES["proposed_cohort"]:
            path.write_bytes(path.read_bytes().replace(b",0000,", b",0,"))

    monkeypatch.setattr(pd.DataFrame, "to_csv", change_staged_csv)
    with pytest.raises(ValueError, match="staged CSV differs from the candidate"):
        publication.publish()
    assert publication.bundle_bytes() == before


def test_staged_manifest_readback_leaves_historical_bundle_untouched(
    publication, monkeypatch
):
    before = publication.bundle_bytes()
    write_text = Path.write_text

    def change_staged_manifest(path, content, **kwargs):
        if path.name == handoff.MANIFEST_NAME:
            document = json.loads(content)
            document["source_inputs"]["shared_gene_reference"]["sha256"] = "7" * 64
            content = json.dumps(document)
        return write_text(path, content, **kwargs)

    monkeypatch.setattr(Path, "write_text", change_staged_manifest)
    with pytest.raises(ValueError, match="Staged Notebook 113 bundle differs"):
        publication.publish()
    assert publication.bundle_bytes() == before


@pytest.mark.parametrize("failure_point", ["replacement", "final_validation"])
@pytest.mark.parametrize("prior", ["complete", "incomplete", "absent"])
def test_controlled_publication_failure_restores_bundle(
    publication, monkeypatch, failure_point, prior
):
    if prior == "incomplete":
        publication.manifest_path.write_bytes(b"unverified manifest")
        (publication.meta / handoff.OUTPUT_NAMES["proposed_cohort"]).unlink()
    elif prior == "absent":
        for name in publication.bundle_bytes():
            (publication.meta / name).unlink()
    before = publication.bundle_bytes()
    replace = Path.replace
    read_bundle = handoff.read_bundle
    failed = False

    def fail_replace(path, destination):
        nonlocal failed
        if not failed and path.name == handoff.MANIFEST_NAME:
            failed = True
            raise OSError("controlled failure")
        return replace(path, destination)

    def fail_read(directory, *args):
        nonlocal failed
        if (
            directory == publication.meta
            and not failed
            and publication.bundle_bytes() != before
        ):
            failed = True
            raise OSError("controlled failure")
        return read_bundle(directory, *args)

    if failure_point == "replacement":
        monkeypatch.setattr(Path, "replace", fail_replace)
    else:
        monkeypatch.setattr(handoff, "read_bundle", fail_read)
    with pytest.raises(OSError, match="controlled failure"):
        publication.publish()
    assert failed
    assert publication.bundle_bytes() == before
    assert not (publication.meta / ".113-publication").exists()
