"""Exercise Notebook 108's acquisition and publication cells with local fixtures."""

import gzip
import json
from hashlib import md5
from pathlib import Path

import pandas as pd
import pytest

from pancancer_epigenetics import notebook_108 as publication
from pancancer_epigenetics.phase2_reconstruction import Reconstruction
from pancancer_epigenetics.utils.paths import Paths

ROOT = Paths.root
CELLS = json.loads((ROOT / publication.NOTEBOOK).read_bytes())["cells"]
MAF_HEADER = (
    "Hugo_Symbol Chromosome Start_Position End_Position Reference_Allele "
    "Tumor_Seq_Allele1 Tumor_Seq_Allele2 Variant_Classification Variant_Type "
    "Tumor_Sample_Barcode Matched_Norm_Sample_Barcode"
).split()


def run(namespace, *cells):
    for index in cells:
        cell = CELLS[index - 1]
        assert cell["cell_type"] == "code"
        code = compile("".join(cell["source"]), f"Notebook 108 cell {index}", "exec")
        exec(code, namespace)


def write_json(path, value):
    path.write_text(
        json.dumps(value, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )


@pytest.fixture
def notebook(tmp_path, monkeypatch):
    import pancancer_epigenetics.utils.paths as paths_module

    for attribute, relative in {
        "root": "",
        "config": "config",
        "artifact_registry": "config/artifact_registry.json",
        "raw_data_registry": "config/raw_data_registry.json",
        "metadata": "data/interim/metadata",
        "genomics": "data/interim/genomics",
        "tcga": "data/raw/tcga",
    }.items():
        monkeypatch.setattr(Paths, attribute, tmp_path / relative)
    monkeypatch.setattr(paths_module, "PROJECT_ROOT", tmp_path)

    env = {}
    run(env, 2, 3, 35, 53)
    source_dir = tmp_path / publication.SOURCE_DIRECTORY
    source_dir.mkdir(parents=True)
    Paths.metadata.mkdir(parents=True)
    mapping = pd.DataFrame(
        {
            "case_submitter_id": ["TCGA-AA-0001", "TCGA-AA-0002", "TCGA-AA-0003"],
            "sample_submitter_id": [
                "TCGA-AA-0001-01A",
                "TCGA-AA-0002-01A",
                "TCGA-AA-0003-01A",
            ],
            "project_id": ["TCGA-LUAD"] * 3,
        }
    )
    sample = tmp_path / publication.SAMPLE_PATH
    mapping.to_csv(sample, index=False)
    raw = {"tcga": {"cohorts": {publication.COHORT_ID: env["expected_raw_cohort"]}}}
    write_json(Paths.raw_data_registry, raw)
    records = {
        publication.SAMPLE_ID: {
            "path": publication.SAMPLE_PATH,
            "phase": 2,
            "status": "frozen",
            "artifact_role": "metadata",
            "producer": {"type": "notebook", "path": publication.SAMPLE_PRODUCER},
            "inputs": [],
            "shape": list(mapping.shape),
            **publication.file_identity(sample),
        }
    }
    historical = {"shape": [99, 99], "size_bytes": 99, "sha256": "a" * 64}
    for key, declaration in publication.expected_declarations().items():
        records[key] = {**declaration, **historical}
    write_json(Paths.artifact_registry, {"schema_version": 1, "artifacts": records})

    yield env, mapping

    env["reconstruction"].release_lock()


def install_payloads(env, mapping, *, malformed=None):
    names = ["file-a", "file-b", "file-c"]
    manifest_rows = []
    metadata_rows = []
    exact_rows = []
    for index, file_id in enumerate(names):
        maf_name = f"{file_id}.maf.gz"
        path = Paths.tcga / "somatic_mutation" / file_id / maf_name
        path.parent.mkdir(parents=True)
        header = MAF_HEADER
        if malformed == "mixed_schema" and index == 0:
            header = [*MAF_HEADER, "Extra"]
        elif malformed == "required_columns":
            header = MAF_HEADER[1:]
        content = "\t".join(header) + "\n"
        if index == 1:
            content += "\t".join(["x"] * len(header)) + "\n"
        b = gzip.compress(content.encode(), mtime=0)
        if malformed == "unreadable" and index == 0:
            b = b"invalid gzip"
        path.write_bytes(b)
        manifest_rows.append(
            {
                "id": file_id,
                "filename": maf_name,
                "md5": md5(b).hexdigest(),
                "size": len(b),
                "state": "released",
            }
        )
        metadata_rows.append(
            {
                "file_id": file_id,
                "file_name": maf_name,
                "md5sum": md5(b).hexdigest(),
                "file_size": len(b),
                "analysis": {
                    "workflow_type": "Aliquot Ensemble Somatic Variant Merging and Masking"
                },
                "experimental_strategy": "WXS",
                "data_type": "Masked Somatic Mutation",
                "data_format": "MAF",
                "access": "open",
            }
        )
        row = mapping.iloc[0 if index < 2 else 1]
        exact_rows.append(
            {
                "file_id": file_id,
                "case_id": f"case-{row.name}",
                "tcga_case_barcode": row.case_submitter_id,
                "project_id": row.project_id,
                "frozen_tumor_sample_barcode": row.sample_submitter_id,
                "tumor_sample_barcode": row.sample_submitter_id,
                "tumor_aliquot_id": f"tumor-{file_id}",
                "tumor_aliquot_barcode": f"{row.sample_submitter_id}-01D-0000-01",
                "normal_aliquot_id": f"normal-{file_id}",
                "normal_aliquot_barcode": f"{row.case_submitter_id}-10A-01D-0000-01",
                "tumor_portion_barcode": f"{row.sample_submitter_id}-01",
                "tumor_analyte": "D",
            }
        )

    pd.DataFrame(manifest_rows).to_csv(env["MANIFEST_PATH"], sep="\t", index=False)
    pd.DataFrame({"File ID": names}).to_csv(
        env["SAMPLE_SHEET_PATH"], sep="\t", index=False
    )
    mapping[["case_submitter_id"]].to_csv(env["COHORT_PATH"], sep="\t", index=False)
    write_json(env["METADATA_PATH"], metadata_rows)
    env["exact_sample_files"] = pd.DataFrame(exact_rows)
    env["associated_entities"] = pd.DataFrame(
        {"file_id": name, "tcga_sample_type_code": code}
        for name in names
        for code in ("01", "10")
    )
    env["mutation_cases"] = set(env["exact_sample_files"]["tcga_case_barcode"])
    env["mismatch_case_details"] = pd.DataFrame({"tcga_case_barcode": []})

    return next((Paths.tcga / "somatic_mutation" / names[0]).iterdir())


def run_acquisition(env):
    run(env, 4, 5, 8, 9, 10, 13, 17, 18, 26, 28, *range(32, 41))


def run_audits(env):
    run(env, *range(41, 46), *range(49, 55))


def live_bundle(env):
    return [
        Paths.raw_data_registry,
        Paths.artifact_registry,
        env["PRIMARY_DOWNLOAD_MANIFEST_PATH"],
        *[Paths.root / d["path"] for d in publication.expected_declarations().values()],
    ]


def snapshot(paths):
    return {path: path.read_bytes() if path.exists() else None for path in paths}


def install_previous_outputs(env, state):
    paths = live_bundle(env)[2:]
    if state == "partial":
        paths = paths[:2]
    elif state == "missing":
        paths = []
    for path in paths:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(b"untrusted previous bytes\n")


@pytest.mark.parametrize("history", ["missing", "partial", "mismatched"])
def test_publish_valid_bundle_without_authenticated_history(notebook, history):
    env, mapping = notebook
    install_payloads(env, mapping)
    install_previous_outputs(env, history)
    before = snapshot(live_bundle(env))
    run_acquisition(env)
    run_audits(env)
    assert snapshot(live_bundle(env)) == before
    run(env, 55, 56)
    assert env["publication_count"] == 4
    after, _ = publication.read_registries(
        Paths.artifact_registry, Paths.raw_data_registry
    )
    assert Paths.raw_data_registry.read_bytes() == before[Paths.raw_data_registry]
    for key, (path, shape) in env["outputs"].items():
        assert after["artifacts"][key] == {
            **publication.expected_declarations()[key],
            "shape": list(shape),
            **publication.file_identity(path),
        }
        assert after["artifacts"][key]["sha256"] != "a" * 64
    audit = pd.read_csv(env["CASE_PAYLOAD_STATUS_PATH"])
    assert audit["all_mafs_empty"].tolist() == [False, True]
    assert audit["mixed_empty_nonempty"].tolist() == [True, False]
    assert not env["reconstruction"].journal.exists()


def test_invalid_upstream_identity_blocks_acquisition(notebook):
    env, mapping = notebook
    install_payloads(env, mapping)
    mapping.assign(project_id="TCGA-LUSC").to_csv(
        Paths.root / publication.SAMPLE_PATH, index=False
    )
    before = snapshot(live_bundle(env))
    with pytest.raises(ValueError, match="sample mapping.*registered identity"):
        run_acquisition(env)
    assert snapshot(live_bundle(env)) == before


def test_unresolved_upstream_recovery_blocks_acquisition(notebook):
    env, mapping = notebook
    install_payloads(env, mapping)
    journal = Reconstruction.journal_path(
        Paths.artifact_registry, publication.SAMPLE_PRODUCER
    )
    journal.write_text("{}", encoding="utf-8")
    before = snapshot(live_bundle(env))
    with pytest.raises(
        ValueError, match="Notebook 203 publication recovery is pending"
    ):
        run_acquisition(env)
    assert snapshot(live_bundle(env)) == before


@pytest.mark.parametrize(
    ("failure", "message"),
    [
        ("missing", "missing or have incorrect byte sizes"),
        ("size", "missing or have incorrect byte sizes"),
        ("md5", "MD5 validation failed"),
        ("unreadable", "Unreadable primary mutation MAFs"),
        ("mixed_schema", "must share one header schema"),
        ("required_columns", "schema lacks fields"),
    ],
)
def test_invalid_payload_or_schema_leaves_live_bundle_untouched(
    notebook, failure, message
):
    env, mapping = notebook
    path = install_payloads(env, mapping, malformed=failure)
    if failure == "missing":
        path.unlink()
    elif failure == "size":
        path.write_bytes(path.read_bytes() + b"x")
    elif failure == "md5":
        path.write_bytes(b"x" + path.read_bytes()[1:])
    install_previous_outputs(env, "partial")
    before = snapshot(live_bundle(env))
    with pytest.raises(ValueError, match=message):
        run_acquisition(env)
        run_audits(env)
    assert snapshot(live_bundle(env)) == before


def test_failed_schema_cannot_be_bypassed_by_continuing_later_cells(notebook):
    env, mapping = notebook
    install_payloads(env, mapping, malformed="mixed_schema")
    before = snapshot(live_bundle(env))
    run_acquisition(env)
    run(env, 41, 42)
    with pytest.raises(ValueError, match="must share one header schema"):
        run(env, 43)
    run(env, 44, 45, 49)
    with pytest.raises(ValueError, match="Complete the MAF schema checks"):
        run(env, 50)
    assert snapshot(live_bundle(env)) == before


@pytest.mark.parametrize("cell", [37, 50])
def test_round_trip_rejects_changed_serialized_values(notebook, monkeypatch, cell):
    env, mapping = notebook
    install_payloads(env, mapping)
    before = snapshot(live_bundle(env))
    to_csv = pd.DataFrame.to_csv

    def change_case(self, path, *args, **kwargs):
        result = to_csv(self, path, *args, **kwargs)
        primary = "primary_file_handoff" if cell == 37 else "case_payload_status"
        if primary in path.name:
            path.write_bytes(path.read_bytes().replace(b"TCGA-LUAD", b"TCGA-LUSC"))
        return result

    monkeypatch.setattr(pd.DataFrame, "to_csv", change_case)
    with pytest.raises(AssertionError, match="project_id"):
        run_acquisition(env)
        run_audits(env)
    assert snapshot(live_bundle(env)) == before


def test_raw_declaration_mismatch_blocks_publication(notebook):
    env, mapping = notebook
    install_payloads(env, mapping)
    raw = json.loads(Paths.raw_data_registry.read_bytes())
    raw["tcga"]["cohorts"][publication.COHORT_ID]["release"] = "other release"
    write_json(Paths.raw_data_registry, raw)
    before = snapshot(live_bundle(env))
    run_acquisition(env)
    with pytest.raises(ValueError, match="raw resource declaration"):
        run_audits(env)
    assert snapshot(live_bundle(env)) == before


@pytest.mark.parametrize("changed", ["sample", "source", "manifest", "raw_registry"])
def test_revalidates_staged_bundle_and_inputs_before_publication(notebook, changed):
    env, mapping = notebook
    install_payloads(env, mapping)
    run_acquisition(env)
    run_audits(env)
    path, message = {
        "sample": (Paths.root / publication.SAMPLE_PATH, "incorrect registered size"),
        "source": (env["METADATA_PATH"], "incorrect registered size"),
        "manifest": (env["STAGED_DOWNLOAD_MANIFEST"], "incorrect registered size"),
        "raw_registry": (Paths.raw_data_registry, "changed after staging"),
    }[changed]
    path.write_bytes(path.read_bytes() + b"\n")
    before = snapshot(live_bundle(env))
    with pytest.raises(ValueError, match=message):
        run(env, 55)
    assert snapshot(live_bundle(env)) == before


@pytest.mark.parametrize(
    "failure", ["missing", "identity", "declaration", "dependency"]
)
def test_closure_cell_rejects_unverified_publication(notebook, failure):
    env, mapping = notebook
    install_payloads(env, mapping)
    run_acquisition(env)
    run_audits(env)
    run(env, 55, 56)
    path = env["PRIMARY_FILE_HANDOFF_PATH"]
    if failure == "missing":
        path.unlink()
        expected = "Missing file"
    elif failure == "identity":
        path.write_bytes(path.read_bytes().replace(b"TCGA-LUAD", b"TCGA-LUSC"))
        expected = "Incorrect registered SHA-256"
    else:
        registry = json.loads(Paths.artifact_registry.read_bytes())
        record = registry["artifacts"][publication.PREFIX + "primary_file_handoff"]
        if failure == "declaration":
            record["inputs"].pop()
            expected = "Incompatible Notebook 108 declaration"
        else:
            record["inputs"][0]["artifact_id"] = "unpublished"
            expected = "artifact input ref does not exist"
        write_json(Paths.artifact_registry, registry)
    with pytest.raises(ValueError, match=expected):
        run(env, 56)


@pytest.mark.parametrize(
    "point", ["manifest", "raw_registry", "artifact_registry", "closure"]
)
def test_controlled_failure_restores_partial_history(notebook, monkeypatch, point):
    env, mapping = notebook
    install_payloads(env, mapping)
    install_previous_outputs(env, "partial")
    before = snapshot(live_bundle(env))
    run_acquisition(env)
    run_audits(env)
    if point == "closure":

        def fail_check(*args):
            raise OSError("synthetic publication failure")

        monkeypatch.setattr(publication, "verify_publication", fail_check)
    else:
        from pancancer_epigenetics import publication_transaction as transaction

        original = transaction.sync
        candidate = {
            "manifest": env["reconstruction"].candidates[env["PRIMARY_DOWNLOAD_MANIFEST_PATH"]],
            "raw_registry": env["reconstruction"].candidates[Paths.raw_data_registry],
            "artifact_registry": Paths.artifact_registry,
        }[point]

        def fail_sync(path):
            if path == candidate:
                raise OSError("synthetic publication failure")
            original(path)

        monkeypatch.setattr(transaction, "sync", fail_sync)
    with pytest.raises(OSError, match="synthetic publication failure"):
        run(env, 55)
    with pytest.raises(RuntimeError, match="did not publish"):
        run(env, 56)
    assert snapshot(live_bundle(env)) == before
    assert not env["reconstruction"].journal.exists()


def test_restart_recovers_retained_journal(notebook, monkeypatch):
    env, mapping = notebook
    install_payloads(env, mapping)
    install_previous_outputs(env, "partial")
    before = snapshot(live_bundle(env))
    run_acquisition(env)
    run_audits(env)
    recover = Reconstruction._recover

    with monkeypatch.context() as failure:

        def fail_check(*args):
            raise OSError("synthetic publication failure")

        def fail_recover(self):
            raise OSError("synthetic rollback failure")

        failure.setattr(publication, "verify_publication", fail_check)
        failure.setattr(Reconstruction, "_recover", fail_recover)
        with pytest.raises(RuntimeError, match="Publication recovery is pending"):
            run(env, 55)
    assert env["reconstruction"].journal.is_file()
    assert snapshot(live_bundle(env)) != before
    assert Reconstruction._recover is recover
    run(env, 3)
    assert snapshot(live_bundle(env)) == before
    assert not env["reconstruction"].journal.exists()
    run_acquisition(env)
    run_audits(env)
    run(env, 55, 56)
