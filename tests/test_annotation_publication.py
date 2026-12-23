"""Synthetic annotation bundles only. Never run an annotation exporter."""

import json
import subprocess
from pathlib import Path

import pytest

from pancancer_epigenetics import annotation_publication as publication
from pancancer_epigenetics import publication_transaction as tx
from pancancer_epigenetics import r_launcher
from pancancer_epigenetics.utils.file_checks import calculate_sha256


def runtime(stage):
    return dict(stage=stage, approval="a" * 64, sha256="b" * 64)


def writer(root, stage, fault=None):
    def run(pending):
        targets = publication.members(root, stage)
        folder = pending / "candidates"
        folder.mkdir()
        hashes = {}
        for path in targets[:-1]:
            source = folder / path.name
            source.write_text("id,value\nx,1\n")
            hashes[path.as_posix()] = calculate_sha256(source)
        record = dict(runtime=runtime(stage), resources=[], outputs=hashes)
        if fault == "runtime":
            record["runtime"]["approval"] = "c" * 64
        if fault == "resources":
            record["resources"] = {"foreign": 1}
        if fault == "table":
            source.write_bytes(b"changed")
        if fault == "missing":
            source.unlink()
        if fault == "race":
            targets[-1].write_bytes(b"foreign")
        (folder / targets[-1].name).write_text(json.dumps(record))
        return subprocess.CompletedProcess([], 7 if fault == "exit" else 0)

    return run


@pytest.mark.parametrize("stage", publication.LAYOUT)
def test_create_only(tmp_path, stage):
    files = publication.members(tmp_path, stage)
    publication.publish(tmp_path, runtime(stage), [], writer(tmp_path, stage))
    before = [tx.identity(path) for path in files]
    publication.require_clear(files[0])
    assert json.loads(files[-1].read_bytes())["outputs"] == {
        path.as_posix(): calculate_sha256(path) for path in files[:-1]
    }
    with pytest.raises(FileExistsError):
        publication.publish(tmp_path, runtime(stage), [], pytest.fail)
    assert [tx.identity(path) for path in files] == before


@pytest.mark.parametrize("position", range(4))
def test_lone_member_prevents_launch(tmp_path, position):
    files = publication.members(tmp_path, "451")
    path = files[position]
    path.parent.mkdir(parents=True)
    path.write_bytes(b"old")
    with pytest.raises(FileExistsError):
        publication.publish(tmp_path, runtime("451"), [], pytest.fail)
    assert list(path.parent.iterdir()) == [path] and path.read_bytes() == b"old"


@pytest.mark.parametrize("fault", ["runtime", "resources", "table", "missing", "race", "exit"])
def test_reject_before_publication(tmp_path, fault):
    files = publication.members(tmp_path, "451")
    with pytest.raises((ValueError, FileExistsError, subprocess.CalledProcessError)):
        publication.publish(tmp_path, runtime("451"), [], writer(tmp_path, "451", fault))
    assert not any(path.exists() for path in files[:-1])
    if fault == "race":
        assert files[-1].read_bytes() == b"foreign"
    else:
        assert not files[-1].exists()
    with pytest.raises(ValueError, match="Pending"):
        publication.require_clear(files[0])


@pytest.mark.parametrize("after", [1, 2, 3, 4, "commit"])
def test_interruption_blocks_reader_and_reentry(tmp_path, monkeypatch, after):
    files = publication.members(tmp_path, "451")
    sync = tx.sync

    def stop(path):
        sync(path)
        if path in files and files.index(path) + 1 == after:
            raise KeyboardInterrupt

    monkeypatch.setattr(tx, "sync", stop)
    if after == "commit":
        def interrupt(*args, **kwargs):
            raise KeyboardInterrupt

        monkeypatch.setattr(tx, "recover", interrupt)
    with pytest.raises(KeyboardInterrupt):
        publication.publish(tmp_path, runtime("451"), [], writer(tmp_path, "451"))
    before = [tx.identity(path) for path in files]
    assert sum(item is not None for item in before) == (4 if after == "commit" else after)
    for _ in range(2):
        with pytest.raises(ValueError, match="Pending"):
            publication.require_clear(files[0])
        with pytest.raises(ValueError, match="Pending"):
            publication.publish(tmp_path, runtime("451"), [], pytest.fail)
    assert before == [tx.identity(path) for path in files]


@pytest.mark.parametrize("stage", publication.LAYOUT)
@pytest.mark.local_r
def test_r_staging_protocol(tmp_path, stage):
    """Use the installed R helper with dummy data and no Hub or package inputs."""
    exe, env = r_launcher.resolve(stage)
    root = Path(__file__).resolve().parents[1]
    helper = root / "scripts/r/runtime_identity.R"
    script = tmp_path / "fixture.R"
    script.write_text("""
args <- commandArgs(TRUE)
source(args[1])
hub_files <- function() list()
paths <- args[-c(1:4)]
stage <- annotation_stage(dirname(paths[1]), paths)
staged <- file.path(stage, basename(paths))
for (path in staged) write.csv(data.frame(value=42), path, row.names=FALSE)
record_annotation(list(stage=args[2], approval=args[3], sha256=args[4]), staged)
""")
    files = publication.members(tmp_path, stage)

    def run(pending):
        return subprocess.run(
            [exe, "--vanilla", script, helper, *runtime(stage).values(), *files[:-1]],
            cwd=tmp_path, env=dict(env, PANCANCER_ANNOTATION_PENDING=str(pending)),
            check=True, timeout=60,
        )

    result = publication.publish(tmp_path, runtime(stage), [], run)
    assert result.returncode == 0
    assert set(files[0].parent.iterdir()) == set(files)


@pytest.mark.local_r
def test_launcher_with_disposable_approval(tmp_path, monkeypatch):
    """Exercise the real launcher and R receipt helper with synthetic Hub files."""
    import shutil

    stage = "451"
    root = Path(__file__).resolve().parents[1]
    exe, _ = r_launcher.resolve(stage)
    locations = json.loads((root / r_launcher.LOCATIONS).read_bytes())
    locations["hub"] = dict(EH7317=str(tmp_path / "1c7c42c4529d_7367"),
                            EH8558=str(tmp_path / "1c7c19851ccf_8624"))
    for name in ("1c7c42c4529d_7367", "1c7c19851ccf_8624"):
        (tmp_path / name).write_text(name)
    script = tmp_path / "scripts" / r_launcher.SCRIPTS[stage]
    helper = tmp_path / "scripts/r/runtime_identity.R"
    for path in (script, helper):
        path.parent.mkdir(parents=True)
    shutil.copyfile(root / "scripts/r/runtime_identity.R", helper)
    script.write_text("""
source("scripts/r/runtime_identity.R")
hub_files <- function() {
  paths <- c(EH7317="1c7c42c4529d_7367", EH8558="1c7c19851ccf_8624")
  lapply(paths, function(p) list(path=canonical(p), bytes=file.size(p), sha256=sha(p)))
}
paths <- commandArgs(TRUE)
stage <- annotation_stage(dirname(paths[1]), paths)
staged <- file.path(stage, basename(paths))
for (path in staged) write.csv(data.frame(value=42), path, row.names=FALSE)
record_annotation(list(stage="451", approval=Sys.getenv("PANCANCER_RUNTIME_APPROVAL"),
                       sha256=strrep("b", 64)), staged)
""")
    config = tmp_path / "config"
    config.mkdir()
    manifest = config / "runtime_approval.json"
    (tmp_path / r_launcher.LOCATIONS).write_text(json.dumps(locations))
    approval = dict(locations_sha256=calculate_sha256(tmp_path / r_launcher.LOCATIONS),
                    launcher=str(exe), launcher_sha256=calculate_sha256(exe),
                    sha256="b" * 64, files={str(helper): calculate_sha256(helper)},
                    scripts={path.name: calculate_sha256(path) for path in (script, helper)})
    manifest.write_text(json.dumps(dict(stages={stage: dict(r=approval, annotations={})})))
    pin = calculate_sha256(manifest)
    (config / "definitive_execution.json").write_text(json.dumps(dict(runtime_approval_sha256=pin)))
    files = publication.members(tmp_path, stage)
    assert r_launcher.invoke(tmp_path, stage, files[:-1]).returncode == 0
    record = json.loads(files[-1].read_bytes())
    assert record["runtime"]["approval"] == pin
    assert set(record["resources"]) == {"EH7317", "EH8558"}
    with pytest.raises(FileExistsError):
        r_launcher.invoke(tmp_path, stage, files[:-1])
    manifest.write_text("{}")
    with pytest.raises(ValueError, match="R approval changed"):
        r_launcher.invoke(tmp_path, stage, files[:-1])
