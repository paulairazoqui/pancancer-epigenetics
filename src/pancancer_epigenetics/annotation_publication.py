"""Create-only R annotation bundles. A pending directory blocks all reuse."""

import json
from contextlib import ExitStack

from pancancer_epigenetics import publication_transaction as tx
from pancancer_epigenetics.utils.file_checks import calculate_sha256, read_guard


LAYOUT = {
    "205-hg19": (
        "data/interim/metadata",
        "illumina_hm450_ilmn12_hg19_probe_annotation.csv",
    ),
    "451": (
        "data/raw/tcga/annotations/sesame_hm450_hg38",
        "sesame_hm450_hg38_cpg_annotation_coverage.csv",
        "sesame_hm450_hg38_cpg_gene_regulatory_annotation.csv",
        "sesame_hm450_hg38_annotation_metadata.csv",
    ),
}


def members(root, stage):
    folder, first, *others = LAYOUT[stage]
    return [root / folder / name for name in (first, *others, first + ".runtime.json")]


def require_clear(path):
    pending = path.parent / ".annotation-pending"
    if pending.exists() or pending.is_symlink():
        raise ValueError("Pending annotation publication requires reconciliation")


def unique_fields(pairs):
    record = dict(pairs)
    if len(record) != len(pairs):
        raise ValueError("Duplicate annotation receipt field")
    return record


def publish(root, runtime, resources, run):
    """Only release the reservation after verified commit and journal recovery.

    Leave the entire reservation intact on error or process death. Never infer
    authorization to remove a failed writer's evidence or replace an old file.
    """
    finals = members(root, runtime["stage"])
    receipt = finals[-1]
    folder = receipt.parent
    if folder.resolve() != folder:
        raise ValueError("Noncanonical annotation directory")
    require_clear(receipt)
    if any(tx.identity(path) is not None for path in finals):
        raise FileExistsError("Existing annotation output or receipt")
    pending = folder / ".annotation-pending"
    pending.mkdir(parents=True, exist_ok=False)
    result = run(pending)
    result.check_returncode()
    stage = pending / "candidates"
    candidates = {path: stage / path.name for path in finals}
    if set(stage.iterdir()) != set(candidates.values()):
        raise ValueError("Incomplete or unexpected annotation files")
    journal = pending / "transaction"
    with ExitStack() as guards:
        for path in candidates.values():
            guards.enter_context(read_guard(path))
            if not path.stat().st_size:
                raise ValueError("Empty annotation member")
        expected = {path: calculate_sha256(source) for path, source in candidates.items()}
        evidence = dict(runtime=runtime, resources=resources,
                        outputs={path.as_posix(): expected[path] for path in finals[:-1]})
        if json.loads(candidates[receipt].read_bytes(), object_pairs_hook=unique_fields) != evidence:
            raise ValueError("Annotation receipt differs from authenticated export")

    state = tx.prepare(journal, root, receipt, candidates, expected)
    if any(row["old"] is not None for row in state["files"]):
        raise FileExistsError("Annotation destination appeared during export")

    def validate():
        if any(calculate_sha256(path) != expected[path] for path in finals):
            raise ValueError("Changed annotation publication")

    tx.publish(journal, state, lambda: tx.require_journal(journal, tx.encoded(state)), validate)
    with ExitStack() as guards:
        for path in finals:
            guards.enter_context(read_guard(path))
        validate()
        tx.recover(journal, root, receipt, destinations=finals[:-1])
        stage.rmdir()
        pending.rmdir()
    return result
