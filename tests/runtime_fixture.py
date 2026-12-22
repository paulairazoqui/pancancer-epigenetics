"""R approval evidence exclusively for isolated pytest projects."""
from pathlib import Path
import json
import shutil

from pancancer_epigenetics import r_launcher
from pancancer_epigenetics.utils.file_checks import calculate_sha256

ROOT = Path(__file__).resolve().parents[1]


def authorized_exchange(root, stage):
    root = root.resolve(strict=True)
    if root == ROOT or root.is_relative_to(ROOT) or stage not in {"205", "800"}:
        raise ValueError("Expected a disposable normalization root")
    for relative in ("config/r_locations.json", "scripts/r/runtime_identity.R",
                     "scripts/r/probe_runtime.R"):
        target = root / relative
        target.parent.mkdir(exist_ok=True, parents=True)
        shutil.copyfile(ROOT / relative, target)
    probe = root / "runtime-probe.json"
    r_launcher.invoke(root, stage, probe=probe)
    result = json.loads(probe.read_bytes())
    snapshot = result["snapshot"]
    assert snapshot["stage"] == stage
    files = dict(snapshot["native"])
    for package in snapshot["installed"].values():
        files.update(package["files"])
    scripts = [root / "scripts" / r_launcher.SCRIPTS[stage], root / "scripts/r/runtime_identity.R"]
    expected = {key: snapshot[key] for key in
                ("launcher", "launcher_sha256", "locations_sha256", "software")}
    expected.update(files=files, scripts={p.name: calculate_sha256(p) for p in scripts},
                    sha256=result["sha256"])
    manifest = root / "config/runtime_approval.json"
    manifest.write_text(json.dumps(dict(stages={stage: dict(r=expected, annotations={})})))
    pin = calculate_sha256(manifest)
    (root / "config/definitive_execution.json").write_text(json.dumps(dict(runtime_approval_sha256=pin)))
    exe, env = r_launcher.resolve(stage, root)
    env["PANCANCER_RUNTIME_APPROVAL"] = pin
    return exe, env

