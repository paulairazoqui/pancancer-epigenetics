"""Configured Windows R entry points. All overrides are child-local."""
import hashlib
import json
import os
import subprocess
from contextlib import ExitStack
from pathlib import Path

from pancancer_epigenetics import annotation_publication
from pancancer_epigenetics.utils.file_checks import calculate_sha256, lease

SCRIPTS = {
    "205": "r/205_tcga_rnaseq_tmm_logcpm.R",
    "800": "r/800_cptac3_tmm_logcpm.R",
    "205-hg19": "r/export_hm450_probe_annotation.R",
    "451": "phase4b/export_sesamedata_hm450_hg38_annotation.R",
}
LOCATIONS = "config/r_locations.json"


def resolve(stage, root=Path(__file__).resolve().parents[2]):
    if stage not in SCRIPTS:
        raise ValueError("Unknown R procedure")
    raw = (root / LOCATIONS).read_bytes()
    config = json.loads(raw)
    if (set(config) != {"4.3.1", "4.6.1", "hub"}
            or set(config["hub"]) != {"EH7317", "EH8558"}
            or any(set(config[v]) != {"home", "library"} for v in ("4.3.1", "4.6.1"))):
        raise ValueError("Invalid R location configuration")
    paths = [Path(value) for record in config.values() for value in record.values()]
    if len(set(paths)) != len(paths) or any(not p.is_absolute() or ".." in p.parts for p in paths):
        raise ValueError("Expected distinct absolute R locations")
    version = "4.6.1" if stage == "451" else "4.3.1"
    home, lib = (Path(config[version][k]) for k in ("home", "library"))
    exe = home / "bin/Rscript.exe"
    if (not lib.is_dir() or not exe.is_file() or any(
            path.resolve(strict=True) != path for path in (home, lib, exe))):
        raise ValueError("Missing or noncanonical R environment")
    env = {k: v for k, v in os.environ.items() if not k.startswith("R_")}
    env.update(R_LIBS_USER=str(lib), R_LIBS="", R_LIBS_SITE="", PANCANCER_RSCRIPT=str(exe),
               PANCANCER_R_STAGE=stage, PANCANCER_R_HOME=str(home),
               PANCANCER_R_LOCATIONS_SHA256=hashlib.sha256(raw).hexdigest())
    for key, path in config["hub"].items():
        env["PANCANCER_" + key] = path
    return exe, env


def invoke(root, stage, args=(), *, inputs=None, probe=None):
    script = root / "scripts" / SCRIPTS[stage]
    helper = root / "scripts/r/runtime_identity.R"
    with ExitStack() as stack:
        def guard(path):
            if path.resolve(strict=True) != path:
                raise ValueError("Noncanonical R input")
            stack.enter_context(lease(path))

        guard(root / LOCATIONS)
        exe, env = resolve(stage, root)
        hub = {k: Path(env["PANCANCER_" + k]) for k in ("EH7317", "EH8558")}
        for path in (exe, script, helper):
            guard(path)
        if stage == "451":
            for path in hub.values():
                guard(path)
        if probe is not None:
            # Fixed metadata-only script, with no path to a production entry point.
            script = root / "scripts/r/probe_runtime.R"
            guard(script)
            args = (stage, probe)
        else:
            plan = root / "config/definitive_execution.json"
            manifest = root / "config/runtime_approval.json"
            guard(plan)
            pin = json.loads(plan.read_bytes())["runtime_approval_sha256"]
            if not pin:
                raise ValueError("R approval pending")
            guard(manifest)
            if calculate_sha256(manifest) != pin:
                raise ValueError("R approval changed")
            approved = json.loads(manifest.read_bytes())["stages"][stage]
            expected = approved["r"]
            if expected["locations_sha256"] != env["PANCANCER_R_LOCATIONS_SHA256"]:
                raise ValueError("Changed R locations")
            if Path(expected["launcher"]) != exe or calculate_sha256(exe) != expected["launcher_sha256"]:
                raise ValueError("R launcher changed")
            env["PANCANCER_RUNTIME_APPROVAL"] = pin
            if not expected["files"]:
                raise ValueError("Empty R dependency inventory")
            for name, digest in expected["files"].items():
                path = Path(name)
                guard(path)
                if calculate_sha256(path) != digest:
                    raise ValueError(f"Changed R dependency: {name}")
            for name in approved["annotations"]:
                annotation_publication.require_clear(root / name)
                guard(root / name)
            for path, digest in (inputs or {}).items():
                guard(path)
                if calculate_sha256(path) != digest:
                    raise ValueError("Changed exchange input")
            for path in (script, helper):
                if calculate_sha256(path) != expected["scripts"][path.name]:
                    raise ValueError("Changed R implementation")

        def run(pending=None):
            if pending is not None:
                env["PANCANCER_ANNOTATION_PENDING"] = str(pending)
            return subprocess.run([exe, "--vanilla", script, *args], cwd=root, env=env,
                                  timeout=90 if probe is not None else None, check=True)

        if probe is not None or stage not in annotation_publication.LAYOUT:
            return run()
        runtime = dict(stage=stage, approval=pin, sha256=expected["sha256"])
        resources = []
        if stage == "451":
            resources = {
                key: dict(path=path.as_posix(), bytes=path.stat().st_size,
                          sha256=calculate_sha256(path))
                for key, path in hub.items()
            }
        return annotation_publication.publish(root, runtime, resources, run)


if __name__ == "__main__":
    # The operator supplies the approved execution ID and prepared digest.
    if os.environ.get("NOTEBOOK800_STAGE") != "normalize":
        raise SystemExit("Notebook 800 normalization stage required")
    invoke(Path(__file__).resolve().parents[2], "800")
