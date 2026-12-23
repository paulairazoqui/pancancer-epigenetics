"""Stage-specific preflight. Observations never grant their own approval."""

import ast
from contextlib import contextmanager
from contextvars import ContextVar
import hashlib
import json
import locale
import os
import platform
import struct
import sys
from importlib import metadata
from pathlib import Path

from pancancer_epigenetics.utils.file_checks import calculate_sha256

_protected = ContextVar("runtime_read_scope", default=None)


@contextmanager
def protected_reads(reader):
    token = _protected.set(reader)
    try:
        yield
    finally:
        _protected.reset(token)


def observed_hash(path):
    reader = _protected.get()
    if reader is None:
        return calculate_sha256(path)
    path = Path(path)
    if path.resolve(strict=True) != path:
        raise ValueError("Noncanonical runtime file")
    return reader(path, path.stat(), calculate_sha256)["sha256"]


THREADS = (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "BLIS_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "OMP_DYNAMIC",
    "MKL_DYNAMIC",
    "PYTHONHASHSEED",
    "PYTHONOPTIMIZE",
    "PYTHONPATH",
    "LANG",
    "LC_ALL",
    "TZ",
)
REQUIRED = (
    "README",
    "DISCOVERY_AND_RESPONSE",
    "CONDITIONAL_EVALUATION",
    "ABSOLUTE_CONNECTIVITY",
)


def require_validation():
    if sys.flags.optimize or os.environ.get("PYTHONOPTIMIZE") not in (None, "", "0"):
        raise ValueError("Optimized Python disables required validation")


def unconditional(source):
    """Rewrite only assertion spans in the issued copy, preserving cell positions."""
    if "assert" not in source:
        return source
    lines = source.encode().splitlines(keepends=True)
    edits = []
    for node in ast.walk(ast.parse(source)):
        if isinstance(node, ast.Assert):
            start = sum(map(len, lines[: node.lineno - 1])) + node.col_offset
            end = sum(map(len, lines[: node.end_lineno - 1])) + node.end_col_offset
            message = "" if node.msg is None else ast.unparse(node.msg)
            edits.append(
                (
                    start,
                    end,
                    f"if not ({ast.unparse(node.test)}): raise AssertionError({message})",
                )
            )
    data = source.encode()
    for start, end, replacement in sorted(edits, reverse=True):
        data = data[:start] + replacement.encode() + data[end:]
    compile(data.decode(), "<issued cell>", "exec")
    return data.decode()


def digest(value):
    return hashlib.sha256(
        json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def methods(root, fingerprint):
    contracts = root / "docs/contracts"
    files = set(contracts.rglob("*.md"))
    required = {contracts / f"{name}.md" for name in REQUIRED}
    if not required <= files:
        raise ValueError("Incomplete effective scientific contract set")
    files.update(
        root / "docs" / name
        for name in (
            "DATA_HARMONIZATION_PLAN.md",
            "MODELING_POLICY.md",
            "TERMINOLOGY_GUIDE.md",
        )
    )
    return {
        p.relative_to(root).as_posix(): fingerprint(p.relative_to(root))["sha256"]
        for p in sorted(files)
    }


def implementation(root, fingerprint):
    files = {
        root / "requirements.txt",
        root / "pyproject.toml",
        root / "config/paths.yaml",
    }
    for folder, patterns in (
        ("src", ("*.py",)),
        ("scripts", ("*.R", "*.py")),
        ("envs", ("*.json", "*.yml", "*.txt")),
    ):
        for pattern in patterns:
            files.update((root / folder).rglob(pattern))
    return {
        p.relative_to(root).as_posix(): fingerprint(p.relative_to(root))["sha256"]
        for p in sorted(files)
    }


def python_sources(roots):
    """Hash recorded source files of the active dependency closure, including imports."""
    from packaging.requirements import Requirement
    from packaging.utils import canonicalize_name

    queue = [Requirement(name) for name in roots]
    seen, sources = set(), {}
    while queue:
        requirement = queue.pop()
        name = canonicalize_name(requirement.name)
        key = (name, tuple(sorted(requirement.extras)))
        if key in seen:
            continue
        seen.add(key)
        dist = metadata.distribution(name)
        if not dist.files:
            raise ValueError(f"No installed file inventory for {name}")
        for dependency in dist.requires or ():
            item = Requirement(dependency)
            if not item.marker or any(item.marker.evaluate({"extra": extra})
                                      for extra in ("", *requirement.extras)):
                queue.append(item)
        for file in dist.files:
            if file.suffix.lower() in {".py", ".pyw", ".pth", ".pyz", ".zip"}:
                path = Path(dist.locate_file(file)).resolve(strict=True)
                sources[str(path)] = observed_hash(path)
    return sources


def dependency_roots():
    path = Path(__file__).resolve().parents[2] / "requirements.txt"
    roots = [line for line in path.read_text().splitlines()
             if line.strip() and not line.startswith(("#", "pytest==", "jupyter=="))]
    return roots + ["nbclient", "nbformat", "jupyter_client", "threadpoolctl", "packaging"]


def observe(kernel=False):
    require_validation()
    import numpy
    from threadpoolctl import threadpool_info

    packages = sorted(
        [dist.metadata["Name"], dist.version, str(dist.locate_file("").resolve())]
        for dist in metadata.distributions()
    )
    libraries = {
        str(path): observed_hash(path)
        for dist in metadata.distributions()
        for file in dist.files or ()
        if file.suffix.lower() in {".dll", ".pyd", ".so", ".dylib"}
        for path in [Path(dist.locate_file(file)).resolve()]
    }
    pools = sorted(threadpool_info(), key=lambda item: item["filepath"])
    for pool in pools:
        libraries[pool["filepath"]] = observed_hash(pool["filepath"])
    executable = str(Path(sys.executable).resolve())
    base = str(Path(sys._base_executable).resolve())
    result = dict(
        python=executable,
        executable_sha256=observed_hash(executable),
        base=base,
        base_sha256=observed_hash(base),
        version=sys.version,
        architecture=[platform.machine(), struct.calcsize("P") * 8],
        system=platform.platform(),
        flags=list(sys.flags),
        xoptions=sys._xoptions,
        environment={name: os.environ.get(name) for name in THREADS},
        locale=locale.setlocale(locale.LC_ALL),
        packages=packages,
        sources=python_sources(dependency_roots()),
        import_path=list(sys.path),
        native=libraries,
        pools=pools,
        numpy=numpy.__version__,
    )
    if kernel:
        argv = list(sys.orig_argv)
        if "-f" not in argv or argv.count("-f") != 1:
            raise ValueError("Missing kernel connection argument")
        argv[argv.index("-f") + 1] = "{connection_file}"
        result["command"] = argv
    return result


def approval(root, plan, number, fingerprint):
    from pancancer_epigenetics.annotation_publication import require_clear

    require_validation()
    if not plan.get("runtime_approval_sha256"):
        raise ValueError(
            "Definitive runtime approval and implementation freeze are pending"
        )
    manifest = root / "config/runtime_approval.json"
    content = manifest.read_bytes()
    pin = hashlib.sha256(content).hexdigest()
    if (
        pin != plan.get("runtime_approval_sha256")
        or fingerprint(manifest.relative_to(root))["sha256"] != pin
    ):
        raise ValueError("Missing or changed runtime approval")
    record = json.loads(content)
    stage = record["stages"][number]
    method = digest(methods(root, fingerprint))
    freeze = digest(implementation(root, fingerprint))
    expected=record["implementation_sha256"]
    if plan.get("fresh_execution"):
        from .fresh_revision import runtime
        expected,stage,verified_revision=runtime(root,plan,number,record,freeze,stage)
        if verified_revision:
            freeze=expected
    if method != record["method_sha256"] or freeze != expected:
        raise ValueError("Method approval or implementation freeze differs")
    if not stage["rng"] or not stage["kernel"] or not stage["controller"]:
        raise ValueError("Incomplete runtime stage")
    if number in {"205", "451"} and plan.get("fresh_execution"):
        from .fresh_resources import generated
        stage = dict(stage,annotations=generated(root,plan,number,record))
    if number in {"205", "451"} and not stage["annotations"]:
        raise ValueError("Missing annotation snapshot")
    if number in {"205", "451", "800"}:
        from pancancer_epigenetics.r_launcher import resolve

        executable, env = resolve(number, root)
        if (
            env["PANCANCER_R_LOCATIONS_SHA256"] != stage["r"]["locations_sha256"]
            or not executable.is_absolute()
            or executable.resolve() != Path(stage["r"]["launcher"])
            or calculate_sha256(executable) != stage["r"]["launcher_sha256"]
        ):
            raise ValueError("Rscript launcher identity differs")
    for name, item in stage["annotations"].items():
        require_clear(root / name)
        if (
            not item["provider"]
            or not item["release"]
            or fingerprint(name)["sha256"] != item["sha256"]
        ):
            raise ValueError("Annotation snapshot differs")
    if number in {"205", "451", "800"} and not stage.get("r"):
        raise ValueError("Missing R runtime approval")
    return dict(approval=pin, method=method, implementation=freeze, stage=stage)


def authenticate(expected, actual):
    if digest(actual) != digest(expected):
        raise ValueError("Runtime differs from approved stage")
    return digest(actual)


def verify_r(runtime, number, receipt, software):
    expected = runtime["stage"]["r"]
    if (
        not expected["software"].get("R")
        or software != expected["software"]
        or receipt
        != {
            "stage": number,
            "approval": runtime["approval"],
            "sha256": expected["sha256"],
        }
    ):
        raise ValueError("R process receipt differs from approved stage")


def active_r(number, receipt, software):
    from pancancer_epigenetics.utils.paths import Paths

    root = Paths.root
    plan = json.loads((root / "config/definitive_execution.json").read_bytes())
    content = (root / "config/runtime_approval.json").read_bytes()
    pin = hashlib.sha256(content).hexdigest()
    if pin != plan["runtime_approval_sha256"]:
        raise ValueError("Changed runtime approval")
    runtime = {"approval": pin, "stage": json.loads(content)["stages"][number]}
    if calculate_sha256(root / "config/r_locations.json") != runtime["stage"]["r"]["locations_sha256"]:
        raise ValueError("Changed R locations")
    verify_r(runtime, number, receipt, software)
    return runtime["stage"]["r"]
