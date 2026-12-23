"""Local, sequential orchestration for the definitive notebook run."""

from __future__ import annotations

import argparse
import ast
import atexit
import asyncio
import csv
import json
import os
import re
import sys
import subprocess
from contextlib import asynccontextmanager, contextmanager, ExitStack
from datetime import datetime, timezone
from hashlib import sha256
from importlib.metadata import version
from pathlib import Path
from tempfile import NamedTemporaryFile, TemporaryFile
from time import perf_counter, time
from uuid import uuid4

import nbformat
from jupyter_client import AsyncKernelManager
from nbclient import NotebookClient as _NotebookClient
from nbclient.exceptions import CellExecutionError, DeadKernelError

from pancancer_epigenetics import run_policy, runner_operator, runner_publication, runner_recovery, runtime_identity
from pancancer_epigenetics.phase2_reconstruction import Reconstruction
from pancancer_epigenetics.phase7_publication import require_clear
from pancancer_epigenetics.utils.artifact_registry import (
    _lock_artifact_registry,
    validate_artifact_registry,
)
from pancancer_epigenetics.utils.file_checks import calculate_sha256, read_guard, lease
from pancancer_epigenetics.utils.paths import Paths, PROJECT_ROOT
from pancancer_epigenetics.utils.raw_data_registry import validate_raw_data_registry

ACTIVE = {"RUNNING", "AWAITING_OPERATOR"}
ACCEPTED = {"VALIDATED", "AWAITING_REVIEW"}
KERNEL_SESSION = uuid4().hex
RUNTIME_ENV = (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "BLIS_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "R_LIBS_USER",
    "PANCANCER_RSCRIPT",
)


def now():
    return datetime.now(timezone.utc).isoformat()


def _verify_closure_time(started, captured):
    # Compare the same UTC microsecond representation used by recovery.
    # A separate time() sample can fall just after the recorded start.
    lower = runner_recovery.timestamp(started)
    receipt = runner_recovery.timestamp(captured)
    upper = runner_recovery.timestamp(now())
    if not lower <= receipt <= upper:
        raise ValueError("Closure receipt timestamp is outside the attempt.")


def digest(value):
    return sha256(
        json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def read_json(path):
    with read_guard(path) as stream:
        return json.load(stream)


def atomic_write(path, content):
    with NamedTemporaryFile(
        dir=path.parent, prefix=f".{path.name}-", delete=False
    ) as stream:
        temporary = Path(stream.name)
        try:
            stream.write(content.encode("utf-8"))
            stream.flush()
            os.fsync(stream.fileno())
        except BaseException:
            stream.close()
            temporary.unlink(missing_ok=True)
            raise
    try:
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def write_json(path, data):
    atomic_write(path, json.dumps(data, indent=2, ensure_ascii=False) + "\n")


def read_notebook(path):
    # from_dict preserves the source form and the IDs of legacy cells.
    doc = read_json(path)
    for cell in doc["cells"]:
        if isinstance(cell["source"], list):
            cell["source"] = "".join(cell["source"])
    return nbformat.from_dict(doc)


def transfer_cell_ids(notebook_path, cells, executed):
    """Retain original IDs, then fill gaps from the aligned execution."""

    def valid(cell_id):
        return isinstance(cell_id, str) and re.fullmatch(r"[a-zA-Z0-9_-]{1,64}", cell_id)

    used = set()
    missing = []
    for index, cell in enumerate(cells):
        cell_id = cell.get("id")
        if valid(cell_id) and cell_id not in used:
            used.add(cell_id)
        else:
            missing.append(index)

    unassigned = []
    for index in missing:
        cell_id = executed[index].get("id")
        if valid(cell_id) and cell_id not in used:
            cells[index]["id"] = cell_id
            used.add(cell_id)
        else:
            unassigned.append(index)

    for index in unassigned:
        cell = cells[index]
        seed = [notebook_path, index, cell["cell_type"], cell["source"]]
        nonce = 0
        cell_id = digest([seed, nonce])[:32]
        while cell_id in used:
            nonce += 1
            cell_id = digest([seed, nonce])[:32]
        cell["id"] = cell_id
        used.add(cell_id)


class VenvKernelManager(AsyncKernelManager):
    """Keep nbclient's liveness poll runnable while waiting for cell replies."""
    shutdown_result = None

    def __init__(self, **kwargs):
        # Jupyter escalates halfway through this interval. On Windows,
        # 2.5 seconds can expire while a healthy kernel is still closing.
        if sys.platform == "win32":
            kwargs.setdefault("shutdown_wait_time", 60.0)
        super().__init__(**kwargs)

    completed_cells = False
    _disposed = False
    _closing_idle = False

    async def _async_interrupt_kernel(self):
        # Jupyter sends a Win32 interrupt event immediately before shutdown.
        # Only omit that redundant event after the entire execution returned.
        if not self._closing_idle:
            await super()._async_interrupt_kernel()

    async def cleanup_resources(self, restart=False):
        # nbclient also calls this in its finally after manager.shutdown_kernel.
        if not self._disposed:
            process = getattr(self.provisioner, "process", None)
            if process is not None and process.poll() is not None:
                await self.provisioner.wait()
            await super().cleanup_resources(restart=restart)

    async def shutdown_kernel(self, now=False, restart=False):
        process = self.provisioner.process
        self._closing_idle = (sys.platform == "win32" and self.completed_cells
                              and not now and not restart)
        try:
            await super().shutdown_kernel(now=now, restart=restart)
            self._disposed = not restart
        finally:
            self._closing_idle = False
        rc = process.poll()
        if now or restart or rc != 0 or self._shutdown_status.name != "ShutdownRequest":
            raise DeadKernelError(f"Unclean kernel shutdown: {rc}, {self._shutdown_status}")
        type(self).shutdown_result = rc

    def format_kernel_cmd(self, extra_arguments=None):
        command = super().format_kernel_cmd(extra_arguments)
        command[0] = sys.executable
        return command


def _shutdown_stderr(stream):
    # Only retain shutdown signatures, never cell output, paths or environment.
    stream.seek(max(0, stream.seek(0, os.SEEK_END) - 8192))
    text = stream.read(8192).decode("utf8", errors="replace")
    matches = re.findall(
        r"IOStream\.flush timed out|Connection reset by peer(?: \[\d+\])?|"
        r"signaler\.cpp:\d+|zmq\.error\.\w+|Fatal Python error: \w+",
        text, re.IGNORECASE,
    )
    return "; ".join(matches[-8:])[:512]


class NotebookClient(_NotebookClient):
    """Own the synchronous Windows execution loop and its shutdown evidence."""

    def execute(self, **kwargs):
        if sys.platform != "win32":
            return super().execute(**kwargs)
        if not hasattr(self, "lifecycle"):
            self.lifecycle = {}
        with TemporaryFile() as stderr:
            try:
                with asyncio.Runner(loop_factory=asyncio.SelectorEventLoop) as loop:
                    return loop.run(self.async_execute(stderr=stderr, **kwargs))
            finally:
                self.lifecycle["stderr"] = _shutdown_stderr(stderr)

    @asynccontextmanager
    async def async_setup_kernel(self, **kwargs):
        async with super().async_setup_kernel(**kwargs):
            yield
            # All cell replies, IOPub idle and widget metadata have completed.
            if sys.platform == "win32":
                self.km.completed_cells = True
                heartbeat = self.kc.hb_channel
                if heartbeat.is_alive():
                    heartbeat.stop()

    async def _async_cleanup_kernel(self):
        original = sys.exc_info()[1]
        manager = self.km
        process = getattr(getattr(manager, "provisioner", None), "process", None)
        started = perf_counter()
        try:
            await super()._async_cleanup_kernel()
        finally:
            if hasattr(self, "lifecycle"):
                self.lifecycle.update(
                    shutdown_status=manager._shutdown_status.name,
                    native_exit=process.poll() if process is not None else None,
                    shutdown_seconds=round(perf_counter() - started, 6),
                )
        if (isinstance(manager, VenvKernelManager) and not manager._disposed
                and not isinstance(original, DeadKernelError)):
            raise DeadKernelError("Kernel exited without a confirmed shutdown request")


def execute_managed(client, **kwargs):
    """Do not close a caller's cached Jupyter loop or leave an exit callback."""
    started = perf_counter()
    client.lifecycle = dict(shutdown_status="Unavailable", native_exit=None,
                            shutdown_seconds=None, stderr="")
    try:
        client.execute(**kwargs)
    except Exception as error:
        client.lifecycle["exception"] = type(error).__name__
        if isinstance(error, DeadKernelError):
            client.lifecycle["message"] = str(error)[:512]
        error.kernel_lifecycle = client.lifecycle
        raise
    finally:
        client.lifecycle["elapsed_seconds"] = round(perf_counter() - started, 6)
        if client.km is None:
            atexit.unregister(client._cleanup_kernel)


class InteractiveGateChanged(ValueError):
    """A displayed gate can no longer be approved in this session."""


class Runner:
    def __init__(self, root, plan, directory, run_id, *, progress=None):
        if not re.fullmatch(r"[a-z0-9][a-z0-9_-]{0,47}", run_id):
            raise ValueError(
                "Use a lowercase run ID of up to 48 letters, digits, underscores or hyphens."
            )
        self.root, self.plan = root.resolve(), plan
        self.artifacts = self.root / "config/artifact_registry.json"
        self.raw = self.root / "config/raw_data_registry.json"
        self.directory = directory / run_id
        self.record = self.directory / "state.json"
        self.leases = None
        self.definitive = self.root == PROJECT_ROOT or "runtime_approval_sha256" in plan
        runtime_identity.require_validation()
        self.progress = progress
        self.policy_pin = None
        self._verified = None
        self.cache_hits = 0
        self.cache_misses = 0
        self.order = [str(number) for number in plan["sequence"]]
        if len(set(self.order)) != len(self.order) or not set(plan["reviews"]) <= set(
            plan["sequence"]
        ):
            raise ValueError(
                "Execution configuration has duplicate notebooks or unknown review gates."
            )
        self.paths = self.discover_notebooks()

    def discover_notebooks(self):
        sources = {}
        inventory = {}
        for path in self.root.glob("notebooks/phase*/*_*.ipynb"):
            inventory.setdefault(path.name.partition("_")[0], []).append(path)
        for number in self.order:
            paths = inventory.get(number, [])
            if len(paths) != 1:
                raise ValueError(f"Expected one notebook source for {number}.")
            sources[number] = paths[0].relative_to(self.root).as_posix()
        return sources

    def spec(self, number):
        return self.plan["notebooks"].get(number, {})

    def open(self, start=False, *, policy_pin=None):
        if policy_pin is not None:
            authorization = run_policy.bind(self, policy_pin)
            if start and "predecessor" in authorization:
                raise PermissionError("Use the linked epoch controller")
        if start:
            if self.plan.get("fresh_execution") and not getattr(self,"fresh_controller",False):
                raise PermissionError("Use the authorized fresh controller")
            self.graph(self.registries()[0])
            self.directory.mkdir(parents=True)
            self.state = {
                "schema_version": 1,
                "run_id": self.directory.name,
                "created": now(),
                "plan": digest(self.plan),
                "approvals": {},
                "approval_history": [],
                "notebooks": {
                    n: {"path": p, "state": "PENDING", "attempts": []}
                    for n, p in self.paths.items()
                },
            }
            if self.policy_pin:
                self.state["policy"] = self.policy_pin
                write_json(self.directory / "authorization.json",
                           run_policy.read_policy(self.directory, self.policy_pin))
            write_json(self.directory / "configuration.json", self.plan)
            self.save()
        else:
            self.state = read_json(self.record)
            if self.policy_pin or "policy" in self.state:
                if not self.policy_pin:
                    raise PermissionError("Policy pin required for this run")
                if read_json(self.directory / "authorization.json") != run_policy.check(self):
                    raise PermissionError("Archived authorization changed")
            if self.state["plan"] != digest(self.plan):
                raise ValueError(
                    "The execution configuration changed. Restore the run's configuration before resuming."
                )

    def save(self):
        write_json(self.record, self.state)

    def report(self, message):
        if self.progress is not None:
            self.progress(message)

    @contextmanager
    def measure_verification(self, label):
        started = perf_counter()
        hits, misses = self.cache_hits, self.cache_misses
        try:
            yield
        finally:
            new_hashes = self.cache_misses - misses
            self.report(
                f"{label} took {perf_counter() - started:.1f}s "
                f"({self.cache_hits - hits} cache hits, {new_hashes} misses / SHA-256 reads)."
            )

    def registry_identity(self):
        return {path.name: calculate_sha256(path) for path in (self.raw, self.artifacts)}

    @contextmanager
    def pin(self):
        previous = self.leases
        with ExitStack() as stack:
            self.leases = stack
            try:
                yield stack
            finally:
                self.leases = previous

    def registries(self):
        with read_guard(self.raw), read_guard(self.artifacts):
            raw = validate_raw_data_registry(read_json(self.raw))
            artifacts = validate_artifact_registry(read_json(self.artifacts), raw)["artifacts"]
        return artifacts, raw

    def graph(self, artifacts):
        by_path = {path: number for number, path in self.paths.items()}
        outputs = {n: {} for n in self.order}
        for key, entry in artifacts.items():
            producer = entry["producer"].get("path")
            if producer is not None:
                if producer not in by_path:
                    raise ValueError(f"Unscheduled registered producer {producer}")
                outputs[by_path[producer]][key] = entry
        graph = {}
        for n in self.order:
            spec = self.spec(n)
            if (
                "registered_count" in spec
                and len(outputs[n]) != spec["registered_count"]
            ):
                raise ValueError(
                    f"Notebook {n} has an incomplete registered output set."
                )
            refs = [dep for entry in outputs[n].values() for dep in entry["inputs"]]
            inputs = set(spec.get("artifacts", ())) | {
                d["artifact_id"] for d in refs if d["type"] == "artifact"
            }
            inputs -= outputs[n].keys()
            depends = {str(d) for d in spec.get("depends", ())}
            for key in inputs:
                parent = artifacts[key]["producer"].get("path")
                if parent:
                    depends.add(by_path[parent])
            if not depends <= set(self.order[: self.order.index(n)]):
                raise ValueError(
                    f"Notebook {n} has a dependency outside its approved prefix: {sorted(depends)}"
                )
            raw = set(spec.get("raw", ())) | {
                d["ref"] for d in refs if d["type"] == "raw_registry"
            }
            graph[n] = (outputs[n], inputs, depends, raw)
        return graph

    def fingerprint(self, relative):
        path = self.root / relative
        if path.resolve() != path or not path.is_relative_to(self.root):
            raise ValueError(f"Noncanonical input or output: {relative}")
        stamp = path.stat()
        if not path.is_file():
            raise ValueError(f"Expected a regular file: {relative}")
        if self._verified is not None:
            return self._verified(path, stamp, calculate_sha256)
        if self.leases is not None:
            self.leases.enter_context(lease(path))
        self.cache_misses += 1
        observed = calculate_sha256(path)
        if not os.path.samestat(stamp, path.stat()):
            raise ValueError(f"File replaced while hashing: {relative}")
        return {"size_bytes": stamp.st_size, "sha256": observed}

    def registered(self, entry):
        identity = self.fingerprint(entry["path"])
        if any(entry[k] != v for k, v in identity.items()):
            raise ValueError(f"Registered identity mismatch: {entry['path']}")
        return entry

    def raw_inputs(self, refs, raw, skip=()):
        records = {}
        for ref in sorted(refs):
            parts = ref.strip("/").split("/")
            resource = raw
            for part in parts[
                : parts.index("files") if "files" in parts else len(parts)
            ]:
                resource = resource[part]
            files = resource.get("files", {})
            names = [parts[-1]] if "files" in parts else sorted(files)
            for name in names:
                relative = (Path(resource["canonical_dir"]) / name).as_posix()
                if relative in skip:
                    continue
                entry = files[name]
                observed = self.fingerprint(relative)
                if any(entry[k] != observed[k] for k in observed if k in entry):
                    raise ValueError(f"Registered source identity mismatch: {relative}")
                records[relative] = observed
        return records

    def code(self, number, doc):
        cells = [c.source for c in doc.cells if c.cell_type == "code"]
        pending = list(cells)
        modules = {}
        while pending:
            source = pending.pop()
            names = set()
            for node in ast.walk(ast.parse(source)):
                if isinstance(node, ast.Import):
                    names.update(alias.name for alias in node.names)
                elif isinstance(node, ast.ImportFrom) and node.module:
                    names.add(node.module)
                    names.update(f"{node.module}.{alias.name}" for alias in node.names)
            for name in sorted(names):
                if name.split(".")[0] != "pancancer_epigenetics":
                    continue
                relative = f"src/{name.replace('.', '/')}.py"
                if relative not in modules and (self.root / relative).is_file():
                    modules[relative] = self.fingerprint(relative)["sha256"]
                    pending.append((self.root / relative).read_text(encoding="utf-8"))
        for relative in self.spec(number).get("code", ()):
            modules[relative] = self.fingerprint(relative)["sha256"]
        if (self.root / "config/paths.yaml").is_file():
            modules["config/paths.yaml"] = self.fingerprint("config/paths.yaml")[
                "sha256"
            ]
        return {"notebook": digest(cells), "modules": modules}

    def recovery(self, number):
        spec = self.spec(number)
        if spec.get("phase7_recovery"):
            require_clear(self.root, self.artifacts, int(number))
        if (
            spec.get("reconstruction")
            and Reconstruction.journal_path(self.artifacts, self.paths[number]).exists()
        ):
            raise ValueError(
                f"Notebook {number} has pending publication recovery. Follow the operational contract."
            )
        for path in spec.get("recovery", ()):
            if (self.root / path).exists():
                raise ValueError(f"Publication recovery is pending: {path}")

    def payload_identity(self, manifest, directory, *, staged=False):
        import io
        from hashlib import md5

        with read_guard(self.root / manifest) as stream:
            content = stream.read()
        rows = list(csv.DictReader(io.StringIO(content.decode("utf-8-sig")), delimiter="\t"))
        # A staged manifest must remain movable for publication. Bind the
        # buffered bytes here and compare with the published copy at closure.
        identity_manifest = {"size_bytes": len(content), "sha256": sha256(content).hexdigest()}
        if not staged and self.fingerprint(manifest) != identity_manifest:
            raise ValueError("Manifest changed during verification")
        members = []
        for row in rows:
            path = self.root / directory / row["id"] / row["filename"]
            if path.resolve() != path or not path.is_relative_to(self.root / directory):
                raise ValueError(f"Invalid payload location: {path}")
            stat = path.stat()
            if not path.is_file() or stat.st_size != int(row["size"]):
                raise ValueError(f"Invalid payload bytes: {path}")
            entry = getattr(self, "provider", {}).get(path)
            if entry is not None:
                locked, checksum, digest256 = entry
                if not os.path.samestat(locked, stat) or checksum != row["md5"].lower():
                    raise ValueError(f"Changed locked payload: {path}")
                members.append([row["id"], row["filename"], row["md5"], stat.st_size, digest256])
                continue
            with read_guard(path) as stream:
                provider = md5(usedforsecurity=False)
                while block := stream.read(1024 * 1024):
                    provider.update(block)
                if provider.hexdigest() != row["md5"].lower():
                    raise ValueError(f"Payload MD5 mismatch: {path}")
                identity = self.fingerprint(path.relative_to(self.root))
            members.append(
                [
                    row["id"],
                    row["filename"],
                    row["md5"],
                    stat.st_size,
                    identity["sha256"],
                ]
            )
        if not members or len({row[0] for row in members}) != len(members):
            raise ValueError(f"Invalid payload inventory: {manifest}")
        return {
            "manifest": identity_manifest,
            "count": len(members),
            "inventory": digest(members),
        }

    def inputs(self, number, artifacts, raw, graph):
        _, inputs, depends, refs = graph[number]
        spec = self.spec(number)
        evidence = {}
        for dep in sorted(depends):
            row = self.state["notebooks"][dep]
            if row["state"] != "VALIDATED":
                raise ValueError(
                    f"Notebook {number} requires current-run closure from {dep}."
                )
            effective = row["result"]
            if dep=="205" and self.state.get("scenario")=="strict":
                from .fresh_scenarios import view
                effective = view(self)
            if self.outputs(dep, graph, row["attempts"][-1]) != effective:
                raise ValueError(f"Current-run dependency evidence from {dep} changed.")
            evidence[dep] = effective
        records = {}
        for key in sorted(inputs):
            entry = artifacts[key]
            identity = self.registered(entry)
            if entry["producer"]["type"] == "notebook" and not any(
                accepted["registered"].get(key) == identity
                for accepted in evidence.values()
            ):
                raise ValueError(
                    f"Input {key} lacks its accepted current-run identity."
                )
            records[key] = identity
        return {
            "payloads": {
                manifest: self.payload_identity(manifest, directory)
                for manifest, directory in spec.get("payloads", {}).items()
                if manifest not in spec.get("outputs", ())
            },
            "dependencies": {dep: digest(value) for dep, value in evidence.items()},
            **({"parent_attempts": {
                dep: self.state["notebooks"][dep]["attempts"][-1]["id"] for dep in evidence
            }} if self.policy_pin else {}),
            "registered": records,
            "fixed": self.raw_inputs(refs, raw, spec.get("outputs", ()))
            | {path: self.fingerprint(path) for path in spec.get("inputs", ())}
            | {
                path: self.fingerprint(path)
                for path in spec.get("payloads", {})
                if path not in spec.get("outputs", ())
            },
        }

    def outputs(self, number, graph, attempt):
        spec = self.spec(number)
        self.recovery(number)
        paths = [path.format(attempt=attempt["id"]) for path in spec.get("outputs", ())]
        paths += attempt.get("extra_paths", [])
        return {
            "registered": {k: self.registered(e) for k, e in graph[number][0].items()},
            "files": {path: self.fingerprint(path) for path in paths},
            "payloads": {
                manifest: self.payload_identity(manifest, directory)
                for manifest, directory in spec.get("payloads", {}).items()
            },
        }

    def check_controller(self, expected):
        runtime_identity.authenticate(expected, runtime_identity.observe())

    def settings(self, number, *, kernel=False):
        runtime_identity.require_validation()
        runtime = {"protocol": 2}
        if self.definitive:
            approved = runtime_identity.approval(self.root, self.plan, number, self.fingerprint)
            stage = approved["stage"]
            if kernel:
                observed = _sessions.get(number)
                if observed is None or observed["runtime"] != digest(stage["kernel"]):
                    raise ValueError("Missing verified kernel preflight")
            else:
                self.check_controller(stage["controller"])
            runtime.update(approved)
        return {
            "runtime": runtime,
            "python": str(Path(sys.executable).resolve()),
            "versions": {
                name: version(name)
                for name in self.plan.get(
                    "packages", ("nbclient", "nbformat", "ipykernel")
                )
            },
            "environment": {
                name: os.environ[name]
                for name in RUNTIME_ENV
                if name in os.environ
                and (
                    name not in {"PANCANCER_RSCRIPT", "R_LIBS_USER"}
                    or number in {"205", "800"}
                )
            },
            "authorization": self.spec(number).get("authorize", {}),
        }

    def kernel_settings(self, number, native=None, session=None):
        return {
            **self.settings(number, kernel=True),
            "controls": {
                name: os.environ.get(name)
                for name in (
                    *self.spec(number).get("authorize", {}),
                    *runner_operator.controls(number),
                )
            },
            "native_evidence": native,
            "session": session,
        }

    def verify_kernel(self, number, attempt, kernel, *, closure=False, approvals=None):
        expected = attempt["prepared"]["settings"]
        for field in ("python", "versions", "environment", "runtime"):
            if field not in kernel or field not in expected or kernel[field] != expected[field]:
                raise ValueError(
                    f"Notebook {number} kernel {field} differs from the approved attempt settings."
                )
        for name, value in expected["authorization"].items():
            if kernel["controls"].get(name) != value:
                raise ValueError(
                    f"Notebook {number} kernel lacks its authorized {name} setting."
                )
        if closure and number == "205" and "current_methods" in self.plan:
            self.verify_packet(attempt, kernel)
            return
        if closure and number == "205":
            if self.policy_pin and kernel["native_evidence"]["decision"] != run_policy.check(self, number)["decision205"]:
                raise ValueError("Notebook 205 decision differs from run policy")
            if self.policy_pin:
                self.verify_packet(attempt, kernel)
            decision_path = kernel["controls"].get("PANCANCER_205_SEX_DECISION")
            if (
                not decision_path
                or read_json(Path(decision_path))
                != kernel["native_evidence"]["decision"]
            ):
                raise ValueError(
                    "Notebook 205 closure did not identify the native owner-approved decision."
                )
        if closure and number in runner_operator.STAGES:
            runner_operator.verify_final(
                self, number, attempt, kernel, approvals=approvals
            )

    def verify_packet(self, attempt, kernel):
        from . import current_evidence as evidence
        binding = evidence.context(self, attempt)
        folder = self.directory / attempt["id"]
        native = kernel["native_evidence"]
        if "current_methods" in self.plan:
            from . import method205
            method205.authorize(run_policy.check(self,"205"),self.plan)
            verified = method205.read(folder,dict(binding,rules=method205.RULES,branch=self.plan["branch"]))
            if self.definitive:
                record = read_json(self.artifacts)["artifacts"]["phase2.205.program_discovery_metadata"]
                path = self.root / record["path"]
                with read_guard(path):
                    if (self.fingerprint(record["path"])["sha256"]!=record["sha256"]
                            or read_json(path)["sex_at_birth_sensitivity"]["decision"]!=verified):
                        raise ValueError("Unverified published 205 evidence")
            if self.plan.get("fresh_execution"):
                from .fresh_scenarios import check_variant
                check_variant(folder,verified,native["sensitivity"])
            if verified["decision"] != native["decision"]:
                raise ValueError("Unbound method decision")
            return
        pins = native["evidence_pins"]
        packet = evidence.load(folder / "matched205", binding, pins["matched205"])
        if evidence.validate(packet) != native["decision"]["evidence_sha256"]:
            raise ValueError("Unbound 205 evidence")
        if self.definitive:
            evidence.load(folder / "observations205", dict(binding, packet=pins["matched205"]),
                          pins["observations205"])

    def prepare(self, number, graph, artifacts, raw, *, kernel=False):
        doc = read_notebook(self.root / self.paths[number])
        code = self.code(number, doc)
        if self.definitive:
            code["raw_registry"] = calculate_sha256(self.raw)
            code["producer_scope"] = digest({
                key: value for key, value in artifacts.items()
                if key not in graph[number][0] and value["producer"].get("path") in
                {self.paths[n] for n in (graph[number][2] if self.plan.get("fresh_execution") else self.order[:self.order.index(number)])}
            })
        return doc, {
            "code": code,
            "inputs": self.inputs(number, artifacts, raw, graph),
            "settings": self.settings(number, kernel=kernel),
        }

    def prepare_next(self, number):
        with self.measure_verification(f"Notebook {number} preparation"):
            artifacts, raw = self.registries()
            graph = self.graph(artifacts)
            self.recovery(number)
            return self.prepare(number, graph, artifacts, raw)

    def invalidate(self, number, row, error):
        row.update(state="STALE", blocker=str(error))
        row.pop("gate", None)
        row.pop("result", None)
        for key in list(self.state["approvals"]):
            if key.split(":")[0] == number:
                self.state["approval_history"].append(
                    {
                        "gate": key,
                        "superseded": now(),
                        **self.state["approvals"].pop(key),
                    }
                )

    def inspect_accepted(self):
        if os.name != "nt":
            return self._inspect_accepted()
        # One scan only. Neither timestamps nor persistent cache entries
        # establish identity. Keep every first read protected until teardown.
        with ExitStack() as stack:
            cache = {}

            def protected(path, stamp, hash_file):
                if path in cache:
                    original, value = cache[path]
                    if not os.path.samestat(original, stamp):
                        raise ValueError(f"Leased path replaced: {path}")
                    self.cache_hits += 1
                    return value.copy()
                stack.enter_context(lease(path))
                self.cache_misses += 1
                value = dict(size_bytes=stamp.st_size, sha256=hash_file(path))
                if not os.path.samestat(stamp, path.stat()):
                    raise ValueError(f"File replaced while hashing: {path}")
                cache[path] = stamp, value
                return value.copy()

            self._verified = protected
            try:
                for path in (self.raw, self.artifacts):
                    stack.enter_context(lease(path))
                with runtime_identity.protected_reads(protected):
                    return self._inspect_accepted()
            finally:
                self._verified = None

    def _inspect_accepted(self):
        accepted = [
            (number, row)
            for number, row in self.state["notebooks"].items()
            if row["state"] in ACCEPTED and "result" in row and number not in getattr(self,"inherited",())
        ]
        invalidated = False
        self.report(f"Verifying {len(accepted)} accepted notebooks.")
        with self.measure_verification("Accepted notebook verification"):
            artifacts, raw = self.registries()
            graph = self.graph(artifacts)
            for index, (number, row) in enumerate(accepted, 1):
                self.report(
                    f"Authenticating notebook {number} ({index}/{len(accepted)})."
                )
                attempt = row["attempts"][-1]
                try:
                    _, prepared = self.prepare(number, graph, artifacts, raw)
                    outputs = self.outputs(number, graph, attempt)
                    if self.definitive:
                        receipt = read_json(self.directory / attempt["closure"])
                        if (receipt["attempt"] != attempt["id"] or receipt["number"] != number
                                or receipt["prepared_sha256"] != digest(attempt["prepared"])
                                or receipt["kernel"] != attempt["kernel"]
                                or receipt["outputs"] != outputs
                                or receipt["preflight"] != digest(prepared["settings"]["runtime"]["stage"]["kernel"])):
                            raise ValueError("Accepted receipt changed")
                    if self.policy_pin and number == "205":
                        self.verify_packet(attempt, attempt["kernel"])
                    if prepared != attempt["accepted"] or outputs != row["result"]:
                        raise ValueError(
                            "Code, settings, inputs, or published identities changed."
                        )
                except (OSError, ValueError, KeyError) as error:
                    self.invalidate(number, row, error)
                    invalidated = True
            from pancancer_epigenetics.runner_outcomes import dispatch

            for n, item in self.state["notebooks"].items():
                if item["state"] == "NOT_APPLICABLE":
                    try:
                        dispatch(self, n, item, verify=True)
                    except (OSError, ValueError, KeyError, RuntimeError, TypeError) as error:
                        self.invalidate(n, item, error)
                        invalidated = True
            if invalidated:
                self.save()
        return invalidated

    def wait_gate(self, number, row, label, signature, evidence=None, *, persist=True):
        gate = f"{number}:{label}"
        if self.policy_pin:
            if label != "review":
                raise PermissionError("Unexpected manual gate")
            run_policy.grant(self, number, label, signature)
            return False
        if self.state["approvals"].get(gate, {}).get("signature") == signature:
            if row.get("gate", {}).get("id") == gate:
                row.pop("gate", None)
                row.pop("blocker", None)
            return False
        row.update(
            state="AWAITING_OPERATOR" if evidence is not None else "AWAITING_REVIEW",
            gate={"id": gate, "signature": signature},
            blocker=f"Explicit approval required for {gate}.",
        )
        if evidence is not None:
            row["gate"]["evidence"] = evidence
        if persist:
            self.save()
        return True

    def operator_pending(self, number, row, attempt):
        for stage in runner_operator.STAGES.get(number, ()):
            try:
                evidence = runner_operator.basis(self, number, attempt, stage)
            except FileNotFoundError:
                row.pop("gate", None)
                row["blocker"] = runner_operator.WAITING[stage]
                self.save()
                return True
            if self.wait_gate(
                number, row, stage, digest([attempt["id"], stage, evidence]), evidence
            ):
                return True
        return False

    def approve(self, gate, by, note):
        self.inspect_accepted()
        number, _, stage = gate.partition(":")
        row = self.state["notebooks"].get(number, {})
        if (
            stage in runner_operator.STAGES.get(number, ())
            and row.get("state") == "AWAITING_OPERATOR"
            and row.get("working_copy")
        ):
            presented = row.get("gate")
            if self.invalidate_operator_attempt():
                raise ValueError(f"The operator attempt for {gate} is stale.")
            self.operator_pending(number, row, row["attempts"][-1])
            if presented != row.get("gate"):
                raise ValueError(
                    "Stage evidence changed. Review the current gate in status before approving."
                )
        if (
            row.get("state") not in {"AWAITING_REVIEW", "AWAITING_OPERATOR"}
            or row.get("gate", {}).get("id") != gate
        ):
            raise ValueError(f"Gate {gate} is not awaiting approval.")
        if stage != "review" and stage not in runner_operator.STAGES.get(number, ()):
            _, current = self.prepare_next(number)
            if digest(current) != row["gate"]["signature"]:
                raise ValueError("Preparation changed before authorization")
        self.record_approval(gate, row, by, note)

    def record_approval(self, gate, row, by, note):
        if not by.strip() or not note.strip():
            raise ValueError("Approval requires a reviewer and decision note.")
        self.state["approvals"][gate] = {
            **{key: value for key, value in row["gate"].items() if key != "id"},
            "by": by,
            "note": note,
            "at": now(),
        }
        self.save()

    def confirm_rebuild(self, number, row, prepared, approval_prompt):
        presented = row["gate"].copy()
        answer = approval_prompt(presented.copy(), prepared)
        if answer is None:
            return None
        # The CLI lock protects state from other invocations. Notebook files
        # and external publications can still change while the prompt is open.
        try:
            plan_identity = self.state["plan"]
            unchanged = (
                digest(read_json(self.record)) == digest(self.state)
                and digest(read_json(self.root / "config/definitive_execution.json"))
                == plan_identity
                and digest(read_json(self.directory / "configuration.json")) == plan_identity
                and self.discover_notebooks() == self.paths
            )
        except (OSError, ValueError) as error:
            raise InteractiveGateChanged(
                f"Cannot recheck the run records: {error}"
            ) from error
        if not unchanged:
            raise InteractiveGateChanged(
                "Run state, configuration, or notebook locations changed while awaiting approval."
            )
        if self.inspect_accepted():
            self.report("Accepted evidence changed while awaiting approval.")
            return None
        doc, current = self.prepare_next(number)
        if digest(current) != presented["signature"]:
            raise InteractiveGateChanged(
                f"{presented['id']} changed while awaiting approval. "
                "Resume to inspect the new signature."
            )
        self.record_approval(presented["id"], row, *answer)
        self.wait_gate(number, row, "rebuild", presented["signature"])
        return doc, current

    def notebook_for_attempt(self, number, doc, attempt):
        spec = self.spec(number)
        check = spec.get("closure", "True").replace("{attempt}", attempt["id"])
        overrides = spec.get("overrides", {})
        extra_paths = spec.get("extra_paths", "()")
        kernel_evidence = spec.get("kernel_evidence", "{}")
        for cell in doc.cells:
            if cell.cell_type == "code":
                cell.outputs = []
                cell.execution_count = None
        arguments = (str(self.directory), str(self.root), number, attempt["id"])
        staged = number in runner_operator.STAGES
        if staged:
            runner_operator.decorate(number, doc, arguments)
        if self.plan.get("fresh_execution"):
            from .fresh_scenarios import decorate
            decorate(number,doc,arguments)
        if number == "205" and "current_methods" in self.plan:
            marker = "_method_arguments = None"
            cell, = [c for c in doc.cells if c.cell_type=="code" and marker in c.source]
            cell.source = cell.source.replace(marker, f"_method_arguments = {arguments!r}")
        elif number == "205" and self.policy_pin:
            anchor = "approved_sex_sensitivity_summary, sex_decision_receipt = apply_sex_decision("
            matches = [c for c in doc.cells if c.cell_type == "code" and anchor in c.source]
            if len(matches) != 1 or matches[0].source.count(anchor) != 1:
                raise ValueError("Unknown 205 decision boundary")
            matches[0].source = matches[0].source.replace(
                anchor, "from pancancer_epigenetics.run_policy import decision205\n"
                f"_pins205 = decision205(*{arguments!r}, sex_review_evidence, globals())\n" + anchor
            )
            kernel_evidence = f"dict({kernel_evidence}, evidence_pins=_pins205)"
        for i, source in sorted(
            overrides.items(), key=lambda pair: int(pair[0]), reverse=True
        ):
            doc.cells.insert(int(i), nbformat.v4.new_code_cell(source))
        if self.definitive:
            if number == "108":
                cell = doc.cells[40]
                if cell.cell_type != "code" or "MD5" not in cell.source:
                    raise ValueError("Unknown assisted acquisition boundary")
                cell.source = (
                    "from pancancer_epigenetics.execution_runner import pin_acquired\n"
                    f"pin_acquired(*{arguments!r}, STAGED_DOWNLOAD_MANIFEST, "
                    "candidate_identities[PRIMARY_DOWNLOAD_MANIFEST_PATH])\n"
                ) + cell.source
            for cell in doc.cells:
                if cell.cell_type == "code":
                    cell.source = runtime_identity.unconditional(cell.source)
            doc.cells.insert(0, nbformat.v4.new_code_cell(
                "from pancancer_epigenetics.execution_runner import preflight as _preflight\n"
                f"_preflight(*{arguments!r})"
            ))
        doc.cells.append(
            nbformat.v4.new_code_cell(
                f"if not ({check}):\n"
                f"    raise RuntimeError('Notebook {number} did not reach its required closure.')\n"
                "from pancancer_epigenetics.execution_runner import capture_closure\n"
                f"capture_closure(*{arguments!r}, extra_paths={extra_paths}, "
                f"kernel_evidence={kernel_evidence}, session={'_runner_session' if staged else 'None'})"
            )
        )
        return doc

    def start_attempt(self, number, row, prepared):
        if self.definitive:
            with read_guard(self.artifacts), read_guard(self.raw):
                _, current = self.prepare_next(number)
                if current != prepared:
                    raise ValueError("Preparation changed before handoff")
                before = self.registry_identity()
        else:
            before = self.registry_identity()
        attempt = {
            "id": f"r{number}-{uuid4().hex}",
            "started": now(),
            "started_unix": time(),
            "prepared": prepared,
            "registry_before": before,
        }
        folder = self.directory / attempt["id"]
        folder.mkdir()
        attempt["notebook"] = f"{attempt['id']}/executed.ipynb"
        attempt["closure"] = f"{attempt['id']}/closure.json"
        row["attempts"].append(attempt)
        return attempt

    def finish_attempt(self, attempt, status, error=None):
        if hasattr(error, "kernel_lifecycle"):
            attempt["kernel_lifecycle"] = error.kernel_lifecycle
        attempt.update(
            ended=now(),
            duration_seconds=round(time() - attempt["started_unix"], 3),
            status=status,
        )
        if error is not None:
            attempt["error"] = str(error)

    def verified_execution(self, number, doc, attempt):
        executed = read_notebook(self.directory / attempt["notebook"])
        expected = self.notebook_for_attempt(number, doc, attempt).cells
        if len(expected) != len(executed.cells) or any(
            a.cell_type != b.cell_type or a.source != b.source
            for a, b in zip(expected, executed.cells)
        ):
            raise ValueError(
                "The executed working copy does not match the issued notebook."
            )
        counts = []
        for cell in executed.cells:
            if (
                cell.cell_type == "code"
                and cell.source.strip()
                and (
                    cell.execution_count is None
                    or any(o.output_type == "error" for o in cell.outputs)
                )
            ):
                raise ValueError(
                    "The working copy contains unexecuted or failed code cells."
                )
            if cell.cell_type == "code" and cell.source.strip():
                counts.append(cell.execution_count)
        if any(type(count) is not int or count < 1 for count in counts) or counts != sorted(
            set(counts)
        ):
            raise ValueError(
                "Run the issued code cells in order before capturing closure."
            )
        return executed

    def verify_closure(self, number, graph, attempt, *, approvals=None):
        captured = read_json(self.directory / attempt["closure"])
        if self.definitive and (
            captured.get("registry_after") != self.registry_identity()
            or captured.get("registry_before") != attempt["registry_before"]
            or captured.get("preflight") != digest(attempt["prepared"]["settings"]["runtime"]["stage"]["kernel"])
        ):
            raise ValueError("Stale registry or runtime receipt")
        if captured["attempt"] != attempt["id"] or captured["number"] != number:
            raise ValueError(
                "Closure receipt belongs to a different execution attempt."
            )
        preparation_digest = digest(attempt["prepared"])
        if captured.get("prepared_sha256") != preparation_digest:
            raise ValueError("Closure receipt identifies a different preparation.")
        _verify_closure_time(attempt["started"], captured["at"])
        self.verify_kernel(
            number, attempt, captured["kernel"], closure=True, approvals=approvals
        )
        self.verify_native_paths(number, attempt, captured["extra_paths"])
        current = self.outputs(
            number, graph, {**attempt, "extra_paths": captured["extra_paths"]}
        )
        if captured["outputs"] != current:
            raise ValueError(
                "Outputs changed after the execution closure was captured."
            )
        return captured, current

    def verify_native_paths(self, number, attempt, paths):
        if (
            not isinstance(paths, list)
            or any(not isinstance(path, str) for path in paths)
            or paths != sorted(set(paths))
        ):
            raise ValueError("Closure receipt has invalid native evidence paths.")
        if number in {"700", "703"} and paths:
            raise ValueError("Unexpected extra native evidence in the closure receipt.")
        if (
            number == "701"
            and self.spec(number).get("fresh_evidence")
            and set(paths)
            != set(runner_operator.read_receipt(self, attempt, "calibration")["files"])
        ):
            raise ValueError("Closure receipt differs from the authorized calibration files.")
        if self.spec(number).get("fresh_evidence") and (
            not paths
            or any(
                (self.root / path).stat().st_mtime < attempt["started_unix"]
                for path in paths
            )
        ):
            raise ValueError("The native evidence must be generated during this attempt.")

    def validate_preparation(
        self, number, attempt, artifacts, raw, graph, *, closure=None, approvals=None
    ):
        _, prepared = self.prepare(number, graph, artifacts, raw, kernel=number in _sessions)
        records = self.state["approvals"] if approvals is None else approvals
        archive = runner_publication.validate(
            self, number, attempt, prepared, artifacts, raw,
            None if closure is None else closure["kernel"], records,
        )
        return prepared, archive

    def transferred_outputs(self, number, executed):
        relative = self.paths[number]
        saved = read_json(self.root / relative)
        injected = {int(i) for i in self.spec(number).get("overrides", {})}
        # Each insertion is keyed to an original cell boundary.
        ordinary = list(executed.cells[int(self.definitive):-1])
        for i in sorted(
            (i + offset for offset, i in enumerate(sorted(injected))), reverse=True
        ):
            ordinary.pop(i)
        if (saved["nbformat"], saved["nbformat_minor"]) >= (4, 5):
            transfer_cell_ids(relative, saved["cells"], ordinary)
        for original, output in zip(saved["cells"], ordinary, strict=True):
            if original["cell_type"] == "code":
                original["outputs"] = output.outputs
                original["execution_count"] = output.execution_count
        # Use the JSON representation to retain source and metadata fields as
        # stored and avoid nbformat's automatic cell-ID repairs.
        return json.dumps(saved, indent=1, sort_keys=True, ensure_ascii=False) + "\n"

    def acceptance_evidence(self, number, doc, attempt, *, approvals=None):
        executed = self.verified_execution(number, doc, attempt)
        artifacts, raw = self.registries()
        graph = self.graph(artifacts)
        captured, current = self.verify_closure(
            number, graph, attempt, approvals=approvals
        )
        prepared, archive = self.validate_preparation(
            number, attempt, artifacts, raw, graph, closure=captured, approvals=approvals
        )
        evidence = {
            "accepted": prepared,
            "extra_paths": captured["extra_paths"],
            "kernel": captured["kernel"],
            "result": current,
            "validation": "Verified current-run closure and output identities",
        }
        return self.transferred_outputs(number, executed), evidence, archive

    def accept(self, number, row, doc, attempt):
        with _lock_artifact_registry(self.artifacts), self.pin() as leases:
            for path in (self.artifacts, self.raw, self.directory / attempt["closure"],
                         self.directory / attempt["notebook"]):
                leases.enter_context(read_guard(path))
            content, evidence, _ = self.acceptance_evidence(number, doc, attempt)
            destination = self.root / self.paths[number]
            atomic_write(destination, content)
            leases.enter_context(read_guard(destination))
            if calculate_sha256(destination) != sha256(content.encode()).hexdigest():
                raise ValueError("Notebook transfer changed")
            attempt.update(evidence)
            self.finish_attempt(attempt, "VALIDATED")
            self.advance_accepted(number, row, attempt)

    def advance_accepted(self, number, row, attempt, *, persist=True):
        current = attempt["result"]
        row.update(state="VALIDATED", result=current)
        row.pop("blocker", None)
        if int(number) in self.plan["reviews"] and self.wait_gate(
            number, row, "review", digest([attempt["id"], current]), persist=persist
        ):
            return
        if persist:
            self.save()

    def run(self, *, approval_prompt=None):
        if self.plan.get("fresh_execution") and not getattr(self,"fresh_controller",False):
            raise PermissionError("Use the authorized fresh controller")
        if getattr(self, "policy_pin", None):
            from .autonomous import run
            return run(self)
        if self.definitive:
            raise PermissionError("Definitive execution requires a run policy")
        invalidated = self.inspect_accepted()
        if invalidated and (approval_prompt is not None or self.plan.get("outcome_routes")):
            return
        if self.invalidate_operator_attempt():
            return
        for number in self.order:
            row = self.state["notebooks"][number]
            if row["state"] == "RUNNING":
                self.finish_attempt(
                    row["attempts"][-1],
                    "INTERRUPTED",
                    "Previous runner process stopped.",
                )
                row.update(
                    state="INTERRUPTED", blocker="Previous runner process stopped."
                )
                self.save()
                return
            if row["state"] in ACCEPTED and "result" in row:
                attempt = row["attempts"][-1]
                previous_gate = row.get("gate")
                if int(number) in self.plan["reviews"] and self.wait_gate(
                    number, row, "review", digest([attempt["id"], row["result"]])
                ):
                    return
                if row["state"] != "VALIDATED" or previous_gate != row.get("gate"):
                    row["state"] = "VALIDATED"
                    self.save()
                continue
            try:
                from pancancer_epigenetics.runner_outcomes import dispatch

                if row.get("nonexecution") and row["state"] != "NOT_APPLICABLE":
                    raise ValueError("Invalidated branch requires reconciliation before reuse")
                if dispatch(self, number, row):
                    continue
                doc, prepared = self.prepare_next(number)
                if row["state"] == "AWAITING_OPERATOR" and row.get("working_copy"):
                    attempt = row["attempts"][-1]
                    if self.operator_pending(number, row, attempt):
                        return
                    if not (self.directory / attempt["closure"]).is_file():
                        row["blocker"] = self.spec(number)["instructions"]
                        self.save()
                        return
                    with self.measure_verification(f"Notebook {number} closure verification"):
                        self.accept(number, row, doc, attempt)
                    if approval_prompt is not None:
                        return
                else:
                    for gate in (
                        ()
                        if number in runner_operator.STAGES
                        else self.spec(number).get("gates", ())
                    ):
                        if self.wait_gate(number, row, gate, digest(prepared)):
                            if approval_prompt is None or gate != "rebuild":
                                return
                            confirmed = self.confirm_rebuild(
                                number, row, prepared, approval_prompt
                            )
                            if confirmed is None:
                                return
                            doc, prepared = confirmed
                    self.execute(number, row, doc, prepared)
            except InteractiveGateChanged:
                raise
            except (OSError, ValueError, KeyError, RuntimeError) as error:
                if row["state"] == "AWAITING_OPERATOR":
                    row["blocker"] = str(error)
                else:
                    row.update(state="FAILED", blocker=str(error))
                self.save()
            if row["state"] != "VALIDATED":
                return
        self.write_execution_report()

    def invalidate_operator_attempt(self):
        for number, row in self.state["notebooks"].items():
            if row["state"] != "AWAITING_OPERATOR" or not row.get("working_copy"):
                continue
            attempt = row["attempts"][-1]
            with _lock_artifact_registry(self.artifacts):
                try:
                    artifacts, raw = self.registries()
                    graph = self.graph(artifacts)
                    self.recovery(number)
                    closure = None
                    if number in runner_publication.SUPPORTED and (
                        self.directory / attempt["closure"]
                    ).exists():
                        closure, _ = self.verify_closure(number, graph, attempt)
                    self.validate_preparation(
                        number, attempt, artifacts, raw, graph, closure=closure
                    )
                except (OSError, ValueError, KeyError, RuntimeError) as error:
                    self.finish_attempt(attempt, "STALE", error)
                    self.invalidate(
                        number, row, f"{error} Stop the old kernel before resuming."
                    )
                    row.pop("working_copy", None)
                    self.save()
                    return True
        return False

    def restart_operator(self):
        for number, row in self.state["notebooks"].items():
            if row["state"] == "AWAITING_OPERATOR" and row.get("working_copy"):
                attempt = row["attempts"][-1]
                reason = "Operator confirmed the previous kernel stopped and requested a fresh attempt."
                self.finish_attempt(attempt, "INTERRUPTED", reason)
                self.invalidate(number, row, reason)
                row.pop("working_copy", None)
                row["state"] = "INTERRUPTED"
                self.save()
                return
        raise ValueError("There is no issued operator attempt to restart.")

    def write_execution_report(self):
        target = self.root / "docs" / "executions" / f"{self.directory.name}.md"
        target.parent.mkdir(parents=True, exist_ok=True)
        lines = [
            f"# Definitive scientific execution {self.directory.name}",
            "",
            f"Run initialized {self.state['created']}.",
            f"Execution configuration SHA-256 `{self.state['plan']}`.",
            "",
            "| Notebook | Validated at (UTC) | Attempt | Registered outputs |",
            "| --- | --- | --- | --- |",
        ]
        for number, row in self.state["notebooks"].items():
            if row["state"] == "NOT_APPLICABLE":
                evidence = row["nonexecution"]
                lines.append(f"| {number} | NOT_APPLICABLE | {evidence['reason']} | "
                             f"No computation. Receipt `{evidence['receipt']}` |")
                continue
            attempt = row["attempts"][-1]
            lines.append(
                f"| {number} | {attempt.get('recovered_at', attempt['ended'])} | {attempt['id']} | "
                f"{len(row['result']['registered'])} |"
            )
        lines += ["", "## Approvals", ""]
        for gate, approval in self.state["approvals"].items():
            by, note = (" ".join(approval[k].split()) for k in ("by", "note"))
            lines.append(f"- **{gate}** approved by {by} at {approval['at']}. {note}")
        if self.state.get("recovery_history"):
            lines += ["", "## Completed-attempt recoveries", ""]
            for record in self.state["recovery_history"]:
                lines.append(
                    f"- Notebook {record['notebook']} attempt `{record['attempt']}` "
                    f"recovered at {record['at']} with evidence SHA-256 "
                    f"`{record['evidence_digest']}`."
                )
        lines += ["", "Detailed evidence is retained in the ignored run directory.", ""]
        atomic_write(target, "\n".join(lines))

    def execute(self, number, row, doc, prepared):
        spec = self.spec(number)
        if spec.get("operator") or row.get("operator_required"):
            for relative in spec.get("fresh", ()):
                if (self.root / relative).exists():
                    row.pop("working_copy", None)
                    row.update(
                        state="AWAITING_OPERATOR",
                        blocker=f"Park the previous file before a fresh attempt: {relative}",
                    )
                    self.save()
                    return
            attempt = self.start_attempt(number, row, prepared)
            copy = self.notebook_for_attempt(number, doc, attempt)
            atomic_write(
                self.directory / attempt["notebook"], nbformat.writes(copy) + "\n"
            )
            # Freeze the state before exposing the working copy to the operator.
            row.update(
                state="AWAITING_OPERATOR",
                blocker=spec["instructions"],
                working_copy=attempt["notebook"],
            )
            self.save()
            self.operator_pending(number, row, attempt)
            return
        attempt = self.start_attempt(number, row, prepared)
        path = self.directory / attempt["notebook"]
        copy = self.notebook_for_attempt(number, doc, attempt)
        row.update(state="RUNNING", blocker=None)
        self.save()
        env = dict(os.environ, **spec.get("authorize", {}))
        try:
            client = NotebookClient(
                copy,
                kernel_name="python3",
                kernel_manager_class=VenvKernelManager,
                timeout=None,
                resources={"metadata": {"path": str(self.root)}},
                allow_errors=False,
                record_timing=True,
            )
            self.report(f"Notebook {number} starting a fresh kernel.")
            started = perf_counter()
            if self.definitive:
                atomic_write(path, nbformat.writes(copy) + "\n")
                supervised_execution(path, self.root, env)
                copy = read_notebook(path)
            elif sys.platform == "win32":
                # The local CLI owns nbclient's synchronous loop too. Leaving
                # overlapped socket I/O alive can abort Windows at process exit.
                execute_managed(client, env=env)
            else:
                client.execute(env=env)
            self.report(
                f"Notebook {number} kernel execution completed in {perf_counter() - started:.1f}s."
            )
            atomic_write(path, nbformat.writes(copy) + "\n")
            with self.measure_verification(f"Notebook {number} closure verification"):
                self.accept(
                    number, row, read_notebook(self.root / self.paths[number]), attempt
                )
        except (KeyboardInterrupt, asyncio.CancelledError) as error:
            atomic_write(path, nbformat.writes(copy) + "\n")
            self.finish_attempt(attempt, "INTERRUPTED", error)
            row.update(state="INTERRUPTED", blocker="Execution interrupted.")
            self.save()
        except Exception as error:
            if not self.definitive or not path.exists():
                atomic_write(path, nbformat.writes(copy) + "\n")
            self.finish_attempt(attempt, "FAILED", error)
            row.update(
                state="FAILED",
                blocker=(
                    str(error).strip().splitlines()[-1]
                    if str(error).strip()
                    else type(error).__name__
                ),
            )
            if assisted_request(error, spec):
                row["operator_required"] = True
                row["blocker"] = spec["instructions"]
            self.save()
            if row.get("operator_required"):
                self.execute(
                    number, row, read_notebook(self.root / self.paths[number]), prepared
                )


def assisted_request(error, spec):
    expected = spec.get("operator_error")
    return bool(
        expected and isinstance(error, CellExecutionError)
        and error.ename == "ValueError"
        and error.evalue in (expected, expected + ".")
    )


def supervised_execution(path, root, env):
    """A process failure always takes precedence over the private response pipe."""
    nonce = uuid4().hex
    process = subprocess.run(
        [sys.executable, "-B", "-c",
         "from pancancer_epigenetics.execution_runner import execute_child; execute_child()",
         str(path), str(root), nonce], cwd=root, env=env, stdout=subprocess.PIPE, check=True,
    )
    try:
        record = json.loads(process.stdout)
        if (not isinstance(record, dict) or record.get("nonce") != nonce
                or record.get("notebook") != calculate_sha256(path)
                or process.stdout != json.dumps(record, sort_keys=True).encode()):
            raise ValueError
        status = record.pop("status")
        del record["nonce"], record["notebook"]
        if status == "kernel" and set(record) == {"lifecycle"}:
            info = record["lifecycle"]
            if (not isinstance(info, dict) or not isinstance(info.get("message"), str)
                    or not isinstance(info.get("shutdown_status"), str)
                    or not isinstance(info.get("stderr"), str)
                    or len(json.dumps(info)) > 8192):
                raise ValueError
            error = DeadKernelError(
                f"{info['message']} (shutdown={info['shutdown_status']}, "
                f"exit={info.get('native_exit')}, stderr={info['stderr']!r})"
            )
            error.kernel_lifecycle = info
            raise error
        if status == "ok" and not record:
            return
        if (status != "cell" or set(record) != {"traceback", "ename", "evalue"}
                or not all(isinstance(item, str) for item in record.values())
                or not record["ename"] or not record["traceback"]):
            raise ValueError
    except (ValueError, KeyError, TypeError, OSError) as error:
        raise RuntimeError("Invalid notebook subprocess receipt") from error
    raise CellExecutionError(**record)


def execute_child():
    runtime_identity.require_validation()
    path, root = map(Path, sys.argv[1:3])
    copy = read_notebook(path)
    VenvKernelManager.shutdown_result = None
    client = NotebookClient(
        copy, kernel_name="python3", kernel_manager_class=VenvKernelManager,
        timeout=None, resources={"metadata": {"path": str(root)}},
        allow_errors=False, record_timing=True,
    )
    publish = None
    if os.environ.get(run_policy.PIN):
        from .runner_monitor import instrument
        publish = instrument(client, path)
    result = {"status": "ok"}
    # Own the selector loop in this one-shot manager. Socket readiness
    # avoids pending Windows overlapped I/O during interpreter finalization.
    try:
        execute_managed(client)
    except CellExecutionError as error:
        result = dict(status="cell", traceback=error.traceback, ename=error.ename,
                      evalue=error.evalue)
    except DeadKernelError:
        result = {"status": "kernel"}
    except Exception:
        if publish:
            publish(kernel="manager_error", outcome="manager_error", lifecycle=client.lifecycle)
        raise
    finally:
        content = (nbformat.writes(copy) + "\n")
        atomic_write(path, content)
    if VenvKernelManager.shutdown_result != 0:
        result = {"status": "kernel"}
    if result["status"] == "kernel":
        client.lifecycle.setdefault("message", "No confirmed graceful kernel shutdown")
        result["lifecycle"] = client.lifecycle
    if publish:
        publish(kernel="closed", outcome=result["status"], lifecycle=client.lifecycle)
    result.update(nonce=sys.argv[3], notebook=sha256(content.encode()).hexdigest())
    sys.stdout.buffer.write(json.dumps(result, sort_keys=True).encode())
    sys.stdout.buffer.flush()


def active_attempt(directory, root, number, attempt_id):
    directory, root = Path(directory), Path(root)
    plan = read_json(directory / "configuration.json")
    runner = Runner(root, plan, directory.parent, directory.name)
    pin = os.environ.get(run_policy.PIN)
    runner.policy_pin = pin
    runner.open()
    if runner.root == PROJECT_ROOT and not pin:
        raise PermissionError("Missing definitive kernel authorization")
    if pin:
        run_policy.check(runner, number)
    row = runner.state["notebooks"][number]
    attempt = row["attempts"][-1]
    if pin and (attempt.get("policy") != pin or row["state"] != "RUNNING"):
        raise PermissionError("Foreign or inactive policy attempt")
    if row["state"] not in ACTIVE or attempt["id"] != attempt_id:
        raise RuntimeError("The current run has no matching active execution attempt.")
    return runner, attempt


_sessions = {}


def preflight(directory, root, number, attempt_id):
    """First cell in every definitive kernel. Keep leases until closure or process exit."""
    runner, attempt = active_attempt(directory, root, number, attempt_id)
    if runner.plan.get("fresh_execution"):
        from .fresh_resources import offline
        offline()
    if not runner.definitive or os.name != "nt":
        raise ValueError("Definitive preflight requires Windows read guards")
    if number in _sessions:
        raise ValueError("Preflight requires a fresh kernel")
    expected = attempt["prepared"]["settings"]["runtime"]["stage"]
    leases = ExitStack()
    try:
        kernel = expected["kernel"]
        for field in ("sources", "native"):
            for path in kernel.get(field, {}):
                leases.enter_context(lease(Path(path)))
        observed = runtime_identity.authenticate(kernel, runtime_identity.observe(kernel=True))
        _sessions[number] = dict(runtime=observed, attempt=attempt_id, leases=leases)
        runner.leases = leases
        leases.enter_context(read_guard(runner.raw))
        leases.enter_context(read_guard(runner.root / runner.paths[number]))
        with read_guard(runner.artifacts):
            if runner.registry_identity() != attempt["registry_before"]:
                raise ValueError("Registry changed before execution")
            artifacts, raw = runner.registries()
            _, current = runner.prepare(number, runner.graph(artifacts), artifacts, raw, kernel=True)
            if current != attempt["prepared"]:
                raise ValueError("Execution inputs changed before consumption")
        runner.verify_kernel(number, attempt, runner.kernel_settings(number))
        if runner.plan.get("fresh_execution"):
            from .fresh_lifecycle import begin
            begin(runner,number,attempt)
        os.environ["PANCANCER_RUNTIME_APPROVAL"] = runner.plan["runtime_approval_sha256"]
    except BaseException:
        _sessions.pop(number, None)
        leases.close()
        raise


def pin_acquired(directory, root, number, attempt_id, staged, expected):
    runner, _ = active_attempt(directory, root, number, attempt_id)
    active = _sessions.get(number)
    if number != "108" or not active or active["attempt"] != attempt_id:
        raise ValueError("No verified acquisition session")
    runner.leases = active["leases"]
    ((manifest, folder),) = runner.spec(number)["payloads"].items()
    staged = Path(staged)
    if staged.resolve() != staged or not staged.is_relative_to(runner.root):
        raise ValueError("Invalid staged manifest")
    observed = runner.payload_identity(staged, folder, staged=True)
    if any(expected[key] != value for key, value in observed["manifest"].items()):
        raise ValueError("Changed staged manifest")
    if active.setdefault("acquired", {manifest: observed}) != {manifest: observed}:
        raise ValueError("Acquired inventory changed")


def operator_boundary(
    directory,
    root,
    number,
    attempt_id,
    stage,
    session,
    native=None,
    native_directory=None,
):
    """Check an approved native boundary or record its completed evidence."""
    runner, attempt = active_attempt(directory, root, number, attempt_id)
    if runner.definitive:
        active = _sessions.get(number)
        if not active or active["attempt"] != attempt_id:
            raise ValueError("Stage does not own the verified kernel")
        runner.leases = active["leases"]
    if runner.policy_pin and number == "701" and native is None and stage in ("randomization", "publication"):
        run_policy.staged(runner, number, attempt, stage)
        runner.save()
        os.environ[runner_operator.CONTROLS_701[stage]] = "1"
    if runner.policy_pin:
        from .runner_monitor import snapshot
        snapshot(runner.directory / attempt_id / "native-stage.json",
                 dict(stage=stage, at=now(), boundary="enter" if native is None else "evidence"))
    kernel = runner.kernel_settings(number, native, session)
    for preceding in runner_operator.STAGES[number][
        : runner_operator.STAGES[number].index(stage) + 1
    ]:
        runner_operator.require_approval(runner, number, attempt, preceding)
    if number == "701" and stage == "observed" and native_directory is not None:
        runner_operator.verify_stage_kernel(
            runner, number, attempt, stage, session, kernel
        )
        approved = runner_operator.read_receipt(runner, attempt, "calibration")
        paths = {
            (Path(native_directory) / name).relative_to(runner.root).as_posix()
            for name in ("envelope.json", "report.json")
        }
        if approved["native"] != native or set(approved["files"]) != paths:
            raise ValueError(
                "Notebook 701 verified different calibration evidence from the approved run."
            )
    elif native is None:
        runner_operator.verify_stage_kernel(
            runner, number, attempt, stage, session, kernel
        )
    else:
        runner_operator.record(
            runner, number, attempt, stage, session, native, kernel, native_directory
        )


def capture_closure(
    directory,
    root,
    number,
    attempt_id,
    *,
    extra_paths=(),
    kernel_evidence=None,
    session=None,
):
    """Produce evidence in the same kernel as the notebook's native closure."""
    root = Path(root).resolve()
    with _lock_artifact_registry(root / "config/artifact_registry.json"), read_guard(root / "config/artifact_registry.json"):
        runner, attempt = active_attempt(directory, root, number, attempt_id)
        if runner.definitive:
            if _sessions.get(number, {}).get("attempt") != attempt_id:
                raise ValueError("Kernel session does not own this attempt")
            runner.leases = _sessions[number]["leases"]
        target = runner.directory / attempt["closure"]
        kernel = runner.kernel_settings(number, kernel_evidence, session)
        runner.verify_kernel(number, attempt, kernel, closure=True)
        paths = sorted(
            {Path(path).relative_to(runner.root).as_posix() for path in extra_paths}
        )
        runner.verify_native_paths(number, attempt, paths)
        artifacts, raw = runner.registries()
        graph = runner.graph(artifacts)
        outputs = runner.outputs(number, graph, {**attempt, "extra_paths": paths})
        if runner.definitive and number == "108" and (
            _sessions[number].get("acquired") != outputs["payloads"]
        ):
            raise ValueError("Published acquisition differs from pinned inputs")
        runner.validate_preparation(
            number, attempt, artifacts, raw, graph, closure={"kernel": kernel}
        )
        if target.exists():
            captured, _ = runner.verify_closure(number, graph, attempt)
            if captured["kernel"] != kernel or captured["extra_paths"] != paths:
                raise ValueError("The existing closure receipt identifies different kernel evidence.")
            return
        write_json(
            target,
            {
                "attempt": attempt_id,
                "number": number,
                "prepared_sha256": digest(attempt["prepared"]),
                "registry_before": attempt.get("registry_before"),
                "registry_after": runner.registry_identity(),
                "preflight": _sessions.get(number, {}).get("runtime"),
                "at": now(),
                "outputs": outputs,
                "kernel": kernel,
                "extra_paths": paths,
            },
        )
        if runner.definitive:
            _sessions.pop(number)["leases"].close()


def prompt_rebuild(gate, prepared):
    gate_id = gate["id"]
    print(
        f"Reconstruction gate {gate_id} (SHA-256 {gate['signature']}).",
        file=sys.stderr,
    )
    try:
        while True:
            print(
                f"Type {gate_id} to approve, 'evidence' to inspect the basis, "
                "or press Enter to pause.",
                file=sys.stderr,
                flush=True,
            )
            response = input().strip()
            if response != "evidence":
                break
            print(json.dumps(prepared, indent=2), file=sys.stderr)
        if response == gate_id:
            print("Approver name:", file=sys.stderr, flush=True)
            by = input().strip()
            print(
                "Authorization note (cite the evidence reviewed):",
                file=sys.stderr,
                flush=True,
            )
            note = input().strip()
            if by and note:
                return by, note
    except (EOFError, KeyboardInterrupt):
        pass
    print(f"Paused at {gate_id}. No approval was recorded.", file=sys.stderr)
    return None


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "command", choices=("start", "status", "approve", "resume", "inspect-recovery", "recover")
    )
    parser.add_argument("--run", required=True)
    parser.add_argument("--policy-sha256")
    parser.add_argument("--gate")
    parser.add_argument("--by")
    parser.add_argument("--note")
    parser.add_argument("--notebook")
    parser.add_argument("--attempt")
    parser.add_argument("--evidence-sha256")
    parser.add_argument("--json", action="store_true")
    parser.add_argument(
        "--interactive",
        action="store_true",
        help="Offer explicit reconstruction approvals while keeping the runner open.",
    )
    parser.add_argument(
        "--restart-operator",
        action="store_true",
        help="Confirm the current operator kernel has stopped and issue a fresh attempt.",
    )
    args = parser.parse_args(argv)
    recovery_command = args.command in {"inspect-recovery", "recover"}
    if recovery_command and not all((args.notebook, args.attempt)):
        parser.error(f"{args.command} requires --notebook and --attempt")
    if args.command == "recover" and not all((args.by, args.note, args.evidence_sha256)):
        parser.error("recover requires --by, --note and --evidence-sha256")
    if args.restart_operator and args.command != "resume":
        parser.error("--restart-operator is only available with resume")
    if args.interactive and args.command != "resume":
        parser.error("--interactive is only available with resume")
    root = Paths.root
    directory = root / "data/interim/definitive_runs"
    try:
        if Path(sys.prefix).resolve() != (root / ".venv").resolve():
            raise ValueError("Launch the runner with the repository's .venv Python.")
        if recovery_command:
            plan = read_json(root / "config/definitive_execution.json")
            runner = Runner(root, plan, directory, args.run)
            authorization = (
                {"by": args.by, "note": args.note, "digest": args.evidence_sha256}
                if args.command == "recover" else None
            )
            result = runner_recovery.command(
                runner, args.notebook, args.attempt, authorization=authorization
            )
            print(json.dumps(result, indent=2))
            return 0
        directory.mkdir(parents=True, exist_ok=True)
        if args.command == "status" and re.fullmatch(r"[a-z0-9][a-z0-9_-]{0,47}", args.run):
            status = directory / args.run / "status.json"
            if status.is_file():
                print(json.dumps(read_json(status), indent=2))
                return 0
        with _lock_artifact_registry(directory / "runner"):
            if next(directory.glob(f"*/{runner_recovery.JOURNAL}"), None):
                raise ValueError(
                    "Completed-attempt recovery is pending. Repeat its exact authorization."
                )
            plan = read_json(root / "config/definitive_execution.json")
            runner = Runner(
                root,
                plan,
                directory,
                args.run,
                progress=lambda message: print(message, file=sys.stderr, flush=True),
            )
            if runner.definitive and args.command != "status" and not args.policy_sha256:
                raise PermissionError("Missing owner policy pin")
            if args.policy_sha256 and (args.interactive or args.restart_operator or args.command == "approve"):
                raise PermissionError("Manual override is unavailable under a run policy")
            runner.open(start=args.command == "start", policy_pin=args.policy_sha256)
            if args.restart_operator:
                runner.restart_operator()
            if args.command in {"start", "resume"}:
                runner.run(approval_prompt=prompt_rebuild if args.interactive else None)
            elif args.command == "approve":
                if not all((args.gate, args.by, args.note)):
                    parser.error("approve requires --gate, --by and --note")
                runner.approve(args.gate, args.by, args.note)
            elif not runner.policy_pin and not runner.definitive:
                runner.inspect_accepted()
            if args.json:
                print(json.dumps(runner.state, indent=2))
            else:
                for number, row in runner.state["notebooks"].items():
                    attempt = row["attempts"][-1] if row["attempts"] else {}
                    print(f"{number} {row['state']} {attempt.get('validation', '')}")
                    if row.get("nonexecution"):
                        print(f"    {row['nonexecution']['reason']}")
                    if row.get("blocker"):
                        print(f"    {row['blocker']}")
                    if row["state"] == "AWAITING_OPERATOR" and row.get("working_copy"):
                        print(f"    {runner.directory / row['working_copy']}")
            return int(
                any(
                    row["state"] in {"FAILED", "INTERRUPTED", "STALE"}
                    for row in runner.state["notebooks"].values()
                )
            )
    except KeyboardInterrupt:
        print("Runner interrupted.", file=sys.stderr)
        return 130
    except (OSError, ValueError, KeyError, RuntimeError, subprocess.SubprocessError, CellExecutionError) as error:
        message = type(error).__name__ if args.policy_sha256 else str(error)
        print(f"Runner blocked: {message}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
