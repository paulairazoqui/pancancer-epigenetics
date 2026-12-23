"""Outcome-blind calibration of Notebook 701's production execution path."""

import hashlib
import json
import os
import platform
import shutil
import time
from contextlib import contextmanager
from pathlib import Path
from tempfile import mkdtemp
from threading import Event, Thread

import numpy as np
import psutil

from pancancer_epigenetics import phase7_connectivity as execution
from pancancer_epigenetics.phase7_execution import (
    BENCHMARK_RESOURCE_LIMITS,
    canonical_json,
    valid_elapsed_seconds,
)
from pancancer_epigenetics.utils.artifact_registry import _lock_artifact_registry
from pancancer_epigenetics.utils.file_checks import calculate_sha256

CONTRACT_PATH = "docs/contracts/phase7/NOTEBOOK_701_CALIBRATION_AMENDMENT.md"
SOURCE_PATH = "src/pancancer_epigenetics/phase7_calibration.py"
SAMPLE_SECONDS = 0.05
GIB = 1024**3


def make_envelope(root, execution_identity, environment, spec, benchmark_report):
    """Bind one prospectively defined calibration to the verified execution."""
    ids = spec["benchmark"]["batched_replicate_ids"]
    resource_envelope = benchmark_report["resource_envelope"]
    stopping = spec["sequential_monte_carlo"]
    namespace = spec["rng"]["namespaces"]["outcome_blind_benchmark"]
    execution.require(
        namespace == resource_envelope["namespace"] == 3
        and ids == list(range(resource_envelope["null_batch_size"]))
        and 2
        <= len(ids)
        <= stopping["exceedance_target_h"]
        and stopping["final_bmax"] > 0,
        "Cannot calibrate the authoritative batch with fixed active membership",
    )
    return {
        "schema_version": 1,
        "outcome_blind": True,
        "execution_identity": execution_identity,
        "authority": benchmark_report["execution_fingerprint"],
        "upstream_envelope_sha256": benchmark_report["execution_envelope_sha256"],
        "calibration_contract_sha256": calculate_sha256(root / CONTRACT_PATH),
        "calibration_source_sha256": calculate_sha256(root / SOURCE_PATH),
        "environment": {
            **environment,
            "host": platform.node(),
            "cpu": platform.processor() or platform.machine(),
            "logical_cores": psutil.cpu_count(),
            "physical_cores": psutil.cpu_count(logical=False),
            "physical_ram_bytes": psutil.virtual_memory().total,
            "psutil": psutil.__version__,
            "thread_environment": {
                name: os.environ.get(name)
                for name in (
                    "OMP_NUM_THREADS",
                    "OPENBLAS_NUM_THREADS",
                    "MKL_NUM_THREADS",
                    "NUMEXPR_NUM_THREADS",
                )
            },
        },
        "cases": spec["benchmark"]["cases"],
        "resource_envelope": resource_envelope,
        "sample_seconds": SAMPLE_SECONDS,
        "replicate_ids": ids,
        "restart_boundary": len(ids) // 2,
        "restart_case": resource_envelope["batched_case"],
        "h": stopping["exceedance_target_h"],
        "bmax": stopping["final_bmax"],
        # The one-key BY cap is 19. Time the complete namespace-3 batch even
        # then, without changing the scientific cap or using a primary draw.
        "timing_cap": max(len(ids), stopping["final_bmax"]),
        "synthetic_thresholds": [-0.25, 0.0, 0.25],
        "statistic": execution.upstream.ABSOLUTE_SPEC,
    }


def _persist_new(path, content):
    with path.open("xb") as file:
        file.write(content)
        file.flush()
        os.fsync(file.fileno())
    execution.require(path.read_bytes() == content, f"Could not verify {path.name}")


def _resource_limits_bytes(envelope):
    limits = envelope["resource_envelope"]["resource_limits"]
    execution.require(
        limits == BENCHMARK_RESOURCE_LIMITS,
        "Incompatible Notebook 701 calibration resource specification",
    )
    return (
        limits["maximum_ram_gib"] * GIB,
        limits["maximum_temporary_storage_gib"] * GIB,
    )


class CalibrationRun:
    """Measure process-wide resource use and this run's isolated storage."""

    def __init__(self, parent, envelope):
        parent.mkdir(parents=True, exist_ok=True)
        self.directory = Path(mkdtemp(prefix="run-", dir=parent))
        from .fresh_lifecycle import track_calibration
        track_calibration(self.directory)
        self.envelope = envelope
        self.envelope_bytes = canonical_json(envelope) + b"\n"
        _persist_new(self.directory / "envelope.json", self.envelope_bytes)
        self.process = psutil.Process()
        self.records = {}
        self.started = time.perf_counter()
        self.free_bytes = shutil.disk_usage(self.directory).free
        execution.require(
            self.free_bytes >= _resource_limits_bytes(envelope)[1],
            "Insufficient free space for Notebook 701 calibration",
        )

    @contextmanager
    def measure(self, label):
        execution.require(
            label not in self.records
            and (self.directory / "envelope.json").read_bytes() == self.envelope_bytes,
            "Calibration envelope changed or workload repeated",
        )
        started = time.perf_counter()
        io_before = self.process.io_counters()._asdict()
        peak_rss = peak_storage = 0
        stop = Event()
        failure = []
        ram, storage = _resource_limits_bytes(self.envelope)

        def sample():
            nonlocal peak_rss, peak_storage
            peak_rss = max(peak_rss, self.process.memory_info().rss)
            size = 0
            for path in self.directory.iterdir():
                try:
                    size += path.stat().st_size
                except FileNotFoundError:
                    # A verified checkpoint replacement may remove a staging file.
                    continue
            peak_storage = max(peak_storage, size)
            execution.require(
                peak_rss <= ram and peak_storage <= storage,
                f"Calibration resource limits exceeded during {label}",
            )

        def monitor():
            try:
                while not stop.wait(SAMPLE_SECONDS):
                    sample()
            except Exception as error:
                failure.append(error)

        def check_limits():
            if failure:
                raise failure[0]

        sample()
        worker = Thread(target=monitor, daemon=True)
        worker.start()
        try:
            yield check_limits
        finally:
            stop.set()
            worker.join()
        check_limits()
        sample()
        io_after = self.process.io_counters()._asdict()
        self.records[label] = {
            "seconds": time.perf_counter() - started,
            "peak_sampled_rss_bytes": peak_rss,
            "peak_sampled_run_storage_bytes": peak_storage,
            "process_io_deltas": {
                key: count - io_before[key] for key, count in io_after.items()
            },
        }

    def finish(self, cases, restart):
        report = {
            "schema_version": 1,
            "status": "completed",
            "envelope_sha256": hashlib.sha256(self.envelope_bytes).hexdigest(),
            "measurements": self.records,
            "cases": cases,
            "checkpoint_restart": restart,
            "free_space_preflight_bytes": self.free_bytes,
            "total_elapsed_seconds": time.perf_counter() - self.started,
        }
        _persist_new(self.directory / "report.json", canonical_json(report) + b"\n")


def workload_masks(cases, membership, n_programs):
    """Map the authenticated burden-prefix cases onto perturbagen/program arrays."""
    order = sorted(
        range(len(membership)), key=lambda index: (-len(membership[index]), index)
    )
    rows = np.repeat(order, n_programs)
    columns = np.tile(np.arange(n_programs), len(membership))
    for label, case in cases.items():
        count = case["active_hypotheses"]
        mask = np.zeros((len(membership), n_programs), dtype=bool)
        mask[rows[:count], columns[:count]] = True
        selected = mask.any(axis=1)
        execution.require(
            mask.sum() == count
            and selected.sum() == case["active_perturbagens"]
            and sum(len(membership[i]) for i in np.flatnonzero(selected))
            == case["distinct_signatures_scored"],
            f"Calibration membership differs from the authenticated workload: {label}",
        )
        yield label, mask


def calibrate(run, score_batch, membership, n_programs):
    """Measure matched scalar/batch runs and an interrupted production checkpoint."""
    envelope = run.envelope
    # Exercise both signs and ties even for a one-key calibration workload.
    execution.require(
        np.array_equal(
            execution.absolute_hits(
                np.array([-0.25, 0.25, 0.0, 0.0, -0.5]),
                np.array([0.25, -0.25, 0.0, -0.25, 0.25]),
            ),
            [True, True, True, False, True],
        ),
        "Incompatible signed calibration indicators",
    )
    coordinates = envelope["replicate_ids"]
    boundary = len(coordinates)
    interval = envelope["resource_envelope"]["checkpoint_interval_replicates"]
    batch_size = envelope["resource_envelope"]["null_batch_size"]
    cases = {}
    for label, eligible in workload_masks(envelope["cases"], membership, n_programs):
        thresholds = np.resize(envelope["synthetic_thresholds"], eligible.shape)
        checkpoint_id = execution.identity(
            "calibration-checkpoint",
            [hashlib.sha256(run.envelope_bytes).hexdigest(), label],
        )

        def measure_path(mode, size, interrupt=False):
            path = run.directory / f"{label}-{mode}.npz"
            scores_hash, comparison_hash = hashlib.sha256(), hashlib.sha256()
            evaluated = []
            visited = []

            with run.measure(f"{label}/{mode}") as check_limits:

                def counted_scores(ids, active):
                    check_limits()
                    np.testing.assert_array_equal(active, eligible)
                    scores = score_batch(ids, active)
                    for replicate, score in zip(ids, scores, strict=True):
                        visited.append(replicate)
                        values = score[active]
                        evaluated.append(int(np.isfinite(values).sum()))
                        scores_hash.update(np.ascontiguousarray(values).tobytes())
                        comparison_hash.update((execution.absolute_hits(values, thresholds[active])).tobytes())
                    # Replay the inclusive indicators through the production counters.
                    # Unavailable pseudo-scores never hit, even at a zero threshold.
                    return execution.absolute_hits(scores, thresholds).astype(np.float64)

                def execute(stop):
                    return execution.run_primary(
                        counted_scores,
                        np.full(eligible.shape, 0.5),
                        eligible,
                        h=envelope["h"],
                        bmax=envelope["timing_cap"],
                        batch_size=size,
                        interval=interval,
                        path=path,
                        checkpoint_id=checkpoint_id,
                        interrupt_after=stop,
                    )

                with _lock_artifact_registry(path):
                    first_sha256 = None
                    if interrupt:
                        first, partial = execute(envelope["restart_boundary"])
                        execution.require(
                            first == envelope["restart_boundary"]
                            and partial["active"].any(),
                            "Calibration did not reach its planned interruption",
                        )
                        first_sha256 = calculate_sha256(path)
                    end, state = execute(boundary)
                    checkpoint_sha256 = calculate_sha256(path)
                    committed, persisted = execution.read_state(
                        path, checkpoint_id, set(state)
                    )
                    execution.require(
                        end == committed == boundary and visited == coordinates,
                        "Calibration did not exercise the complete planned sequence",
                    )
                    for key in state:
                        np.testing.assert_array_equal(persisted[key], state[key])

            trace = {
                "replicates": visited,
                "scores_sha256": scores_hash.hexdigest(),
                "comparisons_sha256": comparison_hash.hexdigest(),
                "evaluated_hypotheses": evaluated,
                "state_identity": execution.identity(
                    "calibration-state",
                    {
                        key: execution.array_identity(value)
                        for key, value in state.items()
                    },
                ),
            }
            return trace, checkpoint_sha256, first_sha256

        scalar, scalar_checkpoint, _ = measure_path("scalar", 1)
        batched, batched_checkpoint, _ = measure_path("batched", batch_size)
        execution.require(
            scalar == batched, f"Scalar and batched calibration disagree: {label}"
        )
        cases[label] = {
            "scalar": scalar,
            "batched": batched,
            "scalar_checkpoint_sha256": scalar_checkpoint,
            "batched_checkpoint_sha256": batched_checkpoint,
        }
        if label == envelope["restart_case"]:
            resumed, final_sha256, partial_sha256 = measure_path(
                "restart", batch_size, interrupt=True
            )
            execution.require(
                resumed == batched and partial_sha256 != final_sha256,
                "Calibration checkpoint replacement or restart disagrees",
            )
            restart = {
                "case": label,
                "boundary": envelope["restart_boundary"],
                "checkpoint": f"{label}-restart.npz",
                "partial_sha256": partial_sha256,
                "replacement_sha256": final_sha256,
                "sequence": resumed,
            }
    run.finish(cases, restart)


def verify_evidence(directory, envelope):
    """Fail closed on missing, stale, incomplete or out-of-budget evidence."""
    ram, storage = _resource_limits_bytes(envelope)
    message = "Incompatible or incomplete Notebook 701 calibration evidence"
    try:
        envelope_bytes = (directory / "envelope.json").read_bytes()
        report_bytes = (directory / "report.json").read_bytes()
        report = json.loads(report_bytes)
        cases, measurements, restart = (
            report[key] for key in ("cases", "measurements", "checkpoint_restart")
        )
        label = envelope["restart_case"]
        checkpoint = f"{label}-restart.npz"
        execution.require(
            envelope_bytes == canonical_json(envelope) + b"\n"
            and report_bytes == canonical_json(report) + b"\n"
            and report["schema_version"] == 1
            and report["status"] == "completed"
            and report["envelope_sha256"] == hashlib.sha256(envelope_bytes).hexdigest()
            and valid_elapsed_seconds(report["total_elapsed_seconds"])
            and report["free_space_preflight_bytes"] >= storage
            and set(cases) == set(envelope["cases"])
            and set(measurements)
            == {
                "cache",
                "evaluability",
                f"{label}/restart",
                *(f"{case}/{mode}" for case in cases for mode in ("scalar", "batched")),
            }
            and restart["case"] == label
            and restart["boundary"] == envelope["restart_boundary"]
            and restart["checkpoint"] == checkpoint
            and restart["sequence"] == cases[label]["batched"]
            and restart["partial_sha256"] != restart["replacement_sha256"]
            and restart["replacement_sha256"]
            == calculate_sha256(directory / checkpoint),
            message,
        )
        for key, case in cases.items():
            record = case["batched"]
            coordinates = envelope["replicate_ids"]
            execution.require(
                case["scalar"] == record
                and all(
                    case[f"{mode}_checkpoint_sha256"]
                    == calculate_sha256(directory / f"{key}-{mode}.npz")
                    for mode in ("scalar", "batched")
                )
                and record["replicates"] == coordinates
                and len(record["evaluated_hypotheses"]) == len(coordinates)
                and all(
                    type(count) is int
                    and 0 <= count <= envelope["cases"][key]["active_hypotheses"]
                    for count in record["evaluated_hypotheses"]
                )
                and all(
                    len(record[field]) == 64 and int(record[field], 16) >= 0
                    for field in (
                        "scores_sha256",
                        "comparisons_sha256",
                        "state_identity",
                    )
                ),
                message,
            )
        checkpoint_id = execution.identity(
            "calibration-checkpoint", [report["envelope_sha256"], label]
        )
        boundary, state = execution.read_state(
            directory / checkpoint, checkpoint_id, {"g", "L", "active", "stop"}
        )
        execution.require(
            boundary == len(envelope["replicate_ids"])
            and restart["sequence"]["state_identity"]
            == execution.identity(
                "calibration-state",
                {key: execution.array_identity(value) for key, value in state.items()},
            ),
            message,
        )
        for record in measurements.values():
            execution.require(
                valid_elapsed_seconds(record["seconds"])
                and record["seconds"] <= report["total_elapsed_seconds"]
                and 0 < record["peak_sampled_rss_bytes"] <= ram
                and 0 < record["peak_sampled_run_storage_bytes"] <= storage
                and record["process_io_deltas"]
                and all(
                    type(n) is int and n >= 0
                    for n in record["process_io_deltas"].values()
                ),
                message,
            )
    except (OSError, KeyError, TypeError, ValueError) as error:
        raise ValueError(message) from error
    return {
        "run": directory.name,
        "envelope_sha256": report["envelope_sha256"],
        "report_sha256": hashlib.sha256(report_bytes).hexdigest(),
        "measurements": measurements,
        "total_elapsed_seconds": report["total_elapsed_seconds"],
    }
