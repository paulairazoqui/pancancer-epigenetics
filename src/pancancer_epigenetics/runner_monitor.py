"""Local telemetry. No cell source, output, environment or exception payloads."""
import json
import os
from threading import Event, Thread, RLock
from time import time, monotonic, sleep

from .run_policy import PIN, read_policy


def snapshot(path, data):
    from .execution_runner import write_json
    for retry in range(3):
        try:
            write_json(path, data)
            return
        except PermissionError as exc:
            if getattr(exc, "winerror", None) not in (5, 32, 33) or retry == 2:
                raise
            sleep(0.05)


def instrument(client, path):
    pin = os.environ[PIN]
    directory = path.parents[1]
    cells = [i for i, cell in enumerate(client.nb.cells)
             if cell.cell_type == "code" and cell.source.strip()]
    target = path.parent / "kernel.json"
    current = dict(copy=path.name, total=len(cells), kernel="starting", response="unknown")

    stop = Event()
    lock = RLock()

    def publish(**fields):
        with lock:
            current.update(fields, observed=time())
            snapshot(target, current)

    def sample():
        while not stop.wait(5):
            manager = client.km
            process = getattr(getattr(manager, "provisioner", None), "process", None)
            channel = getattr(client.kc, "hb_channel", None)
            if process is not None:
                publish(process_alive=process.poll() is None,
                        heartbeat="responsive" if channel and channel.is_beating() else "unconfirmed")

    def finish(**fields):
        stop.set()
        worker.join()
        publish(process_alive=False, heartbeat="stopped", **fields)

    def start(cell, cell_index, **kwargs):
        read_policy(directory, pin)
        publish(kernel="executing", index=cells.index(cell_index) + 1,
                cell_id=cell.get("id"), started=time(), response="awaiting reply")

    anchored = None

    def end(cell, cell_index, execute_reply, **kwargs):
        nonlocal anchored
        if anchored is not None:
            from .execution_runner import read_json
            if read_json(path.parent/"supervisor.json") != anchored:
                raise ValueError("Supervisor evidence changed")
        publish(kernel="reply", response=execute_reply["content"]["status"],
                seconds=time() - current["started"])
        if cell.source.endswith("# seal-205-v2") and execute_reply["content"]["status"] == "ok":
            from .method205 import supervisor
            anchored = supervisor(directory, path.parent.name, pin)
        with (path.parent / "cells.jsonl").open("a", encoding="utf8") as stream:
            print(json.dumps(current), file=stream)

    publish()
    client.on_cell_execute = start
    client.on_cell_executed = end
    worker = Thread(target=sample, daemon=True)
    worker.start()
    return finish


class Monitor:
    def __init__(self, runner, interval=10):
        self.runner = runner
        self.interval = interval
        self.stop = Event()
        self.lock = RLock()
        self.current = {}
        self.error = None
        self.worker = Thread(target=self.pulse, daemon=True)
        self.begin = monotonic()

    def pulse(self):
        while not self.stop.wait(self.interval):
            try:
                with self.lock:
                    self.emit()
            except Exception as error:
                self.error = error
                return

    def emit(self):
        from .execution_runner import read_json, now
        from datetime import datetime
        r = self.runner
        rows = r.state["notebooks"]
        n = self.current.get("notebook")
        row = rows.get(n, {})
        info = dict(self.current, run=r.directory.name, controller_heartbeat=now(),
                    elapsed_run=time() - datetime.fromisoformat(r.state["created"]).timestamp(),
                    elapsed_stage=monotonic() - self.begin,
                    validated=[k for k, v in rows.items() if v["state"] == "VALIDATED"],
                    pending=[k for k, v in rows.items() if v["state"] == "PENDING"],
                    skipped={k: v["nonexecution"] for k, v in rows.items() if v.get("nonexecution")},
                    recovery=r.state.get("recovery_events", []), validation=row.get("state"),
                    publication="verified" if row.get("state") == "VALIDATED" else "unconfirmed")
        if r.plan.get("fresh_execution"):
            from .fresh_resources import telemetry
            info.update(telemetry(r,n))
        if row.get("attempts"):
            attempt = row["attempts"][-1]
            info.update(attempt=attempt["id"], elapsed_notebook=attempt.get(
                "duration_seconds", time() - attempt["started_unix"]))
            path = r.directory / attempt["id"] / "kernel.json"
            if path.exists():
                data = read_json(path)
                if data["kernel"] == "executing":
                    data["elapsed_since_cell_start"] = time() - data["started"]
                info["last_kernel_observation"] = data
                native = path.parent / "native-stage.json"
                if native.exists():
                    info["last_native_stage"] = read_json(native)
        if row.get("blocker"):
            info["reason"] = row["blocker"]
        if info["state"] in ("failed", "interrupted"):
            info["stopped_at"] = self.last_stage
        snapshot(r.directory / "status.json", info)
        r.report(json.dumps(info, ensure_ascii=True))

    def stage(self, stage, **details):
        with self.lock:
            if self.error:
                raise RuntimeError("Heartbeat failed") from self.error
            if self.current:
                with (self.runner.directory / "stages.jsonl").open("a", encoding="utf8") as f:
                    print(json.dumps(dict(self.current, seconds=monotonic()-self.begin)), file=f)
            self.begin = monotonic()
            self.current.update(stage=stage, **details)
            self.emit()

    def __enter__(self):
        status = self.runner.directory / "status.json"
        if status.exists():
            with (status.parent / "sessions.jsonl").open("a", encoding="utf8") as stream:
                print(json.dumps(json.loads(status.read_bytes())), file=stream)
        self.stage("authenticate", state="running")
        self.worker.start()
        return self

    def __exit__(self, kind, error, tb):
        self.stop.set()
        self.worker.join()
        state = "interrupted" if kind in (KeyboardInterrupt, InterruptedError) else "failed" if kind else "complete"
        self.last_stage = self.current["stage"]
        self.stage(state, state=state, failure=type(error).__name__ if kind else None)
