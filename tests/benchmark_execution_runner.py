"""Compare separate approvals and resumes with interactive resume on synthetic data."""

import argparse
import importlib.util
import json
import statistics
import subprocess
import sys
import tempfile
from pathlib import Path
from time import perf_counter


def worker(baseline, root, action, gate=None):
    if baseline != "-":
        name = "pancancer_epigenetics.execution_runner"
        spec = importlib.util.spec_from_file_location(name, baseline)
        module = importlib.util.module_from_spec(spec)
        sys.modules[name] = module
        spec.loader.exec_module(module)

    from test_execution_runner import execute_cells, project, write_notebook

    from pancancer_epigenetics import execution_runner as execution

    execution.NotebookClient.execute = lambda client, **_: execute_cells(client.nb)
    counts = dict(hashes=0, bytes=0, sha_seconds=0.0, saves=0, parses=0, inspect_seconds=0.0)

    def observe(obj, name, key, *, timed=False, file_hash=False):
        operation = getattr(obj, name)

        def measured(*args, **kwargs):
            if file_hash:
                counts["hashes"] += 1
                counts["bytes"] += args[0].stat().st_size
            started = perf_counter()
            try:
                return operation(*args, **kwargs)
            finally:
                counts[key] += perf_counter() - started if timed else 1

        setattr(obj, name, measured)

    observe(execution, "calculate_sha256", "sha_seconds", timed=True, file_hash=True)
    observe(execution, "read_notebook", "parses")
    observe(execution.Runner, "save", "saves")
    observe(execution.Runner, "inspect_accepted", "inspect_seconds", timed=True)

    configuration = root / "config/definitive_execution.json"
    if action == "setup":
        root, plan = project.__wrapped__(root)
        with (root / "work/shared.bin").open("wb") as stream:
            for _ in range(8):
                stream.write(b"x" * (1024 * 1024))
        for number in range(103, 117):
            write_notebook(root / f"notebooks/phase1_synthetic/{number}_fixture.ipynb", "assert True")
            plan["sequence"].append(number)
        for number in plan["sequence"]:
            spec = plan["notebooks"].setdefault(str(number), {})
            spec["inputs"] = ["work/shared.bin"]
            if number >= 114:
                spec.update(gates=["rebuild"], depends=[number - 1])
        execution.write_json(configuration, plan)
    else:
        plan = execution.read_json(configuration)

    runner = execution.Runner(root, plan, root / "runs", "synthetic")
    runner.open(start=action == "setup")
    if action == "approve":
        runner.approve(gate, "owner", "Reviewed synthetic fixture")
    elif action == "interactive":
        runner.run(approval_prompt=lambda *_: ("owner", "Reviewed synthetic fixture"))
    else:
        runner.run()
    if action == "setup":
        assert runner.state["notebooks"]["114"]["state"] == "AWAITING_REVIEW"
    if action == "interactive" or (action == "resume" and "116:rebuild" in runner.state["approvals"]):
        assert all(row["state"] == "VALIDATED" for row in runner.state["notebooks"].values())
    print(json.dumps(counts))


def command(baseline, root, action, *args):
    return json.loads(
        subprocess.check_output(
            [sys.executable, __file__, "_worker", str(baseline), str(root), action, *args],
            text=True,
        )
    )


def benchmark(ref, trials):
    with tempfile.TemporaryDirectory() as scratch:
        baseline = Path(scratch) / "baseline_runner.py"
        baseline.write_bytes(
            subprocess.check_output(
                ["git", "show", f"{ref}:src/pancancer_epigenetics/execution_runner.py"]
            )
        )
        for mode in ("separate", "interactive"):
            measurements = []
            for _ in range(trials):
                with tempfile.TemporaryDirectory(dir=scratch) as root:
                    command(baseline, root, "setup")
                    started = perf_counter()
                    if mode == "separate":
                        commands = []
                        for number in range(114, 117):
                            commands.append(command(baseline, root, "approve", f"{number}:rebuild"))
                            commands.append(command(baseline, root, "resume"))
                    else:
                        commands = [command("-", root, "interactive")]
                    result = {"wall": perf_counter() - started}
                    result.update({key: sum(part[key] for part in commands) for key in commands[0]})
                    measurements.append(result)
                    print(json.dumps({"mode": mode, **result}), flush=True)
            medians = {key: statistics.median(row[key] for row in measurements) for key in result}
            print(json.dumps({"mode": mode, "medians": medians}), flush=True)


if __name__ == "__main__":
    if sys.argv[1:2] == ["_worker"]:
        baseline, root, action, *args = sys.argv[2:]
        worker(baseline, Path(root), action, *args)
    else:
        parser = argparse.ArgumentParser(description=__doc__)
        parser.add_argument("--baseline-ref", required=True, help="Git revision before interactive mode")
        parser.add_argument("--trials", type=int, default=3)
        options = parser.parse_args()
        if options.trials < 1:
            parser.error("--trials must be positive")
        benchmark(options.baseline_ref, options.trials)
