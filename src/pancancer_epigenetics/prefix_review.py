"""Read-only transition planning. No state import, pin replacement, or retry."""
import re
from copy import deepcopy

from . import autonomous, run_policy
from .current_evidence import identity
from .execution_runner import calculate_sha256, digest, read_json
from .utils.file_checks import read_guard


def closed(runner, n, attempt, row, graph, artifacts, raw):
    run_policy.check(runner, n)
    autonomous.verify_grants(runner, n, attempt, accepted=True)
    root = runner.directory
    receipt = root/attempt["id"]/"completed.json"
    with read_guard(receipt), read_guard(root/attempt["closure"]), read_guard(root/attempt["notebook"]):
        completion = read_json(receipt)
        actual = autonomous.checkpoint(runner, n, attempt)
        # The global approvals ledger grows after each completion.
        if (calculate_sha256(receipt) != attempt["completion_sha256"]
                or completion != dict(actual, approvals=completion["approvals"])):
            raise ValueError("Invalid completion")
        saved = read_json(root/attempt["closure"])
        _, prepared = runner.prepare(n, graph, artifacts, raw)
        outputs = runner.outputs(n, graph, attempt)
        if (prepared != attempt["accepted"] or outputs != row["result"]
                or attempt["result"] != outputs or saved["outputs"] != outputs
                or saved["kernel"] != attempt["kernel"] or saved["number"] != n
                or saved["attempt"] != attempt["id"]
                or saved["prepared_sha256"] != digest(attempt["prepared"])
                or (runner.definitive and saved["preflight"] !=
                    digest(prepared["settings"]["runtime"]["stage"]["kernel"]))):
            raise ValueError("Invalid closure or dependencies")
        return dict(attempt=attempt["id"], completion=attempt["completion_sha256"],
                    preparation=identity(prepared), outputs=identity(outputs))


def inspect(runner, stop, state_pin):
    """Call under original frozen environment on an isolated, quiescent snapshot."""
    root = runner.directory
    with runner.pin(), read_guard(runner.record), read_guard(runner.raw), read_guard(runner.artifacts):
        if calculate_sha256(runner.record) != state_pin or read_json(runner.record) != runner.state:
            raise PermissionError("Unexpected predecessor state")
        original = run_policy.check(runner)
        if (read_json(root/"authorization.json") != original or original["scope"] != run_policy.scope(runner)
                or runner.state["plan"] != digest(runner.plan)):
            raise PermissionError("Invalid predecessor authorization")
        rows = runner.state["notebooks"]
        if list(rows) != runner.order:
            raise ValueError("Invalid order")
        artifacts, raw = runner.registries()
        graph = runner.graph(artifacts)
        cut = runner.order.index(stop)
        prefix = {}
        for i, n in enumerate(runner.order):
            row = rows[n]
            if row["path"] != runner.paths[n]:
                raise ValueError("Path mismatch")
            if i > cut:
                if row["state"] != "PENDING" or row["attempts"]:
                    raise ValueError("Nonsequential history")
                continue
            attempt, = row["attempts"]
            key = attempt["id"]
            expected = "VALIDATED" if i < cut else "FAILED"
            if (not re.fullmatch(rf"r{n}-[0-9a-f]{{32}}", key) or row["state"] != expected
                    or attempt["status"] != expected or attempt["policy"] != runner.policy_pin
                    or attempt["notebook"] != key+"/executed.ipynb"
                    or attempt["closure"] != key+"/closure.json"):
                raise ValueError("Incompatible history")
            if i < cut:
                prefix[n] = closed(runner, n, attempt, row, graph, artifacts, raw)
            else:
                if ("result" in row or (root/key/"closure.json").exists()
                        or (root/key/"completed.json").exists()):
                    raise ValueError("Ambiguous failed attempt")
                failure = dict(attempt=key, evidence={
                    name: calculate_sha256(root/key/name)
                    for name in ("kernel.json", "cells.jsonl", "executed.ipynb")
                    if (root/key/name).exists()})
                if runner.definitive and len(failure["evidence"]) != 3:
                    raise ValueError("Missing incident evidence")
        run_policy.check(runner)
        return dict(run=root.name, predecessor=runner.policy_pin, state=state_pin, prefix=prefix,
                    failed=failure, next=stop, raw=original["scope"]["raw"])


def relocated(expected, src, kernel):
    """Allow precisely one explicit first-party import directory. Preserve every old entry."""
    from pathlib import Path
    from .continuation import isolated
    target = isolated(src)
    if (str(target)!=src or target.name!="src" or expected["environment"]["PYTHONPATH"] is not None
            or src in expected["import_path"]):
        raise ValueError("Unexpected import context")
    result = deepcopy(expected)
    result["environment"]["PYTHONPATH"] = src
    result["import_path"].insert(0 if kernel else 1,src)
    return result


def compare(old, new, deltas, src=None):
    """Allow only explicitly reviewed global envelope changes. No stage/code/input exceptions."""
    actual = deepcopy(new)
    prior = old["settings"]["runtime"]
    runtime = actual["settings"]["runtime"]
    differences = {}
    for key in ("implementation", "method", "approval"):
        if prior.get(key) != runtime.get(key):
            differences[key] = [prior[key], runtime[key]]
            runtime[key] = prior[key]
    if src is not None:
        a,b=prior["stage"],runtime["stage"]
        for role in ("controller","kernel"):
            if relocated(a[role],src,role=="kernel")!=b[role]:
                raise ValueError("Changed runtime beyond isolated source path")
            b[role]=a[role]
        if (a["rng"]["implementation"]!=prior["implementation"]
                or b["rng"]["implementation"]!=new["settings"]["runtime"]["implementation"]):
            raise ValueError("Unbound RNG inventory")
        b["rng"]["implementation"]=a["rng"]["implementation"]
    if actual != old or differences != deltas:
        raise ValueError("Unreviewed change affecting the prefix")


def plan(origin, successor, transition, pin, preparations):
    """Offline two-domain manifest only. Preparations must come from independent verifiers."""
    if (identity(transition) != pin or transition["from"] != identity(origin)
            or transition["to"] != identity(successor)
            or successor["run"] != origin["run"] or successor["scope"]["raw"] != origin["raw"]
            or successor["scope"]["policy_parent"] != origin["predecessor"]
            or successor["scope"]["policy_parent"] == identity(successor)
            or list(preparations) != list(origin["prefix"])
            or successor["order"][:len(preparations)+1]
            != [*preparations, origin["next"]]):
        raise PermissionError("Wrong transition")
    for n, (old, new) in preparations.items():
        if identity(old) != origin["prefix"][n]["preparation"]:
            raise ValueError("Foreign predecessor preparation")
        compare(old, new, transition["changes"],transition.get("relocated_src"))
    return dict(review_only=True, predecessor=origin, successor=identity(successor),
                transition=pin, fresh_kernel=origin["next"], reuse_failed_files=False)

