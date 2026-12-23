"""Sequential execution under a single externally pinned owner policy."""
import os
import re
from time import sleep
from pathlib import Path

import nbformat

from . import run_policy as policy, runner_operator, runner_outcomes
from .runner_monitor import Monitor
from .utils.file_checks import calculate_sha256


def event(r, number, action, **details):
    from .execution_runner import now
    r.state.setdefault("recovery_events", []).append(
        dict(at=now(), notebook=number, action=action, **details))
    r.save()
    r.monitor.stage(action)


def prepare(r, n):
    """Only retry Windows sharing/lock conflicts during read-only preparation."""
    for retry in range(3):
        policy.check(r, n)
        try:
            return r.prepare_next(n)
        except OSError as exc:
            if getattr(exc, "winerror", None) not in (32, 33) or retry == 2:
                raise
            event(r, n, "retry preparation", retry=retry+1, winerror=exc.winerror)
            sleep(0.25 * (retry + 1))


def archive(r, n, attempt):
    from .execution_runner import write_json
    prior = {}
    folder = r.directory / attempt["id"]
    for rel in r.spec(n).get("fresh", []):
        source = r.root / rel
        if not os.path.lexists(source):
            continue
        prior[rel] = r.fingerprint(rel)
    if prior:
        write_json(folder / "prior.json", prior)
        for rel, identity in prior.items():
            policy.check(r, n)
            target = folder / "prior" / rel
            target.parent.mkdir(parents=True, exist_ok=True)
            (r.root / rel).rename(target)
            if calculate_sha256(target) != identity["sha256"]:
                raise ValueError("Prior checkpoint changed during archival")


def checkpoint(r, n, attempt):
    from .execution_runner import digest
    return dict(run=r.directory.name, policy=r.policy_pin, notebook=n, attempt=attempt["id"],
                preparation=digest(attempt["prepared"]), approvals=digest(r.state["approvals"]),
                executed=calculate_sha256(r.directory / attempt["notebook"]),
                closure=calculate_sha256(r.directory / attempt["closure"]))


def verify_grants(r, n, attempt, accepted=False):
    from .execution_runner import digest
    if n in runner_operator.STAGES:
        for stage in runner_operator.STAGES[n]:
            policy.staged(r, n, attempt, stage, verify=True)
    else:
        for stage in r.spec(n).get("gates", ()):
            policy.grant(r, n, stage, digest(attempt["prepared"]), verify=True)
    if accepted and int(n) in r.plan["reviews"]:
        policy.grant(r, n, "review", digest([attempt["id"], attempt["result"]]), verify=True)


def run_one(r, n, row):
    from . import execution_runner as e
    if row["state"] == "RUNNING":
        attempt = row["attempts"][-1]
        receipt = r.directory / attempt["id"] / "completed.json"
        if not receipt.is_file():
            r.finish_attempt(attempt, "INTERRUPTED", "No verified clean manager exit")
            row.update(state="INTERRUPTED", blocker="Unconfirmed kernel outcome. Reconciliation required.")
            event(r, n, "interrupted")
            raise InterruptedError(row["blocker"])
        if ((attempt.get("recovery_started") and not getattr(r,"fresh_controller",False)) or attempt.get("policy") != r.policy_pin
                or attempt.get("completion_sha256") != calculate_sha256(receipt)
                or e.read_json(receipt) != checkpoint(r, n, attempt)):
            raise ValueError("Invalid or exhausted completion checkpoint")
        attempt["recovery_started"] = True
        event(r, n, "recover verified kernel completion")
        r.recovery(n)
    else:
        if row["state"] != "PENDING" or row["attempts"]:
            raise ValueError(f"Blocked attempt {n} {row['state']}")
        if runner_outcomes.dispatch(r, n, row):
            r.monitor.stage("authenticated nonexecution")
            return
        doc, prepared = prepare(r, n)
        if n not in runner_operator.STAGES:
            for gate in r.spec(n).get("gates", ()):
                policy.grant(r, n, gate, e.digest(prepared))
        attempt = r.start_attempt(n, row, prepared)
        attempt["policy"] = r.policy_pin
        row.update(state="RUNNING", blocker=None)
        r.save()
        archive(r, n, attempt)
        copy = r.notebook_for_attempt(n, doc, attempt)
        env = dict(os.environ, **r.spec(n).get("authorize", {}))
        env[policy.PIN] = r.policy_pin
        for name in runner_operator.controls(n):
            env.pop(name, None)
        if n in runner_operator.STAGES:
            r.monitor.stage(runner_operator.STAGES[n][0])
            policy.first_stage(r, n, attempt, copy, env, e.supervised_execution)
        path = r.directory / attempt["notebook"]
        e.atomic_write(path, nbformat.writes(copy) + "\n")
        policy.check(r, n)
        r.monitor.stage({"701": "observed", "800": "analyze"}.get(n, "execute"))
        e.supervised_execution(path, r.root, env)
        saved = e.read_json(r.record)
        if n == "701":
            for stage in ("randomization", "publication"):
                key = f"701:{stage}"
                r.state["approvals"][key] = saved["approvals"][key]
        if saved != r.state:
            raise ValueError("Controller state changed during execution")
        verify_grants(r, n, attempt)
        receipt = path.parent / "completed.json"
        e.write_json(receipt, checkpoint(r, n, attempt))
        attempt["completion_sha256"] = calculate_sha256(receipt)
        r.save()
    policy.check(r, n)
    verify_grants(r, n, attempt)
    r.monitor.stage("validate publication")
    r.accept(n, row, e.read_notebook(r.root / r.paths[n]), attempt)
    r.monitor.stage("validated")


def run(r):
    from .execution_runner import read_json
    inherited = getattr(r, "inherited", ())
    if ("continuation" in r.state or "predecessor" in policy.check(r)) and (
            not inherited or not getattr(r,"writing",False)):
        raise PermissionError("Linked controller required")
    with Monitor(r) as r.monitor:
        while True:
            _scenario(r,inherited,read_json)
            if not getattr(r,"next_scenario",None) or not r.next_scenario():
                return
            inherited = r.inherited


def _scenario(r,inherited,read_json):
    from .current_evidence import identity
    policy.check(r)
    if list(r.state["notebooks"]) != r.order or r.inspect_accepted():
        raise ValueError("Invalidated run evidence")
    gap = False
    for n in r.order:
        row = r.state["notebooks"][n]
        if n in inherited:
            if row["state"]!="VALIDATED" or row["path"]!=r.paths[n]:
                raise ValueError("Invalid shared history")
            continue
        kept = (getattr(r,"fresh_controller",False) and r.state.get("correction")
                and r.state.get("preserved",{}).get(n)==identity(row))
        if row["path"] != r.paths[n] or (gap and not kept and (row["state"] != "PENDING" or row["attempts"])):
            raise ValueError("Run history is not a sequential prefix")
        if row["state"] in ("RUNNING", "VALIDATED"):
            if len(row["attempts"]) != 1:
                raise ValueError("Unexpected number of attempts")
            attempt = row["attempts"][0]
            if (not re.fullmatch(rf"r{n}-[0-9a-f]{{32}}", attempt["id"])
                    or attempt["notebook"] != attempt["id"] + "/executed.ipynb"
                    or attempt["closure"] != attempt["id"] + "/closure.json"):
                raise ValueError("Unexpected execution evidence location")
        if row["state"] == "VALIDATED" and (
                len(row["attempts"]) != 1 or not row.get("result")
                or row["attempts"][0]["result"] != row["result"]):
            raise ValueError("Missing current-run validation")
        gap = gap or row["state"] not in ("VALIDATED", "NOT_APPLICABLE")
    for position, n in enumerate(r.order, 1):
        row = r.state["notebooks"][n]
        policy.check(r, n)
        if getattr(r,"boundary",None):
            r.boundary(n)
        if n in inherited:
            r.authority()
            r.verify_inheritance()
            continue
        if row["state"] == "VALIDATED":
            attempt = row["attempts"][-1]
            if attempt.get("status") != "VALIDATED" or attempt.get("policy") != r.policy_pin:
                raise ValueError("Foreign accepted attempt")
            receipt = r.directory / attempt["id"] / "completed.json"
            completion = read_json(receipt)
            if (attempt.get("completion_sha256") != calculate_sha256(receipt)
                    or completion["attempt"] != attempt["id"]
                    or completion["run"] != r.directory.name
                    or completion["policy"] != r.policy_pin
                    or completion["notebook"] != n
                    or completion["closure"] != calculate_sha256(r.directory / attempt["closure"])
                    or completion["executed"] != calculate_sha256(r.directory / attempt["notebook"])):
                raise ValueError("Accepted kernel evidence changed")
            verify_grants(r, n, attempt, accepted=True)
            continue
        if row["state"] == "NOT_APPLICABLE":
            continue
        r.monitor.stage("prepare", notebook=n, position=position, total=len(r.order),
                        title=Path(r.paths[n]).stem[4:].replace("_", " "))
        if row["state"] not in ("PENDING", "RUNNING"):
            raise ValueError(f"Blocked notebook {n} {row['state']}")
        try:
            run_one(r, n, row)
            if getattr(r,"retire",None):
                r.retire(n)
        except Exception as exc:
            if row["state"] not in ("INTERRUPTED", "VALIDATED"):
                reason = f"{n} {r.monitor.current['stage']} {type(exc).__name__}"
                if hasattr(exc, "ename"):
                    reason += f" {exc.ename} (see local executed notebook)"
                elif type(exc) in (ValueError, PermissionError, RuntimeError):
                    reason += " " + (str(exc).splitlines() or [""])[-1][:250]
                row.update(state="FAILED", blocker=reason)
                if row["attempts"]:
                    r.finish_attempt(row["attempts"][-1], "FAILED", reason)
                r.save()
            raise
    policy.check(r)
    r.write_execution_report()
