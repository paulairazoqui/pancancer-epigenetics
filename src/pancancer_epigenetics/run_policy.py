"""Owner-pinned run scope and deterministic grants. No authority is minted here."""
import json
import os
import re
import subprocess
import sys
from datetime import datetime, timezone
from hashlib import sha256

from pancancer_epigenetics import runner_operator
from pancancer_epigenetics.utils.file_checks import read_guard

PIN = "PANCANCER_RUN_POLICY_SHA256"


def read_policy(directory, pin):
    target = directory.with_suffix(".policy.json")
    if not pin or not re.fullmatch("[a-f0-9]{64}", pin):
        raise PermissionError("Missing owner policy pin")
    with read_guard(target) as stream:
        data = stream.read()
    try:
        directory.with_suffix(".revoked").lstat()
    except FileNotFoundError:
        pass
    else:
        raise PermissionError("Revoked run policy")
    if sha256(data).hexdigest() != pin:
        raise PermissionError("Revoked or incompatible run policy")
    policy = json.loads(data)
    now = datetime.now(timezone.utc)
    if (policy["run"] != directory.name or policy["schema"] != 1
            or not policy["owner"].strip()
            or not datetime.fromisoformat(policy["issued"]) <= now < datetime.fromisoformat(policy["expires"])):
        raise PermissionError("Expired, premature or foreign run policy")
    if "predecessor" in policy:
        from pathlib import Path
        origin = Path(policy["predecessor_directory"])
        if (origin.name!=directory.name or origin.resolve()==directory.resolve()
                or not origin.is_absolute() or origin.resolve()!=origin):
            raise PermissionError("Invalid authority parent")
        with read_guard(origin.with_suffix(".policy.json")) as stream:
            predecessor = json.load(stream)
        if "predecessor" in predecessor or read_policy(origin, policy["predecessor"])!=predecessor:
            raise PermissionError("Mixed predecessor scope")
        if "authority_source" in policy:
            # The original is consulted only as a read-only revocation oracle.
            live = Path(policy["authority_source"])
            if (not live.is_absolute() or live.resolve(strict=True)!=live
                    or live.name!=directory.name or live==origin
                    or read_policy(live, policy["predecessor"])!=predecessor):
                raise PermissionError("Original authority unavailable")
        if "primary_authority" in policy:
            primary = policy["primary_authority"]
            source = Path(primary["directory"])
            if source==directory or source.resolve()!=source or source.name!=directory.name:
                raise PermissionError("Invalid primary authority")
            if read_policy(source,primary["pin"]).get("predecessor")!=policy["predecessor"]:
                raise PermissionError("Wrong primary predecessor")
        if directory.with_suffix(".transition.revoked").exists():
            raise PermissionError("Revoked transition")
    return policy


def raw_scope(runner):
    if runner.plan.get("fresh_execution"):
        from .fresh_resources import raw_scope as fresh_scope
        return fresh_scope(runner)
    return runner.fingerprint("config/raw_data_registry.json")


def scope(runner):
    from .execution_runner import digest, read_notebook
    plan = runner.plan
    actions = {}
    sources = {}
    for n in runner.order:
        spec = runner.spec(n)
        gates = list(runner_operator.STAGES.get(n, spec.get("gates", [])))
        if int(n) in plan["reviews"]:
            gates.append("review")
        actions[n] = ["execute", "publish", *gates]
        if plan.get("outcome_routes", {}).get(n):
            actions[n].append("verify-nonexecution")
        if spec.get("fresh"):
            actions[n].append("archive-prior")
        doc = read_notebook(runner.root / runner.paths[n])
        sources[n] = digest([runner.paths[n], [c.source for c in doc.cells if c.cell_type == "code"]])
    fixed = {name: runner.fingerprint(name) for name in runner.spec("401").get("inputs", [])}
    return dict(**({"workspace": str(runner.root)} if "current_methods" in plan else {}),
                plan=digest(plan), runtime=plan.get("runtime_approval_sha256"), fixed401=fixed,
                sources=sources, actions=actions, retries=2,
                raw=raw_scope(runner))


def effective(runner,policy):
    scope=policy["scope"]
    if runner.plan.get("fresh_execution"):
        from .fresh_revision import load
        revision=load(runner.root,runner.plan)
        if revision:scope=dict(scope,sources=revision["sources"])
    return scope


def bind(runner, pin):
    from .execution_runner import read_json
    policy = read_policy(runner.directory, pin)
    current = "current_methods" in runner.plan or "current_methods" in policy
    if current:
        from .method205 import authorize
        authorize(policy,runner.plan)
    elif runner.definitive and ("205" in runner.order or "401" in runner.order):
        raise PermissionError("New definitive authorization requires ratified current-run rules")
    if (effective(runner,policy) != scope(runner)
            or read_json(runner.root / "config/definitive_execution.json") != runner.plan
            or (runner.definitive and not policy["scope"]["runtime"])):
        raise PermissionError("Unapproved execution scope or pending freeze")
    if runner.definitive:
        with read_guard(runner.root / "config/runtime_approval.json") as stream:
            content = stream.read()
        if sha256(content).hexdigest() != policy["scope"]["runtime"]:
            raise PermissionError("Runtime approval mismatch")
        runtime = json.loads(content)
        if not runtime["implementation_sha256"] or not runtime["method_sha256"]:
            raise PermissionError("Incomplete implementation or contract approval")
        for number in runner.order:
            stage = runtime["stages"][number]
            if (not all(stage[item] for item in ("controller", "kernel", "rng"))
                    or not isinstance(stage["annotations"], dict)
                    or (number in ("205", "451") and not stage["annotations"] and not (
                        runner.plan.get("fresh_execution") and stage.get("generate")==
                        ("205-hg19" if number=="205" else "451") and runtime["stages"][stage["generate"]]["r"]))
                    or (number in ("205", "451", "800") and not stage["r"])):
                raise PermissionError(f"Incomplete runtime approval for {number}")
    if not current and "205" in runner.order:
        decision = policy["decision205"]
        from .phase2_programs import RETAINED, EXCLUDED
        entries = decision["dispositions"]
        if (decision["schema_version"] != 1 or not entries
                or decision["approved_by"] != policy["owner"]
                or not re.fullmatch("[a-f0-9]{64}", decision["evidence_sha256"])
                or not any(entry["status"] == RETAINED for entry in entries.values())
                or any(not re.fullmatch("[a-f0-9]{64}", pair)
                       or entry["status"] not in (RETAINED, EXCLUDED)
                       or not entry["reason"].strip() for pair, entry in entries.items())):
            raise PermissionError("Incomplete 205 decision")
    if not current and "401" in runner.order and not policy["classification401"].strip():
        raise PermissionError("Missing applicability authorization")
    runner.policy_pin = pin
    return policy


def check(runner, number=None):
    from .execution_runner import read_json, digest, read_notebook
    pin = runner.policy_pin
    policy = read_policy(runner.directory, pin)
    if (runner.state.get("policy") != pin or runner.state["run_id"] != runner.directory.name
            or policy["scope"]["plan"] != digest(runner.plan)
            or raw_scope(runner) != policy["scope"]["raw"]
            or read_json(runner.directory / "configuration.json") != runner.plan
            or read_json(runner.root / "config/definitive_execution.json") != runner.plan):
        raise PermissionError("Run authorization or configuration changed")
    if "current_methods" in runner.plan or "current_methods" in policy:
        from .method205 import authorize
        authorize(policy,runner.plan)
        if policy["scope"]["workspace"] != str(runner.root):
            raise PermissionError("Changed analysis workspace")
    if number == "401" and any(runner.fingerprint(path) != identity
                               for path, identity in policy["scope"]["fixed401"].items()):
        raise PermissionError("Classification inputs changed")
    if number:
        path = runner.paths[number]
        doc = read_notebook(runner.root / path)
        if digest([path, [c.source for c in doc.cells if c.cell_type == "code"]]) != effective(runner,policy)["sources"][number]:
            raise PermissionError(f"Unapproved source for {number}")
    return policy


def grant(runner, number, stage, signature, evidence=None, *, verify=False):
    from .execution_runner import now
    policy = check(runner, number)
    key = f"{number}:{stage}"
    if stage not in policy["scope"]["actions"][number]:
        raise PermissionError(f"Unauthorized gate {key}")
    record = dict(signature=signature, policy=runner.policy_pin, by="run-policy",
                  note=policy["classification401"] if stage == "classification-applicability"
                  else f"Mechanical verification under {runner.policy_pin}")
    if evidence is not None:
        record["evidence"] = evidence
    records = runner.state["approvals"]
    if key in records or verify:
        old = records.get(key, {})
        if not old.get("at") or old != dict(record, at=old["at"]):
            raise PermissionError(f"Missing or stale grant {key}")
    else:
        records[key] = dict(record, at=now())


def staged(runner, number, attempt, stage, *, verify=False):
    from .execution_runner import digest
    stages = runner_operator.STAGES[number]
    for previous in stages[:stages.index(stage)]:
        runner_operator.require_approval(runner, number, attempt, previous)
    evidence = runner_operator.basis(runner, number, attempt, stage)
    grant(runner, number, stage, digest([attempt["id"], stage, evidence]), evidence, verify=verify)


def decision205(directory, root, number, attempt_id, packet, namespace=None):
    from .execution_runner import active_attempt, write_json
    runner, attempt = active_attempt(directory, root, number, attempt_id)
    from . import current_evidence as evidence
    if number != "205":
        raise PermissionError("Wrong scientific boundary")
    policy = check(runner, number)
    identity = evidence.validate(packet)
    folder = runner.directory / attempt_id / "matched205"
    binding = evidence.context(runner, attempt)
    pin = evidence.seal(folder, binding, packet)
    pins = {"matched205": pin}
    if runner.definitive:
        pins["observations205"] = evidence.seal(
            folder.parent / "observations205", dict(binding, packet=pin),
            evidence.observations(namespace))
    # A legacy receipt authorizes exactly one historical packet. Never reinterpret it.
    decision = policy["decision205"]
    if (decision["evidence_sha256"] != identity
            or set(decision["dispositions"]) != {row["pair_sha256"] for row in packet["candidates"]}):
        raise PermissionError("Current 205 evidence requires a new owner disposition")
    path = runner.directory / attempt["id"] / "decision205.json"
    if path.exists():
        raise PermissionError("Existing 205 decision receipt")
    write_json(path, decision)
    os.environ["PANCANCER_205_SEX_DECISION"] = str(path)
    return pins


def first_stage(runner, number, attempt, copy, env, execute):
    """End the first kernel at the native receipt, before the next operation."""
    import nbformat
    from copy import deepcopy
    from .execution_runner import atomic_write
    first, second, *_ = runner_operator.STAGES[number]
    staged(runner, number, attempt, first)
    runner.save()
    partial = deepcopy(copy)
    partial.cells = partial.cells[:(30 if number == "701" else 11) + int(runner.definitive)]
    if number == "701":
        source = partial.cells[-1].source
        anchor = "\nexecution.require(\n    RUN_OBSERVED_CONNECTIVITY is True"
        if source.count(anchor) != 1:
            raise ValueError("Missing observed scoring boundary")
        partial.cells[-1].source = source.split(anchor)[0]
        env[runner_operator.CONTROLS_701[first]] = "1"
    else:
        env.update(NOTEBOOK800_STAGE=first, NOTEBOOK800_EXECUTION_ID=attempt["id"])
    path = runner.directory / attempt["id"] / f"{first}.ipynb"
    atomic_write(path, nbformat.writes(partial) + "\n")
    execute(path, runner.root, env)
    from .execution_runner import read_notebook
    executed = read_notebook(path)
    if (len(partial.cells) != len(executed.cells)
            or any(a.cell_type != b.cell_type or a.source != b.source
                   for a, b in zip(partial.cells, executed.cells))
            or any(c.execution_count is None or any(o.output_type == "error" for o in c.outputs)
                   for c in executed.cells if c.cell_type == "code" and c.source.strip())):
        raise ValueError("Incomplete or changed preparation kernel")
    staged(runner, number, attempt, second)
    runner.save()
    native = runner_operator.read_receipt(runner, attempt, first)["native"]
    if number == "701":
        del env[runner_operator.CONTROLS_701[first]]
        env[runner_operator.CONTROLS_701[second]] = "1"
        env[runner_operator.CALIBRATION_ID] = native["run"]
    else:
        env.update(NOTEBOOK800_STAGE=second, NOTEBOOK800_PREPARED_SHA256=native["preparation_sha256"])
        if runner.definitive:
            env["PANCANCER_RUNTIME_APPROVAL"] = runner.plan["runtime_approval_sha256"]
        runner.monitor.stage("normalize")
        subprocess.run([sys.executable, "-m", "pancancer_epigenetics.r_launcher"],
                       cwd=runner.root, env=env, check=True)
        staged(runner, number, attempt, "analyze")
        runner.save()
        env["NOTEBOOK800_STAGE"] = "analyze"
