"""Branch evidence is separate from notebook acceptance and numerical output."""

from contextlib import nullcontext

from pancancer_epigenetics.utils.artifact_registry import _lock_artifact_registry
from pancancer_epigenetics.utils.file_checks import read_guard


def family_status(eligible, tested, significant):
    if (
        any(type(x) is not int for x in (eligible, tested, significant))
        or not 0 <= significant <= tested == eligible
    ):
        raise ValueError("Missing or incomplete family evaluation")
    if not eligible:
        return "EMPTY_FAMILY"
    return "TESTED" if significant else "TESTED_NO_SIGNIFICANT_RESULTS"


def nonexecution(runner, number, branch, *, issue=False, locked=False):
    """A frozen plan rule must identify the exact empty list in a current parent."""
    from pancancer_epigenetics.execution_runner import digest, read_json, write_json

    rule = runner.spec(number)["nonexecution"][branch]
    if (
        not rule["reason"].strip()
        or not rule["consequences"]
        or not rule["pointer"]
        or not rule["parents"]
        or rule["contract"]
        not in {
            "docs/contracts/README.md",
            "docs/contracts/DISCOVERY_AND_RESPONSE.md",
            "docs/contracts/CONDITIONAL_EVALUATION.md",
            "docs/contracts/ABSOLUTE_CONNECTIVITY.md",
        }
    ):
        raise ValueError("Incomplete nonexecution rule")
    with (
        nullcontext() if locked else _lock_artifact_registry(runner.directory.parent / "runner"),
        _lock_artifact_registry(runner.artifacts),
        runner.pin() as leases,
    ):
        if not locked:
            runner.open()
        if runner.state["notebooks"][number]["state"] in {
            "FAILED",
            "STALE",
            "INTERRUPTED",
            "RUNNING",
        }:
            raise ValueError(
                "Cannot replace a failed or running attempt with nonexecution"
            )
        anchor = runner.state["notebooks"][number]
        if anchor.get("attempts") or "result" in anchor:
            raise ValueError("A computation cannot become nonexecution")
        for path in (runner.raw, runner.artifacts, runner.record):
            leases.enter_context(read_guard(path))
        if getattr(runner, "definitive", False) and number in {"402", "700"}:
            from pancancer_epigenetics.secondary import check_release, current_release
            if check_release(current_release()) != (number == "700"):
                raise ValueError("Branch disagrees with current consensus release")
        artifacts, raw = runner.registries()
        graph = runner.graph(artifacts)
        _, prepared = runner.prepare(number, graph, artifacts, raw)
        records = prepared["inputs"]["registered"]
        if set(rule["parents"]) != set(records):
            raise ValueError("Incomplete nonexecution parent set")
        for dep in graph[number][2]:
            row = runner.state["notebooks"][dep]
            _, current = runner.prepare(dep, graph, artifacts, raw)
            if current != row["attempts"][-1]["accepted"]:
                raise ValueError("Stale nonexecution parent")
        parent = records[rule["evidence"]]
        if parent["producer"]["type"] != "notebook":
            raise ValueError("Expected current-run empty evidence")
        if (str(number), branch) == ("700", "empty_perturbagens"):
            from pancancer_epigenetics.phase7_execution import empty_universe

            value = empty_universe(runner.root, records, rule)
        else:
            value = read_json(runner.root / parent["path"])
            for key in rule["pointer"]:
                value = value[key]
        if value != []:
            raise ValueError("Branch is not demonstrably empty")
        receipt = dict(
            run=runner.directory.name,
            notebook=number,
            branch=branch,
            rule=rule,
            plan=digest(runner.plan),
            contract=runner.fingerprint(rule["contract"]),
            parents=records,
            preparation=digest(prepared),
            attempts={dep: runner.state["notebooks"][dep]["attempts"][-1]["id"]
                      for dep in sorted(graph[number][2])},
            status="NOT_APPLICABLE",
            numerical_work=False,
            input_status="EMPTY_INPUT",
        )
        # Lock ownership must not alter the identity of the scientific decision.
        identity = digest(receipt)
        target = runner.directory / f"branch-{identity}.json"
        if issue:
            for row in runner.state["notebooks"].values():
                prior = row.get("nonexecution") or {}
                if prior.get("anchor") == number and prior.get("branch") == branch:
                    if prior.get("receipt") != identity:
                        raise ValueError("Changed parent or rule for recorded nonexecution")
                    if not target.exists():
                        raise ValueError("Missing recorded nonexecution receipt")
        if not issue and not locked and not target.exists():
            raise ValueError("Missing or stale nonexecution receipt")
        if issue and not target.exists():
            write_json(target, receipt)
        if read_json(target) != receipt:
            raise ValueError("Stale nonexecution receipt")
        return receipt


def dispatch(runner, number, row, *, verify=False):
    """Called under the run lock, before the first gate or numerical preparation."""
    from pancancer_epigenetics.execution_runner import digest, read_json

    routes = runner.plan.get("outcome_routes", {}).get(number, ())
    skipped = row["state"] == "NOT_APPLICABLE"
    if not routes:
        if skipped:
            raise ValueError("No authorized nonexecution route")
        return False
    if not skipped and row["state"] != "PENDING":
        return False
    for anchor, branch in routes:
        rule = runner.spec(anchor)["nonexecution"][branch]
        if number not in {text.split()[0] for text in rule["consequences"]}:
            raise ValueError("Branch does not cover this notebook")
        parent_number = "401" if anchor == "402" else "110"
        parent = runner.state["notebooks"][parent_number]
        if parent["state"] != "VALIDATED":
            raise ValueError("Nonexecution requires validated current-run evidence")
        with _lock_artifact_registry(runner.artifacts), runner.pin():
            records, _ = runner.registries()
            key = rule["evidence"]
            entry = runner.registered(records[key])
            if entry != parent["result"]["registered"][key]:
                raise ValueError("Released branch evidence changed")
            if anchor == "402":
                info = read_json(runner.root / entry["path"])
                order = info["catalog_order"]
                if (info["schema"] != "shared-transcriptomic-loading.v1"
                        or not isinstance(order, list)
                        or len(set(order)) != len(order)
                        or any(not isinstance(x, str) or not x.strip() for x in order)
                        or info["consensus_program_count"] != len(order)
                        or info["state"] != ("constructed" if order else "no_supported_events")):
                    raise ValueError("Inconsistent consensus release")
                empty = not order
            else:
                empty = entry["shape"][0] == 0
        if not empty:
            continue
        runner.recovery(number)
        if row["attempts"]:
            raise ValueError("Cannot replace an attempted computation by a skip")
        evidence = nonexecution(runner, anchor, branch, issue=not skipped and not verify,
                                locked=True)
        outcome = dict(reason=rule["reason"], anchor=anchor, branch=branch,
                       receipt=digest(evidence), notebook=number)
        if skipped:
            if row.get("nonexecution") != outcome or "result" in row:
                raise ValueError("Nonexecution state differs from receipt")
        elif not verify:
            row.update(state="NOT_APPLICABLE", nonexecution=outcome)
            runner.save()
        return True
    if skipped:
        raise ValueError("Current release no longer permits nonexecution")
    return False
