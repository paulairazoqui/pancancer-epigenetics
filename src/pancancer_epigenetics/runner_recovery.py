"""Inspect and authorize recovery of a completed runner attempt."""

import re
from contextlib import ExitStack
from datetime import datetime
from hashlib import sha256
from pathlib import Path

from pancancer_epigenetics import runner_operator, runner_publication, publication_transaction
from pancancer_epigenetics.utils.artifact_registry import _lock_artifact_registry
from pancancer_epigenetics.utils.file_checks import calculate_sha256, lease

JOURNAL = "completed-recovery.json"
STALE_BLOCKERS = {
    "Operator code, settings, or inputs changed.": "Stop the old kernel before resuming.",
    "Operator inputs changed.": "Stop the old kernel before restarting.",
}


def timestamp(value):
    parsed = datetime.fromisoformat(value)
    if parsed.utcoffset() is None:
        raise ValueError("Recovery evidence requires timezone-aware timestamps.")
    return parsed.timestamp()


def implementation_identity():
    from pancancer_epigenetics import execution_runner, runtime_identity, r_launcher, publication_transaction
    from pancancer_epigenetics.utils import file_checks

    return {
        "modules": {
            module.__name__: calculate_sha256(Path(module.__file__))
            for module in (execution_runner, runner_operator, runner_publication, runtime_identity, r_launcher, publication_transaction, file_checks)
        }
        | {__name__: calculate_sha256(Path(__file__))},
        "nbformat": execution_runner.nbformat.__version__,
    }


def archived_approvals(runner, number, attempt, closure):
    stages = runner_operator.STAGES.get(number, ())
    gates = stages or runner.spec(number)["gates"]
    started, ended = map(timestamp, (attempt["started"], attempt["ended"]))
    captured = timestamp(closure["at"])
    if not started <= captured <= ended:
        raise ValueError("Closure was not captured before the STALE event.")
    records = {}
    for gate in gates:
        key = f"{number}:{gate}"
        matches = [
            record
            for record in runner.state["approval_history"]
            if record["gate"] == key
            and timestamp(record["superseded"]) >= ended
            and (
                started <= timestamp(record["at"]) <= captured
                if stages
                else timestamp(record["at"]) <= started
            )
        ]
        if len(matches) != 1 or key in runner.state["approvals"]:
            raise ValueError(f"Expected one original archived authorization for {key}.")
        records[key] = matches[0]
    runner_publication.approvals(runner, number, attempt, records)
    return records


def inspect(runner, number, attempt_id, pending=None):
    from pancancer_epigenetics.execution_runner import (
        digest,
        read_json,
        read_notebook,
    )

    if number not in runner_publication.SUPPORTED or not re.fullmatch(
        rf"r{number}-[0-9a-f]{{32}}", attempt_id
    ):
        raise ValueError("Select a supported notebook and its exact attempt ID.")
    row = runner.state["notebooks"][number]
    if not row["attempts"] or row["attempts"][-1]["id"] != attempt_id:
        raise ValueError("The selected attempt has been superseded or does not exist.")
    attempt = row["attempts"][-1]
    if (
        row["state"] != "STALE"
        or attempt.get("status") != "STALE"
        or attempt.get("error") not in STALE_BLOCKERS
        or row.get("blocker")
        != f"{attempt['error']} {STALE_BLOCKERS[attempt['error']]}"
        or any(key in attempt for key in ("accepted", "result", "recovery"))
        or any(key in row for key in ("working_copy", "result", "gate"))
        or any(key.startswith(f"{number}:") for key in runner.state["approvals"])
        or attempt["notebook"] != f"{attempt_id}/executed.ipynb"
        or attempt["closure"] != f"{attempt_id}/closure.json"
    ):
        raise ValueError("The attempt has no eligible recorded preparation rejection.")
    index = runner.order.index(number)
    if any(
        runner.state["notebooks"][other]["attempts"]
        or runner.state["notebooks"][other]["state"] != "PENDING"
        for other in runner.order[index + 1 :]
    ):
        raise ValueError("A subsequent notebook has conflicting execution state.")

    def identity(path):
        return runner.fingerprint(path.relative_to(runner.root).as_posix())

    # Read the exact bytes that the authorization will identify before validation.
    implementation = implementation_identity()
    closure_path = runner.directory / attempt["closure"]
    executed_path = runner.directory / attempt["notebook"]
    destination = runner.root / runner.paths[number]
    configuration = runner.directory / "configuration.json"
    if digest(read_json(configuration)) != runner.state["plan"]:
        raise ValueError("The saved run configuration changed.")
    paths = (
        runner.record,
        configuration,
        runner.artifacts,
        runner.raw,
        closure_path,
        executed_path,
        *(
            runner_operator.receipt_path(runner, attempt, stage)
            for stage in runner_operator.STAGES.get(number, ())[:-1]
        ),
    )
    identities = {
        path.relative_to(runner.root).as_posix(): identity(path) for path in paths
    }
    if read_json(runner.record) != runner.state:
        raise ValueError("Runner state changed during recovery verification.")
    destination_before = identity(destination)
    closure = read_json(closure_path)
    records = archived_approvals(runner, number, attempt, closure)
    artifacts, raw = runner.registries()
    graph = runner.graph(artifacts)
    accepted = {}
    for other in runner.order[:index]:
        previous = runner.state["notebooks"][other]
        if previous["state"] != "VALIDATED":
            raise ValueError(
                f"Notebook {other} lacks an accepted current-run identity."
            )
        original = previous["attempts"][-1]
        receipt_path = runner.directory / original["closure"]
        receipt = read_json(receipt_path)
        _, prepared = runner.prepare(other, graph, artifacts, raw)
        if (
            prepared != original["accepted"]
            or runner.outputs(other, graph, original) != previous["result"]
            or receipt["outputs"] != previous["result"]
            or receipt["attempt"] != original["id"]
            or receipt["number"] != other
            or receipt["kernel"] != original["kernel"]
        ):
            raise ValueError(f"Previously accepted notebook {other} changed.")
        accepted[other] = digest(
            [
                original["id"],
                original["accepted"],
                previous["result"],
                identity(receipt_path),
            ]
        )

    content, evidence, archive = runner.acceptance_evidence(
        number, read_notebook(destination), attempt, approvals=records
    )
    if not archive:
        raise ValueError(
            "No authenticated legacy-to-prospective preparation transition."
        )
    if (
        any(
            identity(path) != identities[path.relative_to(runner.root).as_posix()]
            for path in paths
        )
        or identity(destination) != destination_before
        or implementation_identity() != implementation
    ):
        raise ValueError("Recovery evidence changed during verification.")
    target = sha256(content.encode("utf-8")).hexdigest()
    if pending:
        original_destination = pending["basis"]["destination_before"]
        if (
            destination_before["sha256"] != target
            and destination_before != original_destination
        ):
            raise ValueError("The recovery destination changed since authorization.")
        destination_before = original_destination
    basis = {
        "run": runner.directory.name,
        "notebook": number,
        "attempt": attempt_id,
        "files": identities,
        "implementation": implementation,
        "destination_before": destination_before,
        "destination_after_sha256": target,
        "prior_attempt": dict(attempt),
        "prior_state": row["state"],
        "prior_blocker": row["blocker"],
        "original_approvals": records,
        "previously_accepted": accepted,
        "publication_archive": archive,
        "acceptance": evidence,
    }
    return {"digest": digest(basis), "basis": basis}, content


def command(runner, number, attempt_id, *, authorization=None):
    from pancancer_epigenetics.execution_runner import (
        atomic_write,
        now,
        read_json,
        write_json,
    )

    with _lock_artifact_registry(runner.directory.parent / "runner"):
        runner.open()
        journal = runner.directory / JOURNAL
        if any(
            path != journal for path in runner.directory.parent.glob(f"*/{JOURNAL}")
        ):
            raise ValueError("Completed-attempt recovery is pending in another run.")
        pending = read_json(journal) if journal.exists() else None
        displaced = journal.with_suffix(".prior")
        if displaced.exists():
            if not pending or calculate_sha256(displaced) != pending["basis"]["destination_before"]["sha256"]:
                raise ValueError("Foreign recovery destination retained for reconciliation")
        with _lock_artifact_registry(runner.artifacts), ExitStack() as guards:
            if authorization is not None and (
                not authorization["by"].strip()
                or not authorization["note"].strip()
                or not re.fullmatch(r"[0-9a-f]{64}", authorization["digest"])
            ):
                raise ValueError(
                    "Recovery requires an approver, decision note, and evidence SHA-256."
                )
            for record in runner.state.get("recovery_history", []):
                if (record["notebook"], record["attempt"]) != (number, attempt_id):
                    continue
                if authorization is None or record["authorization"] == authorization:
                    if (implementation_identity() != record["basis"]["implementation"]
                            or calculate_sha256(runner.root / runner.paths[number])
                            != record["basis"]["destination_after_sha256"]):
                        raise ValueError("Stale completed recovery")
                    artifacts, raw = runner.registries()
                    graph = runner.graph(artifacts)
                    current = runner.state["notebooks"][number]["attempts"][-1]
                    _, prepared = runner.prepare(number, graph, artifacts, raw)
                    if (current["id"] != attempt_id or prepared != current["accepted"]
                            or runner.outputs(number, graph, current) != current["result"]):
                        raise ValueError("Stale recovery evidence")
                    for relative, expected in record["basis"]["files"].items():
                        if runner.root / relative != runner.record and runner.fingerprint(relative) != expected:
                            raise ValueError("Stale completed recovery files")
                    if pending and pending["authorization"] == authorization:
                        if (
                            pending["basis"] != record["basis"]
                            or pending["digest"] != record["evidence_digest"]
                        ):
                            raise ValueError(
                                "The pending journal differs from the committed recovery."
                            )
                        displaced.unlink(missing_ok=True)
                        journal.unlink()
                    return record
                raise ValueError("The attempt already has a recovery authorization.")
            if pending and (
                pending["basis"]["notebook"] != number
                or pending["basis"]["attempt"] != attempt_id
                or (
                    authorization is not None
                    and pending["authorization"] != authorization
                )
            ):
                raise ValueError(
                    "Another recovery is pending. Repeat its exact authorization."
                )
            with runner.pin():
                inspection, content = inspect(runner, number, attempt_id, pending)
            if authorization is None:
                return inspection
            if inspection["digest"] != authorization["digest"]:
                raise ValueError(
                    "Recovery evidence differs from the authorized digest."
                )
            if pending and pending["basis"] != inspection["basis"]:
                raise ValueError("The pending recovery basis changed.")
            basis = inspection["basis"]
            for relative, identity in basis["files"].items():
                path = runner.root / relative
                if path != runner.record:
                    guards.enter_context(lease(path))
                if runner.fingerprint(relative) != identity:
                    raise ValueError("Recovery evidence changed before transfer")
            row = runner.state["notebooks"][number]
            attempt = row["attempts"][-1]
            record = {
                "run": runner.directory.name,
                "notebook": number,
                "attempt": attempt_id,
                "authorization": authorization,
                "evidence_digest": inspection["digest"],
                "prior_state": basis["prior_state"],
                "prior_attempt": dict(attempt),
                "prior_blocker": basis["prior_blocker"],
                "authorized_at": pending["authorized_at"] if pending else now(),
            }
            if not pending:
                write_json(
                    journal,
                    {
                        **inspection,
                        "authorization": authorization,
                        "authorized_at": record["authorized_at"],
                    },
                )
            destination = runner.root / runner.paths[number]
            observed = calculate_sha256(destination)
            if observed != basis["destination_after_sha256"]:
                if observed != basis["destination_before"]["sha256"]:
                    raise ValueError(
                        "The destination changed before the authorized output transfer."
                    )
                if displaced.exists():
                    raise ValueError("Interrupted replacement requires reconciliation")
                candidate = journal.with_suffix(".ipynb")
                if candidate.exists():
                    if calculate_sha256(candidate) != basis["destination_after_sha256"]:
                        raise ValueError("Foreign recovery candidate")
                else:
                    atomic_write(candidate, content)
                publication_transaction.promote(candidate, destination, displaced)
                if calculate_sha256(displaced) != observed:
                    raise ValueError("Foreign recovery destination retained for reconciliation")
            guards.enter_context(lease(destination))
            if calculate_sha256(destination) != basis["destination_after_sha256"]:
                raise ValueError("Recovered destination changed")
            with runner.pin():
                rechecked, _ = inspect(runner, number, attempt_id, read_json(journal))
            if rechecked != inspection:
                raise ValueError("Recovery evidence changed after transfer")
            recovered_at = now()
            attempt.update(
                basis["acceptance"],
                status="VALIDATED",
                recovery=inspection["digest"],
                recovered_at=recovered_at,
            )
            attempt.pop("error")
            runner.advance_accepted(number, row, attempt, persist=False)
            record.update(resulting_state=row["state"], at=recovered_at, basis=basis)
            runner.state.setdefault("recovery_history", []).append(record)
            runner.save()
            displaced.unlink(missing_ok=True)
            journal.unlink()
            return record
