"""Run-specific approval evidence for the native 701 and 800 procedures."""

import re
from datetime import datetime
from pathlib import Path

STAGES = {
    "701": ("calibration", "observed", "randomization", "publication"),
    "800": ("prepare", "normalize", "analyze"),
}
CONTROLS_701 = {
    "calibration": "PHASE7_701_RUN_CALIBRATION",
    "observed": "PHASE7_701_RUN_OBSERVED",
    "randomization": "PHASE7_701_RUN_RANDOMIZATION",
    "publication": "PHASE7_701_PUBLISH",
}
CALIBRATION_ID = "PHASE7_701_CALIBRATION_RUN_ID"
CONTROLS_800 = (
    "NOTEBOOK800_STAGE",
    "NOTEBOOK800_EXECUTION_ID",
    "NOTEBOOK800_PREPARED_SHA256",
)
WAITING = {
    "observed": "Finish native calibration and record its receipt in cell 30.",
    "randomization": "Complete observed scoring and run cell 35 up to its runner gate.",
    "publication": "Complete randomization and candidate validation, then run cell 77 up to its runner gate.",
    "normalize": "Complete Notebook 800 preparation through cell 11.",
    "analyze": "Run authorized R normalization and wait for its completion bundle.",
}


def controls(number):
    if number == "701":
        return (*CONTROLS_701.values(), CALIBRATION_ID)
    if number == "800":
        return CONTROLS_800
    if number == "205":
        return ("PANCANCER_205_SEX_DECISION",)
    return ()


def receipt_path(runner, attempt, stage):
    return runner.directory / attempt["id"] / f"{stage}.json"


def read_receipt(runner, attempt, stage):
    from pancancer_epigenetics.execution_runner import read_json

    record = read_json(receipt_path(runner, attempt, stage))
    if record["attempt"] != attempt["id"] or record["stage"] != stage:
        raise ValueError(f"Invalid {stage} receipt for this attempt.")
    runner.verify_kernel(attempt["id"][1:4], attempt, record["kernel"])
    for path, identity in record["files"].items():
        if runner.fingerprint(path) != identity:
            raise ValueError(f"Stage evidence changed: {path}")
    return record


def bundle_800(runner, attempt, normalized=False):
    from pancancer_epigenetics import notebook_800_execution as native

    root = Path(f"data/interim/phase8/executions/{attempt['id']}")
    directory = root / ("normalized" if normalized else "prepared")
    filename = "completion.json" if normalized else "manifest.json"
    manifest, sha = native.manifest_at(runner.root / directory, filename)
    if normalized and runner.definitive:
        from pancancer_epigenetics.runtime_identity import verify_r

        verify_r(attempt["prepared"]["settings"]["runtime"], "800",
                 manifest["runtime"], manifest["software"])
    names = native.NORMALIZED_FILES if normalized else native.PREPARED_FILES
    if manifest["execution_id"] != attempt["id"] or set(manifest["files"]) != set(
        names
    ):
        raise ValueError(
            f"Notebook 800 {filename} belongs to an incompatible execution."
        )
    files = {}
    for name in names:
        relative = (directory / name).as_posix()
        files[relative] = runner.fingerprint(relative)
        if files[relative] != manifest["files"][name]:
            raise ValueError(
                f"Notebook 800 bundle member differs from its manifest: {name}"
            )
    path = (directory / filename).as_posix()
    identity = runner.fingerprint(path)
    if identity["sha256"] != sha:
        raise ValueError("Notebook 800 manifest changed while checking the bundle.")
    return manifest, sha, {**files, path: identity}, path


def basis(runner, number, attempt, stage):
    if stage == STAGES[number][0]:
        return {"attempt": attempt["id"], "prepared": attempt["prepared"]}
    if number == "701":
        previous = STAGES[number][STAGES[number].index(stage) - 1]
        return read_receipt(runner, attempt, previous)
    prepared = read_receipt(runner, attempt, "prepare")
    if stage == "normalize":
        return prepared
    manifest, sha, files, path = bundle_800(runner, attempt, normalized=True)
    approval = require_approval(runner, number, attempt, "normalize")
    if (
        manifest["prepared_sha256"] != prepared["native"]["preparation_sha256"]
        or manifest["r_script_sha256"] != prepared["native"]["r_script_sha256"]
        or (runner.root / path).stat().st_mtime
        < datetime.fromisoformat(approval["at"]).timestamp()
    ):
        raise ValueError(
            "Notebook 800 normalization does not match its authorized preparation."
        )
    return {"preparation": prepared, "normalization_sha256": sha, "files": files}


def require_approval(runner, number, attempt, stage, *, approvals=None):
    from pancancer_epigenetics.execution_runner import digest

    evidence = basis(runner, number, attempt, stage)
    records = runner.state["approvals"] if approvals is None else approvals
    approval = records.get(f"{number}:{stage}")
    if not approval or approval["signature"] != digest(
        [attempt["id"], stage, evidence]
    ):
        raise PermissionError(
            f"Approve {number}:{stage} against the current evidence before continuing."
        )
    return approval


def verify_stage_kernel(runner, number, attempt, stage, session, kernel):
    runner.verify_kernel(number, attempt, kernel)
    env = kernel["controls"]
    if number == "701":
        enabled = {
            "calibration": {"calibration"},
            "observed": {"observed"},
            "randomization": {"observed", "randomization"},
            "publication": {"observed", "randomization", "publication"},
        }[stage]
        for control, name in CONTROLS_701.items():
            expected = {"1"} if control in enabled else {None, "", "0"}
            if env.get(name) not in expected:
                raise ValueError(
                    f"Notebook 701 kernel setting {name} is incompatible with {stage}."
                )
        calibration = env.get(CALIBRATION_ID)
        if stage == "calibration":
            if calibration is not None:
                raise ValueError(
                    "New Notebook 701 calibration must leave the calibration run ID unset."
                )
        else:
            calibrated = read_receipt(runner, attempt, "calibration")
            if calibration != calibrated["native"]["run"]:
                raise ValueError(
                    "Notebook 701 kernel selected an unapproved calibration run."
                )
            if session == calibrated["session"]:
                raise ValueError("Start a fresh Notebook 701 kernel after calibration.")
        if stage in {"randomization", "publication"}:
            observed = read_receipt(runner, attempt, "observed")
            if session != observed["session"]:
                raise ValueError(
                    "Continue Notebook 701 in the approved observed-scoring kernel."
                )
        return
    prepared_pin = env.get("NOTEBOOK800_PREPARED_SHA256")
    if (
        env.get("NOTEBOOK800_STAGE") != stage
        or env.get("NOTEBOOK800_EXECUTION_ID") != attempt["id"]
    ):
        raise ValueError(
            "Notebook 800 kernel stage or execution ID differs from its approval."
        )
    if stage == "analyze":
        prepared = read_receipt(runner, attempt, "prepare")
        if prepared_pin != prepared["native"]["preparation_sha256"]:
            raise ValueError(
                "Notebook 800 kernel used an unapproved preparation digest."
            )
        if session == prepared["session"]:
            raise ValueError("Start a fresh Notebook 800 kernel after preparation.")


def record(runner, number, attempt, stage, session, native, kernel, directory=None):
    from pancancer_epigenetics.execution_runner import now, write_json

    require_approval(runner, number, attempt, stage)
    target = receipt_path(runner, attempt, stage)
    if target.exists():
        prior = read_receipt(runner, attempt, stage)
        if prior["session"] != session or prior["native"] != native:
            raise ValueError(
                f"Notebook {number} {stage} evidence changed. Retire this attempt before restarting."
            )
        return
    verify_stage_kernel(runner, number, attempt, stage, session, kernel)
    files = {}
    if number == "701" and stage == "calibration":
        relative = Path(directory).relative_to(runner.root)
        if (
            relative.parts[:4]
            != ("data", "processed", "perturbational_hypotheses", ".701-state")
            or len(relative.parts) != 7
            or relative.parts[-2] != "calibration"
            or relative.name != native["run"]
        ):
            raise ValueError(
                "Notebook 701 calibration used an unexpected native directory."
            )
        for name, field in (
            ("envelope.json", "envelope_sha256"),
            ("report.json", "report_sha256"),
        ):
            path = (relative / name).as_posix()
            identity = runner.fingerprint(path)
            if (
                identity["sha256"] != native[field]
                or (runner.root / path).stat().st_mtime < attempt["started_unix"]
            ):
                raise ValueError(
                    "Notebook 701 calibration is missing current-attempt native evidence."
                )
            files[path] = identity
    elif number == "800":
        manifest, sha, files, _ = bundle_800(runner, attempt)
        if native != {
            "preparation_sha256": sha,
            "r_script_sha256": manifest["context"]["implementation"][
                "scripts/r/800_cptac3_tmm_logcpm.R"
            ],
        }:
            raise ValueError(
                "Notebook 800 preparation differs from the native receipt."
            )
    elif stage == "observed" and not re.fullmatch(
        r"[0-9a-f]{64}", native["observed_sha256"]
    ):
        raise ValueError("Missing native Notebook 701 observed identity.")
    write_json(
        target,
        {
            "attempt": attempt["id"],
            "stage": stage,
            "session": session,
            "at": now(),
            "native": native,
            "files": files,
            "kernel": kernel,
        },
    )


def verify_final(runner, number, attempt, kernel, *, approvals=None):
    native = kernel["native_evidence"]
    session = kernel["session"]
    if number == "701":
        last = "publication"
        observed = read_receipt(runner, attempt, "observed")["native"]
        if native != {
            "observed_sha256": observed["observed_sha256"],
            "closure_sha256": basis(runner, number, attempt, last)["native"][
                "closure_sha256"
            ],
        }:
            raise ValueError(
                "Notebook 701 closure differs from the authorized observed and publication evidence."
            )
    else:
        last = "analyze"
        evidence = basis(runner, number, attempt, last)
        if native != {
            "preparation_sha256": evidence["preparation"]["native"][
                "preparation_sha256"
            ],
            "normalization_sha256": evidence["normalization_sha256"],
        }:
            raise ValueError(
                "Notebook 800 closure used unapproved preparation or normalization evidence."
            )
    for stage in STAGES[number]:
        require_approval(runner, number, attempt, stage, approvals=approvals)
    verify_stage_kernel(runner, number, attempt, last, session, kernel)


def decorate(number, doc, arguments):
    """Instrument a working copy at known native boundaries, without adding cells."""
    common = (
        "\nfrom pancancer_epigenetics.execution_runner import (\n"
        "    KERNEL_SESSION as _runner_session, operator_boundary as _runner_boundary,\n"
        ")\n"
        f"_runner_args = {arguments!r}\n"
    )
    if number == "701":
        doc.cells[1].source += common + (
            "_runner_boundary(*_runner_args, 'calibration' if RUN_OUTCOME_BLIND_CALIBRATION "
            "else 'observed', _runner_session)\n"
        )
        source = doc.cells[29].source
        anchor = "\nexecution.require(\n    RUN_OBSERVED_CONNECTIVITY is True"
        if source.count(anchor) != 1:
            raise ValueError("Notebook 701 calibration boundary changed.")
        doc.cells[29].source = source.replace(
            anchor,
            (
                "\nif calibration_run is not None:\n"
                "    _runner_boundary(*_runner_args, 'calibration', _runner_session, "
                "calibration_evidence, calibration_directory)\n"
                "else:\n"
                "    _runner_boundary(*_runner_args, 'observed', _runner_session, "
                "calibration_evidence, calibration_directory)\n"
            )
            + anchor,
        )
        doc.cells[34].source = (
            "_runner_boundary(*_runner_args, 'observed', _runner_session, "
            "{'observed_sha256': OBSERVED_PRIMARY_HASH})\n"
            "_runner_boundary(*_runner_args, 'randomization', _runner_session)\n"
            'RUN_RANDOMIZATION = os.environ.get("PHASE7_701_RUN_RANDOMIZATION") == "1"\n'
        ) + doc.cells[34].source
        doc.cells[76].source = (
            "_runner_closure = execution.identity('runner-validated-closure', analysis_metadata)\n"
            "_runner_boundary(*_runner_args, 'randomization', _runner_session, "
            "{'closure_sha256': _runner_closure})\n"
            "_runner_boundary(*_runner_args, 'publication', _runner_session)\n"
            'PUBLISH_STABLE_ARTIFACTS = os.environ.get("PHASE7_701_PUBLISH") == "1"\n'
        ) + doc.cells[76].source
    else:
        doc.cells[1].source += (
            common + "_runner_boundary(*_runner_args, stage, _runner_session)\n"
        )
        doc.cells[10].source += (
            "\nif stage == 'prepare':\n"
            "    _runner_boundary(*_runner_args, 'prepare', _runner_session, "
            "{'preparation_sha256': preparation_sha256, "
            "'r_script_sha256': code_identity[execution.SCRIPT]})\n"
        )
