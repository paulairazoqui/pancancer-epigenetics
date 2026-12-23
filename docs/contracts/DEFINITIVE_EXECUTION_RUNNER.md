# Definitive execution runner operational contract

## Start and resume

Use the repository's existing `.venv`. From the repository root on the
dedicated scientific reconstruction branch, run the commands in PowerShell.

```powershell
$python = ".\.venv\Scripts\python.exe"
& $python -m pancancer_epigenetics.execution_runner start --run definitive-01
& $python -m pancancer_epigenetics.execution_runner status --run definitive-01
& $python -m pancancer_epigenetics.execution_runner approve --run definitive-01 --gate 106:review --by "Project owner" --note "Reviewed acquisition and checksum evidence."
& $python -m pancancer_epigenetics.execution_runner resume --run definitive-01
```

Use `status --json` for attempt identities, inputs, approvals, output hashes,
and error details. Start creates a new run record and begins with all 52
notebooks pending. Use one active scientific run per checkout and close
other notebook publishers during the run. The CLI uses a checkout-wide lock
for its own invocations. Operator kernels run outside that lock.

The [versioned plan](../../config/definitive_execution.json) fixes the sequence
and the reviews after 106, 203, 206, 302, 311, 401, 113, 451, 502, 603, 703,
and 800. Review the results at each gate before recording the decision.
An approval applies to the displayed gate and its recorded evidence. Use
`resume` after approval. By default, the runner process exits at each gate.
Repository commits and pushes are manual.

### Interactive reconstruction approvals

```powershell
& $python -m pancancer_epigenetics.execution_runner resume --run definitive-01 --interactive
```

Interactive resume authenticates the accepted prefix and keeps the runner
and its in-memory file fingerprint cache open between reconstruction gates.
At a `rebuild` gate, review the displayed signature and type `evidence` to
inspect the prepared code, inputs, dependencies, and settings. To authorize
that signature, type the exact gate ID and enter your name and a note citing
the evidence you reviewed. Press Enter, send EOF, or use Ctrl+C at a prompt
to leave the pending gate available for a later resume.

After each confirmation, the runner rechecks accepted evidence, the run
records, and the current gate before it writes the approval. Changed evidence
can require another resume and review. The checkout-wide CLI lock remains
held while the prompt is open. Use the interactive evidence display during
that pause and exit the prompt before issuing another runner command.

Interactive resume stops at scientific reviews, other approval gates, and
supervised handoffs. Use the usual review and operator procedures at those
boundaries. It also stops when verification or execution fails. Progress and
prompts go to stderr, so `--json` still emits the run state on stdout.

To compare performance with a revision before interactive mode, run the
isolated fixture benchmark from the repository root.

```powershell
& $python tests/benchmark_execution_runner.py --baseline-ref 86c2ffce6e4f0ac5e28db499d4f59f5999fd022b
```

The fixture uses 14 accepted notebooks, three reconstruction gates, and a
shared 8 MiB input. It excludes fixture setup and substitutes local execution
for kernel startup, while retaining closure and state verification.

## Inputs, closure, and interruptions

The runner uses registered declarations and direct handoffs in the plan.
The runner records elapsed execution time for computational characterization.
Closure depends on validated evidence and applicable resource limits.
The source audits authenticate local snapshots against the applicable
registry or provider checks. Complete producer closure in the current run
is required before a consumer starts. Immediately before a consumer runs,
the runner rechecks the registered outputs, unregistered handoffs, and
payload inventories of its direct dependencies, including edges declared
only in the plan. The inventory check uses provider-manifest identity and
file metadata. Each native publisher owns its
registry writes. The runner compares fresh results to the producer's
published identities and preserves native recovery and optional equivalent
output retention. Historical output shapes and hashes provide no acceptance
criteria.

Automated notebooks use fresh kernels from the same Python executable.
The execution copy has cleared outputs and an additional closure cell.
The accepted notebook receives the executed outputs without the runner's
cells. Failed copies, execution receipts, and state live under
`data/interim/definitive_runs/<run-id>/`. After the last review is approved,
the runner writes a versionable summary under
`docs/executions/<run-id>.md`.

On resume the runner checks accepted notebook code, locally imported
Python modules, applicable contract and script files, input evidence, and
published identities. Saved notebook outputs do not participate in the code
fingerprint. The GDC audit notebooks perform provider MD5 checks. The
runner records the manifest and payload membership and filesystem identity
from that audit. A later payload inventory change requires a fresh native
audit. A stale producer invalidates its dependent results and approvals.

Failed and interrupted attempts retain their evidence. Correct the cause
before resuming. A recovered orphaned `RUNNING` state stops at
`INTERRUPTED` so the operator can check the previous kernel has stopped.
When a publication recovery marker is present, use the producer's
existing recovery procedure first. For Phase 2 and Phase 3 this is the
authorized notebook restart. Use explicit rollback authorization for
Phase 7. Keep the existing journal and recovery copies until the native
procedure completes. [Phase 2 and Phase 3 workflow](../workflow.md)
[Phase 7 recovery contract](phase7/PHASE7_PUBLICATION.md)

### Publication declaration transitions

Preparation evidence must match the evidence recorded when the runner issued
the attempt. Notebooks 700, 701, and 703 can publish a bundle that replaces a
legacy set of input declarations with its producer's prospective declarations.
The archived pre-publication registry must reproduce the exact original
preparation. The runner matches the published declarations to the native
producer definition and verifies that the resulting dependencies have accepted
current-run identities. The original notebook, modules, contracts, runtime
settings, and input identities must still match. The applicable raw registry
and native execution evidence authenticate any new raw dependencies.
Notebook 702's publication leaves its preparation evidence unchanged.

The runner checks publication recovery, authorization, native completion, and
output identities under the registry lock. An operator attempt with an
authenticated publication can remain open while the operator captures closure
and saves the executed copy. Acceptance requires the attempt-specific receipt,
the executed cells in order, and outputs that match the receipt. Notebook 701
continues through its four separately authorized stages and uses the approved
calibration evidence and observed-scoring kernel through publication.

### Completed-attempt recovery

Inspect recovery evidence for the exact run, notebook, and attempt. The command
prints the eligibility decision through its exit status and emits the evidence
basis and its SHA-256 on success. Keep the approved runtime settings in effect
for the selected attempt.

```powershell
& $python -m pancancer_epigenetics.execution_runner inspect-recovery --run <run-id> --notebook <number> --attempt <attempt-id>
& $python -m pancancer_epigenetics.execution_runner recover --run <run-id> --notebook <number> --attempt <attempt-id> --evidence-sha256 <reviewed-sha256> --by "Project owner" --note "Decision and evidence reviewed"
```

Recovery applies to the latest attempt when its recorded preparation rejection
is fully explained by an authenticated publication transition. The inspection
binds the run state, original preparation and archived approvals, historical
and current registries, executed copy, closure receipt, outputs, accepted
prefix, runner implementation files, and nbformat version to the supplied
digest. Review the file identities against any
independently retained execution evidence before authorizing. The runner
rechecks that exact basis under the checkout-wide runner and registry locks
before transferring outputs and committing the state. A change to the reviewed
implementation requires a new inspection and authorization before starting a
recovery transaction.

Inspection computes the exact transferred notebook bytes in memory. Output
transfer preserves the repository notebook's cells, metadata, and existing
valid IDs. For a cell without an ID, it uses the corresponding executed cell's
valid ID when available and unique, or derives a deterministic unique ID from
the original cell. The same evidence produces the same destination hash on
inspection, authorization, and retry.

A recovery journal records the authorization before output transfer. If the
process stops, repeat the same recovery command with the same identity, note,
and digest. The runner recognizes the original and transferred notebook bytes,
revalidates the evidence, and commits the acceptance and audit record together.
Ordinary runner commands pause while a journal is pending. Repeating a committed
authorization returns the recorded result. Keep the journal and evidence
available if a retry reports changed files. The run state retains the original
attempt ID, timing, preparation, receipt, rejection, and archived approvals.
Complete any required scientific review through the ordinary review gate.

## Operator copies

Open the exact working copy shown in `status` using the repository's
`.venv` kernel. Follow the relevant procedure below. Run the issued code
cells in order, then run the final closure cell and save the copy at its
issued path. Temporary setup cells for a native procedure must be removed
before saving. The closure cell records the output identities from its
kernel. On resume the runner checks the issued source, execution counts,
errors, attempt-specific receipt, native evidence, and live file identities.
It keeps the run paused if evidence is missing or mismatched.

Set shared thread settings and applicable R settings in the shell used
to prepare the attempt. Use those same settings in the issued Python kernel.
The runner also checks the actual native authorization flags. Set each
stage-specific control only when the relevant authorization is recorded.
For 701 and 800, use `resume` to discover the next gate and
`status --json` to inspect its evidence before approval.

If the native contract requires a fresh execution ID, first stop the old
kernel and resolve any pending publication recovery. Then use
`resume --run definitive-01 --restart-operator` to retire the issued copy
and obtain a new attempt. Its evidence stays available for review. Repeat
the displayed authorization gates and follow the producer's fresh-state
instructions.

### Notebook 108

The merged notebook stages the operational manifest and verifies current
identities before completing cells 55–56. The runner first tries it in a
fresh kernel. If the native cell 40 presence or size check fails, open the
issued operator copy and run through cell 39. Use the staged manifest and
the approved GDC acquisition procedure from the repository root. Keep the
kernel active and continue from cell 40 after obtaining the payloads.
The native MD5, schema, serialized output, and publication checks still
apply. Finish with the runner closure cell.

### Notebook 202

Before receiving the first working copy, park any earlier per-file
methylation QC CSV and the HM27 and HM450 checkpoint files listed by
`status`. Follow the notebook's native checkpoint procedure. Work may
resume on the same attempt with unchanged inputs and code. If the attempt
becomes stale, stop the old kernel and park its checkpoints before the new
attempt. Closure requires all four registry entries.

### Notebook 205

Set `PANCANCER_REBUILD_205=1`, `PANCANCER_RSCRIPT`, and when needed
`R_LIBS_USER` before starting the copy. The native R exchange authenticates
the preparation and normalization receipt. Apply the current run method after supervisor verification of the complete packet and matched evidence. A failed attempt cannot resume from its partial outputs. See CURRENT_AB.md.

### Notebooks 401, 110, and 113

Verify the current 206 qualification profile and signed 400 arm inventory mechanically. The 110 and 113 publication gates enable their existing
publication switches only in the execution copy. Resolve a retained
`.113-publication` directory before retrying 113.
[Notebook 401 input contract](phase4/PHASE4_401_INPUT_CONTRACT.md)
[Notebook 113 contract](phase1/NOTEBOOK_113_CPTAC3_EXTERNAL_COHORT_CONTRACT.md)

### Notebook 700

Record the benchmark and publication authorizations separately. Execute
the issued copy under operator supervision, keeping the benchmark
outcome-blind. The copy enables the two native controls. Review the
benchmark evidence and let the native publisher authenticate the benchmark
and four registered outputs before recording closure.
[Phase 7 analysis contract](phase7/PHASE7_ANALYSIS_CONTRACT.md)

### Notebook 701

1. Approve `701:calibration` for the issued attempt. In the calibration
   kernel set `PHASE7_701_RUN_CALIBRATION=1`, unset the calibration run ID,
   and leave observed scoring, randomization, and publication disabled.
   Run cells 2–30. Cell 30 records the verified calibration and stops at
   the native observed-scoring guard.
2. Run `resume` and inspect the recorded calibration evidence before
   approving `701:observed`. Start a fresh kernel with calibration disabled,
   `PHASE7_701_CALIBRATION_RUN_ID` set to the approved directory name, and
   `PHASE7_701_RUN_OBSERVED=1`. Leave randomization and publication disabled.
   Run cells 2–35. Cell 35 records the observed identity and pauses at the
   randomization gate.
3. Run `resume` and approve `701:randomization` against the observed identity.
   In the same kernel, set `os.environ["PHASE7_701_RUN_RANDOMIZATION"] = "1"`
   using a temporary cell. Rerun cell 35 and continue through cell 77.
   Cell 77 records native validated-candidate provenance and pauses before
   publication.
4. Run `resume` and approve `701:publication` against that evidence.
   In the same kernel, set `os.environ["PHASE7_701_PUBLISH"] = "1"` using
   a temporary cell. Rerun cell 77, execute the runner closure cell, remove
   any temporary setup cells, and save the issued copy.

The native calibration, checkpoint, and publication checks still apply.
If the observed kernel is lost, retire its attempt and follow the displayed
authorization gates for a fresh attempt.
[Notebook 701 calibration procedure](phase7/NOTEBOOK_701_CALIBRATION_AMENDMENT.md)

### Notebook 800

1. Approve `800:prepare`. Use the issued attempt directory name as
   `NOTEBOOK800_EXECUTION_ID`. Set `NOTEBOOK800_STAGE=prepare` and run
   cells 2–11 of the copy. Cell 11 records the prepared bundle and its digest.
2. Run `resume` and approve `800:normalize` against that preparation.
   Set `NOTEBOOK800_STAGE=normalize` and `NOTEBOOK800_PREPARED_SHA256`
   to the recorded digest, retaining the execution ID. Run
   `python -m pancancer_epigenetics.r_launcher` from the repository
   root. The runner expects the completion bundle to be published after
   normalization approval.
3. Run `resume`. Review the verified R completion bundle before approving
   `800:analyze`. Start a fresh kernel with `NOTEBOOK800_STAGE=analyze` and
   the same ID and preparation digest. Run cells 2–38 and the runner
   closure cell, then save the issued copy.

The current execution's completed receipt and staged bundle are required
for the scientific review after 800. The R process remains operator-run.
[Notebook 800 staged execution contract](phase8/NOTEBOOK_800_CPTAC3_EXTERNAL_TRANSCRIPTOMIC_REPLICATION_CONTRACT.md#10-reproducibility-and-outputs)

## Current-run applicability and R configuration

Keep independent acquisition and QC scheduled. 110 publishes typed empty program tables for an empty 401 release. The runner automatically issues and checks 402 empty_consensus for secondary analyses, empty_connectivity for 700–703 and empty_external for 800. With programs present and a verified empty primary 110 universe use 700 empty_perturbagens for 700–703 only. NOT_APPLICABLE rows link to immutable run-local receipts and have no computational result. Resume verifies parent attempts, evidence, settings, contract, rule and plan. Resolve stale evidence before continuing. Tested families without discoveries follow ordinary closure.

Configure physical home and personal library paths for R 4.3.1 (205, hg19 and 800) and 4.6.1 (451 hg38), plus EH7317 and EH8558 files in config/r_locations.json. The launcher resolves bin/Rscript.exe and sets child-only paths. Keep package checks, offline resource hashes and versions fixed. Each stage's approved R record must include locations_sha256 and the corresponding observed runtime snapshot digest, scripts, launcher and file inventory. A relocation requires new authenticated runtime configuration. Direct R invocation bypasses required setup and is unsupported. No runtime approval is granted here.
