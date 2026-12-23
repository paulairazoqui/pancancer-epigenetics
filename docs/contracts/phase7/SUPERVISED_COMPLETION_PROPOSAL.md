# Proposed supervised completion of definitive-01 evidence

**Superseded historical proposal. Do not execute these instructions.**
The complementary execution has closed. The preserved evidence governs
historical authentication. See the [policy amendment](NOTEBOOK_701_BY_DECISION_CERTIFIED_V1.md)
for prospective execution. The text below records the earlier proposal.

Design for independent review only. No transition has been implemented.
The commands below assume a future approved validation snapshot. The temporary
script and the prefix-only 701 path described here do not exist yet.
This evaluation is retrospective. Feasibility was examined on this interrupted
prefix. Record that disclosure in the approval, 701 metadata and final report.

## Preserve the parent and create a separate record

Use an offline, writable snapshot of the scientific workspace at the same
absolute Windows path (for example on an isolated machine with sync disabled).
Preserve the .venv path and contents, runtime settings, raw files, registries,
artifacts, accepted notebooks with outputs and run evidence. Use independent
copies or copy-on-write storage, never writable links to the originals.
Only the snapshot registry may receive validation outputs. Freeze the parent
run directory and original .701-state subtree read-only. Do not run even
runner status on the parent. It calls inspect_accepted and can persist changes.
Keep one active publisher and check locks and recovery markers before proceeding.

Set D = data/interim/definitive_runs, P = D/definitive-01 and
V = D/definitive-01-by-v1. In the snapshot only, overlay the reviewed
701 and 702 notebook sources, phase7_connectivity.py, phase7_downstream.py,
both amended Phase 7 documents and prospective config/definitive_execution.json.
Include the future prefix-only changes below. Preserve 700 and all earlier
sources. Archive the original 701 source notebook and modules before overlay.

A single temporary scripts/phase7/validate_definitive_01.py should support
only these two operations, under the runner lock.

1. **Inspect.** Read P/configuration.json and P/state.json and check the
   runner plan digest. Require exactly the first 48 sequence rows through
   700 VALIDATED, the original open 701 attempt, and no later execution.
   Check original attempt IDs, source and module hashes, receipt hashes,
   gate signatures and evidence. Use Runner.prepare and Runner.outputs
   for each accepted row against both plans in memory, checking equality
   to its accepted preparation and result. Check accepted review signatures.
   Never invoke invalidation or save on P. Require clean publication state.
   Authenticate all four 700 outputs with load_handoff, including benchmark,
   authority, ordered family, inputs and raw sources. Fail on any difference.
   Write only D/definitive-01-by-v1.source.json with the identities below.
   Print its SHA-256 and the reviewed code, prospective plan and amendment
   digests. Compare the checkpoint with an independently preserved copy or
   trusted earlier digest where available. Explicitly date any newly made pin.
2. **Seed once after owner approval.** Recompute and compare the reviewed
   manifest and digests. Refuse an existing V. Write V/authorization.json
   with signer, UTC time, purpose, exact pins, disclosure and scope. Include
   the manifest and authorization paths as fixed inputs for 701–703 in the
   snapshot plan before freezing V/configuration.json. Bind the reviewed
   base plan and exact allowed path additions without a circular hash.
   Initialize V using Runner.open(start=True) without Runner.run. Copy the
   first 48 row objects unchanged, their referenced attempt files with
   original relative paths and timestamps, and only their applicable
   approvals. Preserve history and the full parent approval ledger by
   hash-linked reference to P. Keep parent 701 receipts and approvals
   historical only. Leave 701, 702, 703 and 800 pending with empty attempts.
   Record parent run, state, plan, manifest and approval hashes in V.
   Recheck the 48 preparations, results and review signatures before saving
   and before any resume. Abort on drift. Never rewrite an accepted hash.

## Exact identity boundary for 701

Let A be P/<last 701 attempt ID>. Authenticate A/calibration.json and
A/observed.json against P's 701:observed and 701:randomization evidence,
including stage, session, attempt, kernel, files and signatures. Bind the
original 701:calibration approval to its original preparation. Resolve the
approved envelope under data/processed/perturbational_hypotheses/.701-state/
S/calibration/<run>/envelope.json. Require its execution_identity to equal S.
Let O be the approved observed_sha256 and C = identity("primary-checkpoint",
[S, O]). Pin the path, size and SHA-256 of S/primary.npz, C, boundary 843000
and all four array identities. Require read_state with C and exactly g, L,
active and stop. The embedded hashes alone cannot establish provenance.

Reconstruct the old cell 12 EXECUTION_SPEC_PAYLOAD from the verified original
implementation_identity (including notebook source), 700 handoff, provider
axes, raw inputs, original envelope environment, queries, null, RNG, stopping,
engineering and matching plan. Use the original source for the exact fields.
Require identity("execution", old_payload) == S. Preserve the full payload
in the manifest. Verify original implementation against the issued preparation
and archived sources. Compare scientific fields exactly to the amended run,
including axes, orientation and matching. Review the code delta affecting
scoring. Block on unverifiable source, sampling settings or observed results.

Verify historical calibration using the original make_envelope inputs and
captured host settings, canonical bytes, report and restart file via
phase7_calibration.verify_evidence. Compare the returned attestation to the
approved receipt. Preserve that evidence under S. Missing historical evidence
must be investigated, never repaired by backdating. For the new attempt
**regenerate outcome-blind calibration** under its own execution hash.
The envelope binds execution_identity and runner_operator requires fresh
files. Use the unchanged benchmark namespace and synthetic thresholds.
Historical timings cannot satisfy this gate. This creates no primary draws.

In the future supervised 701 copy, cell 12 should bind a sampling_provenance
block in the amended execution payload with parent and attempt, S, O, C,
boundary, file and array hashes, authority, historical calibration and
manifest/authorization digests. Compute E = identity("execution", payload)
with current implementation, environment and decision_policy including the
amendment digest. Keep cache, new calibration and competitive state under E.
Require fresh observed scoring in cells 31–33 to reproduce O exactly.
In cells 35–36 require the fixed approved source and read_state with C.
Validate shapes, dtypes, state, ordinary boundary, h and Bmax against the
actual observed eligibility matrix and 700 authority. Rehash before and
after reading and at closure. Never call run_primary, create a primary lock
in S, write or relabel the checkpoint, or fall back to sampling. Stop if
cell 37 fails the guarded certificate. Keep all 10,000 competitive draws
for the supported family under E and the existing sensitivities and diagnostics.

In cells 70–76 retain execution_identity E, observed_identity O and
primary_randomization.checkpoint_identity C. Include the original sampling
block, new calibration attestation and complete decision certificate.
Bind the decision evaluation to E, C, boundary, native array hashes and
certificate via the existing candidate closure digest. Recheck the manifest,
authorization and input pins before publication. In phase7_downstream.py
check_701 must independently authenticate the fixed manifest and approval,
recompute S and E and compare the immutable sampling fields. In
validate_primary_evidence derive C from S and O only for this specifically
authorized record. Otherwise retain the ordinary E and O rule. Compare
reconstructed arrays against the pinned source and recompute the certificate.
Carry both identities in upstream_701 and primary_reporting, check them on
load_702 and load_703 and through runner_publication.declarations. Require
the 702 catalog to preserve all keyed values. Keep the existing native and
runner closure verification, including the new calibration receipt.
Test wrong parent, changed prefix, substituted S/O/C/E, stale approvals,
incomplete certificate and any attempted primary scoring before adoption.

## Future operator sequence

First resolve or independently disposition the Windows shutdown failure.
Prove clean kernel launch, shutdown and receipt handling in the validation
environment. Recheck all accepted settings after any environment change.
From the snapshot root, restore the exact approved runtime variables and
use the repository interpreter. The following commands are proposed only.
Run each operation separately. Require exit 0 and the expected persisted
state after each command. A nonzero exit after apparent completion requires
inspection before any further action. Never retry publication blindly.

```powershell
$py = ".\.venv\Scripts\python.exe"
$id = "definitive-01-by-v1"
$tool = "scripts/phase7/validate_definitive_01.py"
& $py $tool inspect
# Pause for independent review and explicit scientific owner authorization.
$owner = Read-Host "Authorizing scientific owner"
$pin = Read-Host "Reviewed source manifest SHA-256"
$reason = Read-Host "Approved retrospective scope and evidence"
& $py $tool seed --sha256 $pin --by $owner --note $reason
function Show-ValidationRecord {
    & $py -m pancancer_epigenetics.execution_runner status --run $id --json
}
function Resume-ValidationRecord {
    & $py -m pancancer_epigenetics.execution_runner resume --run $id
}
function Approve-ValidationGate([string]$gate) {
    $note = Read-Host "Owner decision and reviewed evidence for $gate"
    & $py -m pancancer_epigenetics.execution_runner approve --run $id --gate $gate --by $owner --note $note
}
Show-ValidationRecord
Resume-ValidationRecord
```

Use Show-ValidationRecord before each approval. Call
`Approve-ValidationGate '701:calibration'` and substitute each exact gate
below only after the owner separately approves the displayed evidence.
Open only V/<issued attempt>/executed.ipynb. Cell numbers are one-based.
Use the repository kernel and root working directory. Never edit issued
source cells. Use temporary setup cells for environment changes and remove
them before saving.

1. **701:calibration** authorizes fresh calibration only. In a new kernel
   set PHASE7_701_RUN_CALIBRATION=1. Unset PHASE7_701_CALIBRATION_RUN_ID,
   PHASE7_701_RUN_OBSERVED, PHASE7_701_RUN_RANDOMIZATION and PHASE7_701_PUBLISH.
   Run cells 2–30 to the guard. Run Resume-ValidationRecord and inspect
   calibration.json, envelope.json, report.json, restart and resource checks.
2. **701:observed** authorizes observed reconstruction. Use a fresh kernel,
   calibration disabled, PHASE7_701_CALIBRATION_RUN_ID set to the new approved
   run directory name and PHASE7_701_RUN_OBSERVED=1. Keep the other switches
   off. Run 2–35 to the gate, then Resume-ValidationRecord. Verify observed.json
   equals O on the observed digest and check eligibility and source pins.
3. **701:randomization** must explicitly authorize only read-only evaluation
   of the fixed prefix and full competitive sensitivity. In the same kernel
   set `os.environ["PHASE7_701_RUN_RANDOMIZATION"] = "1"`. Rerun 35 through
   77 to the publication gate. Run Resume-ValidationRecord. Review
   randomization.json, the five validated candidates, closure digest,
   guarded agreement, unfinished and supported counts, competitive coverage,
   and unchanged checkpoint bytes. A lost observed kernel blocks continuation.
4. **701:publication** authorizes snapshot publication only. In that kernel
   set `os.environ["PHASE7_701_PUBLISH"] = "1"`. Rerun 77 and the appended
   closure cell. Remove temporary cells, save, then Resume-ValidationRecord.
   Check closure.json, five registered identities and accepted 701 preparation.
5. **702:execution**, **702:publication**, **703:execution** and
   **703:publication** each require owner review followed by
   Resume-ValidationRecord. The runner starts each fresh kernel only after
   both approvals for that notebook. Publication approval here precedes
   execution. Verify four 702 entries, keyed catalog and competitive context
   before 703, then three 703 entries and structure-level aggregation.
   Approve **703:review** after scientific review and run Resume-ValidationRecord.
6. **800:prepare** authorizes the newly issued 800 attempt. Set the following
   in PowerShell and use the same values in the preparation kernel. Run
   cells 2–11, then Resume-ValidationRecord and review prepare.json, the
   manifest, inputs, script hash and preparation digest.

```powershell
$env:NOTEBOOK800_EXECUTION_ID = Read-Host "Issued r800 attempt directory name"
$env:NOTEBOOK800_STAGE = "prepare"
Remove-Item Env:NOTEBOOK800_PREPARED_SHA256 -ErrorAction SilentlyContinue
```

7. **800:normalize** authorizes the following R operation only. Use the
   approved R executable and package library. Run Resume-ValidationRecord
   after successful completion and check manifest, timestamps and file hashes.

```powershell
$env:NOTEBOOK800_STAGE = "normalize"
$env:NOTEBOOK800_PREPARED_SHA256 = Read-Host "Approved preparation SHA-256"
Rscript --vanilla scripts/r/800_cptac3_tmm_logcpm.R
```

8. **800:analyze** authorizes a fresh kernel with the same execution ID and
   digest and NOTEBOOK800_STAGE=analyze. Run 2–38 and the appended closure
   cell, save and run Resume-ValidationRecord. Check the staged bundle and
   receipt. Approve **800:review** after scientific review, then run
   Resume-ValidationRecord and Show-ValidationRecord. Require 52 validated
   rows, original 48 unchanged, both historical and amended evidence chains
   and unchanged parent hashes. Retain docs/executions/definitive-01-by-v1.md
   with the disclosure and separate authorization. Any promotion beyond the
   snapshot requires a separate decision.
