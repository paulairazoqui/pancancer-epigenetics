# Definitive execution runner preflight report

## Implementation on the PR #93 baseline

The runner branch was fast-forwarded to synchronized `main` at
`ad3d6cccab60b06c9d34af348dab8950edf53e1f`. Notebook 108 now publishes
current-run identities and requires enforceable closure. Its existing cell
40 presence or size failure triggers an operator working copy with the
same native staged-manifest acquisition and verification procedure.

The runner, plan, contract, and synthetic tests are in
[`execution_runner.py`](../src/pancancer_epigenetics/execution_runner.py),
[`definitive_execution.json`](../config/definitive_execution.json),
[`DEFINITIVE_EXECUTION_RUNNER.md`](contracts/DEFINITIVE_EXECUTION_RUNNER.md),
and [`test_execution_runner.py`](../tests/test_execution_runner.py).
The plan preserves the approved order and the twelve post-execution
reviews. Successful cells report closure through a run-specific record.
Operator closure requires the issued notebook, its current-run native
checks, and matching live output identities. The runner only reads the
scientific registries and uses their newly published records.

The code fingerprint ignores saved outputs and includes local imports and
specified contracts and scripts. Native notebook code remains the
authority for scientific validity, publication, and scientific
checkpoints. Revalidation of large accepted files can take time.
An operator oversees the cross-language, calibration, benchmark and
conditional acquisition procedures. The production run has yet to be
executed.

### Focused validation on PR #93

61 tests passed across the runner, Notebook 108 publication, and the
artifact registry. The 12 runner tests cover fresh `.venv` kernels, initial
execution with mismatched historical output, review stops, interrupted
execution, resume, stale inputs and code, independent results, publication
recovery blockers, and operator receipts and retries. The static plan check
resolves 52 notebook sources against 163 registry declarations.

### Full repository suite on PR #93

561 tests passed and six skipped in 344.92 seconds. Four skips require the
configured R integration environment, and two are Notebook 603 format
variants.

### Format and production integrity

Black, Python compilation, JSON parsing, documentation links, and diff
checks passed. The runner and Notebook 108 tests used isolated workspaces.
The checkout diff against the merged baseline contains no changes to
production notebooks, registries, manifests, data, or results. The runner
changes are uncommitted on `codex/definitive-execution-runner`.

## Historical preflight result for PR #92

Runner implementation is blocked at Notebook 108's existing publication
step. Local `main` was fast-forwarded to the fetched `origin/main` at
`19ccf577f0d613d7123e8f4d7a32f7d5225e8e74` (PR #92). The uncommitted work is
on `codex/definitive-execution-runner`.

## Notebook 108 publication

[Notebook 108](../notebooks/phase1_data_acquisition_and_auditing/108_tcga_somatic_mutation_acquisition_and_audit.ipynb)
reads the sample mapping produced by 203 and uses it to build the exact-sample
mutation handoff. The notebook fingerprints the four newly written outputs in
cell 51. Cell 55 discards those observed identities for publication and passes
hard-coded shapes, byte sizes and SHA-256 values to `register_artifacts()` with
`allow_declaration_change=True`. The four digests in that cell equal the
pre-run registry digests.

| Artifact ID | Shape published by cell 55 | SHA-256 prefix |
| --- | --- | --- |
| `phase1.108.primary_file_handoff` | 9426 × 16 | `a7269a819de5` |
| `phase1.108.case_eligibility` | 9965 × 7 | `54046035290a` |
| `phase1.108.download_validation` | 9426 × 10 | `ca21c602121a` |
| `phase1.108.case_payload_status` | 9192 × 7 | `0432d0089588` |

Cell 56 prints whether the published records match the observed results.
It can print `All artifact metadata matches: False` and finish without an
exception. Notebook 450 resolves and reads all four outputs. A runner using
the required post-execution identity check would have to stop at 108 when
any regenerated identity differs. Kernel success alone cannot establish
publication closure. A runner cannot repair the publication within its
read-only registry role.

The producer needs a separately reviewed closure change that publishes
the actual validated identities, preserves its declarations and source
provenance, and raises on a failed closure. The
[artifact lifecycle policy](ARTIFACT_LIFECYCLE_POLICY.md)
describes the existing producer-owned refresh mechanism. The preflight
does not establish whether this repository's eventual production outputs
would happen to reproduce the four historical digests.

## Execution order and direct handoffs

The approved order resolves to 52 unique notebook sources.

`100–106 → 200–206 → 300–311 → 400–401 → 107–113 → 402–404, 450–451 → 500–502 → 600–603 → 700–703 → 800`

The existing validators accepted both registry schemas. The artifact registry
contains 163 declarations, including 162 outputs from 40 scheduled producers
and one tracked interpretation handoff. All 75 distinct cross-notebook
producer/consumer edges declared in the registry run forward in the approved
order. Same-notebook references are internal to producer closure.

Direct source reads also expose handoffs that a registry-only preflight
would miss. The following are material to the execution boundaries.

| Consumers | Direct handoff or prerequisite |
| --- | --- |
| 104, 106, 200 | 104 reads the 102 RNA file index. 106 reads the 105 methylation freeze bundle. 200 reads both cohort-freeze handoffs. Confirm the local GDC downloads against the canonical manifests through 103 and 106. |
| 205, 206 | 205 requires the local HM450 probe annotation from `scripts/r/export_hm450_probe_annotation.R`. 206 authenticates the 205 normalization handoff and verifies the ordered methylation probe and sample axes. |
| 304, 305, 400 | 304 and 305 consume the 302/303 modeling-cohort and expression handoffs. 400 also reads the current tumor robustness evidence from 206. |
| 401 | 401 reads the tracked Phase 2 classifications and the current 400 correspondence and arm handoffs. The workflow requires a review of whether the tracked classifications still apply to the rebuilt 205/206 programs before use. Component labels alone cannot establish applicability. |
| 109, 600, 603 | 109 audits the fixed CTRP and PRISM source files and validates its persisted raw-registry entries. 600 and 603 use the audited external pharmacogenomic interfaces. |
| 111–113 | 111 audits locally acquired files against GDC manifests and can query the GDC files API if its association snapshot is missing. 112 verifies the 111 audit summary and associated CSV digests. 113 uses the 111 and 112 evidence, the approved source-provenance inputs and the registered 400 shared-gene universe. |
| 800 | 800 verifies the 113 four-file publication, the current 400/401 reference, the 205 expression and ordered axes, and the 204 descriptive covariates. Its output is local receipt evidence. |

The [workflow's 110/113 reconstruction example](workflow.md#authorized-reconstruction-of-notebooks-110-and-113)
places 113 before 401. The inspected sources support the actual constraints
`400 → 113` and `401 → 110`. No 113 read was found in 401. The approved
ordering above is recorded as supplied.

The twelve requested post-execution reviews are after 106, 203, 206, 302,
311, 401, 113, 451, 502, 603, 703 and 800. They are additional to the
existing owner decisions and authorization controls below.

## Existing execution and closure controls

| Notebook | Procedure and technical closure |
| --- | --- |
| 202 | Cell 17 automatically reuses the canonical file-QC CSV if present and checks it against the registered identity. For a fresh definitive attempt the operator must park any pre-run CSV and both existing platform checkpoint files outside the active paths before launching. Keep same-attempt checkpoints for compatible restart. The notebook checks platform, dimensions, ordered processed file IDs and count bounds. Reuse across interrupted attempts also requires continuing identity of code, payloads, inventory and probe axis. Closure refreshes all four registered files. |
| 203–206 | Use each existing `PANCANCER_REBUILD_<number>=1` authorization. The shared journal checks and recovery are part of the existing authorized producer restart. Verify the complete registered sets and the required ancillary outputs. 204 requires the registered demographic snapshot. |
| 205 | Set `PANCANCER_RSCRIPT` to the approved R 4.3.1 executable and set `R_LIBS_USER` when needed. The Python cell calls the normalization script synchronously and authenticates its manifest-pinned R receipt. At the candidate gate, keep the kernel alive. The owner decision binds `evidence_sha256`, `approved_by` and a reason and disposition per pair fingerprint. Set `PANCANCER_205_SEX_DECISION` inside that kernel, remove the temporary setting cell, then run from the decision application cell through publication. A fresh kernel can reconstruct evidence and reuse the decision only when its digest and pair fingerprints match. Verify the eleven registry identities and the ancillary normalization and probe files. |
| 300–311 | Set `PANCANCER_REBUILD_PHASE3=1` for the ten registered producers. 304 and 305 have no registry closure. When a producer has an interrupted journal, use the existing authorized producer restart and wait for verified publication before any consumer. |
| 110, 113 | 110 uses `AUTHORIZE_PROGRAM_REBUILD` and verifies seven registered outputs. 113 uses `AUTHORIZE_SOURCE_BUNDLE_PUBLICATION` and verifies its three CSVs against the locally published manifest, which is written last. Resolve an interrupted `.113-publication` before another attempt. Neither approval changes CPTAC-3 readiness. |
| 700 | The owner separately enables the current outcome-blind benchmark and authorizes publication through the existing `RUN_OUTCOME_BLIND_BENCHMARK` and `AUTHORIZE_700_PUBLICATION` controls. The verified benchmark report and matching specification are part of the four-output closure. |
| 701 | Authorize new outcome-blind calibration with `PHASE7_701_RUN_CALIBRATION=1`. For observed execution, use compatible verified calibration evidence via `PHASE7_701_CALIBRATION_RUN_ID` and authorize `PHASE7_701_RUN_OBSERVED=1`. Randomization and stable publication separately require `PHASE7_701_RUN_RANDOMIZATION=1` and `PHASE7_701_PUBLISH=1`. Preserve the native checkpoint checks. Require validated schema-v2 closure and all five published identities. |
| 702, 703 | Each notebook uses `PHASE7_<number>_RUN=1` and `PHASE7_<number>_PUBLISH=1`. Require verified four- and three-output bundles, respectively. |
| 800 | Obtain separate owner decisions for prepare, normalize and analyze. With a fresh `NOTEBOOK800_EXECUTION_ID`, set `NOTEBOOK800_STAGE=prepare` and run cells 2–11. Pin the printed preparation digest in `NOTEBOOK800_PREPARED_SHA256`. With the same ID and digest, run `Rscript --vanilla scripts/r/800_cptac3_tmm_logcpm.R` at stage `normalize`. At stage `analyze`, start a fresh kernel and run cells 2–38. Require the final receipt and its authenticated preparation, R completion and lineage evidence under the same execution ID. |

Phase 7 consumers must observe clear publication recovery paths. The
[publication contract](contracts/phase7/PHASE7_PUBLICATION.md) specifies
journal inspection and explicit rollback authorization. The existing
publishers retain previous bytes and allow equivalent-output retention where
their contracts permit it. Those paths can support recovery without making
prior output bytes a first-run prerequisite.

## Synthetic compatibility and blocker check

Two small synthetic notebooks exercised successive fresh Python kernels
under the repository's `.venv` with `nbclient` 0.11.0 and `nbformat` 5.10.4.
The first produced a temporary CSV. The second read it and verified the
absence of the first kernel's local variable. Both kernels shut down and
the probe exited successfully outside the Windows sandbox. Sandboxed
probes encountered launcher startup or shutdown errors. A temporary
registry accepted the pinned Notebook 108 digest with a same-size
synthetic candidate and the repository's identity verifier returned
`sha256_mismatch`.

## Focused repository tests

271 passed and four skipped in the registry, reconstruction, Notebook
110/113 publication and Notebook 800 tests.

## Complete repository test suite

`python -m pytest -q -p no:cacheprovider -rs tests` reported 521 passed
and six skipped. Four skips require a configured R environment. Two are
Notebook 603 format-specific skips.

## Production integrity

This report is the only deliverable added. Runner code, execution config,
CLI contract and runner regression tests are pending the producer closure
decision. No production notebook, benchmark, calibration or inference was
executed. There are no task changes to notebook sources, saved outputs,
registries, scientific artifacts or checkpoints.
