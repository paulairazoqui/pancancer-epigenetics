# Phase 7 publication and recovery

Run the four producers in order, 700 → 701 → 702 → 703. Each notebook
requires its existing execution and publication approvals. Notebook 700
requires a complete and authenticated outcome-blind benchmark. Notebook 701 uses its
separate calibration and inference controls and its authenticated run
state. Resolve checkpoint compatibility separately from stable artifact
publication.

Authenticate the scientific contract, execution specification, and applicable
calibration evidence. Check timing evidence for measurement validity and
consistency and verify compliance with the memory and storage limits.
Execution duration does not determine publication eligibility.

Each producer checks the registry declarations against its approved output
set. Publication may advance a legacy dependency list to the corresponding
already approved prospective list. The publisher reauthenticates current
upstream inputs, stages the entire candidate bundle, verifies its reread
and prepares the complete registry update. It verifies final on-disk bytes
and rechecks inputs before replacing the registry. It then reloads the
registry and verifies all published identities.

The history directory for each producer stores the prior registry and
available prior files. The historical manifest records each output as
authenticated, absent, or identity-mismatched and records the observed
size and SHA-256 of available files. Older history directories may contain
an authenticated complete snapshot without a manifest. Historical maps
and Notebook 701 diagnostics are eligible for byte preservation only under
their existing semantic equality and provenance requirements.

## Interrupted publication

Individual file replacements create an interruption window. While a
producer recovery directory is present, its publisher and its Phase 7
consumers block. The recovery directory for Notebook N is
`.N-publication-recovery` under the perturbational hypotheses output
directory. The journal and backup files are needed until rollback or
verified closure completes.

A controlled failure restores the prior registry and attempted destinations,
including original absence and previously mismatched bytes. If rollback fails
or the process stops after the journal is prepared, retain both the recovery
directory and the publication history. Review `state.json`,
`candidate-identities.json`, `candidate-registry.json`, and `previous/` before
explicitly authorizing recovery. The recovery function rolls back to the
recorded baseline even if the registry was replaced before the interruption.
It rejects a registry or destination that matches neither recorded state.

```python
from pancancer_epigenetics.phase7_publication import recover_publication
from pancancer_epigenetics.utils.paths import Paths

recover_publication(
    700,  # Use the affected producer number.
    authorized=True,
    root=Paths.root,
    registry_path=Paths.artifact_registry,
    raw_registry_path=Paths.raw_data_registry,
)
```

If no prepared journal is available, retain the directory and review the
files, registry snapshot and any older recovery evidence before clearing
the marker. Older Notebook 700 transactions may also leave
`.700-publication-registry` next to the registry. Review these older
transactions against their original backup layout. If live bytes or recovery
evidence cannot be reconciled, keep the marker and resolve the discrepancy
before starting a new publication.
