## Prospective registered interfaces for Notebooks 702 and 703

This interface clarifies implementation and closure under the Phase 7 Analysis
Contract and the Notebook 701 calibration amendment. It authorizes no analysis
or publication. The governing Phase 7 contract retains its approved fingerprint.

Notebook 702 authenticates the registered Notebook 701 primary CSV, sensitivity
and diagnostic Parquet files, analysis metadata, and Notebook 110 compound
annotation CSV. It checks Notebook 701's validated schema-v2 closure and
execution fingerprint, including its program and perturbagen axes, ordered
primary family, output identities, upstream declarations and completed
calibration attestation. Notebook 701 authenticates its run-scoped calibration
files. Its downstream consumers use the attestation in the authenticated
analysis metadata. The registered lineage table's declaration and identity
are checked through that metadata because Notebook 702 consumes no lineage
table values. Notebook 401 program definitions are inherited through Notebook
701. Notebook 702 uses round-trip CSV parsing with explicit identifier and
empty-field handling.

Notebook 702 publishes schema-v2 analysis metadata with these consumer fields:

- Producer notebook path, validated closure, governing contract and calibration
  amendment identities, and implementation fingerprints.
- Program and perturbagen axes and the ordered primary family, inclusive of
  the program-major order, exact keys and family fingerprint.
- Exact consumed registry entries and the verified Notebook 701 execution,
  program specifications, observed identity and calibration attestation.
- Noncircular identities for the structure map, structure summary and primary
  catalog, each with canonical path, dimensions, byte size and SHA-256. The
  metadata JSON's own identity is recorded in the registry.
- Execution identity computed with the Notebook 701 canonical JSON fingerprint
  convention and the domain `execution-702`. Its payload excludes
  `execution_identity`, `output_identities` and `artifact_disposition`.
  The corresponding Notebook 703 domain is `execution-703`.

Notebook 703 authenticates the four registered Notebook 702 outputs and the
Notebook 110 annotation. It uses the registered Notebook 701 metadata JSON to
verify the inherited execution and family, and checks current declarations of
the analytical inputs via their registry entries. It verifies exact program ×
perturbagen and program × structure keys, chemical classifications and
membership linkage before joining annotations.

### Descriptive availability and schemas

The structure summary retains the median, minimum, maximum, quartiles,
dispersion and direction of available finite perturbagen scores. Its new
`n_available_pert_ids` field provides the numerical denominator alongside
total `n_pert_ids`. The catalog mirrors this count as
`structure_n_available_pert_ids`. Finite scores from coverage-limited
perturbagens remain available for description with their inherited
`NOT_EVALUABLE` status. No available values yields missing numerical summaries
and `NOT_EVALUABLE` direction. `SINGLETON` direction refers to one available
value. Quartiles and IQR require two or more available values. The catalog
retains the raw and oriented base-sensitivity scores and evaluability, and
the nullable competitive sensitivity evaluability alongside the existing
competitive fields. The inherited primary columns retain exact keyed equality.

The mechanism summary counts each resolved exact structure once per program
× provider MoA, including SMILES aliases resolved to a unique full InChIKey.
`n_unique_structures` measures mapped membership and
`structure_evaluable_count` measures availability of finite structure medians.
The latter is the direction-fraction denominator. The within-structure
heterogeneity JSON adds `n_available_pert_ids` so that the numerical
denominator is visible at both levels. Perturbagen membership includes the
complete annotated set, including unresolved-only contexts, with unresolved
members also listed explicitly. Normalized provider source-row correspondence
is retained in the annotation map. A provider handoff with all MoAs missing
still produces the annotation relations and a typed, empty mechanism summary.

### Closure and lifecycle

`PHASE7_702_RUN=1` and `PHASE7_703_RUN=1` allow their respective analyses.
Each producer has its own separate publish opt-in, `PHASE7_702_PUBLISH=1`
or `PHASE7_703_PUBLISH=1`. A successful candidate validation has a distinct
status from publication. Notebook 703 uses the verified registry and files.

A publication transaction authenticates and archives the prior producer
bundle and registry evidence, stages and independently rereads the proposed
bundle, then refreshes the staged registry. It reauthenticates inputs and
commits the registry after the files. Individual replacement exposes an
interruption window. Controlled failures restore the authenticated prior
files, and unsuccessful restoration leaves evidence and blocks retries.

A historical map may retain its bytes and declaration when its authenticated
schema and keyed content match the candidate and the prior metadata
demonstrates the applicability of its direct source declarations. Equality
can accommodate serialization differences. Without that evidence the map
is a candidate for reconstruction under a separately authorized run. The
other registered downstream outputs are prospective reconstruction
candidates. The registered IDs and canonical paths are retained.

During verified publication, Notebook 702 adds the Notebook 701 metadata
dependency to its structure summary and catalog. Its metadata declares all
consumed inputs and its three table outputs. Notebook 703 adds the Notebook
702 metadata dependency to the mechanism summary. Its metadata declares all
consumed inputs, including the compact Notebook 701 metadata, and its two
table outputs. The map dependencies are retained.
