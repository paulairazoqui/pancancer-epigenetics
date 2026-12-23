# Pan-Cancer Epigenetics: Operational Workflow (v3.2)

This workflow describes the operational sequence for the roadmap v3.2 framework. Provenance, release names, and canonical source filenames are maintained in `config/raw_data_registry.json`; repository paths are maintained in `config/paths.yaml`.

The notebooks rebuilt from the corrected 712-model cohort extend through
Notebook 450. Completed runs described below for Notebook 451 and later phases
used the previous Phase 4 inputs. Some entries in
`config/artifact_registry.json` still describe the previous artifacts. Their
shapes and fingerprints need to be verified against the rebuilt files before
use in notebooks that check artifact identity.

## Phase 0 — Infrastructure and Reproducibility

**Status:** completed.

- **Objective:** maintain an auditable, reproducible repository environment.
- **Primary inputs:** repository configuration, environment definitions, and provenance records.
- **Primary outputs:** version-controlled conventions, source manifests, and reproducible data-tier structure.
- **Handoff:** downstream notebooks consume immutable raw data and reproducible interim layers.

## Phase 1 — Data Acquisition and Auditing

**Status:** implemented for currently used inputs; notebooks 107 — DepMap RNAi Acquisition and Audit and 108 — TCGA Somatic Mutation Acquisition and Audit are complete, with their required downstream handoffs frozen.

- **Objective:** inventory, freeze, download, and audit source data required by the implemented or prespecified analysis.
- **Notebook series:** `100_dataset_inventory`, `101_raw_file_audit`, `102_tcga_rnaseq_cohort_freeze`, `103_tcga_rnaseq_download_validation`, `104_tcga_methylation_coverage_assessment`, `105_tcga_methylation_cohort_freeze`, `106_tcga_methylation_download_validation`, `107_depmap_rnai_acquisition_and_audit`, and `108_tcga_somatic_mutation_acquisition_and_audit`.
- **Primary inputs:** source datasets, manifests, and `config/raw_data_registry.json`.
- **Primary outputs:** audited source inventory, frozen TCGA RNA-seq and methylation cohorts, download-validation records, RNAi handoffs, coverage summaries, and the frozen exact-sample TCGA/GDC somatic-mutation resource mapping used by notebook 450.
- **Boundary / handoff:** mutation resources require one prespecified caller/workflow identity and explicit case/sample mapping; mutation calls from different pipelines must not be naively combined. Future CTRP, PRISM, LINCS, drug–target knowledgebase, or other resources require their own acquisition and audit work when needed.

### Authorized reconstruction of Notebooks 110 and 113

Run **400 → 113 → 401 → 110 → 402**. Notebook 113 uses the authenticated
Notebook 400 shared-gene universe. Notebook 110 uses the authenticated
Notebook 401 consensus catalog and weights.

Publication is disabled by default. Set `AUTHORIZE_SOURCE_BUNDLE_PUBLICATION`
in Notebook 113 or `AUTHORIZE_PROGRAM_REBUILD` in Notebook 110 when authorizing
the respective replacement. Both notebooks can reconstruct their complete
handoffs from current authenticated inputs when previous files are missing,
stale or incomplete. Notebook 113 verifies the three local CSVs and publishes
the manifest last. Notebook 110 verifies all seven registered outputs and
publishes the refreshed artifact registry last.

After a controlled failure, rerun after correcting the cause. After an
interruption, verify the bundle before downstream use. If Notebook 113 leaves
a `.113-publication` directory, confirm the publisher has stopped, inspect
the temporary recovery copies, and clear the directory after recovery before
rerunning the authorized reconstruction. For Notebook 110, rerun the
authorized reconstruction to restore agreement between the seven outputs
and the registry.

## Phase 2 — Independent Tumor Discovery

**Status:** **CLOSED / FROZEN**.

- **Objective:** discover candidate cross-omic programs in TCGA primary tumors.
- **Notebook series:** `200_tcga_multiomic_candidate_cohort_construction`, `201_tcga_rnaseq_quality_control`, `202_tcga_methylation_quality_control`, `203_tcga_multiomic_integration`, `204_tcga_confounder_assessment`, `205_tcga_epigenetic_transcriptomic_program_discovery`, and `206_tcga_tumor_program_robustness`.
- **Primary inputs:** frozen TCGA primary-tumor RNA-seq and DNA-methylation layers.
- **Primary outputs:** the frozen 9,965-case cohort and 13 retained candidate cross-omic programs after robustness assessment, stored under `data/processed/tumor_programs`.
- **Boundary / handoff:** tumor candidates are frozen before cross-system comparison. This phase is independent of cell-line discovery and reopens only for a concrete identified problem. There is no notebook 207.

### Definitive reconstruction of Notebooks 203 and 204

Finish the upstream TCGA cohort freezes and QC producers before starting 203.
Set `PANCANCER_REBUILD_203=1` in the environment that launches the Notebook 203
kernel, then use **Restart Kernel and Run All**. Wait for all eight registry
entries to be refreshed and verified. Then set `PANCANCER_REBUILD_204=1` in the
environment for the Notebook 204 kernel and use **Restart Kernel and Run All**.
Notebook 204 uses the registered 203 handoff and the local demographic snapshot.
It completes after verifying its single refreshed registry entry.

Run these producers and their consumers sequentially. Allow disk space for
the candidates alongside any previous outputs, and close processes holding
the output files open before publication. Each run uses new candidate paths
and clears abandoned staging directories for the same producer.
During publication the notebook moves existing files into temporary recovery
locations and promotes the validated candidates. If the kernel stops during
publication, restart the same authorized notebook to recover the interrupted
transaction and reconstruct the bundle. Continue downstream after the registry
verification message. Temporary recovery copies are removed after verification.

### Definitive reconstruction of Notebooks 205 and 206

Run 205 after the current 203 and 204 bundles have been published and verified.
Set `PANCANCER_REBUILD_205=1` in the kernel launch environment. Set
`PANCANCER_RSCRIPT` to the absolute path to R 4.3.1's `Rscript` and, for a
separate package library, set `R_LIBS_USER` to that library. The child process
requires Bioconductor 3.18, edgeR 4.0.16, rhdf5 2.46.1, and the `BiocManager`,
`digest`, and `jsonlite` namespaces. The local
`data/interim/metadata/illumina_hm450_ilmn12_hg19_probe_annotation.csv`
must be available from `scripts/r/export_hm450_probe_annotation.R`.

Use **Restart Kernel and Run All**. Python verifies the staged counts and
ordered axes, pins the exchange manifest by SHA-256, and calls
`Rscript --vanilla` synchronously with the manifest path, digest, and receipt
destination. R verifies the exchange, applies the specified edgeR TMM/log-CPM
procedure, checks the staged outputs, and returns their identities and
actual session information. Python verifies the receipt before opening
the float64 genes-by-samples expression candidate.

The first run stops after the matched sex-at-birth sensitivity assessment
unless an owner-approved decision identifies the current evidence. The gate
displays the digest and current pair fingerprints. Review the matched
project correlations and summaries, HM450 chromosome enrichment,
within-project sex-effect results, and corresponding oriented component
identities. Historically `CROSS_OMIC_PAIR_01` identified `RNA_IC158` /
`METH_IC152` and was excluded for strong methylation association with
sex-at-birth and marked attenuation. Its published matched comparison
covered 24 projects and 5,997 samples. The median absolute correlation
fell from 0.612484 to 0.102236, retaining 0.166921 of the matched baseline.
The sequential labels and descriptive results do not establish a criterion
for the current run.

The project owner must approve a disposition and rationale for each
current pair. In the approval JSON, use `schema_version` (integer 1),
`evidence_sha256` (the displayed digest), `approved_by` (the owner), and
`dispositions` (an object keyed by the displayed `pair_sha256` fingerprints).
Each disposition has a nonempty `reason` and a `status` of
`retained_after_sex_sensitivity` or `excluded_sex_at_birth_sensitive`.

1. Keep the Notebook 205 kernel active at the scientific-review stop. Its
   fitted models, evidence and staged files remain available during review.
2. In a temporary code cell immediately above **Apply the approved decision
   to matched sex-sensitivity evidence**, set the approval path in the active
   kernel. Use the absolute path to the owner-approved JSON document.

   ```python
   import os

   os.environ["PANCANCER_205_SEX_DECISION"] = r"C:\path\to\approved-decision.json"
   ```

   Run only the temporary cell, then remove it.
3. Select **Apply the approved decision to matched sex-sensitivity evidence**
   and run that cell and all cells below it. The gate checks the exact
   evidence and fingerprints from the active kernel and rechecks upstream
   registry identities before targeted NMF. Publication rechecks the upstream
   identities and authenticates the staged files. This continuation reuses
   the staged TMM and M-values and the fitted PCA and ICA models.

If the previous kernel is unavailable, set `PANCANCER_205_SEX_DECISION` in the
new kernel's launch environment along with the rebuild and R settings, then
use **Restart Kernel and Run All**. The gate rejects the approval if the
reconstructed evidence or fingerprints differ. Submit the new evidence for
review in that case.

With a valid approval, 205 completes targeted NMF and publishes eleven
registered outputs plus the filtered count HDF5, TMM factors, actual R
session, M-value NPY, and ordered M-value probe-axis CSV.

After 205 reports eleven verified registry entries, set
`PANCANCER_REBUILD_206=1` for the 206 kernel and use **Restart Kernel and Run
All**. Notebook 206 verifies the current 205 handoff and the ordered M-value
sample and probe axes before using the approved catalog to evaluate
robustness. It publishes two registered artifacts and six verified
diagnostic tables. Both notebooks use the same recovery procedure as 203 and
204. If publication is interrupted, restart the affected authorized
producer before proceeding downstream. Previous bundles may be absent,
incomplete, or stale.

The interpretation manifest used by Notebooks 401 and 700 describes the
previous 13 retained tumor arms and their reviewed families. Before using
it with a rebuilt catalog, review the correspondence of the underlying
programs and the applicability of the approved classifications. A reused
pair or component label alone does not establish that correspondence.

#### Storage and memory

The baseline 9,965-sample cohort and 18,123 filtered genes require about
0.67 GiB for the uint32 counts and 1.35 GiB for one float64 R matrix.
Counts and log-CPM can coexist during edgeR calculation, so two double
matrices alone use about 2.69 GiB before R and edgeR workspace. Python's
float32 RNA expression array holds about 0.67 GiB. Its 9,965 × 5,000 RNA
and 8,345 × 10,000 HM450 feature arrays hold about 0.19 GiB and 0.31 GiB
per copy. PCA, ICA and NMF also allocate centering, solver and factorization
workspace. The baseline 22,156 × 9,965 float32 M-value NPY is about 0.82 GiB
and is built and read in bounded blocks. Keep disk space for the staged
bundle alongside any existing files. These are calculated array sizes.
Peak memory and runtime depend on the actual run and library behavior.

## Phase 3 — Independent Cell-Line Discovery

**Status:** **CLOSED**.

- **Objective:** independently discover latent transcriptomic programs in cancer cell models.
- **Notebook series:** `300_cross_dataset_overlap_analysis`, `301_identifier_landscape_and_harmonization_strategy`, `302_integrated_modeling_cohort_construction`, `303_expression_matrix_integration`, `304_expression_quality_control_and_variability_assessment`, `305_global_transcriptomic_structure_analysis`, `306_gdsc_pharmacology_integration`, `307_pharmacological_phenotype_framework`, `308_model_level_transcriptome_phenotype_integration`, `309_phenotype_sensitivity_analysis`, `310_program_discovery`, and `311_program_robustness`.
- **Primary inputs:** DepMap and GDSC data with provenance defined in `config/raw_data_registry.json`. The previous corrected run yielded 712 models.
- **Primary outputs:** independently discovered cell-line program representations, internal robustness results, and frozen candidate-program outputs under `data/processed/cellline_programs`.
- **Boundary / handoff:** the sequence is transcriptomic representation discovery → representation freeze → pharmacogenomic phenotype association → internal robustness. Latent-program extraction in notebook 310 is phenotype-independent; the phenotype did not select the latent programs. The frozen cell-line candidates enter Phase 4 without being refit to tumor candidates.

### Authorized Phase 3 reconstruction

Set `PANCANCER_REBUILD_PHASE3=1` in the environment that launches the
notebook kernels and use **Restart Kernel and Run All** for each producer.
Run 300–311 in notebook order and wait for each producer's
`Registered ... verified artifacts.` message before continuing.
Notebooks 304 and 305 authenticate the current 302 and 303 handoffs.
Notebook 304 writes two local QC diagnostics, and 305 displays its diagnostics
in the notebook. Neither has a registry closure.

The authorization covers only the Phase 3 registered producers
(300–303 and 306–311). Use the audited local DepMap Public 24Q4 and
GDSC2 source snapshots. If input authentication fails, resolve the input's
provenance or rerun its authorized producer before continuing. Each producer
stages and checks its complete candidate bundle, promotes it, and refreshes
its own registry entries. Notebook 302 publishes its coverage and retention
tables in the same bundle as the modeling cohort. Run Notebook 107 only
after the 302 closure when its RNAi cohort audit is scheduled.

Existing outputs may be absent, incomplete, or differ from their previous
registry entries. Keep them in place. If publication is interrupted, stop
downstream work and restart the affected producer with the same authorization.
Its journal restores the previous files and registry entries if closure did
not finish, or clears temporary recovery copies if closure finished. The
restarted notebook then builds a fresh candidate bundle.

Notebook 311 evaluates the candidates selected by the current Notebook 310
run, including an empty result when no program passes the existing FDR
criterion. Review correspondence to historical program interpretations before
using the rebuilt handoffs downstream.

## Phase 4 — Cross-System Comparison and Consensus

**Status:** **CLOSED / FROZEN — notebooks 400–404 complete**.

- **Objective:** compare the separately frozen tumor and cell-line candidates across systems, construct consensus transcriptomic representations only for supported correspondence events, and characterize those frozen representations without downstream redefinition.
- **Notebook series:** `400` Cross-System Program Comparison; `401` Consensus Program Construction; `402` Cross-Lineage Robustness; `403` Epigenetic Regulator Enrichment; and `404` Program Annotation.
- **Primary inputs:** frozen outputs from `data/processed/tumor_programs` and `data/processed/cellline_programs`, followed by the frozen cross-system correspondence and consensus artifacts under `data/processed/consensus_programs`.
- **Primary outputs:** cross-system comparison results; two candidate cross-system transcriptomic consensus representations over 2,388 shared genes with tumor-side methylation context; lineage-aware robustness summaries; epigenetic-regulator enrichment results; and prespecified biological annotations under `data/processed/consensus_programs`.
- **Boundary / handoff:** Phase 4 reopens only for a concrete identified problem. Downstream characterization cannot redefine, rescue, exclude, reweight, reorient, or rename the frozen consensus programs.

## Phase 4B — Secondary Molecular Context Characterization

**Status:** **Notebook 450 rebuilt. Notebook 451 pending re-execution with the current inputs.**

- **Objective:** characterize frozen program representations through somatic genomic context and locus-level methylation-expression relationships without reopening discovery.
- **Notebook series:** `450` Secondary Genomic Context Characterization and `451` Locus-Level Methylation–Expression Characterization.
- **Primary inputs:** frozen Phase 4 programs; the audited and frozen TCGA/GDC somatic-mutation handoff from notebook 108; frozen TCGA methylation and RNA-seq data; and prespecified CpG-to-gene and promoter/regulatory annotations for notebook 451.
- **Primary outputs:** the rebuilt Notebook 450 exports `450_primary_gene_program_associations.csv` with all 8,898 primary tests and their available recurrence, sensitivity, and exploratory burden diagnostics. The previous Notebook 451 execution produced CpG–gene annotation/eligibility, primary, within-project, leave-one-project-out, sensitivity, locus-level evidence, and analysis-metadata artifacts; all seven are registered as `phase4b.451.*` artifacts.
- **Genomic boundary:** notebook 450 uses somatic mutations as secondary characterization, not rediscovery. Primary inference is project-adjusted and recurrence requires prespecified cross-project directional and leave-one-project-out support. Conventional TMB is not reported because a defensible sample-comparable callable-territory denominator is unavailable. The focal-excluded background observed-variant-burden analysis is exploratory and does not redefine primary significance, recurrence, or sensitivity stability. Copy-number analysis remains outside this block unless separately justified before implementation.
- **Methylation-expression boundary:** inverse promoter methylation-expression associations may be described as compatible with epigenetic regulation but not as mechanistic proof. TCGA tumors are not assigned resistant/sensitive labels for this analysis. Platform coverage, annotation uncertainty, purity, and other applicable confounders remain explicit.
- **Freeze boundary:** Phase 4B cannot modify frozen Phase 4 objects. Positive, negative, lineage-specific, heterogeneous, or non-recurrent outcomes are all valid. Publication is optional; the analysis may remain a documented project result if it does not strengthen a manuscript.

## Phase 5 — Functional Vulnerabilities

**Status:** **CLOSED / FROZEN — notebooks 500–502 complete**.

- **Objective:** evaluate computational associations between consensus programs and functional dependencies while preserving platform-specific evidence and interpretation boundaries.
- **Notebook series:** `500` CRISPR Associations; `501` RNAi Associations; `502` Integrated Vulnerability Mapping. All three analytical notebooks are complete.
- **Primary inputs:** frozen Phase 4 consensus programs; DepMap Public 24Q4 CRISPR gene effect; and the distinct historical DEMETER2 v5 RNAi resource combining Achilles, DRIVE, and Marcotte through the frozen notebook-107 handoff.
- **Primary outputs:** platform-specific CRISPR and RNAi program–dependency association layers, lineage-aware contextual summaries, RNAi prespecified sensitivities, and a platform-aware integrated program × gene evidence map under `data/processed/functional_vulnerabilities`, with the cross-platform gene map under `data/interim/dependencies`.
- **CRISPR evidence (500):** The primary screen adjusts for cell-line lineage using fixed effects and HC3 standard errors. Benjamini–Hochberg correction covers the full eligible program × gene test family. Associations that pass the global FDR threshold and have a negative lineage-adjusted coefficient form the putative vulnerability subset. Within-lineage consistency, effect heterogeneity, and recurrence across programs provide descriptive context.
- **Platform boundary:** CRISPR and RNAi retain separate dependency scales, primary eligibility criteria, FDR families, coverage properties, and model composition. Notebook 502 does not pool dependency scores or regression coefficients, combine p/q values, impose a common post-hoc coverage threshold, recalculate joint cross-platform FDR, or construct a composite vulnerability score or ranking.
- **Concordance boundary:** cross-platform agreement is complementary computational evidence rather than independent validation because biological context and cell-line populations overlap. Single-platform and directionally discordant findings remain valid platform-specific observations and are not discarded or resolved through post-hoc platform preference.
- **Lineage / sensitivity boundary:** lineage-aware summaries and RNAi source-adjusted or ≥90% coverage analyses remain descriptive or sensitivity context only. They do not redefine platform-specific primary significance, eligibility, or cross-platform comparability.
- **Repository handoff:** the Phase 5 derived artifacts are machine-readably registered with frozen identity and lineage in `config/artifact_registry.json`. Downstream phases consume these frozen evidence layers without redefining their platform-specific eligibility, significance, or comparability rules.

## Phase 6 — Pharmacogenomic Contexts and Explainable Modeling (XAI)

**Status:** **COMPLETE UNDER FROZEN SPECIFICATIONS — notebooks 600–603 implemented and executed.**

- **Objective:** characterize resistance-like pharmacogenomic contexts associated with frozen consensus programs and perform lineage-aware explainable predictive modeling as the explicit XAI component of the project.
- **Notebook series:** `600` Program–Drug Associations; `601` Explainable Predictive Modeling; `602` SHAP Attribution and Stability Analysis; `603` Cross-Screen Replication.
- **Primary inputs:** frozen Phase 4 consensus programs and the audited GDSC, CTRP, and PRISM pharmacogenomic interfaces. GDSC is developmental/internal; CTRP and PRISM are reserved as external cross-screen resources.
- **Notebook 600 completion:** 281 GDSC drugs satisfied the frozen `20 / 3 / 100` lineage-support rule. The complete developmental/internal primary family contained 843 lineage-adjusted program–drug tests with joint Benjamini–Hochberg FDR control. Stable notebook-600 score, mapping, eligibility, resource-specific analysis-universe, association, and metadata handoffs are registered in `config/artifact_registry.json`.
- **Notebook 601 completion:** all 281 eligible GDSC drugs were evaluated independently with the frozen lineage-only baseline and fixed lineage-plus-three-program linear model under `5-fold lineage-stratified cross-validation × 5 repeats`, seed `601`, using identical held-out partitions for both models. The primary criterion was incremental out-of-fold `R²` beyond lineage. No feature selection, hyperparameter tuning, model-family search, post-performance threshold change, or drug rescue was used.
- **Predictive-validity handoff:** 125/281 drugs satisfy all three prospectively frozen internal predictive-validity criteria for subsequent primary program-level SHAP interpretation. Passing this gate establishes attribution eligibility only; failure remains a valid result and passing does not establish biological importance, mechanism, external reproducibility, clinical predictiveness, or therapeutic relevance.
- **Secondary unseen-lineage stress test:** notebook 601 also completed 2,961 drug × held-out-lineage evaluations. Relative performance versus the training-derived intercept-only comparator was often improved, while absolute unseen-lineage prediction remained weak overall. This analysis is descriptive only and cannot rescue or exclude drugs from the primary gate.
- **Repository handoff:** notebook-601 partitions, out-of-fold predictions, fold-specific primary-model parameters, fold-level lineage effects, repeat-level performance, LOLO performance, integrated drug-level results, and analysis metadata are registered as frozen `phase6.601.*` artifacts under `data/processed/pharmacogenomic_contexts`. Notebook 602 consumes those fitted-state handoffs without refitting; its stable held-out attribution, repeat-, lineage-, drug-program-, program-block-, biological-context, and analysis-metadata interfaces are registered as frozen `phase6.602.*` artifacts under `data/processed/pharmacogenomic_contexts`.
- **Notebook 602 boundary:** completed under the attribution specification prospectively frozen on 2026-09-21. Primary attribution remained restricted to the 125 notebook-601 `shap_eligible` drugs and consumed persisted notebook-601 OOF predictions and fitted-state handoffs without refitting. Exact interventional linear SHAP reconstructed persisted predictions to numerical precision; repeat-level magnitude, coefficient-direction stability, pooled-versus-lineage-balanced summaries, program-block versus lineage attribution, and frozen biological contextualization were retained as descriptive model-behavior evidence. Attribution remains program-level; downstream gene/pathway mapping is biological contextualization rather than gene-level SHAP evidence.
- **Notebook 603 completion:** the cross-screen replication specification was prospectively frozen on 2026-09-22 before CTRP/PRISM replication-result inspection. Primary replication remained restricted to frozen notebook-600 GDSC FDR-controlled hypotheses with frozen exact-compound matching and external eligibility. Of 177 primary evaluable external hypotheses, 33/79 CTRP and 4/98 PRISM hypotheses met the frozen screen-level rule. Four CTRP replications also received prespecified non-overlapping-model corroboration; none of the 40 hypotheses evaluable in both screens replicated in both. Notebook-601 and notebook-602 evidence was appended only after replication statuses were fixed and did not define, rescue, or downgrade replication.
- **XAI boundary:** SHAP and related feature-attribution methods explain model behavior. They do not establish causal mechanisms, validated biomarkers, therapeutic targets, clinical prediction, or therapeutic efficacy. Attribution remains interpretable only within the reported predictive-validity and evaluation boundaries.

## Phase 7 — Perturbational Hypotheses

**Status:** the 48 accepted notebooks in `definitive-01` end at 700. The complementary record contains 701–703 and 800. See the [701 policy amendment](contracts/phase7/NOTEBOOK_701_BY_DECISION_CERTIFIED_V1.md) for the distinction between retrospective certification and future sampling.

The owner selected `BY_DECISION_CERTIFIED_V1` on December 16, 2026 for the next reproducible execution. Before preparation and calibration, verify the source selection, source hashes and amendment digest against the approved record. Obtain separate execution approvals and use fresh state. Calibration retains reference sampling. Under `REFERENCE_FULL_SAMPLING` all eligible trajectories reach a terminal rule. Certified stopping allows unfinished trajectories only after the full-family BY decisions are fixed.

Historical publications remain tied to their archived implementation. Current validators can reject their identities. Preserve the registry until authorized publication through the established procedure. The Phase 7 completion proposal and focused review log are historical records only.

- **Objective:** generate perturbational hypotheses from inverse computational associations with consensus programs.
- **Notebook series:** `700`–`703`.
- **Primary inputs:** consensus-program signatures and perturbational resources.
- **Primary outputs:** perturbational hypotheses, candidate compounds, and mechanism-of-action summaries in `data/processed/perturbational_hypotheses`.
- **Boundary:** compound prioritization in this phase is limited to perturbational hypothesis generation from inverse computational associations. It is not the final cross-evidence therapeutic prioritization step.

## Phase 8 — Orthogonal Validation

**Status:** Notebook 800 is complete as a descriptive external assessment. Notebooks 801–804 remain planned.

- **Completed analysis:** [Notebook 800](../notebooks/phase8_orthogonal_validation/800_external_bulk_cohorts.ipynb) evaluates the authenticated Notebook 401 program catalog in seven matched TCGA–CPTAC-3 lineages. TCGA supplies the discovery reference and CPTAC-3 supplies the external cohort.
- **Inputs:** CPTAC-3 source artifacts from Notebooks 111 → 112 → 113, the frozen TCGA expression reference from Notebook 205, and the ordered gene universe and program weights from Notebooks 400–401.
- **Execution:** export protein-coding counts and metadata in Notebook 800, run the [CPTAC-3 normalization script](../scripts/r/800_cptac3_tmm_logcpm.R), then start the authorized analysis stage in a fresh kernel. The [analysis contract](contracts/phase8/NOTEBOOK_800_CPTAC3_EXTERNAL_TRANSCRIPTOMIC_REPLICATION_CONTRACT.md#10-reproducibility-and-outputs) gives the file paths and bootstrap checkpoint behavior.
- **Outputs:** one comparison per authenticated program and prespecified lineage (21 in the historical example), including weighted edge-pattern concordance, signed coherence, absolute correlation-magnitude change, tumor bootstrap percentiles, and matched-size and source-ancestry sensitivities. The executed notebook contains the results and their interpretation.
- **Interpretation:** cohort provenance supports external comparison with residual donor-overlap uncertainty. The evidence is descriptive and lineage-specific. Confirmatory replication requires a separately specified analysis.

## Phase 9 — Integrated Evidence Synthesis and Therapeutic Prioritization

**Status:** planned.

- **Objective:** integrate frozen evidence from secondary molecular characterization, epigenetic-regulatory, functional-genomics, pharmacogenomic/XAI, perturbational, and external-validation layers into a transparent program–vulnerability–compound evidence framework.
- **Notebook series:** `900` Target–Drug Knowledgebase Mapping; `901` Cross-Evidence Integration; `902` Candidate Evidence Stratification; `903` Program–Vulnerability–Compound Map; `904` Final Candidate Catalog and Handoff.
- **Primary inputs:** frozen outputs from Phase 4, available frozen Phase 4B outputs, and Phases 5–8 plus prespecified drug–target knowledgebase resources such as ChEMBL and DrugBank where accessible.
- **Primary outputs:** target–drug mappings, cross-evidence matrices, multidimensional candidate evidence strata, integrated program–vulnerability–compound maps, a frozen manuscript-facing candidate catalog, and a structured computational-to-experimental handoff under `data/processed/integrated_evidence`.
- **Experimental-handoff requirement:** notebook 904 should preserve, for each retained candidate relationship where information exists, the frozen program identity, putative vulnerability or target context, candidate compound and mechanism/target annotation, expected association or perturbational direction, functional-genomics support, pharmacogenomic support, XAI attribution/stability context, perturbational support, target–drug support, secondary molecular context, lineage breadth/heterogeneity, external or orthogonal support, unresolved limitations, and a concise computational rationale for possible downstream experimental evaluation. Sarcoma, RMS, or OS relevance may be annotated when the available datasets directly support it; absence of such evidence must remain explicit rather than inferred.
- **Boundary:** evidence sources remain traceable and must not be naively pooled as interchangeable evidence. Prefer explicit multidimensional evidence over an opaque single score. Convergent computational evidence supports prioritization and hypothesis generation only; it does not establish therapeutic efficacy or validated targets. The handoff is not a therapeutic recommendation, assay prescription, dosing recommendation, or substitute for experimental design.

## Phase 10 — Manuscript Preparation

**Status:** planned.

- **Objective:** prepare figures, supplementary materials, methods documentation, reproducibility packages, and manuscript drafts.
- **Notebook series:** `1000`–`1004`.
- **Primary inputs:** frozen analytical results from the preceding phases.
- **Primary outputs:** manuscript-ready materials under `results/`.
