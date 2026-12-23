# pancancer-epigenetics

A lineage-aware computational oncology framework for discovering recurrent epigenetic-transcriptomic programs across diverse malignancies and evaluating their secondary molecular context, computational associations with resistance-like pharmacogenomic contexts, candidate functional vulnerabilities, explainable predictive-model behavior, perturbational hypotheses, and integrated program–vulnerability–compound evidence.

---

## Project Overview

This repository integrates high-throughput multi-omic, somatic-genomic, pharmacogenomic, functional-dependency, perturbational-transcriptomic, and drug–target knowledgebase resources to identify and characterize recurrent biological patterns across heterogeneous tumor and *in vitro* models.

### Core Data Integration

* **Primary tumors:** The Cancer Genome Atlas (TCGA) RNA-seq, DNA methylation, and audited somatic-mutation context
* **Cancer cell models and functional genomics:** Cancer Dependency Map (DepMap) / Cancer Cell Line Encyclopedia (CCLE)
* **Pharmacogenomics and XAI:** GDSC, CTRP, and PRISM
* **Perturbational profiles:** LINCS L1000 / Connectivity Map (CMap)
* **Drug–target context:** curated resources such as ChEMBL and DrugBank where accessible

The framework emphasizes biological interpretability, data leakage prevention, reproducible data provenance, lineage-aware evaluation, explainable modeling, cross-dataset replication, transparent evidence integration, and conservative scientific framing.

The broader approved scientific project includes experimental validation. Experimental work is intentionally outside this computational repository; the repository generates reproducible hypotheses and frozen evidence handoffs that may support downstream experimental evaluation.

---

## Current Project Status

The rebuilt sequence runs through Notebook 450. Later completed analyses and
their reported results refer to the previous Phase 4 consensus set. See the
[operational workflow](docs/workflow.md) for the current handoff status.

- **Phase 2 — Independent Tumor Discovery:** closed / frozen with 9,965 TCGA primary-tumor cases and 13 retained candidate cross-omic programs.
- **Phase 3 — Independent Cell-Line Discovery:** closed with 712 DepMap–GDSC models; latent-program extraction was phenotype-independent and internal robustness was completed in notebook 311.
- **Phase 4 — Cross-System Integration:** notebooks 400–404 are complete for the current cohort and report two consensus programs over 2,388 shared genes, with cross-lineage robustness, epigenetic-regulator enrichment, and biological annotation.
- **Phase 4B — Secondary Molecular Context Characterization:** Notebook 450 is complete for the current two consensus programs. Notebook 451 was completed with the previous consensus set and is pending re-execution with the current inputs.
- **Phase 5 — Functional Vulnerabilities:** closed / frozen. Notebooks 500–502 completed lineage-aware CRISPR characterization, independent RNAi characterization, and platform-aware CRISPR–RNAi evidence integration without statistical pooling, a common post-hoc coverage threshold, joint cross-platform FDR, or composite vulnerability ranking. Cross-platform concordance is complementary computational evidence rather than independent validation. The Phase 5 derived artifacts are registered with frozen identity and lineage in `config/artifact_registry.json`.
- **Phase 6 — Pharmacogenomic Contexts and Explainable Modeling (XAI):** complete under frozen specifications. Notebooks 600 — Program–Drug Associations, 601 — Explainable Predictive Modeling, 602 — SHAP Attribution and Stability Analysis, and 603 — Cross-Screen Replication are implemented and executed, with their stable handoffs registered in `config/artifact_registry.json`. Notebook 601 evaluated all 281 frozen eligible GDSC drugs using repeated lineage-stratified out-of-fold evaluation; 125 satisfied the frozen internal predictive-validity gate and entered notebook 602 attribution. Notebook 602 used persisted held-out fitted state without refitting, reconstructed predictions to numerical precision, and found structured but heterogeneous program-level attribution: `CONSENSUS_TX_02` had the highest median drug-level attribution, while lineage remained an important prediction-space component for a substantial subset of drugs. These results are internal GDSC model-attribution evidence, not mechanism, external reproducibility, clinical predictiveness, or therapeutic relevance. Notebook 603 cross-screen replication is complete under the prospectively frozen 2026-09-22 specification. Among 177 primary evaluable external hypotheses, 33/79 CTRP and 4/98 PRISM hypotheses met the frozen screen-level replication rule; none of the 40 hypotheses evaluable in both external screens replicated in both, and 4 CTRP replications received prespecified non-overlapping-model corroboration. These are external cross-screen pharmacogenomic replication results, not independent biological or clinical validation.
- **Phase 7 — Perturbational Hypotheses:** Historical `definitive-01` covered 48 accepted notebooks through 700. A separate complementary execution produced the published results for 701, 702, 703 and 800. The consolidated prospective implementation awaits a comprehensive scientific and computational audit and a new reproducible execution. The [701 amendment](docs/contracts/phase7/NOTEBOOK_701_BY_DECISION_CERTIFIED_V1.md) records the prospective choice of `BY_DECISION_CERTIFIED_V1` for the next run. Full sampling remains available for reference.
- **Phase 8 — Orthogonal Validation:** in progress. [Notebook 800](notebooks/phase8_orthogonal_validation/800_external_bulk_cohorts.ipynb) is complete as a descriptive TCGA–CPTAC-3 comparison of the authenticated Phase 4 programs across seven matched lineages. Notebooks 801–804 remain planned.
- **Phase 9 — Integrated Evidence Synthesis and Therapeutic Prioritization:** planned, including a structured computational-to-experimental evidence handoff in notebook 904.
- **Phase 10 — Manuscript Preparation:** planned.

---

## Scientific Scope

The project is designed to generate computational associations, secondary molecular-context results, explainable model-attribution results, and candidate hypotheses. It does **not** aim to:

* support clinical prediction or patient-outcome prediction,
* infer causal mechanisms from observational data,
* establish validated targets or definitive biomarkers,
* claim translational efficacy from in silico analyses, or
* reconstruct longitudinal, adaptive, or clonal drug-resistance trajectories.

> [!NOTE]
> Outputs from this repository should be interpreted as computational associations, secondary genomic or methylation-expression context, explainable model attributions, putative-vulnerability hypotheses, perturbational hypotheses, and integrated evidence for prioritization. They require downstream validation before biological or translational claims are made.

---

## Secondary Molecular Context Characterization

Roadmap v3.2 adds a post-freeze **Phase 4B** to close two explicit computational components of the approved project without reopening discovery.

Notebook `108 — TCGA Somatic Mutation Acquisition and Audit` completed and froze the exact-sample TCGA/GDC somatic-mutation handoff used by Phase 4B. Notebook `450 — Secondary Genomic Context Characterization` then completed lineage-aware gene-level somatic-mutation characterization of the two current consensus tumor programs. The primary family comprises 8,898 gene × program tests with global FDR control. The notebook applies prespecified cross-project recurrence criteria and sensitivity analyses, and evaluates focal-excluded background observed-variant burden as an exploratory diagnostic. Conventional TMB is not reported because a defensible sample-comparable callable-territory denominator is unavailable. The rebuilt notebook exports `450_primary_gene_program_associations.csv` as its downstream handoff.

In its previous execution, Notebook `451 — Locus-Level Methylation–Expression Characterization` produced the CpG–gene annotation/eligibility, primary association, within-project, leave-one-project-out, sensitivity, locus-level evidence, and analysis-metadata artifacts under `data/processed/secondary_characterization/`. These seven `phase4b.451.*` artifacts are registered with frozen identity and lineage. Methylation-expression associations are contextual computational evidence; inverse promoter-associated patterns are compatible with regulatory coupling but do not establish causal epigenetic regulation. TCGA tumors are not assigned resistance/sensitivity labels.

Neither completed nor planned Phase 4B analyses may rescue, exclude, reweight, reorient, rename, or redefine frozen Phase 4 programs. Negative or non-recurrent results are valid, and Phase 4B findings are not required to appear in a manuscript.

---

## Role of Explainable Artificial Intelligence

Explainable artificial intelligence is an explicit scientific component of the repository rather than a manuscript-only interpretation step.

Phase 6 operationalizes XAI only after pharmacogenomic outcomes, evaluation partitions, and model inputs have been defined under leakage controls. Notebook 601 is complete: it evaluated the three frozen consensus program scores jointly in a transparent lineage-adjusted linear model using a prospectively frozen `5-fold lineage-stratified cross-validation × 5 repeats` design and an absolute predictive-validity gate. Notebook 602 is also complete under its prospectively frozen attribution specification: it used exact held-out linear SHAP from persisted notebook-601 fitted state, characterized repeat stability and lineage-balanced attribution without refitting, and linked program-level attribution to frozen Phase 4/4B biological context without creating gene-level SHAP. Notebook 603 is complete under its prospectively frozen cross-screen replication specification. It preserved exact-compound matching, resource-specific response metrics, screen-specific FDR families, explicit cell-line overlap, prespecified non-overlap analysis, and strict separation of notebook-601/602 context from primary replication decisions. CTRP produced 33 screen-level replications and PRISM 4; no hypothesis replicated in both external screens.

Attribution is reported only at the resolution of features actually used by the fitted model. Because the frozen notebook-601 primary model uses consensus-program scores, any primary SHAP attribution of that model in notebook 602 is program-level. Stable attributed programs may then be mapped back to frozen gene loadings, pathways, epigenetic-regulator enrichment, tumor-side methylation context, and Phase 4B context. That mapping is biological contextualization rather than gene-level SHAP evidence. Gene-level SHAP requires a model that actually contains gene-level features under the same leakage-safe evaluation design.

SHAP is treated as a model-attribution method. It is interpreted jointly with predictive validity, lineage structure, resampling stability, model-class sensitivity where prospectively applicable, biological context, and cross-screen evidence. SHAP values are not interpreted as causal biological effects, validated biomarkers, or therapeutic targets.

---

## Repository and Notebook Structure

The repository contains implemented notebooks through Phase 7 and includes Notebook 800 in Phase 8. Roadmap v3.2 preserves the numbering of all established downstream phases.

```text
├── .github/workflows/     # Data-free continuous-integration checks
├── config/                # Paths plus raw-data and derived-artifact registries
├── data/                  # Immutable raw data and reproducible derived data tiers
│   ├── raw/               # Source-dataset folders such as depmap, gdsc, tcga, lincs
│   ├── interim/           # Harmonized analysis-ready inputs, metadata, genomics, and QC artifacts
│   └── processed/         # Program, secondary-characterization, vulnerability, context, validation, and integrated-evidence outputs
├── docs/                  # Project direction, architecture, policy, terminology, and workflow docs
├── envs/                  # Current reproduction-environment records and historical evidence
├── notebooks/             # Implemented notebooks plus planned-phase placeholders
├── results/               # Manuscript-ready figures and tables by paper/supplement
├── src/                   # Reusable source code and path helpers
└── tests/                 # Automated contract tests and test documentation
```

Publication-facing outputs belong under `results/paper1/`, `results/paper2/`, and `results/supplementary/`, each with `figures/` and `tables/` subfolders.

Pipeline-intermediate outputs should remain under `data/interim/` or `data/processed/`.

---

## Data Organization

Raw source datasets are stored by source under:

```text
data/raw/
```

Derived data are separated into two levels:

```text
data/interim/
```

for harmonized, analysis-ready, notebook-consumable artifacts, and:

```text
data/processed/
```

for stable biological entities or analytical outputs generated by the framework.

The intended structure is:

```text
data/interim/
├── metadata/
├── expression/
├── methylation/
├── genomics/
├── dependencies/
├── pharmacology/
├── perturbational/
└── qc/

data/processed/
├── tumor_programs/
├── cellline_programs/
├── consensus_programs/
├── secondary_characterization/
├── functional_vulnerabilities/
├── pharmacogenomic_contexts/
├── perturbational_hypotheses/
├── validation/
└── integrated_evidence/
```

Large raw and derived data files are not version-controlled. Directory structure is preserved using `.gitkeep` placeholders.

---

## Environment Setup

The current captured reproduction environment uses **Python 3.11.8**.

`requirements.txt` is the direct dependency contract with exact pins, and `envs/environment.yml` represents the same contract. `envs/python_environment_snapshot.txt` records the complete captured Python environment, including transitive packages. These current reproduction records do not establish that every historical analysis ran under exactly the same software environment; see `envs/README.md` for scope and historical execution evidence.

Python `>=3.11` is the package minimum; Python 3.11.8 is the captured and tested reproduction target. On Linux/macOS, activate the environment with `source .venv/bin/activate` after `python3.11 -m venv .venv`. Launch Jupyter only from this activated environment and select its Python 3.11.8 kernel; do not normalize notebook kernel metadata merely to reproduce the workflow.

Create a local Python virtual environment using `venv`, activate it, and then install the project dependencies. From the repository root:

```powershell
py -3.11 -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
python -m pip install -e .
```

## Reproducing the Repository Workflow

A minimal reproducibility sequence is:

1. Clone the repository.
2. Create and activate the local `.venv` using Python 3.11.8.
3. Install the dependencies from `requirements.txt` and install the repository package in editable mode with `python -m pip install -e .`.
4. Download or place raw datasets into the appropriate `data/raw/<source>/` folders according to `config/raw_data_registry.json`.
5. Run the Phase 1 notebooks to confirm source availability and raw-file auditing.
6. Execute implemented notebooks in numerical order within the completed phases. Future notebooks are run only after their required inputs are available and frozen.

The implemented notebook series are `100`–`108`, `200`–`206`, `300`–`311`, `400`–`404`, `450`–`451`, `500`–`502`, and `600`–`603`. The remaining planned roadmap v3.2 series include `700`–`703`, `800`–`804`, `900`–`904`, and `1000`–`1004`.

The physical notebook layout is:

```text
notebooks/
├── phase0_infrastructure_and_reproducibility/
├── phase1_data_acquisition_and_auditing/           # implemented through 108
├── phase2_tumor_discovery_layer/
├── phase3_cell_line_discovery_layer/
├── phase4_consensus_programs/                      # complete through notebook 404
├── phase4b_secondary_molecular_characterization/   # closed / frozen through notebook 451
├── phase5_functional_vulnerabilities/              # closed / frozen through notebook 502
├── phase6_pharmacogenomic_contexts/                # complete through notebook 603 under frozen specifications
├── phase7_perturbational_hypotheses/               # planned
├── phase8_orthogonal_validation/                   # 800 complete; 801–804 planned
├── phase9_integrated_evidence_and_prioritization/  # planned
└── phase10_manuscript_preparation/                 # planned
```

Raw data files are expected to remain unchanged after acquisition. Derived files should be regenerated into `data/interim/` or `data/processed/` according to the notebook logic.

---

## Documentation Map

The current roadmap v3.2 source-of-truth documents are:

* `roadmap.md` — operational analysis phases, manuscript milestones, and approved repository architecture.
* `docs/PROJECT_DIRECTION.md` — strategic biological objective, secondary characterization, explicit XAI role, and conservative scientific scope.
* `docs/PROJECT_ARCHITECTURE.md` — analytical layers, dataset roles, Phase 4B placement, XAI placement, evidence integration, and lineage-aware framework design.
* `docs/DATA_HARMONIZATION_PLAN.md` — identifier harmonization, data integration, and leakage-prevention principles.
* `docs/MODELING_POLICY.md` — modeling boundaries, secondary molecular-context rules, leakage prevention, XAI/SHAP requirements, biological-context rules, evidence-integration policy, and interpretation rules.
* `docs/TERMINOLOGY_GUIDE.md` — approved terminology for candidate vulnerabilities, resistance-like contexts, perturbational hypotheses, and validation language.
* `docs/workflow.md` — current roadmap v3.2 operational workflow, including completed-phase boundaries and planned handoffs.
* `docs/contracts/` — prospective analysis contracts, organized by phase; see its README for lifecycle rules.
* `docs/decisions/004_secondary_molecular_context_characterization.md` — durable decision establishing notebooks 108, 450, and 451 and their freeze boundaries.
* `docs/decisions/005_biological_xai_context_and_experimental_handoff.md` — durable decision defining hierarchical XAI contextualization and the notebook-904 computational-to-experimental evidence handoff.

---

## Reproducibility & Rigor

* **Data immutability:** Files within `data/raw/` must remain unmodified after acquisition.
* **Deterministic derived data:** Outputs in `data/interim/` and `data/processed/` should be reproducible from raw source files using version-controlled code, notebooks, and environment definitions.
* **Raw-data provenance:** `config/raw_data_registry.json` records source datasets, releases, file locations, and audit summaries; `data/interim/qc/` contains relevant tracked audit outputs.
* **Derived-artifact lineage:** `config/artifact_registry.json` records the frozen identity and lineage of registered derived artifacts.
* **Current reproduction environment:** `envs/environment.yml`, `envs/python_environment_snapshot.txt`, and the scoped R records under `envs/` record reproduction requirements; `envs/README.md` distinguishes them from historical execution evidence where it exists.
* **Leakage prevention:** Analyses should avoid naïve pan-cancer pooling, random cross-lineage splits, post-split feature leakage, cell-line overlap leakage, platform leakage, drug-family leakage, and downstream-result feedback into frozen discovery objects.
* **Secondary characterization discipline:** mutation and locus-level methylation-expression analyses are post-freeze contextual analyses; lineage/project structure, platform/caller provenance, purity, annotation uncertainty, and negative results remain explicit.
* **XAI discipline:** SHAP and related attributions require valid evaluation design, remain at the resolution of the actual fitted feature space, and are interpreted as model behavior rather than biological causality.
* **Biological contextualization:** mapping a program-level attribution to genes, pathways, regulators, methylation, or Phase 4B context provides biological interpretation but does not create finer-resolution SHAP evidence.
* **Evidence integration:** Phase 9 preserves the provenance and distinct evidentiary role of each modality rather than collapsing heterogeneous results into an opaque score.
* **Experimental handoff discipline:** notebook 904 may organize computational evidence for downstream experimental consideration, but it does not provide experimental validation, assay prescriptions, dose recommendations, or therapeutic recommendations.
* **Conservative interpretation:** Results should be described as recurrent epigenetic-transcriptomic programs, secondary genomic contexts, locus-level methylation-expression associations, resistance-like pharmacogenomic contexts, putative functional vulnerabilities, explainable model attributions, biological contextualization, perturbational hypotheses, integrated evidence, computational-to-experimental handoff, or computational associations according to the evidence level.
