# Notebook 401 input contract

> **[Controlling specification](../DISCOVERY_AND_RESPONSE.md) · Approved scientific scope.** Use the current 400 supported events, authenticated arm triples and applicable evidence. Numeric counts and named matches below describe specific inputs only. No event is mandatory.

Authenticate the versioned current profile inside registered phase2.206.robustness_metadata and the 205 method receipt. See CURRENT_AB.md.

## Analytical levels

Notebook 401 must keep three distinct analytical levels:

1. **Unique RNA correspondence event** — the independent transcriptomic matching unit from notebook 400.
2. **Tumor structural family** — an authenticated structural family.
3. **Tumor cross-omic arm** — one of the retained TCGA RNA–methylation pairs.

These levels are not interchangeable. Family members remain distinct arms, but shared RNA, methylation, or family membership must not inflate evidence counts.

## Authoritative inputs

| Input | Analytical unit | Authoritative use in 401 |
|---|---|---|
| phase2.206.robustness_metadata profile | all eligible arms, including the empty inventory | Current signed identities, graph, evidence and limitations. Priority deferred. |
| `data/processed/consensus_programs/400_cross_system_correspondence_summary.csv` | all distinct RNA axes | Axis-level correspondence class, accepted cell-line program only when supported, and orientation. |
| `data/processed/consensus_programs/400_cross_system_pairwise_matching_metrics.csv` | all prespecified axis-by-program comparisons | Full matching topology and ambiguity metadata; not an alternate route to promote a match. |
| `data/processed/consensus_programs/400_cross_system_tumor_arm_handoff.csv` | all tumor arms | Propagation of axis-level matching to arms; rows are not independent correspondence events. |
| `data/processed/consensus_programs/400_cross_system_shared_gene_universe.csv` | ordered shared genes | Exact HGNC-symbol crosswalk for construction; it does not contain loadings. |
| `data/processed/consensus_programs/400_cross_system_comparison_metadata.json` | one comparison run | Frozen matching policy, dimensions, thresholds, seed, support rule, and limitations. |
| `data/processed/cellline_programs/311_program_robustness_summary.csv` and metadata | all selected cell-line components | Cell-line internal robustness context; never a structural matching or rescue criterion. |
| `data/processed/tumor_programs/tcga_cross_omic_candidate_program_robustness_evidence.csv` and metadata | all tumor arms | Numeric internal tumor robustness context only; never a source for reconstructing categorical audit labels. |

When construction is permitted by the gates below, 401 may use the frozen loading artifacts `data/processed/tumor_programs/tcga_primary_tumor_rna_ica_candidate_gene_loadings.csv` and `data/processed/cellline_programs/310_ica_program_loadings.parquet`, restricted and ordered by the authenticated gene crosswalk and oriented with the accepted notebook 400 orientation. Scores or downstream phenotypes must not determine eligibility or construction choices.

## Frozen rules for 401

### Accepted structural match

Only an axis-level row with `correspondence_class == SUPPORTED_CORRESPONDENCE` may be treated as an accepted cross-system transcriptomic match. For `AMBIGUOUS_CORRESPONDENCE`, `PARTIAL_CORRESPONDENCE`, or `NOT_RECOVERABLE`, any populated cell-line program identifier is nearest-candidate metadata only and must not be promoted as a match. Pair-level partial flags are not axis-level `PARTIAL_CORRESPONDENCE` decisions.

### Correspondence is not consensus

`SUPPORTED_CORRESPONDENCE` does not automatically equal a consensus program. Notebook 401 must apply tumor-side and cell-line-side qualifications separately, preserve structural-family dependence, and keep cross-omic interpretation bounded.

### Cell-line robustness

Notebook 311 fields must remain explicitly namespaced as cell-line evidence, for example `cell_line_robustness_category`, `cell_line_program_status`, and `cell_line_context_sensitive`. They provide contextual internal evidence and must not change, rescue, or upgrade the frozen structural correspondence class.

Retain each matched cell component’s authenticated 311 robustness and confounding evidence, namespaced separately from tumor classifications.

### Tumor cautions

Use the authenticated arm flags from 206. Keep limitations when correspondence is supported. No ordinal lookup or outcome-specific exception is allowed.

### Dependence

Count shared RNA axes, methylation axes and structural families once at their own levels. Preserve every arm annotation. Do not resolve ties using these annotations.

### Cross-omic interpretation

A supported match may be described as a **candidate cross-system transcriptomic representation with tumor-side methylation context**. It does not establish full epigenetic-transcriptomic reproduction in cell lines, biological causality, independent validation, clinical resistance prediction, or a validated therapeutic target. Association is not causality.

### Phenotype-conditioned candidate universe

The Phase 4 structural comparison operates within the frozen cell-line candidate universe previously selected for association with the D01.v1 drug-centered relative response. Phenotype values and association effect sizes were not used to calculate, orient, threshold, rescue, or upgrade the structural cross-system matches. It is therefore incorrect to state that phenotype information played no role whatsoever in defining the Phase 4 candidate universe.

Notebook 401 must not introduce new thresholds or use robustness, biology, family membership, or downstream phenotype evidence to resolve ambiguous structural matches post hoc.
