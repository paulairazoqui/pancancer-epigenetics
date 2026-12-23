# Scientific contracts | authoritative specification

**Approved 16 December 2026 for the next scientific implementation, after exploratory observations.** This edition specifies requirements. It neither attests implementation nor authorizes execution. Approval, implementation identity and successful execution are separate records.

## Authority and incorporation

Read this document together with the following sections of one specification.

|Component|Controlling section|
|---|---|
|302–311, 400–404|[Discovery, response and shared loading representation](DISCOVERY_AND_RESPONSE.md)|
|600–603|[Conditional evaluation and attribution](CONDITIONAL_EVALUATION.md)|
|110 query handoff and 700–703|[Absolute connectivity and certified inference](ABSOLUTE_CONNECTIVITY.md)|
|Cohorts, molecular context, functional evidence and external comparison|Requirements below|

For unchanged operations retain the detailed source and identity rules in phase1, the arm and provenance interfaces in phase4, locus, mutation and recurrence definitions in phase4b, resource mapping, regression, sensitivity and reconstruction details in phase6, numerical, calibration, certification, publication and mapping details in phase7 and source, projection, sampling and output rules in phase8. These are incorporated only within the scope specified here and in the linked sections. Apply every program-indexed rule to the authenticated catalog, including expression formulas, feature lists, annotation joins and multiplicity dimensions. Numerical cohort sizes, example identifiers, realized results and execution addenda never define eligibility. Use the specified current estimand, identity, sign, status, family and uncertainty semantics everywhere. The controlling sections define the active method. In the incorporated documents, fixed catalogs, sample counts, sign-dependent eligibility and inference, and claims of pipeline-wide independence have no normative status. This edition controls over general policies, terminology, notebook prose, results and implementation defaults. No review note, proposal or execution record defines an additional active method. Halt unresolved substantive conflicts for owner review.

## Common data and inference contract

Authenticate each declared upstream artifact and raw source against its registry and declared derivation, ordered biological keys, exclusions, axes, schema, implementation and execution identity. Verify joins, finite required data, denominators and all companion files. Never silently coerce identifiers, reorder unmatched arrays, replace missing values by zero or substitute objects from a different release. Carry parent digests, method and runtime versions, reference populations, parameters and randomization identity where applicable. Publish eligibility flows including reasons, analytical units, input and output counts, effect definitions, uncertainty, complete family membership and adjustment scope. Retain explicit unavailable states. Freeze catalog and mappings before consuming downstream outcomes. No sensitivity, annotation or later result may select or rescue a discovery object.

All scientific evidence is computational and hypothesis-generating. Reference p values and adjustments describe their declared statistical families under their assumptions. Formal interpretation requires a suitable model for the sampling or assignment unit, valid marginal null evidence and the requisite dependence conditions. Shared subjects, selection, gene correlation and overlapping sets can undermine these requirements. Multiplicity correction alone cannot establish control of biological false discoveries. No causal, clinical or therapeutic conclusion is authorized.

### Empty and exceptional states

Define K from the new 401 catalog. Zero, one and multiple programs are admissible. Do not enforce a historical count. If a valid candidate side is empty, record the empty 400 pair family with reasons and axes, skip comparison sampling and adjustment, and admit no consensus events. If no event qualifies, publish a verified empty 401 manifest with zero-row catalog, weights, fidelity and zero program columns on preserved sample keys. Distinguish missing inputs and technical failures from valid absence.

With K = 0 mark program-dependent parts of 110, 402–404, 450–451, 500–502, 600–603, 700–703 and 800 as inapplicable with reason and parent identity. Produce typed empty interfaces or an explicit authenticated nonexecution receipt for skipped work. No tests, fits, calibration, budget, randomization, bootstrap, numerical evidence or positive completion claim for those operations. Independent acquisition and QC, including 113 where the 400 map is valid, retain their own eligibility. With K ≥ 1 preserve singleton dimensions, derive family sizes and verify one-to-one program transport. For a local empty eligible family preserve the denominator and reason, skip its adjustment and do not block unrelated valid branches. Zero significant results in a tested family preserve every tested row. Broken provenance, infeasible required support or failed numerical checks block dependent publication. No threshold relaxation or historical substitution.

## Selection and measurement | 100–113, 200–206, 300–307

Preserve source-specific acquisition, case and sample precedence, paired evidence, exclusions, quality filters and population definitions. Publish retention and missingness by project and platform with model or case identity, sampling unit and covariate availability. Keep the 205 platform missingness ceiling of 5% and within-platform median filling on the specified layer. Report imputation fractions and limitations from unequal paired QC information, selection, reduced variance and joint platform, center and disease composition. A single retained case row cannot remove those dependencies. Preserve frozen expression and methylation processing, native extraction and sex-sensitivity evidence. These steps do not use downstream program results.

## Molecular context | 450 and 451

**450.** Authenticate 108 observed variant calls and concordance, 204 cohort and 401 scores. Retain established qualifying variants, project support (≥10 observed mutated and ≥20 comparison cases, ≥3 projects), project-adjusted association, primary joint BH and separate burden and recurrence diagnostics. Publish program × gene effects, uncertainty, support, observed-call counts, adjusted values and recurrence under the 450 rules. A comparison case lacks a qualifying observed call. Wild type cannot be inferred without callability. Length, depth, purity and opportunity matter. The observed-call burden diagnostic is neither callable-megabase TMB nor automatic control of a confounder.

**451.** Authenticate 203–205 cohort, HM450 and RNA matrices, probe and transcript mappings, and 401 context. Preserve the established candidate tails, probe exclusions, transcript resolution, gene eligibility and locus categories. Confirm probe/build correspondence and report ambiguity and probe limitations. For each probe_id × rna_gene_id_base use its own projects. Within project require ≥20 jointly finite M-value and expression observations and positive range in both on those same rows. Require ≥3 supported projects. Fit expression on methylation with intercept and project contrasts on precisely those complete cases, with HC3 uncertainty and the existing two-sided coefficient test. Verify sample IDs, actual project set, counts, rank, residual degrees of freedom and finite uncertainty. Never pool the union of projects eligible for different pairs. Apply existing joint BH over unique eligible primary pairs. Derive project recurrence, omission and sensitivity populations from the corresponding pair under their additional rules. Publish support ledger, keyed estimates, uncertainty, family and recurrence evidence. Selection used tumors and expression-linked components reused here. Inverse promoter associations are contextual leads subject to composition, copy number and mapping limitations. Neither independent validation nor causal regulation follows. Carry both branches to 602 as context only.

## Functional evidence | 500–502

Use 302 and 401 with the authenticated CRISPR matrix in 500, 107 and 401 for RNAi in 501, and both platform releases for 502. Preserve native effect scales, model identity, eligible genes and variable measurements. Primary observed-model coverage remains 90% for CRISPR and 75% for RNAi, with the existing 90% RNAi sensitivity. Preserve lineage-adjusted primary HC3 regressions, minimum two observations per contributing lineage and separate within-lineage diagnostics at ≥15. Report estimates, uncertainty, coverage, signs, p and joint BH within each platform's own eligible gene × program family at 0.05. In 502 reconcile gene and program identity, lineage and shared versus exclusive model counts, platform-specific significance and sign and missing evidence. Keep discordance. Knockout, knockdown, copy-number effects and off-target effects differ. Shared models limit independence. No pooling, joint FDR claim or experimentally validated vulnerability.

## External structural comparison | 111–113 and 800

Retain the source and cohort contracts, frozen lineage eligibility, provenance and mapping checks. Authenticate 113, 204, 205, 400 and 401 and verify the selected CPTAC-3 count columns and integer integrity. Preserve TMM and log-CPM processing, exact ordered gene axis, weights and established projection, with no refitting on the external cohort. Report donor linkage status, ambiguity exclusions, platform, composition, coverage, available ancestry-related metadata and sensitivity denominators. An external resource does not guarantee independent donors. Do not infer genetic ancestry or attribute a change to ancestry from metadata restrictions. Purity, platform and cohort-size differences may affect estimates.

For each eligible lineage × program retain weighted Pearson T between the two vectors of signed gene-pair correlations using normalized absolute loading products. T ignores loading signs. Preserve weighted absolute-correlation differences, signed companions, projections, size-matched and cohort restriction diagnostics. Generic coexpression can contribute. Preserve independent tumor draws with replacement within each cohort, jointly recomputing edges and programs per lineage, 1,000 valid draws within 1,100 attempts under the established seed and acceptance checks. Record failed attempts and shortfalls explicitly. Report point estimates, bootstrap medians, displacement and descriptive percentiles. No edge-wise independence, calibrated confidence coverage, inferential family or proof of directional replication. Publish lineage, program, cohort, mapping, estimates, uncertainty and exclusions through the external comparison interface.

## Release requirements

Every current claim must resolve to its versioned methods, denominators and authenticated release outputs. Use the same definitions in documentation, rendered notebooks and metadata. Maintain execution receipts separately. An approval date does not imply prespecification before prior observations.

Require fresh verified bytes at authorization, consumption, publication, acceptance and recovery, including companion files. Protect against replacement between verification and use. Bind actual Python kernel and R runtime, dependency and native identities, annotation versions, execution flags and numerical environment. Refuse disabled validation. Require verified child and supervisor exits and reconcile abnormal termination with durable receipts before retry. Require recoverable transactions with authenticated previous and proposed registry and file identities. Verify complete restoration or completion before deleting a journal. Block ambiguous recovery and retain evidence. Performance tuning has no authority to weaken these requirements.

## Contract authorship and provenance

Record when a method was selected, which observations were already available
and which future execution it governs. Freeze the method before that execution.

A completed contract may receive a clearly labeled retrospective
execution/freeze addendum, but its prespecified analytical rules must not be
rewritten as though they were authored after execution. Retrospective
implementation or closure records and prospective analysis contracts are
distinct document types.

Avoid retrospective claims of prespecification. Contracts are especially
appropriate where result-contingent flexibility could affect the inferential
universe, eligibility, thresholds, multiplicity, evaluation design, leakage
controls, replication or rescue rules, or related methodological choices.

- [`phase4/`](phase4/) contains Phase 4 contracts.
- [`phase4b/`](phase4b/) contains Phase 4B contracts.
- [`phase6/`](phase6/) contains the Phase 6 pharmacogenomic/XAI analysis
  contract.
- [`phase7/`](phase7/) contains the Phase 7 perturbational-hypothesis analysis
  contract.
