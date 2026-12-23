# Notebook 701 methodological amendment V1

> **[Controlling specification](../ABSOLUTE_CONNECTIVITY.md) · Approved scientific scope.** The proof, endpoint guard and policy apply to absolute aggregate exceedances for all evaluable pairs. Use a new authenticated family and state. The adopted policy does not authorize reuse of execution evidence.

## Scope and adoption

On December 16, 2026, before preparation, calibration or inference, the
project owner approved the following prospective decision for the next
reproducible execution.

> Adopt `BY_DECISION_CERTIFIED_V1` as the prospective sampling policy for the next reproducible execution, retaining `REFERENCE_FULL_SAMPLING` as an available reference method.

This decision authorizes policy selection only. Scientific execution requires
separate authorization. The comprehensive scientific and computational audit
remains pending. The statistical method, thresholds, null model and historical
retrospective authorization remain unchanged. Feasibility was examined on
the interrupted historical prefix. The decision does not establish terminal
p or q values for unfinished trajectories. Apply the policy to every primary family regardless of support, identity,
effect size or biological interpretation. No claim or eligibility rule changes.

Notebook 700 remains the authority for the complete ordered family, observed
statistic and orientation, conditional null, coupled within-stratum permutations,
RNG and namespaces, h, Bmax and global BY at q = 0.05. Keep the reference
truncated Besag–Clifford procedure, including inclusive absolute exceedances (reference >= observed), as the
counterfactual completion. Calibration and default run_primary calls still run
the reference procedure.

## Policy selection and execution records

The approved selection in phase7_connectivity.py is
`PRIMARY_POLICY = BY_DECISION_CERTIFIED_V1`. Only this policy permits
stopping with active trajectories under the certificate below.
Under `REFERENCE_FULL_SAMPLING` every eligible trajectory must reach its
h-th exceedance or Bmax. Endpoint pairs coincide at completion.
Before preparation and again before calibration, authenticate the selected
policy, reviewed source identities and this amendment against the approved
record. Record the selection, reviewed source and amendment
digest with the approval. Runtime stage permissions do not select a policy.
The execution hash includes the policy name, q, amendment path and digest
and source identities under either selection. Use a new execution and fresh
calibration after any change. Do not migrate a checkpoint across identities.
The low-level sampler accepts an opaque checkpoint ID. Notebook 701 derives
it from the execution and observed identities. Notebook 700's authenticated input
contract continues to govern the reference procedure.

### Historical execution record only

Historical `definitive-01` contains 48 accepted notebooks through 700.
The complementary record covers 701, 702, 703 and the separately authorized
800 stages. Historical 701 used retrospective approval on the original
843,000-draw prefix. Of 15,828 hypotheses, 7,419 were eligible inverse,
2,395 were BY-supported and zero decisions remained unresolved. There were
1,484 unfinished trajectories with unknown terminal p and q values.
The competitive sensitivity used 10,000 draws. These figures describe
evidence only. This authorization confers no prospective approval.
Authenticate that record with its preserved sources, adapter and registry.
Never supply its sampling identity to the prospective notebook.

## Deterministic proof

Let g < h exceedances have accumulated in L < Bmax draws on an active row.
A future h-th hit at T in [L+1, Bmax] gives h/T, including a hit at Bmax.
This is at least (g+1)/(Bmax+1) and at most min(1,h/(L+1)). Otherwise the
final count G satisfies g <= G < h, so (G+1)/(Bmax+1) lies between the same
limits. Completed rows have their exact reference values at both endpoints.
Rows outside sampling have multiplicity input 1 at both endpoints. These
bounds hold for every continuation, including dependent trajectories.

Write a <= p <= b componentwise. Each ordered p-value is monotone under
componentwise increase. For m hypotheses and harmonic sum H_m the largest
passing rank k with p_(k) <= k q/(m H_m) therefore cannot increase (use
zero if none pass). Every rejection at b remains rejected at p, and every
rejection at p remains rejected at a. This includes all ties at a passing
cutoff. Thus R(b) is contained in R(p), which is contained in R(a). Equality
of the complete masks proves equivalence for every reference completion.
The same argument at each level bounds adjusted values, including BH with
factor 1 and separate program families. Only global BY decisions are certified.

## Execution and evidence

Under certified stopping, check a validated ordinary checkpoint before
resuming scoring, each 1,000-replicate commit and terminal completion.
Under reference sampling, evaluate the final evidence at completion. Use program-major order then ascending pert_id.
Compare full masks with the reference stable float64 BH reverse minima,
harmonic multiplication and inclusive cutoff. These operations on ranked
positive inputs preserve monotonicity. For equal masks also require equality
after widening active inputs outward by one representable step within [0,1].
Any disagreement defers certification. Never relax q or widen completed rows.
The check consumes no randomness. No native array or checkpoint identity
changes to represent decision completion. Stop code zero covers active and
unsampled rows, distinguished by the active bit.

The execution payload binds this policy and amendment digest separately from
the Notebook 700 contract. Preserve native array hashes, committed boundary,
native_stop_counts, checkpoint identity, decision and sampling completion,
unfinished count, endpoint mask hashes and counts, and unresolved count.
The mask identities, counts and unresolved count describe nominal endpoints.
When nominal_masks_agree is true, unresolved is zero. If decision_complete
is still false, the outward-rounding guard deferred certification. Only the certified policy may stop on
decision_complete while sampling remains unfinished.
The primary table plus metadata must reconstruct this evidence exactly.
Prior execution identities cannot be silently resumed under amended code.

## Published interpretation

p_lower and p_upper bound terminal multiplicity inputs. p_conditional is
exact for completed evaluable rows and missing for unavailable and unfinished rows. Only the latter report
mc_stop_reason BY_DECISION_CERTIFIED. Keep actual mc_g, mc_L and original
Bmax. p_for_multiplicity equals p_upper. Existing adjusted columns are
conservative upper values even on completed rows when other inputs are
unfinished. Matching _lower columns give deterministic lower bounds.
Global BH remains exploratory. Program BY and BH remain descriptive.
Preserve competitive draws, sensitivity diagnostics and publication checks.

Notebook 702 preserves keyed fields without endpoint ranking. Notebook 703 restores the original key order and aggregates observed structure summaries descriptively.

