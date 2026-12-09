---
status: accepted
date: 2026-10-01
---

# Native tangent-plane testing and fluid phase discovery

Kind: thermodynamic method and computational ownership.

The owner [adopted D1–D10 in #223](https://github.com/tannerpolley/ePC-SAFT/issues/223#issuecomment-5943111636).
The subsequent [Ready review](https://github.com/tannerpolley/ePC-SAFT/issues/223#issuecomment-5943167683)
accepts the design for Build; it is not delivered numerical qualification.
Local reduced-Hessian positivity cannot exclude a remote lower-G fluid split.
Michelsen1982 Part I, Baker–Pierce–Luks1982, Perdomo2025 §3.3 and Ascani2022
§3.3 support tangent-plane testing; the conserved reacting-plane and donor
derivations are owned by [equations.md](../../../engine/docs/equations.md).

## Decision

Use native explicit fixed-T/P tangent-plane trials through the existing exact
Ipopt driver and shared thermodynamics. Python maps physical declarations and
results. [ALG-STABILITY](../../../engine/docs/science/algorithms.md#alg-stability)
owns search, admission, uncertainty, topology changes and work counts;
[formulation](../../../engine/docs/equilibrium/formulation.md#discovery-and-global-claims)
owns the physical meaning. This extends ADR 0009's one-driver requirement.
Only explicit searches own a native work capture. Its recorded calls supply
cost diagnostics; they never determine a thermodynamic or solver decision.

- **D1/D2:** one issue, neutral qualification followed by ionic/reacting
  qualification. The line-count requirement against
  `ARCHITECTURE.yaml:code_budgets` is paused by owner decision
  ([code budgets](../code-budgets.md), #464); prefer clean in-place rewrites
  and consolidation over layered patches.
- **D3/D4:** run all enumerated distinct trials. Default supports are union
  Liquid and neutral-only Liquid/Vapor; caller support/label entries replace
  defaults. Charge-neutral reconstruction admits ionic Liquid and the explicit
  `DensityTemperature` Vapor declarations described in the #771 amendment below. Declaration
  solves, trial invocations and trial rounds have separate finite budgets.
- **D5:** unresolved resolved descent makes discovery unsuccessful, with
  retained diagnostics. Replacement at the balance-rank phase limit and
  generalized multi-donor/reactive withdrawal are separately scoped.
- **D6/D7:** `Discover()` and `stability_test(...)` are explicit only. Test
  pinned/free-intensive declared results at solved T/P with frozen actual
  standards and positive donors. Declared solves, continuation, parameter
  fitting and ASL perform no implicit search; their numerical values and work
  counts must be unchanged. Discover once, then use the discovered declaration.
- **D8:** refined FeOs neutral comparisons are the required independent
  implementation comparison; Clapeyron remains optional. Achieved reference
  refinement is required before composition/density comparisons.
- **D9/D10:** finite conserved descent with propagated estimated uncertainty is
  numerical evidence, distinct from a proved instability witness requiring
  justified total bounds. Finite no-witness search never certifies global
  stability. `no_resolved_descent` records absence of numerically resolved
  descent for an admitted trial under the finite-search policy in ALG-STABILITY,
  including a slope whose sign is unresolved by its estimated error. It does not
  establish the exact slope or plane sign, optimizer convergence, or global
  stability. A whole-search no-witness conclusion requires no resolved descending
  trial and retains every unresolved cause. This is the sole ADR for these
  method choices.

Normalized reacting trials are search compositions; mole-changing reactions
need not have zero affinity there. Full added declarations restore original
reaction/reference inputs and affinity rows. Frozen plane coefficients retain
log-chart curvature; transformed trial balance multipliers use their complete
right-hand-side contraction. Addition uses a positive donor conserved split;
removal merges or transfers finite inventory using the existing topology events.

## Alternatives and limits

Reject restoration of HELD2/GREPE and its separate Python/SciPy searches.
Reuse retained numerical cases and lessons in `analyses/phase-stability-cutover`,
not the deleted implementation. Reject a separate tangent-plane minimizer and
implicit stability work in known-topology calculations. Random/Powell search,
global-bound methods, rigorous error enclosures, free-intensive discovery and
continuation across phase appearance are not adopted.

The explicit native path has retained numerical qualification on the stated
neutral and admitted density-dependent ionic/reacting cases; the independent
delivered review supports those cases and their stated limits. Same-wheel
comparisons check integration and topology; FeOs agreement checks independent implementations. Neither constitutes
physical validation or universal stability. The owning issue and retained
analysis hold required evidence and remaining work; this ADR is not a parallel
implementation plan.

## Addendum (2026-10-19, #647)

The owner admitted a native Michelsen (1982) tangent-plane trial minimizer on 2026-10-19 (#647). It replaces the
per-seed shared-driver trial only for systems whose fed-plus-participant species are all neutral and that declare
no reactions. Ionic and reacting systems, supplied-trial evaluation and every failed or capped Michelsen trial keep
the shared driver. It uses the existing seeds, frozen plane, density owner and exact derivatives. It changes no
acceptance check: reconstruction, donor descent with finite splits, deduplication, addition and removal
declarations, branch checks, the lower-G margin and the final no-descent round are unchanged. The rejection of a
separate tangent-plane minimizer above applies outside this scope.

## Addendum: charged-trial admission by permittivity form

The owner adopted this condition on 2026-10-02 in #223. Charged trial phases in
testing and discovery require the declared bulk-permittivity form to reach
$\epsilon_r\to1$ as $\rho_m\to0$. Schreckenberg `DensityTemperature` and Rueben
`DipolarPerturbation` satisfy the condition by full EOS §6.2 and §6.4;
`IonSuppression` and `ComponentMixing` are density independent. Their electrolyte
terms are defined only for condensed phases, so they receive the typed refusal
"permittivity model has no low-density limit; declare phases" for charged trials.

One native rule in shared trial-support admission serves both explicit entry
points. It rejects a family containing refused charged supports before trial
roots/optimizers and before discovery declaration solves. Caller-supplied
neutral-only families remain available. There is no density cutoff, failed-trial
filter or dielectric substitution. Existing declared equilibrium, continuation,
fitting and ASL remain unchanged. The vacuum limit is necessary for this search,
without establishing physical applicability everywhere it searches.

The reproduced solvent-only descent at 318.15 K, 5918.5286 Pa and
2.3214665 mol/m³ is preserved in the analysis with its calculated decrease and
estimated uncertainty; the current search refuses it with the stated reason.
Case 6's ion-fraction-suppression selection likewise receives a charged-search
refusal while its declared result remains a no-overhead reference. Reacting
qualification uses an explicitly identified Engine-owned density-dependent
selection and manufactured reaction reference, separate from the MEA packet.

Reacting discovery prepares its initial union composition from the existing
positive charge-neutral base before the unchanged ideal-speciation sweeps.
The manufactured reference exposed a zero-fed participant whose generic seed
lost chloride and generated an invalid log coordinate. The bounded correction
retains every required species without changing declared initialization, trial
starts, search budgets, standard terms or tolerances.

The delivered review identified a dimensional defect in the addition acceptance
margin: present-phase molar energy estimates must be multiplied by phase amounts
before comparison with extensive G/RT in mol. The corrected controller retains
that extensive estimate. A 100 mol rescaling of the neutral two-liquid reference
checks the amount-weighted margin and unchanged intensive equilibrium, using
the existing tolerances without a new numerical method.

The 100 mol default-discovery margin has relative error zero against the
amount-weighted reference; the old unweighted expression has relative error
0.99 and fails the unchanged 1e-13 criterion. The same discovery preserves
the neutral intensive split and extensive Gibbs scaling. Cold declared and
supplied-result public reuse at this feed scale then coalesced; that
pre-existing conditioning limit was removed by
[#243](https://github.com/tannerpolley/ePC-SAFT/issues/243) (PR #400). Original qualified
reuse cases and frozen declared work remain unchanged. No driver equilibration
is adopted here, and no universal reuse guarantee is claimed.

## Addendum: explicit cooling-onset dew

The owner adopted this operation on 2026-10-10 in
[#391](https://github.com/tannerpolley/ePC-SAFT/issues/391), after a Ready-with-changes
readiness review. `cooling_onset(compiled)` is a third explicit search beside
`Discover()` and `stability_test(...)`, with free temperature at fixed pressure and
vapor composition. Its principle: the dew is the first liquid to appear on cooling the
vapor. It attempts the ordinary declared solve once, checks an ordinary success with the
liquid trial family at its temperature, and searches after a resolved descent there or a
local-instability or infeasibility failure; [ALG-EQUILIBRIUM](../../../engine/docs/science/algorithms.md#cooling-onset-dew)
owns its procedure, bounds and refusals. D6/D7 stand: declared solves, continuation,
fitting and ASL perform no implicit search, and an empty report list means no trial
family ran. Its coverage is finite: the sampled temperatures and enumerated liquid trials
cannot exclude a narrow negative-distance interval between samples or a missed
composition minimum, and a refusal means unresolved selection, not an absent dew.
It is numerical recovery, not a global-stability certificate.

## Addendum: condensed-side admission for density-independent permittivity (#568)

The owner adopted this amendment on 2026-10-16 in
[#568](https://github.com/tannerpolley/ePC-SAFT/issues/568). It supersedes the form-only refusal of the 2026-10-02
addendum for `IonSuppression` (all choices) and `ComponentMixing`. Their electrolyte terms remain defined only
for condensed phases. Charged trials under these forms are now admitted point by point, inside that domain only.
A charged trial point is admitted when it coincides with a stable density root of its own composition at the
test T and P, and the density owner's existing side classification (#423 `density_side`) places that root on the
liquid side of the composition's own mechanical loop. Declared Liquid phases already satisfy the same
classification. A charged seed or end point that is on the vapor side, has a sole root with no loop sample, or
lies away from a root is unavailable, with the cause "charged trial outside the condensed domain of
density-independent permittivity". It is never a witness and never evidence of stability. The condition reads the
state, not optimizer termination. It adds no density cutoff, tolerance or dielectric substitution. Vacuum-limit
forms (`DensityTemperature`, `DipolarPerturbation`) and neutral trials are unchanged. The 318.15 K,
5918.5286 Pa solvent-only descent at 2.3214665 mol/m³ lies on a sole-root isotherm with no loop, so it stays
refused under this rule, now for this reason. Compositions with no loop at T are deliberately under-admitted.
Admission establishes condensed density only. It does not establish that the composition lies within the
permittivity correlation's fitted range.

## Explicit charged Vapor declarations (#771)

Explicit declared charged Vapor supports are admitted under `DensityTemperature`
and retain their Vapor kind, supported ions and intensive phase electroneutrality.
Qualification requires the stated bubble, manufactured trace and supplied-point
branch checks; implementation alone is insufficient. Explicit charged Vapor under
`DipolarPerturbation` remains refused pending separate numerical qualification,
despite its vacuum limit. Its existing Liquid trials remain admitted as before.
Omitted vapor supports remain neutral-only; default trial families, the #568
condensed-domain rule, discovery initial candidates and its charged-vapor addition
veto are unchanged. The scope is explicit declared calculations and supplied-point
branch evaluation only, with no charged-vapor discovery or physical vapor-validation
claim.

## Density-correlated ion suppression (#38)

The owner adopted the quotient of the density–temperature solvent law and the
ion-specific suppression denominator on 2026-11-17. Its fixed-composition
vacuum limit is $1/D$. Supplied and optimized charged trials and discovery under
this choice require a stable liquid-side root of the trial composition. Explicit
charged Vapor is refused because the declared form lacks a unit vacuum limit.
Both rules apply at zero coefficients as well. Neutral Vapor remains available.
Liquid-side admission establishes the density branch within the finite search.

## Density-correlated susceptibility suppression (#78)

The owner chose $1+(F-1)/D$ on 2026-11-17 and admitted charged trials
at all densities and explicit charged Vapor support under the same rules
as for `DensityTemperature`. A supplied Vapor point must match its own
vapor pressure root. The owner selected the retained #771 pressure-root and
omitted-charge-phase checks at coefficients (3.62, 6.80) for qualification.
At zero coefficients the two laws agree bit for bit on the x86-64 checks.
For admitted nonzero coefficients their difference at fixed composition is
$(F-1)(1/D-1)=O(\rho_m)$ as $\rho_m\to0$. The retained vapor test has
$D-1=1.04\times10^{-7}$ and checks admission, phase kind and root matching.
The dilute-limit argument establishes the scaling of the permittivity difference.

## Explicit fast discovery (#868)

The owner adopted `Discover(mode="fast")` on 2026-10-31 for nonreacting
neutral and electrolyte fluids at fixed positive T/P with default trial supports.
Full discovery remains the default. This scoped amendment to D3/D4 permits
one reduced trial round, stopping at its first resolved conserved descent,
and at most one added two-phase declaration through the existing solver.
It omits the final stability round required by full discovery.
[ALG-STABILITY](../../../engine/docs/science/algorithms.md#explicit-fast-discovery)
owns the schedule and reporting. All finite-descent, uncertainty, charge,
density-branch and local-state admission criteria remain in force.
An admitted fast split is a local result; no admitted split in the fast trial
set establishes neither physical absence nor global stability.

## Addendum: trial search before neutral recovery (2026-11-03)

The owner adopted this scoped amendment to D6/D7 on 2026-11-03, separating it from
#976 as #987.
A public fixed-T/P flash without a caller start whose first Ipopt run ends with
coalesced phases, inside the neutral recovery domain, runs the Full trial set once
on its lower-objective single-phase declaration before recovery, charged to a
budget built like recovery's. When the search completes with no resolved descent
and no unresolved trial, the solve is refused without recovery and keeps Ipopt's
status. That outcome means no witness in the recorded trial set: a split outside
the finite set is not excluded, and a refused solve can be one recovery would have
solved. Every other declared solve, continuation, fitting and ASL keep zero trial
work. [ALG-EQUILIBRIUM](../../../engine/docs/science/algorithms.md#neutral-recovery)
owns the procedure, budget and accounting.

## Vanished reactive liquid at fixed temperature and pressure

[Issue #296](https://github.com/tannerpolley/epcsaft/issues/296) adopts the
neutral vapor reservoir plane and signed transfer on the original reaction
invariants. The bounded search covers two free phases with reachable neutral
vapor inventories and no retained vapor reaction. The exact trial driver tests
the original ionic liquid support. [Issue #301](https://github.com/tannerpolley/epcsaft/issues/301)
classifies a converged endpoint that coincides with the admitted vapor in
composition and molar volume as a return to the parent. A distinct endpoint
that misses the liquid pressure-root window stays undecided. A finite balanced
Gibbs decrease supplies a positive seed for the original split. Use the adaptive
Ipopt barrier only in that restart, because the original barrier/filter steps drove the row 45 liquid
toward zero before the balances closed. The shared driver and physical admission
still decide the returned split. [ALG-STABILITY](../../../engine/docs/science/algorithms.md#alg-stability)
owns the calculation.

## Addendum: optimizer end point kept over a displaced polish (2026-11-17, #49)

The owner adopted this addendum on 2026-11-17. A negative tangent-plane distance at a feasible trial point is sufficient for descent (D9/D10). The trial polish solves interior stationarity rows and can move to a stationary point of another basin. An optimized trial therefore reports the optimizer's end point when the optimizer's exit is optimal, the polished point is not coincident with it (`PHASE_COINCIDENCE_DISTANCE`), its distance is negative and the polished distance is not lower. At any other optimizer exit the end point is not shown to be feasible, and the trial keeps its polished result. Rejected: a polish held on the optimizer's active bounds, which would leave unconverged the trials that converge below the composition box; a curvature test, which a displaced polish that reaches a different minimum would pass; a test of the polished distance's sign, which a polish reaching the parent's own composition can pass by rounding. Evidence: 64 of 3,644 trials on the Engine MEA reference with solvent-only permittivity, none of 3,939 with density–temperature permittivity; every recorded optimizer exit is optimal. The kept point is a finite-search witness of the declared model; it carries no claim that the trial phase is inside a permittivity correlation's fitted range.

## Addendum on composition bounds in phase additions (#53)

A cold trial attempt at the Engine's default Ipopt settings, with no options
file or warm start, lists species when Ipopt ends optimal and the Engine
classifies the attempt as stalled. Each listed species ended within Ipopt's
default start push of its composition bound with a classified chemical row
above the row criterion. The list proposes omissions. Attempts at other
settings keep the trial support.

The added phase omits the listed neutral species and leaves their transferred
amounts in the donor. A listed ion keeps the trial support. If a reduced
addition encounters a topology event, discovery refuses it before any removal
solve. After a reduced solve meets the row criterion, each omitted species'
zero-row log fraction must be finite and below the composition box that the
unreduced addition would apply at these settings. Otherwise discovery advances
to the next trial. An admitted addition solves the reduced declaration and lowers
Gibbs energy by more than the existing addition margin. The rule provides
no estimate of the distance from a full-support minimum or evidence of
composition-domain applicability.

## Addendum on finite-search descent and reaction-relaxed endpoints (#266)

The Engine lead adopted the common-reference endpoint comparison on
2026-11-25. A finite bank reports its descent conclusion even when the fitted
scalar is unavailable. Evaluated supplied points do not supply the optimized
finite-set no-witness conclusion. Trial energy uncertainty can be requested on
the direct Full optimized report.

A reaction-relaxed search can stop the integral before full refinement when
the repaired endpoint difference and integral have finite, overlapping,
strictly negative intervals on bitwise equal standards. It reports the
repaired endpoint and its own error as the witness. The same comparison
applies at the 128-panel cap if refinement is incomplete. The public
two-system value comparison runs the original ladder. The integral error
accounts for a split-reference difference wherever the split inventory is
available. A qualified integral uses its own estimated interval. Final fit
acceptance fails when any stability observation has a witness, regardless of
observation order. [ALG-STABILITY](../../../engine/docs/science/algorithms.md#alg-stability)
owns the numerical comparison and reporting rules.
