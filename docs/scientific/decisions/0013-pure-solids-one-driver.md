---
status: accepted
date: 2026-10-16
---

# Pure stoichiometric solids and cage hydrates in the one equilibrium driver

Kind: computational architecture.

The owner adopted option (a) and its
[implementation](https://github.com/tannerpolley/epcsaft/commit/6eda528fe3d87ef58ceae2d09348faa7ad9e85fe) on
2026-10-16 after independent readiness review (former #573).

## Setting

- ADR 0009 and `ARCHITECTURE.yaml` excluded solids, so the Engine could not
  express salt solubility or precipitation.
- Lithium extraction from concentrated brines needs saturation indices and
  precipitated amounts. The salting-out LLE and solid saturation share one
  aqueous phase.

## Alternatives

- (a) A native pure-solid phase in the existing driver.
- (b) Couple PHREEQC (Pitzer) or Reaktoro, with the Engine supplying activities.

## Choice: (a)

- A pure stoichiometric solid has one coordinate, its amount n_s ≥ 0.
- Its standard Gibbs energy is g_s = Σ ν_s,i g_i + RT ln K_s^ρ(T, P°) + V_s (P − P°)
  (EqID `solid_standard_gibbs`). The existing reaction-reference transfer converts
  the sourced dissolution constant to the Engine density basis at the declared
  reference pressure P°, which is required; unset is refused.
- The objective gains n_s g_s/RT, the material balance gains Bν_s n_s, and the solid
  has no chemical row in the Ipopt problem. The amount bound then gives the
  complementarity n_s ≥ 0, SI_s ≤ 0, n_s SI_s = 0.
- One classification at the Ipopt endpoint makes the declaration square for polish
  and actions: a present solid gets the row g_s/RT = λ·Bν_s; an absent solid gets
  n_s = 0. The bounded active set below supersedes the original single
  correction after polish.

- Lead decision, 2026-10-16 (delivered review r1): a solid is present when
  n_s/N_feed exceeds its bound multiplier z_s = −A_s/RT, the complementarity
  indicator. The first rule, the scaled affinity against the row criterion,
  started a stable solid absent at small excess feeds, and with a second free solid
  the single flip round then failed.
- A `Pinned(0)` solid reports its saturation index without precipitation.

[ALG-EQUILIBRIUM](../../../engine/docs/science/algorithms.md#alg-equilibrium) owns the
method and [formulation](../../../engine/docs/equilibrium/formulation.md) the physical
meaning.

## Evidence

- One activity model per calculation and one driver.
- Exact derivatives: the solid term is linear in n_s; ∂g_s/∂P = V_s at fixed T.
- PHREEQC takes no external activities. Reaktoro would be a second solver
  without exact curvature.
- Halite in water at 298.15 K with the Held 2014 strategy-2 NaCl set
  (`engine/tests/equilibrium/test_pure_solid.py`): solubility 6.2989 mol/kg against
  Clarke–Glew 1985's 6.1476 (+2.46 %, tolerance 3.0 %); saturation index within
  0.032 of PHREEQC `pitzer.dat` at 5–6 mol/kg.

## Pure-solid scope adopted 2026-12-12

The following amendments extend the fixed-T,P case. Numerical evidence above
applies only to its stated system. Each mineral and parameter set needs its
own qualification.

- **S6.** Keep the endpoint classification for pure stoichiometric solids.
  After polish, remove nonpositive present amounts and consider supersaturated
  absent free solids. Use the frozen-state linear program shared with
  [ADR 0012](0012-native-tangent-plane-phase-discovery.md) to select
  independent columns. Require improvement beyond the existing addition
  margin. For $N_s$ declared solids allow at most $N_s+1$ rounds.
  Report unresolved violations with the candidate.

- **Ties.** On an optimal face maximize amounts lexicographically, in order
  of present fluids, solids and entering candidates, each in declaration
  order. For duplicate solids with proportional conserved columns and
  matching proportional Gibbs energies the first declaration represents
  the total. Later copies report zero amount, zero saturation index and
  `tied_with`. The split is nonunique. Allow two-sided actions only when
  the tie persists in both directions. An individual change in $\ln K$ or
  a polymorph crossing with distinct entropy or volume can break the tie
  and requires `PhaseBoundaryNotDifferentiable`.

- **S7.** Admit pure solids in fixed-T,P `stability_test` and `Discover`.
  A positive saturation index beyond projected uncertainty for an absent
  free solid with a conserving split is a witness. For `Pinned(0)` report
  prevented precipitation and preserve the constrained verdict.

- **S8.** Admit PH/PS with solid caloric records. Check entry and exit at
  each candidate's own temperature and pressure. At fixed PH accept higher
  entropy, at fixed PS lower enthalpy. Comparing Gibbs energies across
  temperatures would select the wrong extremum.

- **P5 and D4.** Declare presence per path segment. At onset or exhaustion,
  pin the amount to zero and impose zero saturation index with a released
  intensive or feed coordinate. Admit solubility, melting, sublimation and
  triple-point loci under [ADR 0017](0017-equilibrium-specifications-and-paths.md).
  Evaluate solid enthalpy at system pressure for the slope comparisons.

See [#472 S6–S8](https://github.com/tannerpolley/epcsaft/issues/472#issuecomment-7566769484),
[selection and ordering](https://github.com/tannerpolley/epcsaft/issues/472#issuecomment-7567275850),
[tie-preserving actions](https://github.com/tannerpolley/epcsaft/issues/472#issuecomment-7567390611)
and [#473 P5/D4](https://github.com/tannerpolley/epcsaft/issues/473#issuecomment-7567742169).

## Cage hydrates adopted 2026-12-12

[#468 O2](https://github.com/tannerpolley/epcsaft/issues/468#issuecomment-7567668525)
admits a van der Waals–Platteeuw cage block on a solid in the same driver.
Use a rigid water lattice and two-parameter occupancy constants within
their stated ranges. Specify cage multiplicities per mole of lattice
water explicitly for sI, sII or sH. Neutral guests occupy cages
according to fluid fugacities. Water activity uses the same model's pure
liquid reference. Count lattice water and trapped guests in the balances.
Excluded guests have zero occupancy in that cage.

At fixed T,P, a zero-pinned hydrate reports its saturation index and
occupancies on the solved fluid state. For onset, pin hydrate amount to
zero and solve one saturation row with either T or P free. Solve each competing structure separately. Report a
structure only if every other candidate is unsaturated or at saturation
within the row criterion at that state. Report coincident onsets together.

For a free amount, the occupancy gradient vanishes at zero hydrate amount.
Use [sequential classification](https://github.com/tannerpolley/epcsaft/issues/468#issuecomment-7568138053)
instead of the pure-solid endpoint rule. Solve absent first. If $A_H>0$,
introduce the hydrate with the incipient occupancies and solve with normalized
cage fractions. Allow one return to absent if its amount vanishes. Report
a remaining classification violation. [ADR 0016](0016-segment-indexed-chain-kernel.md)
distinguishes numerical agreement from experimental comparison.

## Limits

The cage decision excludes guest–guest interactions, lattice distortion,
Kihara integration, hydrate calorics, discovery, continuation and caloric
flashes. Onset excludes reactions, two free intensives and solved-state
actions. The pure-solid extensions above do not apply to cage hydrates.

Pure-solid qualification retains one neutral solvent and charge-neutral
dilution. Physical qualification for mixed-solvent precipitation awaits a
traceable joint parameter packet. Solid solutions remain deferred pending
a named system, data and a decision on incipient composition. Kinetics
and the Newton attempts remain excluded for solids. This amendment leaves
the exclusions for caloric fit observations, critical, envelope and
azeotrope conditions in place.

## Outlet enthalpies and candidate-solid records

Under [#601](https://github.com/tannerpolley/epcsaft/issues/601), a declared
equilibrium exposes each fluid phase's extensive `PhaseEnthalpy` and each
pure stoichiometric solid's extensive `SolidEnthalpy`. They use the solved
amounts, thermal reference completion and system pressure of `SystemEnthalpy`.
Their sum gives the system enthalpy. A charge-gauge shift cancels in each
electroneutral fluid phase. Each selector follows its own declaration order.

The ASL callbacks `epcsaft_equilibrium_phase_enthalpy` and
`epcsaft_equilibrium_solid_enthalpy` include first-order and value-only
variants. The default `epcsaft.asl.equilibrium.v9` retains its wire format,
admission conditions and requirement that every declared solid be present.
See [#355](https://github.com/tannerpolley/epcsaft/issues/355).

At fixed temperature and pressure, `epcsaft.asl.equilibrium.v10` admits an
ordered set of free candidate pure solids beside one free liquid or two
free fluids, one liquid and one neutral vapor. The pair retains the v9
identity-component and minimum-gap checks. S6 selects the solid assemblage.
Strict absence gives zero amount, enthalpy and actions while the dissolved
state and negative saturation index retain their smooth actions. Strict
presence uses the saturation equations. Weak activity requires directional
analysis. Simultaneous events use `solid_boundary_complementarity_action`.
Smooth callbacks refuse switching derivatives with
`PhaseBoundaryNotDifferentiable`. Value-only reads may return an admitted
limiting state.

The tie, source-domain, thermal, stability, phase-identity and numerical
requirements still apply. A zero pin remains a constrained observation.
Candidate records exclude pins, solid solutions, cage hydrates, kinetics,
discovery searches and solid PH/PS specifications.
