---
status: accepted
date: 2026-12-12
---

# Equilibrium specifications and phase-boundary paths in one driver

Kind: thermodynamic conventions and computational architecture.

The owner admits the following declarations under
[ADR 0009](0009-general-platform-one-driver.md). Independent flash, membrane
and diagram solvers would duplicate balance, reference and derivative rules.
Use the shared native rows and exact curvature. Newton eligibility stays
unchanged. This decision defines scope. The issues retain implementation
and qualification evidence.

## Volume, energy and open systems

Apply the [#472 plan](https://github.com/tannerpolley/epcsaft/issues/472#issuecomment-7566769484)
with [revised conventions](https://github.com/tannerpolley/epcsaft/issues/472#issuecomment-7567275850)
and [corrected checks](https://github.com/tannerpolley/epcsaft/issues/472#issuecomment-7567390611).

- **S5.** Admit reacting, ionic and multiphase fluid TV and UV with reaction
  standards at fixed source pressure. Minimize Helmholtz energy at fixed T,V
  or maximize entropy at fixed U,V with conserved balances and phase charge
  constraints. With fixed-source standards the mechanical volume equals
  the pressure derivative of Gibbs energy. A system-pressure standard can
  contribute its own pressure derivative. Refuse it on volume or internal
  energy rows, including discovery. Defer the coupled Gibbs-volume and
  internal-energy formulation (S5b). These restrictions leave PH/PS intact.

- **S10.** At fixed T,P pair each independent, charge-neutral titrant
  direction with a defining condition in a named phase. Admit fugacity,
  vapor partial pressure, water activity, loading, pH and pe or equivalent
  Eh. Require nonnegative feeds over the joint bounds, independent conserved
  directions and a full-rank response to the titrants. A redox condition
  needs a declared half-reaction with signed electron stoichiometry and a
  matching standard state. Test stability at the closed, solved inventory.
  Discovery with titrants remains excluded.

- **pH convention.** Use $-\log_{10}[\gamma_H^{*,(m)}m_H/m^\circ]$ for the
  declared hydrogen ion in the declared solvent, with a molal infinite-dilution
  reference and $m^\circ=1$ mol/kg. This single-ion activity depends on the
  EOS convention. Only neutral combinations are convention-independent.

- **S11.** Model Donnan charge with a declared, parameterized carrier
  confined by its phase support. Count it once in the species sum for
  electroneutrality in each phase and in the feed. A carrier-free charge
  offset would expose a net-charged composition to the EOS and is excluded.
  Use $\phi_p=-F\psi_p/(RT)$ relative to a common gauge, so a permeating ion
  satisfies $\Delta(\mu_i/RT)-z_i\Delta\phi=0$. A phase pressure offset can
  be specified or solved against a phase volume subject to S5.

Under S3, `fast-tested` discovery requires one completed Full trial round on
the returned candidate even when Fast found no witness. An incomplete Full
round returns `incomplete` and retains the candidate. The flash interface
propagates that outcome. The reduced `fast` search and the finite-evidence
limits of [ADR 0012](0012-native-tangent-plane-phase-discovery.md) remain distinct.

## Paths and loci

Follow the [#473 plan](https://github.com/tannerpolley/epcsaft/issues/473#issuecomment-7567345075),
[rank and event revisions](https://github.com/tannerpolley/epcsaft/issues/473#issuecomment-7567635615)
and [redistribution correction](https://github.com/tannerpolley/epcsaft/issues/473#issuecomment-7567742169).

- In a path cell, release one coordinate for each pin and scalar condition.
  These coordinates can be T, P or bounded affine feed changes. Multiple
  zero-pinned phases can share a cell with independent feed coordinates
  $\xi_1,\xi_2$. Keep natural stepping as the default and for parameter paths.
  Linear ties describe straight paths. Optional Keller pseudo-arclength adds
  a scaled arclength row along the path tangent to follow folds. Retain the
  Michelsen envelope condition for critical passage. Use the event quantity
  on both sides to orient changes of phase set. Fluid appearance requires the explicit
  monitor in ADR 0012. [ADR 0013](0013-pure-solids-one-driver.md) governs
  solid events and pinned loci.

- Admit invariant segments only when the null space of the fixed-control
  reduced Hessian matches the redistribution directions at fixed compositions
  and densities. Compute these from the conserved amount columns of free
  fluids and active free solids, excluding path and tie rows from the
  curvature test. Require positive transverse curvature beyond rounding
  uncertainty before removing the redistribution directions.

- A mixture critical cell uses the critical mode and cubic condition with
  the corresponding released coordinates. A true critical endpoint couples
  that phase to a distinct zero-pinned spectator and requires full numerical
  rank of the coupled Jacobian. A continuation stop alone cannot establish
  an endpoint. Adjacent three-phase states below the endpoint temperature
  identify an upper critical endpoint (UCEP). States above identify
  a lower critical endpoint (LCEP). Retain an unresolved side when
  uncertainty obscures the distinction.

- For a heteroazeotrope, the zero-pinned vapor composition must equal the
  amount-weighted composition of two distinct liquids with resolved positive
  amounts. Preserve total amount. Coalesced liquids cannot establish this
  condition.

Judge Scott–van Konynenburg Types I–V against reference packages on
identical parameters. The #473 comparisons use TeQP, FeOs and Clapeyron
with recorded reference refinement. Report observed connections and
compatible types. A cut through a distinguishing connection precludes
a unique classification. A budget stop
or unlocated event leaves the type undetermined. Type VI is outside the
required comparisons. Package agreement alone cannot establish the topology
of an experimental system.
