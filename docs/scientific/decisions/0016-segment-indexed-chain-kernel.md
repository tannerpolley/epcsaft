---
status: accepted
date: 2026-12-12
---

# One segment-indexed kernel for chains and copolymers

Kind: scientific model and computational architecture.

## Choice and basis

The owner adopted [#468 O1 and O4](https://github.com/tannerpolley/epcsaft/issues/468#issuecomment-7567668525)
with the [revised conventions](https://github.com/tannerpolley/epcsaft/issues/468#issuecomment-7568138053)
and [source findings](https://github.com/tannerpolley/epcsaft/issues/468#issuecomment-7568699232).
Separate homogeneous and heterogeneous model classes would duplicate the
chain equations and derivative paths. Use one segment view for hard spheres,
chain bonds and dispersion in `contributions/helmholtz.hpp` and for site
contacts in `contributions/association.hpp`. Both heterosegmented group
contribution (G2–G4) and copolymers (P3) use this view.

- The optional group block gives each row's parent component, weighted
  segment count, size and energy, plus bond counts, group-pair corrections
  and the site-to-row map where needed. Count each physical bond once.
  Segment fractions alone cannot distinguish an alternating chain from a
  diblock of the same composition.
- Without the block, use one row per component and $m_i-1$ self bonds from
  the active segment count. Preserve the original operation order. Check
  bitwise agreement of contributions, pressure, fugacity coefficients and
  actions, including the equivalent explicit one-row declaration.
- [ADR 0003](0003-explicit-parameter-inputs.md) applies. Materialize named
  group tables into explicit records with their source, group counts and
  rule. The native calculation consumes numerical values and topology.
  Group-row parameters are fixed in this scope.

## Evidence and limits

Tihić et al. (2008) supply simplified PC-SAFT parameters. Admit their
materialization for pure components only. Their mixture curves require the
simplified mixing law, which remains outside this admission.

For the Sauer and Rehner tables admit at most one polar or associating group
per molecule, allowing several sites on it. The grouped scope excludes
cation mixing, quadrupoles, pathway weighting and group
temperature-dependent size correlations. Compare like contributions with
the pinned FeOs model at unit molecular dispersion scaling. At nonunit scaling
use Rehner Eq. 26 in both pair orientations because the pinned implementation
scales only one triangle. Agreement between implementations alone cannot
establish experimental accuracy.

## Charged groups and molecular screening

Under [D8](https://github.com/tannerpolley/epcsaft/issues/597#issuecomment-7713606803)
and [#603](https://github.com/tannerpolley/epcsaft/issues/603), admit charged
parents. A separate ordered graph assigns physical centers to packing rows.
Several centers may share one row. Their signed charges obey
$\sum_a q_{ia}=Z_i$ exactly. Only the molecular integer enters inventories,
electroneutrality, electrical work, Born work and DH/MSA screening. Ideal mixing
counts the molecule once. Apply the molecular-ion diameter and dispersion
rules by parent. Grouped MSA requires explicit molecular screening diameters.

The form-factor-only diagnostic leaves the energy and molecular Debye limit
unchanged. The charged-hard-chain option is a derived, experimental pePC-SAFT
bonding perturbation on the molecular DH/MSA reference. Allocate each physical
link against an existing packing bond, retaining its neutral contribution.
The cavity normalization vanishes at zero screening but can change the
leading Debye coefficient. Ascani Part I screens disconnected monomers,
so this option does not establish recovery of that model or preservation of
the molecular limiting law.

Following 04-universal-mixtures-and-roadmap §4.5, line 507, refuse graph
polarization and self-energy. The same polarization cannot also enter through
a fitted fluid permittivity, orientation or dipole work. Graph transfer work
would overlap molecular Born or shell work. Full finite-wave-number RPA
and its overlap subtraction remain with Candidate 11. See
[Full EOS §6](../../../engine/docs/science/full-eos.md#67-localized-charge-centers).

## Hydrate comparison

The owner adopted O5 independently of the chain model. For the cage phase in
[ADR 0013](0013-pure-solids-one-driver.md), distinguish two comparisons.

- **A23a decides agreement for the same law.** Use an independent bracketed
  onset solve for CH₄ and CO₂ in water with matched FeOs fluid inputs,
  reference pressure, absolute empty-lattice volume and occupancy constants.
  Evaluate the pure-liquid water reference at both pressures. The relative
  pressure limit of $10^{-6}$ applies only to this comparison. For brine,
  reconstruct water activity at each trial from standalone brine and pure
  liquid fugacities of the same model. Verify that the dimensionless
  affinity contains $+\ln a_w$ within the onset-row criterion.
  [Addendum 2](https://github.com/tannerpolley/epcsaft/issues/468#issuecomment-7568298710)
  separates the constant lattice-minus-liquid volume approximation.

- **A23b reports experimental deviations.** Compare pure water and the de Roo
  and Dholabhai NaCl series alongside measurement uncertainties and published
  deviations for matching systems where available. Diagnose discrepancies.
  The source review found no matching occupancy-source deviation for those
  brine rows. An aggregate average deviation supplies no pointwise tolerance.
  Neither comparison establishes accuracy before the fluid records, lattice
  reference and occupancy ranges are documented and tested.
