---
status: accepted
date: 2026-10-16
---

# Admit an optional Gross quadrupole–quadrupole residual term

Kind: scientific model admission (#574). This partially supersedes ADR 0006 for
the quadrupole and combined terms and extends ADR 0011.

## Context

ADR 0006 retired the residual point-multipole family; ADR 0011 readmitted the
Gross–Vrabec dipole–dipole term. CO2, N2 and aromatics lack the standard PCP-SAFT
quadrupole treatment. Gross (2005, AIChE J. 51:2556) gives it with tabulated,
independently measured moments and no extra adjustable parameter.

## Decision

- **Opt-in choice.** The `polar` kind gains the choice `quadrupole-quadrupole`.
  `none` stays the default.
- **Inputs.** Every selected component supplies `quadrupole_moment` in
  `debye * angstrom` and `quadrupole_count` (n_Q, dimensionless), finite and
  non-negative; zero is allowed. Each single-term choice rejects records
  for the other moment as unconsumed.
- **Equations.** Gross (2005) Eqs. 8–10 and 12–19 with Table 2, as in
  [equations](../../../engine/docs/equations.md#quadrupolar_helmholtz). The
  two-body third-order integral is zero (Eq. 14). ε_ij = √(ε_iε_j) without k_ij;
  m_ij = √(m_im_j) and m_ijk = (m_im_jm_k)^{1/3} with **no chain-length cap**. The
  source prints none; the m ≤ 2 cap is the Gross–Vrabec (2006) dipole convention
  and applies after mixing only for DD. The moment bridge is the dipole's debye constant, which
  uses the CODATA 2018 vacuum permittivity.

- **Where the equation lives.** Contributions evaluates both terms in one
  multipole function that keeps the dipole's operation order, sharing η, σ_i, ε_i,
  the Padé form and the J-polynomial helper on the same tape. The helper no longer
  caps; the dipole caps its own chain arguments. For single-term models, the result
  member `dipolar` carries the declared contribution.
- **Unchanged models.** An undeclared family evaluates no multipole code, and the
  dipole values are bit-identical to those before this decision.
- **Comparisons.** Polar models are compared only with their own parameters
  (ADR 0011).

## Amendment adopted 2026-12-12

[#466](https://github.com/tannerpolley/epcsaft/issues/466) supersedes the
single-term restriction. The combined choice takes both explicit moment
and count sets and admits the sum of the dipole–dipole, quadrupole–quadrupole
and Vrabec–Gross (2008) Padé $[2/1]$ dipole–quadrupole contribution $a^{\mu Q}$.
The dipolar clamp for $m_i>2$ follows
[ADR 0011](0011-optional-dipole-dipole-term.md). The Gross (2005)
quadrupole term remains uncapped. The neutral `dipole-quadrupole` choice
sums three separate Padé fractions and requires an explicit DD policy.

> Adopt Vrabec–Gross DQ in the FeOs 0.10.1 DQ35 convention, with −9πr/4 for A₂, +π²r² for A₃, FeOs ADQ/BDQ/CDQ and α=1.1937350, and m̂ᵢ=min(mᵢ,2) before the geometric means in DQ integrals only, keeping physical mᵢ in packing and reduced moments, DD mixed-capped and QQ uncapped.

[Addendum 1, source-fluid and long-dipole evidence tables](https://github.com/tannerpolley/epcsaft/issues/466#issuecomment-7667170205)
compares the sign conventions on 220 density paths and the chain rules on 72
mixture states. These checks establish the numerical convention. They do
not establish global regularity or experimental mixture accuracy.

Under [#475 D2, slice P1](https://github.com/tannerpolley/epcsaft/issues/475#issuecomment-7567615903),
$Q$ stays fixed by default and may be active, in which case the fitted
moment is an effective parameter of a documented refit.

The optional reciprocal `k_ij_qq` and `k_ij_mu_q` are empirical project
extensions. Each multiplies its own unlike second-order summands by
$1-k_{ij}$, leaving triplets and dispersion untouched. They require separate
qualification with matched parameters. The multiple-quadrupole warning below
still applies.

## Validity and verification

The constants were fitted to two-centre Lennard-Jones plus point-quadrupole
simulations over elongations 0 ≤ L* ≤ 0.8 (m up to 1.8447) and
0.5 ≤ T/T_c ≤ 0.99, with (Q*²)² ≤ 4 in the 2CLJ reduction, for linear symmetric
molecules. Larger m (benzene, m = 2.2463) is the source's own extrapolation. The
source finds its mixing rule unsuitable for real mixtures with more than one
quadrupolar component (benzene + CO2, Figure 20 and Conclusions); the CO2/N2
bubble-point check is a code-identity test of that rule, not validation.

No claim is made for ions or electrolyte combinations, or for composition
derivatives above first order along an absent quadrupolar species (the dipole's
A2-only limit).

Numerical evidence lives in
[the quadrupole benchmark](https://github.com/tannerpolley/epcsaft-validation/blob/main/benchmarks/2026-polar-quadrupole/README.md)
and `engine/tests/eos/test_quadrupolar.py`.
