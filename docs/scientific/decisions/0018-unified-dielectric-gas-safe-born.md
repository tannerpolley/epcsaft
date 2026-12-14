---
status: accepted
date: 2026-12-14
---

# Unified dielectric response and gas-safe Born charging

Kind: scientific model admission.

## Choice and basis

The owner adopted D2 in the [settled #598 design](https://github.com/tannerpolley/epcsaft/issues/598#issuecomment-7709129999).
A fixed solvent-ratio expansion can leave a finite shell in vacuum. At
298.15 K on the water/Na⁺/Cl⁻ ray (0.96, 0.02, 0.02), the legacy control
retains about −1.70 in reduced Born energy and a −82.66 RT pair shift.
Admit two opt-in bulk laws for a continuous density path from gas to brine.
Keep all existing permittivity and Born forms and defaults bit-for-bit unchanged.

- `local-field-density` (`PermittivityForm::LocalFieldDensity`) uses D1
  with partial densities or D1m with a common reduced density.
- `local-field-density-ion-suppression`
  (`PermittivityForm::LocalFieldDensityIonSuppression`) adds D2 to either
  reduction. Only the orientational response is attenuated by
  $F_s=(1+Q_s)^{-1}$ with $Q_s\ge0$.

For $U=1+A+5B$, $A\ge0$ and $0\le B<1$, the quadratic
$2(1-B)\epsilon_b^2-U\epsilon_b-(1+2B)=0$ has roots of opposite sign.
Its physical root is
$\epsilon_b=(U+\sqrt{U^2+8(1-B)(1+2B)})/[4(1-B)]$.
Substitution of $1+q$ gives $2(1-B)q^2+(3-C)q-C=0$ with $C=A+9B$.
Use the [cancellation-free forms](../../../engine/docs/equations.md#local_field_dielectric_response)
on either side of $C=3$. Require finite $q>0$ on susceptible states and
$q=0$ at vacuum or on a response-free face. For $0<q<2^{-53}$ accept
binary64 $\epsilon_b=1$ and retain $q$ independently.

Under [ADR 0003](0003-explicit-parameter-inputs.md), the explicit
`local_field_orientation_law` enum and its coefficients select the correlation.
Component names, citations and packet identities never select physics.
[ADR 0011](0011-optional-dipole-dipole-term.md) keeps optical polarizabilities
and dielectric dipoles separate from all residual multipoles.
Use modern Engine constants throughout. For historical R8-97 replay the caller
normalizes release inputs once using
$r=(N_{A,L}/N_{A,E})(\epsilon_{0,E}/\epsilon_{0,L})$,
$\alpha_E=r\alpha_L$ and $\mu_E=\mu_L\sqrt{r k_E/k_L}$.
This preserves both response prefactors at the same molar density.
The [versioned constants](../../../engine/docs/equations.md#iapws_r8_97_orientation_factor)
apply without a runtime switch.

Admit `direct-gas-safe` and experimental `c1-shell` as alternative
[charging works](../../../engine/docs/science/full-eos.md#7-canonical-born-source-reconciliation).
Both vanish in vacuum. C1 uses competing density-dependent solvent loadings
and a shell susceptibility proportional to the bulk susceptibility.
Exclude constant inner-dielectric remnants, fixed solvent-ratio expansion
on these paths, phase switches and arbitrary density joins.

## Verification and limits

The [02b matched comparison (§5.5.1) and C1 law (§5.5.4, Eq. 5.30)](https://github.com/tannerpolley/epcsaft-validation/blob/main/research/2026-12-frontier-eos-program/02b-ion-multipoles-solvation-and-ranked-candidates.md)
match insertion energies at 298.15 K and 1 bar. For five alkali halides,
the mean absolute error in limiting formula volume fell from 2.53 for
legacy Figiel to 1.21 cm³/mol for direct D1. C1 gave 1.84, 3.18 and
4.82 cm³/mol at reference loadings 0.1, 1 and 10. Adding HCl and Na₂SO₄
changes the ranking. This evidence gives C1 no general advantage.
Exclude the falsified C2 nonlinear cavity (Trap #14), which overresponded
to compression and gave 17.78 cm³/mol on the five salts.

A compact $C^3$ join ending at 20 mol/m³ changed $P_{\rho_m}/(RT)$
from 0.686 to −3.031 at 10 mol/m³ before returning to 0.526 at 20 mol/m³.
Reject introduced spinodals even for smooth joins. Verify the first dielectric
virial, zero charging intercept, pressure slopes and derivatives through third
order. Pure-water agreement cannot qualify mixtures or brines.
[ADR 0012](0012-native-tangent-plane-phase-discovery.md) remains in force.
The vacuum limit alone gives no new certification for declared charged-vapor
equilibrium in `stoichiometry.cpp`.
