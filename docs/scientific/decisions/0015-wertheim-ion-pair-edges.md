---
status: accepted
date: 2026-12-12
---

# Optional Wertheim ion-pair edges on a dissociated reference

Kind: scientific model admission.

## Choice and basis

The owner adopted [#467 R1, decision D1](https://github.com/tannerpolley/epcsaft/issues/467#issuecomment-7567937792).
Pairing can change the association free energy while the electrolyte reference
remains fully dissociated. This gives one differentiable contribution for a
state, insertion into a reference fluid and equilibrium. Treating a pair as a
new chemical species would change the species balances and reference model.

IP1 admits an explicit `ion-pair` edge between sites of opposite-sign ions
in the same pathway block. Require a positive `contact_distance` $a$ in Å,
a declared bulk relative permittivity and Debye–Hückel (DH) or primitive
mean spherical approximation (MSA) electrostatics. The edge strength is

$$
\Delta_{ij}^{\mathrm{IP}}=K^E_{ij}\,g^{\mathrm{hs}}_{ij}\,y^{\mathrm{el}}_{ij}.
$$

Use the positive Ebeling constant of Silva, Liang and Kontogeorgis (2026),
Eqs. 23–24, as a particle volume in Å³ with number densities in Å⁻³. The
packing contact and the screened-to-bare contact ratio are dimensionless.
The latter tends to one at zero screening. DH uses the edge distance as the
common contact. Primitive MSA uses the mean of the two MSA diameters and
retains the size-asymmetry correction to both screened charges. Record both
lengths when the fitted edge distance differs from the MSA contact.
[R1](https://github.com/tannerpolley/epcsaft/issues/467#issuecomment-7567937792)
gives the contact approximations, source passages and truncation bound.

Use the existing native Wertheim mass action and stationary association
Helmholtz energy. Bonding changes site fractions. Electroneutrality, screening
and any Born term still use the full dissociated amounts. One differentiated
screening evaluation feeds the strength, derivative tape and density Taylor
series. Models without these edges retain their evaluation.

## Verification and limits

Check the series domain separately from mass-action conditioning. For
$b=\ell_B |z_i z_j|/a$ up to 30, R1 bounds truncation of the 42 terms
($m=2,\ldots,43$) below binary64 unit roundoff through three derivatives
in $b$. Recompute the bound before extending the domain. Verify against the
integral, test both contacts including unequal diameters, and check state and
parameter derivatives. Test zero partner contribution, insertion with a
partner present, and the $5/4$ coefficient of the first screening correction
in the normalized dilute 2:2 mean chemical-potential shift. Include the
density-root correction at fixed temperature, pressure and molality.

[IP2](https://github.com/tannerpolley/epcsaft/issues/467#issuecomment-7676856273)
evaluated primitive-model 2:2 simulations, matched aqueous MgSO₄ refits
with a held-out 323.15 K isotherm, and conductivity-inferred LiCl
dissociation in methanol and ethanol. Adding the dissociated-reference
edge worsened all six held-out MgSO₄ osmotic rows beyond experimental
scatter ($G = -0.04372$ versus mean $u = 0.00913$, surviving all four
source-shift refits and all nine profile combinations), split in sign
between primitive MSA and DH references, and moved closer to the indirect
alcohol conductivity proxy. This choice supplies no general predictive
qualification. Decision
[D6](https://github.com/tannerpolley/epcsaft/issues/467#issuecomment-7567218672)
deferred pair-dependent screening, Born energy and permittivity because
IP2 could not isolate screening feedback from reference, contact-distance
and proxy errors.

## D7 amendment to D6

The owner admitted [symmetric variational Binding-MSA](https://github.com/tannerpolley/epcsaft/issues/602#issuecomment-7713784402)
with [ordinary ion sites and one common screening diameter](https://github.com/tannerpolley/epcsaft/issues/602#issuecomment-7713937003).
Restrict the model to two equal and opposite charges, one unweighted,
uncorrected unit site each, and one Ebeling edge. Require $0<a\le D$,
$g^{\rm hs}\ge1$, $0<b_D\le b\le30$, positive free volume and a finite
positive bulk dielectric. Outside the length restriction the stationary
equation can have three roots. The model adds no fitted parameter and
excludes Born charging. See [full EOS §6.7](../../../engine/docs/science/full-eos.md#67-symmetric-variational-binding-msa).

Predictive qualification requires the four-cell MgSO₄ comparison crossing
screening feedback with frozen and recalibrated nuisance parameters.
Asymmetric two-field BiMSA remains deferred until that test passes.
Binding Debye–Hückel and pair-dependent Born and dielectric models remain
deferred.
