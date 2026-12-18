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
excludes Born charging. See [full EOS §6.8](../../../engine/docs/science/full-eos.md#68-symmetric-variational-binding-msa).

The four-cell MgSO₄ comparison crossing screening feedback with frozen and
recalibrated Mg–water $k$ (trained on 24 Zhang et al. rows at 273.15,
298.15, 348.15 and 373.15 K) failed the predictive requirement
(`benchmarks/2026-variational-bimsa/README.md`,
[reviewed on #602](https://github.com/tannerpolley/epcsaft/issues/602#issuecomment-7720276171)).
Defining gain as reference MAE minus candidate MAE (positive reduces
error) and a win as a row with smaller absolute error, on six withheld
Zhang et al. osmotic coefficients at 323.15 K (1.0933–4.0057 mol/kg) with
each model fitted to its own $k$, the MAE rose from 0.02804 for MSA + IP1
to 0.04485 for BiMSA. This MAE increase of 0.01680 (gain −0.01680, 2 of 6
wins) exceeds the mean scatter scale of 0.00913 ($0.012\,\Phi_{\rm obs}$).
At a common calibration the gain sign reverses: −0.02691 at the IP1 fit
(1 win) and +0.03551 at the BiMSA fit (6 wins); moving IP1 alone to the
BiMSA fit gives gain −0.05231 (0 wins). At the IP1 fit, feedback raises
$\Phi$ at both endpoints by 0.07362 and 0.04964. Moving IP1 to the BiMSA
fit lowers them by 0.02545 and 0.09551. Together the changes flatten a
curve that already rises too slowly (endpoint rise 0.56650 for IP1 and
0.47247 for BiMSA versus 0.62960 observed). All four coherent source shifts
and all nine profile combinations give the same decision. Yang et al. water
activities at 323.15 K (0.2019–4.3147 mol/kg, 14 rows) and 373.15 K
(0.2432–4.1806 mol/kg, 13 rows) cannot distinguish the models at their 95%
expanded uncertainty of about 0.050 (absolute gains below 0.0051). On the
15 primitive 2:2 Ewald points at 298.15 K (0.0001–1.5 mol/dm³), BiMSA
gives $\Phi$ MAE 0.06914 versus 0.06647 for MSA + IP1 and 0.02006 for
unpaired MSA.

Symmetric BiMSA therefore remains admitted only within the restrictions
above and carries no predictive qualification for aqueous MgSO₄ or mixed
brines. The comparison assumed liquid solutions under conditional transfer
of the 298.15 K Held–Cameretti–Sadowski packet. It did not test
precipitation or global stability, and its 373.15 K pure-water standard is
metastable. Asymmetric two-field BiMSA, Binding Debye–Hückel and
pair-dependent Born and dielectric models remain deferred.
