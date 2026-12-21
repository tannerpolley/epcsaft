# Full EOS scientific specification

This document owns symbols, bases, source applicability and EOS conventions.
It states required behavior, not installed availability. The canonical
[equation definitions](../equations.md) are edited once; repeated derivations
below explain their meaning. [Algorithms](algorithms.md) own numerical methods.
Correct mathematics is not weakened to match an implementation defect.

## 1. Sources and evidence classes

| ID | Source | Use |
|---|---|---|
| Gross2001 | Gross and Sadowski, *Ind. Eng. Chem. Res.* 2001, 40, 1244-1260, DOI `10.1021/ie0003887` | PC-SAFT hard-chain, dispersion, pressure, chemical potential, fugacity, and residual properties |
| Gross2006 | Gross and Vrabec, *AIChE J.* 2006, 52, 1194-1204, DOI `10.1002/aic.10683` | Optional dipole-dipole term, Eqs. (7)-(16) and Table 1 constants; Table 2 PCP-SAFT parameters (ADR 0011) |
| Gross2005 | Gross, *AIChE J.* 2005, 51, 2556-2568, DOI `10.1002/aic.10502` | Optional quadrupole-quadrupole term, Eqs. (8)-(19) and Table 2 constants; Table A1 PCP-SAFT parameters (ADR 0014) |
| Gross2002 | Gross and Sadowski, *Ind. Eng. Chem. Res.* 2002, 41, 5510-5515, DOI `10.1021/ie010954d` | Association mixing for associating systems |
| Chapman1990 | Chapman et al., *Ind. Eng. Chem. Res.* 1990, 29, 1709-1721, DOI `10.1021/ie00104a021` | Wertheim association energy and site-fraction equations |
| Bulow2019 | Bülow et al., *Fluid Phase Equilibria* 2019, 492, 26-33, DOI `10.1016/j.fluid.2019.03.010` | Debye-Huckel contribution with composition-dependent dielectric treatment |
| Figiel2025 | Paul Figiel, Gangqiang Yu, and Christoph Held, *Ind. Eng. Chem. Res.* 2025, 64(18), 9406-9418, DOI `10.1021/acs.iecr.5c00475` | Fitted Born diameter, SSM+DS Born term, solvation factor, dielectric rule, fugacity relations, and electrolyte reference-state equations |
| Ji2012 | Ji, Held, and Sadowski, *Fluid Phase Equilibria* 2012, 335, 64-73, DOI `10.1016/j.fluid.2012.05.029` | Fully dissociated ionic-liquid model with dispersion among all ion pairs |
| Figiel2025SI | Official ACS supporting information, DOI `10.1021/acs.iecr.5c00475.s001`, Figshare article `28888514`, file `54030209`, MD5 `4c3d3964d6e61b908c3ce3b17bb4e6b0` | Comparison of direct, SSM, and SSM+DS formulations and retained validation evidence |
| Figiel2026Correction | Figiel, Yu, and Held, *Ind. Eng. Chem. Res.* 2026, DOI `10.1021/acs.iecr.6c01415` | Authoritative corrected text of Figiel2025 Eq. (7): restores the missing bracket and replaces the second `epsilon_r,bulk` with `epsilon_r,ion` |
| Zuber2014 | Zuber et al., *Fluid Phase Equilibria* 2014, DOI `10.1016/j.fluid.2014.05.037` | Ion-specific dielectric suppression, Eqs. (8)--(10) and Table 2 |
| Yang2024 | Yang, Kontogeorgis, and de Hemptinne, *Fluid Phase Equilibria* 2024, 583, 114103, DOI `10.1016/j.fluid.2024.114103` | Schreckenberg/Uematsu--Frank density-and-temperature dielectric model, Eqs. (1a), (2a), and (2b), and solvent parameters |
| Rueben2024 | Rueben et al., *J. Chem. Eng. Data* 2024, DOI `10.1021/acs.jced.4c00347` | Partial-density perturbation-theory dielectric model, Eqs. (4)--(6), and PT2 ion parameters |
| Perdomo2025 | Perdomo et al., *Comput. Chem. Eng.* 2025, 194, 108977, DOI `10.1016/j.compchemeng.2024.108977` | Read-only NaCl--water vapor/liquid endpoint diagnostic; not an ePC-SAFT parameter source |
| Held2008 | Held, Cameretti, and Sadowski, *Fluid Phase Equilibria* 2008, 270, 87-96, DOI `10.1016/j.fluid.2008.06.010` | Source-complete water plus all 29 Table 2 ion parameters and fully dissociated water-electrolyte formulation; package reference domain 298.15 K and 1 bar |
| Bulow2021 | Bülow, Ascani, and Held, *Fluid Phase Equilibria* 2021, 537, 112989, DOI `10.1016/j.fluid.2021.112989` | Linear ion-mole permittivity rule (§2.3, Table 5) and Born charging work (Eq. 24) for salts in an ionic liquid, with no neutral species |
| Held2014 | Held et al., *Chem. Eng. Res. Des.* 2014, 92, 2884-2897, DOI `10.1016/j.cherd.2014.05.017` | Affine `k_ij(T)` laws of Tables 1-2 (pp. 2888-2889), temperature-law falsifiers; the text after Eqs. (21)-(22), the ion diameter from zero like-ion dispersion (§4) |
| Uyan2015 | Uyan et al., *Fluid Phase Equilibria* 2015, 393, 91-100, DOI `10.1016/j.fluid.2015.02.026` | Quadratic `k_ij(T)` at 298 K, Eqs. (26)-(27), and the Wolbach--Sandler volume correction outside the square root, Eq. (9) and Table 5; Eqs. (10)-(11), the ion diameter from zero like-ion dispersion (§4) |
| Bulow2021MDEA | Bülow et al., *Ind. Eng. Chem. Res.* 2021, 60, 6327-6336, DOI `10.1021/acs.iecr.1c00176` | Cubic water--MDEA `k_ij(T)`, Eq. (26) and Table 3, temperature-law falsifier only |
| Ascani2022 | Ascani, Sadowski, and Held, *J. Chem. Eng. Data* 2022, 67, 1972-1984, DOI `10.1021/acs.jced.1c00866` | Case Study 2 component, association, `k_ij`, `l_ij`, and `k_ij^hb` records at 298.15 K |
| AscaniHeld2021 | Ascani and Held, *Z. Anorg. Allg. Chem.* 2021, 647, 1305-1314, DOI `10.1002/zaac.202100032` | Original Born equation and combined solvent-mass/ion-mole dielectric rule |
| Hong2027 | Hong et al., *Sep. Purif. Technol.* 2027, 422, 140522, DOI `10.1016/j.seppur.2026.140522`, with supporting information Table S1 | Non-ionic pathway-weighted reactive cross-association: the symmetric reactive-site correction, Eqs. (7)-(10); the two-pathway blend, Eqs. (11)-(12); Tables 1-3 parameters as test declarations |
| HamerWu1972 | Hamer and Wu, *J. Phys. Chem. Ref. Data* 1972, 1, 1047-1100, DOI `10.1063/1.3253108`; official NIST PDF SHA-256 `8399084b29b4db4ce35ab47ed679446dbedb9bf1686f99f43fce7b2073ee4beb` | Practical molal osmotic-coefficient definition and aqueous NaCl comparison value |

Each equation below has one status:

- **source equation**: a direct mathematical transcription from the cited
  source;
- **exact derivation**: algebra or thermodynamic differentiation of named
  source equations;
- **implementation convention**: an explicit indexing, unit, or interface choice;
- **bounded empirical relation**: a source correlation used only in its
  retained domain.

### Archive distillation anchors

The clean implementation was distilled from the read-only lab at
`tannerpolley/ePC-SAFT-lab`; it was not independently reconstructed from this
specification alone. The principal archived owners are:

| Clean family | Archived owner or evidence |
|---|---|
| Hard-chain and dispersion | `packages/epcsaft/src/epcsaft/native/eos/residual/cppad/hard_chain_dispersion.h` |
| Association | `packages/epcsaft/src/epcsaft/native/eos/residual/contributions/association.cpp` and the archived association tests |
| Debye--Huckel and dielectric model | archived residual Helmholtz/electrolyte owners plus the checked local [equation mirror](../equations.md) distilled from the legacy LaTeX provenance |
| Corrected Born SSM+DS | `packages/epcsaft/src/epcsaft/native/eos/residual/contributions/born.cpp`, the correction paper, and the archived Figiel evidence |
| Pressure and density closure | archived state/property owners and branch tests; the clean solver deliberately removes unsafe warm-start relabelling |

For the three retained methane/ethane neutral anchors, the clean and archived
kernels agree within `5e-7` relative at identical `T`, `rho_m`, `x`, and
parameters. The remaining systematic difference is the archive's
`N_A = 6.022140857e23 mol^-1` versus the exact SI value
`6.02214076e23 mol^-1` used by the clean EOS. The clean goldens retain the
exact SI value rather than preserving an obsolete constant for bitwise parity.
Association, Debye--Huckel, Born, property, and density tests additionally use
closed-form, thermodynamic-identity, finite-difference, or branch oracles that
do not call the archived runtime.

## 2. Symbols, bases, and units

The EOS uses absolute temperature `T [K]`, molar density
`rho_m [mol m^-3]`, SI number density `rho_N = N_A rho_m [m^-3]`, and the
Angstrom-basis number density `rho_hat = rho_N / 10^30 [A^-3]`. The identity

```text
rho_m d/d(rho_m) = rho_N d/d(rho_N) = rho_hat d/d(rho_hat)
```

holds because the conversions are constant.

`a^r = A^r/(nRT)` is the dimensionless molar residual Helmholtz energy. Mole
fractions are ordered by `Parameters.component_ids` and satisfy `x_i >= 0`
and `sum_i x_i = 1`. Ordinary ionic states also satisfy
`sum_i x_i z_i = 0` within the declared state tolerance.

Component inputs use:

- segment count `m_i [-]`, segment diameter `sigma_i [A]`, and dispersion
  energy `u_i/k_B [K]`;
- association site topology, `epsilon_AB/k_B [K]`, and `kappa_AB [-]`;
- integer charge `z_i` and source-formulation-specific dielectric and Born
  records; and
- pair values `k_ij` for dispersion energy and, where the selected formulation
  requires it, explicit `l_ij` for cross diameter.

The clean native kernel converts every length to one basis before combining it
with number density. It does not mix SI number density with Angstrom cubed.

## 3. Equation and implementation ownership

The [equation catalogue](../equations.md) gives each defining relation a stable
ID and source locator. Its YAML index is generated, not independently edited.
Historical `_native`
paths and pure-version interfaces do not describe current ownership.

ADR 0006 retires residual point-multipole behavior while preserving the
separate dipolar-density-perturbation relative-permittivity formulation; ADR 0011
readmits the optional dipole-dipole term of section 4.1 and ADR 0014 the optional
quadrupole-quadrupole term of section 4.2. Together they admit the combined neutral model in section 4.3.
The common Helmholtz definition owns thermodynamic derivatives. Independent
finite-difference formulas belong to numerical verification, not an alternate
production equation owner.

See [Figiel input identity and calibration evidence](#figiel-input-identity-and-calibration-evidence)
for the adopted packet and its source limits.

## 4. Neutral PC-SAFT

The neutral model uses the Gross2001 temperature-corrected diameters, mixture moments, hard-sphere
Helmholtz energy, hard-chain contact correction, and two dispersion
perturbation terms. The coefficient arrays `a_0..a_6` and `b_0..b_6` are the
Gross2001 universal constants retained as `A0`, `A1`, `A2`, `B0`, `B1`, `B2` in
`engine/rust/crates/epcsaft-eos/src/dispersion.rs`, transcribed from Gross2001 Table 1.
The catalogue defines their interpolation; it does not duplicate the arrays.

For numerical evaluation of Gross2001 A.6--A.8, first form the
composition moments $M_k=\sum_i x_i m_i d_i^k$ independently of density.
With $\eta=(\pi/6)\widehat\rho M_3$, $u=1-\eta$,
$A=M_1M_2/(M_0M_3)$ and $B=M_2^3/(M_0M_3^2)$, evaluate
$a^{hs}=3A\eta/u+B\eta/u^2+(B-1)\log1p(-\eta)$.
For $t_{ij}=d_i d_j\zeta_2/(d_i+d_j)$ the contact departure is
$D_{ij}=\eta/u+3t_{ij}/u^2+2t_{ij}^2/u^3$.
The chain uses $\log1p(D_{ii})$ directly; other contact consumers use
$1+D_{ij}$. These are the same mixture equations at positive and zero
series density, with density powers cancelled before arithmetic.

The pair rules consumed by the admitted bundles are

Defining relation: [EqID: `cross_segment_diameter`](../equations.md#cross_segment_diameter), [EqID: `cross_dispersion_energy`](../equations.md#cross_dispersion_energy), [EqID: `same_sign_ionic_dispersion`](../equations.md#same_sign_ionic_dispersion).

The `l_ij = 0` Gross rule remains an implementation identity for bundles that
do not admit that family. The Ascani2022 bundle instead requires an explicit
`l_ij` record for every unlike pair and uses its Eq. S4 `(1-l_ij)` sign
convention. A missing applicable unlike-component `k_ij` or Ascani `l_ij`
record is an input error. For electrolyte families declaring same-sign ion
exclusion, same-sign dispersion is equation-level `NOT_APPLICABLE`, not an
implicit zero source record. Families declaring all-ion-pair dispersion retain
the Gross combining rule for those pairs. The diagonal identities
`k_ii = l_ii = 0` are not pair records.
An associating neutral subset selected from the Ascani bundle retains its
explicit source `l_ij`; only bundles with no selected `l_ij` family use the
zero-matrix identity.

For charged components, the electrolyte model family declares its source rule.
Figiel2025 sets cation--cation and anion--anion dispersion energies to zero;
Ji2012 retains dispersion among all ionic species. An ion declaring
`fixed.charged_molecule_ion` is a charged molecule: it keeps dispersion with
itself and with every other declared charged molecule, and takes the neutral
Gross2001 diameter with its own `u_i` instead of a packing diameter.
Held2014 and Uyan2015 derive the fixed ion diameter from zero like-ion
dispersion; that a kept like-ion dispersion restores the temperature-dependent
diameter is our inference from that derivation, which the sources state only in
the zero-dispersion direction. Ji2012 is precedent for kept like-ion dispersion,
not for the ion diameter, which its text does not state.
The declaration is opt-in with no default. Opposite-sign and
solvent--ion pairs always retain the Gross combining equation with their
explicit source-backed `k_ij`. These ionic rules are part of the common scalar
kernel, so Helmholtz values and exact composition derivatives consume the same
definition.

**Chains with distinct segment types.** Under [ADR 0016](../../../docs/scientific/decisions/0016-segment-indexed-chain-kernel.md)
each row $\alpha$ belongs to component $c(\alpha)$ and carries a weighted count
$m_\alpha=n_\alpha m_{\alpha,\mathrm{group}}$. Use its diameter and the parent's
mole fraction in every packing moment. The signed quaternary-carbon contribution
requires positive molecular totals and finite positive $M_0,M_3$ at the state.
The [hard chain](../equations.md#hard_chain_helmholtz) sums the declared
unordered bonds once, including self bonds. A bond-free declaration is explicit.
For an ordinary chain the implicit self-bond count remains $m_i-1$.

Both dispersion sums run over ordered row pairs. Each eligible unlike-component pair
declares $k_{\alpha\beta}$ and $l_{\alpha\beta}$, including source zeros.
Both corrections vanish within one component. Rehner et al. (2023), Eq. 26
multiplies each pair energy by $\sqrt{\phi_{c(\alpha)}\phi_{c(\beta)}}$
in both orientations. The locked tables use unit scaling. The
[molecular projection](../equations.md#molecular_segment_projection) supplies
the dipole term before applying the mixed-mean cap in §4.1. Site contacts, size
corrections and combining rules use the functional row. Mass action uses
the molecular fraction and site multiplicity. A molecule may carry several
sites and a dipole on one functional occurrence.

Use the parent molecular-ion marker for Gross packing and the parent's explicit
packing diameter for simple ions. Apply same-sign dispersion exclusions by
parent and omit excluded corrections. Grouped MSA needs explicit molecular
diameters. The grouped model excludes cation mixing, quadrupoles, pathway weights,
group size correlations, group fitting and pure-fluid superancillary starts.
The FeOs 0.10.3 comparisons in the [reference corpus](../../tests/cases/gc-pcsaft/manifest.json)
use unit scaling. At fixed liquid density a small $Z$ amplifies the difference
between printed and extended dispersion and dipole coefficients in $Z$ and
$\ln\varphi_i$. The corpus distinguishes these raw misses from the controlled
coefficient comparison. It measures agreement between calculations only.

### 4.1 Optional dipole-dipole term

A model that declares `polar: dipole-dipole` adds the Gross2006 third-order
Padé dipole-dipole contribution to the residual Helmholtz energy. Every component
supplies `dipole_moment` (debye) and `dipole_count` n_μ; zero marks a nonpolar
species. With the reduced moment written
`q_i = n_μ,i μ_i^2/(4π ε_0 k T m_i σ_i^3)`, ε_i appears only in the J2 energy
`ε_ij = (ε_i ε_j)^0.5`, which carries no k_ij. The chain lengths in the
J integrals are capped at 2 after mixing (source Eqs. 15-16).
The legacy DD policy `cap-mixed-at-two` admits longer dipoles.
`require-at-most-two` rejects a longer segment count on any component
with positive dipole moment and count, including during fitting. The term uses the PC-SAFT
packing fraction and segment diameters of the same state.

Defining relation: [EqID: `dipolar_helmholtz`](../equations.md#dipolar_helmholtz), [EqID: `dipolar_second_order`](../equations.md#dipolar_second_order), [EqID: `dipolar_third_order`](../equations.md#dipolar_third_order), [EqID: `dipolar_integrals`](../equations.md#dipolar_integrals).

When every dipolar species is absent, A2 = A3 = 0 and the Padé factor takes its
limit 1. The value and the first composition derivative then equal the analytic
limit a_dd ≈ A2 ∝ x_μ², so the absent species' dipolar chemical-potential share is
zero. Higher composition derivatives along an absent dipolar direction are
outside the claim; public actions report a support change there. The constants are fitted to two-centre
Lennard-Jones plus point-dipole simulations at 0.55 ≤ T/T_c ≤ 0.99 with
elongation L* ≤ 1. Polar parameters are valid only with their own fitted m, σ,
ε/k and k_ij (ADR 0011).

### 4.2 Optional quadrupole-quadrupole term

A model that declares `polar: quadrupole-quadrupole` adds the Gross2005 third-order
Padé quadrupole-quadrupole contribution. Every component supplies
`quadrupole_moment` (debye angstrom) and `quadrupole_count` n_Q; zero marks a
nonquadrupolar species. The reduced moment is
`q_i = n_Q,i Q_i^2/(4π ε_0 k T m_i σ_i^5)`, with the same debye bridge as the dipole,
and the J integrals use the uncapped `m_ij = (m_i m_j)^0.5` and
`m_ijk = (m_i m_j m_k)^(1/3)` of source Eqs. 18-19. The two-body third-order
integral is zero (Eq. 14).

Defining relation: [EqID: `quadrupolar_helmholtz`](../equations.md#quadrupolar_helmholtz), [EqID: `quadrupolar_second_order`](../equations.md#quadrupolar_second_order), [EqID: `quadrupolar_third_order`](../equations.md#quadrupolar_third_order), [EqID: `dipolar_integrals`](../equations.md#dipolar_integrals).

The absent-species limit and the support-change status are those of section 4.1.
The constants are fitted to two-centre Lennard-Jones plus point-quadrupole
simulations at elongations 0 ≤ L* ≤ 0.8 (m up to 1.8447) and 0.5 ≤ T/T_c ≤ 0.99;
larger m, such as benzene's 2.2463, is the source's own extrapolation. The source
finds its mixing rule unsuitable for real mixtures with more than one quadrupolar
component. CO₂/N₂ bubble agreement tests implementation of that rule.

### 4.3 Combined neutral multipoles

The neutral `polar: dipole-quadrupole` choice requires all four records on
each component and an explicit DD policy. The `dipolar` result sums three
independent Padé fractions. A dual carrier can occupy both ordered roles,
including in a pure fluid. Counts multiply squared moments. This extension
to multiple groups carries no accuracy claim. DQ uses Vrabec and Gross
[Eqs. 13–22](https://arxiv.org/abs/0904.4637) with the
[FeOs 0.10.1 DQ35 tables and sign](https://github.com/feos-org/feos/blob/v0.10.1/crates/feos/src/pcsaft/eos/polar.rs#L320-L419).
Cap each DQ carrier at two before mixing only in the integrals.
Keep physical segment counts in packing and moment reduction. The
[convention comparison](https://github.com/tannerpolley/epcsaft/issues/466#issuecomment-7667170205)
documents the extrapolation beyond the source range.

Defining relations are [EqID: `dipole_quadrupole_second_order`](../equations.md#dipole_quadrupole_second_order),
[EqID: `dipole_quadrupole_third_order`](../equations.md#dipole_quadrupole_third_order) and
[EqID: `dipole_quadrupole_helmholtz`](../equations.md#dipole_quadrupole_helmholtz).

[ALG-PARAMETERS](algorithms.md#alg-parameters) maps the empirical
[EqID: `multipole_pair_modifier`](../equations.md#multipole_pair_modifier).
[ALG-VIRIAL](algorithms.md#alg-virial) takes the vacuum limit term by term.
[ALG-ACTIONS](algorithms.md#alg-actions) distinguishes the single-component
[EqID: `multipole_insertion_limit`](../equations.md#multipole_insertion_limit)
from unsupported changes of support. A zero denominator on occupied support
requires a diagnostic. Pressure searches cannot cross a Padé pole.

## 5. Association

Covalent charged links use a cavity ratio. They leave site association unchanged.
Neither an ordinary contact nor an Ebeling edge represents Ascani's charged-site
counterion association. That model remains outside this admission.

The version-1 parameter document declares exactly one choice for each
base, association, electrolyte, and permittivity family. Unknown or duplicate
family kinds are input errors. Native admission accepts base pc-saft and
association none or general-site. Association none requires no selected sites;
contradictory topology is rejected. General-site with no selected sites has
the exact zero-association limit. Changing a choice does not establish that
an existing fit transfers to the new formulation.

Component IDs must be nonempty strings and unique in the supplied document
before subset selection. Repeated records are ambiguous physical inputs, not
parameter overrides. Every selected component supplies fixed.charge_number,
including zero for a neutral species. Python transports that record; native
admission rejects omission by component identity. No charge is inferred from
a component name, source label, or absent field. A charged component may
supply fixed.charged_molecule_ion with magnitude 1 (§4); admission refuses it
on a neutral component, beside a packing_diameter, or with another magnitude. The version-3 Gross/DEEA
packets state previously implicit neutral charges without changing coefficients.

For each explicit site `A` on component `i`, define the site fraction
`X_iA` by the fixed-topology mass-action residual

Defining relation: [EqID: `association_mass_action`](../equations.md#association_mass_action).

Edges with an energy and bonding volume use [EqID: `association_strength`](../equations.md#association_strength).

The mass-action equation follows Chapman1990 Eqs. (15) and (22), with explicit
site multiplicities and the Gross2001 hard-sphere contact function. The
`general-site` model family accepts a single `association_volume_scale` for
all such edges. `sigma-cubed` (the default when absent) uses the PC-SAFT size
convention of Nasrifar and Tafazzol 2010 (DOI `10.1021/ie901181n`, Eq. 34).
`diameter-cubed` uses the Chapman1990 Eq. (18) kernel with the arithmetic
mean of the two state-evaluated effective hard-sphere diameters. It requires
constant zero `l_ij` on active site pairs using the unlike size and excludes
`wolbach-sandler` edges.
The ratio of the volume factors depends on temperature, so a constant
rescaling matches at its reference temperature. See
[association source conversions](#association-source-conversions) for examples.
Every admitted site pair is an explicit topology edge whose source is a direct
coefficient record, a named rule or an [ion-pair edge](#51-ion-pair-edges). For unlike components `i` and `j`,
`arithmetic-energy-geometric-volume` and `wolbach-sandler` resolve

```text
epsilon_iA,jB/k_B = [(epsilon_iA,iB/k_B) + (epsilon_jA,jB/k_B)] / 2
kappa_iA,jB = sqrt(kappa_iA,iB kappa_jA,jB).
```

`arithmetic-energy-geometric-volume` uses these values unchanged. `wolbach-sandler`
is Gross2002 Eqs. 2--3, which multiply the volume by the size factor
`[sqrt(sigma_i sigma_j) / ((sigma_i + sigma_j)/2)]^3`. Because Delta already
carries `sigma_ij^3 = [(sigma_i + sigma_j)/2 (1 - l_ij)]^3`, the size factor is
applied exactly by using `[sqrt(sigma_i sigma_j)(1 - l_ij)]^3` in Delta for
that edge. The state-evaluated `sigma(T)` keeps the temperature dependence and
its derivatives, which matter for the water correlation. The size factor is 1
for like pairs.

Both inputs must be self-edges for the same two components and must contain
the output sites. On each input and output pair, a declared role must be donor
or acceptor. When both roles are declared they must be opposite. The rule
also admits legacy sites with omitted roles.

At `l_ij = 0`, Clapeyron `:cr1` is equivalent to
`arithmetic-energy-geometric-volume` and `:elliott` to `wolbach-sandler`
under `sigma-cubed`.

`geometric-mean-strength` evaluates the geometric mean of the two self
strengths at the mixture state, including their distinct contact values
([EqID: `geometric_mean_association_strength`](../equations.md#geometric_mean_association_strength)).
It uses either volume scale and is independent of the unlike `l_ij`. Both
self energies and volumes must be strictly positive at evaluation. Constants
are also checked at admission. Correction records are inadmissible.

`induced-association` binds a declared site without a self edge to a site on
an explicit partner self edge. Its source `inputs` names the partner's
`energy_over_k` and `volume` identities in one-element lists and the
`volume_source` as a single explicit self-edge volume identity. This can
name the partner's own volume. Under `sigma-cubed`, the size ratio enters
through the geometric mean segment size in the strength. Under `diameter-cubed`,
the ratio multiplies the resolved volume.
See [EqID: `induced_association_rule`](../equations.md#induced_association_rule).

See [association source conversions](#association-source-conversions)
for the immutable packet history. An omitted unlike-site pair remains inactive,
not inferred. String schemes, inferred donor/acceptor pairs, implicit combining,
and default insertion are forbidden.

Every selected pair of components that both carry sites must therefore declare
its cross association: at least one unlike-site edge (explicit or a named
rule), or one `topology.no_cross_association` item naming `component_id_a`,
`component_id_b` and its `provenance`. The declaration makes every unlike-site
edge of that pair inactive; it preserves a model, not evidence that the physical
interaction is absent. `build_parameters` refuses a missing declaration before
any evaluation, naming both components, and refuses a duplicate, a self or
unknown pair, a nonzero native marker and a declaration contradicted by a
resolved active edge. A declaration outside the selection is ignored. The native
entry is `no_cross_association` on the unordered component pair with a zero
dimensionless marker, so Python, direct Rust and ASL records share this owner.

The Ascani2022 water--1-butanol selection likewise stores both cross directions
explicitly. Their energy is the SI Eq. S6 arithmetic mean multiplied by
`1-k_ij^hb` with the source value `k_ij^hb=0.026`; their volume is evaluated
once from the cited Wolbach--Sandler rule. The distinct `k_ij^hb` provenance is
therefore retained without adding a runtime pair matrix or overloading `k_ij`.

**Temperature laws**. A pair `k_ij` or `l_ij` record, an explicit edge's
`energy_over_k` or `volume`, and a combining-rule edge's `volume_correction`
or `energy_correction`
carry exactly one of `value` or `temperature_law`:

```json
{"identity": "uyan2015/water-co2/k_ij", "family": "k_ij",
 "temperature_law": {"form": "polynomial-plus-reciprocal-temperature",
   "reference_temperature": {"magnitude": 298.0, "unit": "kelvin"},
   "terms": [{"power": 0, "coefficient": {"identity": "uyan2015/water-co2/a0", "value": {"magnitude": -0.022, "unit": "dimensionless"}}},
             {"power": 1, "coefficient": {"identity": "uyan2015/water-co2/a1", "value": {"magnitude": 0.00042, "unit": "1 / kelvin"}}}],
   "reciprocal_temperature_slope": {"identity": "...", "value": {"magnitude": 0.0, "unit": "kelvin"}}}}
```

Defining relation: [EqID: `pair_parameter_temperature_law`](../equations.md#pair_parameter_temperature_law).
Powers are unique integers 0-3 and the power-0 term is required; omitted terms
are absent. `T_r > 0` is fixed, not fitted. Coefficient `a_p` has unit
`kelvin ** (e - p)` and `s` unit `kelvin ** (e + 1)`, with `e = 1` for the
association energy and `e = 0` otherwise, spelled `dimensionless`, `kelvin`,
`kelvin ** n`, `1 / kelvin` or `1 / kelvin ** n`. Each coefficient is one
`temperature_law_coefficient` active slot selected by its identity; a law owns
its symmetric pair in both directions, and its stored constant and `k_ij`
reciprocal slope are unconsumed. A record repeated under one identity (for
example one volume correction on both cross edges of a component pair) is one
law and one set of slots. Source validity ranges remain the caller's. An
evaluated `k_ij` must be finite, `l_ij < 1`, association energy and volume
nonnegative, at every state: a law leaving that domain is refused with its
target and temperature, never clamped. The same finite `l_ij < 1` rule admits
constant pairs and active fitting trials, preserving positive unlike diameters.

An edge with a correction or a self-edge law reads its inputs at each
temperature. In Uyan2015 Eq. (9), `volume_correction` applies `(1 - c)`
outside the square root
([EqID: `association_volume_correction`](../equations.md#association_volume_correction)).
The Held2014 Eq. (17) `energy_correction` applies `(1 - c)` to the energy
([EqID: `association_energy_correction`](../equations.md#association_energy_correction)).
Together with `wolbach-sandler`, it reproduces Held2014 Eqs. (17)–(18) with the
state-evaluated water segment size. The arithmetic-energy rules without a
correction or a self-edge law retain construction-time resolution. State-evaluated
rules propagate derivatives through their inputs. Derived edge energies and
volumes are unavailable as active coordinates for every rule.

The association Helmholtz contribution is

Defining relation: [EqID: `association_helmholtz`](../equations.md#association_helmholtz).

**Pathway blocks**. Hong2027 blends two simultaneous association solutions of
one mixture. A topology site may declare `"pathway": "weighted"` or
`"pathway": "complement"`, and a reactive site may declare
`"symmetric_reactive_site_correction": true`. The declared sites form one
augmented site vector: no edge crosses blocks (admission refuses one), each
block keeps its own mass action, and an undeclared site has weight 1.

Defining relations: [EqID: `pathway_weighted_association_helmholtz`](../equations.md#pathway_weighted_association_helmholtz),
[EqID: `symmetric_reactive_site_correction`](../equations.md#symmetric_reactive_site_correction),
[EqID: `pathway_weight`](../equations.md#pathway_weight) and
[EqID: `pathway_weighted_cross_dispersion`](../equations.md#pathway_weighted_cross_dispersion).

The top-level `pathway_weight` record declares the loading components
(`loading.numerator`, `loading.denominator`) and three dimensionless coefficients
with families `intercept`, `loading_slope` and `temperature_slope`; a pair may
add a `k_ij_complement` temperature law, the complement pathway's `k_ij`. A weight
is required exactly when a block or a complement law uses it. `w` is a state
function of `T` and `x`, so `partial w/partial n_i` and `partial w/partial T`
enter every property and derivative; each phase's State reports its `w`. A
zero `loading_slope` and `temperature_slope` is the fixed pathway weight: exact
for the declared `w`, but resetting `w` between states (the Hong2027 Table S1
convention) is not one fluid model. A nonzero or active `loading_slope` is
refused at a zero loading-denominator amount. Which reactive-partner site bonds
the reactive sites is a declaration, never inferred from species.

Regression addresses `pathway_weight` terms 0, 1 and 2 as the intercept,
loading slope and temperature slope, respectively. Export writes fitted
coefficients into the declared record in their original units.

The corrected term is not stationary in `X`: the site chain below is complete
for it, and the energy's error estimate uses the signed site gradient
(algorithms.md, ALG-ASSOCIATION).

The value solver runs on scalar values. For independent variables `q`,
Jet arithmetic supplies the partial Jacobians of `H(X,q)` and the code solves

```text
dX/dq = -(partial H/partial X)^-1 (partial H/partial q).
```

For `q,r` drawn from `T`, `rho_m`, and independent composition coordinates,
the second sensitivity consumed by `a_TT`, `a_T,rho`, and `a_rho,rho` is

```text
X_qr = -H_X^-1 [H_qr + H_qX X_r + H_Xr X_q + H_XX[X_q,X_r]].
```

These are implicit-function identities, not a claim that every displayed
derivative is implemented. An equivalent stationary elimination must reproduce
them on its regular domain. The EOS rejects `X` outside `(0,1]`, a nonfinite
residual, failed convergence, or an ill-conditioned association Jacobian.

### 5.1 Ion-pair edges

[ADR 0015](../../../docs/scientific/decisions/0015-wertheim-ion-pair-edges.md)
admits an explicit `ion-pair` edge between two declared sites in one pathway
block. Require opposite nonzero charges, a positive `contact_distance` $a$
in Å (an active fit coordinate), a declared positive bulk permittivity and
DH or primitive MSA screening. Use the
[ion-pair strength](../equations.md#ion_pair_association_strength) directly
in the same mass action and stationary association energy. The Ebeling
volume already carries the length scale. It varies smoothly through $b=2$.

The dimensionless cavity factor divides the screened Boltzmann contact by
the bare one and tends to one at zero screening. DH uses $a$ as the common
exclusion length in this ratio. MSA uses $D_{ij}$ from §6.6 for both contact
energies. Record both $a$ and $D_{ij}$ when they differ. Keep the $cP_nD_i^2$
correction in each screened charge. For equal diameters $D$ and electroneutrality,
$P_n=0$ and at $a=D$ the exponent reduces to $-b[1-(1+\Gamma D)^{-2}]$
([Jiang et al. (2002)](https://doi.org/10.1063/1.1468638), Eqs. 13–16).

For dissociated screening the bond changes site populations in State, Reference and equilibrium.
Species balances, electroneutrality, permittivity, screening and any Born
term retain the dissociated amounts. For an isolated edge of unit multiplicity,
inserting ion $i$ at zero density into a background with free partner sites
gives $\beta\Delta\mu_i=\ln X_i=-\ln(1+\hat\rho_j\Delta_{ij}^{\rm IP})$,
where $\beta=1/(k_BT)$ on a particle basis. This vanishes in a partner-free
reference. The linear term alone describes only the dilute tangent.

## 6. Bulk dielectric and Debye-Huckel

The active record includes charged-slot Debye-Huckel and packing diameters in
Angstrom and dimensionless ion-suppression coefficients. The scalar-generic
permittivity and screening owners consume that record directly. Pressure-closed
permittivity columns include the exact density chain, including the density
topology, and ratios differentiate both states. Model choices, charges, masses
and dielectric correlation forms stay fixed. Declared polynomial and
reciprocal-temperature coefficients can vary independently when the selected
bulk rule consumes the component law. Parameter admission and fitting
execution belong to [ALG-PARAMETERS](algorithms.md#alg-parameters) and
[ALG-FIT](algorithms.md#alg-fit).

The relative-permittivity topology is selected by a complete, source-bearing
parameter family. It is not a caller option and there is no phase label or
runtime fallback. Mixed or incomplete topology records fail during model
resolution.

The `solvent-mole-weighting` declaration selects neutral component identifiers
in `solvents` and requires `normalization` equal to `unnormalized` or
`solvent-normalized`. It consumes the relative-permittivity laws of the
declared solvents. Charged, missing, duplicate or unknown solvent
identifiers and unconsumed dielectric laws are refused. An actually neutral-only
component selection retains the removed-electrolyte convention.
Defining relation: [EqID: `solvent_mole_weighted_bulk_permittivity`](../equations.md#solvent_mole_weighted_bulk_permittivity).
Bülow2021a Eq. (19) supplies the unnormalized relation; normalization is the
explicitly requested alternative. Existing mass and density rules retain their arithmetic.

| Declaration | Equation | Source |
| --- | --- | --- |
| Component constant or temperature polynomial | [Component polynomial](../equations.md#component_permittivity_temperature_polynomial), with the sum empty for a constant | Engine component-correlation convention |
| `solvent-mole-weighting`, either normalization | [Solvent mole weighting](../equations.md#solvent_mole_weighted_bulk_permittivity) | Bülow et al., Eq. (19), with solvent normalization as an Engine convention |
| `solvent-only` | [Salt-free solvent mass weighting](../equations.md#salt_free_solvent_permittivity) | Held2014, Eq. (23), p. 2890, and Uyan2015, Eq. (5), p. 93, with Debye–Hückel only |
| `ion-fraction-suppression` or `ion-specific-suppression` | [Common or species-specific suppression](../equations.md#ion_suppressed_bulk_permittivity) | Figiel et al., Eq. (11), or Zuber et al., Eqs. (8)–(10) |
| `component-permittivity-mixing` | [Solvent-mass and ion-mole weighting](../equations.md#component_mixed_bulk_permittivity) | Ascani and Held, Eq. (13) |
| `solvent-density-temperature` | [Separate parameter averages](../equations.md#density_correlation_mixed_parameters) in the [density law](../equations.md#density_correlated_bulk_permittivity) | Yang et al., Eqs. (1a), (2a), and (2b) |
| `solvent-volume-weighting-ion-specific-suppression` | [Volume-weighted ion–solvent suppression](../equations.md#mixed_solvent_ion_suppressed_bulk_permittivity) | Zuber et al., Eqs. (5), (6), and (8) |
| `solvent-density-temperature-ion-specific-suppression` | [Density law divided by the suppression factor](../equations.md#ion_suppressed_density_correlated_bulk_permittivity) | Engine combination of Yang and Zuber relations |
| `solvent-density-temperature-ion-specific-susceptibility-suppression` | [Susceptibility divided by the suppression factor](../equations.md#susceptibility_suppressed_density_correlated_bulk_permittivity) | Engine relation selected in #78 |
| `dipolar-perturbation` | [Dipolar response](../equations.md#dipolar_perturbation_bulk_permittivity) | Rueben et al., Eqs. (4)–(6) |
| `local-field-density` | [D1 or D1m](../equations.md#local_field_dielectric_response) | ADR 0018 |
| `local-field-density-ion-suppression` | [D2 orientational suppression](../equations.md#local_field_ion_suppression) | ADR 0018 |
| `none` | Electrolyte contribution removed | Engine convention |

`solvent-only` and the `solvent-normalized` option of `solvent-mole-weighting`
are dilute-electrolyte rules. The source evidence for ignoring ions in the
permittivity comes from Debye–Hückel-only models. Held2014 reports results up
to 5 mol/kg at 298.15 K (Table 5), and Held2008 shows aqueous densities to
6 mol/kg and vapor pressures to 10 mol/kg (p. 92). The resulting range of
about 5–10 mol/kg describes the tested salt systems. Both ratios are undefined
at zero solvent, where their numerator and denominator vanish, and generally
have no path-independent limit for mixed solvents. Their composition
derivatives can grow inversely with the total solvent mole fraction.

`solvent-volume-weighting` uses the [Novak solvent-volume rule](../equations.md#solvent_volume_weighted_bulk_permittivity).
Declare `solvent_molar_volume` component coefficients in `liter / mole` for exactly the neutral species
with dielectric laws. The permittivity record requires a common
`reference_temperature` in `kelvin` and `reference_pressure` in `pascal`, each a quantity with
`magnitude` and `unit`. The component coefficients are pure-liquid molar volumes on this
reference basis. The state evaluation uses the supplied volumes as constants and requires
positive total selected solvent volume when evaluating the rule. The weights always use solvent normalization.

`full-species-mole-weighting` uses the [linear species sum](../equations.md#full_species_mole_weighted_bulk_permittivity).
Declare a relative-permittivity law for each neutral component and an explicit `relative_permittivity`
value for each ion. All weights are total species mole fractions.

The component correlation form `constant-plus-polynomial-and-reciprocal-in-temperature`
accepts the polynomial fields and a `reciprocal_temperature_coefficient` with an `identity`
and a `value` in `kelvin`. Its denominator is absolute temperature. The
[reciprocal-temperature equation](../equations.md#component_permittivity_reciprocal_temperature)
gives the water coefficients and the temperature interval for their use.

### 6.1 Figiel composition-only and Ascani mole-fraction topologies

For the bounded Figiel2025 solvent/electrolyte model, first form salt-free
solvent mass fractions from component molar masses:

Defining relation: [EqID: `salt_free_solvent_permittivity`](../equations.md#salt_free_solvent_permittivity).

Figiel2025 Eq. (11) then gives

Defining relation: [EqID: `ion_suppressed_bulk_permittivity`](../equations.md#ion_suppressed_bulk_permittivity), with `alpha_i = C_epsilon` for every ion.

`C_epsilon = 7.01` is a source-bearing model record. The relation is empirical
for water and methanol correlations, was checked against ethanol, uses data up
to about `x_ion = 0.38`, and was evaluated by Figiel2025 at 298.15 K. Other
temperatures require source-backed pure-solvent dielectric correlations and do
not broaden the empirical ion-suppression evidence.

For the bounded Ascani2022 Case Study 2 model, AscaniHeld2021 Eq. 13 instead
defines

Defining relation: [EqID: `component_mixed_bulk_permittivity`](../equations.md#component_mixed_bulk_permittivity).

The source records set `epsilon_r,i = 8` for the admitted alkali-halide ions.
That mixture quantity is not Figiel's radial `epsilon_r,ion`: the Ascani bundle
contains neither the Figiel radial-region model record nor a dielectric
suppression coefficient. Its water and 1-butanol source correlations are
evaluated exactly at the bundle's sole admitted temperature, 298.15 K. Jet arithmetic
differentiates the displayed composition rule in the common owner.

With every species charged (an ionic liquid plus a salt), the solvent sum is empty and the rule is `epsilon_r,bulk = sum_i x_i epsilon_r,i` (Bulow2019 Eq. 7; Bulow2021 §2.3, Table 5). Both component mixing and full-species mole weighting admit this charge-only parameter set. The Debye-Huckel term and the Born charging work from vacuum (Bulow2021 Eq. 24) need `epsilon_r,bulk > 0`. Stability admits ionic trials for these forms on the condensed side of their own composition's loop ([ALG-STABILITY](algorithms.md#supports-seeds-and-trial-solves)).

### 6.2 Schreckenberg density topology

Yang2024 Eqs. (1a), (2a), and (2b) specify the
Schreckenberg/Uematsu--Frank topology, admitted as the permittivity choice
`solvent-density-temperature` with component records `dielectric_volume`
(`liter / mole`) and `dielectric_temperature` (`kelvin`). With `S` the
neutral-solvent set,

Defining relation: [EqID: `density_correlation_mixed_parameters`](../equations.md#density_correlation_mixed_parameters), [EqID: `density_correlated_bulk_permittivity`](../equations.md#density_correlated_bulk_permittivity).

`solvent-density-temperature-arithmetic` consumes the same component records
and uses the [Perdomo arithmetic rule](../equations.md#arithmetic_density_correlated_bulk_permittivity).
It evaluates each solvent's temperature law before averaging the resulting coefficients
on the salt-free solvent mole basis. The Engine multiplies the resulting average
by its solvent partial density, the solvent moles per volume of salted solution.
Both forms coincide for a single solvent.

The source water comparison uses `d_V = 0.3777 dm3 mol^-1` and
`d_T = 1403 K` from Yang2024. Because solvent partial density is explicit,
`epsilon_r,bulk -> 1` as `rho_m x_solv -> 0`. Every neutral solvent requires
both parameters; missing records, records on an ion, or a constant solvent
permittivity record under this choice fail closed.

The choice `solvent-density-temperature-ion-specific-suppression` retains those
solvent records and requires one dimensionless
`ion_specific_suppression_coefficient` per charged species, including explicit
zeros. Each coefficient is an effective value for the declared solvent system.
Signed coefficients are admitted where the denominator and resulting permittivity
are finite and positive and the neutral solvent fraction is finite and positive.

Defining relation: [EqID: `ion_suppressed_density_correlated_bulk_permittivity`](../equations.md#ion_suppressed_density_correlated_bulk_permittivity).
The fixed-composition zero-density limit is $1/D$. Charged trials use the
own-composition liquid-side root rule in [ADR 0012](../../../docs/scientific/decisions/0012-native-tangent-plane-phase-discovery.md#density-correlated-ion-suppression-38).

The choice `solvent-density-temperature-ion-specific-susceptibility-suppression` uses the same
records and positivity requirements. It divides the solvent susceptibility
$F-1$ by $D$, giving $1+(F-1)/D$ and a fixed-composition vacuum limit of 1
for every admitted $D$. The denominator must remain positive at zero density.

Defining relation: [EqID: `susceptibility_suppressed_density_correlated_bulk_permittivity`](../equations.md#susceptibility_suppressed_density_correlated_bulk_permittivity).

### 6.3 Zuber ion-specific topology

For a single source-supported solvent, Zuber2014 Eq. (9) is

Defining relation: [EqID: `ion_suppressed_bulk_permittivity`](../equations.md#ion_suppressed_bulk_permittivity), with one `alpha_i,s` per ion.

The water/Na+/Cl- comparison uses the Table 2 coefficients
`alpha_Na+,water = 3.62` and `alpha_Cl-,water = 6.80`. These parameters are
ion--solvent specific and are not replacements for Figiel's universal
`C_epsilon = 7.01`.

For mixed solvents, select `solvent-volume-weighting-ion-specific-suppression`
to use [Zuber Eqs. (5), (6), and (8)](../equations.md#mixed_solvent_ion_suppressed_bulk_permittivity).
Use the same `solvent_molar_volume` records and common reference temperature and pressure
as for `solvent-volume-weighting`. Declare a fixed dimensionless
`ion_solvent_suppression_coefficient` in the pair coefficients for every ion and
declared solvent, including explicit zeros. The calculation requires positive total
solvent volume, a positive suppression denominator, and positive bulk permittivity.
It is density independent, so charged stability trials use the condensed-domain rule.

Zuber et al. (2014) evaluates the pure-liquid molar volumes `v_s(T)` from the
Rackett equation. With constant `solvent_molar_volume` records, this Engine choice
reproduces Zuber Eq. (8) only at the declared reference temperature and pressure.

### 6.4 Rueben perturbation topology

Rueben2024 Eqs. (4)--(6) are specified in the source's Angstrom number-density
basis, admitted as the permittivity choice `dipolar-perturbation` with
component records `dipole_scaling` (`debye ** 2`), `polarizability_scaling`
(`angstrom ** 3`) and `correlation_integral_parameter` (dimensionless). Let `rho_hat_i = rho_m N_A x_i 10^-30` in particles per Angstrom cubed:

Defining relation: [EqID: `effective_dipolar_density`](../equations.md#effective_dipolar_density), [EqID: `dipolar_correlation_integral`](../equations.md#dipolar_correlation_integral), [EqID: `dipolar_perturbation_bulk_permittivity`](../equations.md#dipolar_perturbation_bulk_permittivity).

`mu2_i`, `alpha_i`, and `a2_i` are the source-backed dipole-squared,
polarizability, and correlation-integral records. The water/Na+/Cl- comparison
uses water `mu2=5.199 D2`, `alpha=0 A3`, `a2=0.1276`, and Rueben2024 PT2 ion
values Na+ `(5.407 D2, 0 A3, 0.215)` and Cl- `(2.563 D2, 0 A3, 0.138)`.
All three records are required for every selected component. The equation gives
`epsilon_r,bulk -> 1` as all partial densities approach zero.

### Local-field density topologies (D1, D1m and D2)

[ADR 0018](../../../docs/scientific/decisions/0018-unified-dielectric-gas-safe-born.md)
admits a common [EqID: `local_field_dielectric_response`](../equations.md#local_field_dielectric_response)
for permittivity, screening and charging. The fast response $B$ consumes
explicit nonnegative polarizabilities, including any declared ion optics.
Only orientable neutrals with positive dielectric dipoles contribute to $A$.
These inputs are independent of residual dipole counts and moments,
quadrupoles and Rueben perturbation records. Determine susceptibility from
positive partial densities and nonzero inputs before multiplication.
Require $0\le B<1$ and evaluate the reduced root $q$ directly, switching
algebra at $A+9B=3$. Carry $q$ through all derivative paths even if
$1+q$ rounds to unity. Never clip the root or subtract one to recover it.

Each component declares `local_field_orientation_law` as `none`,
`iapws-r8-97` or `log-reduced-density`. The
[EqID: `iapws_r8_97_orientation_factor`](../equations.md#iapws_r8_97_orientation_factor)
uses the published coefficient table and explicit optical inputs. Historical
replay normalizes those inputs once with the stated SI constants. Mathematical
continuation above 228 K outside the release domain is extrapolation.
[EqID: `reduced_density_orientation_factor`](../equations.md#reduced_density_orientation_factor)
requires explicit coefficients, including zeros, and positive reducing
volume and reference temperature. Convert declared volumes in L/mol to
m³ per molecule by multiplying by $10^{-3}/N_{A,E}$ before use with number densities.

Select one `local_field_reduction`. With `partial-density`, evaluate
$g_s=g_s^0(T,n_s)$ without a cross exponent. With `common-reduced-density`,
[EqID: `common_reduced_density_mixing`](../equations.md#common_reduced_density_mixing)
uses only reducing solvents in $u$, retaining actual $n_s$ in $A$.
Both recover each pure endpoint. For D1m, traverse each supported solvent
pair once in stable component-ID order. Reversing $(w,a)$ reverses both
$d=(u_a-u_w)/(1+u)$ and $b_1$, leaving $b_0$ unchanged. Preserve this
orientation through overrides, serialization and component permutations.
Reject duplicate unordered pairs and incomplete even/odd declarations.

D1 and D1m use $F_s=1$. D2 applies
[EqID: `local_field_ion_suppression`](../equations.md#local_field_ion_suppression)
to either reduction. Require a nonnegative suppression volume for each
orientable solvent–ion pair, including explicit zeros. Only neutral salt
combinations are identifiable. Equal allocation to Na⁺ and Cl⁻ is a gauge.
There is no site attenuation or fitted temperature exponent.

A neutral nonideal selection with `electrolyte=none` and no ionic dispersion
retains the bulk law, optics, solvent membership, reduction and selected
cross records. Remove unselected ionic records before checking coverage.
D2 then has an empty suppression sum. Born and screening energies vanish
while the optical response remains available. At zero ionic loading in an
ionic parent retain insertion derivatives. Declared ions still require an
electrolyte and the charged-state solvent domain checks. Reject contradictory
unused inputs and ideal-gas declarations with local-field records.

<a id="65-common-electrostatic-owner-and-bounded-comparison"></a>

### 6.5 Common electrostatic owner

The selected `epsilon_r,bulk` is evaluated once by the scalar-generic native
owner and is consumed by the selected screening and Born equations. Temperature, density, composition, and parameter dependence therefore
remain inside the common differentiated energy expression. The parameter record identifies the generic
bundle-defined formulation, and `State.bulk_relative_permittivity` reports the evaluated
state value.

See [permittivity comparisons on the Figiel parameter base](#permittivity-comparisons-on-the-figiel-parameter-base)
for the retained endpoint and liquid-property evidence.

The defining Debye screening quantity is

Defining relation: [EqID: `debye_screening_parameter`](../equations.md#debye_screening_parameter).

Only charged components enter the following sum. Their finite-size DH diameter
is a separately declared record. Equality to a packing or Born diameter is
allowed only when the selected source prescribes it. Source-specific examples:

```text
Figiel: d_i^DH(T) = 0.88 sigma_i,
Ascani: d_i^DH(T) = sigma_i.
```

The Figiel relation follows its Eqs. (3)--(4) and admitted `u_ii = 0`
convention. AscaniHeld2021 explicitly uses `sigma_i` in the hard-chain,
Debye--Huckel, and Born terms. The DH owner consumes its declared `d_i^DH`; the packing owner consumes
`d_i^pack` and Born consumes `d_i^Born`. A source relation between these
records must be retained explicitly, not inferred universally. Here `sigma_i` and `d_i^DH` use the same length basis and `d_i^DH` is
converted to metres in the SI DH equation. For each charged component,

Defining relation: [EqID: `debye_finite_size_chi`](../equations.md#debye_finite_size_chi).

The residual contribution is

Defining relation: [EqID: `debye_huckel_helmholtz`](../equations.md#debye_huckel_helmholtz).

When `sum_i x_i z_i^2 = 0`, the EOS defines `kappa = 0` and `a^DH = 0`
without evaluating `chi_i`; this is the exact neutral limit. The fitted Born
diameter is used only in the Born term. Jet arithmetic differentiates the defining
relations above on the positive-ionic-strength branch; the lab
`dkappa/dx_i` catalogue entry is not a production owner.

### 6.6 Primitive-model mean spherical approximation

In `model_families`, the `electrolyte` choice `msa` selects screening alone
and `msa-born` includes the existing Born term. The `fully-dissociated-debye-huckel`
and `born` choices select DH screening. The separate permittivity and ionic
dispersion declarations still supply their respective terms.

For `msa` or `msa-born`, declare `msa_diameter` as a positive constant in Å for
every ion to set the additive MSA contact diameters independently. If no ion
declares it, MSA uses the segment size $\sigma_i(T)$, including any temperature
correlation. The declared diameter is an active parameter coordinate and also
sets the ion packing limit. The hard-chain and Born terms use their own
diameters. It describes charged hard spheres in the
resolved dielectric continuum while PC-SAFT supplies the reference fluid. Its
packing sum includes only ions. The density search and diagnostic grid use the
smaller of the PC-SAFT and MSA density limits. DH uses its declared contact
length, which is inactive as a fit coordinate when MSA is selected.
A switch from the Figiel DH choice changes both the screening relation and
the contact length. To compare the equations at the same core sizes, declare
matched contacts.

The [auxiliary quantities](../equations.md#primitive_msa_auxiliaries) enter the
[screening equation](../equations.md#primitive_msa_screening) and the
[electrostatic Helmholtz energy](../equations.md#primitive_msa_helmholtz).
For a charged state the native solve brackets $\Gamma$ between zero and
$\sqrt{\pi\ell_B Q(0)}$. It starts from $\kappa/2$ clipped to that bracket and
bisects when a Newton step leaves it. The scalar residual satisfies
$R_\Gamma\ge1$, so its magnitude bounds root displacement. The energy is
stationary at the root and its root-induced error is bounded by
$\tfrac12\sup |F''|\,|R|^2$ for $F=\beta A_{\rm MSA}/V$ between the root and
the calculated value. Pressure, chemical potentials and higher derivatives
are verified independently. The root's implicit coefficients feed the
existing Taylor and jet derivatives. On ion-free support the screening value
and first ionic insertion are zero.

### 6.7 Localized charge centers

In schema 1, §4 packing rows and the optional `charge_graph` serve different
purposes. Each chain declares a `component_id`, positive `charge_denominator`,
ordered `centers` and `links`. Each `center_id` names one `row_id` (the component
ID for implicit rows), an integer `charge_numerator` and optionally a `profile`
with `kind` point or gaussian. Gaussian `s` and link `length` are in Å. Each
link names consecutive centers with `from` and `to`. Its optional `charged_bond`
names `row_a`, `row_b` and positive `count`. Distinct links may share capacity.
The [charge balance](../equations.md#localized_charge_balance) retains molecular
screening, Born work and molecular mixing. Both `polarization` and `self_energy`
must be `none`.

With `energy` set to `form-factor-only`, the [linear recurrence](../equations.md#charge_form_factor_recurrence)
leaves the EOS and its molecular Debye law unchanged. The diagnostic uses
$k$ in Å$^{-1}$ and $\rho_m$ in mol/m³. For $|t|=|k\ell|<0.5$, use even
polynomials through degree 20 for sinc and its variance. For derivative
orders $m=0,\ldots,3$ the first omitted terms bound the alternating tails by
$(22)_m (1/2)^{22-m}/23!$ and $2^{23}(22)_m(1/2)^{22-m}/24!$, respectively,
where $(22)_m$ is the falling factorial. The variance retains neutral curvature
when sinc rounds to one.

`charged-hard-chain` adds a [derived experimental pePC-SAFT bonding perturbation](../equations.md#charged_hard_chain_correction)
on the molecular DH/MSA reference. Ascani Part I (doi:10.1016/j.fluid.2024.114304,
pp. 4–6) uses disconnected monomers. The printed sign in Eqs. 10–11 and
dielectric in Eq. 7 do not unambiguously reproduce Fig. 3. Signed products and
one bulk dielectric in both potentials give unit cavity normalization at zero
screening. Evaluate $1-S$ by negative expm1 of $-\kappa d$ or by
$u(2+u)/(1+u)^2$ with $u=\Gamma d$. The leading increment is
$-\ell_B\kappa\sum_i x_i\sum_b c_b q_a q_b$ with $2\Gamma\sim\kappa$.
The molecular Debye coefficient can therefore change, by $3(55)/(56^2+56)$
for an unsalted 56-unit polyion with unit counterions. Full finite-$k$ RPA
remains with Candidate 11.

### 6.8 Symmetric variational Binding-MSA

The opt-in electrolyte choice `symmetric-bimsa` replaces dissociated screening
and the contact ratio of one ion-pair edge. It adds no fitted parameter.
Declare exactly two ions of charges $\pm z$, each with one ordinary site of
unit multiplicity, joined only to each other. Their sites must have neither
pathway weights nor reactive corrections. Independent neutral association,
including 2B water, remains available. Declare a bulk permittivity and two
equal constant `msa_diameter` values $D$. The only diameter coordinate is the
pair of ion names, moving both slots together. Packing and segment diameters
remain independent. Born charging is absent.

Use the [bond density](../equations.md#symmetric_bimsa_bond_density) in the
[joint potential](../equations.md#symmetric_bimsa_helmholtz). At fixed external
inputs eliminate the bond by mass action, then solve the
[screening equation](../equations.md#symmetric_bimsa_screening) from the
unpaired endpoint by bracketed Newton iteration. Bisect for an invalid step.
Require positive finite slope and the density-root relative residual criterion.
The uniqueness domain requires $0<a\le D$, $g^{\rm hs}\ge1$, positive finite
bulk permittivity and Bjerrum length, $b_D\le b\le30$ and positive free volume
in both packing models. Reject exterior inputs before field selection.
The proof and excluded three-root example are in
[D7](https://github.com/tannerpolley/epcsaft/issues/602#issuecomment-7713784402).

For full derivatives propagate the packing contact, dielectric response,
temperature, volume, amounts and active parameters through both fields.
For each Taylor degree $j>0$, set $u_j=-[R]_{j,u_j=0}/R_u$ before solving
the site coefficients. Differentiate the extensive energy for pressure and
chemical potentials. Preserve independent ionic increments in the derivative
convention, including the unpaired transverse correction $C$. Physical bulk
states remain electroneutral. At zero ionic strength use the regular MSA
limit and unscreened edge with the existing singular Debye derivatives.
The restriction makes no prediction for asymmetric screening diameters.

## 7. Canonical Born source reconciliation

Charged-slot Born diameters belong to the same scalar active record; the corrected
Born owner consumes them directly. In legacy radial work, source correction factors and
solvent solvation factors stay fixed. A declared native hydration hold treats the diameter as a
dependent coordinate through EqID: `dependent_born_diameter_derivative`; the
observed target uses the single-ion x-process J/mol convention. The hold is not
a high-weight residual. Stored-diameter acceptance is separate from the inner
root solve. No cross-family diameter tie or coupled hold is qualified here.

Figiel2025 defines a fitted `d_i^Born` and the shell thickness

```text
f_mix = sum_(k in S) x_k f_k / sum_(k in S) x_k,
Delta d_i = [(f_mix - 1)/|z_i|] d_i^Born,
D_i = d_i^Born + Delta d_i.
```

The optional component field `fixed.born_solvent.value` takes magnitude 1
for a declared solvent or 0 for a non-solvent, with unit `dimensionless`.
With any declaration, S contains the declared solvents and every ion, and
the Engine requires Figiel's `f_i = 1` for each ion. Without declarations,
S contains every component and the Engine uses the recorded ion factors.

When the subset has zero mole fraction, the Engine sets `f_mix = 1`.
Such a phase has zero Born energy. A single inserted ion gives `f_mix = 1`
along the insertion direction, so its derivative uses the unexpanded shell.

### Corrected Eq. (7)

The literal rendered Eq. (7) on article p. 9408 places
`(1 - 1/epsilon_r,bulk)` in both radial terms. That form simplifies to the
direct Born expression at `d_i^Born`; the shell thickness cancels. It therefore
contradicts all of the following evidence in the same source:

- Figure 1 shows `epsilon_r,ion` between the ion and shell and
  `epsilon_r,bulk` outside the shell;
- the preceding prose assigns `epsilon_r,ion = 8` from cited salt data;
- the following prose says SSM+DS depends separately on `d_i^Born` and `D_i`;
  and
- Figiel2025SI compares SSM+DS with direct and SSM models as distinct
  calculations and selects `s-SSM+DS-f`.

Figiel2026Correction confirms that the original Eq. (7) omitted one bracket
and incorrectly named the second dielectric constant `epsilon_r,bulk` instead
of `epsilon_r,ion`. The required canonical primary-source equation is:

Defining relation: [EqID: `born_outer_shell_diameter`](../equations.md#born_outer_shell_diameter), [EqID: `born_residual_helmholtz`](../equations.md#born_residual_helmholtz).

Every `d_i^Born` and `D_i` in this equation is converted from angstrom to metre
before use with the SI factor `e^2/(4 pi epsilon_0 k_B T)`. This equation is a
**corrected source equation**. It matches the radial two-region model, retains
both limiting diameters, and matches the archived candidate kernel.
`epsilon_r,ion = 8` enters through a Figiel/Buelow source-bearing model record.
The native source must not embed 8 or 7.01.

The fixed pairs `(c_shell, c_dielectric) = (0,0), (1,0), (1,1)` recover the
uncorrected, shell-only, and shell-plus-dielectric limits. The redundant
`(0,1)` pair is rejected. Legacy packets retain the literature-specific
diameter values and provenance, but all resolve through this single equation;
no source or bundle selects a different runtime Born owner.

### Gas-safe charging with a local-field dielectric

For `born` and `msa-born`, screening remains a separate choice. A local-field
Born packet explicitly selects one `born_work_form`. Both choices require
positive ion diameters, retain the existing active diameter coordinate and
use the same reduced molar sum in
[EqID: `gas_safe_born_charging_work`](../equations.md#gas_safe_born_charging_work).
All new coefficients are fixed. Reject legacy radial work with these bulk
laws and reject legacy shell and dielectric corrections, ionic-region
permittivity, solvation membership and solvation factors on new work forms.
Legacy packets retain their positive ionic-region permittivity requirement.

- `direct-gas-safe` charges from vacuum to the bulk using $q/(1+q)$.
- `c1-shell` uses [EqID: `born_competing_shell_charging_work`](../equations.md#born_competing_shell_charging_work).
  Declare both loading volume and thickness for every participating
  ion–solvent pair. Convert L/mol as in §6. The state determines the
  expansion $H_i$ and the shell permittivity $1+\lambda_h q$.
  Either $H_i=0$ or $\lambda_h=1$ recovers direct work.

On a fixed composition ray, $H_i$ and $q$ are $O(\rho_m)$. Both works
therefore approach zero with the same first-order term. A small nonzero
density generally gives finite charging work. The shell correction first
enters the regular energy per volume at order $\rho_m^3$.

## 8. Common derivatives and state properties

Tape-free `Jet<B, N>` arithmetic evaluates the common `a^r(T,rho_m,x)` equations for fixed component and
site topology. Association uses the implicit sensitivities in Section 5.

Define

Defining relation: [EqID: `compressibility_factor`](../equations.md#compressibility_factor), [EqID: `pressure`](../equations.md#pressure).

The unconstrained composition partials used below follow the Gross2001
constant-`T`, constant-density mixture convention. For component `i`,

Defining relation: [EqID: `residual_chemical_potential`](../equations.md#residual_chemical_potential), [EqID: `log_fugacity_coefficient`](../equations.md#log_fugacity_coefficient).

The chemical-potential convention and fugacity coefficient must be explicit.
It does not publish the lab's nonunique contribution allocation of `ln Z`.

The exact residual caloric identities at the state density are

Defining relation: [EqID: `residual_internal_energy`](../equations.md#residual_internal_energy), [EqID: `residual_enthalpy`](../equations.md#residual_enthalpy), [EqID: `residual_heat_capacity_cv`](../equations.md#residual_heat_capacity_cv).

State values and actions evaluate residual enthalpy as residual internal energy
plus the direct residual pressure-volume term, without subtracting rounded ideal
terms from the compressibility factor.

With `Z_T = (partial Z/partial T)_(rho_m,x)` and
`Z_rho = (partial Z/partial rho_m)_(T,x)`,

Defining relation: [EqID: `residual_heat_capacity_cp`](../equations.md#residual_heat_capacity_cp).

The `-1` removes the ideal-gas `c_p-c_v = R` contribution. The EOS also
reports the same-density residual entropy

Defining relation: [EqID: `residual_entropy`](../equations.md#residual_entropy).

If it reports the departure entropy relative to an ideal gas at the same
`T,P`, the result is named separately and equals `s_V^r/R + ln Z`. No result
named only `residual_entropy` may switch reference convention by state route.

For the current central state result, `c_p^r` is available only when
`D = Z + rho_m Z_rho = P_rho/(RT)` is finite and positive and the resulting
quotient is finite. Positivity is the existing mechanically stable branch rule;
no additional universal slope cutoff is adopted. A numerical accuracy claim at
that state additionally requires a recorded fixed-pressure enthalpy-derivative
ladder on the same branch. A near-zero positive `D` is retained as conditioning
stress outside the qualified claim, not silently rejected or treated as
accurate. P4 owns general per-action conditioning and unavailable behavior.
Explicit-density evaluation does not reject an otherwise finite state solely
because the slope is negative; it reports the other mathematical EOS results
without certifying stability and leaves `c_p^r` unavailable.

On a `derived_properties` request, State also assembles fixed-composition
response and partial molar properties from the same T/V Hessian columns,
with no further derivative evaluation:

Defining relation: [EqID: `isothermal_compressibility`](../equations.md#isothermal_compressibility), [EqID: `isobaric_expansivity`](../equations.md#isobaric_expansivity), [EqID: `heat_capacity_ratio`](../equations.md#heat_capacity_ratio), [EqID: `isentropic_compressibility`](../equations.md#isentropic_compressibility), [EqID: `speed_of_sound`](../equations.md#speed_of_sound), [EqID: `joule_thomson_coefficient`](../equations.md#joule_thomson_coefficient), [EqID: `partial_molar_volume`](../equations.md#partial_molar_volume), [EqID: `partial_molar_enthalpy`](../equations.md#partial_molar_enthalpy), [EqID: `partial_molar_entropy`](../equations.md#partial_molar_entropy).

The same positive-`D` rule admits every one of them. Values that need total
`c_p` or `c_v`, and the partial enthalpy and entropy, follow the
thermochemistry availability of Section 9. Unavailable values stay unavailable;
no floor or residual-only substitute is returned. The six named residual
contributions, dipolar included, sum to `residual_helmholtz`.

## 9. General phase energy and caloric basis

The [phase formulation](../equilibrium/formulation.md) defines amount-volume
coordinates for mixtures, association and electrolytes. Pure nonassociating
states are a restriction of that definition, not a separate thermodynamic
owner. Observable derivative orders and chain rules are specified in
[algorithms](algorithms.md).

Residual enthalpy and internal energy differ by the residual pressure-volume
term; total enthalpy and internal energy differ by the full pressure-volume
term. Missing reference thermochemistry means total calorics are unavailable,
not equal to residual calorics. Standard-pressure and standard-density bases
must be converted consistently; see EqID: `standard_pressure_density_conversion`.
A reaction-consistent reference gauge alone does not determine absolute
enthalpy, entropy or heat capacity. An empty record list declares a species
without ideal-gas data; its Gibbs standard and consumed derivatives are completed
from the reaction chain only when supplied records leave nothing but the ionic
charge gauge (EqID: `reference_species_calorics`). Caloric completion retains
the supplied h/s anchors, independently of the chemical rows' conserved gauge.
Fixed source pressure stays fixed when system pressure moves; system-pressure
references move with it. Their frozen internal energy and heat capacity use the
same Gibbs-conjugate volume (EqID: `gibbs_conjugate_molar_volume`), separately
from EOS mechanical volume. A regular local volume chart does not establish a
globally stable reacting minimum.

## 10. Electrolyte reference states

The [mole-fraction osmotic coefficient](../equations.md#mole_fraction_osmotic_coefficient)
uses every occupied solute on the molecular basis and the validated solvent
index at common temperature and pressure. It shares the practical coefficient's
availability and tends to it as the solute-to-solvent ratio vanishes.

Figiel2025 Eqs. (17), (19), (20)–(22) define solvation, transfer, single-ion
reference activities and stoichiometric mean ionic activity. Hamer–Wu1972
Eqs. (3.4′), (3.5) define the practical molal osmotic coefficient. The
canonical definitions are EqID: `infinite_dilution_solvation_energy`,
EqID: `transfer_free_energy`, EqID: `single_ion_activity_coefficient`,
EqID: `mean_ionic_activity_coefficient`, EqID: `molality_activity_conversion`
and EqID: `practical_osmotic_coefficient`. The scalar solvent difference uses
the extensive residual Helmholtz Euler identity at prescribed pressure before
the molality division; its exact parameter derivative uses the shared exact
fugacity columns. This protects dilute cancellation without changing the
thermodynamic definition or reporting floor.

Declare solvent composition, component order, charges, formula-unit
stoichiometry, molar masses, concentration basis and reference pressure.
Dilute along an exactly electroneutral path with fixed salt-free solvent
composition. Single-ion quantities are path/gauge dependent; charge-neutral
stoichiometric contractions carry the physical comparison. The neutral basis
is EqID: `neutral_reference_stoichiometric_basis`; its existence does not
establish current public availability. Mixed-solvent MIAC does not imply a
unique scalar osmotic coefficient. Multi-salt paths require a separately
specified reference convention.

### Salt recipes and mean ionic activity coefficients in mixed brines

For one declared neutral solvent of mass $W$ (kg) and molar mass $M_s$
(kg/mol), let $b_k$ be the analytical molality of salt $k$ in mol of formula
units per kg of solvent. With positive integer ion counts $\nu_{ik}$ and ion
charges $z_i$, the species feed is

$$
\sum_i z_i\nu_{ik}=0\quad\text{for each }k,\qquad
m_i=\sum_k\nu_{ik}b_k,\qquad n_i=Wm_i,\qquad n_s=W/M_s.
$$

Common ions accumulate in the same species inventory. The amounts enter the
ordinary equilibrium balances as free species. Recipe expansion proceeds in
the feed direction only. The ionic-species formulation for fully dissociated
electrolytes is described in [Nikolaidis et al. (2022), sections 2 and 4](https://doi.org/10.1016/j.fluid.2022.113441).

For a selected cation–anion formula, the Engine's molality-scale result is

$$
\ln\gamma_{\pm,k}^{(m)} =
\frac{\sum_i\nu_{ik}\left[\ln\phi_i(T,P,\mathbf{x})-
\ln\phi_i^{\infty,k}(T,P)\right]}{\sum_i\nu_{ik}}
-\ln\left(1+M_s\sum_{j\ne s} m_j\right).
$$

The finite liquid state uses the full solute composition. The reference is
infinite dilution of the selected neutral formula in the declared pure
solvent at the same temperature and pressure, on the mol/kg-solvent scale.
The normalization includes every solute species. This uses EqIDs
`mean_ionic_activity_coefficient` and `molality_activity_conversion`, with
the molal convention of [Hamer and Wu (1972), section 1](https://doi.org/10.1063/1.3253108).

In Python, use `equilibrium.Molalities.from_salts(model, salts, solvent=...,
solvent_mass_kg=...)`, where each dictionary entry is the salt name and an
`(ion_counts, formula_molality)` pair. Use the returned feed in
`equilibrium.Problem`. To report a selected salt, call `model.reference` with
that formula's ions in either order, counts in the same order and pure-solvent fractions. Pass
the resulting `Reference.activity` the complete species molalities in model
component order, filling absent species and the solvent with zero:

```python
solute_molalities = [feed.values.get(species, 0.0) for species in model.component_ids]
activity = reference.activity(
    feed.values[cation] / cation_count, solute_molalities=solute_molalities
)
gamma = activity.mean_ionic_molality_scale
solvent_reference = activity.reference_solvent_fractions
```

The reference requires a neutral solvent fraction of exactly one and zero
for every other species. The native evaluator requires the same ordered
ion indices as the reference, both selected ions present, nonnegative finite
solute molalities and overall neutrality. Its
formula molality argument must match the **total** cation molality divided by
its formula count, including any contributions from other salts sharing the
cation. Activity reporting covers the declared liquid composition. For a
reacting or multiphase equilibrium, use the species molalities of the liquid
phase of interest.

Properties supplies the raw lower reference partials C_T, C_TT, C_theta,
C_Ttheta and C_TP and the bounded higher-order reference columns in EqID:
`reference_mixed_temperature_pressure_derivatives`, using EqID:
`reference_single_insertion_taylor`. The F8/F9 notebook (private research repository)
qualifies the stated finite-terminal derivatives and observed dilution changes.
It does not extend reacting caloric/action consumers by implication.

The analytic first insertion is EqID `infinite_dilution_reference`. One ion-free
solvent root and the existing association solution supply its values and exact
T/P/parameter derivatives. Born remains nonzero; DH has zero first insertion.
Neutral solvent mixtures use the same amount insertion. Charged backgrounds
are refused, even if net neutral. The former EqIDs `reference_molality_sequence`
and `reference_limit_terminal_pair` are retained qualification calculations.
No terminal-change error is measured by the analytic method; retain actual
density and site diagnostics without assigning a zero error estimate.

For an absent neutral molecule, EqID: `henry_constant_px` uses fugacity on
a pure solvent, a solvent blend or an electroneutral brine. Its symmetric
activity coefficient uses the pure solute liquid standard. The ionic
asymmetric convention above remains separate. The Sechenov secant compares
two molecular Henry constants on a solvent-mass basis. It describes those
endpoints only and excludes speciation and analytical uptake.

Thermochemical standard states and reaction correlations belong to the common
Engine property/formulation owners; they do not modify the residual EOS.
Their coefficients require complete independent source evidence. Reference
pressure is not the trial pressure unless the declared transformation says so.

## 11. Density closure

Use EqID: `density_residual`, EqID: `pressure_density_derivative` and
EqID: `mechanical_stability`. The root-selection algorithm and failure meaning
are [ALG-DENSITY](algorithms.md#alg-density). A mathematical fixed-density
state can exist on a mechanically unstable branch. A specified-pressure
physical phase must meet the root's mechanical criterion; neither choice
establishes global equilibrium.

## 12. Domain and rejection rules

Reject graph polarization, self-energy and finite-wave-number energy.
Adding them without an overlap subtraction could duplicate fitted dielectric,
orientation, dipolar, Born or shell work. Explicit graphs exclude superancillary
selection and fitting of graph coordinates or allocated bond capacities.

The optional `ion_mixing` declaration is one record or an array of records.
A record without a `kernel` names a nonempty list of neutral `solvents`, two distinct same-sign
`ions`, one `counter_ion` of opposite sign, two constant `coefficients` and
`electrostatic_mixing` set to `none` or `unsymmetrical`. Both signs use the
existing `cation_pair_mixing` and `cation_triple_mixing` coefficient families
and the `cation_mixing` output. A legacy `cation_mixing` record with `solvent`,
`cations` and `anion` retains its positive-pair restriction and arithmetic.
It corresponds to one solvent and `none`. The two declarations may coexist for
different pairs. Each unordered pair occurs once across both declarations.
Records add in lexicographic order of the sorted ion ids. Omitting either ion
from a selection drops its record. Retaining both requires every named solvent
and all declared counter-ions. An identical record shared across packets contributes once.

For `kernel` set to `L` or `X`, retain `solvents` and `ions`. Declare
`reference_density` as a positive magnitude in `kilogram / meter ** 3`,
`contact` as `unity` or (X only) `additive`, and `electrostatic_mixing` as
`none` or `local`. Only additive contact takes a dimensionless
`reference_packing_fraction` strictly between zero and close packing.
Both scales use magnitude and unit records. The `coefficients` list contains
one `cation_pair_mixing` coefficient and zero or more `cation_triple_mixing`
coefficients, each triple carrying its own distinct opposite-sign `counter_ion`.
Order triples by pair then counter-ion ID. The fitted pair key is $(i,j)$
and the triple key is $(i,j,k)$. A unique triple also accepts $(i,j)$.

EqIDs `vapor_safe_ion_mixing` and `local_electrostatic_mixing` admit zero
solvent mass for these records. At fixed composition in vacuum the pair,
triple and local increments vanish as $O(\rho^5)$, $O(\rho^6)$ and
$O(\rho^6|\ln\rho|)$, respectively. Screening and ionic insertion
restrictions still apply. Local unequal-charge mixing has the same
logarithmic transverse curvature as the reference-slope term in liquid.

For records without a kernel, EqID `cation_pair_triple_mixing_helmholtz` applies in every phase. Only the
declared counter-ion has a triple term for a given pair. All ions enter the
ionic strength for EqID `unsymmetrical_electrostatic_mixing`. The latter
requires an explicit `a_phi` record with an `identity`, a `reference_solvent`
from the declared subset and either a `value` in `kilogram ** 0.5 / mole ** 0.5`
or a `temperature_law` with the same units divided by kelvin to the term power.
The law uses the polynomial part of `polynomial-plus-reciprocal-temperature`,
powers 0 through 3, with a positive intercept and positive evaluated slope.
The named pure solvent supplies the reference for the coefficients. With
multiple solvents this approximates the electrostatic slope by that reference
value. It gives no composition dependence of the slope itself. The mass
$\bar W=\sum_{s\in S}M_sx_s$ separately fixes the molality basis. A positive
mass of another declared solvent keeps this basis finite at zero water.
The [aqueous qualification](#cation-mixing-qualification) does not extend to
organic-rich phases or to transfer of chloride coefficients to sulfate.

For unequal charges under `unsymmetrical`, every $I>0$ admits derivatives
through order three. Scaling all ions by $t$ gives a correction of order
$t^2\ln t$, subleading to Debye–Hückel screening. At $I=0$ its energy and
first actions vanish. Second and third actions with an ionic direction return
`IonicInsertion` because transverse curvature diverges logarithmically and the
third derivative grows as $1/t$. Actions inside the neutral support are zero
for this term. Equal charges cancel identically. The short-range terms retain
their finite wet-face derivatives.

For records without a kernel at exactly zero declared solvent mass, either partner absent gives zero on that
fixed support, including thermal, volume and coefficient derivatives. Dense
transverse zeros are storage only. With one partner present the absent partner's
chemical potential, fugacity and fugacity actions return `IonicInsertion`.
Separate scalar insertions do not authorize mixed derivatives. Both partners
present require positive solvent mass even for zero coefficients or an
underflowing ion product. Component support signatures distinguish dry and
wet evaluations. Existing ion-free screening and insertion restrictions still apply.

Finite temperature bounds attached to the selected source records are
intersected by the resolver and enforced for every topology. A record whose
source domain is explicitly unknown contributes no invented numerical bound.

See the [Figiel and iodide input domain](#figiel-and-iodide-input-domain)
for the source-specific selection and pressure restriction.

Relative-permittivity behavior is selected by one source-neutral Model Family
choice in the canonical Parameters document. Section 6 lists its choices and
equations. A choice consumes only its own records; any other
permittivity record is rejected. Citations to the
papers that support a choice and its coefficients remain in provenance; paper
names do not select runtime implementations. `Parameters.from_mapping(...)`
and `Parameters.from_json(...)` parse the same strict document, which must
provide every coefficient and one complete fixed topology needed by the
selected model. No model choice or topology broadens the temperature,
pressure, composition, or fitted-parameter evidence recorded by its sources.

See [Ascani Case Study 2 input selection](#ascani-case-study-2-input-selection)
for the source-specific pair classifications.

The [Held2008 input selection and reference restriction](#held2008-input-selection-and-reference-restriction)
retains its fail-closed source-state requirement.

The fully dissociated Debye--Huckel model family also accepts explicitly
declared neutral--ion and opposite-charge `k_ij` records when a different
source strategy requires those dispersion interactions. Same-sign ionic
dispersion remains identically suppressed by the EOS and its declared pair
record must be `k_ij = 1`. The Engine does not infer either strategy from a
component identity or application.

Topology is determined by the selected components, not by unrelated records
remaining in their source bundle. A selection containing no nonzero charge is
neutral or associating according to its explicit sites; ionic contributions
activate only when the selection contains both positive and negative charges.

Construction or evaluation fails on:

- missing parameter, model, pair, site, source, unit, or domain records;
- non-electroneutral ordinary ionic composition;
- nonpositive dielectric values or Born/shell diameters;
- association nonconvergence or an ill-conditioned association Jacobian;
- packing-limit violation, density branch ambiguity, or mechanical
  instability of a specified-pressure root; and
- a requested derivative or property whose defining Jacobian is singular.

## 13. Scope and derivative boundaries

At zero ionic strength the bonding term vanishes along the ion-free face.
Its $x_b\sqrt I$ dependence precludes ionic insertion when a bonded component
is present, and mixed ionic and bond-component derivatives of order two or
higher even if that component is absent. Tangential derivatives are regular.

EOS supplies residual thermodynamics. Equilibrium, reaction standard states,
reference thermochemistry and fitting have separate responsibilities inside
the same Engine. Their absence in the current implementation is a transfer
gap, not a permanent ban on the accepted target. Solids, critical-point
conditions as an augmented equation system and kinetics require separately
justified scientific extensions. The [dissociated reference](#51-ion-pair-edges)
has no general predictive qualification from its dilute limits or the
[IP2 comparison](https://github.com/tannerpolley/epcsaft/issues/467#issuecomment-7676856273),
where pairing worsened held-out aqueous MgSO₄ osmotic predictions beyond
experimental scatter while changing sign between primitive MSA and DH
references. Decision D6 on pair-dependent screening (joint BiMSA or
binding DH), Born solvation and permittivity remains deferred because
those comparisons cannot isolate screening feedback from reference,
contact-distance and proxy errors. ADR 0011 admits the optional Gross–Vrabec dipole–dipole term, and ADR 0014
admits the optional Gross quadrupole–quadrupole term. Section 4.3 defines
their combined neutral model including the dipole–quadrupole cross term.

Residual EOS parameters and reference thermochemistry are separately declared
physical records. Public density/pressure state calls supply temperature and
composition with exactly one of density or pressure; native amount-volume
coordinates retain their defining meaning. Reference calculations additionally require
the declared stoichiometry, basis and standard state. Physical-input resolution
and unit arithmetic belong to the native admission owner.

The model/property owner converts declared reaction correlations to reference
Gibbs offsets and their temperature derivatives; equilibrium consumes those
values consistently. Request value and derivative orders explicitly. Missing
thermochemistry or unsupported actions produce typed unavailable total fields
while preserving valid residual properties. These are required semantics;
class names and installed availability belong to the public interface and the
[limits page](https://tannerpolley.github.io/epcsaft/limits.html), not this mathematical specification.

On an ion-free support, Born and screening are identically zero before reciprocal
permittivity, solvation mixing or screening operations are evaluated. Their
supported temperature, density, neutral-composition and parameter actions,
including mixed actions, are exactly zero. In the absence of a local-field declaration,
pure CO₂ has no dielectric solvent in this model: its zero bulk-permittivity diagnostic supplies no ionic-insertion
limit. The empty electrostatic sums require no replacement permittivity or floor.

With finite positive limiting solvent permittivity, a dilute ionic path has a
linear Born leading term and a screening leading term proportional to ionic
strength to the power 3/2. Born's first insertion derivative is generally
nonzero. The screening second insertion derivative diverges. Neutral-restriction derivatives therefore
do not establish unrestricted composition derivatives. Absent charged ordinary
chemical-potential/fugacity slots and their parameter columns are unavailable
with `IonicInsertion`; present neutral slots and regular scalar calorics remain
available. Pressure closure preserves this admission. Full-species insertion
planes on a zero-inventory face require separate qualification.

Zero amount of an associating species is not permission to add a positive
composition floor. The unweighted mass-action Jacobian may remain regular
where a composition-weighted stationary association Hessian becomes singular.
Retain valid central states and report unsupported derivative directions
separately. See [ALG-ASSOCIATION](algorithms.md#alg-association).

Ordinary physical ionic states require electroneutrality and explicit charges.
Unconstrained composition partials use a declared mathematical extension;
they do not admit a charged physical feed. A neutral subset is selected from
its own components/sites, not unrelated ionic records in its source packet.
Source extrapolation must be identified separately from mathematical domain
validity; convergence does not expand a source's applicability.

Central mixing-energy and entropy terms use the continuous limit of n_i log n_i
at zero component amount. Positive total amount suffices for mole fractions;
logarithmic coordinates and insertion chemical potentials require separate
interior/limit treatment. An incipient phase at zero total amount uses the
independent intensive chart in the equilibrium formulation.

## Appendix: Special cases and numerical qualification

### Figiel input identity and calibration evidence

<a id="adopted-figiel-input-and-model-identity"></a>

The source-complete starting input is the immutable
[figiel-yu-held-2025/3 packet](../../../data/packets/figiel-yu-held-2025/3/packet.toml),
with parameter JSON SHA-256
3d37235cd8217e056f55005bfdf2b65dcf7c4a8621e239bdd40a70c273a9be8c.
Its packet fingerprint is retained in [packet-locks.json](../../../data/packet-locks.json).
Supply the JSON to Parameters.from_json and an ordered component subset;
no paper name selects physics. For the fixed-density equation control, the
subset is (water, sodium-cation, chloride-anion), T = 298.15 K,
rho_m = 56000 mol m^-3, and x = (0.98, 0.01, 0.01) in that order. The
calculated pressure is about 17.1 MPa, outside the packet's reported 1-bar
conditions; it tests admission and equations, not empirical accuracy.

The document declares base: pc-saft with the Gross reference and
dispersion rules of §4; association: general-site with explicit water A/B
sites and no ion sites (§5); electrolyte: born with Debye--Huckel,
same-sign ionic dispersion exclusion, and corrected SSM+DS Born (§§6–7);
and permittivity: ion-fraction-suppression with salt-free solvent mass
averaging and source coefficient 7.01 (§6). Its explicit charge, pair,
association, and correlation records supply units and source locators.
Segment, ionic packing, Debye--Huckel, and fitted Born diameters are distinct
inputs; their source relations are stated in §§4, 6, and 7. Equilibrium and
reported activities use the existing reference conventions in §10.
The packet's reported evidence domain is 298.15 K, 1 bar, and ion mole
fraction up to about 0.38. It does not provide missing ideal caloric inputs.

The [current-wheel admission control](../../../docs/scientific/reviews/modular-baseline-admission-2026-09-22.md)
retains sampled values, derivative outputs, exact input identities, and limits.

Figiel parameter roles and calibration rows remain with the existing
reproduction target ledger (private research repository):
the canonical Data packet owns reusable model inputs, while the reproduction
analysis owns paper-specific fitted targets and partitions. Its
parameter-role ledger (private research repository)
(SHA-256 `932e8baa90fcefbaa8c3a8730cdeadd83a4c01f0a3b109f4e4cd0319aee9312b`)
covers 122 source cells from Tables 2–5, their association/segment-count
footnotes, and Eq. 11. It classifies 57 cells as fitted in Figiel, 33 inherited
from cited sources, 13 fixed or assumed, and 19 blank or unpublished. Explicit
published zero interactions stay fitted records; blank cells remain absent.
Table 1 solvent-permittivity values and the fixed ionic-region value are
source-provided inputs in the version-3 Data packet, outside that census and
not regression targets. The parameter document preserves compatible identities:
Table 2 water `f_k` is `component/water/solvation_factor`; Table 3 sodium
`d_i^Born` is `component/sodium-cation/born_diameter`; Table 4 sodium–chloride
`k_ij` is `pair/chloride-anion/sodium-cation/k_ij`; Table 5 sodium–water `k_ij`
is `pair/sodium-cation/water/k_ij`; the Eq. 11 coefficient 7.01 is
`model/relative_permittivity/ion_fraction_suppression_coefficient`; and Table 1
`epsilon_r,ion = 8` is
`model/relative_permittivity/ionic_region_relative_permittivity`. The source
`2B` association choice is materialized as explicit A/B sites, and the Table 3
segment sigma remains distinct from the fitted Born diameter; packing and
Debye–Huckel diameters use the source transformation
`d_i^pack = d_i^DH = 0.88 sigma_i`.

The 407-row calibration-observation ledger (private research repository)
(SHA-256 `4d6ce439f732d44c6cee08d9d800cef6f844eb297a30ebf935daa1c65403c5e7`)
records each row's role, value and unit, species/solvent, temperature,
pressure, composition basis/value, thermodynamic basis, source locator and
row, extraction or construction, source hash, and uncertainty status. It retains
the published order: SI Table S5 water solvation, NaBr MIAC, aqueous MIAC,
Eq. 19 transfer construction, dielectric correlation, then SI Table S4 density
and osmotic-coefficient data. The current five-ion Born-diameter tracer uses
only five SI Table S5 reported averages as targets and their 27 underlying
literature values as support: `T = 298.15 K`, `P = 1 bar`, `x_ion -> 0`, with
the x-treatment from gas at 1 bar to a hypothetical dilute-ideal solution at
1 bar. The SI reports no pointwise uncertainty.

The ledger classifies 191 rows as direct, 47 table-derived, 90 digitized, 43
constructed, and 36 missing-primary-source. In particular, its 36 NaBr MIAC
rows for methanol and ethanol remain explicitly missing-primary-source: each
is dimensionless at 298.15 K and 1 bar on a formula-unit molality basis, but
the retained lab CSVs have no primary-paper extraction result. Digitized and
constructed values remain marked as such; Eq. 19 constructed solvation rows
are not source observations. The ledger preserves calibration roles and
conditions without asserting a complete replay of the paper's objective,
weights, or uncertainty model. It is source-design evidence, not a new fit or
an extension of the baseline's numerical claim.

### Figiel and iodide input domain

The first electrolyte model is bounded to the Figiel source records for water,
methanol, ethanol, `Li+`, `Na+`, `K+`, `Cl-`, and `Br-` at `T = 298.15 K` and
`0 <= x_ion <= 0.38`. A distinct aqueous bundle admits source-complete NaI and
KI at the same conditions without changing established model fingerprints.
LiI remains excluded because Figiel Table 4 publishes no `Li+/I-` interaction.
Each admitted MIAC calculation selects one solvent
composition, one cation, and one anion. A mixed-solvent selection additionally
requires every solvent pair and cross-association record. The ordinary-state
composition is electroneutral. The
retained Figiel records report `p = 1 bar`; evaluation at another pressure is
a mathematical EOS result, not source-backed physical validation at that
pressure. The dielectric suppression relation is not evidence for another
solvent, temperature, component topology, or larger ion fraction. Solver
convergence does not expand that evidence.

### Association source conversions

The MEA nine-species packet from version 5 converts the Fakouri
Baygi 2015 (DOI `10.1016/j.cherd.2014.07.017`, Eq. 4) MEA 2B volume this way;
the conversion analysis (private research repository)
owns the evidence.

The Figiel2025, Figiel–Yu–Held 2025, Khudaida2026 and MEA nine-species packets
name `wolbach-sandler` from their current versions onward, with its
pure-component self-edge inputs and its provenance for both admitted cross
directions. Their earlier versions name `arithmetic-energy-geometric-volume`
and stay unchanged as immutable records.

### Permittivity comparisons on the Figiel parameter base

The bounded comparison uses Perdomo2025 Table 3 at `T=298.15 K` and
`P=2508 Pa`, with explicit-species compositions in EOS order
`(water,Na+,Cl-)`:

```text
x_v = (1-2(1.41063e-116), 1.41063e-116, 1.41063e-116),
x_l = (0.826112, 0.086944, 0.086944).
```

At the corrected retained vapor volume `V=0.9841 m3 mol^-1`, Figiel gives
`epsilon_r=78.09`, while Schreckenberg and Rueben give approximately
`1.00142` and `1.000324`. Thus the density topologies repair the dilute-vapor
limit at the equation level. The retained SAFT-gamma Mie liquid volume
`1.787e-5 m3 mol^-1` is not an ePC-SAFT pressure root: direct ePC-SAFT pressures
are about `-2.08e8` to `-2.16e8 Pa` across the four topologies. Comparisons of
chemical potentials therefore use each topology's own pressure-certified
root, not the retained foreign-EOS liquid volume.

The diagnostic changes only the permittivity records on the explicit
Figiel2025 ePC-SAFT/SSM+DS parameter base. Its immutable fingerprints are:

```text
Figiel          sha256:79faf0da75ddb6dfe44d0282f93c5c9497941bee82227d8d76dd1149618838ef
Zuber           sha256:bb00c286a3d36a14485b96ae72577716a3a8813708d7ec5907f1da7cc03bcc1f
Schreckenberg   sha256:07d3034eb210e89c6a2ecb736735c85fafeb6161c03c4febd473428c8883d47a
Rueben          sha256:9d7ae94f2cda937ea541a3d65da3d04c66d62cca0af8fff23896456f3602cbf2
```

The vapor root is `V=0.9862436645 m3 mol^-1` for every topology. The liquid
root and electrostatic results are:

| topology | liquid `rho_m` / mol m^-3 | `epsilon_v` | `epsilon_l` | `a_l^DH` | `a_l^Born` | mean-ion gap / `RT` | water gap / `RT` |
|---|---:|---:|---:|---:|---:|---:|---:|
| Figiel composition-only | 59380.0341 | 78.0900 | 35.1922 | -0.350489 | -24.5552 | -269.7235 | 0.0170 |
| Zuber ion-specific | 59364.9061 | 78.0900 | 40.9716 | -0.292775 | -24.6290 | -269.5921 | 0.0089 |
| Schreckenberg density | 59466.9217 | 1.001419 | 69.7591 | -0.154498 | -24.8146 | -170.8193 | -0.0177 |
| Rueben perturbation | 59456.7965 | 1.000323 | 74.7311 | -0.142058 | -24.8321 | -170.6547 | -0.0231 |

Here the reported phase-equilibrium diagnostic is evaluated from EOS
fugacity coefficients,

```text
Delta_mu_ion/(RT) = (1/2) sum_(i=Na+,Cl-)
                     ln[(x_i^v phi_i^v)/(x_i^l phi_i^l)],
Delta_mu_water/(RT) = ln[(x_water^v phi_water^v)/
                          (x_water^l phi_water^l)].
```

All displayed roots have positive `dP/d(rho_m)` and pressure closure within
`3e-6 Pa`. Zuber's explicit ion coefficients barely change the approximately
`270 RT` mismatch. Schreckenberg and Rueben improve it by about `99 RT`, but a
remaining `171 RT` mean-ion gap is still far from equilibrium. The water gap is
already within `0.024 RT`, which localizes this endpoint disagreement to ionic
solvation rather than solvent phase equality.

As a liquid-property cross-check at `298.15 K`, `1 bar`, and `1 mol kg^-1`
aqueous NaCl, HamerWu1972 Table 16 reports `gamma_+/-=0.657`. With all other
Figiel parameters unchanged, the EOS returns `0.70721` for Figiel,
`0.66422` for Zuber, and `0.55220` for Rueben. Their corresponding practical
osmotic diagnostics are `0.97101`, `0.94640`, and `0.87190`; no acceptance claim
is assigned to those three osmotic numbers here. The Schreckenberg reference
path, which formerly failed on a lone stable root, now completes and gives
`0.56348`. The common-data comparison
(engine/tests/cases/dielectric-alternatives (private research repository))
supersedes these single-point diagnostics for water/NaCl at 298.15 K and 1 bar.

Since the retained ePC-SAFT ion, Born, and interaction parameters were not
fitted with the density topologies, this is equation and topology evidence,
not VLE validation or authority to change a caller-owned default. The next
scientific step is a parameter regression study (sensitivity and refit) with liquid
dielectric-decrement, density, MIAC, and osmotic anchors before cross-package
equilibrium validation. The density-based topology is worth pursuing; changing
only the Zuber suppression coefficients is not supported as the next priority
by this comparison.

### Cation-mixing qualification

The coefficients are qualified only for retained aqueous water/chloride-salt
cases at 298.15 K and 1 bar; the Yao
calibration covers ionic strength through 8.3 mol/kg. It gives no vapor, dry-salt,
mixed-solvent, nonaqueous, temperature-law, caloric or stability qualification.
In particular, it has no ideal-gas residual limit at fixed composition.
Occupied additional neutrals and organic-phase effects are unqualified
extrapolation.

For an **illustrative**, electroneutral organic-rich composition, take water
$x_s=10^{-3}$, Li and Mg $x_i=x_j=10^{-6}$, chloride $x_k=3\times10^{-6}$,
and the remainder neutral organic. Substituting $M_s=0.01801528$ kg/mol,
$\theta=-0.2205$ kg/mol and $\psi=0.024$ kg²/mol² gives
$\Delta a^r\simeq-2.426\times10^{-8}$, about $-6.0\times10^{-5}$ J/mol
of phase at 298.15 K. The Li chemical-potential contribution is nevertheless
$\Delta\mu_i/(RT)=2\theta m_j+\psi m_jm_k\simeq-0.02426$, about
$-60$ J/mol of inserted Li or $-0.0105$ decade in its activity contribution.
These rounded formula substitutions are neither an Engine run nor a predicted
phase or physical validation. At fixed water molalities the molar energy scales
with $x_s$ while ion chemical potentials stay finite. At fixed nonzero ion
fractions the pair and triple terms instead grow as $x_s^{-1}$ and $x_s^{-2}$
as $x_s\to0$; there is no universal small-organic-phase bound.

### Ascani Case Study 2 input selection

The Ascani Case Study 2 bundle is a separate exact selection of water,
1-butanol, `Na+`, `K+`, and `Cl-` at `T = 298.15 K` and `p = 1 bar`. It requires
all ten unordered `k_ij` and `l_ij` pair classifications explicitly. The
same-sign `Na+/K+` dispersion pair is source-marked not applicable; its
equation-level zero cannot be used as source evidence for another pair. The
bundle also carries the source-derived water/1-butanol cross-association
energy and volume while preserving the distinct `k_ij_hb` provenance. Its
source records preserve the combined-dielectric and uncorrected-Born
provenance, while it and the Figiel records resolve through the same canonical
`born` equation with explicit fixed coefficients. Those source distinctions
remain packet provenance and do not create runtime variants or alter packet
fingerprints.

### Held2008 input selection and reference restriction

The Held2008 bundle is a source-complete selection of water plus all 29 Table 2
ions at `T = 298.15 K` and `p = 1 bar`. It requires explicit water--ion
`k_ij = 0` and ion--ion `k_ij = 1`, so no ion--ion dispersion is silently
introduced. It uses the source's fully dissociated Debye--Huckel formulation
with concentration-independent water permittivity and has no Born term,
ion-pairing, or reaction-equilibrium behavior. Evaluation or the
standard-reference evaluator outside the recorded source state is not
source-backed, and the evaluator fails closed outside that state.
