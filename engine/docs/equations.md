# EOS Equation Registry

Canonical, human-editable equation definitions. Edit each equation here once;
`python3 engine/tools/sync_equation_registry.py` generates the YAML index.
The index is not an implementation-availability declaration. Symbols, source
applicability and conventions are in [full-eos.md](science/full-eos.md) and
[formulation.md](equilibrium/formulation.md); methods and derivative domains
are in [algorithms.md](science/algorithms.md).

Each definition has one stable heading, the five metadata lines, and one
LaTeX display block. Preserve this small format so the existing checker can
reject accidental omissions. Source status describes derivation, not acceptance
of a numerical implementation. Historical method equations do not select a
current numerical method.

## `errors_in_variables_objective`

- Section: Parameter estimation
- Status: Exact derivation
- Source: Zavala (2008), thesis chapter 4, §4.2, Eq. (4.2), printed p. 53 (PDF p. 65)
- Description: Joint least squares for model parameters v and one standardized correction u per measured input shared by outputs of experiment k, with an optional known correlation R over the positive-weight output errors followed by the active input corrections.
- Change note: sigma_q is finite and nonnegative; zero eliminates its coordinate. Objective sigma_y is finite and positive. Difference residuals use sqrt(w)=a/sigma_y exactly once. Report-only outputs and zero-sigma inputs occupy no row of e or R. A declared covariance C converts through the sigmas; R is fixed, symmetric positive definite with unit diagonal within 64 m epsilon, and never repaired. R = I recovers the independent sum.

$$
q_{kj}=q^M_{kj}+\sigma_{q,kj}u_{kj},\quad
r^x_{kj}=u_{kj},\quad r^y_{ki}=\frac{f_{ki}(\theta(v),X_k(q_k))-y^M_{ki}}{\sigma_{y,ki}},\qquad
\mathbf e=\begin{bmatrix}\mathbf r^y\\\mathbf r^x\end{bmatrix},\quad
R=\Sigma^{-1}C\,\Sigma^{-1}=LL^T,\quad
\min_{v,u}\frac12\lVert L^{-1}\mathbf e\rVert^2
\;\overset{R=I}{=}\;\frac12\sum_{k,i}(r^y_{ki})^2+\frac12\sum_{k,j}(r^x_{kj})^2.
$$

## `heat_capacity_ratio`

- Section: Thermodynamic properties
- Status: Exact derivation
- Source: Exact derivation from `pressure`, `residual_chemical_potential` and the T/V Hessian columns of State
- Description: Ratio of the total isobaric and isochoric molar heat capacities.
- Change note: Computed only on request; unavailable unless the total c_p (`total_heat_capacity_cp`) and c_v (`total_heat_capacity_cv`) are available, finite and positive, so it needs ideal thermochemistry.

$$
\gamma=\frac{c_p}{c_v}.
$$

## `henry_constant_px`

- Section: Equilibrium / Reaction standard states
- Status: Exact derivation
- Source: Fugacity definition with the raw density-standard reference of `neutral_reaction_reference_transfer`
- Description: Insert an absent neutral molecule into a normalized electroneutral liquid background b at fixed T and P along x = (1−ε)b + εe_i. The symmetric mole-fraction activity coefficient additionally requires a qualified pure liquid at T and P.
- Change note: A salt formula amount ξ in mol on a fixed solvent blend defines the endpoint secant in kg/mol of formula units. H^px is in Pa and H^pm in Pa kg/mol. Positive k denotes salting out. Parameter derivatives hold T, P and b fixed. HenryConstant observes H^px in Pa. InfiniteDilutionActivityCoefficient observes the natural logarithm of the symmetric activity coefficient.

$$
\begin{aligned}
L_i^\infty &= \ln(\rho_m/\rho_0)+\Phi_{n_i},\qquad \rho_0=1\ \mathrm{mol\,m^{-3}},\\
H_i^{px} &= \lim_{x_i\to0} f_i/x_i=P\phi_i^\infty=RT\rho_0\exp L_i^\infty,\\
\ln\gamma_i^\infty &= L_i^\infty-\ln(P/(RT\rho_0))-\ln\phi_{i,\mathrm{pure}}^L,\\
D_\theta\ln H_i^{px} &= D_\theta L_i^\infty,\qquad D_\theta H_i^{px}=H_i^{px}D_\theta L_i^\infty,\\
D_\theta\ln\gamma_i^\infty &= D_\theta L_i^\infty-D_\theta\ln\phi_{i,\mathrm{pure}}^L,\\
W &= \sum_{s\in S} n_sM_s,\quad m_i=n_i/W,\quad H_i^{pm}=\lim_{m_i\to0} f_i/m_i=H_i^{px}\sum_{s\in S} b_sM_s,\\
k_s &= \frac{\log_{10}(H_{i,\mathrm{brine}}^{pm}/H_{i,0}^{pm})}{\xi/W_{\mathrm{brine}}},\qquad \xi>0.
\end{aligned}
$$

## `independent_feed_measurement_coordinates`

- Section: Parameter estimation
- Status: Exact derivation
- Source: Normalization and electroneutrality constraints in the equilibrium formulation
- Description: Caller-named independent species fractions and dependent species preserve a fixed feed total N in mol, normalization and charge; B has identity rows for independent species.
- Change note: Fractions are mol/mol; charges z are component charge numbers. One neutral dependent species or two dependent species with distinct charges solve the constraint block. The entire caller-declared box must map into [0,1], with fixed support; no trial normalization or input clipping is permitted.

$$
\mathbf x_k=\mathbf b_k+B_k\mathbf q_k,\quad \mathbf n_k=N_k\mathbf x_k,\quad
\mathbf1^TB_k=\mathbf z^TB_k=0,\quad \mathbf1^T\mathbf b_k=1,\quad\mathbf z^T\mathbf b_k=0,\qquad
\frac{\partial\mathbf n_k}{\partial u_{kj}}=N_kB_{k,:,j}\sigma_{q,kj}.
$$

## `errors_in_variables_residual_derivative`

- Section: Parameter estimation
- Status: Exact derivation
- Source: Differentiation of errors_in_variables_objective and independent_feed_measurement_coordinates; existing exact pressure-closed and solved-equilibrium actions.
- Description: Native first derivatives of standardized measurement residuals; D maps optimizer model parameters to physical parameters; a declared correlation applies the same triangular solve to every complete column.
- Change note: Input-prior rows are exact identities before whitening. T/P actions include finite and reference states; molality actions hold the reference ladder fixed. Ionic T/P reference columns are the terminal-pair limit of `reference_limit_terminal_pair`. Raw prediction columns dy/dv and sigma_q dy/dq come from the physical actions, never from whitened rows.

$$
\frac{\partial r^y_{ki}}{\partial v_a}=\frac1{\sigma_{y,ki}}\sum_b\frac{\partial f_{ki}}{\partial\theta_b}D_{ba},\quad
\frac{\partial r^y_{ki}}{\partial u_{kj}}=\frac{\sigma_{q,kj}}{\sigma_{y,ki}}\frac{\partial f_{ki}}{\partial X_k}\frac{\partial X_k}{\partial q_{kj}},\qquad
\frac{\partial r^x_{kj}}{\partial v_a}=0,\quad\frac{\partial r^x_{kj}}{\partial u_{lh}}=\delta_{kl}\delta_{jh},\qquad
\frac{\partial(L^{-1}\mathbf e)}{\partial(v,u)}=L^{-1}\frac{\partial\mathbf e}{\partial(v,u)}.
$$

## `active_binary_interaction_mapping`

- Section: Native phase coordinates
- Status: Implementation convention
- Source: EOS active-coordinate convention for the symmetric binary pair
- Description: Map one active unlike-pair k_ij coordinate into the symmetric binary matrix.
- Change note: Resolved diagonal values remain fixed.

$$
\boldsymbol{k}(\theta)=
\begin{bmatrix}
k_{11}&\theta\\
\theta&k_{22}
\end{bmatrix}.
$$

## `active_binary_size_interaction_mapping`

- Section: Native phase coordinates
- Status: Implementation convention
- Source: EOS active-coordinate convention for the symmetric binary pair
- Description: Map one active unlike-pair l_ij coordinate into the symmetric binary matrix.
- Change note: Resolved diagonal values remain fixed and k_ij remains unchanged.

$$
\boldsymbol{l}(\theta)=
\begin{bmatrix}
l_{11}&\theta\\
\theta&l_{22}
\end{bmatrix}.
$$

## `active_parameter_coordinate_identity`

- Section: Native phase coordinates
- Status: Implementation convention
- Source: Native active-coordinate convention for explicit storage slots
- Description: Define one linear active coordinate and its derivative identity over the slots it owns.
- Change note: A symmetric unlike pair owns both reciprocal off-diagonal slots. A polar moment owns one component slot with fixed positive count and positive moment. An exponential diameter amplitude or a consumed polynomial or reciprocal permittivity coefficient owns one term slot. Fixed slots have zero coordinate derivative.

$$
p_s(\theta_a)=\theta_a\;(s\in S_a),\qquad
\frac{\partial p_s}{\partial\theta_a}=1\;(s\in S_a),\qquad
\frac{\partial F}{\partial\theta_a}=\sum_{s\in S_a}\frac{\partial F}{\partial p_s}.
$$

## `affine_parameter_coordinate_map`

- Section: Parameter regression / Affine coordinates
- Status: Exact derivation
- Source: Multivariate chain rule applied to `active_parameter_coordinate_identity`
- Description: A normalized optimizer value v maps to a base value q and proportional physical targets across parameter families. Bounds apply to q. Coefficients carry target-unit/base-unit; reciprocal pairs count once.
- Change note: Nonzero signed coefficients and positive numerical scales are explicit inputs. Row order is independent EOS targets, dependent Born diameters, then reaction coefficients. Reaction coordinates have no EOS targets. Fixed slots remain outside the target list.

$$
q_j=o_j+s_jv_j,\qquad \theta_k=c_kq_j,\qquad
D_{kj}=\frac{\partial\theta_k}{\partial v_j}=c_ks_j,
\qquad s_j>0,\quad c_k\ne0,
$$
$$
J_{\mathrm{opt}}=\operatorname{diag}\!\left(\sqrt{w}\,\frac{dr}{dy}\right)J_{\mathrm{physical}}D,
\qquad C_{\mathrm{physical}}=D C_{\mathrm{optimizer}}D^T.
$$

## `active_parameter_unit_transformation`

- Section: Native phase coordinates
- Status: Exact derivation
- Source: Multivariate chain rule for linear unit conversion
- Description: Transform active-coordinate gradients and mixed Hessians between source and native units.
- Change note: Supported parameter conversions have a multiplicative scale and no additive offset.

$$
p^{\mathrm{native}}=s_p p^{\mathrm{source}},\qquad
\frac{\partial F}{\partial p^{\mathrm{source}}}=s_p\frac{\partial F}{\partial p^{\mathrm{native}}},\qquad
\frac{\partial^2F}{\partial p^{\mathrm{source}}\partial q^{\mathrm{source}}}
=s_p s_q\frac{\partial^2F}{\partial p^{\mathrm{native}}\partial q^{\mathrm{native}}}.
$$

## `angstrom_number_density`

- Section: Symbols, bases, and units
- Status: Exact derivation
- Source: [Gross2001], unit conversion used by Appendix A
- Description: Convert molar density to molecular number density on the angstrom basis.
- Change note: Uses the current EOS Avogadro constant and angstrom conversion.

$$
\widehat{\rho}=\rho_m\,N_A\,10^{-30}.
$$

## `association_contact`

- Section: Contribution intermediates / Association
- Status: Source equation
- Source: [Gross2001], hard-sphere contact rule used by association
- Description: Unlike-site hard-sphere contact function.
- Change note: The diameter indices i and j denote the rows owning the two sites. Mole fractions in mass action remain molecular.

$$
g_{ij}^{hs}=
\frac{1}{1-\eta}
+\frac{3d_id_j}{d_i+d_j}\frac{\zeta_2}{(1-\eta)^2}
+2\left(\frac{d_id_j}{d_i+d_j}\right)^2
\frac{\zeta_2^2}{(1-\eta)^3}.
$$

## `association_helmholtz`

- Section: Contribution intermediates / Association
- Status: Source equation
- Source: [Chapman1990], Eq.~(21)
- Description: Association residual Helmholtz contribution.
- Change note: Uses explicit site multiplicity from the resolved model.

$$
a^{assoc}=\sum_A x_{i(A)}\nu_A
\left(\ln X_A-\frac{X_A}{2}+\frac{1}{2}\right).
$$

## `pathway_weighted_association_helmholtz`

- Section: Contribution intermediates / Association
- Status: Source equation
- Source: [Hong2027], Eq.~(11), with the stationary association potential of `association_helmholtz`
- Description: Two simultaneous association solutions as one augmented site vector: declared sites of block w (weight $w$) and block w̄ (weight $\bar w=1-w$) never bond across blocks, so each block keeps its own mass action, and an undeclared site has weight 1. $L_b$ is the stationary potential summed over block $b$; $\ell_R$ is a corrected site's own summand.
- Change note: Off the root the weighted blocks stay stationary (energy error O(F²)), while the correction is not: its implicit site chain and the coupled site-defect error estimate are kept. A model without a declared block or correction keeps the ordinary arithmetic.

$$
a^{assoc}=w\,L_{w}(X)+\bar w\,L_{\bar w}(X)-\sum_{R\ \mathrm{corrected}}\beta_R X_R\,\ell_R(X),
\qquad
\ell_R=x_{i(R)}\nu_R\left[-\log1p(q_R)+\frac{X_Rq_R}{2}+\log1p(F_R)-F_R\right],
$$

## `symmetric_reactive_site_correction`

- Section: Contribution intermediates / Association
- Status: Exact derivation
- Source: [Hong2027], Eqs.~(7)--(10)
- Description: The bonding-state weight of a symmetric two-site reactive species applied to that site's association term only: with $f_1=2X(1-X)$ and $f_2=(1-X)^2$, $\omega_2=2f_2/(2f_2+f_1)=1-X$ exactly, so the corrected term is the site's ordinary term less $X_R$ times it.
- Change note: No 0/0 at $X=1$: the continuous zero-bonding limit is $\omega_2=0$. The correction is a per-site declaration; it names no species. It removes the reactive side of each reactive-partner pair from the second virial coefficient, because $X_R\ell_R$ is O(ρ).

$$
\omega_2=1-X_R,\qquad
a^{assoc}_{sym}=a^{assoc}_{sym,0}-X_R\,a_{R},\qquad
a_R=x_{i(R)}\nu_R\left(\ln X_R-\frac{X_R}{2}+\frac12\right)\ \text{on the root}.
$$

## `pathway_weight`

- Section: Contribution intermediates / Association
- Status: Implementation convention
- Source: logistic weight law declared for the [Hong2027] blend (Eq.~11 takes $w$ per state from Table S1)
- Description: Weight of the declared pathway blocks as a function of the loading $\alpha=x_a/x_b$ of two declared components and temperature, so one Helmholtz energy holds across states; $\partial w/\partial n_i$ and $\partial w/\partial T$ enter every derivative. The fixed pathway weight requires both $b_\alpha=b_T=0$, fixed and inactive: exact for the declared $w$, but resetting $w$ between states (the Table S1 convention) is not one fluid model.
- Change note: Both weights come from $e=\exp(-|z|)\le1$, so neither overflows and $\bar w$ keeps its relative precision. $\alpha$ enters only with a nonzero or active $b_\alpha$, and is then refused at $x_b=0$, never clipped.

$$
w=\sigma(z),\quad \bar w=\sigma(-z),\quad
z=b_0+b_\alpha\left(\alpha-\tfrac12\right)+b_T\,\frac{T-353.15\ \mathrm K}{40\ \mathrm K},\qquad
\sigma(z)=\begin{cases}1/(1+e),& z\ge0\\ e/(1+e),& z<0\end{cases}.
$$

## `pathway_weighted_cross_dispersion`

- Section: Parameter setup
- Status: Source equation
- Source: [Hong2027], Eq.~(12)
- Description: The binary dispersion parameter of a pair that declares a complement-pathway law, blended by the pathway weight before dispersion is evaluated.
- Change note: Blending the complete dispersion energies would be a different model. The complement law is a temperature law of the same form as `pair_parameter_temperature_law`.

$$
k_{ij}=w\,k_{ij}(T)+\bar w\,k_{ij}^{\bar w}(T).
$$

## `association_mass_action`

- Section: Contribution intermediates / Association
- Status: Source equation
- Source: [Chapman1990], Eq.~(15)
- Description: Association site-fraction mass-action equation with explicit multiplicity.
- Change note: Written in the zero-residual form used by the EOS.

$$
F_A=X_A\left[
1+\widehat{\rho}\sum_B x_{i(B)}\,\nu_B\,X_B\Delta_{AB}
\right]-1=0.
$$

## `association_strength`

- Section: Contribution intermediates / Association
- Status: Source equation
- Source: [Gross2002], cross-association rule; [Chapman1990], Eq.~(18)
- Description: Site-pair association strength using explicit or rule-resolved parameters. Under `sigma-cubed` (default), the scale is the arithmetic mean segment size with its unlike correction, or the geometric mean with the same correction on Wolbach–Sandler and induced edges. Under `diameter-cubed`, the scale is the arithmetic mean of the effective hard-sphere diameters at the state temperature and the unlike size correction is zero.
- Change note: For grouped chains use the site rows i and j for sizes, contacts and l_ij. The correction vanishes within one component.

$$
\Delta_{AB}^{ij}=g_{ij}^{hs}
\left[\exp\left(\frac{\epsilon_{AB}^{ij}/k_B}{T}\right)-1\right]
s_{ij}^3\kappa_{AB}^{ij},
\qquad
s_{ij} =
\begin{cases}
\tfrac{1}{2}(\sigma_i(T)+\sigma_j(T))(1-l_{ij}), & \text{sigma-cubed, ordinary edge},\\
\sqrt{\sigma_i(T)\sigma_j(T)}(1-l_{ij}), & \text{sigma-cubed, Wolbach--Sandler or induced edge},\\
\tfrac{1}{2}(d_i(T)+d_j(T)), & \text{diameter-cubed}.
\end{cases}
$$

## `ion_pair_association_strength`

- Section: Contribution intermediates / Association
- Status: Implementation convention
- Source: [Silva, Liang and Kontogeorgis (2026)](https://doi.org/10.1021/acs.jpcb.5c04209), Eqs. (18), (23)–(24), (33). DH uses [Silva et al. (2024)](https://doi.org/10.1063/5.0184269), Eq. (8) and text after (9). MSA uses [Naseri Boroujeni et al. (2023)](https://doi.org/10.1063/5.0170146), Eqs. (44)–(48) at zero explicit pair density.
- Description: Screened reference contact approximation for $z_i z_j<0$. Use positive bulk relative permittivity, $T$ in K, `contact_distance` $a>0$ and Bjerrum length $\ell_B$ in Å. Both the positive Ebeling constant and the edge strength are particle volumes in Å³. Divide the source molar constant by $N_A$ in consistent length units.
- Change note: Use `association_contact` and fully dissociated densities $\hat\rho_i=10^{-30}N_A\rho_m x_i$ in Å⁻³ for $\rho_m$ in mol/m³. Convert DH screening from m⁻¹ to Å⁻¹. For `primitive_msa_auxiliaries` and `primitive_msa_screening` write $c$ for their $b$, with $P_n$ in Å⁻² and $\Gamma$ in Å⁻¹. The series evaluation admits $0\le b\le30$.

$$
\begin{aligned}
\ell_B&=\frac{10^{10}e^2}{4\pi\varepsilon_0\varepsilon_{r,\rm bulk}k_BT}
\quad\text{(Å from SI constants)},\qquad b=\ell_B|z_i z_j|/a,\\
\Delta_{ij}^{\rm IP}&=K^E_{ij}g_{ij}^{\rm hs}y_{ij}^{\rm el},\\
K^E_{ij}&=4\pi\int_a^\infty r^2
\left[e^{ba/r}+e^{-ba/r}-2-(ba/r)^2\right]\,dr
=8\pi a^3\sum_{m=2}^{\infty}\frac{b^{2m}}{(2m)!\,(2m-3)},\\
\kappa&=10^{-10}\kappa_{\rm SI},\qquad
c=\frac{\pi}{2(1-\tfrac{\pi}{6}\sum_{l\ {\rm ion}}\hat\rho_lD_l^3)},\\
D_{ij}&=(D_i+D_j)/2,\qquad q_i=\frac{z_i-cP_n D_i^2}{1+\Gamma D_i},\\
\ln y_{ij}^{\rm el}&=
\begin{cases}
-b\,\kappa a/(1+\kappa a) & \text{DH},\\
-\ell_B(q_i q_j-z_i z_j)/D_{ij} & \text{primitive MSA}.
\end{cases}
\end{aligned}
$$

## `association_volume_correction`

- Section: Contribution intermediates / Association
- Status: Source equation
- Source: [Uyan2015], Eqs.~(8)--(9) and Table 5
- Description: Volume of a combining-rule edge evaluated at the state temperature from its explicit self edges and a declared volume correction c; the Wolbach--Sandler size factor stays in `association_strength`.
- Change note: (1 - c) multiplies the volume once, outside the square root; c = 0 recovers the existing rule.

$$
\frac{\epsilon_{AB}^{ij}}{k_B}=\frac12\left[\frac{\epsilon_{AB}^{ii}(T)}{k_B}+\frac{\epsilon_{AB}^{jj}(T)}{k_B}\right],
\qquad
\kappa_{AB}^{ij}=\sqrt{\kappa_{AB}^{ii}(T)\,\kappa_{AB}^{jj}(T)}\,\bigl[1-c_{ij}(T)\bigr].
$$

## `association_energy_correction`

- Section: Contribution intermediates / Association
- Status: Source equation
- Source: [Held2014], Eq.~(17)
- Description: Dimensionless correction to the arithmetic mean of explicit self association energies over Boltzmann's constant. The correction can be constant or a temperature law.
- Change note: The factor multiplies the resolved energy before computing the edge strength.

$$
\frac{\epsilon_{AB}^{ij}(T)}{k_B}
=\frac12\left[\frac{\epsilon_{AB}^{ii}(T)}{k_B}+\frac{\epsilon_{AB}^{jj}(T)}{k_B}\right]
 [1-c_{\epsilon,ij}(T)].
$$

## `geometric_mean_association_strength`

- Section: Contribution intermediates / Association
- Status: Source equation
- Source: Clapeyron PCSAFT `:elliott_runtime`
- Description: Each self strength uses its own hard-sphere contact and size scale from `association_strength`, at the same mixture state. Both self energies and volumes must be strictly positive. The unlike edge has no size correction.
- Change note: The density-dependent contact factors stay inside the geometric mean.

$$
\Delta_{AB}^{ij}(T,\rho,\mathbf{x})
=\sqrt{\Delta_{AB}^{ii}(T,\rho,\mathbf{x})\,\Delta_{AB}^{jj}(T,\rho,\mathbf{x})}.
$$

## `induced_association_rule`

- Section: Contribution intermediates / Association
- Status: Source equation
- Source: Kleiner and Sadowski (2007), assumptions following Eq.~(8), Zotero 28XJ6NNB
- Description: Component i has a declared site without a self bond, component j supplies its explicit partner self edge and s supplies its explicit self volume. In a binary the partner can supply both.
- Change note: Under `sigma-cubed`, the geometric mean size in `association_strength` incorporates the source size ratio. Under `diameter-cubed`, the ratio multiplies the volume and the strength uses the mean effective hard-sphere diameter.

$$
\frac{\epsilon_{AB}^{ij}(T)}{k_B}=\frac12\frac{\epsilon_{AB}^{jj}(T)}{k_B},
\qquad
\kappa_{AB}^{ij}(T)=\sqrt{\kappa_{AB}^{ss}(T)\,\kappa_{AB}^{jj}(T)}
\begin{cases}
1, & \text{sigma-cubed},\\
\left[\dfrac{\sqrt{\sigma_i(T)\sigma_j(T)}}{\tfrac12(\sigma_i(T)+\sigma_j(T))}\right]^3, & \text{diameter-cubed}.
\end{cases}
$$

## `born_outer_shell_diameter`

- Section: Born solvation relations
- Status: Source equation
- Source: [Figiel2025], Eqs.~(8)--(10), parameterized to include its uncorrected limit
- Description: Ion-specific outer Born shell diameter with one explicit fixed correction coefficient. The set S contains the ions and declared solvents in the subset average.
- Change note: The fitted Born diameter, solvation factor, and model-definition coefficient remain distinct inputs.

$$
f_{\mathrm{mix}}=\frac{\sum_{k\in S}x_kf_k}{\sum_{k\in S}x_k},\qquad
D_i=d_i^{Born}\left(1+c_{\mathrm{shell}}\frac{f_{\mathrm{mix}}-1}{|z_i|}\right).
$$

## `born_radial_charging_work`

- Section: Born solvation relations
- Status: Source equation
- Source: Born charging work; [Figiel2026Correction], corrected Eq.~(7)
- Description: Canonical radial charging sum with an explicit dielectric-saturation coefficient.
- Change note: The admitted fixed coefficients express the uncorrected, shell-only, and shell-plus-dielectric limits through one equation.

$$
W_{Born}=
\sum_{i\in\mathcal{I}}x_i z_i^2
\left[
\frac{1-\epsilon_{r,\mathrm{bulk}}^{-1}}{D_i}
+c_{\mathrm{dielectric}}\left(1-\epsilon_{r,\mathrm{ion}}^{-1}\right)
\left(\frac{1}{d_i^{Born}}-\frac{1}{D_i}\right)
\right].
$$

## `born_residual_helmholtz`

- Section: Born solvation relations
- Status: Source equation
- Source: Born charging work; [Figiel2026Correction], corrected Eq.~(7)
- Description: Dimensionless residual Helmholtz contribution from the legacy radial Born charging equation.
- Change note: Shared by fixed and active-coordinate evaluation paths. On an ion-free support the empty sum is identically zero before permittivity or solvation operations; this restriction does not supply ionic insertion derivatives.

$$
a^{Born}=-\frac{e^2}{4\pi\epsilon_0k_BT}\,W_{Born}.
$$

## `gas_safe_born_charging_work`

- Section: Born solvation relations
- Status: Exact derivation
- Source: Born charging from vacuum, [#598 §1.4](https://github.com/tannerpolley/epcsaft/issues/598#issuecomment-7709129999)
- Description: Direct work per ion in J and reduced molar residual for either local-field work form. Convert positive Born diameters from Å to m. Charge is in C and temperature in K.
- Change note: Use the independently evaluated dimensionless response q ≥ 0 even when bulk permittivity rounds to one. At fixed composition the work vanishes linearly or faster in vacuum.

$$
\begin{aligned}
R_i&=d_{B,i}/2,\qquad T>0,\qquad
G_i^D=-\frac{(z_i e)^2}{8\pi\epsilon_0R_i}\frac{q}{1+q},\\
a^{Born}&=\frac{A^{Born}}{N_{\rm mol}RT}
=\sum_{i\in\mathcal I}x_i\frac{G_i}{k_BT},\qquad
G_i\in\{G_i^D,G_i^{C1}\}.
\end{aligned}
$$

## `born_competing_shell_charging_work`

- Section: Born solvation relations
- Status: Bounded empirical relation
- Source: [02b §5.5.4, Eq. 5.30](https://github.com/tannerpolley/epcsaft-validation/blob/main/research/2026-12-frontier-eos-program/02b-ion-multipoles-solvation-and-ranked-candidates.md)
- Description: Competing solvent occupancy sets the outer radius S in m and the shell dielectric follows the bulk response. Use finite nonnegative loading volumes K in m³ per molecule with number densities in m⁻³, nonnegative dimensionless thicknesses h and positive radii. Work is in J per ion.
- Change note: Either zero expansion or unit dielectric fraction recovers direct charging. The first possible difference in regular Helmholtz energy per volume is cubic in density.

$$
\begin{aligned}
H_i&=\frac{\sum_s h_{is}K^h_{is}n_s}{1+\sum_s K^h_{is}n_s},
& S_i&=R_i(1+H_i),\\
\epsilon_h&=1+\lambda_h q,& 0&\le\lambda_h\le1,\\
G_i^{C1}&=-\frac{(z_ie)^2}{8\pi\epsilon_0R_i}
\frac{q/(1+q)+H_i\lambda_h q/(1+\lambda_h q)}{1+H_i}.
\end{aligned}
$$

## `candidate_phase_criteria`

- Section: Equilibrium
- Status: Source equation
- Source: [Pereira2012] system PP with tolerances of Section 4
- Description: A retained point is a candidate stable phase when its lower value is within the gap tolerance of the upper bound, its reduced gradient agrees with the multipliers on every coordinate away from the lower bound, and it is separated from every other candidate in packing fraction or in composition.
- Change note: Gap 5e-2, relative derivative 0.5, packing and composition distinctness 1e-3, as in the source.

$$
\mathrm{UBD} - L^{m} \le \varepsilon_b,\qquad \frac{|\partial g/\partial \tilde{x}_i^{m} - \alpha_i|}{|\alpha_i|} \le \varepsilon_\alpha\ (\tilde{x}_i^{m} > \tilde{x}^{l}),\qquad |\eta^{m} - \eta^{n}| \ge \varepsilon_\eta\ \text{or}\ \max_i |\tilde{x}_i^{m} - \tilde{x}_i^{n}| \ge \varepsilon_x.
$$

## `chemical_potential_stationarity`

- Section: Equilibrium
- Status: Source equation
- Source: [Ascani2022] Eqs. 9--10; [Pereira2012] Eqs. 5--7; [Gross2001] Eq. (A.33)
- Description: Intensive stationarity in phase composition with balance multipliers λ and per-phase charge multipliers φ_p; the same row for a free and a pinned phase.
- Change note: Written intensively (divided by N_p) so a pinned phase carries the same row; phase equilibrium and reaction affinity follow from it.

$$
\mu_{p,i}-\boldsymbol{\lambda}\cdot\mathbf{B}_i-z_i\varphi_p=0,\quad i\in S_p.
$$

## `close_packing_fraction`

- Section: Density and packing
- Status: Exact derivation
- Source: Geometric close packing of equal spheres
- Description: EOS hard upper packing-domain boundary.
- Change note: Mirrors close_packing_fraction without introducing solver policy.

$$
\eta_{\mathrm{cp}}=\frac{\pi}{3\sqrt{2}}.
$$

## `local_field_dielectric_response`

- Section: Electrolyte dielectric and Debye--Huckel relations
- Status: Exact derivation
- Source: [IAPWS R8-97, Eqs. 2–7](https://iapws.org/public/documents/NPjmT/dielec.pdf), mixture extension and stable positive root [#598 §1.1](https://github.com/tannerpolley/epcsaft/issues/598#issuecomment-7709129999)
- Description: For finite positive T in K and molar density in mol/m³, use nonnegative number densities in m⁻³, molecular polarizabilities in C² m²/J and neutral dipoles in C m. A, B, g, F and the relative response are dimensionless. Require finite A ≥ 0, 0 ≤ B < 1 and positive finite g.
- Change note: Test susceptibility from input loadings before products underflow. Require finite q > 0 on susceptible states and q = 0 at vacuum or on a response-free face. Preserve q through derivatives and charging even for 0 < q < 2⁻⁵³. Switch equivalent expressions with safe inactive operands.

$$
\begin{aligned}
n_j&=N_A\rho_m x_j,\quad B=\sum_j\frac{n_j\alpha_j}{3\epsilon_0},
\quad A=\sum_{s\in\mathcal O}\frac{n_s\mu_s^2g_s F_s}{\epsilon_0 k_BT},\\
U&=1+A+5B,\qquad
\epsilon_b=\frac{U+\sqrt{U^2+8(1-B)(1+2B)}}{4(1-B)}
\ge\frac{1+2B}{1-B},\\
C&=A+9B,\qquad D=\sqrt{(3-C)^2+8(1-B)C},\\
q&=\epsilon_b-1=
\begin{cases}
2C/(3-C+D),& C\le3,\\
(C-3+D)/[4(1-B)],& C>3,
\end{cases}\\
q&=3B+A/3+O(\rho_m^2),\qquad 1\le 1+q<\infty .
\end{aligned}
$$

## `iapws_r8_97_orientation_factor`

- Section: Electrolyte dielectric and Debye--Huckel relations
- Status: Source equation
- Source: [IAPWS R8-97, Eqs. 2–7 and Tables 1–2](https://iapws.org/public/documents/NPjmT/dielec.pdf), historical normalization [#598 §1.2](https://github.com/tannerpolley/epcsaft/issues/598#issuecomment-7709129999)
- Description: Dimensionless pure orientation factor at the selected nonnegative molar density c in mol/m³. Require T > 228 K and finite positive g. Report continuation outside the release range for ordinary water separately.
- Change note: L denotes release constants and E denotes Engine constants, all in SI. Normalize replay inputs once to preserve both response coefficients. Keep the molar density ratio unchanged.

$$
\begin{aligned}
c&=n/N_{A,E},\quad \delta=c/(322/0.018015268),\quad \tau=647.096/T,\\
g^0&=1+\sum_{h=1}^{11}N_h\delta^{i_h}\tau^{j_h}
+N_{12}\delta(T/228-1)^{-1.2},\\
(i_h)_{1:11}&=(1,1,1,2,3,3,4,5,6,7,10),\\
(j_h)_{1:11}&=(0.25,1,2.5,1.5,1.5,2.5,2,2,5,0.5,10),\\
(N_h)_{1:12}&=\big(0.978224486826,-0.957771379375,0.237511794148,\\
&\quad 0.714692244396,-0.298217036956,-0.108863472196,\\
&\quad 0.0949327488264,-0.00980469816509,0.0000165167634970,\\
&\quad 0.0000937359795772,-0.000000000123179218720,0.00196096504426\big),\\
\mu_L&=6.138\,10^{-30},\quad \alpha_L=1.636\,10^{-40},\\
N_{A,L}&=6.0221367\,10^{23},\quad k_L=1.380658\,10^{-23},
\quad\epsilon_{0,L}=[4\pi\,10^{-7}(299792458)^2]^{-1},\\
N_{A,E}&=6.02214076\,10^{23},\quad k_E=1.380649\,10^{-23},
\quad\epsilon_{0,E}=8.8541878128\,10^{-12},\\
r&=\frac{N_{A,L}}{N_{A,E}}\frac{\epsilon_{0,E}}{\epsilon_{0,L}},
\qquad \alpha_E=r\alpha_L,\qquad \mu_E=\mu_L\sqrt{r k_E/k_L}.
\end{aligned}
$$

## `reduced_density_orientation_factor`

- Section: Electrolyte dielectric and Debye--Huckel relations
- Status: Bounded empirical relation
- Source: [#598 §1.2, generic solvent law](https://github.com/tannerpolley/epcsaft/issues/598#issuecomment-7709129999)
- Description: Positive finite pure orientation factor at nonnegative argument density n in m⁻³. Require positive reducing volume in m³ per molecule, positive T and reference temperature in K and finite dimensionless coefficients.
- Change note: Explicit zero coefficients are valid. No inversion by a dipole moment is required.

$$
u_s^0=nv_s^*,\qquad
\ln g_s^0(T,n)=b_su_s^0+d_s(u_s^0)^2+e_su_s^0(T_*/T-1).
$$

## `common_reduced_density_mixing`

- Section: Electrolyte dielectric and Debye--Huckel relations
- Status: Bounded empirical relation
- Source: [02 §4.7, D1m](https://github.com/tannerpolley/epcsaft-validation/blob/main/research/2026-12-frontier-eos-program/02-dielectric-born-multipoles-solvation.md)
- Description: Dimensionless reduction over declared neutral solvents with positive molecular volumes in m³ and actual number densities in m⁻³. Sum each supported pair once. Require finite dimensionless coefficients and positive finite resulting factors.
- Change note: Only the pure-law argument changes density. Reversing the pair negates the odd coefficient and preserves the even coefficient. The pair correction vanishes at pure endpoints.

$$
\begin{aligned}
u_s&=n_sv_s^*,\quad u=\sum_{s\in\mathcal S}u_s,\quad n_s^*=1/v_s^*,\\
\Psi_{wa}&=\frac{16u_wu_a}{(1+u)^2},\qquad d_{wa}=\frac{u_a-u_w}{1+u},\\
g_s&=g_s^0(T,un_s^*)\exp\left[\sum_{(w,a)\in\mathcal P}
\Psi_{wa}(b_{0,wa}+b_{1,wa}d_{wa})\right],\\
b_{0,aw}&=b_{0,wa},\quad b_{1,aw}=-b_{1,wa}.
\end{aligned}
$$

## `local_field_ion_suppression`

- Section: Electrolyte dielectric and Debye--Huckel relations
- Status: Bounded empirical relation
- Source: [02b Eq. 5.29](https://github.com/tannerpolley/epcsaft-validation/blob/main/research/2026-12-frontier-eos-program/02b-ion-multipoles-solvation-and-ranked-candidates.md), [#598 §1.3](https://github.com/tannerpolley/epcsaft/issues/598#issuecomment-7709129999)
- Description: D2 attenuates only neutral orientational response. Use nonnegative finite volumes in m³ per ion and number densities in m⁻³. The dimensionless loading must be finite and nonnegative.
- Change note: Bound-solvent fraction is zero. Only neutral salt combinations are identifiable. An empty ion sum recovers D1.

$$
Q_s=\sum_{i\in\mathcal I}b^D_{si}n_i,\qquad
F_s=\begin{cases}1,&\mathrm{D1,\ D1m},\\(1+Q_s)^{-1},&\mathrm{D2}.\end{cases}
$$

## `component_mixed_bulk_permittivity`

- Section: Electrolyte dielectric and Debye--Huckel relations
- Status: Source equation
- Source: [AscaniHeld2021], Eq.~(13); all-ion limit [Bulow2019], Eq.~(7), and [Bulow2021], §2.3 and Table 5
- Description: Ascani combined solvent-mass and ion-mole bulk relative permittivity; with no neutral solvent, the solvent sum is empty and the rule is linear in ion mole fractions.
- Change note: Ion mixture permittivities remain distinct from Figiel radial-region permittivity.

$$
\epsilon_{r,\mathrm{bulk}}=
\epsilon_{r,\mathrm{sf}}\sum_{s\in\mathcal{S}}x_s
+\sum_{i\in\mathcal{I}}x_i\epsilon_{r,i}.
$$

## `solvent_mole_weighted_bulk_permittivity`

- Section: Electrolyte dielectric and Debye--Huckel relations
- Status: Implementation convention
- Source: [Bulow2021a], Theory, Eq. (19)
- Description: Sum over an explicitly declared nonempty set $S$ of neutral solvents, using total-mixture mole fractions. Normalization is an explicit fixed declaration.
- Change note: Component laws use component_permittivity_temperature_polynomial; the same expression supplies temperature/composition derivatives to DH and Born. No density or explicit ion term. The normalized form requires a positive solvent total at every evaluated point; no value is assigned at zero solvent total.

$$
N=\sum_{s\in S}x_s\epsilon_{r,s}(T),\qquad D=\sum_{s\in S}x_s,
\qquad \epsilon_{r,\mathrm{bulk}}=
\begin{cases}N&\text{unnormalized (Bülow Eq. 19)},\\
N/D&\text{solvent-normalized},\ D>0.\end{cases}
$$

## `solvent_volume_weighted_bulk_permittivity`

- Section: Electrolyte dielectric and Debye--Huckel relations
- Status: Source equation
- Source: Novak, Kontogeorgis, Castier, and Economou (2023), DOI 10.1021/acs.iecr.3c00717, Eq. (1)
- Description: Relative permittivity weighted by the additive volumes of the declared neutral solvents.
- Change note: Each $v_j$ is the pure-liquid molar volume at a common declared reference temperature and pressure. Volumes remain fixed during state evaluation. The denominator must be positive. The paper treats salt effects separately in Eq. (2).

$$
\phi_j=\frac{x_j v_j}{\sum_{k\in S}x_k v_k},\qquad
\epsilon_{r,\mathrm{bulk}}=\sum_{j\in S}\phi_j e_j(T).
$$

## `full_species_mole_weighted_bulk_permittivity`

- Section: Electrolyte dielectric and Debye--Huckel relations
- Status: Source equation
- Source: Bülow, Ascani, and Held (2021), DOI 10.1016/j.fluid.2021.112989, §2.3 and Table 5; Clapeyron.jl v0.6.30 LinMixRSP
- Description: Linear permittivity sum across all species on the total mole-fraction basis.
- Change note: Every ion has an explicit component value. Bülow et al. used an effective value of 8 for the salts in their study. Transferring an ionic value to other solvent or salt systems requires evidence.

$$
\epsilon_{r,\mathrm{bulk}}=\sum_i x_i e_i(T).
$$

## `component_permittivity_reciprocal_temperature`

- Section: Electrolyte dielectric and Debye--Huckel relations
- Status: Bounded empirical relation
- Source: Zuo and Fürst (1997), DOI 10.1016/S0378-3812(97)00145-3, as reproduced by Novak et al. (2023), DOI 10.1021/acs.iecr.3c00717, Table 3, and Zhou et al., DOI 10.1016/j.fluid.2026.114878, Eq. (6) and fit interval
- Description: A declared reciprocal-temperature term augments a component's existing temperature polynomial.
- Change note: For Zuo and Fürst's liquid-water fit, $T_0=0$ K and the coefficients are $c_0=-19.2905$, $b=29814.5$ K, $c_1=-0.019678$ K⁻¹, $c_2=1.3189\times10^{-4}$ K⁻² and $c_3=-3.1144\times10^{-7}$ K⁻³. The fit interval is 288.15–403.15 K. A mixture requires a separate bulk rule. The reciprocal coefficient has unit K and uses absolute temperature irrespective of the polynomial reference.

$$
e_j(T)=c_{0j}+\sum_{p\ge1}c_{pj}(T-T_{0j})^p+\frac{b_j}{T},
\qquad \frac{\partial e_j}{\partial b_j}=\frac{1}{T}.
$$

## `component_permittivity_temperature_polynomial`

- Section: Electrolyte dielectric and Debye--Huckel relations
- Status: Implementation convention
- Source: Typed constitutive correlation
- Description: Reference-temperature polynomial for one component's relative static permittivity.
- Change note: Each declared term $q$ has fixed integer power $p_q\ge0$ and coefficient $c_q$ in $\mathrm{K}^{-p_q}$. A power-zero term is distinct from the fixed constant $a_s$. The term list $Q_s$ and reference temperature remain fixed.

$$
\epsilon_{r,s}(T)=a_s+\sum_{q\in Q_s}c_q(T-T_{\mathrm{ref},s})^{p_q},
\qquad \frac{\partial\epsilon_{r,s}}{\partial c_q}=(T-T_{\mathrm{ref},s})^{p_q}.
$$

## `neutral_virial_coefficients`

- Section: Thermodynamic properties
- Status: Exact derivation
- Source: [Gross2001], Eq.~(A.22), expanded at fixed temperature and composition; [Chapman1990], Eqs.~(15), (21) for association
- Description: Neutral homogeneous-fluid expansion in molar density rho_m (mol/m³). B, C and D have units m³/mol, m⁶/mol² and m⁹/mol³. SecondVirial and ThirdVirial observe B and C at fixed T and mole fractions. Charged declarations are excluded because screening is nonanalytic at vacuum.
- Change note: Ordinary Taylor coefficients include the factorial. Differentiate at fixed temperature, composition and record topology per native parameter unit where the two-sided derivative exists.

$$
\begin{aligned}
 Z &= 1+B\rho_m+C\rho_m^2+D\rho_m^3+O(\rho_m^4),\\
 a^r &= B\rho_m+\tfrac12 C\rho_m^2+\tfrac13 D\rho_m^3+O(\rho_m^4),\\
 (B,C,D) &= \left([\rho_m]a^r,2[\rho_m^2]a^r,3[\rho_m^3]a^r\right),\\
 (B_\theta,C_\theta) &= \left([\rho_m]\partial_\theta a^r,2[\rho_m^2]\partial_\theta a^r\right)_{T,x}.
\end{aligned}
$$

## `characteristic_levels`

- Section: Thermodynamic properties
- Status: Exact derivation
- Source: [Gross2001], Eq.~(A.22) and the Brown characteristic curve definitions [doi:10.1007/s10765-020-02721-9](https://doi.org/10.1007/s10765-020-02721-9)
- Description: Zeno, Boyle, Amagat and Charles levels at fixed neutral mole fractions. Write $a=A^r/(NRT)$, $q=(t,r)=(T/T_*,\rho/\rho_*)$ with positive temperature and molar density scales in K and mol/m³. $F$, its gradient in $q$ and the mechanical slope $M$ are dimensionless.
- Change note: Divide the pressure rows by $\rho RT r$ analytically. At vacuum use the continuous extension from `neutral_virial_coefficients`. Charles implies zero Joule–Thomson coefficient only where the thermal response is regular.

$$
\begin{aligned}
 F&=\frac{1}{\rho RT r}
 \begin{pmatrix}P-\rho RT\\ \rho P_\rho-P\\ TP_T-P\\ TP_T-\rho P_\rho\end{pmatrix}
 =\rho_*\begin{pmatrix} a_\rho\\ a_\rho+\rho a_{\rho\rho}\\ T a_{\rho T}\\
 T a_{\rho T}-a_\rho-\rho a_{\rho\rho}\end{pmatrix},\\
 M&=P_\rho/(RT)=1+2\rho a_\rho+\rho^2 a_{\rho\rho},\\
 F(T,0)&=\rho_* (B,B,TB_T,TB_T-B)^{\mathsf T},\\
 D_q F(T,0)&=\rho_*\begin{pmatrix}
 B_T&C\\ B_T&2C\\ B_T+TB_{TT}&TC_T\\ TB_{TT}&TC_T-2C
 \end{pmatrix}\operatorname{diag}(T_*,\rho_*).
\end{aligned}
$$

## `compressibility_factor`

- Section: Thermodynamic properties
- Status: Source equation
- Source: [Gross2001], Eq.~(A.22)
- Description: Compressibility factor from the residual Helmholtz density derivative.
- Change note: Uses molar density as the independent density coordinate.

$$
Z=1+\rho_m a_\rho,
\qquad
a_\rho=\left(\frac{\partial a^r}{\partial\rho_m}\right)_{T,\boldsymbol{x}}.
$$

## `cp_ideal_constant`

- Section: Reference thermochemistry / Ideal-gas heat-capacity kinds
- Status: Implementation convention
- Source: Declared simplification; no literature form
- Description: A constant ideal-gas heat capacity for a species with no better data, declared as such; its integrals are linear and logarithmic.
- Change note: New declared kind; the only kind without a literature source, and the packet must say so.

$$
C^{\circ}_p=c,\qquad h^{\circ}(T)=h^{\circ}_{\mathrm{ref}}+c\,(T-T_{\mathrm{ref}}),\qquad s^{\circ}(T,P^{\circ})=s^{\circ}_{\mathrm{ref}}+c\ln\frac{T}{T_{\mathrm{ref}}}
$$

## `cp_ideal_dippr_107`

- Section: Reference thermochemistry / Ideal-gas heat-capacity kinds
- Status: Bounded empirical relation
- Source: Aly and Lee 1981, Fluid Phase Equilibria 6, 169 (DIPPR equation 107)
- Description: Ideal-gas heat capacity of one species, hyperbolic form, with its closed-form enthalpy and entropy integral differences; valid on the declared temperature domain only.
- Change note: The admitted real extension uses $c=|C|/T$ and $e=|E|/T$ in the even terms. Anchored differences use stable equivalents; $C=0$ gives $B\Delta T$ and $B\ln(T/T_{\mathrm{ref}})$, while $E=0$ gives no $D$ contribution.

$$
\begin{aligned} c&=|C|/T,\qquad e=|E|/T,\\ C^{\circ}_p&=A+B\left[\frac{c}{\sinh c}\right]^2+D\left[\frac{e}{\cosh e}\right]^2,\\ \Delta h&=A\Delta T+B|C|\left[\coth c\right]_{T_{\mathrm{ref}}}^{T}-D|E|\left[\tanh e\right]_{T_{\mathrm{ref}}}^{T},\\ \Delta s&=A\ln\frac{T}{T_{\mathrm{ref}}}+B\left[c\coth c-\ln\sinh c\right]_{T_{\mathrm{ref}}}^{T}-D\left[e\tanh e-\ln\cosh e\right]_{T_{\mathrm{ref}}}^{T},\end{aligned}\qquad \Delta T=T-T_{\mathrm{ref}},
$$

## `cp_ideal_planck_einstein`

- Section: Reference thermochemistry / Ideal-gas heat-capacity kinds
- Status: Bounded empirical relation
- Source: Neumann et al. (2022), Int. J. Thermophys. 43, 10, Eqs. (3)–(6) and Table 8, https://doi.org/10.1007/s10765-021-02933-7
- Description: Planck–Einstein ideal-gas oscillator sum. The source scale $R_s>0$ has units J/(mol K), $n_0,m_l$ are dimensionless and each $\Theta_l>0$ is in K.
- Change note: Use at least one oscillator and an explicit anchor in the selected interval. Only the pressure transfer uses the Engine gas constant $R$.

$$
\begin{aligned}
u_l&=\Theta_l/T,\qquad q_l=\exp(-u_l),\qquad b_l=1-q_l,\\
C_p^\circ&=R_s\left(n_0+\sum_l m_l u_l^2 q_l/b_l^2\right),\\
H(T)&=R_s\left(n_0T+\sum_l m_l\Theta_l q_l/b_l\right),\\
S(T)&=R_s\left(n_0\ln(T/T_r)+\sum_l m_l(u_lq_l/b_l-\ln b_l)\right),\\
h^\circ(T)&=h_r+H(T)-H(T_r),\qquad
s^\circ(T,p_0)=s_r+S(T)-S(T_r)-R\ln(p_0/p_s).
\end{aligned}
$$

## `cp_ideal_wilhoit_rmg`

- Section: Reference thermochemistry / Ideal-gas heat-capacity kinds
- Status: Bounded empirical relation
- Source: RMG-Py 3.2.0, wilhoit.pyx, get_heat_capacity, get_enthalpy and get_entropy, https://github.com/ReactionMechanismGenerator/RMG-Py/blob/3.2.0/rmgpy/thermo/wilhoit.pyx#L140-L184
- Description: Wilhoit ideal-gas scaled-temperature polynomial with limits $C_0,C_\infty$ in J/(mol K), $B>0$ in K and four dimensionless shape coefficients.
- Change note: Integrate in $y$ using $dT=B\,dy/(1-y)^2$. Reference values are explicit molar enthalpy and entropy at $T_r,p_s$. RMG primitive offsets cancel in the differences. The eight-parameter NIST TDE convention is incompatible.

$$
\begin{aligned}
y&=T/(T+B),\qquad D=C_\infty-C_0,\\
C_p^\circ&=C_0+Dy^2\left[1+(y-1)\sum_{k=0}^3a_k y^k\right]=C_0+\sum_{j=2}^6b_j y^j,\\
(b_2,b_3,b_4,b_5,b_6)&=D(1-a_0,a_0-a_1,a_1-a_2,a_2-a_3,a_3),\\
L_j&=-\ln(1-y)-\sum_{k=1}^{j-1}y^k/k,\qquad F_j=y^j/(1-y)-jL_j,\\
H(T)&=C_0T+B\sum_{j=2}^6b_jF_j,\qquad S(T)=C_0\ln(T/T_r)+\sum_{j=2}^6b_jL_j,\\
h^\circ(T)&=h_r+H(T)-H(T_r),\qquad
s^\circ(T,p_0)=s_r+S(T)-S(T_r)-R\ln(p_0/p_s).
\end{aligned}
$$

## `cp_ideal_nasa7`

- Section: Reference thermochemistry / Ideal-gas heat-capacity kinds
- Status: Bounded empirical relation
- Source: NASA RP-1311 Part I (1994), section 4.2, Eqs. (4.6)-(4.8), https://ntrs.nasa.gov/citations/19950013764
- Description: Ideal-gas seven-coefficient NASA7 (original NASA/Chemkin) standard-state thermochemistry on each source-declared temperature interval; coefficients a0-a4 give heat capacity and a5-a6 are enthalpy and entropy integration constants.
- Change note: Uses dimensionless tau=T/(1 K) while preserving the source coefficients' Kelvin convention; P_src is an explicit source standard pressure and P is the caller-declared standard pressure. Do not infer 298.15 K, 1 atm or interval continuity.

$$
\begin{aligned}
\tau&=T/T_{\mathrm u},\qquad T_{\mathrm u}=1\,\mathrm K,\qquad T>0,\qquad T\in I_r,\qquad P^{\circ}>0,\qquad P^{\circ}_{\mathrm{src},r}>0,\\
\frac{C^{\circ}_{p,r}(T)}{R}&=a_{0r}+a_{1r}\tau+a_{2r}\tau^2+a_{3r}\tau^3+a_{4r}\tau^4,\\
\frac{h^{\circ}_r(T)}{RT}&=a_{0r}+\frac{a_{1r}}{2}\tau+\frac{a_{2r}}{3}\tau^2+\frac{a_{3r}}{4}\tau^3+\frac{a_{4r}}{5}\tau^4+\frac{a_{5r}}{\tau},\\
\frac{s^{\circ}_r(T,P^{\circ})}{R}&=a_{0r}\ln\tau+a_{1r}\tau+\frac{a_{2r}}{2}\tau^2+\frac{a_{3r}}{3}\tau^3+\frac{a_{4r}}{4}\tau^4+a_{6r}-\ln\frac{P^{\circ}}{P^{\circ}_{\mathrm{src},r}},\\
\frac{\mathrm d h^{\circ}_r}{\mathrm dT}&=C^{\circ}_{p,r},\qquad T\left(\frac{\partial s^{\circ}_r}{\partial T}\right)_{P^{\circ},P^{\circ}_{\mathrm{src},r}}=C^{\circ}_{p,r}.
\end{aligned}
$$

## `cp_ideal_nasa9`

- Section: Reference thermochemistry / Ideal-gas heat-capacity kinds
- Status: Bounded empirical relation
- Source: NASA RP-1311 Part I (1994), section 4.2, Eqs. (4.9)-(4.11); McBride, Zehe and Gordon, NASA/TP-2002-211556 (2002), Empirical Equations for Fitting Thermodynamic Functions, Eqs. (1)-(3), https://ntrs.nasa.gov/citations/19950013764 and https://ntrs.nasa.gov/citations/20020085330
- Description: Ideal-gas nine-coefficient NASA9 (new NASA/Glenn) standard-state thermochemistry on each source-declared temperature interval; coefficients a0-a6 give heat capacity and a7-a8 are enthalpy and entropy integration constants.
- Change note: Uses dimensionless tau=T/(1 K) while preserving the source coefficients' Kelvin convention; P_src is an explicit source standard pressure and P is the caller-declared standard pressure. Evaluate only on declared intervals, preserve source boundary behavior and do not infer 298.15 K or 1 atm.

$$
\begin{aligned}
\tau&=T/T_{\mathrm u},\qquad T_{\mathrm u}=1\,\mathrm K,\qquad T>0,\qquad T\in I_r,\qquad P^{\circ}>0,\qquad P^{\circ}_{\mathrm{src},r}>0,\\
\frac{C^{\circ}_{p,r}(T)}{R}&=a_{0r}\tau^{-2}+a_{1r}\tau^{-1}+a_{2r}+a_{3r}\tau+a_{4r}\tau^2+a_{5r}\tau^3+a_{6r}\tau^4,\\
\frac{h^{\circ}_r(T)}{RT}&=-a_{0r}\tau^{-2}+a_{1r}\frac{\ln\tau}{\tau}+a_{2r}+\frac{a_{3r}}{2}\tau+\frac{a_{4r}}{3}\tau^2+\frac{a_{5r}}{4}\tau^3+\frac{a_{6r}}{5}\tau^4+\frac{a_{7r}}{\tau},\\
\frac{s^{\circ}_r(T,P^{\circ})}{R}&=-\frac{a_{0r}}{2}\tau^{-2}-a_{1r}\tau^{-1}+a_{2r}\ln\tau+a_{3r}\tau+\frac{a_{4r}}{2}\tau^2+\frac{a_{5r}}{3}\tau^3+\frac{a_{6r}}{4}\tau^4+a_{8r}-\ln\frac{P^{\circ}}{P^{\circ}_{\mathrm{src},r}},\\
\frac{\mathrm d h^{\circ}_r}{\mathrm dT}&=C^{\circ}_{p,r},\qquad T\left(\frac{\partial s^{\circ}_r}{\partial T}\right)_{P^{\circ},P^{\circ}_{\mathrm{src},r}}=C^{\circ}_{p,r}.
\end{aligned}
$$

## `cp_ideal_polynomial`

- Section: Reference thermochemistry / Ideal-gas heat-capacity kinds
- Status: Bounded empirical relation
- Source: Poling, Prausnitz and O'Connell 2001, The Properties of Gases and Liquids, 5th ed., Appendix A polynomial form
- Description: Ideal-gas heat capacity as a power series in centered temperature about an explicit reference temperature, with closed-form integrals; valid on the declared temperature domain only.
- Change note: The accepted basis is $(T-T_{\mathrm{ref}})^k$, including the constant form; $T_{\mathrm{ref}}$ anchors both integrals.

$$
C^{\circ}_p=\sum_{k=0}^{n}a_k(T-T_{\mathrm{ref}})^{k},\qquad h^{\circ}(T)=h^{\circ}_{\mathrm{ref}}+\sum_{k=0}^{n}\frac{a_k}{k+1}(T-T_{\mathrm{ref}})^{k+1},\qquad s^{\circ}(T)=s^{\circ}_{\mathrm{ref}}+\sum_{k=0}^{n}a_kT_{\mathrm{ref}}^{k}\int_{0}^{(T-T_{\mathrm{ref}})/T_{\mathrm{ref}}}\frac{z^k}{1+z}\,\mathrm dz
$$

## `cp_ideal_shomate`

- Section: Reference thermochemistry / Ideal-gas heat-capacity kinds
- Status: Bounded empirical relation
- Source: NIST Chemistry WebBook SRD 69, Gas Phase Heat Capacity (Shomate Equation), https://webbook.nist.gov/cgi/cbook.cgi?ID=C7732185&Mask=203, equations and unit definitions
- Description: Use NIST tabulated numerical coefficients and their prescribed units: A-E and G in the heat-capacity/entropy convention, F and H_coef in the kJ/mol enthalpy convention. The enthalpy polynomial returns an increment; formation enthalpy/reference must be supplied separately. Valid only on each declared temperature interval.
- Change note: The explicit 1000 factor converts the NIST kJ/mol enthalpy expression to Engine J/mol. H_coef names the NIST coefficient, not the observable; each source interval retains its fitted increment and supplied formation enthalpy.

$$
\begin{aligned}t&=T/(1000\,\mathrm K),\\ C_p^\circ/[\mathrm{J\,mol^{-1}K^{-1}}]&=A+Bt+Ct^2+Dt^3+E/t^2,\\ [h^\circ(T)-h^\circ(298.15\,\mathrm K)]/[\mathrm{J\,mol^{-1}}]&=10^3[At+Bt^2/2+Ct^3/3+Dt^4/4-E/t+F-H_{\mathrm{coef}}],\\ s^\circ/[\mathrm{J\,mol^{-1}K^{-1}}]&=A\ln t+Bt+Ct^2/2+Dt^3/3-E/(2t^2)+G.\end{aligned}
$$

## `cross_association_energy_correction`

- Section: Native phase coordinates
- Status: Implementation convention
- Source: EOS typed cross-association correction applied to the declared arithmetic energy combining rule
- Description: Correct every matching role-aware cross-association energy while preserving association volume.
- Change note: One unordered component-and-role coordinate owns every multiplicity-equivalent matching edge.

$$
\frac{\epsilon_{AB,r}^{ij}}{k_B}
=\left(1-k_{\mathrm{HB},ij,r}\right)
\frac{\epsilon_{AB,r,0}^{ij}}{k_B},
\qquad
\frac{\partial\left(\epsilon_{AB,r}^{ij}/k_B\right)}
{\partial k_{\mathrm{HB},ij,r}}
=-\frac{\epsilon_{AB,r,0}^{ij}}{k_B}.
$$

## `cross_dispersion_energy`

- Section: Parameter setup
- Status: Source equation
- Source: [Gross2001], Eq.~(A.15)
- Description: Unlike-pair dispersion energy for an applicable pair. Grouped neutral rows use the second relation with symmetric molecular scaling (Rehner et al. 2023, Eq. 26) and zero intramolecular k.
- Change note: Keeps k_ij semantically distinct from l_ij and association data. A pair with a declared reference temperature $T_{\mathrm{ref},ij}>0$ takes the record's linear-in-$1/T$ law; its slope $b_{ij}$ (K) is an active-parameter family like $k_{ij}$. The applicable pairs are the first case of `same_sign_ionic_dispersion`, with C the declared charged molecules.

$$
\frac{\epsilon_{ij}}{k_B}
=\sqrt{\frac{\epsilon_i}{k_B}\frac{\epsilon_j}{k_B}}\,\bigl(1-k_{ij}(T)\bigr),
\qquad k_{ij}(T)=k_{ij}+b_{ij}\Bigl(\frac{1}{T}-\frac{1}{T_{\mathrm{ref},ij}}\Bigr),
\qquad z_iz_j\le0,\ \text{all-ion-pair dispersion, or } i,j\in C.
\qquad
\epsilon_{\alpha\beta}=\sqrt{\epsilon_\alpha\epsilon_\beta}
(1-k_{\alpha\beta})\sqrt{\phi_{c(\alpha)}\phi_{c(\beta)}}.
$$

## `cross_segment_diameter`

- Section: Parameter setup
- Status: Source equation
- Source: [Gross2001], Eq.~(A.14), with source-resulted l_ij extension
- Description: Unlike-pair segment diameter including the distinct l_ij family.
- Change note: Use row indices for grouped chains. Each unlike-component pair requires explicit k and l, with l less than one. Both corrections vanish within one component.

$$
\sigma_{ij}=\frac{\sigma_i+\sigma_j}{2}(1-l_{ij}).
$$

## `debye_finite_size_chi`

- Section: Electrolyte dielectric and Debye--Huckel relations
- Status: Source equation
- Source: [Bulow2019], finite-size function in Eq.~(2)
- Description: Exact finite-size DH function and its Taylor series at zero, truncated at degree 24 in the implementation. The polynomial is not the exact function away from the limit.
- Change note: The current reduced diameter y may select a cancellation-safe implementation, but is an algorithm choice, not a thermodynamic variable. With the switch at y = 0.2, chi and its first and second Taylor derivatives match 50-digit references to 3e-14, 7e-13 and 1.1e-11 relative on both branches (2026-09-23).

$$
\chi(y)=\frac{3[\ln(1+y)-y+y^2/2]}{y^3}\quad(y>0),\qquad \chi(0)=1,\qquad y=\kappa d_i^{DH},\qquad \chi(y)=\sum_{k=0}^{24}\frac{3(-y)^k}{k+3}+O(y^{25})\quad(y\to0).
$$

## `debye_huckel_helmholtz`

- Section: Electrolyte dielectric and Debye--Huckel relations
- Status: Source equation
- Source: [Bulow2019], Eq.~(2)
- Description: Finite-size Debye--Huckel residual Helmholtz contribution.
- Change note: d_i^DH is the separately declared finite-size diameter in metres; equality to packing or Born diameters requires source justification. The ion-free support restriction is identically zero before screening operations; the dilute three-halves power does not admit a finite ionic insertion Hessian.

$$
a^{DH}=-\frac{\kappa e^2}{12\pi\epsilon_0\epsilon_{r,\mathrm{bulk}}k_BT}\sum_{i\in\mathcal I}x_i z_i^2\chi(\kappa d_i^{DH}).
$$

## `primitive_msa_auxiliaries`

- Section: Electrolyte screening
- Status: Source equation
- Source: [Blum and Høye 1977](https://doi.org/10.1021/j100528a019), Eqs. (2.13)–(2.18)
- Description: Unequal-diameter auxiliary quantities of the unrestricted primitive model for an electroneutral mixture of additive charged hard spheres.
- Change note: The sums include only ions, with particle number densities $n_i=N_A\rho x_i$. Use consistent length units for $n_i$, the contact diameter $D_i$ and $\Gamma$. For `msa` and `msa-born`, $D_i$ is the positive constant `msa_diameter` (declared in Å for every ion) or $\sigma_i(T)$ if no ion declares it. The model requires $\Delta>0$.

$$
h_i=1+\Gamma D_i,\quad
\Delta=1-\frac{\pi}{6}\sum_i n_iD_i^3,\quad
b=\frac{\pi}{2\Delta},\quad
\Omega=1+b\sum_i\frac{n_iD_i^3}{h_i},\quad
P_n=\frac{1}{\Omega}\sum_i\frac{n_i z_i D_i}{h_i}.
$$

## `primitive_msa_screening`

- Section: Electrolyte screening
- Status: Source equation
- Source: [Blum and Høye 1977](https://doi.org/10.1021/j100528a019), Eqs. (2.19), (2.22)
- Description: Positive MSA screening parameter for the declared bulk permittivity.
- Change note: $R=\Gamma-\sqrt{\pi\ell_BQ(\Gamma)}$ increases with $R_\Gamma\ge1$. The certified upper endpoint uses $Q(0)$. The equal-diameter neutral case gives $P_n=0$ and $\Gamma=\kappa/(1+\sqrt{1+2\kappa D})$.

$$
\ell_B=\frac{e^2}{4\pi\epsilon_0\epsilon_{r,\mathrm{bulk}}k_BT},\qquad
Q(\Gamma)=\sum_i n_i\left(\frac{z_i-bP_nD_i^2}{h_i}\right)^2,\qquad
4\Gamma^2=4\pi\ell_B Q(\Gamma).
$$

## `primitive_msa_helmholtz`

- Section: Electrolyte screening
- Status: Source equation
- Source: [Blum and Høye 1977](https://doi.org/10.1021/j100528a019), Eqs. (3.1), (3.4)
- Description: Energy-route electrostatic excess Helmholtz contribution, excluding the hard-sphere reference and Born charging.
- Change note: The first term is $\beta U_{\rm el}/V$ at fixed primitive-model inputs. Positive-strength derivatives use implicit differentiation of the screening equation. The ion-free support has zero screening energy and zero first insertion. Along fixed-ratio dilute paths the leading energy density is $-\kappa^3/(12\pi)$ in units of $k_BT$ and the second insertion is singular.

$$
\frac{\beta A_{\rm MSA}}{V}
=-\ell_B\left[\Gamma\sum_i\frac{n_i z_i^2}{h_i}+b\Omega P_n^2\right]
+\frac{\Gamma^3}{3\pi},\qquad
a^{\rm MSA}=\frac{\beta A_{\rm MSA}/V}{N_A\rho}.
$$

## `symmetric_bimsa_bond_density`

- Section: Electrolyte screening
- Status: Exact derivation
- Source: [D7](https://github.com/tannerpolley/epcsaft/issues/602#issuecomment-7713784402), stationary bond population and `ion_pair_association_strength`.
- Description: Two ion densities $s=(p,m)$ and one bond density $q$ in Å⁻³. Use $c=(p+m)/2$, $u=\Gamma D$, $\lambda=\ell_B z^2$, $b=\lambda/a$ and $b_D=\lambda/D$. The two lengths $a,D$ are in Å.
- Change note: $g$ is `association_contact`. With one absent ion use the insertion fraction $X_i=1/(1+\Delta r_j)$ even when $s_i=0$.

$$
\begin{aligned}
\Delta &= K^E(a,b)g\exp\{b_D[(1+u)^{-2}-1]\},\qquad r_i=s_i-q,\\
q&=\Delta r_+r_-=
\frac{2\Delta pm}{1+2c\Delta+\sqrt{1+4c\Delta+(p-m)^2\Delta^2}},\qquad
X_i=\frac{1}{1+\Delta r_j}\quad(j\ne i).
\end{aligned}
$$

## `symmetric_bimsa_helmholtz`

- Section: Electrolyte screening
- Status: Implementation convention
- Source: [D7](https://github.com/tannerpolley/epcsaft/issues/602#issuecomment-7713784402), extensive potential and off-neutral continuation.
- Description: Joint screening and edge energy density $F=\beta A/V$ in Å⁻³. $F_{\rm MSA}$ is the stationary `primitive_msa_helmholtz` density at the actual ion densities. $\Gamma_0$ is the restricted unpaired stationary field at their mean.
- Change note: Hold all external inputs fixed for field variations. At stationarity the edge terms reduce to $\sum_i s_i\ln X_i+q$. Count these terms once in association. The difference $C$ vanishes along neutrality and retains the primitive transverse derivatives.

$$
\begin{aligned}
B(\Gamma)&=-2c\lambda\Gamma/(1+u)+\Gamma^3/(3\pi),\qquad C=F_{\rm MSA}-B(\Gamma_0),\\
F&=C+B(\Gamma)+\sum_i[r_i\ln(r_i/s_i)-r_i+s_i]
+q[\ln(q/(pm\Delta))-1],\\
F_q&=\ln\frac{q}{r_+r_-\Delta},\qquad
F_\Gamma=\frac{\Gamma^2}{\pi}-2\lambda\frac{c(1+u)-q}{(1+u)^3}.
\end{aligned}
$$

## `symmetric_bimsa_screening`

- Section: Electrolyte screening
- Status: Exact derivation
- Source: [D7](https://github.com/tannerpolley/epcsaft/issues/602#issuecomment-7713784402), joint stationarity.
- Description: Positive screening root for $c>0$, $0<a\le D$, $g\ge1$, $0<b_D\le b\le30$ and positive MSA free volume. $\kappa^2=8\pi\lambda c$, $\bar X=1-q/c$.
- Change note: At neutrality $\bar X=X_+=X_-=2/(1+\sqrt{1+4c\Delta})$. The $u$ in $\bar X+u$ retains the bound dipole. With $q=0$ the upper endpoint solves the equation.

$$
4\Gamma^2(1+u)^3=\kappa^2(\bar X+u),\qquad
R=u-\sqrt{\frac{2\pi\lambda D^2[c(1+u)-q]}{(1+u)^3}}=0,\qquad
0<u\le u_0=\Gamma_0D=\frac{\kappa D}{1+\sqrt{1+2\kappa D}}.
$$

## `debye_screening_parameter`

- Section: Electrolyte dielectric and Debye--Huckel relations
- Status: Source equation
- Source: [Bulow2019], Debye screening definition associated with Eq.~(2)
- Description: SI Debye screening parameter for the resolved bulk dielectric and molecular charge squares, independent of charge placement.
- Change note: Uses molar density and the current EOS physical constants.

$$
\kappa=
\sqrt{\frac{\rho_mN_Ae^2S_z}
{\epsilon_0\epsilon_{r,\mathrm{bulk}}k_BT}}.
$$

## `declared_solvent_source_reference_transfer`

- Section: Native phase coordinates
- Status: Documentation-only
- Source: Unqualified source-activity conversion; reference-pressure consistency must be established in Properties reference thermochemistry (M3)
- Description: Trial-pressure fugacity/activity contraction; this expression is not an accepted conversion of a fixed source standard state. P in the displayed formula means P_trial, not P0.
- Change note: Candidate for checking the reference-state discrepancy; not an adopted conversion. Do not infer that a source reference pressure is only provenance, or substitute trial pressure for fixed P0. The accepted pressure-density conversion has a separate ID.

$$
\begin{aligned}
\Delta_r^{\mathrm{src}\rightarrow\mathrm{EOS}}
&=c_r+s_r+\Delta\nu_r\ln\!\left(\frac{P}{\rho^\circ RT}\right),\\
s_r&=\sum_i b_i^{(r)}\ell_i^{\mathrm{src}},\\
\ell_i^{\mathrm{src}}&=
\begin{cases}
\ln x_i^S, & z_i=0,\ x_i^S>0,\\
\ln(\overline M_S m^\circ), & z_i=0,\ x_i^S=0,\\
\ln(\overline M_S m^\circ), & z_i\ne0.
\end{cases}
\end{aligned}
$$

## `density_correlated_bulk_permittivity`

- Section: Electrolyte dielectric and Debye--Huckel relations
- Status: Bounded empirical relation
- Source: Yang, Kontogeorgis, and de Hemptinne (2024), DOI 10.1016/j.fluid.2024.114103, Eqs. (1a), (2a), and (2b)
- Description: Schreckenberg density-and-temperature bulk relative permittivity.
- Change note: The solvent partial density makes the dilute-density limit explicit.

$$
\epsilon_{r,\mathrm{bulk}}=
1+\rho_m x_{\mathrm{solv}}d_{V,\mathrm{mix}}
\left(\frac{d_{T,\mathrm{mix}}}{T}-1\right).
$$

## `arithmetic_density_correlated_bulk_permittivity`

- Section: Electrolyte dielectric and Debye--Huckel relations
- Status: Implementation convention
- Source: Perdomo, Jackson, Mitsos, Galindo, and Adjiman (2025), DOI 10.1016/j.compchemeng.2024.108977, Eqs. (75)–(77) for the coefficient and its mixing rule
- Description: Arithmetic mixing of each neutral solvent's temperature-dependent dielectric density coefficient.
- Change note: Summing the pair means $(d_i+d_j)/2$ with weights $y_i y_j$ gives $\sum_j y_jd_j$, where $y_j=x_j/s$ and $s=\sum_{j\in S}x_j$. The Engine uses $\rho_{\mathrm{solv}}=\rho_m s$, solvent moles per volume of the salted solution. This density basis is the Engine convention shared with the separate-averaging rule. Perdomo et al. supply the coefficient and the solvent mole-fraction average.

$$
d_j(T)=d_{Vj}\left(\frac{d_{Tj}}{T}-1\right),\qquad
\epsilon_{r,\mathrm{bulk}}=1+\rho_m\sum_{j\in S}x_j d_j(T).
$$

## `density_correlation_mixed_parameters`

- Section: Electrolyte dielectric and Debye--Huckel relations
- Status: Bounded empirical relation
- Source: Yang, Kontogeorgis, and de Hemptinne (2024), DOI 10.1016/j.fluid.2024.114103, Eqs. (2a)--(2b)
- Description: Solvent-fraction-normalized Schreckenberg mixture parameters.
- Change note: Only neutral-solvent components enter these mixtures.

$$
x_{\mathrm{solv}}=\sum_{s\in\mathcal{S}}x_s,\qquad
d_{V,\mathrm{mix}}=\frac{\sum_{s\in\mathcal{S}}x_sd_{V,s}}{x_{\mathrm{solv}}},
\qquad
d_{T,\mathrm{mix}}=\frac{\sum_{s\in\mathcal{S}}x_sd_{T,s}}{x_{\mathrm{solv}}}.
$$

## `density_residual`

- Section: Density closure and mechanical domain
- Status: Exact derivation
- Source: Exact pressure-closure equation using Eq.~`pressure`
- Description: Scalar residual whose roots are specified-pressure EOS states.
- Change note: Root-search mechanics are not thermodynamic equations.

$$
F(\rho_m;T,\boldsymbol{x},P^\star)
=P_{\mathrm{EOS}}(T,\rho_m,\boldsymbol{x})-P^\star=0.
$$

## `density_upper_bound`

- Section: Density closure and mechanical domain
- Status: Exact derivation
- Source: Exact inversion of Eqs.~`packing_fraction_coefficient` and `close_packing_fraction` with the domain in `primitive_msa_auxiliaries`
- Description: Density boundary implied by close packing and the selected screening domain.
- Change note: For MSA use the smaller of the PC-SAFT cap and $\rho_{\Delta=0}=6/(\pi N_A\sum_{i\in\mathcal{I}}x_i D_i^3)$ in SI, with the selected MSA contact diameters $D_i$. An empty ion sum leaves the PC-SAFT cap.

$$
\rho_{\max}^{\rm PC-SAFT}=\frac{\eta_{\mathrm{cp}}}{c_\eta(T,\boldsymbol{x})}.
$$

## `dipolar_correlation_integral`

- Section: Electrolyte dielectric and Debye--Huckel relations
- Status: Source equation
- Source: Rueben et al. (2024), DOI 10.1021/acs.jced.4c00347, Eq. (5)
- Description: Rueben correlation integral from component correlation parameters.
- Change note: The correlation parameter is an explicit record for every component.

$$
I=1+\left(\sum_i a_{2,i}x_i\right)\left[\exp(-y)-1\right].
$$

## `dipolar_perturbation_bulk_permittivity`

- Section: Electrolyte dielectric and Debye--Huckel relations
- Status: Source equation
- Source: Rueben et al. (2024), DOI 10.1021/acs.jced.4c00347, Eq. (6)
- Description: Rueben perturbation-theory bulk relative permittivity.
- Change note: The relation tends to one as all component partial densities vanish.

$$
\epsilon_{r,\mathrm{bulk}}=
1+3y\left\{1+y+\left[\frac{17}{16}I-1\right]y^2\right\}.
$$

## `dipolar_helmholtz`

- Section: Contribution intermediates / Dipole-dipole
- Status: Source equation
- Source: [Gross2006], Eq.~(7)
- Description: Optional third-order Padé dipole-dipole Helmholtz contribution; zero when every dipolar species is absent.
- Change note: Admitted as an opt-in family by ADR 0011.

$$
a^{dd}=\frac{A_2^2}{A_2-A_3}\quad(A_2\ne A_3),\qquad a^{dd}=0\ \text{on absent support}.
$$

## `dipolar_integrals`

- Section: Contribution intermediates / Dipole-dipole
- Status: Source equation
- Source: [Gross2006], Eqs.~(10)--(16) and Table 1
- Description: Pair and triplet correlation integrals with chain-length-interpolated coefficients, shared by the dipole (Table 1) and the quadrupole ([Gross2005], Eqs.~(12)--(19) and Table 2).
- Change note: The unlike energy in J2 is the geometric mean without k_ij. DD caps after mixing, QQ is uncapped, and DQ caps before mixing (ADRs 0011 and 0014). Use the same interpolation for b and c. For DQ use FeOs 0.10.1 ADQ, BDQ and CDQ with absent powers and the third CDQ column zero.

$$
J_{2,ij}=\sum_{n=0}^{4}\left(a_{n,ij}+b_{n,ij}\frac{\epsilon_{ij}}{kT}\right)\eta^n,\quad
J_{3,ijk}=\sum_{n=0}^{4}c_{n,ijk}\eta^n,\quad
a_{n}=a_{0n}+\frac{m-1}{m}a_{1n}+\frac{m-1}{m}\frac{m-2}{m}a_{2n},\quad
\epsilon_{ij}=\sqrt{\epsilon_i\epsilon_j},\\
\text{dipole: } m_{ij}=\min\!\left(\sqrt{m_im_j},2\right),\ m_{ijk}=\min\!\left((m_im_jm_k)^{1/3},2\right);\qquad
\text{quadrupole: } m_{ij}=\sqrt{m_im_j},\ m_{ijk}=(m_im_jm_k)^{1/3};\\
\text{DQ: } \hat m_i=\min(m_i,2),\ m_{ij}=\sqrt{\hat m_i\hat m_j},\ m_{ijk}=(\hat m_i\hat m_j\hat m_k)^{1/3}.
$$

## `dipole_quadrupole_second_order`

- Section: Contribution intermediates / Dipole-quadrupole
- Status: Implementation convention
- Source: Vrabec and Gross (2008), Eqs. 13–22, [FeOs 0.10.1 DQ35](https://github.com/feos-org/feos/blob/v0.10.1/crates/feos/src/pcsaft/eos/polar.rs#L320-L419)
- Description: Ordered D and Q roles, including repeated species, at number density $r=N_A10^{-30}\rho_m$ in Å⁻³. Use $s_i=\sigma_i(T)$ in Å, $s_{ij}=(s_i+s_j)/2$, and $K_D$ in K Å³ per squared debye.
- Change note: Physical segment counts enter both reductions. The counts multiply squared moments in debye and debye Å. See `dipolar_integrals` and `multipole_pair_modifier`.

$$
D_i=\frac{n_{\mu i}\mu_i^2 K_D}{T m_i s_i^3},\qquad
Q_i=\frac{n_{Qi}\mathcal Q_i^2 K_D}{T m_i s_i^5},\qquad
A_2^{DQ}=-\frac{9\pi r}{4}\sum_{ij}x_ix_jD_iQ_j\frac{s_i^3s_j^5}{s_{ij}^5}J^{DQ}_{2,ij}.
$$

## `dipole_quadrupole_third_order`

- Section: Contribution intermediates / Dipole-quadrupole
- Status: Implementation convention
- Source: [FeOs 0.10.1, ADQ/BDQ/CDQ and DQ35](https://github.com/feos-org/feos/blob/v0.10.1/crates/feos/src/pcsaft/eos/polar.rs#L59-L77), ADR 0014
- Description: Ordered DDQ and DQQ triplets with the positive prefactor and the full FeOs constants.
- Change note: CDQ uses the constant and first chain basis functions only. Its normalization requires exactly one factor of $\pi^2$. Both signs of the resulting third order are possible.

$$
A_3^{DQ}=+\pi^2 r^2\sum_{ijk}x_ix_jx_k
\frac{(s_i s_j s_k)^4}{(s_{ij}s_{ik}s_{jk})^2}
D_i Q_k(D_j+1.1937350 Q_j)J^{DQ}_{3,ijk}.
$$

## `dipole_quadrupole_helmholtz`

- Section: Contribution intermediates / Dipole-quadrupole
- Status: Implementation convention
- Source: Vrabec and Gross (2008), Eq. 13, ADR 0014 and [Addendum 1](https://github.com/tannerpolley/epcsaft/issues/466#issuecomment-7667170205)
- Description: The combined neutral model sums three independent dimensionless Padé fractions. DQ vanishes when either role is absent.
- Change note: A zero numerator alone does not identify absent support. Diagnose a pole or unresolved simultaneous zero on occupied support. ALG-VIRIAL owns the vacuum expansion.

$$
a^{\mu Q}=\frac{(A_2^{DQ})^2}{A_2^{DQ}-A_3^{DQ}}\quad(A_2^{DQ}\ne A_3^{DQ}),\qquad
a^{pol}=a^{dd}+a^{qq}+a^{\mu Q}.
$$

## `multipole_pair_modifier`

- Section: Contribution intermediates / Multipoles
- Status: Implementation convention
- Source: [#466, §2 empirical extension](https://github.com/tannerpolley/epcsaft/issues/466#issuecomment-7666948929)
- Description: For QQ or DQ multiply each eligible ordered second-order summand $B^X_{ij}$ once. For one reciprocal coordinate let $B$ sum its unmodified summands and let $a,b$ denote the resulting second and third orders.
- Change note: Only unlike declared pairs can be active. Absence leaves the source sum unchanged. Dispersion, integrals, DD and all third orders are independent of these corrections.

$$
A_2^X=\sum_{ij}(1-k^X_{ij})B^X_{ij},\quad k^X_{ij}=k^X_{ji},\quad k^X_{ii}=0,\qquad
\frac{\partial F_X}{\partial k^X_{ij}}=-B\frac{a(a-2b)}{(a-b)^2}.
$$

## `multipole_insertion_limit`

- Section: Contribution intermediates / Multipoles
- Status: Exact derivation
- Source: First variation of `dipole_quadrupole_helmholtz` at fixed temperature and density, [#466, §3](https://github.com/tannerpolley/epcsaft/issues/466#issuecomment-7666948929)
- Description: On a face missing one role, factor the entering fraction out of both DQ orders. The result is the single-species DQ chemical-potential increment divided by RT.
- Change note: If both classes are absent the first variation is zero. Distinct insertions need not add for a joint transverse motion. Preserve the centre when an insertion is unresolved.

$$
x(t)=(1-t)x+t\mathbf e_s,\qquad p_s=\left.\partial_t A_2^{DQ}\right|_{0^+},\quad
q_s=\left.\partial_t A_3^{DQ}\right|_{0^+},\qquad
\left.\partial_t a^{\mu Q}\right|_{0^+}=\frac{p_s^2}{p_s-q_s}\quad(p_s\ne q_s).
$$

## `dipolar_second_order`

- Section: Contribution intermediates / Dipole-dipole
- Status: Exact derivation
- Source: [Gross2006], Eq.~(8) with $q_i=(\epsilon_i/kT)n_{\mu,i}\mu_i^{*2}$
- Description: Second-order dipole-dipole perturbation term.
- Change note: The reduced moment $q_i=n_{\mu,i}\mu_i^2/(4\pi\varepsilon_0kTm_i\sigma_i^3)$ absorbs $\epsilon_i$.

$$
A_2=-\pi\widehat{\rho}\sum_i\sum_j x_ix_j\frac{\sigma_i^3\sigma_j^3}{\sigma_{ij}^3}q_iq_jJ_{2,ij}.
$$

## `dipolar_third_order`

- Section: Contribution intermediates / Dipole-dipole
- Status: Exact derivation
- Source: [Gross2006], Eq.~(9) with the same $q_i$
- Description: Third-order dipole-dipole perturbation term.
- Change note: Uses $\sigma_{ij}=(\sigma_i+\sigma_j)/2$ for every pair.

$$
A_3=-\frac{4\pi^2}{3}\widehat{\rho}^{\,2}\sum_i\sum_j\sum_k x_ix_jx_k
\frac{\sigma_i^3\sigma_j^3\sigma_k^3}{\sigma_{ij}\sigma_{ik}\sigma_{jk}}q_iq_jq_kJ_{3,ijk}.
$$

## `dispersion_chain_coefficients`

- Section: Contribution intermediates / Dispersion
- Status: Source equation
- Source: [Gross2001], Eqs.~(A.18)--(A.19)
- Description: Chain-length interpolation of universal dispersion coefficients.
- Change note: Mirrors the current A0/A1/A2 and B0/B1/B2 arrays.

$$
\begin{aligned}
a_k(\overline m)&=a_{0k}
+\frac{\overline m-1}{\overline m}a_{1k}
+\frac{(\overline m-1)(\overline m-2)}{\overline m^2}a_{2k},\\
b_k(\overline m)&=b_{0k}
+\frac{\overline m-1}{\overline m}b_{1k}
+\frac{(\overline m-1)(\overline m-2)}{\overline m^2}b_{2k}.
\end{aligned}
$$

## `dispersion_compressibility_factor`

- Section: Contribution intermediates / Dispersion
- Status: Source equation
- Source: [Gross2001], Eq.~(A.11)
- Description: Chain compressibility correction multiplying the second-order term.
- Change note: Mirrors the current rational expression.

$$
C_1=\left[
1+\overline m\frac{8\eta-2\eta^2}{(1-\eta)^4}
+(1-\overline m)
\frac{20\eta-27\eta^2+12\eta^3-2\eta^4}
{[(1-\eta)(2-\eta)]^2}
\right]^{-1}.
$$

## `dispersion_first_moment`

- Section: Contribution intermediates / Dispersion
- Status: Source equation
- Source: [Gross2001], Eq.~(A.12)
- Description: First unlike-pair dispersion mixture moment.
- Change note: Sum over all ordered row pairs, including pairs belonging to one component.

$$
M_1=\sum_{\alpha,\beta}x_{c(\alpha)}x_{c(\beta)}m_\alpha m_\beta\sigma_{\alpha\beta}^3
\left(\frac{\epsilon_{\alpha\beta}/k_B}{T}\right)^1.
$$

## `dispersion_helmholtz`

- Section: Contribution intermediates / Dispersion
- Status: Source equation
- Source: [Gross2001], Eq.~(A.10)
- Description: PC-SAFT first- and second-order dispersion Helmholtz contribution.
- Change note: Reconciled to the current angstrom number-density basis.

$$
a^{disp}=-2\pi\widehat{\rho}I_1M_1
-\pi\widehat{\rho}\,\overline m\,C_1I_2M_2.
$$

## `dispersion_integral_one`

- Section: Contribution intermediates / Dispersion
- Status: Source equation
- Source: [Gross2001], Eq.~(A.16)
- Description: First PC-SAFT dispersion integral correlation.
- Change note: Evaluated through the shared polynomial owner.

$$
I_1(\eta,\overline m)=\sum_{k=0}^{6}a_k(\overline m)\eta^k.
$$

## `dispersion_integral_two`

- Section: Contribution intermediates / Dispersion
- Status: Source equation
- Source: [Gross2001], Eq.~(A.17)
- Description: Second PC-SAFT dispersion integral correlation.
- Change note: Evaluated through the shared polynomial owner.

$$
I_2(\eta,\overline m)=\sum_{k=0}^{6}b_k(\overline m)\eta^k.
$$

## `dispersion_polynomial`

- Section: Contribution intermediates / Dispersion
- Status: Exact derivation
- Source: [Gross2001], polynomial form in Eqs.~(A.16)--(A.17)
- Description: Horner-evaluated sixth-order dispersion polynomial.
- Change note: Documents the real arithmetic performed by polynomial.

$$
\mathcal{P}(\boldsymbol{c},\eta)=\sum_{k=0}^{6}c_k\eta^k.
$$

## `dispersion_second_moment`

- Section: Contribution intermediates / Dispersion
- Status: Source equation
- Source: [Gross2001], Eq.~(A.13)
- Description: Second unlike-pair dispersion mixture moment.
- Change note: Sum over all ordered row pairs, including pairs belonging to one component.

$$
M_2=\sum_{\alpha,\beta}x_{c(\alpha)}x_{c(\beta)}m_\alpha m_\beta\sigma_{\alpha\beta}^3
\left(\frac{\epsilon_{\alpha\beta}/k_B}{T}\right)^2.
$$

## `dual_inner_problem`

- Section: Equilibrium
- Status: Source equation
- Source: [Pereira2012] Eqs. 9--11
- Description: Global inner infimum on the admitted phase domain; g is reduced molar Gibbs energy, x0 is feed composition. Reactive systems replace composition by conserved-moiety coordinates.
- Change note: The feed multiplier term is required in the lower bound. A local inner minimum supplies no certified global lower bound.

$$
q(\boldsymbol\alpha)=\inf_{\boldsymbol x,v}\left[g(\boldsymbol x,v)-\boldsymbol\alpha\cdot\boldsymbol x\right],\qquad q(\boldsymbol\alpha)+\boldsymbol\alpha\cdot\boldsymbol x^{0}\le g^{*}(\boldsymbol x^{0}).
$$

## `effective_dipolar_density`

- Section: Electrolyte dielectric and Debye--Huckel relations
- Status: Source equation
- Source: Rueben et al. (2024), DOI 10.1021/acs.jced.4c00347, Eq. (4)
- Description: Rueben effective dipolar-density variable in the Angstrom number-density basis.
- Change note: Dipole-squared and polarizability records are explicit for every component.

$$
y=\frac{4\pi}{9}\sum_i \widehat{\rho}_i
\left(\frac{\mu_i^2\,10^{-19}}{k_BT}+3\alpha_i\right),
\qquad
\widehat{\rho}_i=\rho_mN_Ax_i10^{-30}.
$$

## `electrolyte_phase_coordinate_jacobian`

- Section: Native phase coordinates
- Status: Exact derivation
- Source: Exact Jacobian of Eqs.~`phase_mole_fraction`--`phase_molar_density`
- Description: State-coordinate Jacobian used to transform electrolyte Helmholtz gradients.
- Change note: Kept as the explicit coordinate transformation; the generic EOS kernel differentiates amount-volume coordinates directly.

$$
\frac{\partial\rho_m}{\partial n_j}=\frac{1}{V},
\quad
\frac{\partial\rho_m}{\partial V}=-\frac{n}{V^2},
\quad
\frac{\partial x_i}{\partial n_j}=\frac{\delta_{ij}-x_i}{n},
\quad
\frac{\partial x_i}{\partial V}=0.
$$

## `electrolyte_phase_hessian_chain_rule`

- Section: Native phase coordinates
- Status: Exact derivation
- Source: Exact second-order multivariable chain rule
- Description: Transform state Helmholtz Hessians into explicit amount-volume coordinates.
- Change note: Kept as the explicit coordinate transformation; the generic EOS kernel differentiates amount-volume coordinates directly.

$$
\frac{\partial^2(na^r)}{\partial q_\alpha\partial q_\beta}
=n_\alpha a^r_{y_p}y_{p,\beta}
+n_\beta a^r_{y_p}y_{p,\alpha}
+n\left(
a^r_{y_py_q}y_{p,\alpha}y_{q,\beta}
+a^r_{y_p}y_{p,\alpha\beta}
\right),
\quad
\boldsymbol{y}=(\rho_m,\boldsymbol{x}).
$$

## `electroneutral_amount_chart`

- Section: Equilibrium
- Status: Implementation convention
- Source: [Perdomo2025] Section 3.1 (elimination of one charged species before Eq. 18; reduced gradient Eq. 22)
- Description: Electroneutral reduced coordinates for the tangent-plane search: one ion eliminated per charged trial phase.
- Change note: Candidate reduced chart for charged search; not a current solver-availability claim. Eliminated ion has nonzero charge and reconstructed amounts must be nonnegative.

$$
n_{p,e}=-\frac{1}{z_e}\sum_{i\neq e} z_i\,n_{p,i}.
$$

## `fixed_pressure_fugacity_correction`

- Section: Thermodynamic properties
- Status: Documentation-only
- Source: EOS Newton correction using Eq.~`pressure_density_derivative`
- Description: Correct a converged-state log fugacity for its bounded pressure residual.
- Change note: First-order residual-error estimate for comparison with the exact extensive-coordinate pressure constraint; not a replacement for solving that constraint.

$$
\begin{aligned}
\Delta\rho_m&=-\frac{P-P^\star}{P_\rho},\\
\ln\phi_i(P^\star)&\approx
\ln\phi_i(P)+(\ln\phi_i)_\rho\,\Delta\rho_m.
\end{aligned}
$$

## `fixed_pressure_total_derivative`

- Section: Thermodynamic properties
- Status: Exact derivation
- Source: Exact implicit derivative of the pressure constraint
- Description: Total derivative of a property with respect to an active coordinate at fixed pressure.
- Change note: Applied by the generic EOS active-coordinate block, including canonical Born, solvation, and permittivity coordinates.

$$
\left.\frac{dQ}{d\theta}\right|_{P}
=Q_\theta+Q_\rho\left.\frac{d\rho_m}{d\theta}\right|_P,
\qquad
\left.\frac{d\rho_m}{d\theta}\right|_P=-\frac{P_\theta}{P_\rho}.
$$

## `fixed_pressure_heat_capacity_parameter_derivative`

- Section: Thermodynamic properties
- Status: Exact derivation
- Source: Composition of `fixed_pressure_total_derivative`, `total_heat_capacity_cp` and `residual_heat_capacity_cp`
- Description: First parameter derivative of total molar isobaric heat capacity at fixed T, P and normalized composition on a regular declared density branch. The ideal-gas thermochemistry coefficients are fixed inputs independent of the residual-EOS parameters. Parameter regression calls the Properties pressure-chart action once per parameter direction; the common energy order is three, including the implicit association-site chain (ALG-ACTIONS).
- Change note: Qualified by the total-value, derivative-ladder and density-lift checks in `engine/rust/crates/epcsaft-fit/tests/regression_j2_inventory_checks.rs` and the retained historical heat-capacity fitting evidence (2026-heat-capacity-fitting). No parameter Hessian or reacting-equilibrium heat-capacity derivative is claimed.

$$
\left.\frac{dc_p}{d\theta}\right|_{T,P,\mathbf{x}}
=\left.\frac{\partial c_p^{res}}{\partial\theta}\right|_{T,\rho,\mathbf{x}}
-\left.\frac{\partial c_p^{res}}{\partial\rho}\right|_{T,\theta,\mathbf{x}}
 \frac{P_\theta}{P_\rho},
\qquad \frac{dc_p^{id}}{d\theta}=0,\qquad P_\rho>0.
$$

## `formula_unit_composition`

- Section: Electrolyte reference states and reported activities
- Status: Exact derivation
- Source: [Figiel2025], formula-unit molality reference-state basis
- Description: Convert salt formula-unit molality per kilogram of salt-free solvent to mole fractions.
- Change note: Uses one kilogram of salt-free solvent as the construction basis.

$$
\begin{aligned}
\overline M_s&=\sum_{s\in\mathcal{S}}y_sM_s,
&n_s^{(0)}&=\frac{1}{\overline M_s},\\
n_{\mathrm{tot}}&=n_s^{(0)}+m(\nu_++\nu_-),
&x_s&=\frac{y_sn_s^{(0)}}{n_{\mathrm{tot}}},
&x_\pm&=\frac{\nu_\pm m}{n_{\mathrm{tot}}}.
\end{aligned}
$$

## `localized_charge_balance`

- Section: Localized charge and solvent activity
- Status: Exact derivation
- Source: ADR 0016, D8
- Description: Charge conservation in elementary-charge units.
- Change note: Use a common positive integer denominator and exactly representable integer prefixes.

$$
q_{ia}=p_{ia}/s_i,\qquad \sum_a p_{ia}=s_i Z_i.
$$

## `charge_form_factor_recurrence`

- Section: Localized charge and solvent activity
- Status: Exact derivation
- Source: ADR 0016, #603, freely jointed isotropic links
- Description: Intramolecular mean square charge amplitude at wave number k in inverse angstroms.
- Change note: Point profiles have W=1. Gaussian profiles of width s have W=exp(-(ks)^2/2). Evaluate in numerator units before division by the squared charge denominator.

$$
h_j=\operatorname{sinc}(k\ell_j),\quad w_j=q_j W_j,\quad A_1=w_1,\quad D_1=0,\qquad
A_j=w_j+h_j A_{j-1},\quad D_j=D_{j-1}+(1-h_j^2)A_{j-1}^2,\quad
\omega_i=A_N^2+D_N.
$$

## `charge_form_factor_mixture`

- Section: Localized charge and solvent activity
- Status: Exact derivation
- Source: ADR 0016, #603, freely jointed isotropic links
- Description: Charge response in elementary-charge squared per cubic angstrom.
- Change note: Unspecified molecules have a single point charge. The diagnostic supplies no finite-k energy.

$$
Q(k)=\rho_m N_A 10^{-30}\sum_i x_i\omega_i(k),\qquad \omega_i(0)=Z_i^2.
$$

## `neutral_charge_form_factor_curvature`

- Section: Localized charge and solvent activity
- Status: Exact derivation
- Source: ADR 0016, #603, freely jointed isotropic links
- Description: Second wave-number derivative for a neutral chain, in charge squared times square angstroms.
- Change note: Even symmetry gives vanishing first and third derivatives at zero.

$$
\omega_i''(0)=\frac23\sum_{j=2}^N \ell_j^2\left(\sum_{a<j}q_{ia}\right)^2,\qquad Z_i=0.
$$

## `charged_bond_cavity_ratio`

- Section: Localized charge and solvent activity
- Status: Exact derivation
- Source: Derived from Ascani Part I (2024), doi:10.1016/j.fluid.2024.114304, Eqs. 3–11 and A.24–27
- Description: Dimensionless cavity contact relative to the hard-sphere contact.
- Change note: Use signed charges and the same dielectric in screened and bare potentials. The contact diameter and contour length are independent.

$$
\ln(y_{ab}/g^{hs}_{ab})=\frac{q_aq_b\ell_B}{d_{ab}}(1-S),\quad
d_{ab}=(d_\alpha+d_\beta)/2,\quad S_{\rm DH}=e^{-\kappa d_{ab}},\quad S_{\rm MSA}=(1+\Gamma d_{ab})^{-2}.
$$

## `charged_hard_chain_correction`

- Section: Localized charge and solvent activity
- Status: Implementation convention
- Source: Derived from Ascani Part I (2024), doi:10.1016/j.fluid.2024.114304, Eqs. 3–11 and A.24–27
- Description: Experimental reduced Helmholtz bonding perturbation on molecular DH or MSA.
- Change note: Subtract the neutral contact already in the chain term. The leading square-root term changes the Debye coefficient.

$$
\Delta a^{ch,hc}=-\sum_i x_i\sum_{b\in i} c_b \ln(y_{ab}/g^{hs}_{ab}).
$$

## `hard_chain_helmholtz`

- Section: Contribution intermediates / Hard chain
- Status: Source equation
- Source: [Gross2001], Eq.~(A.4) and Sauer et al. (2014), Eq. 14
- Description: PC-SAFT hard-chain residual Helmholtz contribution.
- Change note: Count each declared intramolecular bond once. Ordinary chains use one row i with self-bond count m_i minus one. The charged correction vanishes unless explicitly selected.

$$
a^{hc}=\overline{m}\,a^{hs}
-\sum_{\alpha\le\beta}x_{c(\alpha)}b_{\alpha\beta}\ln g_{\alpha\beta}^{hs}+\Delta a^{ch,hc}.
$$

## `hard_sphere_contact`

- Section: Contribution intermediates / Hard chain
- Status: Source equation
- Source: [Gross2001], Eq.~(A.7)
- Description: Hard-sphere radial distribution function at segment contact.
- Change note: The reduced diameter of a self bond is half the row diameter.

$$
h_{ij}=\frac{d_id_j}{d_i+d_j},\quad h_{ii}=d_i/2,\qquad
g_{ij}^{hs}=\frac{1}{1-\eta}+\frac{3h_{ij}\zeta_2}{(1-\eta)^2}
+\frac{2 h_{ij}^2\zeta_2^2}{(1-\eta)^3}.
$$

## `hard_sphere_helmholtz`

- Section: Contribution intermediates / Hard chain
- Status: Source equation
- Source: [Gross2001], Eq.~(A.6)
- Description: Boublik-Mansoori-Carnahan-Starling-Leland hard-sphere Helmholtz term.
- Change note: Cancel density through composition moments before arithmetic at vacuum; the equivalent expression below is regular at zero density.

$$
a^{hs}=\frac{1}{\zeta_0}\left[
\frac{3\zeta_1\zeta_2}{1-\zeta_3}
+\frac{\zeta_2^3}{\zeta_3(1-\zeta_3)^2}
+\left(\frac{\zeta_2^3}{\zeta_3^2}-\zeta_0\right)
\ln(1-\zeta_3)\right].
\qquad M_k=\sum_i x_i m_i d_i^k,\quad
 A=\frac{M_1M_2}{M_0M_3},\quad Q=\frac{M_2^3}{M_0M_3^2},\quad u=1-\eta,
\qquad a^{hs}=3A\eta/u+Q\eta/u^2+(Q-1)\operatorname{log1p}(-\eta).
$$

## `helmholtz_lagrangian_dual`

- Section: Equilibrium
- Status: Documentation-only
- Source: [Pereira2012] problem D and Eq. 6
- Description: Lagrangian dual in independent admissible composition-volume coordinates; a and v are molar Helmholtz energy and volume. Equality to the equilibrium convex envelope requires the source assumptions and an exact global inner infimum.
- Change note: A source method, not an installed discovery claim; local search and finite outer cuts cannot certify a closed global gap.

$$
g^D(\tilde{\boldsymbol x}^{0})=\sup_{\boldsymbol\alpha}\inf_{\tilde{\boldsymbol x},v}\left[g(\tilde{\boldsymbol x},v)+\boldsymbol\alpha\cdot(\tilde{\boldsymbol x}^{0}-\tilde{\boldsymbol x})\right],\qquad g=\frac{a+Pv}{RT}.
$$

## `ideal_gas_density`

- Section: Density closure and mechanical domain
- Status: Exact derivation
- Source: Ideal-gas limiting relation
- Description: Exact density closure for the declared neutral ideal-gas base; also the density scale for residual-model searches.
- Change note: The ideal-gas base has one stable vapor root with pressure slope RT and no packing bound.

$$
\rho_{\mathrm{ideal}}=\frac{P^\star}{RT}.
$$

## `ideal_gas_helmholtz`

- Section: Reference thermochemistry / Ideal side
- Status: Exact derivation
- Source: Michelsen and Mollerup 2007, Thermodynamic Models: Fundamentals and Computational Aspects, ch. 2 (ideal-gas contribution); the translational and mixing term is registered under phase_helmholtz_amount_volume
- Description: Molar reference offset added to the dimensionless ideal density/mixing term using fixed rho0. Per-species pressure-standard thermochemistry must be declared; absent reference data makes total calorics unavailable.
- Change note: Includes pressure-to-density standard-state conversion; a_ref denotes a molar offset, not an independently complete ideal Helmholtz function.

$$
\frac{a^{\circ}_{\mathrm{ref}}}{RT}=\sum_i x_i\left[\frac{h^{\circ}_i(T)}{RT}-\frac{s^{\circ}_i(T,P_0)}{R}+\ln\frac{RT\rho_0}{P_0}\right],\qquad h^{\circ}_i(T)=\Delta_f h^{\circ}_i(T_{\mathrm{ref}})+\int_{T_{\mathrm{ref}}}^{T}C^{\circ}_{p,i}(\tau)\,d\tau,\qquad s^{\circ}_i(T,P_0)=s^{\circ}_i(T_{\mathrm{ref}},P_0)+\int_{T_{\mathrm{ref}}}^{T}\frac{C^{\circ}_{p,i}(\tau)}{\tau}\,d\tau.
$$

## `implicit_second_action`

- Section: Equilibrium
- Status: Exact derivation
- Source: Twice differentiating F(y(theta),theta)=0 on a smooth fixed branch with nonsingular F_y
- Description: a, b and c are independent parameter directions; subscripts on F are partial derivatives and y_a is a total directional action. The third relation uses the augmented variable z=(y,theta), tangents t_a=(y_a,a) and second variations u_ab=(y_ab,0). Along a diagonal path theta(t)=theta_0+t w the coefficients of y(t)=sum_k y_k t^k satisfy the same recurrence with the unknown coefficient set to zero; mixed actions follow by half-sign polarisation of the diagonal paths. Solve linear systems without explicitly inverting F_y.
- Change note: Reconciled against transfer audit 2026-09-06; E5 (2026-09-16) adds the third-order relation and the coefficient recurrence that realises A1 to A3; required mathematics, not an availability claim.

$$
F_y y_a=-F_a,\qquad F_y y_{ab}=-\left(F_{ab}+F_{ay}y_b+F_{yb}y_a+F_{yy}[y_a,y_b]\right),\qquad F_y y_{abc}=-\left(D^3F[t_a,t_b,t_c]+D^2F[u_{ab},t_c]+D^2F[u_{ac},t_b]+D^2F[u_{bc},t_a]\right),\qquad F_y y_k=-[t^k]F\bigl(y(t),\theta(t)\bigr)\big|_{y_k=0}.
$$

## `implicit_sensitivity`

- Section: Equilibrium
- Status: Exact derivation
- Source: Implicit-function theorem on the KKT system
- Description: First implicit sensitivity of F(y,theta)=0 on a smooth fixed branch with a square nonsingular row Jacobian; solve the linear system rather than forming its inverse.
- Change note: Rows made of first energy derivatives generally need second energy derivatives here. Higher-order observables/rows require their own order; see ALG-ACTIONS.

$$
\frac{\mathrm d\boldsymbol y}{\mathrm d\boldsymbol\theta}=-\mathbf{F}_{\boldsymbol y}^{-1}\,\mathbf{F}_{\boldsymbol\theta}.
$$

## `boundary_event_indicator`

- Section: Equilibrium
- Status: Exact derivation
- Source: `tangent_plane_distance` at a stationary trial and `solid_saturation_index`, with the [event orientation convention](https://github.com/tannerpolley/epcsaft/issues/473#issuecomment-7567635615) §1.
- Description: At a simple switch the admissible side has positive indicator $g$ away from zero. The present amount $n$ (fluid moles or solid formula moles) uses current feed moles $N$, distinct from the fluid inventory in `fluid_phase_fraction`. The absent fluid uses dimensionless stationary distance $D$ on the tracked minimum with unnormalized trial amounts $X_i$ on support $S$. The absent solid uses decades.
- Change note: Appearance uses the absent indicator before and the present one after. Disappearance reverses these assignments. At stationarity $X_i=x_i\exp(-D)$ with normalized EOS composition $x$. The reduced absent indicator also defines the local event location.

$$
g=\begin{cases}
 n/N & \text{present fluid or solid},\\
 D=-\ln\!\displaystyle\sum_{i\in S} X_i & \text{absent fluid},\\
 -\mathrm{SI}_s=-A_s/(RT\ln 10) & \text{absent solid}.
\end{cases}
$$

## `boundary_event_action`

- Section: Equilibrium
- Status: Exact derivation
- Source: `implicit_sensitivity` applied separately to the adjacent declarations and the zero of `boundary_event_indicator`, with the [oriented tangent convention](https://github.com/tannerpolley/epcsaft/issues/469#issuecomment-7671527705).
- Description: A dot follows the declared forward direction at unit external rate. Each side has its own dimensionless arclength $\sigma$, physical fluid set $\mathcal F$ (including the entering or leaving fluid on its present side), supported mole fractions $x_{pi}$, packing fractions $\eta_p$, variable physical amounts $n_j$ and feed amounts $f_i$ in mol, $N=\sum_i f_i$, $T$ in K and $P$ in Pa. Shadow variables and multipliers carry no weight.
- Change note: $Q$ retains its observable units per unit arc. The indicator slope $s$ uses the same orientation on both sides. For a transverse switch, reduced partials of the absent indicator follow the solved branch per named coordinate $\lambda$ and perturbation $\theta$ unit, without arc normalization. ALG-ACTIONS owns resolution and domain checks.

$$
\begin{aligned}
L^2&=(\dot T/T)^2+(\dot P/P)^2+
 \frac{\sum_i\dot f_i^2+\sum_j\dot n_j^2}{N^2}
 +\sum_{p\in\mathcal F}\left[(\dot\eta_p/\eta_p)^2+
 \sum_{i\in S_p}(\dot x_{pi}/x_{pi})^2\right],\\
\frac{\mathrm d Q}{\mathrm d\sigma}&=\frac{\dot Q}{L},\qquad
s=\frac{\dot g}{L},\qquad
\frac{\mathrm d\lambda_*}{\mathrm d\theta}=-\frac{g_\theta}{g_\lambda}.
\end{aligned}
$$

## `infinite_dilution_solvation_energy`

- Section: Electrolyte reference states and reported activities
- Status: Source equation
- Source: [Figiel2025], infinite-dilution fugacity-to-solvation-energy relation
- Description: Single-ion infinite-dilution solvation Gibbs energy on the EOS reference convention.
- Change note: Uses the terminal reference-sequence log fugacity.

$$
\Delta G_{i,\mathrm{solv}}^\infty
=RT\ln\phi_i^\infty.
$$

## `interphase_potential_equality`

- Section: Equilibrium
- Status: Exact derivation
- Source: Consequence of chemical_potential_stationarity. See [Nikolaidis et al. (2022)](https://doi.org/10.1016/j.fluid.2022.113441) for the relation between charge multipliers and electric potential.
- Description: Equal chemical potential for neutral species and equal electrochemical potential for ions in two supports.
- Change note: Subtracting the two chemical stationarity rows cancels the common balance term. Equality of $\mu_i+z_iF\psi$ then identifies $\varphi_p=-F\psi_p$ up to a common gauge. The solver divides stationarity by $RT$ and stores $\hat{\varphi}_p=\varphi_p/(RT)$. The omitted charge row fixes its phase multiplier to zero. For the first liquid $a$ and second liquid $b$, $RT/F$ is in volts, with $R$ the molar gas constant, $T$ the solved temperature in kelvin, and $F=N_A e$ the Faraday constant in coulombs per mole. The readout uses the existing multipliers and is unavailable without a mobile ion on both supports.

$$
\begin{aligned}
\mu_{p,i}-\mu_{q,i}&=z_i\,(\varphi_p-\varphi_q),\\
\Delta\psi &= \psi_b-\psi_a = \frac{RT}{F}(\hat{\varphi}_a-\hat{\varphi}_b),\\
\mu_{a,i}-\mu_{b,i}&= z_i F\Delta\psi.
\end{aligned}
$$

## `ion_suppressed_bulk_permittivity`

- Section: Electrolyte dielectric and Debye--Huckel relations
- Status: Source equation
- Source: Zuber et al. 2014 per-ion suppression coefficients (Zuber2014); [Figiel2025] is the special case with one coefficient for every ion
- Description: Bulk relative permittivity of an electrolyte solution as the salt-free solvent-mixture permittivity suppressed by the ion mole fractions with per-ion coefficients.
- Change note: One equation covers ion-specific suppression, ion-fraction suppression (all alpha equal) and solvent-only (alpha = 0); the model layer fills the coefficients.

$$
\varepsilon=\frac{\varepsilon_{\mathrm{sf}}}{1+\sum_i\alpha_i x_i}.
$$

## `mixed_solvent_ion_suppressed_bulk_permittivity`

- Section: Electrolyte dielectric and Debye--Huckel relations
- Status: Source equation
- Source: Zuber et al. (2014), DOI 10.1016/j.fluid.2014.05.037, Eqs. (5), (6), and (8)
- Description: Volume-weighted solvent permittivities and ion–solvent suppression coefficients on the solvent set $S$.
- Change note: The Engine holds the declared pure-liquid molar volumes $v_s$ fixed at their common reference temperature and pressure. Zuber evaluates $v_s(T)$ by the Rackett equation.

$$
\varepsilon_r =
\frac{\sum_{s\in S}\phi_s\varepsilon_{r,s}(T)}
     {1+\sum_{i\in\mathrm{ions}}x_i\sum_{s\in S}\alpha_{i,s}\phi_s},
\qquad
\phi_s = \frac{x_sv_s}{\sum_{j\in S}x_jv_j}.
$$

## `ion_suppressed_density_correlated_bulk_permittivity`

- Section: Electrolyte dielectric and Debye--Huckel relations
- Status: Bounded empirical relation
- Source: Yang, Kontogeorgis, and de Hemptinne (2024), DOI 10.1016/j.fluid.2024.114103, Eqs. (1a)--(3), and Zuber et al. (2014), DOI 10.1016/j.fluid.2014.05.037, Eq. (9)
- Description: Density-correlated solvent permittivity divided by the ion-specific suppression denominator.
- Change note: Issue #38 uses the solvent numerator from Eq.~`density_correlated_bulk_permittivity` and effective coefficients on the total species mole-fraction basis. The neutral solvent fraction, denominator and quotient must be finite and positive. The fixed-composition vacuum limit is $1/D$.

$$
\epsilon_{r,\mathrm{bulk}}=\frac{F}{D},\qquad
D=1+\sum_{i\in\mathcal I}\alpha_i x_i.
$$

## `ionic_packing_diameter`

- Section: Parameter setup
- Status: Implementation convention
- Source: Declared ion-specific hard-chain diameter; source packets retain the originating convention
- Description: Ionic hard-chain packing diameter, independent of Debye--Huckel and Born diameters.
- Change note: Removes the Born-selector dependency and keeps packing, Debye--Huckel, and Born lengths independently declarable. A declared charged molecule (i in C) takes `neutral_segment_diameter` and declares no packing diameter.

$$
d_i=d_i^{\mathrm{pack}},\qquad z_i\ne0,\ i\notin C,\qquad d_i^{\mathrm{pack}}>0.
$$

## `ionic_strength_charge_sum`

- Section: Electrolyte dielectric and Debye--Huckel relations
- Status: Source equation
- Source: [Bulow2019], charge-weighted composition in the screening definition
- Description: Mole-fraction charge-square sum entering Debye screening.
- Change note: Only charged components contribute.

$$
S_z=\sum_{i\in\mathcal{I}}x_i z_i^2.
$$

## `isentropic_compressibility`

- Section: Thermodynamic properties
- Status: Exact derivation
- Source: Exact derivation from `pressure`, `residual_chemical_potential` and the T/V Hessian columns of State
- Description: Isentropic compressibility at fixed composition.
- Change note: Computed only on request; availability of `isothermal_compressibility` and `heat_capacity_ratio`.

$$
\kappa_S=-\frac{1}{v}\left(\frac{\partial v}{\partial P}\right)_{s,\boldsymbol{x}}=\kappa_T\frac{c_v}{c_p}.
$$

## `isobaric_expansivity`

- Section: Thermodynamic properties
- Status: Exact derivation
- Source: Exact derivation from `pressure`, `residual_chemical_potential` and the T/V Hessian columns of State
- Description: Isobaric expansivity at fixed composition.
- Change note: Available to State and pressure-closed regression. Unavailable unless (dP/drho)_T,x is finite and positive. A positive slope does not certify phase stability.

$$
\alpha_P=\frac{1}{v}\left(\frac{\partial v}{\partial T}\right)_{P,\boldsymbol{x}}=\frac{P_T}{\rho_m P_\rho},\qquad P_T=\frac{P}{T}-RT\Phi_{VT}.
$$

## `isothermal_compressibility`

- Section: Thermodynamic properties
- Status: Exact derivation
- Source: Exact derivation from `pressure`, `residual_chemical_potential` and the T/V Hessian columns of State
- Description: Isothermal compressibility at fixed composition.
- Change note: Available to State and pressure-closed regression. Unavailable unless (dP/drho)_T,x is finite and positive. A positive slope does not certify phase stability.

$$
\kappa_T=-\frac{1}{v}\left(\frac{\partial v}{\partial P}\right)_{T,\boldsymbol{x}}=\frac{1}{\rho_m P_\rho},\qquad P_\rho=\left(\frac{\partial P}{\partial\rho_m}\right)_{T,\boldsymbol{x}}.
$$

## `joule_thomson_coefficient`

- Section: Thermodynamic properties
- Status: Exact derivation
- Source: Exact derivation from `pressure`, `residual_chemical_potential` and the T/V Hessian columns of State
- Description: Joule-Thomson coefficient (dT/dP at constant molar enthalpy) in K/Pa; negative values are physical.
- Change note: Available to State and pressure-closed regression. Unavailable unless total c_p is available and positive. Numerator and denominator are both molar.

$$
\mu_{JT}=\left(\frac{\partial T}{\partial P}\right)_{h,\boldsymbol{x}}=\frac{Tv_T-v}{c_p},\qquad v_T=\left(\frac{\partial v}{\partial T}\right)_{P,\boldsymbol{x}}=-\frac{P_T}{P_v}.
$$

## `log_fugacity_coefficient`

- Section: Thermodynamic properties
- Status: Source equation
- Source: [Gross2001], Eq.~(A.32)
- Description: Natural logarithm of the component fugacity coefficient.
- Change note: The logarithm requires positive reference pressure. At prescribed pressure the target fixes the reference, while the reported compressibility factor uses the achieved EOS pressure at the returned density.

$$
\ln\phi_i=\frac{\mu_i^r}{RT}-\ln\frac{P_{\rm ref}}{\rho RT},\qquad
P_{\rm ref}=\begin{cases}P_* & (T,P_*,x),\\ P_{\rm EOS} & (T,\rho,x).\end{cases}
$$

## `log_fugacity_amount_jacobian`

- Section: Thermodynamic properties
- Status: Exact derivation
- Source: Chain rule for `log_fugacity_coefficient` with normalized phase composition at fixed T and P
- Description: Component rows and independently varied amount columns in mol⁻¹. N is the positive amount of this phase in mol.
- Change note: Evaluate the extensive Helmholtz derivative with implicit pressure closure on one regular branch. Ionic columns use the formal off-neutral EOS extension. A species gauge shift by z times a scalar leaves the double contraction invariant when both vectors are neutral.

$$
M_{ij}=\left(\frac{\partial\ln\phi_i}{\partial n_j}\right)_{T,P,n_{k\ne j}}
=\frac{D_x\ln\phi_i[e_j-x]}{N},\qquad
s^\mathsf{T}M\nu\quad(s^\mathsf{T}z=z^\mathsf{T}\nu=0).
$$

## `maxwell_stefan_factor`

- Section: Thermodynamic properties
- Status: Exact derivation
- Source: Chain rule for `log_fugacity_amount_jacobian` and the ideal mixing logarithm
- Description: Dimensionless fixed T,P actions on a regular branch with positive mole fractions. The independent rows of B form the identity. For one dependent species d use columns $e_j-e_d$ and retain the independent rows I of R for the formal factor. With two distinct dependent charges impose both normalization and electroneutrality.
- Change note: All rows of R use the EOS single-ion gauge. On the neutral chart a potential shift $z\lambda(x)$ cancels in the neutral contraction taken before mole fraction weighting. No mobility or transport law enters.

$$
D=\operatorname{diag}(1/x)B+NM B,\quad
R=\operatorname{diag}(x)D,\quad \Gamma=R_{I,:},\qquad
S^\mathsf{T}D\quad (z^\mathsf{T}S=z^\mathsf{T}B=0,\ \mathbf{1}^\mathsf{T}B=0).
$$

## `homogeneous_free_energies`

- Section: Thermodynamic properties
- Status: Exact derivation
- Source: Legendre transforms of internal energy, Euler homogeneity and `log_fugacity_coefficient`
- Description: Total molar Helmholtz and Gibbs energies and residual molar Gibbs energy, in J/mol.
- Change note: Totals use the admitted caloric reference. The residual Gibbs reference is ideal gas at the same T, P and composition and needs positive Z_ref. On pressure-closed reads, the linear compressibility term uses the achieved EOS pressure Z = P_EOS/(rho R T) (matching Euler homogeneity of mu^r) while the logarithmic reference uses Z_ref = P_target/(rho R T), keeping g^r/(RT) = sum(x_i ln phi_i) exact at nonzero pressure-closure residuals.

$$
a=u-Ts,\qquad g=h-Ts=a+Pv,\qquad g^r=RT\left[a_r+Z-1-\ln Z_{\mathrm{ref}}\right]=RT\sum_i x_i\ln\phi_i,\qquad a_r=A^r/(NRT).
$$

## `excess_and_mixing_properties`

- Section: Thermodynamic properties
- Status: Exact derivation
- Source: Euler homogeneity in `homogeneous_free_energies`, `residual_enthalpy` and the ideal entropy of mixing
- Description: SI molar differences from explicitly selected pure states at common T and P, with frozen composition and the same model.
- Change note: Each star denotes the pure composition $e_i$ on its declared branch. Matched ideal thermal terms cancel. The sums omit zero mole fractions and $0\ln 0=0$. ALG-REFERENCE qualifies the branches. ExcessEnthalpy and ExcessVolume use the same qualified states for their pressure-closed parameter derivatives.

$$
\begin{aligned}
I&=\sum_i x_i\ln x_i, & \Delta_{\rm mix} q&=q-\sum_i x_iq_i^*,\\
g^E&=RT\sum_i x_i(\ln\phi_i-\ln\phi_i^*), & \Delta_{\rm mix}g&=g^E+RTI,\\
h^E&=h^r-\sum_i x_i h_i^{r,*}, & \Delta_{\rm mix}h&=h^E,\\
s^E&=(h^E-g^E)/T, & \Delta_{\rm mix}s&=s^E-RI,\\
v^E&=1/\rho-\sum_i x_i/\rho_i^*, & \Delta_{\rm mix}v&=v^E,\\
c_p^E&=c_p^r-\sum_i x_i c_{p,i}^{r,*}.
\end{aligned}
$$

## `component_fugacity`

- Section: Thermodynamic properties
- Status: Exact derivation
- Source: `log_fugacity_coefficient` and the component fugacity convention
- Description: Component fugacity in Pa and fugacity coefficient in model component order.
- Change note: A neutral absent species has zero fugacity with an admitted insertion. A refused insertion has unavailable entries. An overflowing fugacity or coefficient retains its own cause while a finite logarithmic coefficient stays available.

$$
f_i=x_iP\phi_i,\qquad \phi_i=\exp(\ln\phi_i).
$$

## `homogeneous_mass_basis`

- Section: Thermodynamic properties
- Status: Exact derivation
- Source: Mixture mass conservation and change of amount basis
- Description: Mixture molar mass in kg/mol, mass density in kg/m³ and mass-specific properties.
- Change note: Each occupied species requires a positive physical molar mass. Apply the division to molar volume, free energies, internal energy, enthalpy, entropy and heat capacities in their dimensional molar units. Pressure, fugacity, compressibility factor, sound speed and response coefficients keep their units.

$$
M=\sum_{i:x_i>0}x_iM_i,\qquad \rho_{\rm mass}=\rho M,\qquad q_{\rm mass}=q_{\rm molar}/M.
$$

## `log_fugacity_coefficient_terms`

- Section: Thermodynamic properties
- Status: Exact derivation
- Source: Term-wise split of `residual_chemical_potential` in `log_fugacity_coefficient`; [Gross2001], Eq.~(A.32)
- Description: Contribution of each residual Helmholtz term $k$ to the component log fugacity coefficient; $\ln Z$ is reported once.
- Change note: Read on request at a temperature-density state. Association is stationary in the site fractions, so the partial derivative at the converged sites equals the total derivative.

$$
\ln\phi_i=\sum_k\frac{\partial\left(n\,a_k\right)}{\partial n_i}\bigg|_{T,V,n_{j\ne i}}-\ln Z,\qquad
k\in\{hc,disp,assoc,\mathrm{screening},Born,dd,mix\}.
$$

## `log_fugacity_density_derivative`

- Section: Thermodynamic properties
- Status: Documentation-only
- Source: Exact derivative of Eqs.~`residual_chemical_potential` and `log_fugacity_coefficient`
- Description: Density derivative of log fugacity used by active fixed-pressure observations.
- Change note: Independent density-coordinate identity for checking the generic extensive-coordinate Hessian.

$$
\begin{aligned}
\left(\ln\phi_i\right)_\rho
&=\left(\frac{\mu_i^r}{RT}\right)_\rho-\frac{Z_\rho}{Z},\\
\left(\frac{\mu_i^r}{RT}\right)_\rho
&=2a_\rho+\rho_ma_{\rho\rho}
+a_{x_i\rho}-\sum_jx_ja_{x_j\rho}.
\end{aligned}
$$

## `material_balance`

- Section: Equilibrium
- Status: Source equation
- Source: [Pereira2012] Eq. 1 (without reactions) and Eq. 3
- Description: Conserved-moiety balance over the phases, each weighted by its amount; B is the identity when no reaction is declared.
- Change note: Rank of B is the number of balance rows.

$$
\sum_p N_p\,\mathbf{B}\,\mathbf{x}_p=\mathbf{B}\,\mathbf{n}_{\mathrm{feed}}.
$$

## `apparent_formula_properties`

- Section: Electrolyte reference states and reported activities
- Status: Exact derivation
- Source: Extensive property differences and the fixed-pressure Gibbs–Helmholtz identity applied to `infinite_dilution_reference`
- Description: A positive amount of one neutral formula is added to the actual inventory at fixed T, P and frozen chemistry on a regular liquid branch. Volume, heat capacity and enthalpy are extensive before subtraction.
- Change note: The enthalpy limit uses the composition action only on unchanged support. At ion-free insertion use the analytic ionic fugacity limit. The ideal enthalpy cancels from both relative and dilution enthalpies.

$$
\begin{aligned}
n &= n^0+\xi\nu,\quad z^\mathsf{T}\nu=0,\quad
s=\mathbf{1}^{\mathsf T}\nu,\quad x^0=n^0/N^0,\quad \xi>0,\\
Q_\phi(\xi)&=\frac{Q(n)-Q(n^0)}{\xi},\qquad Q\in\{V,C_p,H\},\\
H_\phi^\infty&=D_\nu H(n^0)=
\begin{cases}
s h(x^0)+D_xh(x^0)[\nu-sx^0] & \text{unchanged support},\\
\sum_i\nu_i\bigl(h_i^{\rm ig}-RT^2\partial_T\ln\phi_i^\infty\bigr)
 & \text{ion-free background},
\end{cases}\\
L_\phi(\xi)&=H_\phi(\xi)-H_\phi^\infty,\qquad
\Delta_{\rm dil}H_{a\to b}=L_\phi(\xi_b)-L_\phi(\xi_a).
\end{aligned}
$$

## `asymmetric_ionic_scales`

- Section: Electrolyte reference states and reported activities
- Status: Exact derivation
- Source: `mean_ionic_activity_coefficient` and `molality_activity_conversion` at fixed solvent mole ratios, with the IUPAC ionic strength definition in `molality_ionic_strength`
- Description: The solvent set S contributes W kilograms. Use molar densities of the solution and the salt-free solvent blend at the same T and P. Count all ions in the strength, in mol/kg solvent or mol/m³ solution.
- Change note: Asymmetric coefficients approach unity on each scale. Scaling the concentration also changes its standard state.

$$
\begin{aligned}
n_S &= \sum_{s\in S}n_s,\quad W=\sum_{s\in S} n_sM_s,\quad
m_i=n_i/W,\quad c_i=\rho x_i,\\
\gamma_\pm^{(m)}&=\gamma_\pm^{(x)}n_S/N,\qquad
\gamma_\pm^{(c)}=\gamma_\pm^{(x)}\rho^\infty/\rho,\\
I_m&=\tfrac12\sum_i m_i z_i^2,\qquad I_c=\tfrac12\sum_i c_i z_i^2 .
\end{aligned}
$$

## `aqueous_molality_ph`

- Section: Electrolyte reference states and reported activities
- Status: Source equation
- Source: [IUPAC Gold Book, pH](https://goldbook.iupac.org/terms/view/P04524) and `molality_activity_conversion`
- Description: Model pH for the declared hydrogen cation in the EOS single-ion gauge with a pure water infinite-dilution reference and standard molality in mol/kg.
- Change note: A positive activity is required. The result depends on the single-ion convention.

$$
a_{\rm H^+}=\gamma_{\rm H^+}^{(m)}m_{\rm H^+}/m^\circ,\qquad
\mathrm{pH}=-\ln(a_{\rm H^+})/\ln(10).
$$

## `mean_ionic_activity_coefficient`

- Section: Electrolyte reference states and reported activities
- Status: Source equation
- Source: [Figiel2025], stoichiometric mean ionic activity definition
- Description: Stoichiometric mean ionic activity coefficient on the mole-fraction basis.
- Change note: Supports the one-formula-unit cation/anion topology.

$$
\ln\gamma_\pm^{(x)}
=\frac{\nu_+\ln\gamma_+^{(x)}+\nu_-\ln\gamma_-^{(x)}}
{\nu_++\nu_-}.
$$

## `mean_segment_count`

- Section: Density and packing
- Status: Source equation
- Source: [Gross2001], Appendix A mixture definition
- Description: Composition-averaged segment count.
- Change note: For ordinary chains each component owns one row. Group rows carry occurrence-weighted segment counts and parent component c.

$$
\overline{m}=\sum_\alpha x_{c(\alpha)}m_\alpha=\sum_i x_i m_i.
$$

## `molecular_segment_projection`

- Section: Parameter setup
- Status: Source equation
- Source: Sauer et al. (2014) group contributions and FeOs 0.10.3 gc_pcsaft/eos/parameter.rs, ADR 0016
- Description: Molecular dipole inputs from segment rows with at most one functional occurrence f per component.
- Change note: The dispersion scaling factor does not enter the projection. A component without a dipole contributes zero.

$$
m_i=\sum_{c(\alpha)=i}m_\alpha,\quad
\sigma_i^3=\frac{\sum_{c(\alpha)=i} m_\alpha\sigma_\alpha^3}{m_i},\quad
\epsilon_i=\frac{\sum_{c(\alpha)=i}m_\alpha\epsilon_\alpha}{m_i},\quad
\mu_i=\mu_f.
$$

## `mechanical_stability`

- Section: Density closure and mechanical domain
- Status: Source equation
- Source: Standard isothermal mechanical-stability criterion
- Description: Positive isothermal pressure slope required for a stable density root.
- Change note: Finite positive slope defines local mechanical stability; numerical conditioning is recorded separately.

$$
\left(\frac{\partial P}{\partial\rho_m}\right)_{T,\boldsymbol{x}}
=P_\rho>0.
$$

## `modified_fraction_chart`

- Section: Equilibrium
- Status: Exact derivation
- Source: [Pereira2012] composition chart extended to charged species per Perdomo et al. 2025 (Perdomo2025) Section 3
- Description: Modified mole fractions of a charged phase after eliminating one ion by electroneutrality; the modified fractions sum to one and the eliminated ion is reconstructed from the retained ones.
- Change note: Valid only where each retained factor is nonzero and the reconstructed composition is admissible. Other supports require another regular charge chart; no installed search is implied.

$$
\tilde{x}_i = f_i\,x_i,\qquad f_i = 1 - \frac{q_i}{q_e}\ (i \neq e),\qquad \sum_{i \neq e}\tilde{x}_i = 1,\qquad x_e = -\frac{1}{q_e}\sum_{i \neq e} q_i x_i,\qquad x_i = \frac{\tilde{x}_i}{f_i}.
$$

## `molality_activity_conversion`

- Section: Electrolyte reference states and reported activities
- Status: Source equation
- Source: [Figiel2025], mole-fraction to molality activity conversion
- Description: Convert the mean ionic coefficient to formula-unit molality; define total solute-species molality for a single solvent.
- Change note: Uses solvent molar mass in kilograms per mole. Each occupied non-solvent molecular or ionic species contributes once to q.

$$
\gamma_\pm^{(m)}=
\frac{\gamma_\pm^{(x)}}
{1+M_s q},\qquad q=m(\nu_++\nu_-)\ \text{for one binary salt}.
\qquad m_i=\frac{x_i}{x_s M_s},\quad q=\sum_{i\ne s}m_i,\quad D=M_s q.
$$

## `multiplier_potential_link`

- Section: Equilibrium
- Status: Exact derivation
- Source: [Pereira2012] Eq. 7 in the modified chart of Perdomo et al. 2025 (Perdomo2025)
- Description: Dimensional modified chemical potentials in J/mol are conjugate to modified fractions. Dimensionless dual multiplier alpha is their difference divided by RT; d is the dependent normalized coordinate.
- Change note: The regular chart and admissible composition are required. Dual multipliers are distinct from dimensional balance/charge multipliers and numerical optimizer multipliers.

$$
\tilde\mu_i=\frac{\mu_i-(z_i/z_e)\mu_e}{f_i},\qquad \sum_{i\ne e}\tilde\mu_i\tilde x_i=\sum_i\mu_i x_i,\qquad \alpha_k=\frac{\tilde\mu_k-\tilde\mu_d}{RT}.
$$

## `neutral_reference_stoichiometric_basis`

- Section: Native phase coordinates
- Status: Exact derivation
- Source: Exact charge-neutral basis from explicit stoichiometric declarations
- Description: Native standard-reference rows and log-fugacity contractions.
- Change note: Neutral-component unit rows and a spanning set of cation-anion formula rows are immutable for a resolved model.

$$
\boldsymbol{b}^{(s)}=\boldsymbol{e}_s,
\qquad
\boldsymbol{b}^{(+-)}=\nu_+\boldsymbol{e}_+
+\nu_-\boldsymbol{e}_-,
\qquad
c_r=\sum_i b_i^{(r)}\ln\phi_i^{\mathrm{ref}},
\qquad
\ln\phi_i^{\mathrm{ref}}=
\begin{cases}
\ln\phi_i(\boldsymbol{x}_{\mathrm{neutral}}), & z_i=0,\\
\ln\phi_i^\infty, & z_i\ne 0.
\end{cases}
$$

## `neutral_segment_diameter`

- Section: Parameter setup
- Status: Source equation
- Source: [Gross2001], Eq.~(A.9); for i in C, [Held2014] Eqs.~(21)--(22) and the text after them, [Uyan2015] Eqs.~(10)--(11)
- Description: Temperature-dependent hard-chain diameter for neutral segment rows and declared charged molecules. Grouped rows have constant sigma.
- Change note: Reconciled to the current neutral diameter branch. C is the set of ions declaring `fixed.charged_molecule_ion`. Held2014 and Uyan2015 obtain the fixed ion diameter 0.88 sigma from this equation with the like-ion dispersion energy set to zero; an ion that keeps its own like-pair well depth takes this equation with its own u_i (an inference from that derivation; the sources state only the zero-dispersion direction). Its u_i derivative is `packing_coefficient_parameter_derivative`'s neutral rule.

$$
d_i(T)=\sigma_i(T)\left[1-0.12\exp\left(-\frac{3(\epsilon_i/k_B)}{T}\right)\right],
\qquad z_i=0\ \text{or}\ i\in C.
$$

## `outer_approximation_bound`

- Section: Equilibrium
- Status: Source equation
- Source: [Pereira2012] problem OP; [Pereira2012] Section 2 after Mitsos and Barton 2007 (MitsosBarton2007)
- Description: Finite outer approximation of the semi-infinite dual: maximize a scalar bounded by every retained cut and by the feed free energy; the optimum is an upper bound on the dual value and its multipliers drive the next inner problem.
- Change note: Solved as a linear program over the retained set M; the feed cut has zero slope.

$$
\mathrm{UBD} = \max_{v,\boldsymbol\alpha}\ v\quad \text{s.t.}\quad v \le g(\tilde{\boldsymbol x}^{m}, v^{m}) + \boldsymbol\alpha\cdot(\tilde{\boldsymbol x}^{0} - \tilde{\boldsymbol x}^{m})\ \ \forall m \in \mathcal M,\qquad v \le g(\tilde{\boldsymbol x}^{0}, v^{0}).
$$

## `packing_coefficient_parameter_derivative`

- Section: Native phase coordinates
- Status: Exact derivation
- Source: Chain rule through the packing-fraction coordinate map; the packing fraction definition and the temperature-dependent segment diameter are registered under packing_fraction and the hard-sphere diameter entries
- Description: At fixed T, packing fraction and composition, differentiate c=(pi/6) N sum_i x_i m_i d_i cubed, where N=N_p N_A 10^-30 for phase amount N_p in mol and diameters in angstrom; c has cubic-metre units. The displayed partials specialize the neutral Gross diameter rule.
- Change note: For other diameter correlations or active coefficients differentiate their defining equation as well; these partials do not establish universal zero derivatives for additional families.

$$
\frac{\partial c}{\partial m_i}=\frac{\pi}{6}N x_i d_i^{3},\qquad \frac{\partial c}{\partial \sigma_i}=\frac{\pi}{6}N x_i m_i\,3d_i^{2}\frac{d_i}{\sigma_i},\qquad \frac{\partial c}{\partial(\varepsilon_i/k)}=\frac{\pi}{6}N x_i m_i\,3d_i^{2}\,\sigma_i\frac{0.36}{T}e^{-3\varepsilon_i/(kT)},\qquad \left.\frac{\partial v_p}{\partial\theta_k}\right|_{T,\eta_p,x_p}=\frac{1}{\eta_p}\frac{\partial c}{\partial\theta_k}
$$

## `packing_fraction`

- Section: Density and packing
- Status: Source equation
- Source: [Gross2001], Eq.~(A.8) at n=3
- Description: Packing fraction from molar density and segment geometry.
- Change note: Shared by Helmholtz evaluation and EOS domain owners.

$$
\eta=\zeta_3=\frac{\pi}{6}\rho_m N_A10^{-30}\sum_\alpha x_{c(\alpha)} m_\alpha d_\alpha^3.
$$

## `packing_fraction_coefficient`

- Section: Density and packing
- Status: Exact derivation
- Source: Exact specialization of Eq.~`packing_fraction`
- Description: Composition and temperature coefficient satisfying eta=rho_m c_eta.
- Change note: Accumulate rows by component for equilibrium volume coordinates and differentiate each row at fixed composition.

$$
c_\eta=\sum_i C_i,\qquad C_i=\frac{\pi}{6}N_A10^{-30}x_i\sum_{c(\alpha)=i}m_\alpha d_\alpha^3,
\qquad \partial_T c_\eta=\frac{\pi}{6}N_A10^{-30}\sum_\alpha x_{c(\alpha)}m_\alpha 3d_\alpha^2d'_\alpha.
$$

## `packing_moments`

- Section: Density and packing
- Status: Source equation
- Source: [Gross2001], Eq.~(A.8)
- Description: Segment-density moments used by hard-chain and association terms.
- Change note: Require finite positive density-independent moments of orders zero and three for signed group rows, including at the analytic vacuum.

$$
\zeta_n=\frac{\pi}{6}\widehat{\rho}\sum_\alpha x_{c(\alpha)} m_\alpha d_\alpha^n,
\qquad n=0,1,2,3.
$$

## `packing_volume_bounds`

- Section: Native phase coordinates
- Status: Exact derivation
- Source: Exact inversion of eta=c_eta/V_m
- Description: Molar-volume interval corresponding to caller-owned packing-fraction limits.
- Change note: The EOS owns c_eta while the caller owns eta_min and eta_max.

$$
V_{m,\min}=\frac{c_\eta(T,\boldsymbol{x})}{\eta_{\max}},
\qquad
V_{m,\max}=\frac{c_\eta(T,\boldsymbol{x})}{\eta_{\min}}.
$$

## `pair_parameter_temperature_law`

- Section: Parameter setup
- Status: Implementation convention
- Source: [Held2014], Tables 1--2; [Uyan2015], Eqs.~(26)--(27); [Bulow2021MDEA], Eq.~(26)
- Description: One declared temperature law for k_ij, l_ij, explicit association energy over k_B or volume, or a combining-rule volume correction; the family covers the cited affine, quadratic and cubic laws and the existing reciprocal-temperature term.
- Change note: Coefficients are active slots; T_r and the term powers are fixed declarations. Undeclared k_ij keeps `cross_dispersion_energy`'s constant and reciprocal-slope arithmetic.

$$
q(T)=\sum_{p=0}^{3}a_p\,(T-T_r)^p+s\left(\frac1T-\frac1{T_r}\right),\qquad T,\ T_r>0.
$$

## `partial_molar_enthalpy`

- Section: Thermodynamic properties
- Status: Exact derivation
- Source: Exact derivation from `pressure`, `residual_chemical_potential` and the T/V Hessian columns of State
- Description: Partial molar enthalpy of component i at fixed T and P on the supplied ideal thermochemistry basis.
- Change note: Computed only on request; availability of `partial_molar_volume` plus Available thermochemistry for the whole record. Component h_i^o comes from the existing interval selection and correlation owner at the record's standard pressure P^o. d_i is the fixed-P, fixed-x temperature derivative of ln phi_i. The x-weighted sum equals the total molar enthalpy.

$$
\bar h_i=h_i^\circ-RT^2d_i,\qquad d_i=\Phi_{n_iT}+\Phi_{n_iV}v_T+\frac{1}{T}-\frac{v_T}{v}.
$$

## `partial_molar_entropy`

- Section: Thermodynamic properties
- Status: Exact derivation
- Source: Exact derivation from `pressure`, `residual_chemical_potential` and the T/V Hessian columns of State
- Description: Partial molar entropy of component i at fixed T and P on the supplied ideal thermochemistry basis.
- Change note: Availability of `partial_molar_enthalpy`, and unavailable at x_i = 0, where ln x_i diverges. It keeps the same-density residual entropy of State; the x-weighted sum equals the total molar entropy.

$$
\bar s_i=s_i^\circ-RL_i-RTd_i,\qquad L_i=\ln\frac{x_i\rho_mRT}{P^\circ}+\Phi_{n_i}.
$$

## `partial_molar_calorics`

- Section: Thermodynamic properties
- Status: Exact derivation
- Source: Euler homogeneity of the extensive properties, `partial_molar_enthalpy` and `partial_molar_volume`
- Description: Partial molar internal energy in J/mol and heat capacities in J/(mol K), at fixed T and P with frozen chemistry.
- Change note: Evaluate frozen-composition Cv at each state's volume before differentiating in amounts. Combine each residual partial with its own ideal term. Require a positive mechanical slope, an admitted insertion and the species thermal interval. Individual ion entries use the EOS convention. Neutral combinations have physical meaning.

$$
\bar q_i=\left(\frac{\partial(Nq)}{\partial n_i}\right)_{T,P,n_{j\ne i}}
=q+D_xq[e_i-x],\quad q\in\{u,c_p,c_v\},\qquad
\bar u_i=\bar h_i-P\bar v_i,\qquad
\bar c_{p,i}=\left(\frac{\partial\bar h_i}{\partial T}\right)_{P,x}.
$$

## `partial_molar_volume`

- Section: Thermodynamic properties
- Status: Exact derivation
- Source: Exact derivation from `pressure`, `residual_chemical_potential` and the T/V Hessian columns of State
- Description: Partial molar volume of component i at fixed T and P, the amount derivative of extensive volume, evaluated at N = 1 mol.
- Change note: Computed only on request, in component order; unavailable for an IonicInsertion component or a nonpositive slope. A zero-fraction neutral species gives its finite insertion limit. For present ions only electroneutral combinations carry a physical claim.

$$
\bar v_i=-\frac{P_{n_i}}{P_V},\qquad P_{n_i}=RT\left(\frac{1}{V}-\Phi_{Vn_i}\right),\qquad P_V=-RT\left(\frac{1}{V^2}+\Phi_{VV}\right).
$$

## `phase_dimensionless_helmholtz`

- Section: Native phase coordinates
- Status: Exact derivation
- Source: Exact ideal-mixing plus residual Helmholtz construction
- Description: Dimensionless mechanical phase energy. Reference offsets are omitted only for mechanical/nonreactive differences where they cancel; reactive and total caloric calculations require the declared total phase energy.
- Change note: n_ref=1 mol and rho_ref=rho0=1 mol per cubic metre. Phi in mechanical derivative entries denotes this mechanical function.

$$
\Phi_{\mathrm{mech}}\equiv\frac{A_{\mathrm{mech}}}{RTn_{\mathrm{ref}}}=\sum_i\frac{n_i}{n_{\mathrm{ref}}}\left[\ln\frac{n_i/V}{\rho_0}-1\right]+\frac{n}{n_{\mathrm{ref}}}a^r(T,\rho_m,\boldsymbol x).
$$

## `phase_electroneutrality`

- Section: Equilibrium
- Status: Source equation
- Source: [Ascani2022] Eq. 5; Tsanas et al. 2019 Section 2.2.1 and 2022 Section 2.4 (Tsanas2019, Tsanas2022)
- Description: Per-phase electroneutrality for every ion-containing phase except one phase of nonzero amount; the omitted phase's neutrality follows from the balance rows and a neutral feed.
- Change note: One row fewer than the ion-containing phases; if every ion-containing phase is pinned at zero amount, all carry the row.

$$
\mathbf{z}\cdot\mathbf{x}_p=0\quad\text{for all ion-containing }p\text{ except one of nonzero amount}.
$$

## `phase_helmholtz_amount_volume`

- Section: Equilibrium
- Status: Exact derivation
- Source: [Gross2001] Appendix A with the ideal-gas mixing term
- Description: Mechanical phase energy contains ideal density/mixing and residual terms; total phase energy additionally contains the molar reference offset defined by ideal_gas_helmholtz.
- Change note: N_p is mol, V_p is cubic metres, rho0 is the fixed reference molar density. Missing reference thermochemistry does not define total calorics.

$$
\frac{A_{p,\mathrm{mech}}}{RT}=\sum_i n_{p,i}\left[\ln\frac{n_{p,i}}{V_p\rho_0}-1\right]+N_p a^r\left(T,\frac{N_p}{V_p},\frac{\boldsymbol n_p}{N_p}\right),\qquad A_{p,\mathrm{total}}=A_{p,\mathrm{mech}}+N_p a^{\circ}_{\mathrm{ref}}.
$$

## `phase_molar_density`

- Section: Native phase coordinates
- Status: Exact derivation
- Source: Exact extensive-to-intensive coordinate transformation
- Description: Phase molar density from total amount and extensive volume.
- Change note: Uses SI mole and cubic-metre coordinates.

$$
\rho_m=\frac{n}{V}.
$$

## `phase_mole_fraction`

- Section: Native phase coordinates
- Status: Exact derivation
- Source: Exact extensive-to-intensive coordinate transformation
- Description: Phase mole fractions from explicit component amounts.
- Change note: Requires positive total amount n and nonnegative component amounts. Positive individual amounts are required only for their logarithmic interior coordinates; insertion derivatives have separate domains.

$$
x_i=\frac{n_i}{n}.
$$

## `fluid_phase_fraction`

- Section: Equilibrium
- Status: Exact derivation
- Source: Fluid phase inventory and the quotient rule on the smooth branch of `implicit_sensitivity`
- Description: The dimensionless share of fluid phase $p$ uses the positive total moles of all fluid phases $\mathcal F$. Solid formula amounts are excluded. The component composition within a phase is given by `phase_mole_fraction`.
- Change note: All coefficients follow the solved phase amounts. A feed-relative pin $N_p=qN_{\rm feed}$ gives $\beta_p=q$ only when fluid moles equal feed moles or the pinned amount is zero.

$$
N_{\rm fluid}=\sum_{r\in\mathcal F}N_r,\qquad
\beta_p=\frac{N_p}{N_{\rm fluid}},\qquad
D\beta_p=\frac{DN_p-\beta_p\,DN_{\rm fluid}}{N_{\rm fluid}},\qquad
\sum_{p\in\mathcal F}\beta_p=1.
$$

## `phase_normalization`

- Section: Equilibrium
- Status: Implementation convention
- Source: Composition closure of every declared phase
- Description: Composition normalisation of every phase, free or pinned, so that the coordinates (N_p, x_p, V_p) are uniform and a pin removes exactly one variable.
- Change note: Replaces incipient_normalization, which named a row that is now universal.

$$
\sum_{i\in S_p}x_{p,i}=1\quad\text{for every phase }p.
$$

## `phase_packing_fraction`

- Section: Density and packing
- Status: Exact derivation
- Source: Exact extensive-coordinate form of Eq.~`packing_fraction`
- Description: Packing fraction in explicit component amounts and extensive volume.
- Change note: Mirrors the native phase-domain derivative owner.

$$
\eta(T,\boldsymbol{n},V)=
\frac{\pi}{6}\frac{N_A10^{-30}}{V}\sum_i n_i m_i d_i(T)^3.
$$

## `phase_packing_volume`

- Section: Equilibrium
- Status: Exact derivation
- Source: Packing-fraction definition, [Gross2001] Eq. (A.8)
- Description: Phase volume in cubic metres from amounts in mol, diameters in angstrom and dimensionless packing fraction.
- Change note: Includes molecule-per-mol and cubic-angstrom-to-cubic-metre conversion; matches phase_packing_fraction.

$$
V_p=\frac{\pi N_A10^{-30}}{6\eta_p}\sum_i n_{p,i}m_i d_i^3.
$$

## `phase_pressure`

- Section: Native phase coordinates
- Status: Exact derivation
- Source: Exact extensive Helmholtz derivative
- Description: Phase pressure from the volume gradient of the dimensionless phase Helmholtz function.
- Change note: Returned on the original pascal scale.

$$
P=-RTn_{\mathrm{ref}}
\left(\frac{\partial\Phi}{\partial V}\right)_{T,\boldsymbol{n}}.
$$

## `phase_support`

- Section: Equilibrium
- Status: Implementation convention
- Source: Declared phase support; structural, no source equation
- Description: A species outside a phase's declared support has zero amount in that phase; the coordinate is removed, not bounded.
- Change note: Structural row: it removes a variable rather than adding an equation, so it carries no multiplier and does not enter the count rule.

$$
n_{p,i}=0\quad\text{for }i\notin S_p\ \text{(the variable is absent)}.
$$

## `phase_total_amount`

- Section: Native phase coordinates
- Status: Exact derivation
- Source: Exact extensive-coordinate definition
- Description: Total phase amount from explicit component amounts.
- Change note: Shared by neutral and electrolyte phase blocks.

$$
n=\sum_i n_i.
$$

## `osmotic_pressure`

- Section: Electrolyte reference states and reported activities
- Status: Exact derivation
- Source: [IUPAC Gold Book O04344](https://goldbook.iupac.org/terms/view/O04344), solvent chemical potential equality and the isothermal identity $d\mu^*=v^*dp$.
- Description: Signed solution minus pure solvent pressure in Pa. The solution at $T,P,x$ and connected pure liquid at $T,p^*$ share a neutral solvent $s$ with $x_s>0$ and density standard $\rho_0=1$ mol/m³.
- Change note: The ideal standard cancels. The constant-volume estimate uses the pure molar volume at the solution pressure. It is exact only in the incompressible limit or at zero displacement. Both liquids require positive pressure and mechanical regularity. For linear directions $i,j$ in $(T,P,x,\theta)$ with active parameters $\theta$, partial subscripts on $G$ hold the displacement $d$ fixed unless marked $d$. Evaluate at $d=\Pi$.

$$
\begin{aligned}
L_{\mathrm{sol}} &= \ln(x_s\rho_{\mathrm{sol}}/\rho_0)+\mu_s^{r,\mathrm{sol}}/(RT),&
L^*(p)&=\ln(\rho^*(p)/\rho_0)+\mu_s^{r,*}(p)/(RT),\\
F(p^*)&=L^*(p^*)-L_{\mathrm{sol}}=0,&
\Pi&=P-p^*,\qquad F'(p)=v^*(p)/(RT)>0,\\
-RT\ln a_s &= RT F(P)=\int_{p^*}^{P}v^*(p)\,dp,&
\Pi_{\mathrm{cv}}&=-RT\rho^*(P)\ln a_s,\\
G(d)&=F(P-d), & G_d&=-v^*(P-d)/(RT),\\
\Pi_i&=-G_i/G_d,&
\Pi_{ij}&=-\frac{G_{ij}+G_{id}\Pi_j+G_{jd}\Pi_i+G_{dd}\Pi_i\Pi_j}{G_d},\\
|\Pi-\Pi_{\mathrm{cv}}|&\le
\frac{\Pi^2}{2v^*(P)}\sup_{p\text{ between }p^*\text{ and }P}|\partial_p v^*(p)|.
\end{aligned}
$$

## `mole_fraction_osmotic_coefficient`

- Section: Localized charge and solvent activity
- Status: Exact derivation
- Source: Ascani Part I (2024), Eq. 16 and practical_osmotic_coefficient
- Description: Dimensionless solvent activity coefficient quotient on the mole-fraction basis.
- Change note: Use the validated pure reference solvent w and log1p(D). Both quotients are unavailable for pure solvent and below the molality floor.

$$
D=\frac{\sum_{i\ne w}x_i}{x_w},\qquad OC_x=\frac{\ln a_w}{\ln x_w}=\Phi_m\frac{D}{\ln(1+D)}.
$$

## `practical_osmotic_coefficient`

- Section: Electrolyte reference states and reported activities
- Status: Source equation
- Source: [HamerWu1972], practical molal osmotic-coefficient definition; common-pressure identity from Eqs.~`log_fugacity_coefficient` and `pressure`
- Description: Dimensionless practical molal osmotic coefficient from pure-solvent-referenced solvent activity.
- Change note: One neutral solvent, evaluated at common prescribed T/P with the same parameters and permittivity model. The scalar residual chemical-potential difference uses the extensive Helmholtz Euler identity in extended precision, with Z=P/(RT rho). Subscripts f and p denote the finite solution and pure solvent, a^r is per mole, and the sum traverses occupied non-solvent species. For one salt, q=(nu_++nu_-)m. At q=0 activity is exactly one and Phi is undefined; below the total-species molality floor Phi is unavailable. The one-salt helper also retains its formula-molality floor. Liquid-side regularity is required; this does not establish global phase stability.

$$
\Phi=
-\frac{\ln a_s}
{M_s q},
\qquad
\ln a_s=\ln x_s+\ln\phi_s-\ln\phi_s^{\mathrm{pure}}
=\ln x_s+\frac{\mu_s^r-\mu_s^{r,\mathrm{pure}}}{RT}
+\ln\frac{\rho_m}{\rho_m^{\mathrm{pure}}}.
\qquad
\Delta\mu_s^r/(RT)=
\frac{a_f^r-a_p^r+\frac{P}{RT}(\rho_f^{-1}-\rho_p^{-1})
-\sum_{i\ne s}x_i[\mu_i^{r,f}/(RT)-\mu_s^{r,p}/(RT)]}{x_s}.
$$

## `pressure`

- Section: Thermodynamic properties
- Status: Source equation
- Source: [Gross2001], Eq.~(A.23)
- Description: EOS pressure from compressibility factor.
- Change note: Returns pressure in pascals on the SI molar-density basis.

$$
P=\rho_mRTZ.
$$

## `pressure_density_derivative`

- Section: Thermodynamic properties
- Status: Exact derivation
- Source: Exact derivative of Eq.~`pressure`
- Description: Isothermal pressure derivative used by density closure and stability checks.
- Change note: Transforms exact density partials without expanding the EOS derivative.

$$
\left(\frac{\partial P}{\partial\rho_m}\right)_{T,\boldsymbol{x}}
=RT\left(Z+\rho_mZ_\rho\right),
\qquad
Z_\rho=a_\rho+\rho_ma_{\rho\rho}.
$$

## `pressure_state_hessian`

- Section: Thermodynamic properties
- Status: Exact derivation
- Source: Differentiate Eq.~`pressure` with Eq.~`compressibility_factor`, at fixed composition and physical parameters
- Description: Pressure gradient and Hessian on the independent SI temperature/molar-density chart. Here a denotes dimensionless molar residual Helmholtz energy, r denotes molar density, and subscripts denote partial derivatives.
- Change note: Implemented for the bounded single-component neutral case by the Rust ASL pressure adapter using shared Helmholtz derivatives, and checked by a native property test and the adapter campaign. Association, electrolyte and active-parameter cases remain unavailable; broader use requires a smooth branch and complete implicit chains.

$$
\begin{aligned}
P_T &= R(r+r^2a_r)+RT r^2a_{Tr},\\
P_r &= RT(1+2ra_r+r^2a_{rr}),\\
P_{TT} &= 2Rr^2a_{Tr}+RT r^2a_{TTr},\\
P_{Tr} &= R(1+2ra_r+r^2a_{rr})+RT(2ra_{Tr}+r^2a_{Trr}),\\
P_{rr} &= RT(2a_r+4ra_{rr}+r^2a_{rrr}).
\end{aligned}
$$

## `pressure_equality`

- Section: Equilibrium
- Status: Source equation
- Source: [Pereira2012] Eq. 8; [Gross2001] Eq. (A.23)
- Description: Stationarity in phase volume: every EOS phase is at the system pressure.
- Change note: A stationarity row of the same minimization.

$$
-\frac{\partial A_p}{\partial V_p}=P.
$$

## `prescribed_liquid_composition`

- Section: Equilibrium
- Status: Implementation convention
- Source: Fixed tie-line endpoint composition in the declared equilibrium formulation
- Description: One affine logarithmic pin per supported species of the first liquid.
- Change note: The supplied composition satisfies normalization and electroneutrality at admission. During final polish, the prescribed coordinates are substituted exactly.

$$
\ln x_{a,i}-\ln x^*_{a,i}=0,\quad i\in S_a.
$$

## `pure_active_parameter_mapping`

- Section: Native phase coordinates
- Status: Implementation convention
- Source: EOS parameterized pure-phase coordinate convention
- Description: Construct the pure nonassociating model from active m, sigma, and epsilon-over-k coordinates.
- Change note: No generic mutable parameter overlay is introduced.

$$
\boldsymbol{\theta}_{\mathrm{pure}}
=\left(m,\sigma,\epsilon/k_B\right),
\qquad
\boldsymbol{k}=\boldsymbol{l}=(0).
$$

## `quadrupolar_helmholtz`

- Section: Contribution intermediates / Quadrupole-quadrupole
- Status: Source equation
- Source: [Gross2005], Eq.~(8)
- Description: Optional third-order Padé quadrupole-quadrupole Helmholtz contribution; zero when every quadrupolar species is absent.
- Change note: Admitted as an opt-in family by ADR 0014; it shares the dipole's Padé form and J integrals.

$$
a^{qq}=\frac{A_2^2}{A_2-A_3}\quad(A_2\ne A_3),\qquad a^{qq}=0\ \text{on absent support}.
$$

## `quadrupolar_second_order`

- Section: Contribution intermediates / Quadrupole-quadrupole
- Status: Exact derivation
- Source: [Gross2005], Eq.~(9) with $q_i=(\epsilon_i/kT)n_{Q,i}Q_i^{*2}$
- Description: Second-order quadrupole-quadrupole perturbation term before an optional `multipole_pair_modifier`.
- Change note: The reduced moment $q_i=n_{Q,i}Q_i^2/(4\pi\varepsilon_0kTm_i\sigma_i^5)$ absorbs $\epsilon_i$.

$$
A_2=-\frac{9\pi}{16}\widehat{\rho}\sum_i\sum_j x_ix_j\frac{\sigma_i^5\sigma_j^5}{\sigma_{ij}^7}q_iq_jJ_{2,ij}.
$$

## `quadrupolar_third_order`

- Section: Contribution intermediates / Quadrupole-quadrupole
- Status: Exact derivation
- Source: [Gross2005], Eq.~(10) with the same $q_i$ and $J_{3,ij}=0$ (Eq.~(14))
- Description: Third-order quadrupole-quadrupole perturbation term.
- Change note: $(4\pi^2/3)(3/4)^3=9\pi^2/16$; the sign is positive, as in Eq.~(A11).

$$
A_3=\frac{9\pi^2}{16}\widehat{\rho}^{\,2}\sum_i\sum_j\sum_k x_ix_jx_k
\frac{\sigma_i^5\sigma_j^5\sigma_k^5}{\sigma_{ij}^3\sigma_{ik}^3\sigma_{jk}^3}q_iq_jq_kJ_{3,ijk}.
$$

## `reaction_affinity`

- Section: Equilibrium
- Status: Exact derivation
- Source: Consequence of chemical_potential_stationarity with $\mathbf{B}\boldsymbol\nu=0$
- Description: Vanishing affinity for every reaction in the nullspace of the balance matrix.
- Change note: A problem with B = I has no affinity row.

$$
\sum_i\nu_i\,\mu_{p,i}=\boldsymbol\lambda\cdot(\mathbf{B}\boldsymbol\nu)+\varphi_p\,(\boldsymbol z\cdot\boldsymbol\nu)=0.
$$

## `reaction_activity_quotient`

- Section: Equilibrium / Reaction standard states
- Status: Exact derivation
- Source: Chemical-potential definition on one declared standard-state basis
- Description: Products-positive reaction quotient from dimensionless activities on one identified basis. Activities and the equilibrium constant must use the same basis. On the pressure basis the activities are fugacity ratios $f_i/P^\circ$ at a declared standard pressure; $f_i=x_i\rho RT\exp(\mu^{\mathrm{res}}_i/RT)$ gives $\ln Q_P=\ln Q_\rho+\Delta\nu\ln(RT/P^\circ)$ with $\Delta\nu=\sum_i\nu_i$, equal to $\ln K_P$ at equilibrium by standard_pressure_density_conversion. A present pure solid has activity one on its pure-solid standard state (solid_standard_gibbs).
- Change note: Zero activities may have limiting values, but logarithmic insertion derivatives are not implied. The pressure-basis quotient's first actions are partial derivatives at the phase state along $T$, $P$ and $\mathbf e_j-\mathbf x$, from the exact log-fugacity actions.

$$
\mu_i=\mu_i^{\circ,b}+RT\ln a_i^{b},\qquad
\ln Q_b=\sum_i\nu_i\ln a_i^{b},\qquad
\ln K_b=-\frac{\sum_i\nu_i\mu_i^{\circ,b}}{RT},\qquad
\ln Q_P=\sum_i\nu_i\ln\frac{f_i}{P^\circ}.
$$

## `reaction_driving_force`

- Section: Equilibrium / Reaction standard states
- Status: Exact derivation
- Source: Products-positive chemical potentials in `reaction_activity_quotient`
- Description: Forward reaction affinity in J/mol-reaction for a balanced direction on an independent phase snapshot. The standard target t and quotient use the same basis.
- Change note: Convert a referenced law to the density standard once through `neutral_reaction_reference_transfer`. A positive value drives products.

$$
t=-RT\ln K,\qquad A=-t-RT\ln Q=RT\ln(K/Q).
$$

## `phase_transfer_driving_force`

- Section: Equilibrium / Reaction standard states
- Status: Exact derivation
- Source: Difference of chemical potentials on the shared EOS density standard in `reaction_activity_quotient`
- Description: Driving force in J/mol of the declared neutral transfer from donor d to receiver r at common T and separate pressures and compositions.
- Change note: Independent single-ion gauge shifts cancel in each phase. Charged transport requires an electrical potential difference outside this convention.

$$
A_{d\to r}=\nu^\mathsf{T}(\mu^d-\mu^r)
=RT\sum_i\nu_i(\ln a_i^d-\ln a_i^r),\qquad z^\mathsf{T}\nu=0.
$$

## `ideal_mole_fraction_reaction`

- Section: Equilibrium / Reaction standard states
- Status: Source equation
- Source: Nasrifar and Tafazzol (2010), DOI 10.1021/ie901181n, Eq. (11), Table 1 and section 6, pp.7621,7627; ideal activity assumption
- Description: Dimensionless mole-fraction activities with standard fraction one; positive products stoichiometry and caller-declared constants on the ideal-mole-fraction basis. Pressure does not enter these liquid chemistry rows.
- Change note: Specializes reaction_activity_quotient. ReactionLogPolynomial owns the temperature law; its finite positive logarithm reference is independent of its evaluation interval. No EOS density or infinite-dilution correction applies.

$$
a_i=x_i=\frac{n_i}{N},\quad N=\sum_i n_i,\qquad
F_r=\sum_i\nu_{ir}\ln x_i-\ln K_r^x(T)=0.
$$

## `ideal_molarity_reaction`

- Section: Equilibrium / Reaction standard states
- Status: Exact derivation
- Source: IAPWS TGD9-18, Table 2, p.15, 25 °C concentration constants; reaction_activity_quotient and ideal_reaction_amount_coordinates
- Description: Fixed declared solution volume V in m³ and absolute amounts in mol, with standard concentration c° = 1000 mol/m³. A declared neutral solvent has unit activity; no identifier selects this exception.
- Change note: Products-positive stoichiometry. The formal proton convention H3O+ = H+ + H2O with unit water activity preserves the numerical source constants. This is ideal concentration chemistry, without EOS density closure or real-solution validation.

$$
a_i^c=\frac{n_i}{V c^\circ},\quad a_s^c=1\text{ for a declared unit-activity solvent},\qquad
F_r=\sum_i\nu_{ir}\ln a_i^c-\ln K_r^c(T)=0,\quad c^\circ=1000\ \mathrm{mol\,m^{-3}}.
\qquad m_s=0,\quad m_i=1\ (i\ne s),\qquad
\ln a_i^c=m_i[y_i+\ln(N_{\rm ref}/\mathrm{mol})-\ln(Vc^\circ/\mathrm{mol})],\qquad
\partial_j F_r=\nu_{jr}m_j,\quad\partial_{jk}F_r=0.
$$

## `ideal_reaction_amount_coordinates`

- Section: Equilibrium / Amount coordinates
- Status: Exact derivation
- Source: ideal_mole_fraction_reaction, ideal_molarity_reaction and material_balance; logarithm and exponential chain rules
- Description: Log amounts on either ideal activity basis, scaled by positive feed mol, with independent conserved null-space rows. There are s coordinates and r+(s-r) equations; charge conservation follows from the neutral feed and charge-conserving reactions.
- Change note: The feasibility objective is zero. No density, phase-amount, normalization or balance-dual coordinate is added. The Rust kernel differentiates the same row expression for the equilibrium driver and exact-Jacobian polish.

$$
y_i=\ln(n_i/N_{\rm ref}),\quad N_{\rm ref}=N_{\rm feed},\quad
\ln x_i=y_i-\operatorname{logsumexp}_j y_j,\qquad
C_a=\sum_i B_{ai}e^{y_i}-b_a/N_{\rm ref},\quad B\nu=0,\quad b=Bn^0,
\qquad
\partial_j F_r=\nu_{jr}-\Delta\nu_r x_j,\quad
\partial_{jk}F_r=-\Delta\nu_r(\delta_{jk}x_j-x_jx_k),\quad
\partial_j C_a=B_{aj}e^{y_j},\quad\partial_{jk}C_a=\delta_{jk}B_{aj}e^{y_j}.
$$

## `mdea_reaction_conserved_amounts`

- Section: Equilibrium / Reaction inventories
- Status: Exact derivation
- Source: Null space of Nasrifar and Tafazzol (2010), Eqs. (1)-(6), p.7621; hydronium stoichiometry
- Description: Physical inventory checks for the caller-declared aqueous MDEA/CO2/H2S example. The Engine computes a general null-space basis, independent of these example species names.
- Change note: Water equivalent includes hydronium. The paper's printed Eq. (12) omits it and does not conserve R1; these conserved equations do not reproduce that printed balance.

$$
W=n_w+n_{OH^-}+n_{H_3O^+}+n_{HCO_3^-}+n_{CO_3^{2-}},\quad
M=n_{MDEA}+n_{MDEAH^+},\quad C=n_{CO_2}+n_{HCO_3^-}+n_{CO_3^{2-}},\quad
S=n_{H_2S}+n_{HS^-}+n_{S^{2-}},\quad
Z=n_{H_3O^+}+n_{MDEAH^+}-n_{OH^-}-n_{HCO_3^-}-2n_{CO_3^{2-}}-n_{HS^-}-2n_{S^{2-}}.
$$

## `reaction_standard_state_conversion`

- Section: Equilibrium / Reaction standard states
- Status: Exact derivation
- Source: Invariance of chemical potential under a declared standard-state change
- Description: Convert a reaction constant only from explicit per-species standard chemical-potential offsets. Units alone do not define a conversion.
- Change note: Mole-fraction uses explicit dimensionless standard fraction one; molarity and molality require explicit positive standard concentration or molality and the matching coefficient/reference path.

$$
\ln K_c=\ln K_b+\frac{1}{RT}\sum_i\nu_i\left(\mu_i^{\circ,b}-\mu_i^{\circ,c}\right).
$$

## `reaction_standard_state_polynomial_image`

- Section: Equilibrium / Reaction standard states
- Status: Exact derivation
- Source: Integration of $\Delta c_p(T)=\Delta c_{p,0}+\Delta c_p'(T-T_0)$ into Eq.~`reaction_standard_state_conversion`
- Description: A standard-state change whose old-minus-new reaction enthalpy, entropy, heat capacity and heat-capacity slope are known at $T_0$ shifts $\ln K$ by a member of the `reaction_constant_ln_polynomial` family, so one correlation form carries the change exactly through every temperature derivative. Zero heat-capacity terms give the constant-enthalpy shift.
- Change note: Its implementation replaces the former constant-enthalpy point-conversion routine; the general identity in `reaction_standard_state_conversion` remains its source. The reference-state pressure path is not part of this identity; a fixed-pressure or system-pressure reference chain contributes separately.

$$
\frac{\Delta g(T)}{RT}=\frac{C_0}{T}+C_1+C_2\ln\frac{T}{T_0}+C_3T,\qquad
C_0=\frac{\Delta h_0-\Delta c_{p,0}T_0+\tfrac12\Delta c_p'T_0^2}{R},\quad
C_1=\frac{\Delta c_{p,0}-\Delta s_0}{R},\quad
C_2=\frac{\Delta c_p'T_0-\Delta c_{p,0}}{R},\quad
C_3=-\frac{\Delta c_p'}{2R},\\
\delta L'=-\frac{\Delta h(T)}{RT^2},\qquad
\delta L''=\frac{2\Delta h(T)}{RT^3}-\frac{\Delta c_p(T)}{RT^2},\qquad
\delta L'''=-\frac{6\Delta h(T)}{RT^4}+\frac{4\Delta c_p(T)}{RT^3}-\frac{\Delta c_p'}{RT^2}.
$$

## `reaction_constant_ln_polynomial`

- Section: Equilibrium / Reaction standard states
- Status: Bounded empirical relation
- Source: Austgen, Rochelle, Peng and Chen 1989, Ind. Eng. Chem. Res. 28, 1060, ln K(T); Parkhurst and Appelo (2013), USGS Techniques and Methods 6-A43, SOLUTION_SPECIES, printed p.200, analytical expression (https://doi.org/10.3133/tm6A43).
- Description: Temperature correlation of a reaction equilibrium constant on its declared standard state, with its analytic temperature derivative, which is the van 't Hoff reaction enthalpy on that standard state divided by RT²; valid on the declared temperature domain only.
- Change note: $T_{ref}>0$ is explicit. A legacy $c\ln(T/(1\,\mathrm K))$ coefficient is normalized without changing values by replacing $a_{old}$ with $a=a_{old}+c\ln(T_{ref}/(1\,\mathrm K))$. Standard-state quantities are held fixed in the displayed derivative; temperature-dependent reference conversions contribute separately. Engine fitting admits stored natural-log coefficients through `reaction_constant_coordinate_derivative`, at first order for state actions and for referenced finite-addition enthalpy actions at fixed temperature. Heat-capacity coefficient actions, coefficient Hessians and referenced free-temperature fitting are not implied; parameter adoption remains application-owned. Coefficients $(a,b,c,d,e,f)$ have units $(1,\mathrm K,1,\mathrm K^{-1},\mathrm K^2,\mathrm K^{-2})$; temperatures are in kelvin and $K$ is dimensionless on its declared source activity standard. All coefficients are finite and $0<T_{min}\le T\le T_{max}$; the interval is inclusive. The two added coefficients default to zero and remain fixed during fitting. PHREEQC's $\log_{10}K=A_1+A_2T+A_3/T+A_4\log_{10}[T/(1\,\mathrm K)]+A_5/T^2+A_6T^2$ maps, for the same reaction direction and source standard, by the displayed coefficient conversion.

$$
\begin{gathered}
L(T)\equiv\ln K=a+\frac bT+c\ln\frac{T}{T_{ref}}+dT+\frac e{T^2}+fT^2,\qquad \Delta_r h^{\circ}=RT^2 L'(T),\\
L'=-\frac b{T^2}+\frac cT+d-\frac{2e}{T^3}+2fT,\qquad L''=\frac{2b}{T^3}-\frac c{T^2}+\frac{6e}{T^4}+2f,\qquad L'''=-\frac{6b}{T^4}+\frac{2c}{T^3}-\frac{24e}{T^5},\\
a=\ln(10)A_1+A_4\ln[T_{ref}/(1\,\mathrm K)],\quad b=\ln(10)A_3,\quad c=A_4,\quad d=\ln(10)A_2,\quad e=\ln(10)A_5,\quad f=\ln(10)A_6.
\end{gathered}
$$

## `regression_cell_potential`

- Section: Regression / Observations
- Status: Source equation
- Source: Nernst equation for the declared cell reaction, with the natural-log correlation `reaction_constant_ln_polynomial` and the solved liquid activity conventions.
- Description: Cell voltage on a reference gas fugacity basis for the reaction written as a reduction at the right-hand electrode.
- Change note: The mole-based gas constant $R$ and Faraday constant $F$ give volts, with $n>0$ electrons and all activities dimensionless. The calibration law uses coefficients A through D and enters only the observation. Ion activities use the molal infinite-dilution standard and solvent activity uses the pure liquid standard. The weighted charge sum must vanish so the single-ion convention cancels. Normalize measurements to the reference gas fugacity before fitting. For a hydrogen electrode with the stated sign convention, use $E_{\mathrm{meas}}-(RT/2F)\ln(f_{\mathrm{H}_2}/f^\circ)$.

$$
E^\circ(T)=\frac{RT}{nF}\ln K_{\mathrm{cal}}(T),\qquad
E=\frac{RT}{nF}\left[\ln K_{\mathrm{cal}}(T)-\sum_k \nu_k\ln a_k\right],
\qquad \sum_k\nu_k z_k=0.
$$

## `reaction_constant_coordinate_derivative`

- Section: Equilibrium / Reaction standard states
- Status: Exact derivation
- Source: Chain rule for `reaction_constant_ln_polynomial`, the minimum-norm standard state in `chemical_potential_stationarity`, and `implicit_sensitivity`
- Description: A fitted source-basis coefficient changes its density-basis reaction target by the same basis function. The source molality scale and reference contraction have no reaction-coefficient dependence. The minimum-norm image supplies chemical-row derivatives, and the existing defining Jacobian supplies the solved-state derivative.
- Change note: Coefficients a, b, c, d have units 1, K, 1, K⁻¹, with explicit positive Tref. Scalar ln K admits only a with basis 1. Evaluate the coefficient law at the path temperature T(t) for state actions, including its free-temperature chain. For referenced enthalpy actions at fixed temperature, coefficient directions also change the source temperature slope by $\phi_k'(T)$ and the reaction enthalpy by $RT^2\phi_k'(T)$. The bounded caloric actions consume the same analytic thermal coefficient terms; outer coefficient Hessians remain outside this consumer set. Source/reference declarations and non-fitted coefficients remain fixed. The stoichiometric matrix N has reactions as rows and species as columns. The constant source reaction-enthalpy shift $h$ (J/mol) at a fixed declared pivot $T_p$ is one derived coefficient direction, preserving the supplied correlation. The existing coefficient chain consumes the combined direction $\mathbf w$. For the `reaction_constant_log10_reciprocal` view, a native law with $c=e=f=0$ replays as $(A,B,C)=-(b,a,d)/\ln 10$; source metadata remains caller-owned.

$$
\phi_k(T)=\left(1,\frac1T,\ln\frac{T}{T_{ref}},T\right)_k,
\qquad
\frac{\partial\ln K_{\rho,r}}{\partial\theta_{r,k}}=\phi_k(T),
\qquad
\frac{d}{dT}\frac{\partial\ln K_{src,r}}{\partial\theta_{r,k}}=\phi'_k(T)=\left(0,-\frac1{T^2},\frac1T,1\right)_k,
\qquad
\frac{\partial\Delta_r h_\rho}{\partial\theta_{r,k}}=RT^2\phi'_k(T)=(0,-R,RT,RT^2)_k,
\qquad
\frac{\partial s_i}{\partial\theta_{r,k}}=-\big(N^+\big)_{ir}\phi_k(T),
\qquad
\frac{d\mathbf y}{d\theta_{r,k}}=-\mathbf F_{\mathbf y}^{-1}\mathbf F_{\theta_{r,k}},
\quad \mathbf F_{\theta_{r,k}}=\text{chemical rows only},
\qquad
\frac{\partial(a,b,c,d)}{\partial h}=\mathbf w=
\left(\frac{1}{RT_p},-\frac1R,0,0\right),\qquad
\delta\ln K=\frac hR\left(\frac1{T_p}-\frac1T\right),\qquad
\frac{\partial\Delta_r h^\circ}{\partial h}=1,\qquad
\delta\frac{d\ln K}{d(1/T)}=-\frac hR.
$$

## `source_log_equilibrium_constant_observation`

- Section: Parameter regression / Reaction observations
- Status: Exact derivation
- Source: `reaction_constant_ln_polynomial` (Austgen et al. 1989, ln K(T) correlation)
- Description: A direct observation is the named reaction's declared source-basis natural-log equilibrium constant at fixed positive temperature. It does not contain the EOS reference contraction or an equilibrium-state derivative.
- Change note: Fixed source declarations and Tref; a/b/c/d units are 1, K, 1, K⁻¹. Scalar K admits ln K with the a basis only. Reuse named-coordinate tying and rejection of fixed thermochemistry, affinity targets and dependent sets. Only Difference residuals are admitted. An absolute ln K uncertainty σ uses scale=1 and weight=σ⁻²; a chosen nondimensionalization scale requires the corresponding weight transformation. Covariance retains ALG-FIT's local rank/bound/error assumptions.

$$
y_r(T)=\ln K_{src,r}(T)=a_r+\frac{b_r}{T}+c_r\ln\frac{T}{T_{ref,r}}+d_rT,
\qquad
\frac{\partial y_r}{\partial\theta_{s,k}}=\delta_{rs}\left(1,\frac1T,\ln\frac{T}{T_{ref,r}},T\right)_k,
\qquad
\frac{\partial y_r}{\partial\theta_{EOS}}=0,
\qquad r_i=\frac{y_i-y_{obs,i}}{scale_i}.
$$

## `reaction_constant_log10_reciprocal`

- Section: Equilibrium / Reaction standard states
- Status: Bounded empirical relation
- Source: The −log10 K = a/T + b + cT form as recorded for MEA reaction R5 in the MEA-Thermodynamics source specification (Aroua 1999, Tong 2012)
- Description: Temperature correlation of a reaction equilibrium constant in decadic-logarithm form, converted to the natural logarithm, with its analytic temperature derivative; fitting uses the explicitly converted native coefficients; valid on the declared temperature domain only.
- Change note: The three-coefficient view requires native $c=e=f=0$; otherwise it is refused. Source notation ln(T) means ln(T/(1 K)); coefficients use the numerical Kelvin convention. Standard-state quantities are held fixed in the displayed derivative; temperature-dependent reference conversions contribute separately. Engine fitting admits stored natural-log coefficients through `reaction_constant_coordinate_derivative`, at first order only; parameter adoption remains application-owned.

$$
-\log_{10}K=\frac{a}{T}+b+cT,\qquad \ln K=-\ln 10\left(\frac{a}{T}+b+cT\right),\qquad \frac{d\ln K}{dT}=\ln 10\left(\frac{a}{T^2}-c\right)
$$

## `reduced_hessian_stability`

- Section: Equilibrium
- Status: Exact derivation
- Source: Second-order sufficient condition for a constrained local minimum
- Description: Reduced Lagrangian Hessian over the constraint nullspace is positive definite.
- Change note: Sufficient strict local minimum condition at a regular stationary point; neither necessary in degenerate cases nor a global certificate.

$$
\mathbf{Z}^{\mathsf T}\,\nabla^{2}\mathcal{L}\,\mathbf{Z}\succ 0.
$$

## `neutral_reaction_reference_transfer`

- Section: Equilibrium / Reaction standard states
- Status: Exact derivation
- Source: Chemical-potential equality on the density standard and the dilute molality-to-mole-fraction identity
- Description: Charge-neutral reaction contraction with a declared neutral solvent and optional per-species pure-liquid, pure-vapor or infinite-dilution references. Products have positive stoichiometry; solvent molar mass is in kg/mol and the molality standard in mol/kg. The source basis is explicit.
- Change note: The solvent standard uses the exact ion-free liquid state. Pure overrides require neutral species and a positive-slope root on the declared side of the pure isotherm's mechanical loop; a single root with no sampled loop serves either branch. Infinite-dilution species use `infinite_dilution_reference` at the same source pressure. Every returned T/P/parameter column differentiates that reference, with independent numerical availability. Nondefault mixed common-molality declarations are refused. Uyan (2015), Eqs. 22–23, specify pure water and solute infinite dilution; the historical CO2 vapor selection at e12a5ff8 is not an unambiguous paper attribution. Per-species activities use raw mole fractions; uniform common molality retains A_r. Declarations are fixed under system composition actions. Fixed-source system-pressure derivatives are exact zeros. Ionic references qualify charge-neutral contractions, without an absolute single-ion standard.

$$
\Lambda_i^\rho=\ln(\rho/\rho_0)+\mu_i^{res}/(RT)
=\ln\phi_i+\ln(P/(RT\rho_0)),\quad
L_i^{b_i}=\begin{cases}
\Lambda_i^\rho(T,P_{src},\mathbf e_i;\mathrm{liquid}),&b_i=\mathrm{pure\ liquid},\\
\Lambda_i^\rho(T,P_{src},\mathbf e_i;\mathrm{vapor}),&b_i=\mathrm{pure\ gas},\\
\lim_{m\to0}\Lambda_i^\rho(T,P_{src},\mathbf x^s(m);\mathrm{liquid}),&b_i=\mathrm{infinite\ dilution},
\end{cases}\\
\mu_i^{\circ,b}=g_i^\rho+RT L_i^{b_i},\qquad
\ln a_i^b=\ln x_i+\Lambda_i^\rho-L_i^{b_i},\qquad
C_r^b=\sum_i\nu_{ri}L_i^{b_i},\quad \sum_i\nu_{ri}z_i=0,\\
\delta_i=L_i^{c_i}-L_i^{b_i},\qquad
\ln K_{c,r}=\ln K_{b,r}-\sum_i\nu_{ri}\delta_i,\qquad
\ln K_{c,r}+C_r^c=\ln K_{b,r}+C_r^b,\\
A_r=\left(\sum_{i\ne s}\nu_{ri}\right)\ln(M_s m^\circ),\qquad
\ln K_{\rho,r}=\begin{cases}
\ln K_{m,r}+A_r+C_r^b,&\text{common molality source},\\
\ln K_{x,r}+C_r^b,&\text{raw mole-fraction source},
\end{cases}\\
n_s=1/M_s,\quad n_i=m r_i\ (i\ne s),\quad \sum_i z_i r_i=0,\quad
\mathbf x^s(0)=\mathbf e_s,\\
\left.\partial_T L_i\right|_{P_{src}}=-\frac{h_i^{res}+RT}{RT^2},\qquad \partial_{P_{src}}L_i=\frac{v_i}{RT}\quad\text{(pure neutral species)},\\
L_i-\ln[P_{src}/(RT\rho_0)]\to0,\quad T L_{i,T}+1\to0,\quad P_{src}L_{i,P}-1\to0\quad(P_{src}\to0,\mathrm{pure\ gas}),\\
C_r^{(k)}=C_r(m_k),\quad m_k\in\{10^{-10},10^{-12},10^{-14}\}\ \text{(rung calculations)},\\
\widehat C_r=\frac{10\,C_r(10^{-14})-C_r(10^{-12})}{9},\qquad
\widehat C_r^{-}=\frac{10\,C_r(10^{-12})-C_r(10^{-10})}{9},\qquad
|\widehat C_r-\widehat C_r^{-}|\le 5\times10^{-5},\\
D=\partial_T^a\partial_{P_{src}}^b\partial_\theta^p C_r(T,P_{src};\mathbf x^s(0)).
$$

## `neutral_reaction_reference_pressure_jet`

- Section: Equilibrium / Reaction standard states
- Status: Exact derivation
- Source: Implicit differentiation of the pressure closure and the neutral reaction reference contraction at fixed temperature and composition
- Description: First and second source-pressure derivatives of the analytic solvent-limit contraction. The extensive regular residual potential is psi=Ares/(RT), at N=1 mol and V=1/rho_s; its single ionic insertion includes Born and the zero Debye–Hückel limit. DeltaNu is the stoichiometric mole change.
- Change note: Derivatives follow the same regular positive-slope density branch as the value. A reference at fixed source pressure has zero derivatives with respect to system pressure. E2 and E3 provide the displayed single-state partials; for mixed references, sum the masked dilution contribution and each selected pure-state contribution through `reference_single_insertion_taylor`. No runtime finite differences are used. Higher source-pressure derivatives are supplied by `reference_mixed_temperature_pressure_derivatives` in Properties; downstream use is separately qualified. The first temperature and parameter derivatives are `standard_state_transfer_temperature_derivative` and `standard_state_transfer_parameter_derivative`, and the mixed temperature-pressure derivative is `standard_state_transfer_temperature_pressure_derivative`.

$$
C=-\Delta\nu\ln(V\rho_0)+\sum_i\nu_i\psi_{n_i},\qquad
p_V=RT(-V^{-2}-\psi_{VV}),\quad p_{VV}=RT(2V^{-3}-\psi_{VVV}),\\
C_V=-\Delta\nu/V+\sum_i\nu_i\psi_{n_iV},\qquad
C_{VV}=\Delta\nu/V^2+\sum_i\nu_i\psi_{n_iVV},\\
C_P=\frac{C_V}{p_V},\qquad
C_{PP}=\frac{C_{VV}}{p_V^2}-\frac{C_Vp_{VV}}{p_V^3},\qquad
g_P=-RT C_P,\quad g_{PP}=-RT C_{PP}.
$$

## `speed_of_sound`

- Section: Thermodynamic properties
- Status: Exact derivation
- Source: Exact derivation from `pressure`, `residual_chemical_potential` and the T/V Hessian columns of State
- Description: Thermodynamic speed of sound in m/s: the composition-frozen acoustic limit without transport, chemical relaxation or phase redistribution.
- Change note: State and pressure-closed regression require `isentropic_compressibility`, plus a positive molar mass for every occupied species. M is in kg/mol; zero-fraction species do not contribute.

$$
w=\frac{1}{\sqrt{\rho_m M\kappa_S}}=\sqrt{\frac{c_p}{c_v}\frac{P_\rho}{M}},\qquad M=\sum_i x_iM_i.
$$

## `standard_state_transfer_temperature_derivative`

- Section: Equilibrium / Reaction standard states
- Status: Exact derivation
- Source: Implicit differentiation of the pressure closure at the fixed ion-free solvent composition of the neutral reaction reference; Lambda = ln phi + ln(P/(RT rho0)) and RT^2 d ln phi_i/dT|_P = -hbar_i^res
- Description: First temperature derivative at fixed reference pressure of the returned reference limit and of the density-basis equilibrium constant. psi=Ares/(RT) is evaluated at N=1 mol and V=1/rho, and the source basis term A is temperature independent. The target is transported as s=-ln K_rho, whose slope maps to species through the same minimum-norm owner as its value.
- Change note: Differentiate the returned solvent insertion with `reference_single_insertion_taylor`, retaining the implicit density and site chains. No finite dilution or terminal-change criterion is evaluated. A system-pressure row combines this slope with the pressure jet. The second T derivative and active-parameter derivatives have their own requested columns.

$$
p_T=R(V^{-1}-\psi_V)-RT\psi_{VT},\quad V_T=-p_T/p_V,\\
\left.\frac{dC}{dT}\right|_P=\sum_i\nu_i\psi_{n_iT}+C_VV_T,\qquad
RT^2\left.\frac{dC}{dT}\right|_P=-\sum_i\nu_i\left(\bar h_i^{res}+RT\right),\\
\frac{d\ln K_\rho}{dT}=\frac{d\ln K_{src}}{dT}+\left.\frac{dC}{dT}\right|_P,\qquad
\Delta h_\rho=\Delta h_{src}+RT^2\left.\frac{dC}{dT}\right|_P,\qquad
s_r'=-\frac{d\ln K_{\rho,r}}{dT}.
$$

## `standard_state_transfer_parameter_derivative`

- Section: Equilibrium / Reaction standard states
- Status: Exact derivation
- Source: Implicit differentiation of the pressure closure in an active EOS coordinate at fixed temperature, reference pressure and ion-free solvent composition of the neutral reaction reference
- Description: First and mixed second derivatives in active EOS parameters theta_a, theta_b, at fixed temperature and reference pressure, of the returned reference limit. psi=Ares/(RT) is evaluated at N=1 mol and V=1/rho. ln K_src and the molality scale A are parameter independent, so the target slopes are -dC/dtheta_a and -d2C/dtheta_a dtheta_b. They map to species through the same minimum-norm owner as the value and enter each chemical row as the first- and second-order Taylor terms in theta at the solved state.
- Change note: One or two active coordinates at ion-free solvent fractions; a pair column carries T/P order through two as required by the consuming rows or outputs. The parameter scale used in polarization is max(abs(theta),1) in native units, with max(abs(d_V),1e-3 m3/mol) for dielectric volume; a pair column scales by the product of its two coordinate scales. Scaling is restored after extraction; it introduces no approximation or column admission tolerance. Request second parameter derivatives for a second or third action with two parameter-bearing directions, only on the coordinates they move. With one such direction the second-parameter term cancels between the polarised paths. Referenced enthalpy additionally consumes `standard_state_transfer_temperature_parameter_derivative`; heat capacity consumes `reference_mixed_temperature_pressure_derivatives`.

$$
p_\theta=-RT\psi_{V\theta},\quad V_\theta=-p_\theta/p_V,\qquad
\left.\frac{dC}{d\theta}\right|_{T,P}=\sum_i\nu_i\psi_{n_i\theta}+C_VV_\theta,\\
\frac{\partial\ln K_\rho}{\partial\theta}=\left.\frac{dC}{d\theta}\right|_{T,P},\qquad
\frac{\partial s_r}{\partial\theta}=-\left.\frac{dC_r}{d\theta}\right|_{T,P},\\
C_{\theta_a\theta_b}=\sum_i\nu_i\left(\psi_{n_i\theta_a\theta_b}+\psi_{n_iV\theta_a}V_{\theta_b}+\psi_{n_iV\theta_b}V_{\theta_a}+\psi_{n_iVV}V_{\theta_a}V_{\theta_b}\right)+\frac{\Delta\nu\,V_{\theta_a}V_{\theta_b}}{V^2}+C_VV_{\theta_a\theta_b},\\
p_VV_{\theta_a\theta_b}=-\left(p_{\theta_a\theta_b}+p_{V\theta_a}V_{\theta_b}+p_{V\theta_b}V_{\theta_a}+p_{VV}V_{\theta_a}V_{\theta_b}\right),\qquad
\frac{\partial^2s_r}{\partial\theta_a\partial\theta_b}=-C_{r,\theta_a\theta_b}.
$$

## `standard_state_transfer_temperature_parameter_derivative`

- Section: Equilibrium / Reaction standard states
- Status: Exact derivation
- Source: Mixed implicit differentiation of the isobaric reference contraction and pressure closure along one active EOS coordinate, at fixed temperature, reference pressure and ion-free solvent composition
- Description: Mixed derivative $\partial^2C/\partial T\partial\theta$ of the returned reference limit, with $\psi=A^{res}/(RT)$ at $N=1$ mol. It supplies the EOS-coordinate derivative of referenced reaction enthalpy; $C$ is independent of the solved equilibrium state.
- Change note: Evaluate only for a consumed referenced-enthalpy parameter column. The shared single-insertion Taylor calculation supplies the mixed partial at the ion-free solvent root, with exact Born, association and density chains. A failed column retains its action cause and does not erase values or sibling directions. Higher consumed derivatives follow `reference_mixed_temperature_pressure_derivatives` and `reference_species_calorics`.

$$
\mathbf w=\mathbf e_T+V_T\mathbf e_V,\quad
\mathbf u=\mathbf e_\theta+V_\theta\mathbf e_V,\quad
V_\theta=-\frac{p_\theta}{p_V},\\
D^2C[\mathbf w,\mathbf u]=\sum_i\nu_iD^3\psi[\mathbf e_{n_i},\mathbf w,\mathbf u]
+\Delta\nu\frac{V_TV_\theta}{V^2},\\
D^2p[\mathbf w,\mathbf u]=-R\left(\psi_{V\theta}+V_\theta\psi_{VV}+\frac{V_\theta}{V^2}\right)
+\frac{2RTV_TV_\theta}{V^3}-RTD^3\psi[\mathbf e_V,\mathbf w,\mathbf u],\\
V_{T\theta}=-\frac{D^2p[\mathbf w,\mathbf u]}{p_V},\quad
\frac{\partial^2C}{\partial T\,\partial\theta}=D^2C[\mathbf w,\mathbf u]+C_VV_{T\theta},\quad
\frac{\partial\Delta_rh_\rho}{\partial\theta}=RT^2\frac{\partial^2C}{\partial T\,\partial\theta},\\
D^3\psi[\mathbf q,\alpha\mathbf w+\mathbf u,\alpha\mathbf w+\mathbf u]
-D^3\psi[\mathbf q,\alpha\mathbf w-\mathbf u,\alpha\mathbf w-\mathbf u]
=4\alpha D^3\psi[\mathbf q,\mathbf w,\mathbf u],\quad
\mathbf q\in\{\boldsymbol\nu,\mathbf e_V\},\quad
\alpha=\frac{\|\mathbf u\|_s}{\|\mathbf w\|_s}.
$$

## `standard_state_transfer_temperature_second_derivative`

- Section: Equilibrium / Reaction standard states
- Status: Exact derivation
- Source: Second implicit differentiation of the pressure closure at the fixed ion-free solvent composition; for identical species RT^2 dLambda/dT = -(h^res + RT) gives d2Lambda/dT2 = -(c_p^res + R)/(RT^2) + 2(h^res + RT)/(RT^3)
- Description: Second temperature derivative at fixed reference pressure of the returned reference limit along w = e_T + V_T e_V, with psi = Ares/(RT) at N = 1 mol. The shared single-insertion Taylor owner evaluates this lower partial, including implicit association and pressure closure. It supplies the EOS-basis reaction heat capacity consumed by reference species calorics.
- Change note: Evaluate only for a consumed heat-capacity value, enthalpy temperature action or second temperature action. The analytic solvent-limit column supplies s_TT=-(d2 ln K_src/dT2 + C_TT). Numerical failures retain their causes independently. Qualification retains the existing 0.01 J/(mol K) scaled comparison with the pinned finite calculation; this comparison is outside runtime.

$$
\mathbf{w}=\mathbf{e}_T+V_T\mathbf{e}_V,\qquad
D^2C[\mathbf{w},\mathbf{w}]=\sum_i\nu_iD^3\psi[\mathbf{e}_{n_i},\mathbf{w},\mathbf{w}]+\Delta\nu\,V_T^2/V^2,\\
D^2p[\mathbf{w},\mathbf{w}]=-\frac{2RV_T}{V^2}+\frac{2RTV_T^2}{V^3}
-R\left(2(\psi_{VT}+V_T\psi_{VV})+T\,D^3\psi[\mathbf{e}_V,\mathbf{w},\mathbf{w}]\right),\\
V_{TT}=-\frac{D^2p[\mathbf{w},\mathbf{w}]}{p_V},\qquad
\left.\frac{d^2C}{dT^2}\right|_P=D^2C[\mathbf{w},\mathbf{w}]+C_VV_{TT},\qquad
\Delta c_{p,\rho}=2RT\frac{d\ln K_\rho}{dT}+RT^2\frac{d^2\ln K_\rho}{dT^2}.
$$

## `standard_state_transfer_temperature_pressure_derivative`

- Section: Equilibrium / Reaction standard states
- Status: Exact derivation
- Source: Implicit differentiation of C_P = C_V/p_V (`neutral_reaction_reference_pressure_jet`) along the isobaric temperature direction w of `standard_state_transfer_temperature_second_derivative`, at the fixed ion-free solvent composition
- Description: Mixed temperature-pressure derivative of the returned reference limit of a system-pressure reference, with psi = Ares/(RT) at N = 1 mol. The shared single-insertion Taylor owner evaluates the raw source-pressure partial at the resolved terminal state. It supplies s_TP = -d2C/dTdP to the chemical rows of second-order actions that move temperature and pressure, and the pressure slope of the EOS-basis reaction enthalpy, d(Delta_r h_rho)/dP = RT^2 d2C/dTdP, to reference species calorics.
- Change note: Evaluate when pressure and temperature columns are both requested. A fixed source pressure gives exact zero system-pressure derivatives. Differentiate the same returned solvent insertion; a failed mixed column leaves values and sibling columns available. Higher orders are supplied only by `reference_mixed_temperature_pressure_derivatives`.

$$
\mathbf{w}=\mathbf{e}_T+V_T\mathbf{e}_V,\qquad
DC_V[\mathbf{w}]=\sum_i\nu_iD^3\psi[\mathbf{e}_{n_i},\mathbf{e}_V,\mathbf{w}]+\Delta\nu\,V_T/V^2,\\
Dp_V[\mathbf{w}]=R\left(-V^{-2}-\psi_{VV}\right)+\frac{2RTV_T}{V^3}-RT\,D^3\psi[\mathbf{e}_V,\mathbf{e}_V,\mathbf{w}],\\
\frac{\partial^2C}{\partial T\,\partial P}=\frac{1}{p_V}\left(DC_V[\mathbf{w}]-\frac{C_V\,Dp_V[\mathbf{w}]}{p_V}\right),\qquad
\frac{\partial^2s_r}{\partial T\,\partial P}=-\frac{\partial^2C_r}{\partial T\,\partial P},\qquad
\frac{\partial\Delta_rh_\rho}{\partial P}=RT^2\frac{\partial^2C}{\partial T\,\partial P}.
$$

## `repeated_direction_energy_third`

- Section: Helmholtz derivatives / Directional actions
- Status: Exact derivation
- Source: Multivariate Taylor expansion with one direction inserted at order three and the repeated direction at order one
- Description: Cancellation-resistant third directional energy action with two equal directions. Brackets extract a Taylor coefficient, not a finite step evaluation; all derivatives include the same implicit association solution.
- Change note: Pure fifth-order terms cancel and terms with two copies of u start at order six. This evaluates a third derivative, not a public fifth-derivative capability. Normalize directions before coefficient evaluation and restore their three norms afterwards. Scale v by the largest power of two s <= 1 with s|v_i| <= n_i for every present ion and divide by s^2: the D^5F[v^5] term cancels only exactly, and outside the radius of the DH ionic-strength power it swamps D^3F[u,v,v] in double. No association equation or physical parameter changes.

$$
[t^5]F(p+vt\pm ut^3)=\frac{D^5F[v,v,v,v,v]}{120}
\pm\frac{D^3F[u,v,v]}{2},\\
D^3F[u,v,v]=[t^5]\{F(p+vt+ut^3)-F(p+vt-ut^3)\}.
$$

## `repeated_direction_energy_gradient`

- Section: Helmholtz derivatives / Directional actions
- Status: Exact derivation
- Source: Reverse propagation of Taylor coefficients (CppAD `Reverse(q, w)`, vendored documentation `xrst/reverse/reverse_any.xrst`) applied to the order-two coefficient of the energy along a path, with the implicit site fractions eliminated by Lagrange multipliers
- Description: Every coordinate of the twice-repeated third directional energy action, D^3F[v,v,.], at one point by exact mixed differentiation. The inputs are p = (T, V, n, active parameters) and the site fractions X; its outputs are the energy and the site equations g. X(t) = X_0 + X_1 t + X_2 t^2 follows [t^k]g = 0 for k = 1, 2.
- Change note: A model without sites needs one reverse sweep; with sites one per multiplier as well, each multiplier admitted by the residual of its own transposed site equation against the association-action residual limit. Normalize v and restore its norm squared afterwards. No coefficient above order two is formed and no third derivative along a single coordinate is subtracted. `repeated_direction_energy_third` remains the route of a single repeated-direction action.

$$
a_2=[t^2]F(p+vt,X(t)),\qquad g_k=[t^k]g(p+vt,X(t)),\qquad
L=a_2-\lambda_2\cdot g_2-\lambda_1\cdot g_1-\lambda_0\cdot g_0,\\
G_0^{\mathsf T}\lambda_2=\frac{\partial a_2}{\partial X_2},\qquad
G_0^{\mathsf T}\lambda_1=\frac{\partial(a_2-\lambda_2\cdot g_2)}{\partial X_1},\qquad
G_0^{\mathsf T}\lambda_0=\frac{\partial(a_2-\lambda_2\cdot g_2-\lambda_1\cdot g_1)}{\partial X_0},\\
D^3F[v,v,\cdot]=2\,\frac{\partial L}{\partial p},\qquad G_0=\frac{\partial g}{\partial X}\Big|_{t=0}.
$$

## `reference_single_insertion_taylor`

- Section: Helmholtz derivatives / Reference derivatives
- Status: Exact derivation
- Source: Taylor expansion of the neutral reaction contraction and implicit pressure closure
- Description: A fixed-volume amount insertion in the extensive reduced residual Helmholtz energy supplies contraction coefficients along a pressure-closed, fixed-amount path. Temperature, source pressure and EOS coordinates can move.
- Change note: A linear volume insertion supplies the trial pressure coefficients. At each degree the central unweighted site Jacobian eliminates the base and insertion site responses. The central pressure slope closes volume and the committed coefficients supply the residual checks. At an ion-free reference the scalar contributions retain the Born radial insertion and the analytically zero Debye–Hückel insertion. The signed degree-one and degree-three replays supply explicit numerical errors for the contraction and its first temperature derivative. Coefficients retain factorials until mixed extraction, and physical normalization is restored once. Mask pure-selected species from the solvent insertion and add their pure-state insertions. Fixed-source system-pressure derivatives are zero.

$$
\begin{aligned}
z(t)&=z_0+\sum_{j=1}^{r}z_j t^j,\qquad r\in\{0,1,2,3,4\},\qquad z_{j,n}=0\quad(j>0),\\
[t^k]D\psi(z(t))[u]&=[t^k\epsilon]\psi(z(t)+\epsilon u),\qquad \epsilon^2=0,\\
p(t)&=RT(t)\{V(t)^{-1}-D\psi(z(t))[e_V]\},\qquad
V_k=\frac{[t^k]P_{\mathrm{src}}(t)-[t^k]p(z(t))|_{V_k=0}}{p_V(z_0)},\\
C(t)&=-\Delta\nu\ln(V(t)\rho_0)+D\psi(z(t))[\nu].
\end{aligned}
$$

## `reference_mixed_temperature_pressure_derivatives`

- Section: Properties / Reaction references
- Status: Exact derivation
- Source: Differentiation of `neutral_reaction_reference_transfer` with the single-insertion construction
- Description: Raw SI derivatives through fourth temperature/pressure order, and through third temperature/pressure order with one active EOS-coordinate partial. Requested EOS-coordinate pairs include repeated and distinct coordinates through second temperature/pressure order.
- Change note: Each column differentiates the returned analytic reference at the ion-free solvent state using `reference_single_insertion_taylor`. Columns retain independent action diagnostics and causes. The existing scaled comparison with `reference_limit_terminal_pair` is qualification evidence only; no terminal sequence is evaluated in runtime.

$$
C_{ab}=\partial_T^a\partial_{P_{src}}^b C,\quad a+b\le4,\qquad
C_{ab,\theta}=\partial_T^a\partial_{P_{src}}^b\partial_\theta C,\quad a+b\le3,\\
C_{ab,\theta_i\theta_j}=\partial_T^a\partial_{P_{src}}^b\partial_{\theta_i}\partial_{\theta_j} C,\quad a+b\le2,\\
C_T=\frac{h^{res}+RT}{RT^2},\qquad C_P=-\frac{v}{RT}\quad\text{(identical neutral species, }C=-\Lambda\text{)}.
$$

## `reference_limit_terminal_pair`

- Section: Electrolyte reference states and reported activities
- Status: Implementation convention
- Source: Finite terminal-change diagnostic for the declared reference molality sequence.
- Description: Pinned qualification comparison for the former finite-molality reference. It extrapolates the 1e-12 and 1e-14 mol/kg points and reports its change from the 1e-10/1e-12 pair. It is not the runtime reference.
- Change note: Convergence diagnostic; neither an error bound nor an estimate of actual bias without additional convergence assumptions. The neutral limit removes the Debye-Hueckel c sqrt(m) tail exactly; an O(m) remainder d m leaves -d 1e-13. For Held 2014 NaCl in water at 298.15 K, e_f is 1.3e-11 against raw rung changes of 1.06e-5.

$$
\Delta_k=f(m_k)-f(m_{k-1}),\qquad
\hat f_k=\frac{10f(m_k)-f(m_{k-1})}{9},\quad m_k=m_{k-1}/100,\quad e_f=s\,|\hat f_{10^{-14}}-\hat f_{10^{-12}}|.
$$

## `reference_molality_sequence`

- Section: Electrolyte reference states and reported activities
- Status: Implementation convention
- Source: EOS convergence sequence for the [Figiel2025] infinite-dilution reference
- Description: Historical finite-molality inputs retained only for qualification of `infinite_dilution_reference`. No runtime ladder remains.
- Change note: The paired baseline declaration and numerical record identify the old inputs and extrapolation. Terminal changes are convergence diagnostics, not certified error bounds. The runtime molality is now exactly zero and terminal-change fields are unavailable; solvent-root and association diagnostics remain defined.

$$
\mathcal M_{\mathrm{ref}}=\{10^{-6},10^{-8},10^{-10},10^{-12},10^{-14}\}\,\mathrm{mol\,kg^{-1}},\qquad \widehat{\ln\phi_i^\infty}=\frac{10\ln\phi_i(10^{-14}\,\mathrm{mol\,kg^{-1}})-\ln\phi_i(10^{-12}\,\mathrm{mol\,kg^{-1}})}{9}.
$$

## `infinite_dilution_reference`

- Section: Electrolyte reference states and reported activities
- Status: Exact derivation
- Source: [Gross2001], A.32–A.33; [Chapman1990], Eqs. 21–24; `born_radial_charging_work`
- Description: Fixed-volume first insertion into the extensive residual potential at one ion-free solvent pressure root, for a pure solvent or declared neutral solvent mixture. The reference is dimensionless and uses one total log Z correction.
- Change note: Hard chain, dispersion, association and admitted polar energy reuse their scalar owners. Association retains solvent-contact response even for a site-free ion. Born has a nonzero insertion; DH and same-sign pair/triple mixing have zero first insertions. Bulk permittivity and Born shell diameters must be positive, with a regular density root and association Jacobian. A net-neutral charged background is refused as IonicReferenceBackground. T/P and active-coordinate derivatives retain the implicit density/site chains. This defines no ionic-concentration Hessian. No factor of solvent molar mass enters b_i or ln(phi_i); the existing molality conversion remains separate. The retained NaCl comparisons have a case-specific 1e-9 log-fugacity criterion, not a universal error bound or physical validation.

$$
b_i=\left.\partial_{n_i}\left[\frac{A^r}{RT}\right]\right|_{T,V,n_{j\ne i},\mathbf n=\mathbf y_s},\qquad
b_i=a_s^r+\rho_s a^r_{\rho}+a^r_{x_i}-\sum_s y_s a^r_{x_s},\\
P(T,\rho_s,\mathbf y_s)=P_{src},\qquad
\ell_i^\infty=b_i-\ln\frac{P_{src}}{\rho_s RT},\qquad
L_i^\infty=b_i+\ln\frac{\rho_s}{\rho_0}.
$$

## `residual_chemical_potential`

- Section: Thermodynamic properties
- Status: Source equation
- Source: [Gross2001], Eq.~(A.33)
- Description: Dimensionless residual chemical potential under unconstrained composition partials.
- Change note: Mirrors the current constant-temperature, constant-density mixture convention.

$$
\frac{\mu_i^r}{RT}
=a^r+(Z-1)+a_{x_i}-\sum_jx_ja_{x_j}.
$$

## `one_component_two_density`

- Section: Equilibrium
- Status: Exact derivation
- Source: [Gross2001], Eqs. (A.23), (A.33); pressure, pressure_density_derivative, residual_chemical_potential and phase_helmholtz_amount_volume.
- Description: One neutral component at fixed T, with distinct positive densities rho_L > rho_V and positive mechanical slopes; the common standard term cancels and is restored in the full chemical multiplier.
- Change note: The reduced form analytically eliminates normalized compositions, feed amount, pressure and the common multiplier; full defining rows remain for admission and actions. E is A^r/(RT); v is V/n; the series uses unit amount. ALG-EQUILIBRIUM owns iteration and conditioning.

$$
u_p=\ln(\rho_p/\rho_0),\quad r=e^{u_V-u_L},\quad
M_p=u_p+a_p^r+Z_p-1,\quad K_p=P_{\rho,p}/(RT),
\qquad F_P=\frac{P_L-P_V}{RT\rho_L}=Z_L-rZ_V,\quad F_\mu=M_L-M_V,
\\
J=\begin{pmatrix}K_L-F_P&-rK_V\\K_L&-K_V\end{pmatrix},\qquad
\det J\big|_{F=0}=-(1-r)K_LK_V,
\\
E(v+t)=c_0+c_1t+c_2t^2+\cdots,\quad
P=RT(\rho-c_1),\quad M=u+c_0-vc_1,\quad K=1+2c_2/\rho^2,
\\
E_n=(E-VE_V)/n,\quad E_{Tn}=(E_T-VE_{TV})/n,\quad E_{Vn}=-VE_{VV}/n,\quad E_{nn}=V^2E_{VV}/n^2.
$$

## `residual_enthalpy`

- Section: Thermodynamic properties
- Status: Source equation
- Source: [Gross2001], Eq.~(A.46)
- Description: Residual molar enthalpy.
- Change note: Includes the residual pressure-volume term Z-1. For pure-component vaporization at saturation, the ideal enthalpy at the common temperature cancels in the vapor-minus-liquid enthalpy difference.

$$
h^r=RT\left[-Ta_T+(Z-1)\right].
$$

## `coexistence_quality`

- Section: Thermodynamic properties
- Status: Exact derivation
- Source: Molar amount and extensive property balances for a liquid–vapor pair, total_enthalpy, total_entropy, homogeneous_mass_basis.
- Description: With vapor mole fraction $\beta=n_V/(n_L+n_V)$ and phase molar properties $q_i$ at their own compositions, form bulk molar volume, enthalpy or entropy before converting to mass units.
- Change note: Invert the lever only for pure, noncritical ties with distinct property values. At an interior quality, vapor mass and mole fractions agree only for equal phase molar masses.

$$
\begin{aligned}
q &= (1-\beta)q_L+\beta q_V,\qquad q\in\{v,h,s\},\\
\beta &= \frac{q^*-q_L}{q_V-q_L},\qquad q_V\ne q_L,\quad 0\le\beta\le1,\\
M &= (1-\beta)M_L+\beta M_V,\qquad
\hat q=\frac{q}{M},\qquad w_V=\frac{\beta M_V}{M}.
\end{aligned}
$$

## `discrete_cloud_shadow`

- Section: Thermodynamic properties
- Status: Exact derivation
- Source: Component mass balances and definitions of number and weight averages on discrete support.
- Description: Solvent and polymer mass distributions $s_i,w_i$ each sum to unity on disjoint supports. For polymer mass fraction $\xi$, amounts per kg are $a_i$. Fix the mass $B$ in kg to give one mole at the seed $\xi_0$ and retain it along the arm.
- Change note: For either phase evaluate log sums on polymer support $J$ or all species $I$ by subtracting the largest term before exponentiation. Use numerical molar masses $M_i$ in kg/mol.

$$
\begin{aligned}
a_i(\xi)&=\frac{(1-\xi)s_i+\xi w_i}{M_i},\quad B=\frac{1\ \mathrm{mol}}{\sum_i a_i(\xi_0)},\quad
n_i=B a_i,\quad \frac{dn_i}{d\xi}=B\frac{w_i-s_i}{M_i},\\
L_q(S)&=\log\sum_{i\in S}\exp(\log x_i+q\log M_i),\\
\xi_{\rm phase}&=\exp[L_1(J)-L_1(I)],\quad
w_{j\mid J}=\exp[\log x_j+\log M_j-L_1(J)],\\
M_n&=\exp[L_1(J)-L_0(J)],\quad M_w=\exp[L_2(J)-L_1(J)],\quad \mathcal D=M_w/M_n.
\end{aligned}
$$

## `coexistence_enthalpy_gap`

- Section: Thermodynamic properties
- Status: Exact derivation
- Source: CO-LaN Thermodynamic and Physical Properties v1.1 property tables; residual_enthalpy; one_component_two_density.
- Description: Vapor minus liquid enthalpy at the common temperature and pressure of a qualified liquid–vapor pair. For mixtures each enthalpy is per mole of its own phase at its returned composition.
- Change note: On a pure saturation or other same-composition pair the common ideal enthalpy cancels before evaluation. Different compositions require the applicable thermal and reference data. The mass read uses each phase's own molar mass. A pure saturation action supplies an independent Clausius–Clapeyron check.

$$
\Delta h_{\mathrm{vap}}=h^v(T,P,\mathbf x^v)-h^l(T,P,\mathbf x^l),\qquad
\Delta h_{\mathrm{mass}}=\frac{h^v}{M^v}-\frac{h^l}{M^l},\qquad
\Delta h_{\mathrm{vap,pure}}=T(v^v-v^l)\frac{dP_{\mathrm{sat}}}{dT}.
$$

## `residual_entropy`

- Section: Thermodynamic properties
- Status: Source equation
- Source: [Gross2001], Eq.~(A.48) without the ln Z term (same temperature and density)
- Description: Residual entropy at the same temperature and density.
- Change note: Does not silently change to a same-pressure ideal-gas reference.

$$
s_V^r=-R\left(a^r+Ta_T\right).
$$

## `residual_heat_capacity_cp`

- Section: Thermodynamic properties
- Status: Exact derivation
- Source: Temperature and density derivatives of [Gross2001] Eqs.~(A.22) and (A.46)
- Description: Residual isobaric molar heat capacity on a conditioned mechanical branch.
- Change note: The final minus one removes the ideal-gas cp-cv contribution.

$$
\frac{c_p^r}{R}
=\frac{c_v^r}{R}
+\frac{(Z+TZ_T)^2}{Z+\rho_mZ_\rho}-1.
$$

## `residual_heat_capacity_cv`

- Section: Thermodynamic properties
- Status: Exact derivation
- Source: Temperature derivative of [Gross2001] Eq.~(A.46)
- Description: Residual isochoric molar heat capacity.
- Change note: Transforms exact first and second temperature partials.

$$
c_v^r=R\left(-2Ta_T-T^2a_{TT}\right).
$$

## `cation_pair_triple_mixing_helmholtz`

- Section: Residual Helmholtz energy
- Status: Exact derivation
- Source: Solvent-mass integration of the constant short-range terms in Song et al. (2010), §2, p. 1287, Eqs. (1), (2), (10-1), (10-2), Zotero W3AX2GHK. Multi-anion indexing: Pitzer and Kim (1974), Eqs. (8), (9), (11), [doi:10.1021/ja00825a004](https://doi.org/10.1021/ja00825a004); like-sign θ independent of the counter-ion and ψ per ion triple as written in Peiper and Pitzer (1982), J. Chem. Thermodyn. 14, 613–638, Eqs. (7)–(8), Zotero X8GEDSJ2.
- Description: Each legacy record declares a nonempty subset S of neutral solvents, two distinct same-sign ions i and j and one counter-ion k. M_s is in kg/mol, W in kg solvent, theta in kg/mol and psi in kg²/mol². The sum of the records gives the reduced molar contribution. The osmotic increment below applies per record for one solvent s.
- Change note: Each unordered ion pair occurs once. Only the declared counter-ion has a triple coefficient for that pair. The optional electrostatic term follows `unsymmetrical_electrostatic_mixing`. Legacy cation records have one solvent and zero electrostatic correction. At zero solvent mass the fixed-support value is zero if either partner is absent. Both partners present require positive solvent mass. Full EOS §12 describes insertion limits and the qualification of aqueous coefficients.

$$
W=\sum_{s\in S}M_s n_s,\quad \bar W=W/N,\quad m_l=n_l/W,\quad
F=\frac{\Delta A^r}{RT}
=\frac{2(\theta_{ij}+{}^E\theta_{ij})n_i n_j}{W}+\frac{\psi_{ijk}n_i n_j n_k}{W^2},\qquad
\Delta a^r=\sum_{\rm records} F/N,\qquad \Delta P=0,\qquad
\Delta\Phi=\frac{2m_i m_j}{\sum_{l\ne s}m_l}
\left(\theta_{ij}+{}^E\theta_{ij}+I\frac{\partial{}^E\theta_{ij}}{\partial I}+\psi_{ijk}m_k\right).
$$

## `unsymmetrical_electrostatic_mixing`

- Section: Residual Helmholtz energy
- Status: Source equation
- Source: Pitzer (1975), J. Solution Chem. 4, 249–265, §2 Eqs. (18)–(25) and Appendix Eqs. (39)–(40), [doi:10.1007/BF00646562](https://doi.org/10.1007/BF00646562), Zotero 894Q8R22.
- Description: Same-sign ions on the molality basis of the declared solvent subset. The reference-solvent osmotic Debye–Hückel slope A_phi(T) is in (kg/mol)^(1/2). Every ion contributes to I in mol/kg. Differentiation includes the full temperature and ionic-strength dependence.
- Change note: The correction is identically zero for equal charges or when disabled. For unequal charges its logarithmic divergence at zero ionic strength leaves a finite zero energy and first insertion limit. The integral governs the numerical reference where Table II disagrees. See ALG-PARAMETERS for the scaled evaluation.

$$
I=\tfrac12\sum_l m_l z_l^2,\quad b_{ab}=6z_az_b A_\phi(T),\quad x_{ab}=b_{ab}\sqrt I,\quad
q=xe^{-y}/y,\qquad
j(x)=\frac{J_0(x)}{x^2}=\frac{1}{x^3}\int_0^\infty y^2(1-q+q^2/2-e^{-q})\,dy,\qquad
{}^E\theta_{ij}=\frac{z_i z_j}{4}
\left[b_{ij}^2j(x_{ij})-\tfrac12 b_{ii}^2j(x_{ii})-\tfrac12 b_{jj}^2j(x_{jj})\right].
$$

## `vapor_safe_ion_mixing`

- Section: Residual Helmholtz energy
- Status: Exact derivation
- Source: ADR 0019, #600, frontier EOS §3.9, Eqs. (3.27)–(3.28). Proposed solvent-mediated continuations of `cation_pair_triple_mixing_helmholtz`.
- Description: Molar density $\rho$ in mol/m³, solvent mass density $r$ and fixed $r_*>0$ in kg/m³, $\Theta$ in kg/mol and $\Psi$ in kg²/mol². Sum once per unordered like pair and over its declared opposite-sign counter-ions.
- Change note: $B(5,5)=1/630$ and $B(6,5)=1/1260$. For X use unity or additive contact with fixed $0<\eta_*<\pi/(3\sqrt{2})$. Use the packing diameters and differentiate all moments, including the reference contact.

$$
\begin{aligned}
r&=\rho\sum_{s\in S}M_s x_s,\quad u=r/r_*,\quad
a_{\rm sr}=\sum_{i<j,\,z_i z_j>0}x_i x_j
\left[2\rho\Theta_{ij}K_1+\rho^2K_2\sum_{k\in\mathcal K_{ij}}x_k\Psi_{ijk}\right],\\
r_*^p K_p^L&=L_p(u)=
\begin{cases}
u^4(126-420u+540u^2-315u^3+70u^4),&p=1,\ u<1,\\
u^4(210-720u+945u^2-560u^3+126u^4),&p=2,\ u<1,\\
u^{-p},&u\ge1,
\end{cases}
\quad H_p=u^p L_p,\qquad p=1,2,\\
r_*^p K_p^X&=[2u/(1+u)]^4G_{ij},\qquad
G_{ij}=1\ \text{or}\ \frac{g(b_{ij},\zeta_2,\eta)}{g(b_{ij},\eta_*D_2/D_3,\eta_*)},\\
D_q&=\sum_l x_l\mathfrak m_l d_l^q,\quad b_{ij}=d_i d_j/(d_i+d_j),\quad
g(b,z,e)=\frac{1}{1-e}+\frac{3bz}{(1-e)^2}+\frac{2b^2z^2}{(1-e)^3}.
\end{aligned}
$$

## `local_electrostatic_mixing`

- Section: Residual Helmholtz energy
- Status: Exact derivation
- Source: ADR 0019, #600, frontier EOS §3.9, Eqs. (3.29)–(3.30), change of variables in `unsymmetrical_electrostatic_mixing`.
- Description: Optional increment per unequal like pair for L or X. $\ell_B$ in metres uses the bulk dielectric response. $I_V$ in mol/m³ counts all ions. Use $j$ from the scaled integral and $H_1$ from `vapor_safe_ion_mixing`.
- Change note: The increment is zero at zero ionic density or equal charges. Its concentrated-medium extension is a hypothesis. MSA screening does not replace the Debye wave number in this term.

$$
\begin{aligned}
I_V&=\tfrac12\rho\sum_l z_l^2 x_l,\qquad
\kappa^2=8\pi N_A\ell_B I_V,\qquad y_{ab}=z_a z_b\ell_B\kappa,\\
Q_{ab}&=8\pi N_A(z_a z_b)^2\ell_B^3 j(y_{ab}),\\
a_E&=2\rho x_i x_j H_1(u)\frac{z_i z_j}{4}
\left[Q_{ij}-\tfrac12(Q_{ii}+Q_{jj})\right].
\end{aligned}
$$

## `residual_helmholtz`

- Section: Residual Helmholtz energy
- Status: Implementation convention
- Source: [Gross2001], PC-SAFT residual decomposition extended by admitted electrolyte terms
- Description: Sum of every active residual Helmholtz contribution; $a^{pol}$ is zero, DD, QQ or the sum in `dipole_quadrupole_helmholtz`, and $a^{mix}$ only with `ion_mixing` or legacy `cation_mixing`.
- Change note: The screening contribution is either Debye–Hückel or primitive-model MSA.

$$
a^r=a^{hc}+a^{disp}+a^{assoc}+a^{\mathrm{screening}}+a^{Born}+a^{pol}+a^{mix}.
$$

## `residual_internal_energy`

- Section: Thermodynamic properties
- Status: Exact derivation
- Source: Temperature derivative of [Gross2001] Eq.~(A.46) with u=h-Pv
- Description: Residual molar internal energy.
- Change note: Uses the exact temperature partial at fixed density and composition.

$$
u^r=-RT^2a_T.
$$

## `salt_free_solvent_permittivity`

- Section: Electrolyte dielectric and Debye--Huckel relations
- Status: Source equation
- Source: [Held2014], Eq.~(23), p.~2890; [Uyan2015], Eq.~(5), p.~93; also used within [Figiel2025], Eq.~(12), and [AscaniHeld2021], Eq.~(13)
- Description: Mass-weighted relative permittivity of the salt-free solvent mixture.
- Change note: Uses component molar masses and includes exactly the neutral components with declared permittivity correlations.

$$
\epsilon_{r,\mathrm{sf}}=
\frac{\sum_{s\in\mathcal{S}}x_sM_s\epsilon_{r,s}}
{\sum_{s\in\mathcal{S}}x_sM_s}.
$$

## `same_sign_ionic_dispersion`

- Section: Parameter setup
- Status: Implementation convention
- Source: [Figiel2025], same-sign ion exclusion; [Ji2012] §2.1 and Eq.~(4), all-ion-pair dispersion and ion-based species with dispersion among all ion pairs; [Held2014] text after Eqs.~(21)--(22)
- Description: Select the source-declared dispersion rule for equally charged ions.
- Change note: The caller selects all ion pairs or same-sign exclusion as part of the electrolyte model family. C is the opt-in set of charged molecules (`fixed.charged_molecule_ion`, no default). The pair i, j in C includes i = j, so a declared ion keeps its self pair with k_ii = 0; two different declared molecules of the same sign keep their pair under the combining rule and need a declared k_ij like any applicable pair.

$$
\epsilon_{ij}=\begin{cases}\sqrt{\epsilon_i\epsilon_j}(1-k_{ij}),&z_iz_j\leq 0,\ \text{all-ion-pair dispersion, or } i,j\in C,\\0,&z_iz_j>0,\ \text{same-sign exclusion, and not } i,j\in C.\end{cases}
$$

## `segment_sigma_correlation`

- Section: Parameter setup
- Status: Bounded empirical relation
- Source: Source-resulted component correlation represented by the EOS parameter fields
- Description: Evaluate a component segment-size correlation from its constant and exponential terms.
- Change note: Each $A_q$ is in Å and its fixed $b_q$ in inverse kelvin. The mixed partials enter caloric actions through the same correlation.

$$
\sigma_i(T)=\sigma_{i,0}+\sum_{q\in\mathcal{Q}_i} A_q\exp(b_qT),\qquad
\frac{\partial}{\partial A_q}\frac{\partial^j\sigma_i}{\partial T^j}
=b_q^j\exp(b_qT)\quad(q\in\mathcal{Q}_i,\ j=0,1,2).
$$

## `single_ion_activity_coefficient`

- Section: Electrolyte reference states and reported activities
- Status: Source equation
- Source: [Figiel2025], electrolyte reference-state fugacity relation
- Description: Single-ion mole-fraction activity coefficient relative to the infinite-dilution fugacity reference.
- Change note: Exposes the exponential of the finite-minus-reference log fugacity.

$$
\gamma_i^{(x)}=
\exp\left(\ln\phi_i-\ln\phi_i^\infty\right).
$$

## `standard_pressure_density_conversion`

- Section: Reference thermochemistry
- Status: Exact derivation
- Source: Exact derivation from the ideal chemical potential and h = -T squared times the temperature derivative of g/T at fixed standard basis
- Description: Fixed P0 and rho0; Delta nu is the sum of reaction stoichiometric coefficients, products positive. The density-basis enthalpy coefficient is an offset; total physical calorics remain basis invariant.
- Change note: Reconciled against transfer audit 2026-09-06; required mathematics, not an availability claim.

$$
g^{\circ}_{i,\rho}=g^{\circ}_{i,P}+RT\ln\frac{RT\rho_0}{P_0},\qquad h^{\circ}_{i,\rho}=h^{\circ}_{i,P}-RT,\qquad s^{\circ}_{i,\rho}=s^{\circ}_{i,P}-R\left(1+\ln\frac{RT\rho_0}{P_0}\right),\\
\ln K_\rho=\ln K_P-\Delta\nu\ln\frac{RT\rho_0}{P_0},\qquad \frac{d\ln K_\rho}{dT}=\frac{d\ln K_P}{dT}-\frac{\Delta\nu}{T}.
$$

## `susceptibility_suppressed_density_correlated_bulk_permittivity`

- Section: Electrolyte dielectric and Debye--Huckel relations
- Status: Bounded empirical relation
- Source: Yang, Kontogeorgis, and de Hemptinne (2024), DOI 10.1016/j.fluid.2024.114103, Eqs. (1a), (2a), and (2b) for $E=F-1$, and Zuber et al. (2014), DOI 10.1016/j.fluid.2014.05.037, Eq. (9) for $D$
- Description: Density-correlated solvent susceptibility divided by the ion-specific suppression denominator.
- Change note: In #78 the owner chose to apply the denominator to susceptibility as an Engine relation with no published source. $S$ is the neutral-solvent set and $s=\sum_{j\in S}x_j$. The neutral solvent fraction $s$, denominator $D$, and bulk permittivity must be finite and positive. At fixed composition the vacuum limit is exactly 1.

$$
E=\rho_m\left(\sum_{j\in S}x_j d_{V,j}\right)\left(\frac{\sum_{j\in S}x_j d_{T,j}}{sT}-1\right),\quad
D=1+\sum_{z_i\ne 0}\alpha_i x_i,\quad
\epsilon_{r,\mathrm{bulk}}=1+\frac{E}{D}.
$$

## `system_gibbs_helmholtz_coordinates`

- Section: Equilibrium
- Status: Exact derivation
- Source: [Pereira2012] Eqs. 2--4; exact derivation from $G=\min_V[A+PV]$
- Description: System Gibbs objective in Helmholtz coordinates; density-standard offsets appear exactly once and are consistent with ideal_gas_helmholtz. The ideal-gas base uses q = ln[(1/v)/rho0], v = exp(-q)/rho0 for unit-amount volume v; at an unnormalized trial S = sum_i x_i, physical density is S/v.
- Change note: Use either mechanical energy plus offsets or total energy, never both reference terms. At fixed q, v_q = -v, v_qq = v and composition/temperature partials vanish. Do not normalize trial compositions.

$$
\frac{G}{RT}=\sum_p\left[\frac{A_{p,\mathrm{mech}}}{RT}+\frac{PV_p}{RT}+\sum_i n_{p,i}\frac{g^{\circ}_{i,\rho}}{RT}\right].
$$

## `tangent_plane_distance`

- Section: Equilibrium / Tangent-plane testing
- Status: Exact derivation
- Source: [Michelsen1982] Part I; [Pereira2012] Eq. 12; [Perdomo2025] §3.3 Eqs. 37–40; [Ascani2022] §3.3 Eqs. 33–35
- Description: Reduced molar tangent-plane distance at fixed positive T/P, normalized charge-neutral composition w on support S and molar volume v in m³/mol; e is the all-ones vector and z contains charge numbers. The mechanical reduced energy includes residual and ideal-density Helmholtz energy plus Pv/RT; s is the dimensionless density-standard offset and π the chemical balance plane.
- Change note: Freeze standards including reference transfer and gauge at the solved snapshot. Chemical λ is dimensionless here, unlike dimensional chemical_potential_stationarity. A negative plane value needs feasible donor withdrawal and error qualification; finite search supplies no global certificate. The envelope derivative assumes a unique stationary trial on fixed support and parent/root branch; normalization and charge multipliers cancel the composition response and pressure stationarity cancels the trial-volume response. EOS, standard/reference/source-law actions and parent density/speciation/plane actions use the original parent before amount repair. ALG-STABILITY owns resolution, ties and event refusal; no derivative is assigned across a resolution jump.

$$
\begin{aligned}
\widetilde g(\mathbf w,v)&=\frac{a_{\mathrm{mech}}(\mathbf w,v)}{RT}+\frac{Pv}{RT},\qquad
s_i=\frac{g^\circ_{i,\rho}(T,P)}{RT},\qquad \boldsymbol\pi=\mathbf B^{\mathsf T}\boldsymbol\lambda,\\
t(\mathbf w,v)&=\widetilde g(\mathbf w,v)+\mathbf w^{\mathsf T}(\mathbf s-\boldsymbol\pi),\qquad
\mathbf e^{\mathsf T}\mathbf w=1,\quad \mathbf z^{\mathsf T}\mathbf w=0,\quad
w_i>0\ (i\in S),\ w_i=0\ (i\notin S),\\
\tau(u)&=t(\mathbf w^*,v^*;y(u),u),\qquad
\frac{d\tau}{du_k}=t_{u_k}+t_y y_{u_k}+t_T T_{u_k}+t_P P_{u_k},\qquad F_y y_{u_k}=-F_{u_k}.
\end{aligned}
$$

## `tangent_plane_gibbs_dual_identity`

- Section: Equilibrium / Tangent-plane testing
- Status: Exact derivation
- Source: Homogeneity of system_gibbs_helmholtz_coordinates and chemical_potential_stationarity
- Description: Gibbs-dual identity for an exact feasible all-free fixed-T/P stationary candidate and any charge-neutral split with the same conserved totals b. N_q is mol; extensive reduced energies are on the request feed basis.
- Change note: Pinned feasibility cells and approximate numerical states do not inherit exact stationary equality. The split identity alone does not construct a feasible withdrawal.

$$
\frac{G_0}{RT}=\boldsymbol\lambda^{\mathsf T}\mathbf b,\qquad
\frac{G_{\mathrm{split}}}{RT}-\boldsymbol\lambda^{\mathsf T}\mathbf b
=\sum_q N_q\,t(\mathbf x_q,v_q),\qquad
\sum_q N_q\mathbf B\mathbf x_q=\mathbf b.
$$

## `tangent_plane_trial_balance`

- Section: Equilibrium / Tangent-plane testing
- Status: Exact derivation
- Source: Basis transformation of normalization/electroneutrality and Euler stationarity
- Description: Internal unit-amount trial balance basis on S; R contains total-amount and charge rows, omitting charge for neutral support. H is the retained full-rank row transformation; λ_t is conjugate to B_t, not an optimizer multiplier.
- Change note: No feed-moiety-proportion constraint or reaction is imposed. Charged Vapor trials under `DensityTemperature` or `DensityTemperatureSusceptibilitySuppression` use H=I and the numerical log-charge row h below, evaluated by maximum-shifted log sums. Only that trial charge balance or a declared Vapor Electro row is replaced in Newton correction and classification. Original physical criteria, optimizer callbacks and solved-state derivatives remain unchanged; full transformed rank does not establish branch or recovery accuracy. Qualification remains incomplete. Other trials retain their existing basis; use λ_t dot b_t in every basis.

$$
\begin{aligned}
\mathbf R_S&=\begin{pmatrix}\mathbf e_S^{\mathsf T}\\\mathbf z_S^{\mathsf T}\end{pmatrix},\quad
\mathbf B_t=\mathbf H\mathbf R_S,\quad
\mathbf b_t=\mathbf B_t\mathbf w^0=\mathbf H\mathbf R_S\mathbf w^0,\qquad
\mathbf R_S\mathbf w^0=\begin{pmatrix}1\\0\end{pmatrix}
\quad\text{(omit charge row and second entry for neutral support)},\\
N\mathbf B_t\mathbf w&=\mathbf b_t,\quad \mathbf e_S^{\mathsf T}\mathbf w=1
\ \Longrightarrow\ N=1,\ \mathbf z_S^{\mathsf T}\mathbf w=0,\\
\frac{\boldsymbol\mu_{\mathrm{mech}}}{RT}+\mathbf s-\boldsymbol\pi
&=\mathbf B_t^{\mathsf T}\boldsymbol\lambda_t
=k\mathbf e_S+\varphi_t\mathbf z_S,\qquad
 t=\boldsymbol\lambda_t^{\mathsf T}\mathbf b_t=k
\quad\text{at exact feasible stationary density and composition}.
\end{aligned}
\qquad
\begin{aligned}
Q_+&=\sum_{z_i>0}z_i e^{y_i},\quad Q_-=\sum_{z_i<0}|z_i|e^{y_i},\\
h&=\ln Q_+-\ln Q_-,\quad R=|\tanh(h/2)|,\\
\frac{\partial h}{\partial y_i}&=
\begin{cases}z_i e^{y_i}/Q_+,&z_i>0,\\
z_i e^{y_i}/Q_-,&z_i<0,\\0,&z_i=0.\end{cases}
\end{aligned}

$$

## `michelsen_modified_tangent_plane`

- Section: Equilibrium / Tangent-plane testing
- Status: Source equation
- Source: [Michelsen1982] Part I Eqs. 13–19 and 25–27; T,P Jacobian derived from the IsothermalPhaseHessian columns
- Description: Michelsen's modified tangent-plane objective g* over positive trial mole numbers W on support S, at fixed T/P and the frozen shift s = standard − plane of `tangent_plane_distance`; w = W/ΣW and v is the trial label's density-owner molar volume (m³/mol). ψᵢ = Fᵢ − ln v = ln φᵢ + ln(P/RT), with F the residual reduced Helmholtz energy at unit amount (Fᵢ dimensionless, F_iV in m⁻³, F_VV in mol m⁻⁶, and Fᵢⱼ in mol⁻¹, using SI derivative columns). Jᵢⱼ = n ∂ln φᵢ/∂nⱼ at fixed T,P is dimensionless and symmetric with Σᵢ wᵢJᵢⱼ = 0.
- Change note: In search, restrict to all-neutral, non-reacting systems. At stationarity tpd = k = −ln ΣW. The shared search tail reevaluates tpd and keeps every acceptance check. ADR 0012 D1 (2026-12-23, #726) also admits one neutral trial against any admitted homogeneous frozen parent plane, including an electrolyte liquid, only for explicit epcsaft_phase_margin and its first-order variant. No phase search or driver fallback applies there.

$$
\begin{aligned}
g^*(\mathbf W)&=1+\sum_{i\in S}W_i\left(\ln W_i+\psi_i(\mathbf w)+s_i-1\right),\qquad
\frac{\partial g^*}{\partial W_i}=g_i=\ln W_i+\psi_i+s_i,\\
\ln W_i^{(k+1)}&=-s_i-\psi_i^{(k)}\quad\text{(Eq. 19)},\qquad
\alpha_i=2\sqrt{W_i},\qquad
H_{ij}=\delta_{ij}+\frac{\sqrt{W_iW_j}}{\sum_l W_l}J_{ij}+\tfrac12\delta_{ij}g_i\quad\text{(Eqs. 25–27)},\\
J_{ij}&=F_{ij}+1+\frac{p_ip_j}{p_V},\qquad p_i=\frac1v-F_{iV},\qquad p_V=-F_{VV}-\frac1{v^2}.
\end{aligned}
$$

## `declared_trial_phase_margin`

- Section: Equilibrium / Tangent-plane testing
- Status: Exact derivation
- Source: Stationarity of `tangent_plane_distance` with the Jacobian of `michelsen_modified_tangent_plane`, differentiated on fixed support ([#726](https://github.com/tannerpolley/epcsaft/issues/726) §§1–3).
- Description: Dimensionless margin τ and normalized stationary trial fractions w = w* on m neutral species S. The homogeneous parent α and trial β share T (K), P (Pa) and active parameters θ, so ln(P/RT) cancels. Parent fractions x are normalized and charge projected. Both fractions are positive on S, and w vanishes elsewhere. All sums and arrays below are restricted to S.
- Change note: Use straight directions a,b in (T,P,x,θ) on regular branches. Write ℓ = ln φ. Trial Hessian contractions use the first trial responses in u, excluding w_ab. Products of vectors are componentwise. The log-ratio derivatives k and r avoid subtracting large ideal trace terms. ALG-STABILITY owns raw-weight curvature and admission.

$$
\begin{aligned}
d_i&=\ln x_i+\ell_i^\alpha,\qquad
\ln w_i+\ell_i^\beta-d_i=\tau=\frac{\mathrm{TPD}^*}{RT},\qquad \sum_i w_i=1,\\
J_{ij}&=D_w\ell_i^\beta[e_j-w],\qquad W=\operatorname{diag}(w),\qquad
B=\begin{pmatrix}I+JW&-\mathbf 1\\w^\top&0\end{pmatrix},\\
y_{i,a}&=x_{i,a}/x_i,\qquad E_a=\left.\partial_a\ell^\beta\right|_w-D_a\ell^\alpha,\qquad
k_{i,a}=\partial_a\ln(w_i/x_i),\\
B\binom{k_a}{\tau_a}&=\binom{-E_a-JW y_a}{-w^\top y_a},\qquad
s_a=y_a+k_a,\qquad w_a=W s_a,\qquad \tau_a=w^\top(E_a-y_a),\\
u_a&=(T_a,P_a,w_a,\theta_a),\qquad
F=D^2\ell^\beta[u_a,u_b]-D^2\ell^\alpha[a,b],\\
c&=k_a s_b+y_a k_b=s_a s_b-y_a y_b,\qquad r=\partial_b k_a,\\
B\binom{r}{\tau_{ab}}&=\binom{-F-JWc}{-w^\top c},\qquad
w_{ab}=W(r+c),\qquad \tau_{ab}=w^\top(F-c),\\
L&=\operatorname{diag}(W^{1/2},1),\qquad H=I+W^{1/2}JW^{1/2},\\
LBL^{-1}&=\begin{pmatrix}H&-\sqrt w\\(\sqrt w)^\top&0\end{pmatrix},\qquad
H\sqrt w=\sqrt w\quad(Jw=0),\qquad \det B=\det H .
\end{aligned}
$$

## `tangent_plane_shift_log_curvature`

- Section: Equilibrium / Tangent-plane testing
- Status: Exact derivation
- Source: Exact log-composition chain rule for the frozen standard shift in system_gibbs_helmholtz_coordinates
- Description: Shift coefficients c=s−π are fixed, but supported fractions w_i=exp(y_i) and free amount N are coordinates. Curvature of the extensive reduced shift must remain in shared exact callbacks at arbitrary points.
- Change note: Linear amount-space energy does not imply zero log-chart curvature; direct amount curvature is zero.

$$
L_c=N\sum_{i\in S}c_i e^{y_i},\qquad
\partial_{y_i}L_c=N c_iw_i,\quad
\partial_{y_i y_j}L_c=\delta_{ij}N c_iw_i,\quad
\partial_{N y_i}L_c=c_iw_i,\quad \partial_{NN}L_c=0.
$$

## `electroneutral_trial_reconstruction`

- Section: Equilibrium / Tangent-plane testing
- Status: Implementation convention
- Source: Charge equality and common normalization
- Description: Reconstruct finite positive supported u=exp(y). Ionic supports require both charge signs. For a fitted stability measure's ionic trial endpoint, use the commonly normalized fractions directly when their absolute charge defect is at most $10^{-12}$. The charge-closure procedure rescales charge groups and normalizes. Unsupported entries retain their input values. Liquid trials increase the largest opposite-sign entry to correct charge roundoff (ties by index), then normalize by common division. Charged Vapor trials use multiplicative log rescaling and omit the additive ionic correction to preserve trace coordinates.
- Change note: Reject loss of positivity/support or domain. Neutral supports normalize directly; a singleton is exactly one. Reevaluate energy at v=c(T,w)/η. This is numerical admission, not exact-real feasibility. For $q=0$, use $v=w$ and the same common normalization. Stored fractions must remain finite and strictly positive; both absolute sum and charge defects must be at most $10^{-12}$. For a successful, converged optimized Liquid endpoint, use $\widehat u_i=u_i$ when the finite positive group scale would round a supported fraction to zero and both original defects $|\sum_{i\in S}u_i-1|$ and $|\sum_{i\in S}z_i u_i|$ are at most $10^{-12}$. Apply the same normalizations and opposite-sign pivot with $q$ evaluated on the normalized fractions.

$$
\begin{aligned}
Q_+&=\sum_{z_i>0}z_i u_i,\quad Q_-=\sum_{z_i<0}|z_i|u_i,\\
\widehat u_i&=\begin{cases}u_i\sqrt{Q_-/Q_+},&z_i>0,\\u_i\sqrt{Q_+/Q_-},&z_i<0,\\u_i,&z_i=0,\end{cases}
\qquad w_i=\frac{\widehat u_i}{\sum_{j\in S}\widehat u_j},\\
q&=\sum_{i\in S}z_iw_i,\qquad
k=\begin{cases}-,&q>0,\\+,&q<0,\end{cases}\\
v_i&=w_i+\mathbf1_{i=k}\frac{|q|}{|z_k|},\qquad
w_i^{\mathrm{new}}=\frac{v_i}{\sum_{j\in S}v_j}\quad(q\ne0).
\end{aligned}
$$

## `normalized_trial_reaction_affinity`

- Section: Equilibrium / Tangent-plane testing
- Status: Exact derivation
- Source: tangent_plane_trial_balance contracted with charge-conserving Bν=0
- Description: Normalized stationary trial affinity for a mole-changing reaction, products positive; μ_mech/RT+s is the total reduced chemical potential. The trial's normalized reaction direction differs from the amount-space reaction vector.
- Change note: π annihilates ν in amount space, not generally its normalized direction. The added full declaration restores original zero-affinity rows; the search trial need not have zero affinity.

$$
\mathbf B\boldsymbol\nu=0,\quad \mathbf z^{\mathsf T}\boldsymbol\nu=0
\ \Longrightarrow\
\boldsymbol\nu^{\mathsf T}\left(\frac{\boldsymbol\mu_{\mathrm{mech}}}{RT}+\mathbf s\right)
=k\,\mathbf e^{\mathsf T}\boldsymbol\nu,\qquad
\mathbf d_w=\boldsymbol\nu-\mathbf w\,\mathbf e^{\mathsf T}\boldsymbol\nu.
$$

## `present_phase_tangent_plane_identity`

- Section: Equilibrium / Tangent-plane testing
- Status: Exact derivation
- Source: Euler homogeneity of phase_helmholtz_amount_volume with chemical and pressure rows
- Description: Full present-phase identity on normalized compositions. a_V,p is the SI molar-volume column of residual reduced Helmholtz energy at unit amount; pressure-row error cannot be omitted. μ_mech contains ideal-density and residual chemical potentials without s.
- Change note: The charge term is retained until charge-neutral admission; approximate chemical equality alone does not force zero TPD.

$$
\begin{aligned}
r_{p,i}&=\frac{\mu_{\mathrm{mech},p,i}}{RT}+s_i-\pi_i-z_i\varphi_p,\qquad
r_{Pp}=v_p\left(\frac{1}{v_p}-a_{V,p}-\frac{P}{RT}\right),\\
t(\mathbf x_p,v_p)&=\mathbf x_p^{\mathsf T}\mathbf r_p
+\varphi_p\mathbf z^{\mathsf T}\mathbf x_p-r_{Pp}.
\end{aligned}
$$

## `tangent_plane_donor_descent`

- Section: Equilibrium / Tangent-plane testing
- Status: Exact derivation
- Source: First variation of system_gibbs_helmholtz_coordinates along conserved donor withdrawal
- Description: Withdraw βw from strictly positive donor p containing S and create βw in the trial, holding donor and trial molar volumes fixed. β and its capacity are mol; d_p is the per-mole slope of extensive G/RT.
- Change note: Compute the donor slope directly from physical gradients; chemical plane uncertainty cancels. A negative TPD without finite positive donor capacity is an unresolved plane trial.

$$
\begin{aligned}
\beta_{\max,p}&=\min_{i\in S}\frac{n_{p,i}}{w_i}>0,\\
d_p=\left.\frac{d(G_{\mathrm{split}}/RT)}{d\beta}\right|_{0}
&=\widetilde g(\mathbf w,v_t)+\mathbf s^{\mathsf T}\mathbf w
-\mathbf w^{\mathsf T}\left(\frac{\boldsymbol\mu_{\mathrm{mech},p}}{RT}+\mathbf s\right)+r_{Pp}\\
&=t(\mathbf w,v_t)-\mathbf w^{\mathsf T}\mathbf r_p
-\varphi_p\mathbf z^{\mathsf T}\mathbf w+r_{Pp}.
\end{aligned}
$$

## `frozen_plane_assemblage`

- Section: Equilibrium / Tangent-plane testing
- Status: Exact derivation
- Source: Frozen intensive states in the conserved Gibbs-dual identity, ADR 0012 D5
- Description: Minimize extensive reduced Gibbs change in mol on the original balance basis. Each fluid column is its phase composition mapped by B. A stoichiometric solid column uses its formula vector instead.
- Change note: Set present costs to zero and admit entering costs strictly below minus EQUILIBRIUM_ROW_RESIDUAL. Refuse dependent present columns. On a tied optimal face maximize amounts lexicographically in declaration order within present fluids, present solids, then entrants. This selects a vertex with independent positive columns.

$$
\begin{aligned}
c_j &= B x_j\ \text{or}\ B\nu_j, &
r_j &= g_j/(RT)-\lambda^\mathsf{T}c_j,\\
\min_{N\ge0}\quad &\sum_j r_jN_j &
\text{subject to}\quad &\sum_j c_jN_j=b.
\end{aligned}
$$

## `conserved_donor_transfer`

- Section: Equilibrium / Tangent-plane testing
- Status: Exact derivation
- Source: Conserved finite variation of system_gibbs_helmholtz_coordinates, ADR 0012 D5
- Description: Maximize trial amount ε in mol with withdrawals t from positive supported fluid inventories. Each donor remains neutral. Compare endpoints at the original T, P and standards and each donor's fixed molar volume. The trial molar Gibbs energy is g_w.
- Change note: The common plane cancels by moiety conservation even when species change. For a positive fraction θ below one, require the extensive reduced change to lie below minus its propagated error estimate.

$$
\begin{aligned}
\max_{\epsilon\ge0,\ 0\le t_p\le n_p}\quad &\epsilon &
\text{subject to}\quad &\sum_p B t_p=\epsilon B w,\quad z^\mathsf{T}t_p=0\quad(\forall p),\\
\frac{\Delta G}{RT}&=\sum_p\frac{G_p(n_p-\theta t_p)-G_p(n_p)}{RT}
+\theta\epsilon\frac{g_w}{RT}.
\end{aligned}
$$

## `tangent_plane_descent_uncertainty`

- Section: Equilibrium / Tangent-plane testing
- Status: Implementation convention
- Source: First-order propagation, Euler homogeneity and final-summation rounding
- Description: ε_tg estimates trial reduced molar energy error; ε_pμi donor reduced chemical error; ε_pP pressure-row error; ε_f feasibility/representation correction; ε_fp arithmetic. Include supplied standard-term uncertainty separately in the applicable energy/chemical terms. F_n and F_V denote native association derivative-floor estimates in unit-mol amount and SI volume columns. For the single full candidate amount correction, freeze ν_j^0=μ_j^0/(RT) at the parent; d=m¹−m⁰ is the stored update, u=δ−d its update-rounding discrepancy, m²=N′x′ the physical representation and m³=N′exp(ℓ′) its reported log representation. C_n is the applied and representation displacement in mol; ε_f is extensive G/(RT) on the request amount basis. Update rounding contributes only to ε_f, retaining nonzero uncertainty when a stored update rounds away. The molar slope estimate is conditional on the repaired donor. The extensive repair error enters the finite-split comparison.
- Change note: Report association residual/conditioning and Euler defect at reevaluated points. A maximum floor may replace each column floor with its scale retained. γ_m bounds final summation rounding only, not the EOS evaluator. Local first-order estimates are not certified enclosures.

$$
\begin{aligned}
q_j&=|m_j^2-m_j^1|+|m_j^3-m_j^2|,\qquad
C_n=\sum_j(|d_j|+q_j),\qquad
\epsilon_f=\sum_j(|d_j|+|u_j|+q_j)|\nu_j^0|,\\
E_d&=\epsilon_{tg}+\sum_i|w_i|\epsilon_{p\mu i}
+\epsilon_{pP}+\epsilon_{fp},\\
\epsilon_{tg,\mathrm{assoc}}&\approx\sum_i|w_i|F_{t,n_i}+|v_t|F_{t,V},\qquad
\epsilon_{pP,\mathrm{assoc}}\approx|v_p|F_{p,V},\\
\epsilon_{\mathrm{Euler}}&=\left|a^{\mathrm{res}}-\sum_i w_i a^{\mathrm{res}}_{n_i}-v a^{\mathrm{res}}_V\right|,\qquad
\epsilon_{\mathrm{sum}}\le\gamma_m\sum_j|\mathrm{term}_j|,\quad
\gamma_m=\frac{m\varepsilon_{\mathrm{mach}}}{1-m\varepsilon_{\mathrm{mach}}},\\
t&<0,\quad d_p<-E_d\quad\text{admit numerical slope descent only with all terms available;}
\quad d_p+E_{\mathrm{bound}}<0\quad\text{requires justified total bounds for proof}.
\end{aligned}
$$

## `conserved_finite_phase_split`

- Section: Equilibrium / Tangent-plane testing
- Status: Exact derivation
- Source: Component-conserving donor split of system_gibbs_helmholtz_coordinates
- Description: Finite split preserving every component and thus moieties and charge. The withdrawn donor is reclosed at the request pressure on its declared density branch; the trial keeps its own molar volume. Other phases are unchanged. ΔG/RT and E_Δ are extensive on the request's mol feed basis.
- Change note: Try β_max/2 and at most eight halvings, reevaluating physical points. Numerical descent requires actual conservation and a Gibbs decrease exceeding its propagated estimate; proof additionally requires justified feasibility and error bounds. A fixed donor volume is admissible for the minimized A+PV, but its mechanical penalty (g_vv>0 on a stable root) blocked useful finite descent within the bounded search; the reclosed donor volume also seeds the added declaration. With exact pressure closure and a smoothly continuing root, g_v=0 makes N_p g_v dv_p/dβ vanish, so the first-order donor slope is unchanged; no smooth path is claimed across a root-selection change.

$$
\begin{aligned}
\mathbf n'_p&=\mathbf n_p-\beta\mathbf w,\quad
\mathbf n_t=\beta\mathbf w,\quad N'_p=N_p-\beta,\quad
\mathbf x'_p=\frac{\mathbf n'_p}{N_p-\beta},\quad 0<\beta<\beta_{\max,p},\\
P_{\mathrm{EOS}}(T,\mathbf x'_p,v'_p)&=P,\quad V'_p=(N_p-\beta)v'_p,\quad V_t=\beta v_t,\quad
\mathbf n'_p+\mathbf n_t=\mathbf n_p,\\
\frac{\Delta G}{RT}&=(N_p-\beta)g(\mathbf x'_p,v'_p)+\beta g(\mathbf w,v_t)-N_p g(\mathbf x_p,v_p),
\quad g=\widetilde g+\mathbf s^{\mathsf T}\mathbf x,\\
\frac{\Delta G}{RT}&<-E_\Delta\quad\text{for numerically resolved finite descent with estimated uncertainty}.
\end{aligned}
$$

## `thermochemistry_from_reactions`

- Section: Reference thermochemistry / Declared derivations
- Status: Implementation convention
- Source: Minimum-norm conserved gauge as practised in MEA-Thermodynamics (evaluate_direct_absorption_heat.py, build_thermochemistry), made a declared native derivation
- Description: For an independent reaction-row matrix nu, the minimum-norm solution defines one declared gauge of reaction enthalpies. Adding a conserved-moiety vector preserves reaction enthalpies but does not determine absolute calorics.
- Change note: Gauge is a convention, not replacement evidence for missing enthalpies, entropies or heat capacities. Equilibrium invariance additionally requires consistent Gibbs reference functions. Native calorics on referenced reactions use `reference_species_calorics`, which anchors this gauge on supplied records and leaves only the ionic charge gauge.

$$
\boldsymbol{\nu}\,\mathbf{h}^{\circ}=\Delta_r\mathbf{h}^{\circ},\qquad \mathbf{h}^{\circ}=\boldsymbol{\nu}^{\mathsf T}\left(\boldsymbol{\nu}\boldsymbol{\nu}^{\mathsf T}\right)^{-1}\Delta_r\mathbf{h}^{\circ},\qquad \boldsymbol{\nu}\left(\mathbf{h}^{\circ}+\mathbf{B}^{\mathsf T}\mathbf{c}\right)=\Delta_r\mathbf{h}^{\circ}\ \text{for every }\mathbf{c}
$$

## `equilibrium_isobaric_heat_capacity`

- Section: Equilibrium / Caloric observables
- Status: Exact derivation
- Source: Total extensive enthalpy differentiated along the fixed-pressure equilibrium branch
- Description: Apparent isobaric heat capacity includes phase and reaction relaxation, normalized by the declared positive feed sum. Native actions use physical increments on a dimensionless path parameter; the auxiliary thermal increment is 1 K. Under a PH specification (free T, fixed P, enthalpy-target direction w_H with increment delta_H; P, feed and parameters held) the value and first action come from the temperature actions, and the parameter derivative holds H rather than T fixed.
- Change note: Equilibrium owns the phase-amount/enthalpy Taylor products. Parameter fitting consumes the value and first mixed thermal actions, dividing out physical increments before the affine optimizer map. Driven T/P or free T with a fixed-P enthalpy target, and a smooth regular branch, are required. No second apparent heat-capacity action or physical calorimetry is established.

$$
H=\sum_p n_p h_p,\qquad N_f=\sum_i n_{f,i},\qquad
c_{P,eq}=\frac{DH[w_T]}{N_f\delta_T},\qquad \delta_T=1\ \mathrm{K},
$$
$$
Dc_{P,eq}[w]=\frac{D^2H[w_T,w]}{N_f\delta_T}
-\frac{DH[w_T]DN_f[w]}{N_f^2\delta_T},\qquad
\partial_k c_{P,eq}=\frac{D^2H[w_T,w_k]}{N_f\delta_T\delta_k}\quad(DN_f[w_k]=0),
$$
$$
c_{P,eq}=\frac{\delta_H}{N_f\,DT[w_H]},\qquad
Dc_{P,eq}[w]=-\frac{\delta_H\,D^2T[w_H,w]}{N_f\,(DT[w_H])^2}-c_{P,eq}\frac{DN_f[w]}{N_f}\quad\text{(PH)}.
$$

## `formation_caloric_projection`

- Section: Reference thermochemistry / Declared derivations
- Status: Exact derivation
- Source: Declared species reference shifts and the Gibbs identity in homogeneous_free_energies.
- Description: A supplied species curve provides its declared enthalpy or entropy basis directly. A signed temperature-independent offset at its declared source anchor converts that quantity to the other basis. The Gibbs read requires both terms on the same basis.
- Change note: The ideal-gas offsets leave the residual quantities and heat capacities unchanged. An absolute standard entropy alone leaves its formation basis and offset unspecified. The last equality applies directly to supplied curves. A referenced reacting read projects its supplied anchors first, then must resolve the consumed neutral combination through reference_species_calorics.

$$
d h_i=h_{F,i}-h_{NF,i},\qquad d s_i=s_{F,i}-s_{NF,i},\qquad
g_b=h_b-Ts_b,\qquad
g_F-g_{NF}=\sum_i x_i(d h_i-Td s_i).
$$

## `reference_species_calorics`

- Section: Reference thermochemistry / Declared derivations
- Status: Exact derivation
- Source: Gibbs-Helmholtz and Gibbs derivatives, using standard_pressure_density_conversion and the anchored Gibbs construction
- Description: Supplied species records anchor density-standard Gibbs energy, enthalpy and entropy. Record-less species and every consumed derivative are completed through the same stoichiometric system. Its remaining null space, embedded into the full species vector with zeros on supplied-record coordinates, must lie in the full charge span, which cancels in electroneutral phases and neutral directions. The chemical rows' minimum-norm representative preserves affinities but cannot replace these caloric anchors. Present and zero-pinned solids with usable records supply dissolution rows from `solid_standard_calorics`. An inactive free solid supplies a row only when its usable record increases the rank of the missing-species system.
- Change note: The completion checks consistency with supplied records on the selected smooth interval. Each raw derivative retains its own admission status. The bounded reference inventory is T/P order at most four and T/P order at most three with one EOS-coordinate derivative and at most two with two. Source coefficients are evaluated at the path temperature. Missing anchors, an undetermined neutral combination, or a singular chart cannot be supplied by a gauge. Numerical availability is qualified by the retained notebook, not by this equation definition.

$$
g_{\rho,i}^{\circ}=h_{P,i}^{\circ}-T s_{P,i}^{\circ}
 +RT\ln\frac{RT\rho_0}{P_0}\quad(i\in S),\qquad \rho_0=1\ \mathrm{mol/m^3},\\
\boldsymbol\nu_D\mathbf f_D^{\circ}=\Delta_r\mathbf f_\rho-\boldsymbol\nu_S\mathbf f_S^{\circ},
\qquad\mathbf E_D\mathcal N(\boldsymbol\nu_D)\subseteq\operatorname{span}(\mathbf z),\\
L=\ln K_\rho=\ln K_{src}+A+C,\qquad
\Delta_r g_\rho=-RTL,\quad\Delta_r h_\rho=RT^2L_T,\quad
\Delta_r s_\rho=R(L+TL_T),\quad\Delta_r c_{p,\rho}=R(2TL_T+T^2L_{TT}),\\
h=\sum_i x_i(g_{\rho,i}^{\circ}-Tg_{\rho,i,T}^{\circ}+RT)+h^{res},\\
s=\sum_i x_i\left[-g_{\rho,i,T}^{\circ}+R-R\ln\frac{x_i\rho}{\rho_0}\right]+s_{TV}^{res},
\qquad c_p=\sum_i x_i(-Tg_{\rho,i,TT}^{\circ}+R)+c_p^{res}.
$$

Here $\mathbf E_D$ embeds record-less coordinates into the full species vector,
with zeros on supplied coordinates. A supplied ionic record fixes the global
charge gauge, so $\boldsymbol\nu_D$ must then have full column rank. When all
supplied species are neutral, a one-dimensional null space proportional to
$\mathbf z_D$ remains admissible.

For a raw T/P derivative of a reaction reference, all lower product terms remain:

$$
\partial_T^a\partial_P^b(-RT C)
=-R\left(TC_{ab}+aC_{a-1,b}\right).
$$

## `gibbs_conjugate_molar_volume`

- Section: Reference thermochemistry / Declared derivations
- Status: Exact derivation
- Source: Frozen-composition Gibbs derivatives and the anchored completion
- Description: The volume conjugate to system pressure includes the record-anchored standard pressure derivative. It is distinct from the EOS mechanical volume. Internal energy and frozen heat capacity use that same Gibbs volume.
- Change note: Frozen raw T/P partials eliminate density and association at fixed composition before following the solved composition path. The local volume chart requires finite v_G and finite nonzero v_G,P, with a regular EOS root and site Jacobian. Record v_G>0 and v_G,P<0 as stable-chart diagnostics alongside quotient conditioning; these signs do not restrict mathematical admission or establish global reacting stability. Fixed-source-pressure standards have zero system-pressure derivatives and reduce to the mechanical definitions. A zero or unresolved denominator is diagnosed before a negative disposition; it is never replaced by the mechanical volume.

$$
v_G=g_P=\rho^{-1}+\sum_i x_i g_{\rho,i,P}^{\circ},\qquad
V_G=\sum_p n_p v_{G,p},\qquad u_G=h-Pv_G,\\
c_{v,G}=\left(\frac{\partial u_G}{\partial T}\right)_{v_G,\mathbf x}
=c_p+T\frac{v_{G,T}^2}{v_{G,P}},\qquad
v_{G,T}=\left(\partial_Tv_G\right)_{P,\mathbf x},\quad
v_{G,P}=\left(\partial_Pv_G\right)_{T,\mathbf x}.
$$

## `ideal_enthalpy`

- Section: Reference thermochemistry / Ideal calorics
- Status: Exact derivation
- Source: Ideal-gas mixture calorics on declared component pressure-standard records
- Description: Molar ideal enthalpy is the linear mixture of component standard enthalpies.
- Change note: Every positive-fraction component, and any zero-fraction component perturbed by a composition direction, must have an available record on its selected source interval.

$$
h^{id}=\sum_i x_i h_i^{\circ}(T,P_0).
$$

## `ideal_internal_energy`

- Section: Reference thermochemistry / Ideal calorics
- Status: Exact derivation
- Source: Ideal-gas identity $h-u=RT$
- Description: Molar ideal internal energy on the same declared thermochemical basis as ideal enthalpy.
- Change note: No trial-pressure or density-standard offset is inserted into the physical value.

$$
u^{id}=h^{id}-RT.
$$

## `ideal_entropy`

- Section: Reference thermochemistry / Ideal calorics
- Status: Exact derivation
- Source: Ideal-gas mixture entropy at the phase's actual molar density
- Description: Molar ideal entropy from component pressure-standard entropies plus ideal mixing and density terms.
- Change note: Use $x_i\ln x_i\to0$ at zero amount; no logarithmic insertion derivative is promised there.

$$
s^{id}=\sum_i x_i\left[s_i^{\circ}(T,P_0)-R\ln\frac{x_i\rho RT}{P_0}\right].
$$

## `ideal_heat_capacity_cp`

- Section: Reference thermochemistry / Ideal calorics
- Status: Exact derivation
- Source: Ideal-gas mixture calorics
- Description: Molar ideal isobaric heat capacity is the linear mixture of component source correlations.
- Change note: Each source is evaluated only on its selected interval.

$$
c_p^{id}=\sum_i x_i c_{p,i}^{\circ}(T).
$$

## `ideal_heat_capacity_cv`

- Section: Reference thermochemistry / Ideal calorics
- Status: Exact derivation
- Source: Ideal-gas identity $c_p-c_v=R$
- Description: Molar ideal isochoric heat capacity on the same selected source intervals.
- Change note: It inherits ideal-$c_p$ availability.

$$
c_v^{id}=c_p^{id}-R.
$$

## `total_enthalpy`

- Section: Reference thermochemistry / Totals
- Status: Exact derivation
- Source: Michelsen and Mollerup 2007, ch. 2, residual-plus-ideal decomposition at fixed (T, V, n)
- Description: Enthalpy of a phase as the declared ideal reference part plus the residual part the residual EOS definition; reported on the P° basis of the declared thermochemistry. Unavailable without declared reference thermochemistry.
- Change note: System enthalpy sums the extensive fluid contributions and the pure-solid contributions $n_s h_s(T,P)$ from `solid_standard_calorics`.

$$
H=\sum_i n_i\,h^{\circ}_i(T)+H^{\mathrm{res}}(T,V,\mathbf{n}),\qquad H^{\mathrm{res}}=A^{\mathrm{res}}-T\left(\frac{\partial A^{\mathrm{res}}}{\partial T}\right)_{V,\mathbf{n}}+PV-nRT
$$

## `phase_enthalpy_contribution`

- Section: Reference thermochemistry / Totals
- Status: Exact derivation
- Source: Extensive products of `total_enthalpy` and `solid_standard_calorics` on the solved branch, differentiated by `implicit_sensitivity` and `implicit_second_action`
- Description: Each fluid phase p contributes its total molar enthalpy times its amount. Each pure solid s contributes its record enthalpy corrected to system pressure times its formula amount. Amounts in mol give J. With a common mol/s basis the same products give J/s. Subscripts a,b denote total directional derivatives of either product H = nh.
- Change note: The completed fluid reference already carries reaction enthalpies. A charge-gauge shift contributes zero in each electroneutral phase. Strict absence zeros every amount coefficient. At an entering limit the first product term can survive at n = 0.

$$
H_p=N_p h_p^{\rm tot},\qquad H_s=n_s[h_{s,\rm rec}(T)+V_s(P-p_{s,\rm rec})],\qquad
H_{\rm sys}=\sum_p H_p+\sum_s H_s,\\
H_a=n_a h+n h_a,\qquad H_{ab}=n_{ab}h+n_a h_b+n_b h_a+n h_{ab}.
$$

## `finite_addition_enthalpy`

- Section: Parameter regression / Enthalpy observations
- Status: Exact derivation
- Source: Closed-system enthalpy balance for a declared finite feed addition, using EqIDs `total_enthalpy`, `ideal_enthalpy` and `residual_enthalpy`
- Description: Signed total-system enthalpy increment per mole of total feed added between two declared equilibrium states, less the ideal-plus-residual feed enthalpy at its declared temperature, pressure, composition and branch. Each phase enthalpy uses EqID `total_enthalpy` on the declared thermochemistry's $P^{\circ}$ basis. Exothermic absorption is negative. A zero-pinned phase contributes zero and is not evaluated.
- Change note: Both endpoint problems share parameters, thermochemistry, ordered reactions and source reference. Their feed amounts differ by $n_{add}\mathbf y$ within the admission tolerance. Each endpoint may have its own specification and temperature, with referenced free-temperature endpoints consuming the shared native first caloric actions at their solved temperatures. Every feed species needs an ideal-gas record. The exact first action holds feed state and amount fixed, differentiates both endpoint phase amounts and enthalpies, and subtracts the feed residual action; ideal feed enthalpy is independent of fitted parameters. The observation is an enthalpy increment for free-pressure endpoints; interpreting it as measured heat is an energy-balance choice unless endpoints and feed are isobaric at one pressure. For the fixed-T/P saturation-capped declaration, the fixed analytical basis is N_b mol and source loading cap is alpha_LP mol/mol. The existing bubble rows compose n(alpha)=n0+N_b alpha y with (p_b-P)/P=0 through the same driver; ALG-EQUILIBRIUM owns the search and its limits. The endpoint enthalpy action includes movement of its feed. The source branch has zero endpoint-loading action; the saturation branch uses the loading coordinate action from EqID `implicit_sensitivity`. The eliminated ordinary-bubble check is alpha_s,v=-p_b,v/p_b,alpha at fixed physical P. Exact equality preserves heat but refuses its classical gradient, with one-sided loading action min(0,D alpha_s); unresolved nearby branches also refuse the gradient without changing the exact minimum. EqID `affine_parameter_coordinate_map` applies the coordinate map once.

$$
\Delta h_{add}=\frac{H^{(2)}-H^{(1)}}{n_{add}}-h_{feed},\qquad
H^{(k)}=\sum_{p\notin Z_k}n_p^{(k)}h_p^{(k)},\\
h_{feed}=h^{id}(T_f,\mathbf y)+h^{res}(T_f,P_f,\mathbf y;\theta),\\
\frac{d\Delta h_{add}}{d\theta}=\frac{1}{n_{add}}\sum_{k=1}^{2}\sigma_k\sum_{p\notin Z_k}
\left(\dot n_p^{(k)}h_p^{(k)}+n_p^{(k)}\dot h_p^{(k)}\right)
-\left.\frac{\partial h^{res}}{\partial\theta}\right|_{T_f,P_f,\mathbf y},\qquad
\sigma_1=-1,\quad\sigma_2=1.
\\
\alpha_e=\min(\alpha_{LP},\alpha_s),\quad n_{add}=N_b\alpha_e,\quad
Q=\frac{H_e-H_0}{N_b\alpha_e}-h_{feed},\\
Q_{v_j}=\frac{H_{e,v_j}-H_{0,v_j}}{N_b\alpha_e}-h_{feed,v_j}
-\frac{H_e-H_0}{N_b\alpha_e^2}\alpha_{e,v_j}.
$$


## `total_entropy`

- Section: Reference thermochemistry / Totals
- Status: Exact derivation
- Source: Michelsen and Mollerup 2007, ch. 2, ideal-gas mixture entropy at the phase volume plus the residual at fixed (T, V, n)
- Description: Entropy of a phase as the ideal-gas mixture entropy at the phase's own (T, V, n) plus the residual EOS entropy; reported on the P° basis of the declared thermochemistry, which enters only through the per-species s°. Unavailable without declared reference thermochemistry.
- Change note: Required total-property definition; registration does not establish implementation.

$$
S=\sum_i n_i\left[s^{\circ}_i(T,P^{\circ})-R\ln\frac{n_iRT}{VP^{\circ}}\right]+S^{\mathrm{res}}(T,V,\mathbf{n}),\qquad S^{\mathrm{res}}=-\left(\frac{\partial A^{\mathrm{res}}}{\partial T}\right)_{V,\mathbf{n}}
$$

## `total_internal_energy`

- Section: Reference thermochemistry / Totals
- Status: Exact derivation
- Source: Residual-plus-ideal decomposition at fixed $(T,V,\mathbf n)$
- Description: Molar total internal energy is the ideal value plus the residual EOS value and obeys the full pressure-volume identity.
- Change note: Unavailable without declared reference thermochemistry. These mechanical definitions apply to fixed-source-pressure standards. System-pressure references use the same record-anchored Gibbs volume in `gibbs_conjugate_molar_volume`.

$$
u=u^{id}+u^{res}=h-\frac{P}{\rho}.
$$

## `total_heat_capacity_cp`

- Section: Reference thermochemistry / Totals
- Status: Exact derivation
- Source: Residual-plus-ideal decomposition on a regular fixed-pressure branch
- Description: Molar total isobaric heat capacity combines ideal and residual values at the same state.
- Change note: It is unavailable when either input is unavailable, including a nonpositive mechanical denominator for the residual term.

$$
c_p=c_p^{id}+c_p^{res}.
$$

## `total_heat_capacity_cv`

- Section: Reference thermochemistry / Totals
- Status: Exact derivation
- Source: Residual-plus-ideal decomposition at fixed density
- Description: Molar total isochoric heat capacity combines ideal and residual values at the same state.
- Change note: For fixed-source-pressure standards this mechanical quantity does not inherit the fixed-pressure mechanical-stability condition. System-pressure references use frozen c_v,G on the regular local Gibbs-volume chart in `gibbs_conjugate_molar_volume`; it is not a reacting heat capacity at fixed total volume.

$$
c_v=c_v^{id}+c_v^{res}.
$$

## `transfer_free_energy`

- Section: Electrolyte reference states and reported activities
- Status: Source equation
- Source: [Figiel2025], transfer Gibbs-energy relation
- Description: Ion transfer free energy between compatible solvent reference states.
- Change note: Source and target must share temperature, pressure, phase, ions, and stoichiometry.

$$
\Delta G_{i,\mathrm{tr}}^{A\rightarrow B}
=RT\left(\ln\phi_{i,B}^{\infty}-\ln\phi_{i,A}^{\infty}\right).
$$

## `tunneling_transform`

- Section: Equilibrium
- Status: Documentation-only
- Source: [Pereira2012] Eq. 10 and 11
- Description: Exponential tunneling transform of the tangent-plane distance used by the source for the stage-I search from 10 nc random starts. Source search candidate; not an adopted discovery algorithm.
- Change note: Evaluate only within a separately reviewed search design using the shared thermodynamic owner.

$$
f_T(\tilde{\boldsymbol x}, v) = \big(\mathrm{TPD}(\tilde{\boldsymbol x}, v) - d^{*}\big)\exp\!\Big(\frac{p^{*}}{\|\tilde{\boldsymbol x} - \tilde{\boldsymbol x}^{*}\|}\Big),\qquad p^{*} = 10^{-3}.
$$

## `weighted_lagrangian_hessian`

- Section: Numerical methods
- Status: Exact derivation
- Source: Exact differentiation of the constrained objective used by the Ipopt eval_h callback
- Description: All primal coordinates and arbitrary callback multipliers are included. Lambda_opt denotes optimizer constraint multipliers, separate from embedded chemical balance/charge coordinates. Objective scaling never scales constraint curvature.
- Change note: Reconciled against transfer audit 2026-09-06; required mathematics, not an availability claim.

$$
\nabla_y^2\mathcal L_{\mathrm{opt}}=\mathrm{obj\_factor}\,\nabla_y^2 f(y)+\sum_j\Lambda_j^{\mathrm{opt}}\nabla_y^2 g_j(y).
$$

## `log_fugacity_coefficient_parameter_derivative`

- Section: Properties / Pressure-closed parameter actions
- Status: Exact derivation
- Source: Implicit differentiation of `pressure`, `compressibility_factor` and `log_fugacity_coefficient`; extensive residual Helmholtz Hessian including implicit association.
- Description: First physical-parameter columns at fixed temperature, pressure and component amounts.
- Change note: Requires positive finite pressure-density slope. Parameters use their native units; the volume is m³ for the declared amounts. Numerical qualification belongs to the electrolyte parameter-gradient analysis.

$$
V_a=-\frac{\phi_{Va}}{n/V^2+\phi_{VV}},\qquad
 g_{i,a}=\phi_{ia}+\left(\phi_{iV}-\frac1V\right)V_a,
\quad \phi=A^r/(RT),\quad g_i=\ln\varphi_i.
$$

## `electrolyte_activity_parameter_derivative`

- Section: Properties / Electrolyte reference actions
- Status: Exact derivation
- Source: `mean_ionic_activity_coefficient`, `molality_activity_conversion`, `practical_osmotic_coefficient` and `log_fugacity_coefficient_parameter_derivative`.
- Description: Molality-scale mean ionic activity, solvent activity and practical osmotic first parameter columns.
- Change note: Ionic reference columns are the terminal-pair limit of `reference_molality_sequence`, the exact derivative of the returned reference. Solvent columns subtract the same-T/P pure-solvent column, including the implicit density, association and dielectric/Born derivatives. Physical coordinates, composition, T/P and molar masses are held fixed. At pure solvent activity columns are zero; unavailable Phi has unavailable columns. Energies multiply ionic reference columns by RT in J/mol.

$$
\frac{\partial\gamma_\pm^{(m)}}{\partial\theta_a}
=\gamma_\pm^{(m)}\frac{\sum_k\nu_k(g_{k,a}-g^\infty_{k,a})}{\sum_k\nu_k},
\qquad \frac{\partial\Phi}{\partial\theta_a}
=-\frac{g_{s,a}-g^\mathrm{pure}_{s,a}}{M_s q},\qquad
\frac{\partial a_s}{\partial\theta_a}=a_s(g_{s,a}-g^\mathrm{pure}_{s,a}).
$$

## `dependent_born_diameter_derivative`

- Section: Parameter regression / Dependent hydration coordinate
- Status: Exact derivation
- Source: Implicit-function theorem applied to `infinite_dilution_solvation_energy` and `log_fugacity_coefficient_parameter_derivative`.
- Description: A Born diameter holds a declared single-ion solvation energy, with exact first columns contracted through the independent cross-family affine chart.
- Change note: Independent scalar holds only; nonzero scaled H_d, a declared bracket and both energy and diameter-correction criteria are required. Final acceptance uses the stored diameter without solving the equality again. Target uncertainty is fixed, not estimated.

$$
H=RT\ln\varphi_i^\infty-\Delta G_{i,\mathrm{target}}^\infty=0,
\qquad\frac{d d_i}{d\theta_a}=-\frac{H_a}{H_d},
\qquad J^\mathrm{opt}_{jc}=\sqrt{w_j}\,\frac{dr_j}{dy_j}\sum_r\frac{\partial y_j}{\partial\theta_r}D_{rc},
\quad D_{rc}=\frac{d\theta_r}{dv_c}.
$$

For the explicit targets $(\sigma_i,d_{\mathrm{packing},i},d_{\mathrm{DH},i})=(q,0.88q,0.88q)$,
the implicit-function contraction includes every independent raw column:

$$
\frac{d d_{\mathrm{Born},i}}{d v_j}
=-\frac{s_j\left(H_{\sigma_i}+0.88H_{d_{\mathrm{packing},i}}+0.88H_{d_{\mathrm{DH},i}}\right)}{H_{d_{\mathrm{Born},i}}}.
$$

## `robust_fit_objective`

- Section: Parameter regression / Robust estimation and priors
- Status: Implementation convention
- Source: [Ceres 2.2 loss functions](https://github.com/ceres-solver/ceres-solver/blob/2.2.0/include/ceres/loss_function.h) and the [approved #475 design](https://github.com/tannerpolley/epcsaft/issues/475#issuecomment-7567615903).
- Description: For data $D$ and stability requirements $S$, $z_i=\sqrt{w_i}r_i$ and $s_i=z_i^2$. A Gaussian block is on declared base values $q_k=o_k+d_k v_k$ in physical units. $F_{\rm input}$ is the measured-input term.
- Change note: $m_i$ is a bootstrap replication count. It multiplies the loss value while keeping its argument at the original measurement weight.

$$
F(v)=\tfrac12\sum_{i\in D}m_i\rho(s_i)+\tfrac12\sum_{i\in S}s_i+F_{\rm input}
     +\tfrac12\sum_b r_b^\mathsf{T}r_b,\qquad
r_b=L_b^{-1}(q_b-\mu_b),\qquad L_b L_b^\mathsf{T}=\Sigma_b .
$$

## `regression_global_trial`

- Section: Parameter regression / Global search
- Status: Implementation convention
- Source: [Storn and Price 1997](https://doi.org/10.1023/A:1008202821328) and the [approved #475 search design](https://github.com/tannerpolley/epcsaft/issues/475#issuecomment-7567615903).
- Description: For target $i$, sample distinct donors $r_1,r_2,r_3$, excluding $i$. Let $U_j$ be uniform on $[0,1)$ and $j_*$ one forced optimizer coordinate. The finite lower and upper bounds are $l_j,u_j$.
- Change note: Repair a component outside the box halfway between its parent and the violated bound. The complete objective in EqID: `robust_fit_objective` ranks successful trials.

$$
m_j=v_{r_1,j}+F_{\mathrm{DE}}(v_{r_2,j}-v_{r_3,j}),\qquad
w_j=\begin{cases}
m_j & U_j<CR\ \text{or }j=j_*,\\
v_{i,j} & \text{otherwise},
\end{cases}
\qquad
t_j=\begin{cases}
(v_{i,j}+l_j)/2 & w_j<l_j,\\
(v_{i,j}+u_j)/2 & w_j>u_j,\\
w_j & \text{otherwise}.
\end{cases}
$$

## `robust_fit_information`

- Section: Parameter regression / Robust estimation and priors
- Status: Implementation convention
- Source: [#475 design addendum](https://github.com/tannerpolley/epcsaft/issues/475#issuecomment-7568062908), with the [retained-subspace amendment](https://github.com/tannerpolley/epcsaft/issues/475#issuecomment-7568176932).
- Description: $j_i$ is the optimizer gradient of $z_i$, $P$ is the stacked prior Jacobian, and $I$ is the input Jacobian. The stability requirement withholds statistical covariance. The group sandwich uses the unreplicated sampling groups and excludes priors from the scores.
- Change note: The linearization omits residual second derivatives. With a proper residual likelihood and an absolute uncertainty model, its inverse is local information covariance or a local Laplace approximation with a prior. For a robust score the inverse is objective curvature and the sandwich supplies the local statistical estimate.

$$
\begin{aligned}
\psi_i&=z_i\rho'(s_i), & \psi'_i&=\rho'(s_i)+2s_i\rho''(s_i),\\
A&=\sum_{i\in D} m_i\psi'_i j_i j_i^\mathsf{T}+P^\mathsf{T}P+I^\mathsf{T}I,
&u_g&=\sum_{i\in g}\psi_i j_i,\\
C&=A^{-1},& C_R&=A^{-1}\left(\sum_g u_g u_g^\mathsf{T}\right)A^{-1}.
\end{aligned}
$$

## `pareto_scalarization`

- Section: Parameter regression / Local Pareto sweeps
- Status: Implementation convention
- Source: [#475 design §5](https://github.com/tannerpolley/epcsaft/issues/475#issuecomment-7567615903) and [objective actions §6](https://github.com/tannerpolley/epcsaft/issues/475#issuecomment-7568062908).
- Description: For disjoint positive-weight groups $G_k$, use dimensionless weighted residuals $z_i=\sqrt{w_i}r_i$ and optimizer columns $J_k=\partial z_{G_k}/\partial v$. Each $v^k$ is a local fit of group $k$ in the parameter box. The payoff table $P$ estimates the ideal $b$ and nadir $d$. Normalization requires positive ranges $s$.
- Change note: The epsilon constraint uses one primary group $p$ and level $0<e<1$. Augmented Chebyshev uses $\lambda_k>0$ and $\rho\ge0$. The epigraph variable $t$ is free because the local ideal can improve.

$$
\begin{aligned}
 f_k&=\tfrac12 z_{G_k}^{\mathsf T}z_{G_k}, &\nabla_v f_k&=J_k^{\mathsf T}z_{G_k},\\
 P_{kj}&=f_j(v^k), & b_j&=P_{jj},\quad d_j=\max_k P_{kj},\\
 s_j&=d_j-b_j, & h_j&=(f_j-b_j)/s_j,\\
 \min_v\ & f_p/s_p & h_k&\le e\quad(k\ne p),\\
 \min_{v,t}\ & t+\rho\sum_k\lambda_k h_k & \lambda_k h_k&\le t\quad(\text{all }k).
\end{aligned}
$$

## `parameter_profile_objective`

- Section: Parameter regression / Profile scans
- Status: Implementation convention
- Source: [Raue et al. 2009](https://doi.org/10.1093/bioinformatics/btp358).
- Description: Hold the base coordinate $q_k$ at $q$, reoptimize all nuisance coordinates in the original box $\mathcal B$, and compare the complete fitted objective to its value at the base fit $\hat v$.
- Change note: Each numerical grid point is a warm-started local fit and supplies an upper bound on the minimized objective. Crossings describe the connected interval around the base along the sampled branch.

$$
F_{\rm PL}(q)=\min_{v\in\mathcal B:\ q_k(v)=q}F(v),
\qquad \Delta(q)=2\,[F_{\rm PL}(q)-F(\hat v)],
\qquad \mathcal I_\alpha=\{q:\Delta(q)<\Delta_\alpha\}.
$$

## `regression_log_target`

- Section: Parameter regression / Joint log target
- Status: Implementation convention
- Source: [#475 design addendum §1](https://github.com/tannerpolley/epcsaft/issues/475#issuecomment-7568062908).
- Description: The joint unnormalized target uses EqID: `robust_fit_objective` on data, reconciled inputs and priors. The optimizer chart includes both parameter and active measured-input columns, with scale $d_j$ for each column.
- Change note: Return the two terms and exact gradient at the supplied point in the shared fit chart.

$$
\ell_{\rm data}=-\tfrac12\sum_{i\in D}m_i\rho(s_i)-F_{\rm input},\qquad
\ell_{\rm prior}=-\tfrac12\sum_b r_b^{\mathsf T}r_b,\qquad
\ell=\ell_{\rm data}+\ell_{\rm prior}=-F(v),\qquad
\nabla_v\ell=-\nabla_v F,\qquad \partial_{q_j}\ell=d_j^{-1}\partial_{v_j}\ell .
$$

## `regression_design_information`

- Section: Parameter regression / Local experimental design
- Status: Exact derivation
- Source: [#475 design §§6, 8](https://github.com/tannerpolley/epcsaft/issues/475#issuecomment-7567615903) and the [E-score amendment](https://github.com/tannerpolley/epcsaft/issues/475#issuecomment-7568176932).
- Description: $J$ and $P$ are the Gaussian weighted data and prior blocks. With measured inputs, project the joint parameter block, including the priors, onto the orthogonal complement of the whitened input-coordinate block before forming $M_0$. Candidate row $a_c$ uses the residual chart and declared weight at the supplied point. $X$ is the set of admitted prediction rows.
- Change note: The Jacobian SVD supplies rank before any squaring. For $p$ parameter columns, rank below $p$ in the augmented Jacobian gives $E=0$.

$$
\begin{aligned}
M_0&=J^{\mathsf T}J+P^{\mathsf T}P,& a_c&=\sqrt{w_c}\,\nabla_v r_c,& M_c&=M_0+a_c a_c^{\mathsf T},\\
\Delta_D(c)&=\ln\det M_c-\ln\det M_0=\ln(1+a_c^{\mathsf T}M_0^{-1}a_c),&
E(M_c)&=\lambda_{\min}(M_c),&
G(M)&=\max_{x\in X}a_x^{\mathsf T}M^{-1}a_x.
\end{aligned}
$$

## `group_bootstrap_weighted_objective`

- Section: Parameter regression / Group resampling
- Status: Exact derivation
- Source: Efron and Tibshirani 1993, §9.5, [An Introduction to the Bootstrap](https://doi.org/10.1201/9780429246593).
- Description: With ordinary least squares, the dimensionless group multiplicity scales the existing row weight. Each stability penalty keeps its base weight and every zero-weight row remains zero. A robust refit uses EqID: `robust_fit_objective`.
- Change note: Coordinates, holds and solver controls are inherited from the base fit.

$$
u_b^*=\operatorname*{argmin}_{\ell\le u\le h}\frac12
\left[\sum_{i\in\text{data}}m_{b,g(i)}w_i r_i(u)^2+
\sum_{i\in\text{stability}}w_i r_i(u)^2\right].
$$

## `gauss_newton_group_sandwich`

- Section: Parameter regression / Group resampling
- Status: Implementation convention
- Source: [White 1980](https://doi.org/10.2307/1912934) and [Liang and Zeger 1986](https://doi.org/10.1093/biomet/73.1.13), with the Gauss–Newton normal matrix for the bread.
- Description: Use the fit's weighted residuals and weighted Jacobian at the settled point. Sum scores within each positive-weight data group before taking outer products. D is the evaluated physical coordinate map and j is the exact optimizer derivative of a fixed-input observable.
- Change note: The exact least-squares Hessian is A + K. A local sampling interpretation requires independent exchangeable groups and negligible residual curvature on the scale of A. Linear residuals make K zero. Small residuals relative to model curvature or a correctly specified mean with regular zero-mean errors can make K negligible. Under systematic mean-model discrepancy K can persist as groups accumulate. The first-action fit does not evaluate K.

$$
A=\widetilde J^\mathsf T\widetilde J,\qquad
s_g=\sum_{i\in g}\widetilde J_i^\mathsf T\widetilde r_i,\qquad
C_R=A^{-1}\left(\sum_g s_gs_g^\mathsf T\right)A^{-1},
\qquad C_{R,\mathrm{phys}}=D C_R D^\mathsf T,
\qquad \operatorname{var}_R(y)=j C_R j^\mathsf T,\qquad
K=\sum_i w_i r_i\nabla^2 r_i,\qquad
\lVert A^{-1/2}K A^{-1/2}\rVert\ll1.
$$

## `group_bootstrap_refit_range`

- Section: Parameter regression / Group resampling
- Status: Exact derivation
- Source: [Hyndman and Fan 1996, definition 7](https://robjhyndman.com/papers/sample_quantiles.pdf), applied to the observed estimates and to extremal completions of the table.
- Description: Let Q_N(t) interpolate the sorted estimates at one-based position 1+(N-1)t. A table of B draws has M missing and N=B-M estimates. Predictions have their own missing count.
- Change note: The lower outer end puts all missing values below the estimates and the upper end puts them above. Both ends are withheld if z is negative. At an integer position only its endpoint value is used. At N=0 both ranges and the moments are withheld.

$$
\begin{aligned}
p &= \alpha/2,\qquad z=(B-1)p-M,\qquad k=\lfloor z\rfloor,\qquad f=z-k,\\
\mathrm{refit} &=\left[Q_N(p),Q_N(1-p)\right],\quad N>0,\\
\mathrm{outer} &=\left[
 (1-f)x_{(1+k)}+f x_{(2+k)},\;
 (1-f)x_{(N-k)}+f x_{(N-k-1)}
\right],\quad z\ge0,\ N>0.
\end{aligned}
$$

## `extensive_enthalpy_specification`

- Section: Equilibrium caloric specifications
- Status: Exact derivation
- Source: `total_enthalpy`, extensive phase summation and resolved-feed normalization
- Description: The H row sets total enthalpy in J for PH, TH and HS. Include present crystal amounts and their standard enthalpies in PH.
- Change note: Same-density total calorics use the supplied component anchors and standard pressure; the denominator uses the current feed and temperature. Source-referenced or record-less supports take each species' ideal part from the anchored g of `reference_species_calorics`, h_i = g_i - T g_i,T + RT, as a local Taylor polynomial at the current point.

$$
r_H=\frac{\sum_p N_p h_p^{tot}+\sum_s n_s h_s-H_{spec}}{N_{feed}RT}.
$$

## `extensive_volume_specification`

- Section: Equilibrium volume specifications
- Status: Exact derivation
- Source: Paterson, Stenby and Yan (2023), doi:10.1016/j.fluid.2023.113795, Eq. (2), Tables 1–2; extensive phase summation
- Description: The V row applies to TV, UV and PV. For reacting fluids use fixed-source standards so that the pressure derivative of equilibrated G equals the mechanical volume. Phase molar volume is v_p [m³/mol], phase amount N_p [mol], and the target is an extensive volume [m³].
- Change note: The volume row uses the shared packing/amount geometry and its exact derivatives, including the moving target denominator. For TV the physical potential is total Helmholtz energy. The displayed inventory term uses the independent component basis. For reactions replace it by the independent conserved rows and include the per-phase charge constraints and multiplier curvature. The volume constraint is retained in the physical stability tangent; pressure and chemical duals are excluded from that tangent's coordinates.

$$
r_V=\frac{\sum_p N_pv_p-V_{spec}}{V_{spec}},\qquad
\frac{\partial r_V}{\partial V_{spec}}=-\frac{\sum_p N_pv_p}{V_{spec}^2},\qquad
\mathcal L=\frac{A_{tot}+P(\sum_pN_pv_p-V_{spec})}{RT}
-\sum_i\lambda_i(\sum_pN_px_{pi}-n_{feed,i}).

$$

## `extensive_internal_energy_specification`

- Section: Equilibrium caloric specifications
- Status: Exact derivation
- Source: Paterson, Stenby and Yan (2023), doi:10.1016/j.fluid.2023.113795, Eq. (2), Tables 1–2; `total_internal_energy`, Gross and Sadowski (2001) Eq. (A.46) with H=U+PV
- Description: The U row applies to UV, PU and TU. For UV, total energy in J and volume in m³ determine T and P on conserved inventories with individual phase neutrality. Fixed-source reaction standards and consistent thermochemistry give U = H − PV.
- Change note: The shared caloric geometry supplies exact U derivatives. Internal energy uses EOS pressure, not the independent common-pressure coordinate before pressure closure. For UV the driver solves the conserved rows and qualifies entropy curvature on their physical tangent. T_* and P_* are held fixed when differentiating the physical Lagrangian; mu_i,* uses the declared thermochemical reference. Its reported potential is -S_tot/R.

$$
u_p=h_p^{ig}-RT-RT^2(a_p^{res})_T,\qquad
r_U=\frac{\sum_pN_pu_p-U_{spec}}{N_{feed}RT},\qquad
\mathcal L_*=-\frac{S_{tot}}{R}+\frac{U_{tot}+P_*V_{tot}-\sum_i\mu_{i,*}n_i}{RT_*}.
$$

## `extensive_entropy_specification`

- Section: Equilibrium caloric specifications
- Status: Exact derivation
- Source: `total_entropy`, extensive phase summation and resolved-feed normalization
- Description: The S row sets total entropy in J/K for PS, TS and HS. Include present crystal amounts and their standard entropies in PS.
- Change note: Same-density ideal and residual entropy share the supplied component anchors and standard pressure; zero pinned amounts contribute zero. Source-referenced or record-less supports use s_i = R - g_i,T - R ln(x_i rho/rho_0) from the anchored g of `reference_species_calorics`.

$$
r_S=\frac{\sum_p N_p s_p^{tot}+\sum_s n_s s_s-S_{spec}}{N_{feed}R}.
$$

## `path_tangent`

- Section: Equilibrium critical and envelope conditions
- Status: Exact derivation
- Source: Differentiation of the defining rows along a regular curve, Keller (1977) pseudo-arclength continuation.
- Description: Remove the section from the square system in y (including duals) to obtain F with one fewer row than columns. Use the signed seed axis or the previous tangent weighted in the current diagonal metric W as border b. The physical norm must be positive.
- Change note: The border fixes orientation. Zero metric weights exclude auxiliary coordinates from length while retaining their derivatives in the solve.

$$
\begin{bmatrix}F_y\\ b^T\end{bmatrix}v=
\begin{bmatrix}0\\1\end{bmatrix},\qquad
t=v/\sqrt{v^T W v}.
$$

## `arclength_section`

- Section: Equilibrium critical and envelope conditions
- Status: Exact derivation
- Source: Keller (1977) pseudo-arclength continuation, tangent hyperplane through the predictor.
- Description: At accepted state k freeze its unit tangent and metric. Advance by dimensionless step h and close the defining rows with one affine section.
- Change note: A bound or target section replaces this row. The affine row contributes no second derivative.

$$
y_* = y_k + h t_k,\qquad t_k^T W_k(y-y_*)=0.
$$

## `critical_equations`

- Section: Equilibrium critical and envelope conditions
- Status: Source equation
- Source: Heidemann and Khalil 1980, AIChE J. 26, 769–779 (doi:10.1002/aic.690260510); Michelsen 1980, Fluid Phase Equilib. 4, 1–10, pp. 7–8, Eqs. 24–26; normalized amount perturbation as in the FeOs "Stability and critical points" documentation
- Description: Necessary critical conditions of one neutral nonreactive phase on a positive feed z at fixed (T, V), with F = A/(RT), n the phase amounts, unknown mode u, D = diag(sqrt z) and w = D u; T and P are free and the pressure row closes P.
- Change note: Ideal parts Q_ij = δ_ij/n_i and F_ijk = −δ_ijk/n_i²; residual parts are the extensive residual contractions E2–E5. ∂c/∂u_j = 3 sqrt(z_j) F_nnn[w,w,e_j] and ∂²c/∂u_i∂u_j = 6 sqrt(z_i z_j) F_nnn[w,e_i,e_j]. A solution is a critical-equation candidate: the conditions certify no stability.

$$
M=DQD,\quad Q=F_{nn},\quad Mu=0,\quad u^{T}u-1=0,\quad c=F_{nnn}[w,w,w]=0.
$$

## `diffusive_spinodal`

- Section: Equilibrium critical and envelope conditions
- Status: Source equation
- Source: Michelsen (1980), Fluid Phase Equilib. 4, 1–10, pp. 7–8, Eqs. 24–26; Heidemann and Khalil (1980), doi:10.1002/aic.690260510; the Hessian and mode normalization of `critical_equations`, without its critical cubic condition
- Description: At specified T and positive full-support composition x of a neutral nonreacting mixture, find density rho and normalized mode u. At unit amount n=x, V=1/rho, F=A/(RT), Q=F_nn and D=diag(sqrt(x)), M=DQD must have one lowest zero eigenvalue and all other eigenvalues resolved positive. P is the EOS pressure at that state.
- Change note: The density derivative is r_l=-V D F_nnV D u for l=ln(rho); the mode columns are M. Exact row curvature consumes E4. The fixed-composition fold sets the density derivative of the lowest eigenvalue to zero; it does not generally set the null-mode critical cubic to zero.

$$
 r=M u=0,\qquad u^T u-1=0,\qquad
 J_{(\ell,u)}=\begin{bmatrix}-V D F_{nnV}D u&M\\0&2u^T\end{bmatrix}.
$$

## `envelope_local_condition`

- Section: Equilibrium critical and envelope conditions
- Status: Source equation
- Source: Michelsen 1980, Fluid Phase Equilib. 4, 1–10, pp. 2–4, Eqs. 9 and 14–18 (selectable specification and local parametrization), adapted to the raw T/P chart
- Description: One scalar row of an envelope cell (a finite feed phase and an incipient phase pinned at zero amount, T and P free): the selected comparison coordinate minus its target s, with T_unit = 1 K, P_unit = 1 Pa and K_k = x_k^inc/x_k^feed.
- Change note: ∂row/∂s = −1. The ln T and ln P rows have second derivatives −1/T² and −1/P²; the ln K row is a difference of log-composition coordinates and is affine.

$$
\ln(T/T_{unit})-s=0,\quad \ln(P/P_{unit})-s=0,\quad \ln x_k^{inc}-\ln x_k^{feed}-s=0.
$$

## `azeotrope_condition`

- Section: Equilibrium critical and envelope conditions
- Status: Source equation
- Source: equal phase compositions at a homogeneous azeotrope (Gibbs–Konovalov); FeOs `PhaseEquilibrium.binary_azeotrope` as the independent implementation for the binary case
- Description: The C − 1 rows of a binary or ternary homogeneous azeotrope cell (a free feed phase and an incipient phase pinned at zero amount, exactly one of T and P free) that replace the first C − 1 species balances; the remaining balance is the total amount, and the declared feed composition is only the seed.
- Change note: The rows are affine in the log-composition chart and add no Hessian. The C-th equality follows from the two normalization rows.

$$
\ln x_k^{inc}-\ln x_k^{feed}=0,\quad k=\text{support}[0..C-2],\qquad \sum_p N_p\sum_i x_{p,i}-N_{feed}=0.
$$

## `heteroazeotrope_condition`

- Section: Equilibrium critical and envelope conditions
- Status: Exact derivation
- Source: Component conservation for vapor with the composition of the combined liquid inventory.
- Description: Two free liquid amounts N_a and N_b in mol and a zero-pinned vapor v share equilibrium. Retain total amount and replace the independent component balances by log composition differences.
- Change note: Both liquid amounts must be resolved positive. Normalization supplies the last composition equality.

$$
\ln x_{v,i}-\ln\left(\frac{N_a x_{a,i}+N_b x_{b,i}}{N_a+N_b}\right)=0,\quad
i=1,\ldots,C-1,\qquad N_a+N_b=N_{\rm feed}.
$$

## `solid_standard_gibbs`

- Section: Equilibrium pure stoichiometric solids
- Status: Exact derivation
- Source: dissolution S(s) = Σ_i ν_{s,i} A_i with Σ_i ν_{s,i} μ_i° − μ_s° = −RT ln K_s; the density-basis constant from `neutral_reaction_reference_transfer` at the source standard pressure P°
- Description: Standard Gibbs energy of a pure stoichiometric solid at unit activity on its pure-solid standard state, with g_i the compiled fluid standard vector, ln K_s^ρ the sourced dissolution constant converted on the charge-neutral fluid-side stoichiometry at the declared reference pressure P°, and V_s the declared solid molar volume.
- Change note: P° is required, so ∂g_s/∂P = V_s exactly at fixed T; a transfer at system pressure would add the dissolved ions' infinite-dilution partial molar volume. Only ln K_s is physical: a shift of g_i along the balance row space moves the objective by a constant. Solved-state actions carry ln K_s^ρ as its second-order Taylor term in T and the active EOS parameters about the solved state, so T, P and parameter actions reach order two; V_s(P − P°)/RT is exact. A declared solid caloric record anchors the neutral fluid combination through `solid_standard_calorics`. The ASL property record's solid row is ℓ_s = ln K_s^ρ(T, P°) + V_s(P − P°)/RT − Δν ln(P/(RTρ°)), ρ° = 1 mol/m³, so a present solid satisfies Σ_i ν_{s,i}(ln x_i + ln φ_i) = ℓ_s.

$$
g_s(T,P)=\sum_i\nu_{s,i}\,g_i(T)+RT\ln K_s^{\rho}(T,P^\circ)+V_s\,(P-P^\circ).
$$

## `cage_hydrate_affinity`

- Section: Equilibrium cage hydrates
- Status: Exact derivation
- Source: Independent single-occupancy cages of van der Waals and Platteeuw (1959), two-parameter guest law and liquid reference of Antunes et al. (2018), Eq. 4 and Table 2, and ADR 0013.
- Description: Per mole of lattice water, $g_\beta$ is the empty-lattice potential from `solid_standard_gibbs` with water coefficient +1, pure-liquid reference at positive $P^\circ$ and absolute molar volume $V_\beta$. The water chemical potential includes $+RT\ln a_w$. Each cage family has multiplicity $\nu_m$ per water. Use fugacity in Pa, $A$ in K/Pa, and $B,T$ in K. The solution plane $\lambda B_j$ and species standard $g_j^\rho/(RT)$ share the density gauge with unit reference density in mol/m³.
- Change note: An excluded guest or a species removed by inventory has zero weight. Empty cages give zero saturation contribution. Hydration number is undefined at zero total uptake. The fixed-TP zero pin leaves fluid balances unchanged.

$$
\begin{aligned}
\ln(f_j/\mathrm{Pa}) &= \lambda B_j-g_j^\rho/(RT)+\ln(RT\rho^\circ/\mathrm{Pa}),\qquad f_j=x_j\phi_jP,\\
C_{mj} &= (A_{mj}/T)\exp(B_{mj}/T),\qquad Z_m=1+\sum_j C_{mj}f_j,\\
\theta_{m0}&=1/Z_m,\qquad \theta_{mj}=C_{mj}f_j/Z_m,\qquad q_j=\sum_m\nu_m\theta_{mj},\\
n_{\rm hyd}&=1/\sum_j q_j\quad(\sum_j q_j>0),\qquad \Delta_H=\sum_m\nu_m\ln Z_m,\\
A_H/(RT)&=(\mu_w-g_\beta)/(RT)+\Delta_H,\qquad \mathrm{SI}_H=A_H/(RT\ln 10).
\end{aligned}
$$

## `cage_hydrate_gibbs`

- Section: Equilibrium cage hydrates
- Status: Exact derivation
- Source: Independent single-occupancy partition function in `cage_hydrate_affinity` and constrained Gibbs minimization under ADR 0013.
- Description: $N_H$ counts moles of lattice water. Each occupied slot carries the guest standard on the fluid density gauge. $B_{ri}$ is conserved quantity $r$ per mole of species $i$. The sums include only admitted guests on the active support.
- Change note: The present phase has independent log fractions $u_{ms}=\ln\theta_{ms}$ including the empty slot. Stationarity under the balances and cage normalizations recovers the occupancy law and zero affinity.

$$
\begin{aligned}
\frac{G_H}{RT}&=N_H\left[\frac{g_\beta}{RT}+\sum_m\nu_m\left(\theta_{m0}u_{m0}+
\sum_j\theta_{mj}\left[\frac{g_j^\rho}{RT}-\ln(C_{mj}RT\rho^\circ)+u_{mj}\right]\right)\right],\\
b_{r,H}&=N_H\left(B_{rw}+\sum_m\nu_m\sum_j\theta_{mj}B_{rj}\right),\\
1&=\theta_{m0}+\sum_j\theta_{mj},\qquad u_{mj}-u_{m0}=\ln(C_{mj}f_j).
\end{aligned}
$$

## `fusion_log_k_law`

- Section: Equilibrium pure stoichiometric solids
- Status: Exact derivation
- Source: Prausnitz, Lichtenthaler and de Azevedo, Molecular Thermodynamics of Fluid-Phase Equilibria, 3rd ed. (1999), §11.2, Eqs. 11-5–11-13, pp. 663–665.
- Description: Dissolution of one mole of pure solid into pure liquid at melting pressure $P_m$. The molar heat capacity difference $\Delta c_p=c_{p,L}-c_{p,s}$ is constant at $P_m$. The melting enthalpy $\Delta h_m$ is positive.
- Change note: The natural-log polynomial uses $T_m$ as reference and $d=e=f=0$. Require $T_m$ within the declared interval and positive heat of fusion at both ends.

$$
L(T)=\ln K_s=a+b/T+c\ln(T/T_m),\quad
a=\frac{\Delta h_m}{RT_m}-\frac{\Delta c_p}{R},\quad
b=\frac{\Delta c_p T_m-\Delta h_m}{R},\quad c=\frac{\Delta c_p}{R},\\
L(T_m)=0,\qquad RT^2 L'(T)=\Delta h_m+\Delta c_p(T-T_m).
$$

## `implied_solid_calorics`

- Section: Equilibrium pure stoichiometric solids
- Status: Exact derivation
- Source: Gibbs–Helmholtz derivative of `solid_standard_gibbs` at fixed pressure for a pure liquid reference at $P_m$, followed by the Clapeyron equation.
- Description: At constant solid molar volume $V_s$, the pressure correction contributes to enthalpy alone. Ideal-gas enthalpies cancel between the fluid $F$ and reference liquid at the same temperature. Differences are fluid minus solid per mole.
- Change note: On coexistence, equal Gibbs energies give $\Delta s=\Delta h/T$. The derivative applies to any admitted dissolution polynomial and supplies no independent crystal record for `solid_standard_calorics`.

$$
h_s=h_L(T,P_m)-RT^2 L'(T)+V_s(P-P_m),\quad
s_s=s_L(T,P_m)-RL(T)-RTL'(T),\\
\Delta h=h_F^{\rm res}(T,P)-h_L^{\rm res}(T,P_m)+RT^2 L'(T)-V_s(P-P_m),\\
\Delta v=v_F-V_s,\qquad \frac{dP}{dT}=\frac{\Delta h}{T\Delta v}.
$$

## `solid_standard_calorics`

- Section: Equilibrium pure stoichiometric solids
- Status: Exact derivation
- Source: Gibbs–Helmholtz with the constant-volume pressure correction in `solid_standard_gibbs`; Chase 1998, NIST-JANAF Thermochemical Tables, for halite at 1 bar.
- Description: The record supplies solid enthalpy, entropy and isobaric heat capacity at its source pressure. The solid's dissolution constant anchors the neutral fluid density-standard Gibbs combination. The extensive solid enthalpy is its amount times its molar enthalpy at system pressure.
- Change note: The record is evaluated at its source pressure on its owned temperature interval. The fixed source pressure of the dissolution constant sets the completion row. A zero-pinned solid retains that row. A strictly absent candidate needs no own record for its zero contribution.

$$
g_s^\circ(T)=h_{\rm rec}(T)-Ts_{\rm rec}(T)+V_s(P^\circ-p_{\rm rec}),\qquad
\sum_i\nu_{s,i}g_{\rho,i}^\circ(T)=g_s^\circ(T)-RT\ln K_s^\rho(T,P^\circ),\\
h_s(T,P)=h_{\rm rec}(T)+V_s(P-p_{\rm rec}),\quad s_s(T,P)=s_{\rm rec}(T),\quad
c_{p,s}(T)=c_{p,\rm rec}(T),\qquad H_{\rm sys}=\sum_p N_p h_p^{\rm tot}+\sum_s n_s h_s.
$$

## `solid_saturation_index`

- Section: Equilibrium pure stoichiometric solids
- Status: Exact derivation
- Source: affinity of dissolution at the solved fluid state; with `chemical_potential_stationarity`, Σ_i ν_{s,i} μ_i = RT λ·(Bν_s) because Σ_i ν_{s,i} z_i = 0
- Description: Saturation index of solid s in decades; at the optimizer endpoint its scaled affinity is the bound multiplier, z_s = −A_s/RT, and the row g_s/RT − λ·Bν_s = 0 holds for a present solid.
- Change note: A Pinned(0) solid reports SI_s at the solved fluid state without a coordinate or row.

$$
\mathrm{SI}_s=\frac{A_s}{RT\ln 10},\qquad \frac{A_s}{RT}=\frac{\sum_i\nu_{s,i}\mu_i-g_s}{RT}=\boldsymbol\lambda\cdot(\mathbf B\boldsymbol\nu_s)-\frac{g_s}{RT}.
$$

## `solid_amount_complementarity`

- Section: Equilibrium pure stoichiometric solids
- Status: Exact derivation
- Source: KKT conditions of the Gibbs minimum with the bound n_s ≥ 0 and no stationarity row for n_s
- Description: Complementarity between the solid amount n_s (mol) and its saturation index; the optimizer's returned bound multiplier of n_s on the extensive objective G/RT is z_s = −A_s/RT, so (n_s/N_feed) z_s is the barrier parameter at an interior-point endpoint.
- Change note: The provisional endpoint test n_s/N_feed > z_s selects a saturation row, otherwise n_s = 0. S6 reduces dependent supports before polish and repairs the classified system in at most N_s + 1 rounds. Weak activity requires `solid_boundary_complementarity_action`.

$$
n_s\ge 0,\qquad \mathrm{SI}_s\le 0,\qquad n_s\,\mathrm{SI}_s=0.
$$

## `solid_boundary_complementarity_action`

- Section: Equilibrium pure stoichiometric solids
- Status: Exact derivation
- Source: Directional reduction of `solid_amount_complementarity` using `implicit_sensitivity` and `solid_saturation_index` at a common zero of the indicators in `boundary_event_indicator` ([solids study §3.12](https://github.com/tannerpolley/epcsaft-validation/blob/main/research/2026-12-frontier-eos-program/03b-calorics-brines-ranked-experiments-and-solids.md), Eq. 3.63)
- Description: For weak solids at u = d = 0, let F(w,u,q) = 0 be the regular rows with nonsingular J = F_w and q the external controls moving at rate v. Amount fractions u use feed moles. Dual slack d is in natural-log units. Orthogonality holds componentwise for the entering direction.
- Change note: Solve against J for the forcing and each column. Apply the complementarity problem separately to v and −v. A nonunique face can identify totals without determining individual slopes.

$$
u_s=\frac{n_s}{N_{\rm feed}},\qquad d_s=-\ln(10)\,\mathrm{SI}_s,\qquad
h=(d_q-d_wJ^{-1}F_q)v,\qquad M=d_u-d_wJ^{-1}F_u,\\
0\le\dot u\ \perp\ \dot d=h+M\dot u\ge0,\qquad
J\dot w=-F_qv-F_u\dot u,\qquad \dot n_s=N_{\rm feed}\dot u_s.
$$

## `fluid_species_amount_complementarity`

- Section: Declared fluid equilibrium
- Status: Exact derivation
- Source: KKT conditions of the declared Gibbs minimum with nonnegative phase-component amounts and the balance and charge multipliers of `chemical_potential_stationarity`
- Description: The dimensionless chemical row is the physical chemical potential over RT minus the moiety and charge multiplier terms. Its product with phase-component amount per mole of feed is the physical complementarity residual.
- Change note: For a held species, the classified point solves a fixed log-fraction row. A positive physical row establishes the bound sign, and the actual product must meet the caller's row criterion. The stationarity claim applies to the classified program at the fixed fraction.

$$
a_{pi}=\frac{\mu_{pi}}{RT}-\sum_k B_{ki}\lambda_k-z_i\phi_p,\qquad
n_{pi}=N_px_{pi}\ge0,\qquad a_{pi}\ge0,\qquad
c_{pi}=\frac{N_px_{pi}}{N_{\mathrm{feed}}}a_{pi}=0.
$$

## `solid_material_balance`

- Section: Equilibrium pure stoichiometric solids
- Status: Exact derivation
- Source: `material_balance` with the solids' moiety columns
- Description: Conserved-moiety balance over the fluid phases and the free solid amounts; the solid term adds n_s g_s/RT to the objective and is linear in n_s, so it adds no curvature.
- Change note: No upper bound on n_s: the balance bounds it.

$$
\sum_p N_p\,\mathbf{B}\,\mathbf{x}_p+\sum_s n_s\,\mathbf{B}\boldsymbol\nu_s=\mathbf{B}\,\mathbf{n}_{\mathrm{feed}}.
$$

## `molality_ionic_strength`

- Section: Electrolyte reference states and reported activities
- Status: Source equation
- Source: [IUPAC Gold Book, ionic strength, I03180](https://goldbook.iupac.org/terms/view/I03180), molality-basis definition; Green Book, 2nd ed., p. 50
- Description: Ionic strength per kilogram of the declared solvent; all charged species present contribute.
- Change note: Uses species molality from molality_activity_conversion, independently of the solutes naming a fit domain.

$$
I=\frac12\sum_{z_i\ne0}m_i z_i^2.
$$

## `neutral_transport_reference`

- Section: Homogeneous transport
- Status: Source equation
- Source: [Lötgering-Lin et al. (2018), Eqs. 3–10](https://doi.org/10.1021/acs.iecr.7b04871), [FeOs collision integrals](https://github.com/feos-org/feos/blob/a508463cb4a41a15411cb90e9b4146c44b47d688/crates/feos/src/pcsaft/eos/mod.rs#L200-L214)
- Description: Residual molar entropy per segment, collision integrals and reference mixing for neutral molecular PC-SAFT. Use $a^r=A^r/(n_\mathrm{mol}RT)$, $E_i=\epsilon_i/k_B$ in K, $t_i=T/E_i$, $M_i$ in kg/mol and $\sigma_i(T)$ in m before the hard-sphere correction.
- Change note: Both Wilke sums include only supported species. The common entropy includes the complete residual energy.

$$
\begin{aligned}
\bar m&=\sum_i x_i m_i,\quad y_i=x_im_i/\bar m,\quad s=-[a^r+T(\partial_T a^r)_{\rho,x}]/\bar m,\\
\Omega_{11}(t)&=1.06036t^{-0.15610}+0.19300e^{-0.47635t}+1.03587e^{-1.52996t}+1.76474e^{-3.89411t},\\
\Omega_{22}(t)&=1.16145t^{-0.14874}+0.52487e^{-0.77320t}+2.16178e^{-2.43787t}
-0.0006435t^{0.14874}\sin(18.0323t^{-0.76830}-7.27371),\\
\Phi_{ij}(r)&=\frac{[1+\sqrt{r_i/r_j}(M_j/M_i)^{1/4}]^2}{\sqrt{8(1+M_i/M_j)}},\qquad
\mathcal W(r)=\sum_i\frac{x_i r_i}{\sum_j x_j\Phi_{ij}(r)}.
\end{aligned}
$$

## `entropy_scaled_viscosity`

- Section: Homogeneous transport
- Status: Source equation
- Source: [Lötgering-Lin et al. (2018)](https://doi.org/10.1021/acs.iecr.7b04871) and [2015 pure reference](https://doi.org/10.1021/acs.iecr.5b01698)
- Description: Dynamic viscosity in Pa s with the molecular cubic. The pure segment cubic divides the kinetic reference by $\sqrt{m_i}$.
- Change note: The two fits have distinct coefficient declarations.

$$
r_i^\eta=\frac{5\sqrt{M_i k_BT/(\pi N_A)}}{16\sigma_i^2\Omega_{22}(t_i)},\qquad
\ln(\eta/\mathcal W(r^\eta))=x\cdot A+y\cdot(Bs+Cs^2+Ds^3).
$$

## `entropy_scaled_conductivity`

- Section: Homogeneous transport
- Status: Source equation
- Source: [Hopp and Gross (2019), Eqs. 3–5](https://doi.org/10.1021/acs.iecr.9b04289) and [Hopp thesis, Eq. 6.7, Tables 6.2, 6.4, 6.12](https://doi.org/10.18419/opus-13278)
- Description: Thermal conductivity in W/(m K) with $d_i=\sigma_i/(10^{-10}\mathrm{m})$, $M_{g,i}=1000M_i$ and $u_i=t_i/m_i$.
- Change note: R6.B2 122 uses common mixture entropy in the internal switch and polynomial.

$$
\begin{aligned}
r_i^\lambda&=\frac{0.083235\sqrt{Tm_i/M_{g,i}}}{d_i^2\Omega_{22}(t_i)}
+10^{-5}m_i^2d_i^3E_i(-0.0167141u_i+0.0470581u_i^2)e^{2s},\\
\ln(\lambda/\mathcal W(r^\lambda))&=x\cdot(A+Ds^2)+y\cdot[Bs+C(1-e^s)].
\end{aligned}
$$

## `entropy_scaled_self_diffusion`

- Section: Homogeneous transport
- Status: Source equation
- Source: [Hopp et al. (2018), Table 1 and Eqs. 2–4](https://doi.org/10.1021/acs.iecr.8b02406) and [FeOs five-term correlation](https://github.com/feos-org/feos/blob/a508463cb4a41a15411cb90e9b4146c44b47d688/crates/feos/src/pcsaft/eos/mod.rs#L279-L319)
- Description: Pure self-diffusion in m²/s with molar density $\rho$ in mol/m³.
- Change note: Three and five coefficients select distinct references and exponents.

$$
\begin{aligned}
r_D&=\frac{3\sqrt{RT/(\pi M)}}{8N_A\rho\sigma^2\Omega_{11}(T/E)},\\
\ln(D/r_D)&=a-b(1-e^s)s^2+cs^3\quad\text{(three coefficients)},\\
\ln(D\sqrt m/r_D)&=A+Bs-C(1-e^s)s^2-D_4s^4-E_8s^8\quad\text{(five coefficients)}.
\end{aligned}
$$

## `binary_collision_reference`

- Section: Homogeneous transport
- Status: Source equation
- Source: [Schmitt, Hasse and Stephan (2025), Supplementary Notes 1, 3–4](https://doi.org/10.1038/s41467-025-57780-z), [Kim–Monroe integral in EntropyScaling.jl](https://github.com/se-schmitt/EntropyScaling.jl/blob/107f9b8851691f0a7ea9bb91610b71c59dcdbe30/src/models/chapman_enskog.jl#L287-L329)
- Description: Corresponding energy in K and size in m from each projected EOS critical point. The second virial in m³/mol belongs to solvent or mixture $e$.
- Change note: $\xi_{ij}$ is an independent transport slot. Use this collision integral only for the binary correlation.

$$
\begin{aligned}
E_i &= T_{c,i}/1.321,\quad d_i=(0.129 k_B E_i/p_{c,i})^{1/3},\quad
d_{ij}=(d_i+d_j)/2,\quad E_{ij}=\xi_{ij}\sqrt{E_iE_j},\\
\Omega(t)&=-1.1036729+\sum_{k=1}^6[b_k t^{-k}+c_k(\ln t)^k],\\
b&=(2.6431984,0.0060432255,-0.15158773,0.054237938,-0.0090468682,0.00061742007),\\
c&=(1.6690746,-0.69145890,0.15502132,-0.020642189,0.0015402077,-0.000049729535),\\
Q_e &= B_e+T B_{e,T}>0,\qquad
C(ab,e)=\frac{3(Q_e/N_A)^{2/3}}{8\sqrt{\pi}d_{ab}^2\Omega(T/E_{ab})}.
\end{aligned}
$$

## `entropy_scaled_binary_diffusion`

- Section: Homogeneous transport
- Status: Source equation
- Source: [Schmitt, Hasse and Stephan (2025), Eqs. 5–18 and Supplementary Table 2](https://doi.org/10.1038/s41467-025-57780-z), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
- Description: Binary self and Maxwell–Stefan coefficients in m²/s. Index $i\mid j$ denotes tracer $i$ in solvent $j$. Let $H(a,b)=(x_i/a+x_j/b)^{-1}$. Exchange both labels for $D_j$.
- Change note: Written on the molar density chart with $n=N_A\rho$, masses in kg/mol and $C_*$ denoting the local minimum defined in ALG-TRANSPORT.

$$
\begin{aligned}
h&=-s^r/R>0,\quad v=h/\bar m,\quad M_{ij}=2/(1/M_i+1/M_j),\quad W=(1+\exp[20(v-0.5)])^{-1},\\
\alpha_k^{D_i}&=x_i\alpha^p_{k,i}+x_j\alpha^\infty_{k,i\mid j},\quad M_{D_i}=x_iM_i+x_jM_{ij},\\
C_{D_i}&=H(C(ii,i),C(ij,j)),\quad C_{D_i,*}=H(C_*(ii,i),C_*(ij,j)),\\
\alpha_k^{\mathcal D}&=x_i\alpha^\infty_{k,j\mid i}+x_j\alpha^\infty_{k,i\mid j},\quad M_{\mathcal D}=M_{ij},\\
C_{\mathcal D}&=C(ij,\mathrm{mix}),\quad C_{\mathcal D,*}=H(C_*(ij,i),C_*(ij,j)),\\
L&=\frac{\exp[(\alpha_2^L v^2+\alpha_3^L v^3)/(1+0.6632\ln(1+v)+9.4714v)]}
{W/C_L+(1-W)/C_{L,*}}\sqrt{RT/M_L}\,n^{-1/3}h^{-2/3}.
\end{aligned}
$$

## `independent_ion_conductivity`

- Section: Homogeneous transport
- Status: Source equation
- Source: [Zhang et al. (2023), Section 3.5 and Table 7](https://doi.org/10.1021/acs.jpcb.3c03863)
- Description: Independent-ion conductivity estimate in S/m for an electroneutral liquid. Use molar charge $F$ in C/mol, $T$ in K, $\rho$ in mol/m³ and point self or tracer diffusivities $D_i$ in m²/s.
- Change note: The estimate omits distinct-ion correlations. Derivative actions hold supplied diffusivities fixed.

$$
\kappa_{\mathrm{NE}}=\frac{F^2}{RT}\sum_{i:z_i\ne0}z_i^2\rho x_iD_i.
$$

## `planar_bulk_potential`

- Section: Planar interfaces
- Status: Exact derivation
- Source: [Cahn and Hilliard (1958)](https://doi.org/10.1063/1.1744102) and the extensive residual energy in this registry
- Description: At fixed volume, $r_i=n_i/V$ in mol/m³, $r^\circ=1$ mol/m³ and $E=A^r/(RT)$. Both reservoirs use the same ideal mixing gauge. Species-linear reference energies cancel.
- Change note: Evaluate interior points at their local partial densities. Pressure equality applies at the two bulk endpoints only.

$$
\begin{aligned}
f&=RT\left[E/V+\sum_i r_i(\ln(r_i/r^\circ)-1)\right],&
\mu_i&=RT(E_{n_i}+\ln(r_i/r^\circ)),\\
H_{ij}&=RT(VE_{n_i n_j}+\delta_{ij}/r_i),&
P^b&=(r^b)^T\mu^b-f(r^b),\\
W&=f-r^T\mu^b+P^b,&g&=\mu-\mu^b.
\end{aligned}
$$

## `planar_gradient_energy`

- Section: Planar interfaces
- Status: Source equation
- Source: [Mairhofer and Gross (2018)](https://doi.org/10.1016/j.fluid.2017.11.032) and [Rehner and Gross (2018)](https://doi.org/10.1103/PhysRevE.98.063312)
- Description: Constant influence matrix in J m⁵/mol² with positive diagonal, symmetric dimensionless pair corrections and zero diagonal corrections. Tension is in N/m.
- Change note: The first integral assumes zero gradients at both bulk limits and a smooth stationary profile.

$$
\begin{aligned}
 C_{ij}&=(1-\beta_{ij})\sqrt{c_i c_j},&
 Cr''&=g, &\tfrac12 r'^TCr'&=W,\\
 \sigma&=\int_{-\infty}^{\infty}(W+\tfrac12 r'^TCr')\,dz
 =\int_{-\infty}^{\infty}2W\,dz
 =\int_{-\infty}^{\infty}r'^TCr'\,dz.
\end{aligned}
$$

## `planar_geometric_coordinate`

- Section: Planar interfaces
- Status: Exact derivation
- Source: [Liang and Michelsen (2017), Appendix A](https://doi.org/10.1016/j.fluid.2017.07.021)
- Description: For geometric mixing, $b_i=\sqrt{c_i}$ and $q=b^Tr$ increases from the low to the high endpoint. The scalar $K$ is the endpoint curvature along the constrained minimum.
- Change note: The coordinate integral is finite only at interior points. A pure fluid has $dq=\sqrt{c}\,d\rho$.

$$
g=\ell b,\qquad
\sigma=\int_{q^-}^{q^+}\sqrt{2W}\,dq,\qquad
z=\int_{(q^-+q^+)/2}^{q}\frac{ds}{\sqrt{2W(s)}},\qquad
W\sim\tfrac12 K(\Delta q)^2,\quad K=(b^TH^{-1}b)^{-1}.
$$

## `planar_tension_action`

- Section: Planar interfaces
- Status: Exact derivation
- Source: Stationary first variation of `planar_gradient_energy` at fixed rank
- Description: The derivative of the local free energy holds partial densities fixed. Both moving reservoirs supply the common tangent variation.
- Change note: Boundary terms vanish in the infinite tails. A direction that changes influence rank has no action on this chart.

$$
\delta r^b=x^b\delta\rho^b+\rho^b\delta x^b,\qquad
\delta\sigma=\int_{-\infty}^{\infty}
\left[(\delta f)_r-r^T\delta\mu^b+\delta P^b+\tfrac12 r'^T(\delta C)r'\right]dz .
$$

## `fixed_fugacity`

- Section: Equilibrium / Open conditions
- Status: Exact derivation
- Source: [ADR 0017 S10](../../docs/scientific/decisions/0017-equilibrium-specifications-and-paths.md#volume-energy-and-open-systems), density standard
- Description: Actual fugacity and positive target in Pa for supported species $i$ in phase $p$. Here $x$ is true mole fraction, $v_p$ is in m³/mol, $T$ in K and $\mu^{res}$ in J/mol.
- Change note: For all six open conditions $r$ is the dimensionless raw residual set to zero and the target partial holds the state fixed.

$$
\begin{aligned}
\rho^\circ&=1\,\mathrm{mol\,m^{-3}},&
L_{ip}&=\ln\frac{x_{ip}}{v_p\rho^\circ}+\frac{\mu^{res}_{ip}}{RT},\\
f_i&=RT\rho^\circ\exp L_{ip},&
r&=L_{ip}-\ln\frac{f_i^*}{RT\rho^\circ},&
\partial_{f_i^*}r&=-1/f_i^* .
\end{aligned}
$$

## `fixed_partial_pressure`

- Section: Equilibrium / Open conditions
- Status: Exact derivation
- Source: ADR 0017 S10, vapor mole-fraction definition
- Description: Actual vapor partial pressure and target in Pa with $0<P_i^*\le P$.
- Change note: Fugacity also includes the species fugacity coefficient.

$$
P_i=x_{ip}P,\qquad r=\ln x_{ip}+\ln(P/P_i^*),\qquad
\partial_{P_i^*}r=-1/P_i^* .
$$

## `fixed_water_activity`

- Section: Equilibrium / Open conditions
- Status: Exact derivation
- Source: ADR 0017 S10 and EqID: `fixed_fugacity`
- Description: Dimensionless liquid solvent activity and positive target, relative to the pure neutral liquid at the same temperature and pressure.
- Change note: The reference changes with the state and EOS parameters.

$$
a_w=\exp[L_{wp}-L_w^{\rm pure,liq}(T,P)],\qquad
r=\ln a_w-\ln a_w^*,\qquad \partial_{a_w^*}r=-1/a_w^* .
$$

## `fixed_molal_ph`

- Section: Equilibrium / Open conditions
- Status: Exact derivation
- Source: ADR 0017 S10, EqID: `aqueous_molality_ph` and EqID: `molality_activity_conversion`
- Description: Dimensionless pH for the declared +1 hydrogen ion in the liquid EOS single-ion convention. The neutral solvent molar mass $M_w$ is in kg/mol and $m^\circ=1$ mol/kg.
- Change note: The infinite-dilution reference follows system pressure. The finite target has no imposed 0–14 interval.

$$
\begin{aligned}
a_H^{(m)}&=\gamma_H^{*,(m)}\frac{x_{Hp}}{x_{wp}M_wm^\circ},&
\mathrm{pH}&=-\ln a_H^{(m)}/\ln 10,\\
r&=\ln a_H^{(m)}+\ln(10)\,\mathrm{pH}^*,&
\partial_{\mathrm{pH}^*}r&=\ln 10 .
\end{aligned}
$$

## `fixed_redox`

- Section: Equilibrium / Open conditions
- Status: Exact derivation
- Source: ADR 0017 S10, products-positive half-reaction mass action with electron activity $10^{-\mathrm{pe}}$
- Description: Specify dimensionless pe or electrode potential $E_h$ in V on the declared electrode reference. Use signed electron coefficient $\nu_e$, charge numbers $z_i$, dimensionless molal activities and matching positive $K_{\rm half}$.
- Change note: The electron enters only this condition. The two target partials correspond to alternative declarations. $F$ is in C/mol.

$$
\begin{aligned}
\sum_i z_i\nu_i-\nu_e&=0,\quad \nu_e\ne0,&
A&=\sum_i\nu_i\ln a_i^{(m)}-\ln K_{\rm half}(T),\\
\mathrm{pe}&=\frac{A}{\nu_e\ln 10},&
E_h&=\frac{RT\ln 10}{F}\mathrm{pe},\\
r&=A-\nu_e\ln(10)\,\mathrm{pe}^*,&
\mathrm{pe}^*&=\frac{F E_h^*}{RT\ln 10}\quad\text{for a voltage target},\\
\partial_{\mathrm{pe}^*}r&=-\nu_e\ln 10,&
\partial_{E_h^*}r&=-\nu_e F/(RT).
\end{aligned}
$$

## `fixed_loading_ratio`

- Section: Equilibrium / Open conditions
- Status: Exact derivation
- Source: ADR 0017 S10, ratio of weighted species amounts
- Description: Dimensionless loading and nonnegative target for two nonzero, nonnegative dimensionless weight vectors.
- Change note: The classified row divides by the moving denominator. Its target partial is $-1$.

$$
\alpha=\frac{a^\top x_p}{b^\top x_p},\quad b^\top x_p>0,\qquad
r=(a-\alpha^*b)^\top x_p,\qquad
\partial_{\alpha^*}r=-b^\top x_p,\qquad r_{\rm scaled}=r/(b^\top x_p).
$$

## `compartment_pressure_offset`

- Section: Equilibrium / Compartments
- Status: Exact derivation
- Source: ADR 0017 S11, fixed offsets and EqID: `system_gibbs_helmholtz_coordinates`
- Description: Absolute pressure and signed offset in Pa, reduced molar pressure work and confined charge in mol of elementary charge. $n_f$ is the amount in mol of a conserved carrier confined to phase $p$.
- Change note: The charge is a subtotal of the phase inventory. Pressure differences subtract both offsets.

$$
\begin{aligned}
P_p&=P+\Delta P_p>0,&P_b-P_a&=\Delta P_b-\Delta P_a,&
q_p&=\sum_{f\in p} z_f n_f,\\
w_p&=\frac{P_p v_p}{RT},&
r_p&=\frac{v_p(P_{\rm EOS,p}-P_p)}{RT},&
\partial_{\Delta P_p}r_p&=-\frac{v_p}{RT}.
\end{aligned}
$$

## `rigid_compartment_volume`

- Section: Equilibrium / Compartments
- Status: Exact derivation
- Source: ADR 0017 S11, individual constraint version of EqID: `extensive_volume_specification`
- Description: A positive extensive volume target in m³ determines one signed offset in Pa. $N_p$ is in mol and $v_p$ in m³/mol.
- Change note: The multiplier term replaces the fixed-pressure work for this compartment in the reduced Lagrangian.

$$
V_p=N_pv_p,\qquad r_{V,p}=\frac{N_pv_p}{V_p^*}-1=0,\qquad
\partial_{V_p^*}r_{V,p}=-\frac{N_pv_p}{(V_p^*)^2},\qquad
\mathcal L_{V,p}=\frac{P_p(N_pv_p-V_p^*)}{RT}.
$$

## `nonideal_donnan_identity`

- Section: Equilibrium / Compartments
- Status: Exact derivation
- Source: EqID: `interphase_potential_equality` and inside electroneutrality for a permeating 1:1 salt
- Description: Equal outside ion concentrations $c_s>0$, one inside carrier and no other charged solutes. Ion concentrations $c_i$ and signed charge density $q_c$ are in mol/m³. The voltage is inside minus outside in V.
- Change note: $\phi_p$ denotes the reduced charge multiplier $\hat{\varphi}_p$. The sign test applies after subtracting the individual-ion activity asymmetry.

$$
\begin{aligned}
\phi_p&=-F\psi_p/(RT),&\Delta\psi_{b-a}&=-RT(\phi_b-\phi_a)/F,\\
\ln\gamma_{ip}&=L_{ip}-\ln(c_{ip}/\rho^\circ),&
r_\pm&=\ln(\gamma_\pm^{\rm out}/\gamma_\pm^{\rm in}),\\
\Gamma&=\exp[(r_++r_-)/2],&\delta&=(r_+-r_-)/2,\\
q_c&=z_fn_f/V_{\rm in},&
c_\pm^{\rm in}&=c_s\exp(r_\pm\mp y),\\
y&=\frac{F(\psi_{\rm in}-\psi_{\rm out})}{RT}
=\delta+\operatorname{asinh}\!\left(\frac{q_c}{2\Gamma c_s}\right),&
\operatorname{sgn}(y-\delta)&=\operatorname{sgn}(q_c).
\end{aligned}
$$
