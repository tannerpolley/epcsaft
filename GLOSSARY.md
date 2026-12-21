# ePC-SAFT Engine

## Language

**Association volume scale**:
Model-wide choice of the cubed length multiplying the dimensionless bonding volume in site-pair strengths that use a bonding volume. The default uses segment size. The Chapman kernel uses the effective hard-sphere diameter at the state temperature.
Source: [association strength](engine/docs/equations.md#association_strength), Chapman et al. (1990), Eq. (18).

**Ion-pair edge**:
An explicit `ion-pair` bond between declared sites on oppositely charged ions in one association pathway block. Its `contact_distance` in Å sets the Ebeling association volume. Bonding changes site fractions while screening and Born solvation count all ions at their dissociated amounts.
Source: [ion-pair association strength](engine/docs/equations.md#ion_pair_association_strength), [ADR 0015](docs/scientific/decisions/0015-wertheim-ion-pair-edges.md).

**Solvent activity**:
Dimensionless solvent fugacity divided by its pure-liquid value at the same temperature and pressure, with the same physical parameters and permittivity model. The practical osmotic coefficient is its negative logarithm divided by solvent molar mass times total solute-species molality.
Source: [practical osmotic coefficient](engine/docs/equations.md#practical_osmotic_coefficient), extensive Helmholtz Euler identity and Hamer and Wu (1972).

**Errors-in-variables estimation**:
Parameter estimation that treats measured inputs as unknown true inputs and penalizes their deviations, together with output deviations, using declared measurement uncertainties.
Source: Zavala (2008), thesis chapter 4, §4.2, Eq. (4.2), printed p. 53; [measurement objective](engine/docs/equations.md#errors_in_variables_objective).

**Group bootstrap**:
Refit the same estimator after resampling declared groups with replacement. The multiplicity of a group scales every eligible row weight in it.
Source: Efron and Tibshirani (1993), §9.5, [group bootstrap objective](engine/docs/equations.md#group_bootstrap_weighted_objective).

**Gauss–Newton group sandwich**:
Local covariance formed from the outer products of summed group scores and the inverse weighted normal matrix on both sides.
Source: White (1980), Liang and Zeger (1986), and the [Gauss–Newton approximation](engine/docs/equations.md#gauss_newton_group_sandwich).

**Outer refit range**:
The extreme type-7 percentile ends over all completions of a table with missing refits. Both ends are withheld when the missing count exceeds the finite-end cutoff.
Source: Hyndman and Fan (1996), definition 7, and the [outer range derivation](engine/docs/equations.md#group_bootstrap_refit_range).

**Reconciled input**:
An estimated physical input consistent with the model and the declared measurement-error objective; its correction is measured from the supplied input value.
Source: Zavala (2008), thesis chapter 4, §4.2, Eq. (4.2), printed p. 53; [measurement objective](engine/docs/equations.md#errors_in_variables_objective).

**Species reference**:
The declared pure-liquid, pure-vapor or solvent infinite-dilution chemical-potential standard for one species. `SpeciesReference.PureGas` and `PureLiquid` select the native vapor or liquid branch at finite pressure and are refused where only the other side's root exists; a single root on an isotherm whose ALG-DENSITY scan finds no mechanical loop (a finite search, in practice above the EOS critical temperature) serves either branch; the solvent's default liquid reference uses the exact ion-free solvent state.
Source: chemical-potential standard-state invariance in `neutral_reaction_reference_transfer`; Uyan et al. (2015), Eqs. 22–23 for pure/dilute conventions; historical generator e12a5ff8 for pure CO2 vapor; issue #274.

**Support**:
Species with coordinates in a phase; omitted species have structural zero amount.
Source: equilibrium formulation

**Inventory face**:
Nonnegative amount states with species forced absent by an exactly zero globally nonnegative conserved inventory; state balances restrict to surviving coordinates while the full feed map and original reaction/reference completion remain.
Source: equilibrium formulation, #231

**Admission**:
Checking declared physical inputs and the requested mathematical domain before evaluation.
Source: full EOS §12

**Derivative action**:
A requested directional derivative of a named observable on a stated branch and coordinate chart.
Source: [ALG-ACTIONS](engine/docs/science/algorithms.md#alg-actions)

**Convergence record**:
Achieved residual, comparison criterion, termination reason and available conditioning/error diagnostics.
Source: [ALG-TERMINATION](engine/docs/science/algorithms.md#alg-termination)

**Numerical floor**:
An estimate of attainable accuracy propagated from input/inner-solve error; not automatically a rigorous bound.
Source: [ALG-TERMINATION](engine/docs/science/algorithms.md#alg-termination)

**Tolerance gated**:
A verification check whose error exceeds its criterion but not a numerical floor derived from reported quantities; a recorded diagnosis pending an attempted root-cause fix, never an end state or a hand-picked looser tolerance.
Source: [ALG-TERMINATION](engine/docs/science/algorithms.md#alg-termination)

**Fingerprint**:
A recorded identity of parameter, topology or installed wheel contents; not scientific evidence of accuracy.
Source: [packet requirements](data/docs/packet-contract.md) and root `AGENTS.md`

**Typed failure**:
An unavailable result carrying a specific cause after diagnosis. A finite density search that cannot establish the requested branch after a resolved sampled contradiction retains its cause without asserting physical nonexistence. No physical value is invented.
Source: [ALG-TERMINATION](engine/docs/science/algorithms.md#alg-termination), fix before a negative disposition; [ALG-DENSITY](engine/docs/science/algorithms.md#alg-density).

**Claim boundary**:
Observable, domain, evidence and uncertainty to which a scientific conclusion applies.
Source: PSE scientific method

**Tangent-plane distance**:
Reduced molar energy above the candidate conserved supporting plane on normalized electroneutral composition/volume trials.
Source: Michelsen1982 Part I; Perdomo2025 §3.3; equilibrium formulation

**Numerically resolved descending split**:
Positive-donor, inventory-conserving split with a finite Gibbs decrease exceeding its propagated uncertainty estimate. The frozen comparison also requires a resolved negative donor slope. This is numerical verification on the declared model.
Source: equilibrium formulation; #223 adopted D9

**Stability requirement**:
A declared finite-search condition on a candidate parameter set: a resolved descending trial violates it; a completed search without a witness supplies bounded numerical evidence only. A descending scalar requires sufficient trial, identity and rank evidence. An otherwise qualified search without a witness supplies a zero scalar and zero local action independently of rank. Final fit acceptance uses any resolved witness even when the scalar is unavailable.
Source: EqID `tangent_plane_distance`; ALG-STABILITY; ALG-FIT

**Finite-search descent conclusion**:
`StabilityReport.descent` identifies a resolved descent witness, a completed optimized trial set without a witness, or an undecided search. `StabilityReport.undecided` indexes the trials without decided evidence.
Source: ALG-STABILITY; #266

**Endpoint Gibbs difference**:
The change in extensive Gibbs energy divided by $RT$ from a repaired donor to the repaired donor and added phase, in mol on the declared feed basis. Its uncertainty estimate accompanies the reaction-relaxed integral.
Source: ALG-STABILITY; #266

**Proved instability witness**:
Feasible Gibbs descent with justified total numerical error and feasibility bounds; association floors alone are insufficient.
Source: equilibrium formulation

**Stability certificate**:
A justified bound or theorem for the stated domain; finite search without a witness is insufficient.
Source: equilibrium formulation

**Critical-equation candidate**:
A solved state of the necessary Heidemann–Khalil conditions M u = 0, u'u = 1 and c = 0 with one lowest zero eigenvalue of M; it certifies neither stability nor a unique critical point.
Source: EqID `critical_equations`; Heidemann and Khalil (1980); Michelsen (1980)

**Envelope cell**:
A free feed phase with an incipient phase pinned at zero amount, T and P free and one selected ln T, ln P or ln K condition; its continuation passes a mixture critical point by one ln K straddle.
Source: EqID `envelope_local_condition`; Michelsen (1980), pp. 2–4

**Azeotrope cell**:
A binary bubble/dew cell whose first C − 1 species balances are replaced by equal phase compositions and whose remaining balance is the total amount; the declared feed composition is only the seed.
Source: EqID `azeotrope_condition`; FeOs `PhaseEquilibrium.binary_azeotrope`

**Component**:
A major responsibility with an implementation or records owner: Engine, Data, Analyses, Applications, Tooling or Documentation.
Source: `ARCHITECTURE.yaml` project map

**Layer**:
An architectural responsibility inside a component; Engine layers have enforceable native include rules.
Source: `ARCHITECTURE.yaml`

**Capability**:
A named behavior such as density evaluation or equilibrium solution; it may use several layers without changing their ownership.
Source: `ARCHITECTURE.yaml` header (Python is organised by capability)

**Milestone**:
A numbered GitHub milestone (for example `04 - Equilibrium`) grouping leaf issues with explicit acceptance; its number expresses delivery priority, not a scientific dependency.
Source: `docs/scientific/CONTEXT.md` "Implementation completion order"; ADR 0010

**File role**:
Why a file exists: runtime, specification, test, data, evidence, tooling, configuration, generated or external.
Source: `ARCHITECTURE.yaml` project map

**Qualification**:
Reviewed evidence supports a scientific capability within stated inputs, domains and limitations; never implied by inventory or a passing check.
Source: `docs/scientific/CONTEXT.md` "The project map" (leaf issues record unqualified capability) and "Review rules"

**Ideal mole-fraction activity**:
The dimensionless activity $a_i=x_i$ with standard fraction one and unit activity coefficient.
Source: Nasrifar and Tafazzol (2010), Eq. (11) and section 6; `engine/docs/equations.md` ideal_mole_fraction_reaction.

**Ideal molarity activity**:
The dimensionless activity $a_i=n_i/(V c^\circ)$ at declared fixed solution volume,
with $c^\circ=1$ mol/L; an explicitly declared neutral solvent may instead have unit activity.
Source: IAPWS TGD9-18, Table 2, p.15 (ideal concentration constants); `engine/docs/equations.md` ideal_molarity_reaction.

**Effective-water amount**:
The free water amount plus all declared ionic species amounts, used with preserved free molecular amounts.
Source: Nasrifar and Tafazzol (2010), section 6, p.7627; `validation/reproductions/2010-nasrifar-mdea/README.md` effective-water conversion.

**Diffusive spinodal**:
A local stability-limit state at specified temperature and composition with one lowest zero eigenvalue of the normalized Helmholtz amount Hessian and positive remaining eigenvalues. It need not be a mechanical pressure-slope zero or a critical candidate.
Source: EqID `diffusive_spinodal`; Michelsen (1980), Eqs. 24–26; Heidemann and Khalil (1980)

**State batch**:
An ordered collection of independently declared homogeneous state evaluations, with stored scalar properties and per-row failure evidence.
Source: `engine/docs/science/algorithms.md` Independent state arrays; scalar thermodynamic states use Gross and Sadowski (2001), Eqs. A.23, A.33, A.46 and A.48.
Scope: `engine/`, `docs/site/guide/states-and-properties.md`

**State status**:
Availability of a declared homogeneous state row or the category of the scalar exception that prevented its evaluation.
Source: `engine/rust/crates/epcsaft-py/src/errors.rs` scalar exception mapping; `engine/docs/science/algorithms.md` Independent state arrays.
Scope: `engine/`, `docs/site/guide/states-and-properties.md`


**Outside domains**:
The list of declared packet temperature, pressure and composition bounds
exceeded by a phase. Each record retains the packet, domain, quantity, comparison
side, bound and phase value. It describes the fitted or reported conditions.
Source: packet domain declarations; [molality](engine/docs/equations.md#molality_activity_conversion),
[ionic strength](engine/docs/equations.md#molality_ionic_strength), and Figiel2025 Eq. 11.
