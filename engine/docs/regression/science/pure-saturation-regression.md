# Parameter regression formulation

Required general fitting mathematics; pure saturation is one observation
construction.

The algebra below defines the meaning of an observation; it does not imply
that every expression it allows is implemented.

An observation combines a state/equilibrium specification, an expression, a
reported value and an explicit discrepancy/uncertainty model. Expressions use
four node kinds: Leaf (property, coordinate or constant), weighted Sum,
Product with declared exponents, and Log. This algebra covers partial pressure,
finite-addition enthalpy, extraction fractions and ratios of selectivities without
application-specific property code. Every operation must respect its domain:
positive log arguments, nonzero denominators and valid real powers.

## Saturation-capped addition heat

`saturation_capped_addition_enthalpy` declares the fixed-T/P composition in
EqID `finite_addition_enthalpy`. The caller supplies the analytical basis,
source loading cap, positive loading interval and complete increasing grid.
Equilibrium owns the seeded bubble grid, bracket corrections through the shared
driver and local numerical admission. Parameter Regression reuses ordinary
addition enthalpy and its endpoint/feed actions; Python declares inputs only.
A saturation endpoint reuses the admitted zero-vapor bubble state's enthalpy.

Predictions retain signed heat in J/mol added feed, saturation and endpoint
loadings in mol/mol, added amount in mol, and `source_cap`, `saturation_cap` or
`switch`. Search evidence includes every required node, event, corrected
candidate and state comparison, original causes, residuals, numerical estimates,
rank/conditioning, exact pressure-loading actions and shared work counts.
The search stops at the first detected crossing or the first node reaching the
source cap. A resolved prefix without a crossing returns the source cap and
leaves the saturation loading absent. Tangencies, paired
crossings or several roots in one cell, turns between nodes and undiscovered
branches can escape this finite search. It is not an interval uniqueness or
phase-stability certificate.

Missing coverage, branch loss or exhausted shared work in the required prefix
refuse the row. A sampled maximum below target can prevent the source-cap decision when the
endpoint tangents intersect at or above target. Missing initial calorics can preserve the admitted
saturation result while refusing heat. A later derivative refusal preserves a
valid heat. At the exact minimum switch there is no ordinary heat gradient;
no smoothing or tolerance band changes the heat value.

Native point evaluations and accepted fit results expose per-observation
`saturation_predictions`. Their loading columns follow the declared optimizer
coordinates. Direct native `PredictionGradient` loading columns follow the
same physical-parameter order as its heat columns. The ordinary coordinate map
and residual scale retain their existing owners.

## Built-in observations (R1)

The implemented inventory is finite; each kind names one shared owner and one
predicted quantity in SI molar units. Phases and species are indices into the
declared problem; a mass basis multiplies by the fixed molar masses.

| Kind | Fixed inputs | Owner and value | Unit |
|---|---|---|---|
| Density | $T$, $P$, normalized $\mathbf{x}$, declared branch | pressure closure `state_at_pressure`; the resolved branch and stable-root count are retained (one stable root is returned as Unspecified) | mol m$^{-3}$ or kg m$^{-3}$ |
| LogEquilibriumConstant | fixed positive `problem.temperature.value`, named `reaction`, declared source record | `evaluate_reaction_properties` for a/b/c/d, or ln(scalar K); no equilibrium solve | 1 |
| SecondVirial | positive $T$ (K), normalized mole fractions, neutral model | Properties $B$ at zero density (EqID: `neutral_virial_coefficients`) | m³/mol |
| ThirdVirial | same as SecondVirial | Properties $C$ at zero density (EqID: `neutral_virial_coefficients`) | m⁶/mol² |
| ExcessEnthalpy | $T,P,x$, mixture branch and occupied pure branches | $h^E$ from residual enthalpies (EqID: `excess_and_mixing_properties`) | J/mol |
| ExcessVolume | same as ExcessEnthalpy | $v^E$ from molar volumes (EqID: `excess_and_mixing_properties`) | m³/mol |
| InfiniteDilutionActivityCoefficient | $T,P$, liquid background and absent neutral probe $i$ | $\ln\gamma_i^\infty$ relative to pure liquid (EqID: `henry_constant_px`) | 1 |
| HenryConstant | same as InfiniteDilutionActivityCoefficient | $H_i^{px}$ independent of pure liquid availability (EqID: `henry_constant_px`) | Pa |
| CellPotential | One fixed-T/P liquid, positive electron count, charge-neutral activity terms and named calibration law | Nernst potential using the solved liquid activities and a separate four-coefficient calibration law | V |
| IsobaricHeatCapacity | $T$, $P$, normalized $\mathbf{x}$, declared branch, fixed thermochemistry record | pressure closure `state_at_pressure`; total molar $c_p$ | J mol$^{-1}$ K$^{-1}$ |
| IsochoricHeatCapacity | $T$, $P$, normalized $\mathbf{x}$, declared branch, thermochemistry covering $T$ | pressure closure and Properties first actions for total molar $c_v$ (EqID: `total_heat_capacity_cv`) | J mol$^{-1}$ K$^{-1}$ |
| IsothermalCompressibility | fixed $T$, $P$, normalized $\mathbf{x}$ and declared branch | State and Properties pressure actions (EqID: `isothermal_compressibility`) | Pa$^{-1}$ |
| ThermalExpansivity | same as IsothermalCompressibility | isobaric expansivity (EqID: `isobaric_expansivity`) | K$^{-1}$ |
| JouleThomson | same state with thermochemistry covering $T$ | Joule–Thomson coefficient (EqID: `joule_thomson_coefficient`) | K/Pa |
| SpeedOfSound | same as JouleThomson with molar masses for all occupied species | frozen-composition sound speed (EqID: `speed_of_sound`) | m/s |
| EquilibriumIsobaricHeatCapacity | driven $T/P$ or PH (free $T$, fixed $P$, enthalpy target), declared equilibrium/feed, fixed record thermochemistry and source references | Equilibrium's extensive H thermal A1 divided by the feed sum and thermal increment (driven $T/P$), or the enthalpy increment over the feed sum and the temperature A1 along the enthalpy target (PH) (EqID: `equilibrium_isobaric_heat_capacity`) | J mol-feed$^{-1}$ K$^{-1}$ |
| AdditionEnthalpy | declared initial and final `Problem`s, positive `feed_amount` $n_{add}$, and feed `temperature`, `pressure`, `composition` $\mathbf y$, and `branch` | Parameter regression; total-system enthalpy increment less feed enthalpy (EqID: `finite_addition_enthalpy`) | J mol$^{-1}$ of total added feed |
| PhaseDensity | a declared specification, phase $p$ | the driver's phase molar density | mol m$^{-3}$ or kg m$^{-3}$ |
| EquilibriumPressure | any declared problem (e.g. bubble, dew, pure saturation, or critical declaration) | the solved state's pressure | Pa |
| EquilibriumTemperature | any declared problem (e.g. bubble, dew, pure saturation, or critical declaration); a converged coalesced-phase state reports a topology event | the solved state's temperature | K |
| Critical temperature, pressure and density | one free neutral phase on full positive support, free $T$ and $P$, density seed | existing EquilibriumTemperature, EquilibriumPressure and PhaseDensity read $T_c$, $P_c$, $\rho_c$ from the critical-equation candidate (EqID: `critical_equations`) | K, Pa, mol m$^{-3}$ or kg m$^{-3}$ |
| EnthalpyOfVaporization | pure saturation with $T$ or $P$ fixed, vapor and liquid selectors | $h^{r,V}-h^{r,L}$, since the ideal enthalpy cancels at common $T$ (EqID: `residual_enthalpy`) | J mol$^{-1}$ |
| SolidAmount | selected Free solid in a declared problem | solved $n_s$ of the present solid (EqID: `solid_amount_complementarity`) | mol |
| SolidSaturationIndex | fixed $T$, selected solid Pinned(0) | solved $A_s/(RT\ln 10)$, positive for supersaturation (EqID: `solid_saturation_index`) | decades |
| PhaseMoleFraction | any declared specification, phase $p$, nonempty species set $S$ within its support | $\sum_{i\in S} x_{p,i}$ | 1 |
| PhaseFraction | free amounts | $\beta_p = n_p / \sum_q n_q$ over the solved amounts, never the feed total | 1 |
| PhaseAmountRatio | declared numerator phase/species set $(p,S)$ and denominator $(q,S')$ | $A/B$ with $A=\sum_S n_{p,i}$, $B=\sum_{S'}n_{q,i}$ and $B\ne0$ | 1 |
| PartialPressure | any declared specification, phase $p$, nonempty species set $S$ within its support | $P\sum_{i\in S} x_{p,i}$ with the solved system pressure; `LogRatio` gives $\ln(p_S/p_{S,obs})$ | Pa |
| PhaseSoluteActivity | fixed $T/P$, liquid phase, one supported solute and a named neutral solvent | molal infinite-dilution $\ln a_i$ or $-\log_{10} a_i$ | 1 |
| PhaseConcentration | declared phase $p$, nonempty species set $S$ within its support | $\rho_p\sum_{i\in S} x_{p,i}$ | mol m$^{-3}$ |
| LogLinear | one declared problem, positive solved-state quantities $q_k$, and nonzero coefficients $c_k$ | $\ell=\sum_k c_k\ln q_k$ using each quantity's declared native unit | 1 |

The solute activity uses the [species reference convention](../../equations.md#reaction_activity_quotient)
at the solved temperature and pressure. The native solved-state log activity
supplies $\ln(x_i\rho_p/(1\,\mathrm{mol\,m^{-3}}))+\mu_i^{res}/(RT)$.
The Engine subtracts the existing infinite-dilution insertion offset $L_i$
and $\ln(M_s m^\circ)$, where $M_s$ is the named solvent's molar mass and
$m^\circ=1\,\mathrm{mol\,kg^{-1}}$. A hydrogen-ion observation with
`negative_log10=True` and a Difference scale of 1 has a residual in pH units.
The ionic value follows the Engine's single-ion convention.

A log-linear observation uses the same solved state and first-action batch for
its terms. Its prediction is always $\ell=\ln Q$. Difference takes a reported
$\ell_{obs}$ and scale $s$ and returns $(\ell-\ell_{obs})/s$. LogRatio
takes a positive reported $Q_{obs}$ and returns $\ell-\ln Q_{obs}$. Its first
action is $\sum_k c_k\,dq_k/q_k$. For a LogRatio target, minimax uses
$(\ell-\ln Q_{obs})/\ln 10$. Manufacturing an observation with a signed
decade error $e$ stores $Q_{obs}=\exp(\ell-e\ln 10)$.

For a concentration distribution ratio, use coefficients $+1$ for the organic
concentration and $-1$ for the aqueous concentration. Terms for a selectivity or exchange ratio can combine and repeat
these phase and species selections in the same state. A zero or negative
operand makes the prediction unavailable.

`AdditionEnthalpy` evaluates two separately declared endpoints; their
specifications and temperatures may differ. Both use the same parameters,
thermochemistry, ordered reactions and source reference. The compiled feed
amounts must satisfy $\mathbf n^{(2)}_{feed}-\mathbf n^{(1)}_{feed}
=n_{add}\mathbf y$ componentwise within $10^{-12}\max(1,|n|)$. Each feed species
needs an ideal-gas record, and the feed shares the endpoints' parameters and
record. The endpoint value sums $n_p h_p$ over every phase not pinned at zero,
including a phase with nonzero vapor amount. When both endpoint problems are at
the same fixed pressure and the feed enters at that pressure, the result is the
isobaric heat of addition; for free-pressure endpoints it is an enthalpy
increment, whose calorimetric interpretation depends on the caller's energy
balance. Referenced free-temperature endpoints consume the same native A1
calorics at each solved temperature, with fixed feed-state actions.

An unavailable prediction is typed, never a zero residual: a vanished or
coalesced phase is `topology_event` before any solve status; a rejected or
state-less solve is `central_solve_unavailable` with its convergence record;
a missing density root is `density_unavailable` with the thrown cause; a mass
basis without a recorded ionic molar mass is `missing_molar_mass`. Missing,
outside-interval or nonfinite thermochemistry for total $c_p$ is
`thermochemistry_unavailable`, with the Ideal status name as its cause. Every
declared component requires its own thermal interval, including zero fractions.

For bubble pressure, reacting heat capacity and saturation-capped heat,
`regression.predict` accepts an earlier available `Prediction` as `start`
and optional `work_limits`. Returned refusals identify `refused_operation`
and carry `refusal_convergence` with the work gate and measured residual
and criterion where available. See [ALG-FIT](../../science/algorithms.md#alg-fit)
for admission, work accounting and the returned states.

Residual forms: `Difference` $r=(y-y_{obs})/s$ with a positive
nondimensionalisation scale $s$ in the observation's unit (not an
uncertainty), and `LogRatio` $r=\ln(y/y_{obs})$ for positive quantities, which
carries no scale, evaluated as $\ln y-\ln y_{obs}$ across the dynamic range
and as $\mathrm{log1p}$ inside the named `LOG_RATIO_NEAR_UNITY` band.
Log-linear predictions are already in log units and use $\ell-\ln Q_{obs}$.
A nonpositive declared observation is refused at admission with
`observation positive LogRatio observation`; a nonpositive trial prediction is
`nonpositive_log_argument`, and a residual that overflows is `nonfinite`
while the independently valid value is retained. A mass basis is defined only
for the two density kinds and is refused by name elsewhere.
A constant factor multiplying an amount ratio is folded into its observed value;
a Difference residual must scale its nondimensionalization scale by that same
factor. Phase volumes are not inferred.
Point readers admit declaration predicates before constructing a measurement
chart. Phase indices, apparent heat-capacity admission and addition endpoint
consistency consume the compiled systems prepared for prediction, before
projection or endpoint use. Fitting completes both stages before its first
trial; workers consume the parent's admitted observations. Check evaluation
admits each consumed candidate, reconciled or baseline row against the model
that predicts it. Saturation-capped addition retains full admission and its
compilations in the prediction path.

The two forms are not commensurable by themselves; relative weights
$w_i\ge 0$ enter the objective as $\sqrt{w_i}\,r_i$ and are declared
separately from any absolute uncertainty.

`AdditionEnthalpy` uses a signed value, which is negative for exothermic
addition. Exothermic data use `Difference`; `LogRatio` requires positive
predicted and observed values. Any other constant reporting basis is folded into the
observed value and, for `Difference`, its scale; a state-dependent
per-absorbed-amount basis is unavailable.

A direct source-basis ln K row uses `ObservationKind.LogEquilibriumConstant`,
`Observation.reaction` for the reaction name and the fixed temperature in its
problem. Its problem supplies the same reaction/source declarations as the
other observations; phase, pressure and feed data are not consumed for a direct
prediction. EqID: `source_log_equilibrium_constant_observation` gives its value,
exact coefficient columns and zero EOS columns. The same naming, tying and
fixed-target rejections apply. Use Difference: ln K is already logarithmic.
For absolute standard uncertainty σ in ln K, choose scale=1 and weight=1/σ².

The `AdditionEnthalpy` prediction derivative uses the endpoint actions for
both extensive enthalpies and phase amounts, then subtracts the feed residual
enthalpy action at fixed feed state. It consumes `PhaseAmount` and
`TotalEnthalpy` central values from the solved-state owner rather than
reassembling phase calorics in parameter regression. The feed's ideal enthalpy is fixed
thermochemistry; its EOS-coordinate residual action comes from the Properties
pressure chart. Build the direction once per endpoint using that endpoint's
solved temperature and reaction-row mapping, and keep both endpoint solves
through Jacobian evaluation. Reaction-coefficient enthalpy actions include the
temperature-slope derivative $\phi'_k(T)$ (EqID:
`reaction_constant_coordinate_derivative`); EOS-coordinate actions consume
$C_{T\theta}$ (EqID:
`standard_state_transfer_temperature_parameter_derivative`). A refused
column returns `action_unavailable` for that named endpoint and parameter or
reaction, while other directions and central values remain available.

Admission rejects nonfinite or nonpositive $n_{add}$, an invalid feed state,
the first component that violates the material balance, or endpoints with
different ordered reactions or source references. Endpoint solve failures keep
their `initial:` or `final:` prefix and driver cause. A missing feed density
root returns `density_unavailable` with its convergence record; a missing,
out-of-interval or nonfinite feed record returns `thermochemistry_unavailable`
with the `feed:` prefix. Refused endpoint caloric values retain the endpoint
prefix and `thermochemistry_unavailable`; unavailable feed actions retain
`feed:` and `action_unavailable`. No failure becomes a zero residual.

The existing constructor can map a declared `Problem`; then set the direct kind
and named reaction before passing the row to `fit`:

```python
row = regression.observation(parameters, "pressure", problem,
    observed=ln_k_observed, form="difference", scale=1.0, mass_basis=False)
row.kind = regression.ObservationKind.LogEquilibriumConstant
row.reaction = "named_reaction"
```

Use `regression.cell_potential` for reference-fugacity cell measurements.
Pass `calibration_laws` as a mapping from name to `ReactionLogPolynomial`
to prediction, differentiation or fitting. The row takes the calibration
name, electron count, observed voltage and residual scale in volts. Pair
each signed stoichiometric coefficient with a solute or solvent activity
selector on the same fixed-T/P liquid problem. The potential and the
gas-fugacity correction follow [the cell equation](../../equations.md#regression_cell_potential).
The calibration coefficients enter only the observation through A–D reaction
coordinates. Read the fitted named laws from `result.chart.reaction_laws`.

## Stability requirement rows

`Stability` is a dimensionless numerical requirement, with a declared liquid
parent and Full optimized trial options under ALG-STABILITY. It consumes the
existing tangent-plane search. Its reported value is the raw reduced molar
minimum on a resolved descending branch and zero only on a completed search
without a witness; raw minimum, uncertainty, trial evidence and unavailable
causes remain explicit. Difference form uses target zero and a positive
caller scale. A positive penalty weight contributes
$w_s m_s^2/(2s_s^2)$ separately from data and measured-input costs.

These rows are excluded from measurement whitening and statistical covariance
claims. An optional declared pressure-reference problem and fixed positive
ratio prescribe $P=cP^*(u)$ with the native exact reference/parent action chain.
Unavailable search evidence fails evaluation. An unresolved minimizing or resolution event at the current point refuses the local Jacobian. A between-evaluation transition is recorded with both points, minimizing trials and classifications; a newly resolved unique stationary branch supplies its exact local action. No smoothing or interpolation is supplied.
Final stability acceptance uses a fresh Full search. A finite penalty can
retain a witness and therefore fail that acceptance even when Ceres converges.

## Parameter coordinates (R1)

An EOS physical coordinate is exactly the Properties active-parameter coordinate:
one component slot for $m$, $\sigma$ and $\varepsilon/k$, one reciprocal pair
for $k_{ij}$ and $l_{ij}$, one site pair or diagonal self-pair for
$\varepsilon^{AB}/k$ and $\kappa^{AB}$, one reciprocal pair with a positive
reference temperature for the $k_{ij}$ slope $b_{ij}$ of EqID:
`cross_dispersion_energy`, in native units (1, Å, K). Every slot
absent from the active list is fixed. EqID: `affine_parameter_coordinate_map`
owns the optimizer mapping. A `CoordinateTarget` declares a family, indices
and a finite nonzero coefficient. Global dimensionless Born scalars own index
`[0]`; their Python targets use `(family, None, coefficient)` with no component
name. Exponential diameter amplitudes own term indices. One coordinate
may drive targets across families; its positive scale and inclusive bounds
apply to the base value q. A reciprocal pair is one physical row. Independent
EOS rows follow coordinate and target declaration order, followed by held Born
rows and reaction rows. The active list contains the EOS and held rows only;
`tie()` gives row-to-column identity, not derivative magnitudes.
The public point reader's `optimizer_gradient` is dy/dv;
`residual_optimizer_gradient` is dr/dv at unit row weight. These coincide for
Difference scale 1; otherwise Difference divides by its declared scale and
natural-log LogRatio divides by the native prediction. Ceres applies its row
weights to residual columns; minimax applies native check slopes to prediction columns.

The optional `dipole_moment` (debye) and `quadrupole_moment` (debye Å)
coordinates refer to a component of the corresponding declared polar family.
A fitted moment is an effective parameter of a documented refit under ADRs
0011 and 0014. Require positive initial moment and count. For each moment
target $M=cq$, require $c q_{\min}>0$ for $c>0$ or $c q_{\max}>0$ for $c<0$.
The count stays fixed. For a pure nonassociating fluid with constant diameter,
the reduced moments in `dipolar_second_order` and `quadrupolar_second_order`
are invariant at fixed temperature under $D=\sigma\partial_\sigma+
(p/2)M\partial_M$ with $p=3$ and $5$, respectively. At fixed reduced
density $\rho\sigma^3$ the residual Helmholtz energy is also invariant,
so $D T_c=0$ and $D P_c=-3P_c$.

For `sigma_term_amplitude` (Å), supply the identity of the amplitude in
the selected component's exponential diameter correlation. Terms may have
signed amplitudes. Exponents and term membership remain fixed. The
`segment_diameter` coordinate selects the constant part alone.

For `permittivity_term_coefficient`, supply the identity of a polynomial
term coefficient ($\mathrm{K}^{-p}$ for integer $p\ge0$) or of the
reciprocal-temperature coefficient (K). Only a component law consumed by
the selected bulk rule supplies coordinates. Keep the constant, reference
temperature, powers and term membership fixed. A single normalized solvent
has the component slopes in `component_permittivity_temperature_polynomial`
and `component_permittivity_reciprocal_temperature`. Distinct temperatures
can separate the two columns when their basis values are linearly independent.

Native `CoordinateSet.start()` divides the first target value by its coefficient
and inverts the base origin/scale. Every stored target and mirrored entry must
agree with its forward-mapped value within eight machine epsilons times the
larger magnitude; coefficient-one ties require exact stored equality. Zero
has zero allowance. Nonfinite values, inconsistent equalities and starts outside
bounds are rejected without averaging or projection. Bounds are enforced in
optimizer space. The existing boundary-rounding clamp applies only to q before
multiplication; exact columns describe admitted points, including feasible
one-sided boundary actions. Targets have no independent offsets or clipping.

A reaction coordinate is a named scalar ln K (coefficient a) or a stored
`ReactionLogPolynomial` coefficient a, b, c, d, in units 1, K, 1, K⁻¹. It uses
the same affine map and inclusive bounds. Name tying requires identical
stoichiometry, constant representation and starts, correlation coefficients,
Tref and standard-state identity, and source basis/pressure. Each declaration
retains its own temperature interval. Referenced
matches also share the solvent, the common-molality standard and the effective
species reference of every reacting species, since no conversion between
conventions is declared (EqID: `neutral_reaction_reference_transfer`); their
dilution-path ratios may differ. The derivative is EqID:
`reaction_constant_coordinate_derivative` evaluated at the solved temperature.
Source/reference declarations are preserved in every trial. Scalar constants
are rewritten as exp(ln K); correlations keep their native stored coefficients.
Affinity targets, supplied Gibbs values, dependent reaction sets, thermochemistry-
fixed unreferenced constants cannot be fitted. Coefficient motions are evaluated
by the native law at T(t), including the solved-temperature chain and thermal
products. Apparent-Cp fitting consumes Equilibrium H A2(T,coordinate), including all four
phase-product terms. Physical increments are divided out once before affine
ties, residual slopes and weights. No outer coefficient Hessian is consumed.

The following declaration uses the same native chain for the fixed-pivot
direction in `reaction_constant_coordinate_derivative`:

```python
regression.reaction_enthalpy_shift(
    name, pivot_temperature=..., origin=..., scale=..., bounds=...
)
```

Pivot temperature is required in K;
origin, scale, bounds and the physical result are in J/mol. Ordinary least squares
and coordinate-aware `regression.differentiate`, sequence starts and minimax admit the
declaration; a sequence start is an offset from the declared correlation, and the box must
include zero. The point reader's residual columns have unit
weights. `result.chart.reaction_laws[name]` gives the fitted native correlation;
`regression.reaction_log10_reciprocal(law)` supplies $(A,B,C)$ for the declared
negative base-10 reciprocal form. Replay preserves caller-owned source metadata.

A plain coefficient and one enthalpy shift may target the same reaction. Each
trial assigns the plain coefficient first, then adds the pivot direction to the
fresh supplied law. The pivot invariant compares laws at the same plain value.
The plain physical value remains distinct from the completed law's coefficient.
Duplicate plain coefficients, duplicate enthalpy shifts, and duplicate
log-shift targets on a reaction are refused.

`reaction_log_shift({"reaction_a": 1.0, "reaction_b": -0.5}, origin=0.0,
scale=1.0)` declares one optimizer coordinate with a multiplier for each named
reaction. Each source law receives $\ln K_r(T) \leftarrow \ln K_r(T)+w_r q$.
The coordinate starts at $q=0$ for the supplied laws. Absolute coefficient
assignments precede additive shifts, and the native implicit action differentiates
all affected reaction laws in the same direction.
Replay attaches `result.chart.reaction_laws` and fitted EOS parameters directly,
without applying the coordinates a second time; preserve native double values.

For a nonzero starting shift in a shift-only fit, pre-apply the known amount
$h_0$ to the supplied native law, start the fitted increment $h$ at zero, and
translate total-shift bounds $[l,u]$ to $[l-h_0,u-h_0]$. Serialize $h_0$, $h$ and
the total $h_0+h$ alongside the completed law. The Engine cannot infer an
unreported pre-applied amount. This recipe does not preserve an unshifted plain
coefficient meaning in a combined pair with nonzero $h_0$: that would also
require translating the plain coefficient's origin and bounds. The required
combined chart uses $h_0=0$.

## Prediction Jacobians and fitting (R2, R3)

$\partial y/\partial\theta$ comes from the shared owners only: the Properties
pressure-chart density action for Density, the pressure-chart total caloric
action for IsobaricHeatCapacity (one direction per call), and the solved-state
actions of the equilibrium driver for the equilibrium kinds (a linear sum over $S$, the quotient
rule for $\beta_p$ and amount ratios ($d(A/B)=(dA\,B-A\,dB)/B^2$), the product rule for a mass basis and for
$\mathrm{d}(P\sum_S x) = \mathrm{d}P\sum_S x + P\sum_S\mathrm{d}x$). One
first-action batch per state carries every declared observable and active
direction at one factorization of the solved Jacobian, reusing the problem compiled for the solve; a referenced
problem builds its standard-state parameter jets once for all directions, since
they enter the rows only through $\sum_a (\partial s/\partial\theta_a)(\theta_a-\theta_{a,c})$. The optimizer
Jacobian is $\sqrt{w}\,(\mathrm{d}r/\mathrm{d}y)\,(\partial y/\partial\theta)\,S\,\mathrm{diag}(s)$
with $\mathrm{d}r/\mathrm{d}y = 1/s$ or $1/y$. The bounded fit is a
Levenberg--Marquardt trust region (Ceres, dense QR, one thread) over $u$ in a
chart of the box instead of Ceres' bounds (whose projected line search would
re-solve and differentiate all states at every trial and whose per-coordinate
clamp spoils a step computed as if a bound could be crossed): a step leaving the
box is shortened along its direction to the first bound. The trust-region ratio
keeps the full step's predicted decrease while the evaluated step may be shortened
or clamped, and is not shown to be conservative: in the 149-row reacting MEA fit
it rejected five shortened steps that lowered the cost (full-step ratio at
most $5.6\times10^{-4}$, shortened-step ratio above 0.9997, threshold $10^{-3}$)
under the earlier release rule, and no such step under the current one. Bounds form an
active set in optimizer space, against the physical bounds mapped by the affine
transform (rounding is monotone, so a physical value inside its bounds is inside
these): a coordinate within the named `FIT_ACTIVE_BOUND_DISTANCE` of a bound
whose objective gradient $J^\top r$ points out of the box is on it and is held
where it is for a round, never moved onto the bound; a free coordinate on a
bound it moves toward is clamped instead of shortening the step. A round ends
when Ceres converges, an accepted step puts a free coordinate exactly on a
bound it was not on at the previous accepted point, or the full accepted
weighted optimizer gradient $J^\top r$ selects a coordinate that is not held.
Rejected trials cannot change the set. The accepted-point Jacobian is reused
without another thermodynamic solve; a failed gradient stops with its typed cause.
Any other Ceres stop ends the fit. The set is rebuilt at that point: selected
coordinates join it, and the held coordinates no longer selected (gradient turned
inward) are released together, but only after a Ceres convergence report or when
no coordinate would otherwise stay free. On a held coordinate $\pm g_c$ is its
bound multiplier only where the free gradient vanishes, so release waits until
Ceres stops on the current set (the drop timing of Nocedal and Wright, 2006,
Algorithm 16.3). The convergence report (function, gradient, parameter or
minimum-radius test) is a stopping trigger, not a stationarity certificate;
releasing several coordinates at once is a choice, revisiting a face is not
excluded, and a budget stop leaves before another set update, so a needed release
can be missed (the fit reports its limit). The fit converges when a converged
round leaves the set unchanged or every coordinate is held. Unchanged membership
retains Ceres' function, parameter and gradient stopping criteria; it does not
alone certify a small free projected gradient. Every coordinate held satisfies the bound-gradient signs
to the declared distance. A bound within the same
distance is active for the covariance, and physical values are clamped to their
bounds against the affine map's rounding. Iterations
and time are shared by the rounds; a
trial in which any positive-weight objective observation or action is unavailable is rejected with its
typed cause and observation index retained, never zeroed. Exact raw equilibrium
declarations, including feed basis, phase supports and seeds, reaction/reference inputs and row tolerance, share one compiled central
solve within a fitting evaluation; projection, residual and weight metadata
remain independent. Density and heat-capacity observations remain separate pressure closures.
Validation preparation is reused only at exactly matching resolved EOS values
and reaction declarations. Scalar K and all correlation coefficients belong
to that comparison; a changed reaction coordinate invalidates the compiled
problem even when EOS values match. The last fully successful optimizer point
retains its immutable model and central states: a subsequent equilibrium-observation Jacobian request at that
exact point adds actions without compiling or solving equilibrium again.
Density differentiation retains its pressure-closure work for each direction
batch. Weighted objective and optimizer-Jacobian
finiteness are checked before publishing the trial; failed promotion retains
only the successful residual trial. Warm starts are taken
only from a trial in which every positive-weight objective observation succeeded and are retried cold on
failure. The conditional covariance is $(J^\top J)^{-1}$ of the weighted
optimizer Jacobian, mapped to physical rows by $D = S\,\mathrm{diag}(s)$; it is
withheld as `rank_deficient` when a singular value falls below the named
reciprocal-condition policy, as `active_bound` at a bound, and as
`not_converged` for an iterate the optimizer did not accept as converged (its
rank, singular values and bound diagnostics stay). Rank and the conditional
covariance describe local conditioning at the fitted point under the stated
assumptions; a converged multistart spread describes reproducibility across
those starts; neither establishes structural or global identifiability or
predictive accuracy. The variance
factor $\sum w r^2/(n_w-\mathrm{rank})$ over the $n_w$ rows with positive
weight is reported separately for an unknown common variance and is not
applied; a bound is detected in optimizer space against the exact values
handed to the optimizer. The objective is one half of the sum of squared weighted residuals; because the
terms are non-negative its overflow is independent of summation order, and the
reported row is where the row-order running sum stops being representable. That
row, or a row whose own weighted residual is not finite, is a typed `nonfinite`
trial failure at every evaluation, and no infinite or partial sum is reported as
a cost.

The optional Huber, SoftLOne, Cauchy or Arctan loss changes each standardized
data row's cost according to EqID: `robust_fit_objective`. Retain the
unrobustified residuals and report their influence weights $\rho'(z_i^2)$
alongside them. A declared Gaussian prior adds its own cost in the physical
base-coordinate units. Its covariance ratios compare local fitted variance to
the declared prior variance, either per coordinate or in a declared contrast.
A ratio above one is possible with negative data curvature. A robust loss or
prior withholds the common residual variance factor.

The residual kernel is proper for ordinary Gaussian loss, Huber, SoftLOne and
Cauchy with scale greater than one. Cauchy at scale at most one and Arctan
give a robust score. `target_kind` reports `likelihood` or `robust_score` without
a prior and `posterior` or `generalized_posterior` with one. A likelihood
interpretation uses absolute inverse-variance weighting and excludes stability
requirements. The linearized inverse information and sandwich use EqID:
`robust_fit_information`. For a robust score the first matrix is inverse
objective curvature and the sandwich estimates local statistical covariance.
Both matrices are withheld for singular or indefinite information. See
[ALG-FIT](../../science/algorithms.md#robust-losses-and-gaussian-priors).

The result carries a `status` field (converged, limit_reached,
initial_evaluation_failed, failed) and the solver's own termination message,
which distinguishes an iteration limit from a time limit; a nonzero count of
typed trial failures is a diagnostic of rejected trials, not a failed fit.
Each Ceres iteration's wall time and cost (iteration 0 is the start) and each
failure's residual/Jacobian flag are reported, so a slow or failing fit is
visible from its result.

Fixed-coordinate leaves are valid constants with zero derivative. Observable
and parameter order, units, bases and chain rules must remain explicit through
physical and optimizer coordinates. The common state/equilibrium owner supplies
values and required actions; the fitting layer owns no duplicate EOS or equilibrium.
The [action table](../../science/algorithms.md#alg-actions) determines required
energy order. The total $c_p$ first parameter Jacobian uses third energy
derivatives, the pressure density lift and implicit site coefficients through
the existing Properties action (EqID: `fixed_pressure_heat_capacity_parameter_derivative`).
The ideal-gas record is fixed and is not fitted; errors in it can be absorbed
into fitted residual parameters. No parameter Hessians or reacting-equilibrium
heat capacities are claimed.

Fit the declared discrepancy under stated bounds, transforms, starts, loss and
numerical controls. Retain raw predictions, physical Jacobians, weighted
optimizer-coordinate Jacobians, failed row identities, conditioning and the
termination reason (the status and the solver's termination message). A failed or unsupported state must not become a successful zero
residual or silently disappear from the objective.

Covariance interpretation depends on the data model. With known absolute
independent Gaussian uncertainty and a regular locally linear fit, the inverse
weighted information matrix estimates parameter covariance. With an unknown
common variance estimated from residuals, a separately estimated variance
factor is required. Correlated errors, constraints, rank deficiency, nonlinear
losses and model discrepancy require their stated treatment; no universal
variance multiplier or unconditional covariance promise applies.

A manufactured identifiable case can verify parameter recovery. Agreement with
published property data does not imply unique recovery of a published physical
parameter tuple. Record identifiability, fitted-domain and holdout evidence;
parameter adoption remains an application decision. Use the retained
[literature reproduction classes](literature-reproduction-contract.md), including
the distinction between measured values, evaluated references and source model
curves. Historical Ceres callable names and stage line/time budgets are not
current interfaces or universal acceptance criteria.


## Declared measurement uncertainty

`MeasurementUncertainty` selects errors-in-variables estimation within the
existing native Ceres fit. It declares input and output standard deviations in
physical units and, optionally, one known joint covariance or correlation; no
variance is fitted. The objective and exact
columns are EqIDs `errors_in_variables_objective` and
`errors_in_variables_residual_derivative`, specializing Zavala (2008), thesis
chapter 4, §4.2, Eq. (4.2), printed p. 53. This defines a conditional synthetic
measurement model and establishes no physical validation or global optimum.

Each `MeasurementGroup` explicitly names output rows sharing one physical input
measurement. Distinct groups remain independent at equal nominal states. A row
belongs to at most one group; rows in a group must agree on state, branch and
reference declarations. One positive-sigma input creates one correction and
one prior residual, regardless of output count. A group containing only
zero-weight rows creates neither. Zero input sigma fixes that input exactly.
An absent or otherwise empty declaration follows the ordinary fit. Supplying
only output sigmas gives the equivalent fixed-input Difference weights
$w_i=(a_i/\sigma_{y,i})^2$, retaining absolute-sigma covariance meaning.
Positive external weights must equal one; arbitrary relative weights and
LogRatio do not express the selected physical-unit Gaussian likelihood.

Measured T is in K, P in Pa, independent fractions in mol/mol and salt molality
in mol/kg solvent. Bounds are explicit physical domains, independent of sigma.
The affine fraction chart, EqID `independent_feed_measurement_coordinates`,
resolves the original feed basis once and holds its declared total in mol.
Dependent species solve normalization and charge; the full box is checked
before fitting. Structural zeros, references, stoichiometry, species identities
and phase support stay fixed. No trial input is clipped or renormalized.
Salt molality uses the existing formula-composition owner and a fixed pure
solvent. Changing m does not change the reference ladder.

| Observations | Admitted uncertain inputs |
|---|---|
| Density, IsobaricHeatCapacity | T, P, independent fractions |
| PhaseDensity, EquilibriumPressure, EquilibriumTemperature, PhaseMoleFraction, PhaseFraction, PartialPressure, PhaseAmountRatio, EquilibriumIsobaricHeatCapacity | Fixed T/P and independent feed fractions of one ordinary equilibrium problem |
| LogEquilibriumConstant | Fixed source-law T |
| MeanIonicActivityCoefficient, OsmoticCoefficient | T, P, salt molality in one pure solvent |

Uncertain free solved T/P, compound addition enthalpy, solvation/transfer,
permittivity, caloric enthalpy rows, critical/envelope declarations, references,
hydration targets and mixed-solvent ionic inputs are unsupported in this mode.
Fixed rows can accompany admitted uncertain rows with declared output sigma.
Missing/nonpositive objective sigma, negative/nonfinite input sigma, unsupported
units, overlapping groups, conflicting states and nonphysical feed boxes are
refused with their cause.

`covariance` (physical units) or `correlation` declares one dense row-major
matrix; declaring both is refused. Its m rows are the positive-weight outputs
in observation order, then the positive-sigma inputs in
`column_groups`/`column_inputs` order, so correlations may cross measurement
groups. Zero-weight outputs and zero-sigma inputs occupy no row; all sigmas
remain required. With D the diagonal of those sigmas, R = D⁻¹CD⁻¹. A wrong size,
an empty or nonfinite matrix, a diagonal or symmetry error above 64 m ε, or a
matrix that is not positive definite is refused before fitting. The objective
is ½‖L⁻¹e‖² with R = LLᵀ (EqID `errors_in_variables_objective`).

The existing point-local parameter map D, residual slope and weighting act once
on parameter and input columns. Equilibrium actions share one defining-Jacobian
factorization. Pressure density actions include the molar-mass composition
derivative for kg/m³. Ionic T/P actions differentiate finite, terminal and pure
states; m differentiates only the finite state and molality conversion. Raw
reference actions are the terminal-pair limit, admitted separately for each
consuming sigma when $\sigma_q$ times the limit change $e_f$ of EqID:
`reference_limit_terminal_pair` is at most $5\times10^{-5}$. Failed actions retain their cause.

`InputReconciliation` returns computed inputs, standardized corrections,
penalties, separate output/input costs and the complete standardized Jacobian.
With a matrix, `corrections` remain the standardized physical corrections, while
`penalties` are the squared whitened input components, `output_cost` is half the
squared whitened output block (the marginal output term) and `input_cost` the
remaining conditional term, which depends on output errors under output/input
correlation; their sum is the objective. The Jacobian, `weighted_residuals`,
fit `optimizer_jacobian`, projected gradient, SVD and covariance are whitened;
the public point `optimizer_gradient` stays the raw dy/d(v,u) and
`residual_optimizer_gradient` holds the complete whitened columns. Group labels
identify measurements, not owners of whitened rows.
Its first rows are output rows; subsequent rows and columns follow
`column_groups`/`column_inputs`, after the model-parameter columns. `row_groups`
uses the observation count for an ungrouped output. The authoritative request
retains measured values, sigmas, units, bounds and membership. Ordinary model
parameter vectors and output-row arrays retain their existing order and width.
Objective predictions use reconciled inputs; stored-parameter checks use the
original measured inputs. Report-only failures do not change objective acceptance.

At a regular converged interior point the model covariance is the vv block of
$(J^TJ)^{-1}$ for the full augmented J, then mapped by D. This eliminates input
directions; using only output parameter columns would condition on fitted
inputs. Known absolute sigmas or covariance have no common variance-factor
estimate; the covariance assumption text names the joint Gaussian covariance
when a matrix is declared. Rank
deficiency, unfinished fitting or any active model/input bound withholds
covariance. This is a local Gaussian approximation. Ordered starts reset all
input corrections to zero and keep the shared work budget; minimax with an
uncertainty declaration is refused.

## Electrolyte observations and dependent Born coordinates

[ALG-FIT](../../science/algorithms.md#alg-fit) owns native execution and exact
derivatives. Gamma and Phi are dimensionless on the declared formula-unit
molality basis; solvation and transfer are signed J/mol in the Figiel x-process
convention. Transfer is reference A to composition B. Permittivity is dimensionless;
a declared reference composition makes its prediction a ratio, with the exact
quotient derivative of both pressure-closed states. Liquid branch, solvent
mass, charge-neutral positive integer stoichiometry and selected-ion membership
are admitted before fitting. Phi keeps the single-solvent molality floor.

Each request-local reference shares T/P, solvent fractions, ions and stoichiometry.
Finite states also retain molality or full composition; gamma and Phi share the
same finite activity evaluation. An unchanged optimizer point retains the model,
references and finite states through value-to-column promotion. An active-parameter
change discards them. Values and admitted first columns stay with Properties;
parameter regression performs projection, residual transforms and the chart.

A hydration hold declares a solvation observation/target, Born bracket, energy
and diameter tolerances, and iteration limit. Newton uses exact H_d and bisection
when its step leaves the bracket. Acceptance requires both |H| and the exact
Newton correction or refined bracket width within the inner tolerances.
A held slot cannot be independently free or coupled to another held reference.
The evaluated chart returns physical rows (independent EOS, held Born, then
reaction rows), D, achieved errors, H_d and raw parameter columns. The fitter
and `evaluate_coordinates` use this same chart. Raw columns hold other physical
parameters fixed; the complete optimizer chain includes target coefficients, scales and holds.
Covariance maps as D C_u D^T and remains conditional on fixed hydration targets.

`CheckGroup` declares row membership, absolute native differences or absolute
log10 ratios in decades, max/mean limits, baseline floors and report-only use.
Baseline limits come from a separate fixed parameter declaration. Final checks
use the stored fitted diameters, preserve failed members, and expose signed
errors/slopes, magnitudes, argmax, thresholds and baseline metrics. They change
no least-squares weights or objective. Zero-weight rows are admitted but evaluated
only finally; a logarithm-domain failure preserves its independently valid value.
Optional ordered optimizer starts run through the native `fit_sequence` owner,
with per-fit controls and shared iteration/elapsed limits. Each point reapplies
the same chart; returned candidates retain their checks and causes. Points not
started after exhaustion are absent. This is a bounded local sequence, with no
global-optimum claim.

The native `observations_at` operation constructs manufactured recovery data
from the same evaluated chart and observation evaluator; signed input offsets
are native-unit differences or decades. It performs no fit. This is numerical
verification input generation, not a calibrated parameter dataset.

Singular vectors label independent optimizer and objective-row orders. SVD,
rank, bounds and projected gradient are local diagnostics. Gamma and Phi are
related by Gibbs-Duhem, so independent-error covariance is conditional sensitivity
with the uncertainty and identifiability limits of the declared model.
For a bounded search across possible local basins, use the native
[`global_fit` screener and polishes](../../science/algorithms.md#bounded-global-search-and-local-polishes).
Use the same residual, loss and prior declarations as the standalone fit.
Read screened costs as trial values and compare local fit terminations before
interpreting settled clusters. A lower usable fit cost locates a better
candidate under the declared objective and search budget.

For nonlinear sensitivity use the native [one-coordinate profile scan](../../science/algorithms.md#one-coordinate-profile-scans).
It reoptimizes nuisance coordinates along the sampled branch and reports which
threshold crossings support the declared statistical interpretation.
Constrained minimax estimation uses the request below with its own feasibility
and stationarity diagnostics.

The [joint log target and local experimental design](../../science/algorithms.md#joint-log-target-and-local-experimental-design)
use the same observation actions at a caller-supplied point. The joint target
includes the Gaussian prior and measured-input terms when declared. Design
scores use the Gaussian information in the declared observation and prior
scales. A candidate contributes its residual-chart derivative at fixed
inputs. The resulting D, E and G scores compare prospective measurements
around that point under the declared uncertainty model.

## Local trade-offs between data groups

The [Pareto sweep](../../science/algorithms.md#local-pareto-sweeps) compares
grouped least-squares objectives in the same bounded optimizer chart.
The anchor payoff table estimates the range of each objective over the
sampled local solutions. A zero range means that the anchors revealed no
trade-off for that group. The epsilon levels refer to fractions of these
ranges. Chebyshev weights multiply the normalized costs. Nondominance
concerns the returned usable points only. Neither method certifies the
complete front or gives sampling uncertainty for a trade-off.

## Native constrained estimation

An explicit `MinimaxRequest` declares target rows, objective scale $q$, one
positive scale per check group, positive scaled tolerance, bound-activity
distance and starting margin. The existing fit controls declare iteration
and elapsed limits; the existing native ordered sequence owns shared budgets.
Python transports declarations and reads results. [ALG-FIT](../../science/algorithms.md#alg-fit)
owns the method and numerical lifecycle; the EOS/reference and eliminated-hold
equations remain unchanged.

For targets, $e_i=\log_{10}(y_i/y_{obs,i})$ in decades, with positive arguments.
For guards, $e_j$ is either that unweighted decade error or $y_j-y_{obs,j}$ in
the observation's native unit. Frozen source-baseline rules and floors retain
the existing check meaning. The physical nonlinear program is

$$
\min t,\quad t\geq0,\quad \pm e_i-t\leq0,\quad
\pm e_j-B_g^{max}\leq0,
$$

with a separate $s_{gj}\geq0$ per mean-group member,

$$
\pm e_j-s_{gj}\leq0,\qquad
\frac{1}{n_g}\sum_j s_{gj}-B_g^{mean}\leq0.
$$

The optimizer objective is $t/q$, and each inequality is divided by its
positive declared scale $\sigma$. The target scale is $q$. Errors/slacks retain
decades, J/mol or dimensionless units in the returned point; optimizer
coordinates retain the existing affine convention. Exact first error columns
are $(dy/du)/(\ln(10)y)$ for decades and $dy/du$ for differences. Ceres weights
and residual scales do not enter these constraints. Report-only failures leave
the constrained feasible set unchanged; unavailable enforced members cannot
pass by omission. Final checks use $|e|$, not loose optimizer slacks.

For scaled $c\leq0$ and $l\leq v\leq h$, the diagnostic Lagrangian is
$L=t/q+\lambda^Tc+z_L^T(l-v)+z_U^T(v-h)$, with nonnegative multipliers.
`MinimaxResult` retains the positive-part feasibility norm, infinity norm of
$\nabla F+J_c^T\lambda-z_L+z_U$, negative-part multiplier norm and infinity norm
of complementary products. Auxiliary bound distances are divided by their
error scale; independent distances use $u$. Physical row multipliers are
$q\lambda/\sigma$, physical bound multipliers are $qz$; their units follow the
physical objective in decades per constraint/variable unit. Constraint labels
retain every target/max/link pair and mean aggregate, with original row/group
indices. Slack labels retain group and member indices.

Eliminated holds have no Ipopt equality multiplier. A regular interior hold
permits reconstructed $\nu=-L_d/H_d$ and held/full independent stationarity;
independent tied coordinates retain their affine scales in that comparison.
Bracket-boundary or singular holds retain their cause without a full-space
certificate. Missing final points, exact actions or multipliers make the
associated diagnostics unavailable. `FitResult` retains the common candidate,
failures, chart and checks. Its minimax optimizer Jacobian contains raw value
columns; weighted residuals and least-squares costs/covariance are unavailable.
`evaluate_minimax` returns point values/columns/checks only, with no solver or
KKT conclusion. Same-point root refinement tests numerical error, not physical
uncertainty. Manufactured minimax/equality examples and Engine synthetic rows
establish numerical verification only.
