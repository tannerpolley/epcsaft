# Process models with IDAES and ASL

The Engine can supply native properties or a qualified solved-equilibrium
mapping to a Pyomo/IDAES model through an AMPL Solver Library (ASL) callback.
The process model owns its material/energy links, unit equations, objective
and outer solve. The Engine owns the thermodynamics and declared native
implicit calculations. See the [action algorithm](../theory/algorithms.md#alg-actions),
[equilibrium formulation](../theory/equilibrium.md) and
[model reference](../api/eos.rst).

## Generic IDAES property package and VLE

Install the optional Python tools with the selected Engine wheel:

```bash
python -m pip install '/absolute/path/epcsaft-<version>-<tags>.whl[idaes]'
```

In a source checkout, `bash tools/setup.sh` creates that checkout's locked
`.venv` and editable Engine install. Run examples from the checkout root;
parameter packets under `data/` are not included in the wheel. The optional
`epcsaft.idaes` module uses IDAES 2.12.0 and Pyomo 6.10.1. It constructs a
`GenericParameterBlock` configuration with the existing FTPx state definition,
LogBubbleDew fugacity equalities and SmoothVLE phase-equilibrium formulation.
The Engine supplies density, component ln(phi), total molar enthalpy,
entropy, heat capacities and Gibbs energy. Exact first and second derivatives
include T, P, composition weights and active EOS parameters.

Run the short standard-unit example:

```bash
.venv/bin/python docs/site/examples/idaes-vle-flash.py
```

It solves a neutral methane/ethane TP flash at 180 K and 1 MPa with a
1 mol/s equimolar feed, using a standard IDAES `Flash`. It prints phase
flows, compositions, densities, native comparisons and balance residuals.
The separate qualification script retains numerical assertions:
`engine/tests/cases/idaes-asl-adapter/scripts/qualify_properties.py`.

State variables are molar flow (mol/s), T (K), P (Pa) and component mole
fractions. Choose `phases=("liquid",)`, `("vapor",)` or both in
`property_configuration`; supply state bounds, initial values and reference
scales explicitly. Density has units mol/m3 and total molar enthalpy J/mol.
Thermochemistry is optional for density, fugacity and material-only VLE;
requesting enthalpy without it raises `MissingThermochemistry`. Caloric
quantities retain the supplied thermal record's anchors and standard pressure.
Enthalpy flows are not comparable with another IDAES package's
`enth_mol_phase`; mixing or translating between packages is unqualified.

For an electrolyte flash, pass `phases=("liquid", "vapor")` and explicitly
list the volatile neutral species in `vapor_components`. For example, use
`vapor_components=("water",)` with liquid water, sodium and chloride ions.
Supply an electroneutral feed in true species mole fractions. The vapor
contains only water, so only water has a fugacity equality. The ions have
no vapor composition variables or pure saturation calls. A neutral mixture
defaults to all components volatile and accepts the same subset option.
When the parent model declares thermochemistry, a reduced vapor model inherits
the matching species intervals and formation references.

IDAES can initialize bubble and dew temperatures using
each volatile component's native critical temperature and pure saturation pressure
and slope. The initializer requires distinct liquid and vapor roots for
every pure query. If a trial exceeds a component's critical point, supply
boundary starts as in the example. The final mixture equations still
equate component fugacities. IDAES owns those equations, the process
balances and the outer solve.

For a pure model, `epcsaft.idaes.pure_saturation_pressure(model, T)` takes
K and returns a result with `pressure_pa`. The reciprocal
`pure_saturation_temperature(model, P)` takes Pa and returns
`temperature_k`. Check `available` and `message` before using a result.
Request `derivative_order=1` or `2` for implicit derivatives with respect
to the fixed intensive followed by the active pure parameters. The Hessian
stores its upper triangle by column.

The ASL function `epcsaft_pure_saturation` takes the fixed intensive,
active pure parameters in record order, a pure property v5 record and
a string selector. Select `"0"` for pressure (Pa), `"1"` for its temperature
derivative (Pa/K) and `"2"` for boiling temperature (K). The slope supports
first derivatives only. Its Hessian would require third derivatives.

### Pressure-property selectors

Use the phase's `equation_of_state_options` from `property_configuration`
and look up the selector in `options["rows"]`. The ASL arguments are
temperature (K), pressure (Pa), $C$ nonnegative weights in the phase model's
component order, active parameters from `options["active_columns"]` in native
units, then the record, row and phase strings (`"0"` liquid, `"1"` vapor). Weights must have a
positive sum and satisfy charge balance. The callback differentiates through
charge projection and normalization. Active inputs always start at $2+C$.

Density and molar enthalpy occupy rows 0 and 1. Component $i$ uses
$2+i$ for $\ln\phi_i$ and solid $s$ uses $2+C+s$ for its saturation
right side, both zero-based. With $N_s$ declared solids, let $b=2+C+N_s$.

| Selector key | Row | Native unit |
|---|---|---|
| `osmotic_pressure` | $b$ | Pa |
| `osmotic_pressure_constant_volume` | $b+1$ | Pa |
| `ln_solvent_activity` | $b+2$ | 1 |
| `compressibility_factor` | $b+3$ | 1 |
| `speed_of_sound` | $b+4$ | m/s |
| `isothermal_compressibility` | $b+5$ | 1/Pa |
| `isobaric_expansivity` | $b+6$ | 1/K |
| `joule_thomson_coefficient` | $b+7$ | K/Pa |
| `bulk_relative_permittivity` | $b+8+N_t$ | 1 |

Here $N_t$ counts declared transport rows. Bulk relative permittivity
requires a declared law valid at the selected state.

For the first three rows pass `solvent=` with a neutral Engine component
ID and select liquid with positive solvent mole fraction. The
[exact pressure](states-and-properties.md#electrolyte-reference-quantities) can return
`PressureLimit`, `NoCrossing` or `Unresolved` while the common-pressure
estimate and log activity remain available. No estimate replaces a refused
exact value. Omitting the solvent preserves the v5 record and all five
response selectors. Missing calorics can prevent sound speed and the
Joule–Thomson coefficient while leaving mechanical rows available.

`epcsaft_pressure_property` supplies requested gradients and packed
Hessians on supported axes. Only live arguments (absent or zero ASL
`dig` flags) and pairs of live arguments participate. Derivatives use
the row unit divided by each differentiated input unit.
`epcsaft_pressure_property_first_order` returns the same value and gradient
and leaves live Hessian entries NaN even after an exact call.

### Phase calorics

The IDAES phase expressions below use the selected density branch and the
same thermochemistry as `enth_mol_phase`. For direct ASL calls, use
`epcsaft_pressure_caloric` or `epcsaft_pressure_caloric_first_order` with
the pressure-property arguments and derivative conventions above. These
callbacks have their own selectors and share the pressure-property density
root at the same point.

| IDAES expression | Caloric row | Unit |
|---|---|---|
| `entr_mol_phase` | 0 | J/(mol K) |
| `cp_mol_phase` | 1 | J/(mol K) |
| `cv_mol_phase` | 2 | J/(mol K) |
| `gibbs_mol_phase` | 3 | J/mol |

The native `PropertyObservable.TotalGibbs` action differentiates $G=H-TS$
including temperature cross terms. Missing records or temperatures outside
their intervals leave density and log fugacity available. At an included
interval endpoint the caloric value remains available, but a derivative
that moves temperature is refused.

### Library and external solver setup

`epcsaft.idaes.asl_library()` resolves the adapter beside the loaded `_core`
extension: `libepcsaft_asl.so` on Linux, `libepcsaft_asl.dylib` on macOS or
`epcsaft_asl.dll` on Windows. It raises if the installed library is missing.
Set `AMPLFUNC` to its absolute path for the outer ASL-enabled solver;
multiple existing entries are separated by newlines (Pyomo's `amplfunc_merge`
uses this convention). In-process Python evaluation alone does not configure
an external executable.

Obtain IDAES extension tools directly from upstream using `idaes get-extensions`
and its supported platform selection, outside the checkout. The normal Ipopt
path is `Path(idaes.bin_directory) / "ipopt"`; the example uses the upstream
IDAES Ipopt 3.13.2 with MUMPS. The wheel and Python extra do not install this
executable. See [optional tools](../contributing.md#optional-process-example-tools)
for external installation and notices. The standalone Rust ASL adapter
uses the Engine's own optimizer for nested equilibrium calculations.
Upstream binaries may
contain Coin-HSL even with MUMPS selected; never redistribute them or copy them
into Engine wheels, documentation outputs or shared caches.

Put Ipopt options in an option file and pass `option_file_name`; this executable's
AMPL command-line option interface does not recognize every native Ipopt option.
Select `hessian_approximation exact`, `linear_solver mumps`, `tol 1e-11`,
`constr_viol_tol 1e-11` and `acceptable_iter 0`. Read the runtime user-options
log with `print_user_options yes` and `print_level 5`, rather than `ipopt -=`.
The derivative verification additionally selects `derivative_test second-order`,
`derivative_test_tol 1e-4`, `derivative_test_perturbation 1e-6` and
`point_perturbation_radius 0` to check at the declared in-domain start.

Use `solve_with_diagnostics(solver, flowsheet, logfile=path)` to preserve the
combined solver output and receive an exception with native callback messages
and the log path if the solve fails. A trial refusal recovered by Ipopt remains
in the log and is not a failed final solve. For direct Python evaluation,
`PropertyExternalFunction` reads ASL `Errmsg` and raises the native cause,
instead of silently returning NaNs. `check_state(state, phase)` reads native
endpoint diagnostics and warns if a sole root has no classified phase side.

### Phase identity and limits

The steady molar-flow flash requires positive mole fractions for the
components present in each phase and classified local density roots.
Each phase's own mixture density root must classify as its requested liquid or
vapor side on its own (T, P, x) isotherm, or the strict equilibrium call is
refused. This is mixture-root classification, not a pure-component critical
test. A component above its own critical temperature is admitted when both
phase roots classify, including methane at the retained 219.459 K near-dew
point. Unclassified VLE roots and resolved opposite branches are refused.
Single-phase packages admit a sole unclassified root with an explicit endpoint
warning. No arbitrary density cutoff selects a phase.

SmoothVLE evaluates fugacity equalities at a smoothed temperature between the
mixture bubble and dew temperatures. With liquid-only components it uses
only the bubble temperature as a lower limit. Incipient-phase flow remains small rather
than exactly zero at phase disappearance. The qualification uses the finest
smoothing pair (1e-6 K, 5e-8 K) for its absent-fraction criterion; defaults
(0.01 K, 0.0005 K) and the intermediate pair expose smoothing bias. A small
phase flow is not evidence of exact coexistence. The brine comparison covers
a nonreactive material flash with water-only vapor. Critical passage,
reacting VLE and global stability remain unqualified.

Inactive-phase calorics at actual stream T can be unavailable even when its
incipient fugacity calculation exists at the smoothed temperature. Material-only
flash does not request them. Energy balances require valid total enthalpy in
every phase they consume; unavailable enthalpy is never replaced by zero or
residual enthalpy. Strict and ordinary records retain two native models/caches;
coincident points can incur an extra density search. The longer
[methane property notebook](../examples/index.md#methane-property-transport)
retains the local property-transport verification.

### Margin for one declared trial phase

Use `epcsaft.eos.phase_margin_asl_record(model, *, parent, trial, composition)`
to declare the homogeneous parent, trial phase, trial support and starting
composition in an `epcsaft.asl.phase_margin.v1` record. For a `Mixture`
or `Pure`, set each phase to `"liquid"`, `"vapor"` or the corresponding
`PhaseKind`. Supply positive starting amounts keyed by component ID, or
a sequence in model order with zeros for omitted species. Bind
`epcsaft_phase_margin` through IDAES `PropertyExternalFunction` for values,
gradients and Hessians, or `epcsaft_phase_margin_first_order` through gradients.
Pass real arguments in order (T in K, P in Pa, C parent weights, active
model parameters θ) and strings (record, selector). Selector `0` returns
the dimensionless stationary margin $\tau=\mathrm{TPD}^*/(RT)$.
Selector `1+i` returns the normalized trial mole fraction for zero-based
component i on the support. Off-support selectors raise `inactive_support`.

Choose neutral trial species with positive parent weights. This admits
bubble, dew and neutral liquid–liquid trials, including ion-free vapor over
brine. Any trial ion raises `charged_trial_support`, so ionic liquid–liquid
onset remains excluded ([#727](https://github.com/tannerpolley/epcsaft/issues/727)).
Justify omitted neutrals. Even an ideal same-kind trial omitting one parent
species j gives $\tau=-\ln(1-x_j)>0$. A negative margin indicates a
Gibbs-energy decrease and zero marks onset on the declared support alone.
A positive margin certifies neither other trials nor global stability.

Each new point starts cold from the supplied composition. The stationary
composition can jump between basins as inputs change. Derivatives apply
within one regular basin and do not differentiate through a flash.
For a reacting parent, process equations must hold reaction equilibrium.
The trial uses a frozen parent plane and carries no reacting qualification.

## Equilibrium callbacks

Prepare `equilibrium.asl_record` for the phase-component-amount callback.
Declare an affine feed map, phase supports, an anchor and an identity gap.
The native callback performs the declared equilibrium calculation and supplies
exact first and second actions for the qualified feed controls. IDAES owns
the flowsheet, ports, outlet equations, recovery constraint and optimization.
Process equations map the Engine's phase amounts onto the declared mol/s feed
basis. See the [two-liquid settler](../examples/index.md#two-liquid-settler)
for the formula-flow mapping, numerical checks and qualification limits.

The [equilibrium reference](../api/equilibrium.rst) and
[native equilibrium callback fields](../api/native/equilibrium.rst) define
the record and its controls. Keep the qualified phase-identity conditions;
coalescence or a changed support can make a derivative unavailable rather
than returning a meaningful zero.

## What runs in Pyomo and what runs in the Engine

Python may declare the external process equations in Pyomo/IDAES and invoke
the outer process solver. This is the only place where equations outside the
Engine are solved; density, equilibrium, fitting and continuation
calculations still run in the Engine.

A property-based external phase-equilibrium model is responsible for its own
process equations and their claims. Do not describe its result as an Engine equilibrium solve
unless it actually consumes the Engine's declared-equilibrium mapping.

## Optional tools and numerical limits

The property callback example needs the installed Engine library and the
Python packages; the settler also needs an external Ipopt executable and
PyNumero support. The repository locks the Python packages used by the full
docs build. Obtain IDAES extension tools directly from upstream and preserve
their notices, as described in
[optional process-example tools](../contributing.md#optional-process-example-tools).
The external Ipopt process uses MUMPS for these examples.

The upstream executable contains HSL even when MUMPS is selected. It is an
external build-time tool: do not put it, its libraries, archives or environment
in Engine wheels, documentation downloads or uploaded site outputs.

The methane pressure-property comparison establishes neutral derivative
transport; the settler establishes the stated fixed-T/P ionic two-liquid
feed mapping. Neither implies arbitrary ionic/reacting thermal process
qualification, global optimality, or physical validation. Preserve the
case-specific supports, references, controls and checks before extending a
process calculation.
