# State points

Use `StatePoint` to read scalar properties by CAPE-OPEN Thermo 1.1 name.
Supply plain numbers in base SI. A pure fluid needs two inputs. For mixtures,
also supply a feed or mole fractions in component order or by component ID.

```python
from epcsaft import StatePoint

point = StatePoint(propane, temperature=300.0, density=12000.0)
sound_speed = point.speedOfSound                    # m/s
point.update(temperature=300.0, pressure=1e5, phase="Vapor")
density = point["DENSITY"]                          # mol/m³
branch_changed = point.state.density_branch_mismatch
```

A point can also be constructed with a model and composition alone.
Each update takes a complete new pair and phase specification. It retains the
composition until another `fraction=` is supplied. To specify the feed basis,
pass exactly one of `fraction=` and `feed=` at construction. Every admitted route
accepts `eq.Amounts` in mol, `eq.MoleFractions`, `eq.MassFractions`, or
`eq.Molalities` in mol/kg solvent. Native feed resolution applies the declared
basis and checks charge balance. Omit `phase` to request a checked flash for every equilibrium pair.
T–ρ stays a direct homogeneous read. A `Discover` object selects trials,
mode or work budgets. The point requires a decided Full endpoint even with
fast selection. Explicit fluid branches stay on their declared topology.

```python
from epcsaft import equilibrium as eq

point = StatePoint(mixture, fraction={"benzene": 0.5, "toluene": 0.5})
liquid, vapor = eq.Phase("L", kind="liquid"), eq.Phase("V", kind="vapor")
point.update(temperature=450.0, pressure=692155.28, phase=(liquid, vapor))
if point.success:
    liquid_density = point.phase("L").density
    vapor_fraction = point.phase("V").phaseFraction
else:
    print(point.result.message)
```

A returned unsuccessful solve replaces the stored state with `point.success == False`.
A raising refusal or native exception leaves the previous state unchanged.

## Input pairs and native routes

| StatePoint inputs | CoolProp pair | FeOs 0.10.1 interface | Native route and phase declaration |
|---|---|---|---|
| `temperature`, `density` | DmolarT | State with temperature and density | Homogeneous `model.state(T, rho=...)`. The density selects no branch, so the state is `Unknown`. Leave `phase` unspecified. |
| `temperature`, `pressure` | PT | State with temperature and pressure, or PhaseEquilibrium.tp_flash | One declared phase uses `model.state(T, P=..., phase=...)`. Chemistry, several declared phases, or discovery use `eq.Problem`. |
| `temperature`, `phaseFraction` | QT | PhaseEquilibrium.bubble_point, dew_point, pure | Free pressure. Liquid and vapor are implied. |
| `pressure`, `phaseFraction` | PQ | Boundary methods at fixed pressure | Free temperature. Liquid and vapor are implied. |
| `pressure`, `enthalpy` | HmolarP | State with pressure and molar_enthalpy, or PhaseEquilibrium.ph_flash | Free temperature. Supply thermal records for the consuming species. |
| `pressure`, `entropy` | PSmolar | State with pressure and molar_entropy, or PhaseEquilibrium.ps_flash | Same requirements as P–H. |
| `internalEnergy`, `volume` | DmolarUmolar | State with volume and molar_internal_energy | Free temperature and pressure. Supply both guesses and thermal records. |
| `temperature`, `volume` | — | — | Free pressure. Supply a pressure guess. |
| `pressure`, `volume` or `density` | DmolarP | — | Solve T with molar volume or reciprocal molar density. |
| `pressure`, `internalEnergy` | PUmolar | — | Solve T. |
| `temperature`, `enthalpy`, `entropy` or `internalEnergy` | HmolarT, SmolarT, TUmolar | — | Pair T with one caloric property and solve P. |
| `enthalpy`, `entropy` | HmolarSmolar | — | Solve T and P. |

PV, P–ρ, PU, TH, TS, TU and HS select a local solution on a neutral,
nonreacting fluid branch. Each free intensive needs a guess.

One-phase T–P accepts `"Liquid"`, `"Vapor"`, or a free-amount `Phase`. Native
compilation admits explicit supports and guesses. Multiple phases can be given
as a tuple. Phase labels come from the declarations or the native discovery
result. Strings give the labels `L` and `V`. The point reports the *returned*
density branch for a direct pressure solve. Read the requested branch, mismatch
flag and stable root count on `point.state`. Declared equilibrium phases report
their declared kind. For discovery, the Engine identifies the density branch
at each solved fluid composition and reports `Liquid`, `Vapor`, or `Unknown`
when it cannot identify a side.

Construction accepts `reactions`, `solids`, `neutral_reference`,
`standard_gibbs_j_per_mol` and `row_tolerance` and forwards them to `eq.Problem`.
A T–ρ point refuses chemistry. Solids admit TP, PH and PS. Supply crystal calorics and
temperature-dependent dissolution laws for PH and PS. TV and UV admit
reacting and ionic fluids with fixed-source reaction standards.
A one-phase T–P point with chemistry uses the solved fluid for `fraction`
and `density`.

Supply `temperature_guess` in K or `pressure_guess` in Pa for a free
intensive. For P–Q, supply a temperature guess near coexistence if the native
default cannot initialize that boundary. With Q = 0 the vapor amount is pinned to
zero. With Q = 1 the liquid amount is pinned to zero. Interior Q requires
conserved total moles. Read the solved vapor share with
`point.phase("V").phaseFraction`.

A molar target requires conserved total moles. For reacting P–H and P–S, use the
native total targets `enthalpy_j` (J) or `entropy_j_per_k` (J/K) when moles
are not conserved. For TV and UV the corresponding extensive inputs are
`volume_m3` and `internal_energy_j`. A target outside the declared two-phase caloric interval
can be refused by the native solve. See [declared equilibrium](declared-equilibrium.md).

Phase-fraction solves return the solution reached from their initialization.
The Engine assigns no supercritical label.

### Pairs without a native route

| Pair | CoolProp names | Reason |
|---|---|---|
| Q–H, Q–S | HmolarQ, QSmolar | A caloric row requires free phase amounts. |
| S–U | SmolarUmolar | This combination has no admitted cell. |
| ρ–H, ρ–S, Q–ρ | DmolarHmolar, DmolarSmolar, DmolarQ | Density requires fixed T or P. |
| Mass-basis pairs | Dmass, Hmass and other mass keys | The state point serves the Mole basis. |

## Property names

Attribute and case-insensitive bracket reads return the same value. The
CoolProp and FeOs columns give the corresponding names in those interfaces.

| StatePoint | Basis and SI unit | Engine source | CoolProp | FeOs 0.10.1 |
|---|---|---|---|---|
| temperature | K | Input or equilibrium temperature | T | temperature |
| pressure | Pa | Input, equilibrium pressure or State.pressure | P | pressure() |
| density | Mole, mol/m³ | molar_density | Dmolar | density |
| volume | Mole, m³/mol | T–V and U–V input or overall equilibrium molar volume | — | volume (extensive) |
| fraction | Mole, component vector | Resolved feed on a direct state, solved composition on a fluid phase | mole fraction getters | molefracs |
| phaseFraction | Mole, dimensionless | Native fluid-phase fractions on equilibrium points, unity on a homogeneous state | Q (vapor only) | PhaseEquilibrium.vapor_phase_fraction |
| compressibilityFactor | dimensionless | compressibility_factor | Z | compressibility() |
| compressibility | 1/Pa | isothermal_compressibility, positive κₜ | isothermal_compressibility | isothermal_compressibility() |
| enthalpy | Mole, J/mol | total_enthalpy | Hmolar | molar_enthalpy() |
| entropy | Mole, J/(mol K) | total_entropy | Smolar | molar_entropy() |
| enthalpyF, enthalpyNF, gibbsEnergyF, gibbsEnergyNF | Mole, J/mol or Mass, J/kg | Native enthalpy or Gibbs energy on the selected reference basis | — | — |
| entropyF, entropyNF | Mole, J/(mol K) or Mass, J/(kg K) | Native entropy on the selected reference basis | — | — |
| delta_h_vap | Mole, J/mol or Mass, J/kg | Vapor enthalpy minus liquid enthalpy on a qualified coexistence result | — | — |
| internalEnergy | Mole, J/mol | total_internal_energy | Umolar | molar_internal_energy() |
| heatCapacityCp | Mole, J/(mol K) | total_isobaric_heat_capacity | Cpmolar | molar_isobaric_heat_capacity() |
| heatCapacityCv | Mole, J/(mol K) | total_isochoric_heat_capacity | Cvmolar | molar_isochoric_heat_capacity() |
| logFugacityCoefficient | dimensionless, component vector | log_fugacity_coefficient | fugacity_coefficient(i) gives the coefficient | ln_phi() |
| speedOfSound | m/s | speed_of_sound | speed_of_sound | speed_of_sound() |
| jouleThomsonCoefficient | K/Pa | joule_thomson_coefficient | first_partial_deriv(iT, iP, iHmolar) | joule_thomson() |
| enthalpy.Dmoles, entropy.Dmoles, volume.Dmoles | Mole, J/mol, J/(mol K), m³/mol | Partial molar fields on the native state | — | partial_molar_enthalpy(), partial_molar_entropy(), partial_molar_volume() |
| internalEnergy.Dmoles, heatCapacityCp.Dmoles, heatCapacityCv.Dmoles | Mole, J/mol and J/(mol K) | Partial molar fields at fixed T and P, one thermal record per species | — | — |
| logFugacityCoefficient.Dmoles | mol⁻¹ | Log coefficient rows by amount columns on one pressure branch | — | — |
| X.Dtemperature, X.Dpressure | [X]/K, [X]/Pa | Native pressure actions at constant composition and the other intensive | first_partial_deriv | Per-property methods such as dln_phi_dt and dln_phi_dp |
| Ideal and residual contributions, site fractions, branch diagnostics | Engine units | point.state or point.phase(label).state | Hmolar_residual, Smolar_residual | contribution methods |

On a homogeneous point or fluid phase, `F` selects the formation convention
and `NF` the nonformation convention. A conversion needs the corresponding
declared offset. Gibbs energy requires both enthalpy and entropy on the
requested basis. Use `point.read("enthalpyF", basis="Mass")` for J/kg.

For a mixture, `point.coexistence_enthalpy_gap()` returns both phase compositions
with the enthalpy difference. A mass read subtracts the two phase-specific
enthalpies in J/kg. Pass `liquid=` and `vapor=` labels to select a pair.

Every homogeneous state requests derived properties. The five caloric
properties on an equilibrium phase use the native `PhaseProperty` observable.
This preserves reacting caloric values when individual species lack thermal
records. An unavailable native value reads as `None`. For phase properties, inspect
`state.unavailable_properties`, `state.thermochemistry_status`, or the native
action in `point.phase(label).property_results[name]` after a caloric read;
overall and extensive equilibrium system reads retain their native action in
`point.property_results[name]`.

Equilibrium points expose `SystemEnthalpy` (J), `SystemEntropy` (J/K),
`SystemInternalEnergy` (J) and `SystemVolume` (m³) as extensive native reads.
Their overall molar counterparts are `enthalpy`, `entropy`, `internalEnergy`
and `volume`. The Engine divides by the equilibrium fluid moles. Reactions
can change this amount from the feed. Missing thermochemistry makes the
caloric reads `None` while mechanical volume remains available.

```{doctest}
>>> from epcsaft import Mixture, Parameters, StatePoint, equilibrium as eq
>>> species = ("benzene", "toluene")
>>> params = Parameters.from_packets("data/packets", [("feos-gross-sadowski-2001/1", species)],
...                                 k_ij={("benzene", "toluene"): 0.0})
>>> point = StatePoint(Mixture(params), feed=eq.Amounts(dict.fromkeys(species, 1.0)),
...                    temperature=450.0, pressure=692155.2824229583)
>>> point.stateOfAggregation
('Liquid', 'Vapor')
>>> 0 < point.volume < point["SystemVolume"]
True
>>> point.SystemEnthalpy is None
True
```

On a split, `phaseFraction` is an ordered tuple over fluid phases. Overall
composition is unavailable for several reacting fluid phases or for several
fluid phases with a solid present. Use `point.phase(label)` for properties
specific to a fluid phase.
Each declared solid has its own label and state of aggregation `Solid`.
CAPE-OPEN phase-property reads on a solid raise `StatePointError`. Read the
native amounts in mol of formula units and saturation indices in decades from
`point.solid_amounts` and `point.solid_affinity_decades`, in declaration order.
A present solid excludes overall molar enthalpy, entropy, internal energy and
volume because the Mole basis counts fluid phases. The extensive system reads
include solid volume and available solid calorics.

`StatePointError` names a refused pair, basis, phase or identifier. Examples
include a pinned fluid declaration, missing formation data and an unpaired
`delta_h_vap` request. Native declaration and EOS exceptions propagate. A returned unsuccessful equilibrium solve leaves
`point.success` false and retains its message, estimates and diagnostics in
`point.result`. Reading a property then raises with the native message.

For independent arrays of homogeneous inputs use
[Mixture.states](states-and-properties.md#arrays-of-independent-states).

### Optional Pint quantities

Install `epcsaft[units]` to supply Pint scalars or arrays to state and
reference calls, equilibrium declarations, action directions and fit
observations. Plain numbers keep their documented units. Use absolute
temperatures such as `degC` for a state or guess and `delta_degC` or K for
a temperature direction, residual scale or standard deviation.
Incompatible dimensions raise `StatePointError` for state-point inputs and
`ParameterError` for model inputs.

Keep extensive and molar targets distinct. For example, use kJ for
`enthalpy_j` and kJ/mol for `enthalpy_j_per_mol`. A species mass supplied
to `Amounts` requires its declared molar mass. In `Molalities`, solutes
use mol/kg of solvent and solvent entries give relative mol amounts.

Parameter increments follow their native family units. Supply
`parameters=model.parameters` to `ParameterActionDirection` for a
temperature-law coefficient whose unit depends on its polynomial power.
For `SolvedStateActionDirection`, pass the same ordered list of
`ActiveParameter` objects used to construct the model as
`parameter_descriptors`, along with `parameters=model.parameters`.
This distinguishes, for example, a dimensionless intercept from a slope
in 1/K. When the family alone determines each unit, you can supply
`parameter_families` instead. Plain increments keep their native units
even when mixed with quantities.

Use `regression.measurement_uncertainty` to convert output standard
deviations and covariance entries in observation order.

`point.quantity(name)` and `point.phase(label).quantity(name)` return values
in canonical SI units using Pint's application registry. They also wrap
property vectors, extensive system values, and the supported named
derivatives. Unavailable values still return `None`, and vectors with partial
availability return a tuple of quantities and `None` entries. Plain SI calls
work without Pint.

```{doctest}
>>> from epcsaft import Parameters, Pure, StatePoint
>>> from pint import get_application_registry
>>> Q_ = get_application_registry().Quantity
>>> propane = Pure(Parameters.from_packets("data/packets", [("feos-gross-sadowski-2001/1", ["propane"])]))
>>> point = StatePoint(propane, temperature=Q_(26.85, "degC"), pressure=Q_(1, "bar"), phase="Vapor")
>>> batch = propane.states(Q_([20, 26.85], "degC"), P=Q_(1, "bar"), phase="vapor")
>>> batch.molar_density[1] == point.density
True
>>> point.quantity("temperature").to("K").magnitude
300.0
>>> point.phase("V").quantity("pressure").to("bar").magnitude
1.0
```

## Solvent and electrolyte references

Call `point.reference(...)` with the same reference options as
`model.reference(...)`. It uses the point's resolved temperature and pressure
and returns the Engine's `Reference`. An unsuccessful point or one without
finite temperature and pressure raises `StatePointError`. Read activities and
osmotic coefficients through that reference so their standard state is explicit.

For a neutral solute absent from the liquid, `reference.henry_constants`
accepts an electroneutral `background` in component order as mole fractions
or a Pint percentage array. Omitting it uses the stored solvent blend.
With a declared salt formula, `reference.sechenov` takes the formula
molality in mol/kg of that blend or an equivalent Pint quantity. Its
coefficient is in kg/mol. Check `status` for an unresolved sign or an
unavailable endpoint before using the coefficient.

```{doctest}
>>> from epcsaft import Mixture, Parameters, StatePoint, equilibrium as eq
>>> ions = ("sodium-cation", "chloride-anion")
>>> ids = ("water", *ions)
>>> brine = Mixture(Parameters.from_packets("data/packets", [("held-2014-strategy2/1", ids)]))
>>> feed = eq.Molalities({ion: 1.0 for ion in ions}, solvent=("water",), solvent_mass_kg=1.0)
>>> point = StatePoint(brine, feed=feed, temperature=298.15, pressure=1e5, phase="Liquid")
>>> options = dict(solvent_fractions=(1.0, 0.0, 0.0), ions=ions, stoichiometry=(1, 1))
>>> activity = point.reference(**options).activity(1.0)
>>> direct = brine.reference(298.15, 1e5, **options).activity(1.0)
>>> activity.mean_ionic_molality_scale == direct.mean_ionic_molality_scale
True
```

The same activity result gives `mean_ionic_mole_fraction_scale`,
`mean_ionic_molality_scale` and `mean_ionic_molarity_scale`. The molarity
conversion uses the density of the salt-free blend at the same temperature
and pressure. `ionic_strength_mol_per_kg` counts every ion per kilogram of
the declared solvents. `ionic_strength_mol_per_m3` uses solution volume.

To add salt to a liquid, pass the actual background amounts in component order.
For example, `point.reference(**options).apparent_properties(background_moles=(55, 1, 1), increment_mol=0.5, final_increment_mol=0.1)`
compares two additions to 55 mol of water already containing 1 mol of each
ion. Each result is per mole of added NaCl. Chemistry stays frozen.
`dilution_enthalpy` is the final minus initial apparent enthalpy in J/mol.
`relative_enthalpy` uses the zero-addition limit in that brine. Both cancel
the ideal enthalpy. Absolute enthalpy and heat capacity require caloric records
for the formula ions. Check each quantity's `status`, `cause` and
`subtraction_error` before using its `value`. An unresolved small difference
retains its estimate.

For a hydrogen-ion reference with water as its sole solvent, call
`reference.aqueous_ph(x=x, hydrogen_ion="hydronium-cation", aqueous_solvent="water", standard_molality=1.0, gauge="eos")`
with the matching component names. The dimensionless `activity` and `ph`
use the declared standard in mol/kg and the EOS single-ion gauge. The caller
identifies the chemical species. The Engine does not infer pH from a salt
loading or solve for speciation.

## Derivatives by CAPE-OPEN name

Read `point["enthalpy.Dtemperature"]` on a single liquid or vapor, or
`point.phase("L")["volume.Dpressure"]` on a specified phase of a split.
`.Dtemperature` holds pressure and the phase mole fractions fixed.
`.Dpressure` holds temperature and the phase mole fractions fixed.
`.Dmoles` uses model component order and holds the other amounts fixed.

| Property | `.Dtemperature` and `.Dpressure` | `.Dmoles` |
|---|---|---|
| `enthalpy`, `entropy`, `volume` | Scalar | Component list |
| `internalEnergy`, `heatCapacityCp`, `heatCapacityCv` | Scalar | Partial molar component list, with thermal availability by species |
| `logFugacityCoefficient` | Component list | Matrix of log coefficient rows by amount columns, mol⁻¹ |
| `pressure`, `compressibilityFactor`, `compressibility`, `isobaricExpansivity`, `speedOfSound`, `jouleThomsonCoefficient` | Scalar | Unavailable |

The log coefficient matrix uses the phase amount. A homogeneous feed uses
its declared inventory (one mole for mole fractions). A solved phase uses
its own returned moles, including after splitting or reaction. The derivative
keeps that phase homogeneous at the returned composition with frozen
chemistry. Ionic rows and columns use the formal EOS single-ion convention.
For a gauge-independent scalar, contract both sides with charge-neutral vectors.
Individual ionic partial molar values also use this EOS convention.
Sum them in charge-neutral formula proportions for a physical quantity.
For partial Cv, compute the frozen-composition Cv at each state's volume
and differentiate the extensive heat capacity at fixed T and P.

The first `heatCapacityCp.Dmoles` or `heatCapacityCv.Dmoles` read evaluates
both lists at the retained phase density. The phase keeps the native state
with per-species availability in `property_results` under both names.
For direct `state` or `states` calls, set `partial_heat_capacities=True`
to include both lists and the other derived properties. With only
`derived_properties=True`, partial internal energy remains available
and the two partial heat capacity fields are `None`.

`StatePointError` gives the reason for an unsupported identifier or phase.
An `Unknown` phase has no pressure chart for these reads. A liquid or vapor
with a native unavailable derivative gives `None` for the affected value.
For pressure actions, the phase view retains the native result under the
canonical identifier in `point.phase(label).property_results`.

## Derivatives along the specified pair

Use `point.derivative(of, wrt=...)` to change one input of the point and hold
the other fixed. For instance, the pressure derivative of a bubble point with
respect to its input temperature follows the saturation curve. A P–H point
with molar `enthalpy` gives a temperature derivative in K mol/J. If the point
was built with extensive `enthalpy_j`, the derivative is in K/J.

```python
bubble = StatePoint(propane, temperature=300.0, phaseFraction=0.0)
dp_dt = bubble.derivative("pressure", wrt="temperature")
```

| Point | Observable `of` | Direction `wrt` |
|---|---|---|
| Homogeneous T–ρ | All properties in the table above except `volume` | `temperature`, `density`, composition or active parameter |
| Direct T–P | The same properties. `volume` supports T and P directions. | `temperature`, `pressure`, composition or active parameter |
| Equilibrium | `temperature`, `pressure`, per-phase `fraction`, `density` and the five caloric properties | Fixed `temperature` or `pressure`, a declared caloric or `volume` input, feed amount, active parameter or reaction-law coefficient |

For a homogeneous point, `wrt=("composition", (1.0, -1.0))` supplies a
mole-fraction direction in component order for a neutral binary.
`wrt=("active_parameters", parameter)` selects a native `ActiveParameter`
in its own units. The selected temperature direction holds density fixed
on T–ρ points and pressure fixed on T–P points. Both return tagged log
coefficient results in component order. Pressure on the T–P chart is
the exact control. The compressibility factor always uses achieved EOS
pressure and the T–P log coefficient uses the target reference pressure.

Use `model.density_derivatives` or `model.pressure_derivatives` with
`observables=` and `axes=` in the desired order. Each axis is a native
action direction with physical increments. Read `jacobian[row][axis]`
or request `hessian=True` for `hessian[row][axis][axis]`. Each entry
retains its observable, component, value, action and availability cause.
The returned `units` follow the expanded rows. The separate
`model.log_fugacity_amount_jacobian` requires a positive `amount_mol`.

For a positive composition use
`model.thermodynamic_factor(T, P, x=x, phase="liquid", amount_mol=N, dependent="water")`.
The dimensionless `gamma` matrix uses `axis_ids` for both rows and columns.
The full `chart` and `eos_gauge_rows` use `row_ids` by `axis_ids`. For ions,
one dependent gives formal normalization-only columns. Pass two dependent
names with different charges for a neutral chart. Supply `neutral_combinations`
as a sequence of species mappings to read `neutral_actions` in that order.
These contract log activities before weighting. Check `row_status` and
`neutral_status` for the availability of each entry. A root on the opposite
side or between loops gives `DensityUnavailable`. Charged compositions with
permittivity lacking a unit vacuum limit require a liquid-side witness.

On an equilibrium point, select a phase or component using a tuple such as
`("density", "L")` or `("fraction", "V", "methane")`. Native observables
`PhaseAmount`, `PhaseVolume`, `SystemEnthalpy`, `SystemEntropy`,
`SystemInternalEnergy`, `SystemVolume`, `EquilibriumIsobaricHeatCapacity`,
`SolidAmount` and `SolidSaturationIndex` also work. Feed directions take a
component ID or index, for example `wrt=("feed_amounts_mol", "methane")`.
Active parameters take their native index. Reaction-law directions take
`("reaction_coefficients", reaction_index, coefficient_index)` with zero-based
indices.

On a solved equilibrium, always select one fluid phase for
`compressibilityFactor`, `compressibility`, `isobaricExpansivity`,
`speedOfSound`, `jouleThomsonCoefficient` and `phaseFraction`. For example,
`point.derivative(("phaseFraction", "V"), "temperature")` follows the vapor
share of total fluid moles, excluding solids. The pinned `phaseFraction`
cannot be used as a direction. Select both phase and component for
`("logFugacityCoefficient", "L", "methane")` and for the mole fraction
`("fraction", "L", "methane")`. Each returns one result along the solved
path, including changes in composition and density.

Read `status` and `action` on the native result. On a homogeneous point,
`logFugacityCoefficient` returns a list of native results. Molar-volume
partials are native observables whose derivative is in `value`. Equilibrium
results retain `diagnostic_message` when the native calculation supplies one.
Each named scalar direction applies a unit physical increment.

## Cross a supplied boundary

At a binary bubble point, use the same phase labels and observable names
as for `point.derivative`. For CO₂ followed by nitrogen with no active
parameters, a pressure drop at fixed temperature gives the following
vapor-side request.

```python
point = StatePoint(model, temperature=240., phaseFraction=0.,
                   fraction=(.95, .05), pressure_guess=5.15e6)
drop = eq.BoundaryPath(eq.SolvedStateActionDirection(0., -1., [0., 0.], []))
answer = point.boundary_actions(
    eq.BoundaryKind.PhaseAppears, "V", drop,
    [("phaseFraction", "V"), ("logFugacityCoefficient", "V", "nitrogen")],
    side=eq.BoundarySide.After,
)
```

The call reuses the point's equilibrium and leaves the point unchanged.
The path can vary pressure even though the pinned bubble calculation solved
for it. Check `answer.event.status` and `answer.event.after.actions` before
reading the [one-sided actions](solved-state-derivatives.md#one-sided-actions-at-a-phase-boundary).
