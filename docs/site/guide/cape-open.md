# CAPE-OPEN property package

`epcsaft.capeopen` exposes CAPE-OPEN Thermo 1.1 interfaces to Python callers.
Create a `PropertyPackage` from an Engine model and its fluid phase declarations.
Attach a `MaterialObject` or a foreign Python material with the same ordered
compound list and the material methods below. The package runs the calculations
and the material stores the inputs and results. Simulator integration via COM
or .NET is outside the Python interface.

Identifiers, bases and phase labels are case-insensitive. Methods return output
arguments in their CAPE-OPEN order. Property arrays are tuples, including
one-element tuples for scalars. `None` represents UNDEFINED.

## Interfaces

| Interface | Python methods |
|---|---|
| ICapeThermoMaterial | `ClearAllProps`, `CreateMaterial`, `CopyFromMaterial`, `GetPresentPhases`, `SetPresentPhases`, `GetOverallTPFraction`, `GetTPFraction`, and Get/Set pairs for `OverallProp`, `SinglePhaseProp` and `TwoPhaseProp` |
| ICapeThermoMaterialContext | `SetMaterial`, `UnsetMaterial` |
| ICapeThermoCompounds | `GetCompoundList`, `GetNumCompounds`, `GetCompoundConstant`, `GetConstPropList`. Use `GetTDependentPropList`, `GetPDependentPropList`, `GetTDependentProperty` and `GetPDependentProperty` for pure compounds. |
| ICapeThermoPhases | `GetNumPhases`, `GetPhaseList`, `GetPhaseInfo` |
| ICapeThermoPropertyRoutine | `CalcSinglePhaseProp`, `CalcAndGetLnPhi`, `CheckSinglePhasePropSpec`, `GetSinglePhasePropList`. Ordered pairs use `GetTwoPhasePropList`, `CheckTwoPhasePropSpec` and `CalcTwoPhaseProp`. |
| ICapeThermoEquilibriumRoutine | `CheckEquilibriumSpec`, `CalcEquilibrium` |
| ICapeThermoUniversalConstants | `GetUniversalConstantList`, `GetUniversalConstant`, for `molarGasConstant` |

The material also exposes the compound, phase and universal-constant getters.

### Pure compounds

`GetTDependentProperty(props, temperature, compIds)` takes K and returns
`vaporPressure` (Pa), saturated `liquidDensity` (mol/m³), `volumeOfLiquid`
(also `liquidVolume`, m³/mol) and `heatOfVaporization` (J/mol). The last
quantity is the vapor minus liquid residual enthalpy at coexistence. The
ideal enthalpy cancels at equal temperature. With thermochemistry, request
`idealGasHeatCapacity` and `idealGasEntropy` (J/(mol K)) or
`idealGasEnthalpy` (J/mol). Entropy uses the record's standard pressure.
`GetPDependentProperty(["boilingPointTemperature"], pressure, compIds)`
returns saturation temperatures in K at the specified pressure in Pa.

Each property contributes one value per requested compound in the supplied
order. Use `compIds=None` for model order. A missing curve, charged compound
or missing ideal reference raises `ECapeThrmPropertyNotAvailable`. Its
`propVals` retains available values and uses `None` for missing entries.
An undefined list, unknown compound or nonpositive or nonfinite input raises
`ECapeInvalidArgument`. Unsupported properties raise `ECapeLimitedImpl`.

### Compound constants

`GetCompoundList()` returns the six columns below in order, with components in
model order. Packet-backed identifiers come from the packet version that
supplied each component. An entirely unavailable column returns `None`.

| Column | Constant identifier | Source or availability |
|---|---|---|
| `compIds` | — | Model component IDs |
| `formulae` | `chemicalFormula` | Packet formula |
| `names` | `iupacName` | Packet IUPAC name |
| `boilTemps` | — | `None` |
| `molwts` | `molecularWeight` | Relative molar mass, the numerical value of g/mol |
| `casnos` | `casRegistryNumber` | Packet CAS registry number |
| — | `charge` | Native species charge number |
| — | `SMILESformula` | Packet SMILES |

`GetCompoundConstant` returns values grouped by property. Pass `compIds=None`
to request all compounds. Unknown compounds or an undefined
property list raise `ECapeInvalidArgument`. Unsupported constants raise
`ECapeLimitedImpl`. If a requested value is missing,
`ECapeThrmPropertyNotAvailable.propVals` holds the full tuple with `None` in
the unavailable positions.

### Material store

| Operation | Effect |
|---|---|
| Set or get a property | Each Overall, phase or ordered phase pair holds one value and basis per identifier. Setting another basis replaces the entry. Missing values or a different read basis raise `ECapeThrmPropertyNotAvailable`. |
| Set a phase or phase-pair property | Adds any absent phase with `Cape_UnknownPhaseStatus`. A Get on an absent phase raises `ECapeFailedInitialisation`. |
| `SetPresentPhases(labels, statuses)` | Requires one status per distinct label. Retains the listed phases and drops values of removed phases, including pair values. With no phases present, `GetPresentPhases()` returns `(None, None)`. |
| Set phase `temperature`, `pressure` or `fraction` | Changes a phase at `Cape_AtEquilibrium` to `Cape_UnknownPhaseStatus`. An Overall write leaves phase statuses as they were. |
| `ClearAllProps`, `CreateMaterial`, `CopyFromMaterial` | Clear values and phases, create an empty material with the same package, or copy from an Engine material with matching compound and phase lists. An incompatible copy raises `ECapeFailedInitialisation`. |
| Invalid input to a setter | An invalid label, basis, status or required array length raises `ECapeInvalidArgument`. A non-finite value raises `ECapeOutOfBounds`. |
| `flow`, `totalFlow` | Stored as supplied. |

`CapePhaseStatus` defines `Cape_UnknownPhaseStatus` (0), `Cape_AtEquilibrium` (1)
and `Cape_Estimates` (2).

## Equilibrium specifications

Both flash methods take two sequences `(identifier, basis, phaseLabel[, compound])`
and a `solutionType`. Either pair order works. Use `"Unspecified"`, and omit the
compound or pass `None` or `""`. `"Normal"`, `"Retrograde"`, `"Mass"` and a named
compound are recognized capability refusals. For standard CAPE-OPEN
specifications, `"Mole"` or `None` requests the property's table basis (for
example, `enthalpy` is read on `"Mole"` and `pressure` on `None`). The extensive
`epcsaft:enthalpy_j` and `epcsaft:entropy_j_per_k` specifications require `None`
basis and refuse `"Mole"`.

| Pair | Specifications | Present phases and native route |
|---|---|---|
| T–P | Overall `temperature` and `pressure` | Use the T–P table below. |
| P–H | Overall `pressure` and `enthalpy` | Solve with the present phases declared. |
| P–S | Overall `pressure` and `entropy` | Solve with the present phases declared. |
| Reacting P–H | Overall `pressure` and `epcsaft:enthalpy_j` | Use a total in J per mole of Overall feed, with `None` basis. |
| Reacting P–S | Overall `pressure` and `epcsaft:entropy_j_per_k` | Use a total in J/K per mole of Overall feed, with `None` basis. |
| T–Q | Overall `temperature` and vapor `phaseFraction` | One liquid and one vapor. Solve for pressure. |
| P–Q | Overall `pressure` and vapor `phaseFraction` | One liquid and one vapor. Solve for temperature. |
| U–V | Overall `internalEnergy` and `volume` | Declare the fluid phases without a chemistry configuration. Solve for temperature and pressure. |
| T–V | Overall `temperature` and `volume` | Declare the fluid phases without a chemistry configuration. Solve for pressure. |

P–H and P–S require thermochemistry for the modeled species. A native refusal
outside the declared coexistence interval raises `ECapeSolvingError`. T and
density are a homogeneous [StatePoint](state-point.md) input. Unsupported
equilibrium pairs such as T–H use the StatePoint refusal reasons.
For the standard molar caloric pairs and interior quality, the check reports
pair support. The calculation raises `ECapeLimitedImpl` if the native
declaration does not conserve total moles.

| Present phases for T–P | Action |
|---|---|
| One fluid phase with `support=None` | Evaluate the declared phase. |
| One fluid phase with `support=None` and present solids | Solve with the fluid and the solid labels present on the material. |
| Two or more fluids, all with `support=None`, and no present solids | Pass the present declarations as native discovery trials. |
| Present solids with any other fluid count or specification pair | Refuse the specification. |
| Any explicit phase support | Refuse the specification. This applies to every equilibrium pair. |
| No phases or a label outside the package | The check returns `False`. The calculation raises `ECapeFailedInitialisation`. |

`CheckEquilibriumSpec` checks syntax and capability using the present labels
without reading stored property values. `CalcEquilibrium` repeats these checks,
then reads Overall `fraction` on `Mole` and the specified values. It also reads
a stored Overall temperature or pressure as a guess for that intensive when
the pair leaves it free.

Discovery assigns each phase the first unused present label of its identified
state. Two liquids take liquid labels in native order. An `Unknown` state
takes the first unused label, and a result with no matching label raises
`ECapeSolvingError`. After the solve and label assignment succeed, each found
fluid phase receives `temperature`, `pressure`, `fraction` and `phaseFraction` in
that order. The package writes any free Overall temperature or pressure and
sets the found phases to `Cape_AtEquilibrium` as its final write. The Overall feed fraction
stays as supplied. At Q = 0 or 1 both phases still receive equilibrium values
and status, including the phase with zero amount.

### Flash and read phase properties

```{doctest}
>>> from epcsaft import Mixture, Parameters, capeopen, equilibrium as eq
>>> ids = ("benzene", "toluene")
>>> params = Parameters.from_packets(
...     "data/packets", [("feos-gross-sadowski-2001/1", ids)],
...     k_ij={("benzene", "toluene"): 0.0},
... )
>>> package = capeopen.PropertyPackage(Mixture(params), phases=[
...     eq.Phase("Liquid", kind="liquid"), eq.Phase("Vapor", kind="vapor"),
... ])
>>> material = capeopen.MaterialObject(package)
>>> package.SetMaterial(material)
>>> labels = ("Liquid", "Vapor")
>>> status = capeopen.CapePhaseStatus
>>> material.SetPresentPhases(labels, (status.Cape_UnknownPhaseStatus,) * 2)
>>> t, p = ("temperature", None, "Overall"), ("pressure", None, "Overall")
>>> package.CheckEquilibriumSpec(t, p, "Unspecified")
True
>>> material.SetOverallProp("fraction", "Mole", (0.5, 0.5))
>>> material.SetOverallProp("temperature", None, (450.0,))
>>> material.SetOverallProp("pressure", None, (692155.28,))
>>> package.CalcEquilibrium(t, p, "Unspecified")
>>> material.GetPresentPhases() == (labels, (status.Cape_AtEquilibrium,) * 2)
True
>>> package.CalcTwoPhaseProp(["kvalue"], ("Vapor", "Liquid"))
>>> k = material.GetTwoPhaseProp("kvalue", ("Vapor", "Liquid"), None)
>>> k[0] > 1 > k[1]
True
>>> round(material.GetSinglePhaseProp("phaseFraction", "Vapor", "Mole")[0], 6)
0.4
```

Calculate density on the vapor composition the flash wrote, then reflash at
3 MPa to obtain the liquid alone.

```{doctest}
>>> package.CalcSinglePhaseProp(["density"], "Vapor")
>>> round(material.GetSinglePhaseProp("density", "Vapor", "Mole")[0], 3)
210.074
>>> material.SetOverallProp("pressure", None, (3e6,))
>>> package.CalcEquilibrium(p, t, "Unspecified")
>>> material.GetPresentPhases() == (("Liquid",), (status.Cape_AtEquilibrium,))
True
```

## Flowsheet simulator example (DWSIM)

Because `epcsaft.capeopen` exposes the CAPE-OPEN Thermo 1.1 calls in Python
without a COM or COBIA binary server, desktop simulators that support Python
scripting can call the package directly. The flowsheet below was built, saved,
reloaded, and solved in DWSIM 9.0.5 on Linux using a built-in Python Script
Unit Operation (`ePC-SAFT Flash`) that passes the feed stream (`T`, `P`, molar
flow, and mole fractions) to the installed `epcsaft` environment via JSON and
runs `CheckEquilibriumSpec`, `CalcEquilibrium`, and `CalcSinglePhaseProp` on
the same equimolar benzene/toluene flash (`450.0 K`, `692155.28 Pa`,
`100.0 mol/s`) shown above.

![DWSIM 9.0.5 flowsheet showing Feed entering ePC-SAFT Flash and splitting into Vapor_Out and Liquid_Out](dwsim-benzene-toluene-flash.png)

| Quantity | DWSIM source | Value | `|DWSIM - epcsaft|` |
|---|---|---:|---:|
| Vapor fraction `V/F` | `Vapor_Out` molar flow / `OutputVariables` | `0.4000000356` | `0.0` |
| Vapor composition `(y_benzene, y_toluene)` | `Vapor_Out` | `(0.586063, 0.413937)` | `0.0` |
| Liquid composition `(x_benzene, x_toluene)` | `Liquid_Out` | `(0.442625, 0.557375)` | `0.0` |
| Molar density `(rho_V, rho_L)` (mol/m³) | `CustomUO.OutputVariables` | `(210.074, 8119.136)` | `0.0` |
| Mass density `(rho_V, rho_L)` (kg/m³) | `CustomUO.OutputVariables` | `(17.629, 697.696)` | `0.0` |
| Enthalpy `(h_V, h_L)` (J/mol) | `CustomUO.OutputVariables` | `(85582.3, 53970.0)` | `0.0` |
| Compressibility `(Z_V, Z_L)` | `CustomUO.OutputVariables` | `(0.880613, 0.022785)` | `0.0` |

Outlet stream `T`, `P`, molar flows, and phase mole fractions are preserved
verbatim from `epcsaft.capeopen`, and the exact phase densities, enthalpies,
and compressibility factors remain available in the unit operation's
`OutputVariables`. Downstream DWSIM material streams recalculate secondary
properties with the flowsheet's attached DWSIM property package; registering
`epcsaft.capeopen` directly in a simulator's native Property Package dropdown
requires a `.NET` plugin (DWSIM) or a COM/COBIA bridge (Windows simulators such
as COCO/COFE, Aspen Plus, or HYSYS), which remains outside the Python
interface.

## Vocabulary and bases

| Basis | Identifiers and units |
|---|---|
| UNDEFINED (`None`) | `temperature` (K), `pressure` (Pa), `compressibilityFactor` (dimensionless), `compressibility` (1/Pa), `speedOfSound` (m/s), `jouleThomsonCoefficient` (K/Pa) and `logFugacityCoefficient` (dimensionless, in compound order) |
| `Mole` | `fraction` and `phaseFraction` (dimensionless), `density` (mol/m³), `enthalpy` and `internalEnergy` (J/mol), `entropy`, `heatCapacityCp` and `heatCapacityCv` (J/(mol K)), `volume` (m³/mol, equilibrium specification) |
| Basis of the base property | `.Dtemperature` and `.Dpressure` for the supported caloric, volume and log-fugacity-coefficient derivatives. The five caloric properties and `volume` support `.Dmoles` for partial molar values. |

### Transport and interfacial tension

For neutral phases with fitted transport records, `CalcSinglePhaseProp`
returns dynamic `viscosity` (Pa·s) and `thermalConductivity` (W/(m·K)).
Use basis `None` for both values and their exact native derivatives.
`.Dtemperature` and `.Dpressure` hold composition fixed on the selected
density root. `.Dmoles` gives one derivative per compound at fixed
temperature, pressure and other amounts, with one mole in total.
Charged models and missing fits raise `ECapeThrmPropertyNotAvailable`.
The package omits `.Mass`, `.DmolFraction`, `diffusionCoefficient` and
electrical conductivity. The latter two have no mapping here for the
required diffusion or mobility inputs.

For `surfaceTension` (N/m, basis `None`, value only), first run
`CalcEquilibrium` with this package's `MaterialObject`. Request a neutral,
nonreacting vapor–liquid or liquid–liquid pair from that solution with
`CalcTwoPhaseProp`. Planar density gradient theory requires influence
parameters. Both phases must remain at `Cape_AtEquilibrium` with their
solved temperatures, pressures and mole fractions. Editing those inputs
invalidates the solution. The package refuses missing or stale endpoints
without repeating the flash.

### Mass-specific reads

The Python request suffix `.Mass` selects kg in place of mol for density,
volume, enthalpy, entropy, internal energy, Gibbs energy and both heat capacities.
Append `.Dtemperature` or `.Dpressure` for fixed-composition derivatives
except for Gibbs energy. For example, `density.Mass.Dpressure` writes
`density.Dpressure` with basis `"Mass"`. The native mixture molar mass in
kg/mol multiplies molar density and divides molar specific quantities.
A new basis replaces the previous entry. Flash specifications and phase
compositions retain their existing mole basis.

### Fugacity derivatives and ordered pairs

Flag 8 requests the fixed-T,P amount Jacobian. For N compounds, Python
returns the derivative of ln φᵢ with respect to nⱼ at index `i*N + j`
(zero-based, all other amounts fixed). A mole-fraction vector represents
one mole, as does `logFugacityCoefficient.Dmoles` on the material with
undefined basis. The explicit call also accepts nonnegative amounts with
positive total. Scaling all amounts by a factor divides the Jacobian by
that factor. Formal ionic columns use the Engine's single-ion gauge.
Physical electrolyte contractions require charge-neutral directions.

These Python conventions extend [Thermo 1.1, pages 81–82 and 121](https://www.colan.org/wp-content/uploads/2015/05/CO_Thermo_1.1_Specification_311.pdf#page=82).
The specification uses one mole and groups vector derivatives by perturbation
column (`j*N + i`). Clients requiring that layout should transpose the Python
matrix before flattening.

`CalcTwoPhaseProp` evaluates both present fluid phases at their stored
temperature, pressure and mole fractions. For the ordered pair (1, 2),
`logKvalue` is ln φ₂ − ln φ₁ and `kvalue` is φ₂/φ₁. At equilibrium the
latter equals x₁/x₂ on common positive support. Both accept `.Dtemperature`
and `.Dpressure` for a common change at fixed phase compositions. Results
use undefined basis. The package evaluates the entire request before writing.

Read `GetSinglePhasePropList()` for the calculable identifiers. The flash
writes temperature, pressure, composition and phase fraction. The
[StatePoint vocabulary](state-point.md#property-names) also describes direct
Python reads for formation and nonformation calorics and the coexistence
enthalpy difference. These reads are outside the CAPE-OPEN single-phase list.
Activity quantities
are available through `StatePoint.reference()`. Ions are compounds when present
in the model. Supply Overall mole fractions over the true species. The Engine
checks electroneutrality where required by the native declaration.

A chemistry package forwards its reactions, neutral reference, and standard
Gibbs energies to the Engine for equilibrium and single-phase property
calculations. `CalcSinglePhaseProp` requires `Cape_AtEquilibrium` so the
properties refer to the stored phase composition. `CalcAndGetLnPhi` uses the
supplied composition directly, independent of phase status or chemistry.

On the Engine's `MaterialObject`, a chemistry flash stores `epcsaft:amounts`
with `None` basis on each fluid phase in mol per mol of Overall feed.
`phaseFraction` on `Mole` is the share of the total equilibrium fluid amount.

Configured solids appear as `Solid` with type `PureSolid`. Each solid present
before a T–P flash stays present at equilibrium with temperature and pressure.
The Engine's material also stores `epcsaft:solid_amounts` in mol of formula
units per mol of feed and `epcsaft:solid_affinity_decades` in decades, both
with `None` basis. Solid composition, phase fraction, and calculated
single-phase properties are unavailable. Foreign materials receive standard
values only.

## Method results and exceptions

| Method | Result and exceptions |
|---|---|
| `CheckSinglePhasePropSpec` | Boolean for property and package phase support, without requiring a material. An undefined argument raises `ECapeInvalidArgument`. |
| `CheckTwoPhasePropSpec` | Checks the identifier and two distinct declared fluid phases. Undefined arguments or a malformed pair raise `ECapeInvalidArgument`. |
| `CalcTwoPhaseProp` | Missing phases or inputs raise `ECapeFailedInitialisation`. Unknown or repeated labels raise `ECapeInvalidArgument`. Solids and unsupported properties raise `ECapeLimitedImpl`. Unavailable values and branch mismatches raise `ECapeThrmPropertyNotAvailable`. |
| `CalcSinglePhaseProp` | Writes supported properties after all requested values are available. An undefined argument or unknown label raises `ECapeInvalidArgument`. Unsupported properties raise `ECapeLimitedImpl`. Missing phase inputs raise `ECapeFailedInitialisation`. Native solve errors raise `ECapeSolvingError`. A branch mismatch or unavailable value raises `ECapeThrmPropertyNotAvailable`. |
| `CalcAndGetLnPhi` | Returns `(lnPhi, lnPhiDT, lnPhiDP, lnPhiDn)`. `CapeCalculationCode` flags 1, 2 and 4 request values and T/P derivatives. Unrequested slots are `None`. Flag 0 returns four `None` values. Bit 8 requests the amount Jacobian. An invalid flag mask or label raises `ECapeInvalidArgument`. `moleNumbers` must contain one amount per compound, or the call raises `ECapeFailedInitialisation`. Branch mismatches and unavailable values raise `ECapeThrmPropertyNotAvailable`. |
| `CheckEquilibriumSpec` | Boolean for a syntactically valid request. Syntax errors raise `ECapeInvalidArgument`. |
| `CalcEquilibrium` | Writes equilibrium results. Syntax errors and unknown identifiers raise `ECapeInvalidArgument`. Known unsupported specifications raise `ECapeLimitedImpl`. Missing inputs, invalid present labels and native declaration errors raise `ECapeFailedInitialisation`. Native EOS errors, unsuccessful results and unlabelled results raise `ECapeSolvingError`. A single-phase branch mismatch raises `ECapeThrmPropertyNotAvailable` before writes. |
| Compound constants and material methods | See the compound and material tables above. |
| `GetUniversalConstant` | Returns the Engine's molar gas constant in J/(mol K). An unknown identifier raises `ECapeInvalidArgument`. |

`CheckEquilibriumSpec`, `CalcEquilibrium`, `CalcSinglePhaseProp`, `CalcTwoPhaseProp` and
`CalcAndGetLnPhi` raise `ECapeBadInvOrder` when no material is attached.
Exceptions include the method name, and translated errors retain their cause
in `__cause__`. With a foreign material, a setter error can leave earlier
successful writes in place.

## Interface-to-Engine routes

| Method | Engine route |
|---|---|
| `GetCompoundList`, `GetCompoundConstant` | Model component IDs, native masses and charges, and the supplying packet's identifiers |
| `GetPhaseList`, `GetPhaseInfo` | Labels and aggregation states from the package's fluid and solid declarations |
| `CheckSinglePhasePropSpec`, `GetSinglePhasePropList` | StatePoint property and derivative tables |
| `CalcSinglePhaseProp` | Material `GetTPFraction`, one-phase StatePoint, then a property read and `SetSinglePhaseProp` per requested identifier |
| `CalcAndGetLnPhi` | One-phase StatePoint from the arguments and the requested logarithmic fugacity coefficient reads |
| `CheckEquilibriumSpec` | StatePoint pair admission and the material's present phase declarations |
| `CalcEquilibrium` | Material inputs, native StatePoint flash or discovery, then solved phase and intensive values written to the material |
| `GetUniversalConstant` | Native `GAS_CONSTANT_J_PER_MOL_K` |
