# States and properties

A state is one homogeneous phase at a specified temperature and composition.
Supply either molar density or pressure. At pressure, declare a density branch
when it matters. The [water notebook](../examples/parameters-and-water-state.ipynb)
checks pressure closure; the [methane caloric notebook](../examples/methane-caloric-properties.ipynb)
adds published ideal thermal records. See
[density closure](../theory/algorithms.md#alg-density) and
[calorics](../theory/algorithms.md#alg-calorics) for their definitions.

## Choose the independent quantities

`model.state(T, rho=..., x=...)` evaluates the T–density chart.
`model.state(T, P=..., x=..., phase="liquid")` solves density at pressure.
For `Pure`, omit `x`. For `Mixture`, provide fractions in `component_ids`
order or a mapping from component names. Omitted mapping entries are zero.
Fractions are dimensionless; temperature is K, pressure Pa and density mol/m³.
Physical electrolyte compositions must preserve charge balance.

A pressure solve may accept an available state as `anchor`. This is a numerical
start on the requested branch, not an instruction to accept an inconsistent
density. Check `density_convergence`, the achieved pressure and
`pressure_density_derivative`. A positive slope is a mechanical condition;
it is not a complete phase-stability test.

The [model reference](../api/eos.rst) owns these call signatures and the
[native state fields](../api/native/eos-state-reference.rst) describe the
returned values and causes.

## Distinguish Ideal, Residual and Total

| Returned quantity | Meaning and unit |
|---|---|
| `residual_helmholtz` and individual contributions | residual A/(nRT), dimensionless |
| `residual_enthalpy`, `residual_internal_energy` | departure from the ideal gas at the same T and density, J/mol |
| Entropy and heat capacities | J/(mol K) |
| `residual_chemical_potential_over_rt` | residual chemical potential divided by RT, component order |
| `log_fugacity_coefficient` | dimensionless ln φ at the state's T and pressure |
| `molar_density` | mol/m³; multiply by mixture molar mass in kg/mol for kg/m³ |

Total calorics add the ideal and residual quantities at the same state.
A residual enthalpy is not an absolute total enthalpy. Heat capacities in the
state record hold composition fixed; a reacting equilibrium heat capacity
also includes composition response and is a different observable.

## Supply ideal thermal records

The Engine reads polynomial, Shomate, NASA7, NASA9, DIPPR107, Planck–Einstein and RMG Wilhoit ideal thermal
forms through declared intervals and reference constants. A
`ThermochemistryRecord` follows the EOS component order and supplies its
pressure standard. `ThermochemistryPacket` reads NASA9, centred-polynomial and anchored correlation
packets and selects named species into that order. Native preparation converts
NASA9 coefficients from the source gas constant to the Engine convention.

The [parameter index](https://github.com/tannerpolley/epcsaft/blob/main/data/docs/parameter-index.md#ideal-gas-thermal-records)
lists NASA Glenn's 17 gases and the Zhang, Que and Chen MEA heat-capacity cubic.
The MEA packet uses 283 < T < 1000 K and declares zero enthalpy and entropy at
298.15 K and 1 bar for sensible-property balances with conserved MEA. The
Engine fixture (`engine/tests/native_inputs.py`), MEA-Absorption-Column
(`reactive_bundle.py`) and Amine-Thermodynamics define their own MEA references.
Reaction enthalpy requires a formation basis. For MDEA, Neumann et al. (2022),
[Table 8](https://doi.org/10.1007/s10765-021-02933-7), give a constant of 4
and two Planck–Einstein oscillators. Supply the ideal-gas enthalpy and entropy
anchors separately. The paper's boiling-point reference applies to the
complete fluid. Burcat's piperazine record is cited
for reference because its licence restricts redistribution for commercial use.

Keep source interval endpoints and anchors. Gaps and ambiguous overlaps are
refused; a piecewise endpoint with an available value need not have an
available derivative across the join. Do not extend or smooth a source
correlation to obtain a requested quantity. The methane notebook checks
published NASA9 values and the exact enthalpy temperature action against Cp;
it does not establish agreement with calorimetry.

## Read polar contributions

`State.dipolar` returns the complete dimensionless polar contribution to
the residual Helmholtz energy. With `dipole-quadrupole` it includes DD,
QQ and FeOs DQ35 once each. The same sum enters the fugacity decomposition.
On a face where just one moment class is present the DQ energy vanishes,
yet inserting a carrier of the missing class can have a finite nonzero
chemical potential. Separate insertions need not predict a simultaneous
change in several absent species. Unsupported directions report
`SupportChange`. Pressure roots must stay on one side of a Padé pole.

## Interpret unavailable outputs

Without thermal inputs, residual properties can remain available while Ideal
and Total calorics are `None`. Inspect `thermochemistry_status` for
`MissingRecord`, `OutsideInterval` or another named cause. Do not substitute
zero or the residual part for an unavailable total property.

`derived_properties=True` requests additional fixed-composition properties
such as compressibility and expansivity. Their availability depends on
mechanical regularity and, for caloric consumers, the required thermal inputs.
A component chemical potential may be unavailable for ionic insertion on an
ion-free support even when the central state is available.

## Electrolyte reference quantities

For activities, construct a reference at the same T, P, parameters and solvent
basis. An ionic reference declares the ion pair and formula stoichiometry;
`Reference.activity` takes formula-unit molality in mol/kg. Solvent activity
and the practical osmotic coefficient use their declared solvent-mass basis.
The [NaCl notebook](../examples/aqueous-nacl-activity.ipynb),
[reference definitions](../theory/algorithms.md#alg-reference) and
[reference calls](../api/reference.rst) show these operations. They do not
supply an arbitrary single-ion convention or a global stability proof.

For a membrane permeable to one neutral solvent, set the reference pressure
to the **solution** pressure. Supply electroneutral solution mole fractions
and name the solvent explicitly, even in a solvent blend.

```python
result = reference.osmotic_pressure(x=x, solvent="water")
pi = result.value  # Pa, or None if the equality did not close
estimate = result.osmotic_pressure_constant_volume  # Pa, if available
```

The signed pressure difference is positive when the matching pure liquid
is at lower pressure. Inspect `result.status`, `cause` and the `lower` and
`upper` pure endpoints before using a finite `candidate`. Each endpoint
reports its chemical potential residual in J/mol and projected error in Pa.
A concentrated ambient solution can have no crossing on the evaluated
liquid interval down to 1 Pa. No tensile branch is assumed.
To request just the common-pressure estimate, use
`reference.osmotic_pressure_constant_volume(x=x, solvent="water")`.
It holds the pure solvent molar volume fixed at the solution pressure.

Derived state outputs include speed of sound, Joule–Thomson coefficient and
compressibilities when requested and available. Partial molar volume, enthalpy
and entropy are also available through the property interfaces. Ideal and total
calorics require caller-supplied ideal-gas thermochemistry; residual calorics do
not. Inspect each result's availability before using it.

## Arrays of independent states

`Mixture.states` and `Pure.states` evaluate declared rows sequentially in one
native call. Temperature is a one-dimensional sequence in K. Specify exactly
one of `rho` (mol/m³) and `P` (Pa), either a shared scalar or one value per row.
Composition is a shared component-order vector, a shared name mapping, or a
matrix with one component-order vector per row. A mixture requires composition;
a pure fluid can omit it. There is no Cartesian product or implicit continuation.

```python
result = mixture.states([280.0, 300.0], rho=200.0, x=[0.4, 0.6])
pressures = result.pressure  # Pa, one list entry per declared row
```

Each property column has the same name and units as on `State`. Columns are
ordinary Python lists, assembled from stored native states when read. Component
and association-site lists preserve their scalar ordering. `rows` contains the
stored `State` or `None`; `status` and `cause` explain a failed row. A failed row
has `None` in every property column. Missing ideal calorics, absent charged
insertions and unrequested derived properties retain the scalar `None` values
and diagnostics without discarding valid residual properties. Set
`derived_properties=True` to request the same derived outputs as scalar `state`.

A shared `phase` selects the pressure-density branch using the scalar rules.
Every pressure row starts without an anchor; previous rows never initialize a
later density solve. Density declarations retain the scalar behavior for phase.
A failed physical row leaves other rows available. Structural errors, such as
array lengths or composition widths that disagree, reject the declaration.
`failure_record` and `first_numerical_failure` retain available native failure
evidence. `DomainError` identifies a scalar domain refusal (Python `ValueError`),
including nonfinite ideal-gas density closure. A returned homogeneous state does
not establish global phase stability. No speed advantage is implied by batching.

## Export results

`StateBatch`, `EquilibriumResult`, `ContinuationResult` and `FitResult` provide
`to_dict()` and `to_json()`. Both retain units, basis, axes, provenance and
diagnostics. JSON uses `null` for unavailable and nonfinite values. The
`nonfinite` mapping identifies the latter by field path. An `EnvelopeResult`
is a typed view of a continuation trace and uses the same exports.

Install `epcsaft[tables]` for `to_numpy()`, `to_pandas()` and `to_xarray()`.
For example, `result.to_numpy()["pressure"]` gives the batch pressures in Pa.
Read `["attrs"]` on the NumPy mapping or `.attrs` on the DataFrame or Dataset
for diagnostics. Continuation traces index phase samples by point and phase
label so the phase count can change along the path.
