# Declared equilibrium

Declare the phases and species that may participate, the feed basis, and the
fixed or free intensive quantities. The native Engine solves the resulting
balance and chemical-equilibrium equations through one shared driver.
The [methane/ethane notebook](../examples/methane-ethane-phase-equilibrium.ipynb)
shows a bubble point and a flash. The
[equilibrium formulation](../theory/equilibrium.md) and
[equilibrium algorithm](../theory/algorithms.md#alg-equilibrium) define the rows.

## Phases, supports and guesses

A `Phase` has a name, kind, amount declaration and optional species support.
Support means the species with coordinates in that phase; omitted species
have structural zero amount. It differs from an initially small fraction.
Use explicit supports for restrictions that belong to the physical problem.
The compiler determines the admitted default support when none is supplied.

A liquid can contain charged species only with phase electroneutrality.
A neutral vapor support does not acquire ions from their presence in another
phase. Composition guesses initialize a solve; they neither prescribe the
final composition nor prove that the chosen phases are stable.

Use component-name mappings when preparing guesses to avoid confusing input
order with native support order. Returned phase compositions can be read with
`phase_mole_fractions(phase)` in the model's component order. See the
[declaration reference](../api/equilibrium.rst) and
[native result records](../api/native/equilibrium.rst).

## Feed basis and amount constraints

| Declaration | Supplied basis |
|---|---|
| `Amounts` | species amounts, mol |
| `MoleFractions` | dimensionless mole fractions |
| `MassFractions` | dimensionless mass fractions; molar masses are required |
| `Molalities` | solute species mol/kg, declared solvent set and solvent mass in kg |

A salt formula feed and an explicit-ion feed have different total species
amounts. Keep formula-unit molality distinct from the sum of ionic molalities;
see [formula and explicit-ion feeds](../examples/index.md#formula-and-explicit-ion-feeds).

`Free()` leaves a phase amount or intensive quantity to be solved; for temperature or pressure, `Free(guess)` additionally supplies an initial value in K or Pa, respectively. `Pinned(value)` fixes a
phase amount condition. With an absolute-amount feed, phase amounts are mol;
with a normalized fraction feed the amount constraints follow that normalized
basis. Do not treat a phase fraction as an absolute amount.

```{doctest}
>>> from epcsaft.equilibrium import Free, Pinned
>>> temperature = Free(250.0)
>>> temperature.guess
250.0
>>> Pinned(0.0).value
0.0
```

## Declare a problem from a mapping

`problem_from_mapping` accepts every field of [`Problem`](../api/equilibrium.rst).
Use a list of phase records for a declared topology. A free intensive can
include a starting guess. A phase pin gives the fraction of the feed in mol.

```{doctest}
>>> from epcsaft.equilibrium import problem_from_mapping
>>> bubble = problem_from_mapping({
...     "T": 180.0, "P": {"free": True, "guess": 1e5},
...     "feed": {"basis": "mole_fractions", "values": {"methane": 0.5, "ethane": 0.5}},
...     "phases": [
...         {"name": "L", "kind": "liquid", "composition_guess": {"ethane": 0.5, "methane": 0.5}},
...         {"name": "V", "kind": "vapor", "amount": {"status": "pinned", "value": 0.0}},
...     ],
... })
>>> bubble.P.guess
100000.0
```

Use `"discover"` for default discovery or supply the fields of `Discover` as
the `phases` mapping, for example `{"mode": "fast", "trials": [{"name": "V", "kind": "vapor"}]}`.
Each trial uses the same support, composition and packing guesses as a declared
phase. Feed bases are `amounts`, `mole_fractions`, `mass_fractions` and
`molalities`. The last also takes `solvent` and `solvent_mass_kg`.

Use the typed field names for nested records. Both `critical` and `spinodal`
accept `density_guess_mol_per_m3` and `mode_guess`. Spinodal `density_nodes`
are also in mol/m³. An `envelope` takes a `kind` of `LogTemperature`,
`LogPressure` or `LogK`, a dimensionless `target` and, for `LogK`, a zero-based
`component` index. Set `azeotrope` to a Boolean.

Reaction and solid records accept a `ReactionLogPolynomial` field mapping
under `correlation` and a `ReactionReference` mapping under `reference`.
Write enum members by name, such as `CommonMolalityInfiniteDilution` for
`source_basis` or `PureLiquid` in `neutral_reference.species_reference`.
A solid can specify `pressure_min_pa`, `pressure_max_pa` and a list of
`calorics` intervals. Each interval takes `lower`, `upper`, `lower_inclusive`,
`upper_inclusive` and a `correlation` with `source_pressure` and `form`.
The form takes `kind` (`shomate`, `polynomial`, `dippr107`, `nasa7` or `nasa9`)
and the corresponding ideal correlation constructor fields. Typed records
can be used directly at any of these positions.

Plain numbers use the units of the typed declaration. With Pint, pass the
quantity itself, for example `{"P": Q(1, "bar")}` where
`Q` is the registry's quantity constructor. Separate unit keys and unknown
fields are rejected. Choose either a total or a molar target for each
property. The same native compiler checks both input styles for conflicting
targets and physical admissibility.

## Boundary and flash specifications

A fixed-T/P flash declares both intensives numerically and lets the phase
amounts change. A bubble declaration pins the incipient vapor amount at zero;
a dew declaration pins the incipient liquid. `bubble_point` and `dew_point`
construct those declarations at fixed temperature with pressure free.
`Pure.saturation(T)` constructs a pure-fluid liquid/vapor boundary problem.
These are specifications for the shared driver, not separate Python solvers.

Check the returned temperature (K), pressure (Pa), amounts (mol on an amount
feed), compositions, balances and classified residuals. Nonempty state arrays and finite temperature/pressure identify an available
candidate; the achieved convergence record determines whether
it meets the requested tolerance. A declared solve performs no unrequested
tangent-plane trials. Explicit tests belong to
[stability and discovery](stability-and-discovery.md).

## Liquid–liquid boundary from one composition

For two nonreacting liquids sharing the same mobile species, declare fixed
`T`, free `P` and `prescribed_liquid_composition` in mole fractions by species
name. Supply two liquid phases in order and an electroneutral estimate for
the conjugate composition. Omit `feed` and leave the phase amounts
unspecified.

The solve locally refines a nearby estimate. At the water/ethanol/isobutanol
and sodium chloride test point at 293.15 K, the tested transfers of up to
0.001 mole fraction between water and isobutanol in the conjugate guess
converged from both 100 and 101 kPa. At 0.01 mole fraction, both starts returned
`unresolved separation` with no pressure. A failed start is refused and
returns no boundary state.

The returned state contains both compositions and molar densities, the
common pressure in Pa, and `electric_potential_difference_v` in volts, second
liquid minus first. The amounts array is empty and the extensive objective
is unavailable (NaN). An unresolved separation
leaves the state unavailable. Accepted results can seed a nearby declaration
on the same model and ordered support. Solved-state actions, natural
continuation and the equilibrium AMPL Solver Library interface are
unavailable for this specification.

A fixed-temperature, fixed-pressure feed split uses inventory and the lever
rule to determine phase amounts. This declaration fixes one endpoint and
determines pressure. A membrane with impermeant charge has selective
transport and a fixed-charge contribution to electroneutrality, and may
support unequal pressures.

## Warm starts for ordered states

For nearby feeds, temperatures or pressures on the same declared phase branch,
pass the previous accepted `EquilibriumResult` as `start` to
`solve_equilibrium`. The native driver still checks start and layout admission.
Keep the original phase guesses for a cold fallback. Before accepting either
result, check convergence, component and phase balances, charge balance and
phase identity; check derivative admission too if derivatives are needed. A
successful solve alone does not establish phase stability. See
[diagnostics](diagnostics.md) for the returned records.

For example, given `model` and an ordered `feeds` series of amount mappings for
water, ethanol, isobutanol, Na⁺ and Cl⁻, the following two-liquid declarations
use the preceding accepted result. `acceptable` represents the caller's checks
above, including its phase-identity criterion; do not replace it with `success`
alone.

```python
from epcsaft.equilibrium import Amounts, Phase, Problem, solve_equilibrium

previous = None
for feed in feeds:
    problem = Problem(
        T=293.15, P=1e5, feed=Amounts(feed), row_tolerance=1e-10,
        phases=[
            Phase("phase-0", kind="liquid", support=model.component_ids,
                  composition_guess=(.8, .05, .05, .05, .05)),
            Phase("phase-1", kind="liquid", support=model.component_ids,
                  composition_guess=(.2, .1, .6998, .0001, .0001)),
        ],
    )
    result = solve_equilibrium(model, problem, start=previous)
    if previous is not None and not acceptable(result, feed):
        result = solve_equilibrium(model, problem)  # cold fallback
    if not acceptable(result, feed):
        raise ValueError("Neither start produced an acceptable equilibrium")
    previous = result
```

The model component order for these guesses is water, ethanol, isobutanol,
Na⁺, Cl⁻. In the measured eight one-mole feed series at 293.15 K and 100 kPa,
with unchanged row and site tolerances, this reuse reduced equilibrium
evaluations from 464 to 77 compared with independent cold starts. This is a
case-specific work count, not a guarantee for another series. The published
independent-start timing remains a separate operation.

Parameter-fitting trials must not inherit a start that silently selects a
different branch. Check the intended branch for each trial.

## Homogeneous characteristic curves

Use `trace_characteristic` on a neutral model to follow one Zeno, Boyle,
Amagat or Charles level at fixed composition. A seed or transverse bracket
selects the branch. The two coordinates are temperature in K and molar
density in mol/m³. Scales define distances and tangent directions. For
example, with the Gross methane model, this declaration starts at the
finite-density Amagat root at 300 K and moves toward 290 K.

```python
from epcsaft.equilibrium import CharacteristicCurve, Continuation, trace_characteristic

path = trace_characteristic(
    methane, CharacteristicCurve.Amagat, scales=(300, 10000),
    lower=(290, 0), upper=(300, 33000), direction=(-1, 0),
    start=(300, 25000), end=(300, 32000),
    options=Continuation(initial_step=0.025, minimum_step=1e-6, max_steps=100, max_retries_per_step=12),
)
```

Inspect `path.cause` and `path.points`. A partial path retains the accepted
prefix and evidence for its stop. The reduced mechanical slope is positive
on accepted points, even where the liquid crosses coexistence. This does
not establish global stability. Tensile pressures do not admit logarithmic
pressure reads. The Charles level identifies Joule–Thomson inversion only
for a regular thermal response. Vacuum anchors use virial coefficients.
For Gross methane, the Zeno, Boyle and Charles anchors extrapolate beyond
the 97–300 K fit range. There is no finite positive Amagat vacuum anchor.
In the methane declaration $m=1$. With $u=\epsilon/(kT)$ and
$d=1-0.12\exp(-3u)$, the second virial coefficient divided by
$\pi N_A\sigma^3$ is
$2d^3/3-2(0.9105631445)u-0.7240946941u^2$.
Its derivative with respect to $u$ is at most $0.72-1.821126289<0$,
so $B_T>0$ throughout the positive temperature domain.

## Continuation and caloric specifications

`continue_equilibrium` traces from a starting declaration toward a target,
using native prediction and correction. It records accepted states, retries,
reached path and the stopping cause. An earlier accepted state does not mean
the requested endpoint was reached. Ordinary path fractions differ from
logarithmic envelope coordinates. Inspect the continuation records.

The default `parameterization="natural"` advances the path fraction. Use
`parameterization="arclength"` to follow a regular turning point where that
fraction can reverse. Set finite temperature and pressure bounds in K and Pa.
A bound exit can precede the target. Keep EOS parameter paths in natural mode.

For a prescribed liquid use `parameterization="arclength"` without a
monitor. Either move the composition alone on its chord or keep it fixed and
change only $T$ with `initial_axis="temperature"`. Keep pressure free and
leave the rest of the declaration unchanged, including the pressure and
phase composition guesses. For a temperature change the default axis and
`lever:0` are unsupported, as are joint temperature and composition changes,
pressure targets and parameter targets. Natural continuation and monitoring
return `invalid_path` for this specification. Straddle is not applied to two
liquids.

With `parameterization="arclength"`, set `event_policy` to `EventPolicy.Stop`
to stop at a located phase change or `EventPolicy.Cross` to cross after a
qualified restart. Natural mode returns `invalid_path` for `event_policy`
or other arclength-only controls (`temperature_bounds`, `pressure_bounds`,
`initial_axis`, `maximum_step`, `resolution`, `max_refinements`, `sign`,
`straddle`, `max_branches` and `max_subsets`).

For paths that support monitoring, request a [monitor](stability-and-discovery.md#monitor-a-path)
to detect an absent fluid. Set `work_limits` for the whole trace, including
retries and event corrections. When available, read each state's reconstructed
declaration for its active phases, controls and pins. After a crossing the
original declaration may describe a different phase set. Arclength path and
locus states keep their path or locus cell. Before requesting supported
derivatives or stability tests, solve the physical problem separately.

- If `state.declaration` is available, use
  `solve_equilibrium(model, state.declaration, start=state)`.
- Saturated path and locus states have no recorded declaration. Supply a
  separate problem for a supported one-fluid branch at the traced feed, with
  temperature or pressure fixed and the other free. Use `Saturated()` to impose saturation at zero
  solid amount. `Pinned(0)` alone fixes only the amount. Call
  `solve_equilibrium(model, problem)` and check that it returns the same branch.
- A coupled `critical_endpoint` has `result.declaration` set to `None` because
  no fixed-feed physical declaration represents it.

Inspect attempts, rejected
and auxiliary corrections, tangent and turning-point evidence, event brackets,
one-sided actions, work totals and the stopping cause before using the prefix.

### Enthalpy and entropy targets

Admitted PH and PS problems keep pressure fixed and temperature free,
with declared free phase amounts. Supply one extensive target:
`enthalpy_j` in J or `entropy_j_per_k` in J/K. Nonreacting problems need thermal
records for every consuming species. Reacting problems, charged or neutral and
with or without a source reference, may leave species without records when the
reactions and the remaining records determine every neutral combination; only the ionic charge gauge may
stay free. Driven TP and fixed-pressure PH/PS actions may combine two EOS-parameter
directions and perturb a supplied reaction law when its motion respects those anchors.
A species-derived law has no independent coefficients. These limits follow the
[caloric formulation](../theory/equilibrium.md) and are collected in
[limits](../limits.md); the TP notebook does not qualify caloric specifications.

### Fixed internal energy and volume (UV)

Set `internal_energy_j` to the finite total internal energy in J and
`volume_m3` to the positive total volume in m³ for the declared component
amounts in mol. Use the model's thermochemical reference for the energy
target. Declare temperature and pressure with `Free(guess)`, using K and Pa
for their initial guesses. The solve returns temperature, pressure and phase
amounts in K, Pa and mol, respectively.

UV admits free fluid phases including charged and reacting mixtures.
Use fixed-source reaction standards for TV and UV. UV requires consistent
[ideal-gas thermochemistry](states-and-properties.md#supply-ideal-thermal-records)
for the participating species, with temperatures strictly inside the
applicable intervals. Supply phases explicitly or use checked discovery.

For a methane/ethane model with ideal-gas records for both species, supply
`U_total` and `V_total` for the one-mole inventory below. This declaration
solves for liquid and vapor amounts.

```python
from epcsaft.equilibrium import Amounts, Free, Phase, Problem, solve_equilibrium

problem = Problem(
    feed=Amounts({"methane": 0.5, "ethane": 0.5}),
    phases=[Phase("L", kind="liquid"), Phase("V", kind="vapor")],
    T=Free(185.0),
    P=Free(1_050_000.0),
    internal_energy_j=U_total,
    volume_m3=V_total,
)
result = solve_equilibrium(model, problem)
```

## Pure stoichiometric solids

A `Solid` declares its formula, source equilibrium constant and reference,
positive molar volume in m³/mol, and amount condition. The native solve
handles absent/present complementarity together with fluid balances.
For PH and PS supply crystal calorics and a temperature-dependent law.
See [halite complementarity](../examples/index.md#halite-complementarity)
for the one-salt numerical example. See
[solid equations](../theory/algorithms.md#pure-stoichiometric-solids) and the
[reaction guide](reacting-equilibrium.md) before changing reference bases.

Neutral critical-equation candidates can be declared through
`CriticalDeclaration`; a candidate is not a certificate of global phase stability.

## Short declarations

`eq.tp_flash(model, T=250, P=3_750_000, feed=feed)` declares liquid L and vapor V
at T in K and P in Pa and returns the existing native result. It performs no
phase discovery and supplies no global stability certificate. Use `Problem`
for reactions, solids, special supports and nondefault phase guesses.

`eq.critical_point(pure, T_guess=375, P_guess=1e6, rho_guess=5000)` uses
explicit K, Pa and mol/m³ guesses. For a neutral nonreacting mixture supply
`feed` as positive mole fractions summing to one, in model order or by
component name, or as a `Feed` such as `Amounts`, which normalizes component
amounts. Optionally supply `mode_guess` for the critical direction.
Inspect the returned critical eigenvalues, zero band and residuals. A
critical-equation candidate cannot certify global stability. See the runnable
[critical and continuation recipe](../examples/critical-and-continuation.ipynb).

## Discrete cloud and shadow curves

For a synthetic binary with component IDs `s0` and `s1` and molar masses
0.02 and 0.32 kg/mol, start at 24% polymer by mass. Supply the feed first
and then the incipient phase. Seed compositions are mole fractions and
densities are in mol/m³.

```python
from epcsaft import equilibrium as eq

x = (0.24 / 0.32) / (0.76 / 0.02 + 0.24 / 0.32)
state = eq.DiagramSeed(423., 5e7, [
    eq.PhaseSeed("liquid", [1 - x, x], 12000.),
    eq.PhaseSeed("liquid", [0.93, 0.07], 10000.),
])
curve = eq.cloud_shadow_curve(
    model, T=423., solvent={"s0": 1.}, polymer={"s1": 1.},
    seeds=[eq.CloudSeed(0.24, state)], options=eq.CloudOptions(xi=(0.185, 0.56)),
)
```

Fix either `T` in K or `P` in Pa. Each mass distribution sums to one.
Omitted species have zero weight. Every species must belong to exactly
one distribution. Each arm pairs `states` with `points`, whose feed and
shadow report polymer mass fraction, conditional polymer mass fractions,
number and weight averages in kg/mol and dimensionless dispersity.

Set `monitor`, `max_branches` and `work_limits` on `CloudOptions`.
The builder traces both directions from each seed and selects the initial
axis. Leave `arc.straddle` false. Use `arc` for step sizes, refinement,
temperature and pressure bounds, and the critical gap scale
`envelope_straddle`. Targets and event policies are unsupported.

An arm's `thresholds` locate extrema with distinct phases. A binary
critical extremum belongs in `curve.critical`. Check `far` and `to` for
an unresolved passage. Inspect `arm.lean` for a shadow species requiring
a log mole fraction below the numerical floor. Check `failures`,
`exhausted` and `work` before using a partial curve. Without
`CloudOptions.monitor`, metastable continuation is possible. Polymer
verification covers synthetic discrete mixtures only.

## Pressure–enthalpy and temperature–entropy diagrams

For a pure methane model with ideal thermal data, trace from 150 K and
read both projections from the same points.

```python
from epcsaft import equilibrium as eq

diagram = eq.property_diagram(
    methane, T=150., isolines=[eq.Quality(0.4), eq.Saturation(T=160.)]
)
quality = diagram.lines[0]
if quality.status == eq.LineStatus.Complete:
    ph = [(p.bulk(eq.PropertyQuantity.Enthalpy), p.pressure) for p in quality.points]
    ts = [(p.bulk(eq.PropertyQuantity.Entropy), p.temperature) for p in quality.points]
```

Fix one of T (K) or P (Pa) and give the other as an optional guess.
For a mixture supply a positive feed. On the dome use
`p.phases[p.feed_phase]` to follow the feed from bubble to dew and
`p.phase(eq.PhaseKind.Vapor)` to inspect the vapor. The critical point
is separate. Use `eq.property_point(result)` only for fluid results without
declared solids. It reads the stored phase state directly, so check
`result.success` before using bulk properties.

`Homogeneous` accepts temperature nodes and either pressure or molar
density (one value or one per node) with a density branch. `Lever`
takes a pure molar target in m³/mol, J/mol or J/(mol K). `Quality`
takes a vapor mole fraction strictly between zero and one. For a mixture
set the initial axis, direction and bounds on `PropertyDiagramOptions.arc`
and give a target such as `("pressure", 1e6)` for the quality line.
Without a target, a mixture `Quality` line ends with status `Partial`.
Property diagrams reject `arc.monitor` and `arc.event_policy`. Only mixtures
accept `arc.temperature_bounds` and `arc.pressure_bounds`.

Bulk calorics default to the declared reference. Use `mass=True` for
per-kg properties and `vapor_mass_fraction()` for mass quality.

Check each curve's status. Match a missing point to `point_failures` at
the same index. A partial trace keeps its accepted prefix and path
diagnostics. The dome and lines share the work limits, so an exhausted
budget can leave later lines unstarted.

`PropertyCurve.domain_violations` uses zero-based rows in the curve's path
for traces or its points for batches. Traces count accepted states, critical
points, auxiliary states and rejected states in that order. Failed batch
nodes keep their positions.
Pure `Lever` and `Quality` lines reuse the dome and report `None` to avoid
counting its nodes twice. `diagram.domain_violations` numbers rows across the
dome followed by non-derived lines in request order.

## Phase diagrams and critical loci

These functions live in `epcsaft.equilibrium`. Supply neutral, nonreacting
fluid models. For each phase, give `PhaseSeed` the phase kind, positive mole
fractions in component order and molar density (mol/m³). Combine these
phases with temperature (K) and pressure (Pa) in a `DiagramSeed`. For a
critical line or endpoint, wrap that state and an optional mode in
`CriticalSeed`. Use `AdjacentTemperature` for each neighboring three-phase
temperature and its uncertainty (K).

Use `LineOptions` for individual traces and `DiagramOptions` for diagram
seeds, line settings and search budgets. To detect three-phase onsets along
traced branches, set
`options=DiagramOptions(line=LineOptions(monitor=MonitorOptions()))`.
Monitoring is also necessary for global classification, though not sufficient:
a pure-to-pure critical connection without a lower endpoint remains censored at
the low-temperature limit, so types I–III stay undetermined rather than unique.
By default, only discovery or supplied seeds can identify three-phase
states, and the global type remains undetermined.

| Call | Section or result |
| --- | --- |
| `binary_phase_diagram(model, *, T=None, P=None, options=None)` | Supply exactly one intensive. Fixed T gives Pxy and fixed P gives Txy. |
| `ternary_phase_diagram(model, *, T, P, options=None)` | Fixed T and P give binodals, tie lines and any located three-phase triangles or plait candidates. |
| `critical_line(model, seed, *, options=None)` | Follow a binary critical candidate as composition varies. |
| `three_phase_line(model, seed, *, T=None, P=None, options=None)` | Leave both intensives free for a binary or fix one for a ternary. |
| `azeotrope_line(model, seed, *, options=None)` | Trace a homogeneous binary liquid–vapor azeotrope. |
| `critical_endpoint(model, seed, pair, *, adjacent=(), floor=None, limits=None)` | Solve a binary critical phase and distinct spectator together. Supply the merging pair and adjacent three-phase temperature evidence to resolve upper or lower character. |
| `global_phase_diagram(model, *, temperatures=(), options=None)` | Combine binary sections and critical and three-phase connections. Inspect compatible types, censored edges and unresolved events. |

In `GlobalDiagramResult`, `PhaseDiagramResult` and `SegmentResult`, row
indices in `domain_violations` follow the retained states of that result.
Each nested `PhaseDiagramResult` or `SegmentResult` starts its own count at zero.

At a heteroazeotrope the vapor matches the amount-weighted composition
of the two liquids. A coalescing pair alone cannot establish a critical
endpoint. Read the [claim limits](../limits.md#phase-diagrams-and-critical-candidates)
before assigning a type.
