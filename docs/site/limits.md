# Limits

The Engine evaluates the declared model and reports mathematical admission,
values and numerical causes. Accuracy for an application also depends on the
parameter sources, reference choices and physical domain. A converged solve
alone does not validate that model. The
[EOS domain rules](theory/eos.md),
[equilibrium formulation](theory/equilibrium.md) and
[termination algorithm](theory/algorithms.md#alg-termination) define these
boundaries; the [guide](guide/index.md) connects them to runnable cases.

## Source domain and physical validation

Mathematical input admission is distinct from a source's fit range. The Engine
checks required physical inputs, units and the requested mathematical domain;
the caller must establish source applicability and state extrapolation.
Combining published pure-component records does not create a published fitted
mixture parameter set. Unknown uncertainty remains unknown.

The [water notebook](examples/parameters-and-water-state.ipynb) verifies native
pressure closure without a measured-density comparison. The
[ammonia notebook](examples/ammonia-synthesis-equilibrium.ipynb) distinguishes
its low-pressure ideal-limit verification from its extrapolated dense-gas
prediction. The [propane notebook](examples/propane-parameter-estimation.ipynb)
calibrates parameters against observations; calibration is not validation.

## Pure references for mixing

`Mixture.mixing_properties` takes a mixture phase, component-order
`pure_phases` and a sequence of `MixingQuantity` selections at common T and P.
A liquid reference needs positive liquid identity. The finite density search
compares the Gibbs energies of the available pure siblings and preserves the
chosen side at saturation. The mixture may be metastable. Inspect `mixture`
and `pure` for the states, requested branches and refusal causes. Occupied
ions lack a neutral pure standard. No ideal thermal records are required.
Energies use J/mol, volumes m³/mol and entropy and heat capacity J/(mol K).

## Low-pressure saturation closure

At low pressures, the spacing between representable liquid densities can
limit pressure closure. Fixed-pressure states expose the achieved EOS pressure,
signed residual, both-criteria decision and any adjacent-density witness in
`density_pressure_closure`. Batch rows with a proved density floor retain
their finite state and report `PressurePrecisionLimited`.

Pure saturation reports `phase_pressure_closures` alongside `phase_pressures`.
An equilibrium result can satisfy the equilibrium rows and still miss pressure
closure at its exported density. Inspect each phase's closure before using the
endpoint in an accuracy comparison.

## High-packing-fraction loops

When a fixed-composition PC-SAFT isotherm has a resolved secondary mechanical
loop, a pressure-density solve screens the increasing branch beyond that loop.
Raw crossings remain available in `density_diagnostics` and in direct-density
evaluations. Use `Pure.density_pathology_report` to inspect a pure parameter
set across temperatures for additional loops and critical-point candidates.
A finite diagnostic grid can miss narrower loops. For mixtures, the observed
mechanical signs do not establish compositional stability.

## Equilibrium specifications and calorics

Declared solves restrict the phases and supports considered. They perform no
implicit phase-discovery search. Pure stoichiometric solids use declared
formulae and references; this is not a general solid-solution model. The
[halite notebook](examples/halite-solubility.ipynb) supports its one-salt,
one-temperature comparison with separate complementarity and balance checks.

PH/PS specifications require fixed pressure, free temperature,
free fluid phase amounts, one extensive enthalpy or entropy target and
complete consuming thermal records, or, for reacting declarations, records
that with the reactions determine every neutral caloric combination. On a smooth
branch the reference supplies up to four derivatives in total, including at most
two EOS-parameter directions. Third actions of H, S and U can use this full
depth. A frozen phase heat capacity requiring a fifth Gibbs derivative is
unavailable. Equilibrium apparent Cp admits first actions only on driven TP
or fixed-pressure PH. An independent source-law motion must respect the
supplied anchors. A reacting thermal calculation additionally
requires consistent reaction and caloric standards; supplying contradictory
standards is an error. The
[caloric algorithm](theory/algorithms.md#alg-calorics) and
[declared-equilibrium guide](guide/declared-equilibrium.md) explain admission.
The ammonia notebook is isothermal and does not qualify reacting calorics.

[TV and UV](guide/declared-equilibrium.md#fixed-internal-energy-and-volume-uv)
admit ionic and reacting fluids with fixed-source reaction standards.
Pure solids are limited to TP, PH and PS in closed discovery.

Without ideal thermal records, residual properties can remain available while
Ideal and Total calorics are unavailable. An available endpoint value does not
promise an action across a discontinuous source interval. Preserve the cause
rather than substituting residual or zero values. The
[methane caloric notebook](examples/methane-caloric-properties.ipynb) shows
thermal records and their independent numerical checks.

Total Helmholtz and Gibbs energies require the same thermal records as
internal energy, enthalpy and entropy. Residual Gibbs uses the ideal gas at
the same temperature, pressure and composition and remains available at
positive compressibility without thermal records. A homogeneous mass-basis
read requires a positive molar mass for every occupied species. On a
multiphase StatePoint, select a fluid phase for a mass-specific read.

Explicit formation and nonformation reads require the applicable declarations
and offsets for occupied species. Referenced reacting phase reads also require
compatible anchors that determine the requested neutral caloric combination.
Ordinary calorics still use the supplied integration constants.

`delta_h_vap` requires a qualified liquid–vapor pair on the same coexistence
result. For a mixture, it reports a phase enthalpy difference with both phase
compositions. Thermal records are required when the phase compositions differ.

## Derivatives and support boundaries

Ordinary derivative actions describe a smooth fixed branch and declared coordinate
chart. A singular Jacobian, critical/coalesced phases, a singular pressure
root or association problem can make an action unavailable. A central state
may remain useful even when an action does not exist or cannot be resolved.

Zero-fraction insertion and changing support have additional restrictions.
Charged insertion on an ion-free support is not an ordinary smooth action;
entropy insertion and optional polar terms have their own limits. Admitting
an incipient central equilibrium does not qualify every insertion derivative.
Read [ALG-ACTIONS](theory/algorithms.md#alg-actions) and the per-action cause.
The [solved-state notebook](examples/water-isobutanol-solved-state-actions.ipynb)
verifies its stated smooth binary branch, not a derivative through a phase
change. Actions retain observable units; normalize by the physical increments
before reporting partial-derivative units.

[One-sided actions](guide/solved-state-derivatives.md#one-sided-actions-at-a-phase-boundary)
require an existing simple boundary. A fluid needs a distinct incipient
phase pinned at zero and one free intensive. A pure solid needs fixed T
and P, zero amount and saturation, and locator information. The calculation
does not search for switches or trace a path. Inspect `event.status`,
`event.cause` and each side's indicator. Grazing, simultaneous switches,
coalescence and rank loss can prevent a transverse crossing. The pinned
state remains in `event.boundary`. Use only available side actions and
check the optional location result independently.

## Pure solid boundaries

Each calculation uses one neutral component with a residual EOS and molar
mass, one declared pure solid and a pure liquid reference. The solid volume
is constant. `Solid.from_fusion` assumes constant liquid minus solid heat
capacity at the melting pressure. Stay within the declared temperature and
pressure intervals. This model supplies no solid EOS, solid solutions,
high-pressure accuracy guarantee or stability test against undeclared
polymorphs. A solve locates one triple point. The loci exclude parameter
actions and independent solid caloric records. Fusion data alone cannot
supply a solid for PH or PS equilibrium.

The finite density search can refuse the liquid reference at 101325 Pa
even when a colder liquid root exists, as in the synthetic case at reduced
temperature $T/(\epsilon/k_B)\approx0.42$. A failed competing-fluid closure
leaves stability undecided. A retry cap below the default of 10 can exhaust
`max_retries_per_step` before the solver can bracket reference loss.
Inspect `end` and the retained states. A work limit can leave fewer point
diagnostics than states.

## Finite stability searches

Local stability searches are not global proofs. Finite tangent-plane trials,
positive mechanical slopes and local curvature cannot exclude every distant
lower-energy phase. Record unresolved trials, tested supports, work budgets
and estimated uncertainty. Charged trial admission depends on the selected
permittivity model's physical domain; an unavailable trial does not prove
that a phase is physically absent.

The [discovery notebook](examples/water-isobutanol-discovery.ipynb) demonstrates
a neutral finite-search comparison. Its scope and the
[stability algorithm](theory/algorithms.md#alg-stability) do not establish a
global certificate, universal phase enumeration or arbitrary reacting search
accuracy.

## Estimation and process qualification

Least-squares covariance is local and conditional on the supplied error model,
rank and bounds. The group sandwich also requires a defensible group declaration
and negligible residual curvature for a sampling interpretation. Refits report
empirical ranges with missing counts and bound mass. Confidence coverage and
future measurement scatter require separate justification. A local minimax result has separate feasibility and
stationarity diagnostics and no covariance or global-optimality claim.
Measurement reconciliation uses the explicitly declared measurement groups
and uncertainty model. See [fitting](theory/algorithms.md#alg-fit) and
[parameter estimation](guide/parameter-estimation.md).

The [methane ASL notebook](examples/methane-asl-properties.ipynb) checks neutral
pressure-property transport. The
[IDAES settler notebook](examples/idaes-two-liquid-settler.ipynb) checks its
fixed-T/P ionic two-liquid feed mapping and outer process equations. Neither
establishes arbitrary ionic/reacting thermal process derivatives or physical
process validation. Application acceptance requires its own source-backed
inputs and independent evidence for the intended operating domain.

## Discrete cloud and shadow curves

`cloud_shadow_curve` requires neutral nonreacting discrete mixtures with
positive molar masses and caller-supplied two-phase seeds. Unmonitored
arms may continue into metastable regions. Monitoring requires liquid and
vapor trials and cannot guarantee discovery of every branch. A lean bound
records a required log mole fraction below the smallest positive normal
double's log (about −708.4). The retained prefix does not extend the
solution beyond that floor.

Synthetic polymer checks establish neither real-polymer validation nor
high-segment-count qualification. Published benchmarks and molecular
weight distribution quadrature remain outside this interface (D5b, #468).

## Fixed-feed property diagrams

The dome follows one connected liquid–vapor branch of a neutral,
nonreacting fluid with positive feed fractions. Full discovery checks
the start. Later points carry no global stability guarantee against
other liquids. Homogeneous rows describe the requested density branch.
Pure lever lines end at admitted nodes without interpolating crossings.
For mixture saturation or bulk-property constraints use
`continue_equilibrium` or `trace_segments` and read each result with
`property_point`. This readback accepts only fluid results without declared solids.

Missing ideal thermal records prevent a diagram from starting. Outside a
record's temperature interval, phase compositions, volume, temperature
and pressure remain available. Enthalpy and entropy refuse extrapolation
and affected lever nodes are omitted with a partial status. Missing molar
masses prevent mass conversions only.

## Phase diagrams and critical candidates

Finite stability and discovery searches establish evidence only for their
declared domains, starts and work budgets. They cannot certify global
stability, rule out disconnected branches or establish an experimental
phase type. Critical equations give candidates. A critical endpoint also
requires coexistence with a distinct spectator. Its upper or lower character
can remain unresolved.

The binary global diagram compares observed connectivity with Scott–van
Konynenburg types I–VI. A high-pressure bound exit alone proves no type.
Unmonitored critical lines, low-temperature or high-pressure censoring,
budget exhaustion or unlocated events leave the classification `undetermined`.
Retain the partial graph and compatible types. No package match is claimed here.

The builders exclude pressure–enthalpy and temperature–entropy diagrams,
melting, sublimation and triple-point loci, discrete cloud and shadow sections,
and cage-hydrate continuation.
