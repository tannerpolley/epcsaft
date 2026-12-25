# Stability and phase discovery

A converged declared split satisfies the equations for the phases you allowed.
It does not establish that another phase cannot lower the Gibbs energy.
Request a stability test or phase discovery explicitly. The
[water/isobutanol notebook](../examples/water-isobutanol-discovery.ipynb)
compares a declared split with discovery and inspects finite trials. See the
[stability algorithm](../theory/algorithms.md#alg-stability) and
[equilibrium formulation](../theory/equilibrium.md) for trial definitions.

## Test a declared result

`stability_test` evaluates a solved snapshot at its solved temperature and
pressure with the actual standards frozen. Trial supports, starting points
and work limits determine which possibilities are examined. The driver
performs no implicit trial searches during ordinary declared solves,
unmonitored continuation, parameter fitting or ASL evaluation.

Tangent-plane distance measures reduced molar energy above the candidate's
conserved supporting plane. Inspect trial feasibility, density availability,
charge balance and energy descent together. An optimizer message alone does
not establish a feasible lower-energy phase. The native records distinguish
unresolved trials and numerical uncertainty from an admitted descending split.
The [equilibrium reference](../api/equilibrium.rst) and
[native stability records](../api/native/equilibrium.rst) expose these calls
and evidence fields.

## Check an unknown phase set

Use `eq.flash(model, feed=feed, T=eq.Free(310.), P=1e5, enthalpy_j=H)`
to specify total enthalpy H in J at fixed pressure. For a bubble point use
`eq.flash(model, feed=feed, T=300., P=eq.Free(), phase_fraction=0.)`.
Quality is vapor mole share. See the [pair table](state-point.md) for
the corresponding StatePoint inputs and domain restrictions.

The default Full route rechecks the original equations and searches for
descent at the solved T and P. Fast selection applies to nonreacting TP
fluids and ends in a Full check even on a single phase. Inspect `success`
before using the result. On failure the outer result has no declaration
or usable state. Its `discovery` record keeps the diagnostic candidate,
attempts, ordered declaration roles, failures, work and attempted outer
points in K and Pa. `face_changes` indexes successful declarations whose
phase supports, amount pins or active solids differ from the previous
successful declaration. `final_round` indexes the endpoint report when
available. Inspect its witnesses, undecided indices and projection failure.
Each solid test gives the ordinal, status, amount, saturation index, ties
and classification margin in mol for present amounts or natural-log
affinity units for absent solids. Pinned supersaturation is listed in
`prevented_precipitation`. Evidence covers only the recorded supports
and starts. Flash and discovery do not invoke the opt-in
`stability_test_global` or `stability_test_certified` checks automatically;
call them explicitly on a solved state or exact neutral parent (see the
[equilibrium formulation](../theory/equilibrium.md)).

## Inspect a raw discovery schedule

A `Problem` with `phases=Discover()` asks the native search to consider topology
changes on the closed specification. Supply a feed and optional search budgets.
A completed raw schedule can still have undecided trials. Optional trial
declarations restrict the starts and supports examined. The search uses the
shared equilibrium driver for admitted subproblems and retains its work and
stopping causes.

`Discover(mode="fast")` runs a smaller search: it stops at the first resolved
split and solves one two-phase declaration, without a final stability search.
Its record lists the start families and topologies it left unsearched. Use the
default full mode when a fast result must be checked for a further split.

See [water/isobutanol discovery](../examples/index.md#waterisobutanol-discovery)
for the bounded numerical comparison.

Once a topology is found, it may seed later declared calculations within a
qualified domain. Reuse preserves the phase supports and reference choices;
a previous discovery does not remove the need to check a new state's
residuals, branch identity and requested stability evidence.

## Charged trial admission

Charged trials must be electroneutral and satisfy the permittivity model's
domain. Density-dependent forms with the vacuum limit and density-independent
condensed-phase forms have different trial admission rules. Under the latter,
a charged trial counts only at a stable root on the liquid side of its own
composition's mechanical loop. An off-root, vapor-side or loop-less trial can
remain unavailable with an explicit cause.

See [electrostatic domains](../theory/eos.md) and the
[stability algorithm](../theory/algorithms.md#alg-stability). The neutral
notebook does not qualify every charged or reacting search. A refused trial
is not evidence of the physical absence of that phase.

## What a finite search establishes

A resolved feasible Gibbs descent is evidence against the candidate's
stability, within the reported numerical uncertainty. Finding no such descent
in a finite set of local trials is weaker: retain the number of trials,
unresolved attempts, tested supports and exhausted budgets.

Local stability searches are not global proofs. Positive mechanical slopes
and local curvature also do not exclude a distant lower-energy split. A
critical-equation candidate satisfies necessary equations; it is not by itself
a stability certificate. Use the wording supported by the actual search and
read the [limits](../limits.md) before promoting a phase prediction.

## Measure coverage on a declared composition grid

Call `stability_grid(compiled, parent, phases, denominator)` for an accepted
fixed-temperature, fixed-pressure parent. Each `PhaseSpec` declares a support
and a liquid or vapor density side. The Engine enumerates mixtures of the pure
neutral species and neutral opposite-sign ion pairs with integer vertex weights
summing to the denominator. Exact boundary nodes use their positive species
support. The default ceiling of 2,048 raw attempts applies across the request
before deduplication. Set `ceiling` explicitly to allow a larger schedule.

For each support and side, `h` is the largest species mole-fraction L1 distance
from any planned grid node to its nearest admitted raw node. It is zero when
every node is admitted and unavailable when the side has no admitted nodes.
Wrong-side or unresolved pressure roots, refused evaluations, and unvisited
nodes can increase the distance. Shared faces belong to each relevant support.
The rounding bound `min(2, k / denominator)`, for `k` vertices, covers rounding
from the represented continuous composition domain to the planned grid. Add
that bound, `h`, and the separate mapping allowance to bound distance to an
evaluated composition. A sum of at least 2 gives no improvement over the
simplex diameter. The record identifies omitted species and retains the causes
of individual gaps. Each raw trial retains its density and EOS work, including
refused evaluations. The raw reduced molar TPD estimate treats the parent
plane as fixed. Donor-slope and finite-withdrawal errors are separate quantities.

Coverage measures composition distance only. It supplies neither a bound on
unsampled tangent-plane distances nor a count of all density branches, so a
finite search without a resolved Gibbs decrease cannot certify stability.
Optional local refinement and finite withdrawals can supply witnesses without
changing raw grid coverage. Ordinary stability tests, phase discovery, fits
and flashes leave this diagnostic unused.

## Monitor a path

Unmonitored continuation runs zero stability trials. It can follow an
existing phase to disappearance. To detect fluid appearance, pass an
explicit `monitor` to arclength continuation. Choose trial phases, a Full
search cadence and search and trial budgets. Between scans the driver
follows each distinct stationary minimum by composition and density.
Two liquid minima can share the same support.

A tracked positive minimum that returns successfully to its parent without
descent triggers a Full rescan. A newly negative minimum can move the
bracket back into earlier sections. Check the retained scans, lineage,
withdrawn states and corrected boundary before interpreting the event.
An ambiguous match, unresolved trial or exhausted search leaves the change
undecided. A finite scan can miss disconnected branches.
