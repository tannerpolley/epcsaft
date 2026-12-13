# Solved-state derivatives

Differentiate a named observable on a solved, regular branch. The
[water/isobutanol action notebook](../examples/water-isobutanol-solved-state-actions.ipynb)
shows exact first and mixed actions and an independent finite-difference
verification. The [action algorithm](../theory/algorithms.md#alg-actions)
defines the implicit chains and availability conditions.

## Take one derivative

Pass the fluid model that solved the equilibrium and the returned state.
For propane saturation, the action below is the saturation-pressure
derivative in Pa/K.

```python
action = eq.derivative(propane, saturation, "Pressure", "temperature_k")
```

Use native observable names, with phase and component selectors for
quantities such as `("PhaseMoleFraction", "V", "methane")`. A direction
such as `("feed_amounts_mol", "methane")` changes one feed component by
one mol. Use `compiled=` to reuse a compiled problem. By default the call
compiles the declaration recorded with the result, including when phase
discovery chose the final phase set. Read `action.status` before using
`action.action`. Use the batch calls below for gradients and higher orders.

## Prepare one central problem

`compile_problem(model, problem)` prepares the native equations and keeps the
model alive. Pass the handle as `prepared=compiled` to `solve_equilibrium` to
avoid compiling the same declaration twice. Pass the same handle and the
returned central solution to `solved_state_actions`. Keep the feed, support,
source reference and parameter set consistent across both calls.

`CompiledSystem.solve()` calls the native driver directly, bypassing
`solve_equilibrium`'s specialized starts and recovery.

A central candidate must satisfy the defining equations closely enough for
the requested action. Even an available central value can have unavailable
derivatives because the local defining Jacobian is singular or the requested
observable lacks its required energy order. See the
[equilibrium calls](../api/equilibrium.rst) and
[native action records](../api/native/equilibrium.rst).

## Declare physical directions

`SolvedStateActionDirection` supplies temperature increments in K, pressure
increments in Pa, feed-amount increments in mol and active-parameter increments
in their native units. Caloric control increments use J or J/K where admitted.
Parameter vectors follow the model's active-coordinate order; feed vectors
follow component order. A direction is not an arbitrary normalized optimizer
coordinate.

Choose `SolvedStateObservable` entries for quantities such as phase amount,
phase composition, log activity, phase property or system enthalpy. Distinguish
phase fraction from molar amount, and fixed-composition Cp from equilibrium
isobaric heat capacity. The latter includes admitted reaction and phase
responses and has additional thermal/reference requirements.

Always supply the fluid phase for `PhaseCompressibilityFactor`,
`PhaseIsothermalCompressibility`, `PhaseIsobaricExpansivity`, `PhaseSpeedOfSound`,
`PhaseJouleThomsonCoefficient` and `PhaseFraction`. For
`PhaseLogFugacityCoefficient` also supply a supported component. For example,
`("PhaseLogFugacityCoefficient", "V", "methane")` selects one coefficient.
These seven observables reject a `property` selector, including an explicit
`IdealEnthalpy`. Their Python `property` attribute is `None`. For
`PhaseProperty`, omitting the selector chooses `IdealEnthalpy` in J/mol.
The response at each point is a property of that homogeneous phase. Its
solved derivative follows the moving composition, density and temperature.
`("PhaseFraction", "V")` measures vapor moles divided by total fluid moles.
This share can move at fixed feed-relative vapor pin when reaction changes
the total fluid inventory.

## Actions retain the observable unit

Each path variable is dimensionless. For a temperature increment ΔT,
an enthalpy first action is ΔT times the partial derivative with respect to T,
so the action is J/mol. Divide by ΔT in K to compare with Cp in J/(mol K).
The [methane caloric notebook](../examples/methane-caloric-properties.ipynb)
performs this normalization explicitly.

For dimensionless ln activity, both first and mixed actions are dimensionless.
With a temperature increment and an association-energy-over-k increment,
both increments are in K. Divide by their product to label the mixed partial
in K⁻². A unit numerical increment still carries its physical unit.

The native general action request forms the mixed contraction across its
declared directions. `solved_state_first_actions` instead returns separate
first-order batches for the supplied directions. Separate first-order results
do not constitute a mixed derivative. Available orders depend on the
observable and smooth branch; no order is implied merely by central success.

## Inspect availability and conditioning

Read each result's `value`, `action`, `unit`, `order` and named cause. Keep the
batch diagnostics: equation dimension, rank, condition estimate, central
residual/floor and linear-solve residual. A missing action must not be replaced
with zero. One unavailable derivative need not invalidate a central value or
another available action.

Support changes, ionic insertion, coalesced phases, a singular pressure root,
association singularity, missing thermal records and source-interval boundaries
can prevent the requested action. Do not differentiate through a changed
phase count by reusing the previous branch's derivative. The
[limits](../limits.md) state these restrictions.

## One-sided actions at a phase boundary

At a bubble point, `derivative` can give the pressure change **along** the
saturation curve. To ask how the phases respond **across** that curve, give
`boundary_actions` a solved zero-amount boundary and an oriented path.
For example, take a binary CO₂–N₂ model in that order with no active
parameters. At 240 K, heat the liquid at fixed pressure until vapor appears.

```python
from epcsaft import equilibrium as eq

problem = eq.bubble_point(
    T=240., liquid=eq.Phase("L", kind="liquid"),
    feed=eq.MoleFractions({"carbon-dioxide": .95, "nitrogen": .05}),
)
problem.P = eq.Free(5.15e6)
center = eq.solve_equilibrium(model, problem)
warm = eq.BoundaryPath(eq.SolvedStateActionDirection(1., 0., [0., 0.], []))
raise_p = eq.BoundaryPath(eq.SolvedStateActionDirection(0., 1., [0., 0.], []))
event = eq.BoundaryEvent(eq.BoundaryKind.PhaseAppears, "V", center, warm)
answer = eq.boundary_actions(
    model, event, [("PhaseAmount", "V"), ("PhaseLogFugacityCoefficient", "V", "nitrogen")],
    location=eq.BoundaryLocation("pressure_pa", lambda_=raise_p, theta=warm),
)
for branch in (answer.event.before, answer.event.after):
    print(branch.indicator.quantity, branch.indicator.slope, branch.indicator.error)
    if branch.actions is not None:
        for row in branch.actions.results:
            print(row.status, row.value, row.action, row.unit)
```

The Engine projects both adjacent declarations from the pinned solution.
Use `before=` or `after=` with a `BoundaryBranch` to supply an adjacent
declaration for matching. Select observables by the **boundary** phase names
or indices on both sides. For this path, vapor amount stays zero before
onset. The absent vapor has no composition or log fugacity coefficient.
Use `side=eq.BoundarySide.After` on the event to request only the emerging
branch's actions. Both sides still report crossing evidence.

A transverse crossing has indicator slope below minus its absolute error
before the event and above its error after it. On the present side the
indicator is amount per feed mole. The absent side uses the stationary
tangent-plane distance divided by RT for a fluid, or negative saturation
index in decades for a solid. Slopes and first actions are per oriented
unit arclength. Each branch's `path_rate` gives external path units per
unit arclength. The optional `answer.location.action` instead measures
the change in the named coordinate per perturbation unit, here Pa/K.
Check `location.cause` separately. A tangent locating direction can leave
both side actions available while withholding the location derivative.

For a driver-located event, set `status=eq.BoundaryStatus.Located` on the
event. For a pure solid at fixed T and P, use `SolidOnset` or
`SolidExhausted` with its declared name, zero pinned amount and zero
saturation index to the row tolerance. Supply the locator's absolute
uncertainties as `locator_radii=eq.BoundaryControls(dT, dP, dn)` in K,
Pa and feed mol. If those radii are unavailable, give the signed locating
direction instead. For example, `locator=eq.BoundaryControls(0., 0., [0., 1., 1.])`
moves equal amounts of sodium and chloride at fixed water inventory in
water–Na⁺–Cl⁻ order. The native calculation estimates the center errors
from the saturation equation. Direction uncertainty belongs on
`BoundaryPath`, separately from center uncertainty.

## Verify without replacing the native calculation

The action notebook re-solves at two temperature step sizes solely to check
the exact native first action. Those finite differences are numerical
verification, not the derivative supplied to fitting or process calculations.
Agreement at that smooth branch does not establish accuracy across a phase
transition, source extrapolation or experimental validation.


Property actions include third-order directional actions where the requested
observable and its inputs support them. Inspect the returned availability status.

## Differentiate a vector of observables

`epcsaft.ad` supplies exact actions without importing an AD framework. From
the repository root, construct a methane–ethane model with the declared binary
packet and select the liquid root.

```python
from epcsaft import Mixture, Parameters, PropertyObservable as O, ad, equilibrium as eq

model = Mixture(Parameters.from_packets(
    "data/packets", [("gross-2001-methane-ethane/3", ["methane", "ethane"])]
))
f = ad.pressure(model, 180.0, 3e6, phase="liquid", x=(0.3, 0.7),
                observables=[O.ResidualEnthalpy, O.LogFugacityCoefficient])
q = f.point                         # (T in K, P in Pa, methane mole fraction)
v = (1.0, 1000.0, 0.01)
w = (0.25, -1.0, 2.0)
y = f.value(q)                      # h_res in J/mol, ln(phi_methane), ln(phi_ethane)
J = f.jacobian(q)                   # output rows, input columns
dy = f.jvp(q, v)                    # J v
gradient = f.vjp(q, w)              # J transpose times w
t, p, x = (1, 0, 0), (0, 1000, 0), (0, 0, 0.01)
third = f.mixed(q, t, p, x)
columns = f.jacobian(q, t, p)       # column j is D³f(q)[t, p, e_j]
```

Use `ad.density(model, T, rho, x=..., observables=...)` for direct molar
density in mol/m³. For equilibrium, bind an admitted result from the same
model. This example returns the density of the declared liquid phase.

```python
problem = eq.Problem(T=180, P=3e6, phases=[eq.Phase("L", kind="liquid")],
                     feed=eq.MoleFractions({"methane": 0.3, "ethane": 0.7}))
state = eq.solve_equilibrium(model, problem)
g = ad.solved(model, state, observables=[
    eq.SolvedStateObservable(eq.SolvedStateObservableKind.PhaseMolarDensity, phase=0)
])
density_change = g.jvp(g.point, v)
```

### Coordinates and units

The immutable map records its reference `point`, ordered `inputs` and `outputs`
as (name, unit) pairs, and `branches` as (requested, returned) pairs in phase
order. An independent point is a flat sequence of physical numbers. Each
method returns a tuple, with a tuple of rows for a matrix. Read the axes before
forming directions or weights. A Jacobian entry has the output unit divided by
the input unit. Physical directional contractions retain the output unit.
Choose cotangents in compatible units for the scalar being differentiated.

The affine chart preserves the supplied central composition. Free fractions
follow model order. The last neutral component balances the sum, or the last
component does so if all are charged. The last component with a different
charge balances charge. For water, Li⁺ and Cl⁻ in that order, changing the
Li⁺ coordinate by δ changes the three fractions by (−2δ, δ, δ). The same
linear map lifts every direction. The Engine admits the resulting state.

Solved inputs start with fixed T and fixed P, omitting either when solved.
A `MoleFractions` feed uses the same fraction chart on one mol. An `Amounts`
feed uses independent molar amounts, eliminating only the last charged
component for neutrality. Model parameters, source data and other targets
stay fixed. A changed point uses the recorded declaration and a native solve
started from the original result. Discovery and other feed bases are excluded.

### Orders and refusals

| Observable | Admitted local orders and conditions |
|---|---|
| Ideal, residual and total h, u, s, Cp, Cv and molar-volume partials | Values and orders 1–3 on the regular density or pressure chart. Ideal and total calorics require valid thermal records. |
| Component ln φ | Values and orders 1–3 in model order. The density chart uses EOS pressure and the pressure chart uses prescribed pressure. At zero ionic strength, a charged insertion can be singular. |
| Pressure, compressibility factor, isothermal compressibility, isobaric expansivity, sound speed and Joule–Thomson coefficient | Values and orders 1–3 on either regular chart. Sound speed requires molar mass. Sound speed and the Joule–Thomson coefficient require thermal records. |
| Pressure-closed molar density | Pass `observables=[]` to `ad.pressure`. Orders 1–3 require the corresponding native density action. |
| Declared solved-state observables | Values and orders 1–3 where the native equations and the selected observable admit them. Equilibrium Cp admits first actions only. Critical and spinodal actions stop at order 2. Solids limit T and P motion to order 2. For referenced H, S and U, see [caloric derivative limits](../limits.md#equilibrium-specifications-and-calorics). |

`mixed(q, *directions)` accepts up to three directions. Each extra argument to
`jacobian(q, *directions)` fixes a direction while the final one ranges over
the coordinate axes. Differentiate varying directions separately by the
product rule. Full Jacobians and reverse products require every column, even
when a particular tangent alone would be available.

A single root on the wrong side is refused. An unclassified single pressure
root retains `DensityBranch.Unspecified`. A change in returned classification
or a solved topology event rejects the evaluation. These local checks do not
certify global stability. On `ad.ActionUnavailable`, inspect `error.native`
for the original batch or equilibrium result, including available companion
rows and the native cause. Native declaration and unsupported-order errors
propagate. No missing action is filled with zero. The historical 0.2.2 wheel
can lack ion fugacity values at zero ionic strength and mixed density actions
on density-only requests. Check the installed Engine for each requested order.
