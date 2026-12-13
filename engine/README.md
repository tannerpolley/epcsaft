# Unified ePC-SAFT Engine

One installed Python distribution owns the Engine. Current state/equilibrium imports:

```python
import epcsaft
from epcsaft import equilibrium
```

Consumers import `epcsaft` from their environment. They do not run Meson or
load modules from this source tree.

## Build and installation

The supported development environment is Linux with Python 3.13, `uv`, a
C and C++ compiler, Ninja, CMake, pkg-config, and `flock`. The locked root
environment supplies Meson, meson-python, nanobind, and `patchelf`. The native
graph also needs the environment-provided Ipopt, Eigen and Ceres development
packages, at the versions in [the native dependency graph](#native-dependency-graph).
The first build needs network access for the two checksum-pinned Meson
subproject archives (CppAD and HiGHS). `ccache` is optional.

Public releases are source releases from the public release repository. Download
and unpack the release source archive, then run these commands from its root.
The archive includes the Engine, public documentation and redistributable
parameter packets. The private validation tree and scientific LaTeX sources
are excluded from the archive. The conda-forge recipe is in
`packaging/conda-forge/`; see [Conda package](#conda-package).

```bash
uv sync --python 3.13 --locked --all-packages --no-install-workspace
uv pip install --python .venv/bin/python --no-build-isolation ./engine
.venv/bin/python -c 'import epcsaft; from importlib.metadata import version; print(version("epcsaft")); print(epcsaft._core.__file__)'
```

For an editable development installation, run from the source root after
installing the prerequisites above:

```bash
nice -n 10 bash tools/setup.sh
bash tools/status.sh
```

See [Checks](#checks) for environment ownership and the gate commands.

`tools/build-engine.sh --wheel <directory>` builds a wheel; `--install-wheel`
replaces the editable installation for a wheel-based run, and setup restores
the editable environment afterwards. A wheel supplies the Engine, not the
repository's parameter packets or example data; record its origin with the
calculation's inputs.

For pure parameter screening, `Pure.density_pathology_report(temperature_nodes, P)`
retains the fixed-composition spinodal pairs, raw pressure crossings and any
critical-equation candidates. See [ALG-DENSITY](docs/science/algorithms.md#dense-spinodal-sentinel-and-physical-branch-admission)
for the branch rule and diagnostic limits.

## Checks

Each checkout or extracted source tree owns its `.venv`. For internal Engine work,
`bash tools/setup.sh --native` prepares the locked environment and configures
`build/engine-meson/shared`; verify the change with `tools/native-run`, the native
`*_checks` programs, or a small C++ driver. The lead uses `bash tools/setup.sh` to
install `engine/` editable for the downstream batch; imports then rebuild changed
native sources with Ninja and Python edits need no rebuild. `uv.lock` is the only dependency lock;
declarations and lock changes land together. Rerun setup after a lock change. Setup rebuilds after a compiler or HiGHS change; after another
system library upgrade, remove `build/engine-meson/shared` and rerun setup.
`epcsaft.provenance()` identifies the loaded Engine. `tools/build-engine.sh`
(called by `tools/setup.sh`) and `tools/native-run` are the supported build entry
points; `tools/build-engine.sh` installs the `.venv/bin/ninja` shim, and
`tools/locked-ninja` enforces the compile-job cap from `tools/build-jobs`,
which uses available memory and the active CPU allowance. Use
`EPCSAFT_BUILD_JOBS` to request a lower maximum. New Engine Ninja trees allow
one link at a time.

The instrumented checks (`check-pr-native`) additionally require `clang-18`,
`clang++-18`, `clang-tidy-18`, `run-clang-tidy-18`, `file` and `nm`. The line budgets
need `clang-format-18` and the locked `.venv` Ruff, so run `bash tools/setup.sh --native` first.
The native reuse check uses `clang++-18` and `libclang1-18` to read production
declarations and operand uses from the configured Meson compile database.
Checks that compare revisions require a Git checkout and its history.
Setup and status also work from an extracted source tree.

The [Gates](../docs/agents/workflow.md#gates) table owns check selection. Run
`bash tools/check-affected.sh [base]` for local source checks and affected C++ cases.
Use `--all` from a source archive and `--python` to include PR-tier Python tests
and linked-image checks. Register extended Python cases with `pytest.mark.release`
or `pytest.mark.application`; mark individual parameter rows with `pytest.param`.
Native cases use `Release` or `Application` alongside `Automatic_fast` and
`Explicit`. GitHub Actions runs the merge checks in the Gates table. Release
qualification runs pytest without a tier filter and
`bash engine/tools/run-native-tests.sh '*'` on Linux. See the [release qualification workflow](../.github/workflows/qualification.yml)
for target platforms and dispatch options.
The [contributing guide](../docs/site/contributing.md#automatic-and-on-demand-checks)
describes automatic and on-demand workflows.

From the root of an unpacked public source archive, run

```bash
bash tools/setup.sh
env -C engine ../.venv/bin/python -m pytest --collect-only -q
env -C engine ../.venv/bin/python -m pytest -q -rs tests/equilibrium/test_neutral_coexistence.py tests/eos/test_neutral_properties.py tests/eos/test_nacl_cross_check.py
tools/native-run properties_checks TemperatureLaws
```

The archive retains all 99 cross-check requests and the four public models.
The 52 C3 requests require the private NaCl model. Pytest reports skips for
tests that require the excluded inputs. The native check runs the public
linear controls and published laws. Release qualification restores the private
inputs from the matching checkout after building the wheel and runs the full
tests, including the Held temperature laws. A checkout or partial restoration
must supply every locked Held packet and derivative.

Develop and debug on native programs alone: `tools/native-run` rebuilds one program
in the checkout's Meson build directory and runs it, whole or for one case, without
Python. New studies can be small C++ drivers that write
CSV rows; plots read the CSV.

```bash
tools/native-run equilibrium_checks --list
tools/native-run equilibrium_checks caloric-admission
tools/native-run equilibrium/Automatic_fast/e5-neutral
```

Find a claim's case by its prefix, e.g. `grep -n '"e5-9/' engine/tests/native/*.cpp`, or with
`--list`, which prints each case's test id, arguments and alias; `native-run` also
takes the Meson test name that `run-native-tests.sh` prints. `equilibrium_checks`,
`properties_checks` and `regression_checks` are each built from one unit per case family
(e.g. `equilibrium_e5_checks.cpp`) with shared helpers in `<program>_shared.hpp`;
`<program>.cpp` holds only the case registry, so an edit to one case recompiles one unit.

`tools/native-isolated` builds one program in a temporary detached worktree with its own
Meson build directory, leaving this checkout's source and build directory free:

```bash
tools/native-isolated falsify equilibrium_checks E2-2 plant.diff  # passes only if the planted case fails
tools/native-isolated compare regression_checks ionic-addition origin/main  # rows at 1e-10 against a commit
```

Build the documentation with its optional documentation dependencies and the
checkout's editable Engine:

```bash
nice -n 10 bash tools/build-docs.sh
```

The command reuses `tools/build-engine.sh`, renders each example notebook's
stored outputs, and runs Sphinx HTML and cheap doctests with warnings treated as
errors. `EPCSAFT_NOTEBOOK_EXECUTION=force` re-executes every notebook in this
checkout's `.venv` as the on-demand double-check; the Documentation workflow's
manual run does the same. It selects MUMPS with `EPCSAFT_HSL_LIBRARY` and
`EPCSAFT_IPOPT_OPTIONS_FILE` unset. Outputs, logs and timing are under
`build/docs/`; open `build/docs/html/index.html`. No notebook execution cache
substitutes for the forced run.

For process examples, the root environment already pins IDAES and Pyomo. Obtain
the optional IDAES extensions 3.4.2 solver/library archives directly from
[upstream](https://github.com/IDAES/idaes-ext/releases/tag/3.4.2).
The documentation workflow checks their hashes and extracts them under the
runner's temporary directory. Local process-example builds can set `IDAES_DATA`
and `PYOMO_CONFIG_DIR` to an equivalent directory outside the checkout with the
tools in its `bin/` subdirectory. The upstream Ipopt includes HSL, even when
MUMPS is selected: retain upstream notices and keep executables, libraries,
archives and their environment outside the repository, Engine builds, docs
outputs, uploads and shared caches. Only rendered pages, original notebooks,
figures, numerical records and text logs are uploaded. See the
[acknowledgement](../docs/site/contributing.md#optional-process-example-tools).

The Documentation workflow never runs on a push or pull request. In the public
repository `tannerpolley/epcsaft` it runs when a release is published or when
dispatched by hand, and deploys the built site to GitHub Pages. In any other
repository it runs only when dispatched by hand: it builds without deploying,
and uploads the logs if the build fails.

## Native development

Set `EPCSAFT_IPOPT_LINEAR_SOLVER` to select `dense`, `mumps`, `ma27`, `ma57`,
`ma77`, `ma86`, `ma97`, or `pardiso`. The `pardisomkl`, `spral`, and `wsmp`
choices require an Ipopt build linked with the corresponding solver. By default,
the Engine uses dense for exact Gibbs solves through 131 augmented rows. Above
that cutoff, or when the formulation or options require the sparse policy, it
uses MA57 when available and MUMPS otherwise. A `linear_solver` entry in
`EPCSAFT_IPOPT_OPTIONS_FILE` takes precedence over
`EPCSAFT_IPOPT_LINEAR_SOLVER`. Both take precedence over automatic selection.
Logging options leave automatic solver selection in effect.

Supply your own compatible CoinHSL shared library via `EPCSAFT_HSL_LIBRARY` or
Panua/Basel Pardiso library via `EPCSAFT_PARDISO_LIBRARY`. The Linux loader
defaults are `libhsl.so` and `libpardiso.so`. MA77 also needs MC68 and a writable
working directory. Run concurrent MA77 solves in processes with separate
working directories because Ipopt uses fixed scratch filenames.

`tools/native-run <program> [case|--list]` rebuilds one native program in the
checkout's Meson build directory (configured by setup with the shared HiGHS) and
runs it without building the wheel. In a checkout with no build directory it first runs
`tools/setup.sh --native`, which configures Meson without building the Python module. Do not use `meson install`; the wheel is the
installation boundary.

`bash engine/tools/run-native-tests.sh` compiles and runs the fast suites
`contributions`, `properties`, `diagnostics`, `specification`, `surface_example`
and `regression`; name other tests to run them. `regression` reads the committed `tests/native/fixtures/mea_capped_addition.inc`, so no `_core` is built; `tools/check-affected.sh --python` regenerates it when its inputs change and fails if it differs.
`tools/check-affected.sh` selects
the equilibrium, boundary and Explicit tests when their code changes (see [Checks](#checks)).

## C++ usage and debugging

Native property calls can share a live `HelmholtzModel` across threads. Keep
the model alive through each invocation and finish those calls before destroying
it on any thread. Each calling thread records, reuses and destroys its own
tapes. The library assigns a CppAD slot to each calling thread until it exits,
with 256 slots including the loading thread. Exhaustion raises
`CppAD thread slots exhausted`; slots become reusable after thread-local
destruction. Keep mutable caller-owned outputs and pressure-root slots
confined to the call or thread that uses them. Keep each compiled equilibrium
problem on one worker.

`tests/native/surface_example.cpp` is an ordinary Python-free caller of the
native shared library. It includes only `surface/parameter_builder.hpp` and
`equilibrium/problem.hpp` and shows, in order: a `ParameterDocument` with
explicit units (species index = position in `component_ids`), one reusable
`HelmholtzModel`, a full `State` in the T-P and T-rho charts, selected
observables with first- and second-order actions, a bubble point and a
two-phase flash, exact solved-state actions with the caller-formed fugacity
`a_i R T (1 mol/m^3)`, a partial result without thermochemistry, and two
inspectable failures. Its mixture is manufactured. It returns nonzero when one
of its identities fails, and it links `epcsaft_native`; there is no installed
SDK or ABI.

```bash
tools/native-run surface_example   # prints every value with its unit
```

For a debugger, configure an unstripped debug tree once from the repository root
(the first build also compiles HiGHS, about 2 minutes) and run the same target:

```bash
export PATH="$PWD/.venv/bin:$PATH"   # Meson and the nanobind it finds live in the .venv
meson setup build/engine-debug engine -Dbuildtype=debug -Dstrip=false
meson compile -C build/engine-debug -j "$(tools/build-jobs)" surface_example
gdb --args build/engine-debug/surface_example
```

## Python counterpart

### First calculations

Run from the repository root. Units are SI molar: T in K, P in Pa, density in
mol/m^3, energies in J/mol, molality in mol per kg of solvent. Positional
vectors (`x=`, `composition_guess=`, result lists) follow `component_ids`, which
is the `components=` order; feeds, `x=` and `composition_guess=` also take a
name mapping (unlisted names are zero, unknown names are refused).
`Parameters.molar_masses` holds kg/mol in that order (0 where the document
declares none, as for most ions). A result list with one
entry per phase and component is phase-major: entry `p*n + i` is phase `p`
(declared order) and component `i`; `result.phase_mole_fractions(p)` returns
that phase's slice. [`data/docs/parameter-index.md`](../data/docs/parameter-index.md)
lists which parameter packets hold a component and what each set is for.
`Parameters.from_packets(root, [(packet, components), ...], k_ij={(a, b): value})`
combines components from several packets and sets a constant k_ij or l_ij by
component pair, replacing any stored value of that pair;
`epcsaft.parameters.parameter_document` returns the combined document with each
packet's sources. Packets whose model families or `model_coefficients` differ
are refused by name, as are a cross-packet pair without k_ij and two associating
components from different packets without a declared cross association.

```python
import math
import epcsaft
from epcsaft import equilibrium as eq, regression as rg
pk = "data/packets/{}/parameters/parameters.json".format

water = epcsaft.Pure(epcsaft.Parameters.from_json(pk("held-cameretti-sadowski-2008/4"), components=["water"]))
print(water.state(298.15, P=1.0e5, phase="liquid").molar_density * water.parameters.molar_masses[0])  # kg/m^3
sat = eq.solve_equilibrium(water, water.saturation(373.15))        # phases (L, V) at fixed T, free P
print(sat.pressure, sat.molar_densities)                        # Pa; mol/m^3 per phase

gs = epcsaft.Parameters.from_json(pk("gross-2001-methane-ethane/4"), components=["methane", "ethane"])
mix, feed = epcsaft.Mixture(gs), eq.MoleFractions({"methane": 0.3, "ethane": 0.7})
bub = eq.solve_equilibrium(mix, eq.bubble_point(liquid=eq.Phase("L", kind="liquid"), T=200.0, feed=feed))
print(bub.pressure, bub.phase_mole_fractions(1))                # Pa; [y_CH4, y_C2H6]

brine = epcsaft.Mixture(epcsaft.Parameters.from_json(pk("held-cameretti-sadowski-2008/4"),
                                                     components=["water", "sodium-cation", "chloride-anion"]))
nacl = brine.reference(298.15, 1.0e5, solvent_fractions=(1.0, 0.0, 0.0),  # one entry per component
                       ions=("sodium-cation", "chloride-anion"), stoichiometry=(1, 1)).activity(1.0)  # mol/kg
print(nacl.mean_ionic_molality_scale, nacl.osmotic_coefficient)    # gamma+- (molality scale), phi
one_molal = eq.Molalities({"sodium-cation": 1.0, "chloride-anion": 1.0}, solvent=["water"], solvent_mass_kg=1.0)
sol = eq.solve_equilibrium(brine, eq.Problem(phases=[eq.Phase("L", kind="liquid")], T=298.15, P=1.0e5, feed=one_molal))
print(sol.mole_fractions, sol.amounts)                             # amounts in mol for 1 kg of water

kh = epcsaft.Mixture(epcsaft.Parameters.from_json(pk("khudaida-2026-figure-2-electrolyte-lle/7"),
                                                  components=["water", "isobutanol"]))
lle = eq.solve_equilibrium(kh, eq.Problem(phases=eq.Discover(), T=298.15, P=1.0e5,
                                          feed=eq.MoleFractions({"water": 0.7, "isobutanol": 0.3})))
print(lle.phase_count, lle.mole_fractions, lle.amounts)            # phases: lle.discovery.declaration.phases

what_if = epcsaft.Parameters.from_packets("data/packets", [("gross-2001-methane-ethane/4", ["methane", "ethane"])],
                                          k_ij={("methane", "ethane"): 0.02})  # a what-if k_ij; here it makes test data
truth, obs = epcsaft.Mixture(what_if), []
for T, x in [(190.0, 0.2), (200.0, 0.4), (220.0, 0.3)]:            # K, liquid methane mole fraction
    bubble = eq.bubble_point(liquid=eq.Phase("L", kind="liquid"), T=T, feed=eq.MoleFractions({"methane": x, "ethane": 1 - x}))
    measured = eq.solve_equilibrium(truth, bubble).pressure      # put a measured bubble pressure (Pa) here
    obs.append(rg.observation(gs, "pressure", bubble, observed=measured, form="log_ratio"))
kij = rg.coordinate(gs, [("k_ij", ("methane", "ethane"), 1.0)], origin=0.0, scale=0.01)
fit = rg.fit(gs, [kij], obs, controls=rg.FitControls(maximum_iterations=50, maximum_elapsed_time_seconds=60.0))
print(fit.status, fit.physical)                                    # fitted k_ij; rg.fitted_parameters(gs, fit)

def envelope_at(ln_p):                                             # bubble-side envelope point at ln(P/Pa)
    target = eq.EnvelopeCondition(); target.kind, target.target = eq.EnvelopeCoordinate.LogPressure, ln_p
    return eq.Problem(phases=[eq.Phase("L", kind="liquid"), eq.Phase("V", kind="vapor", amount=eq.Pinned(0.0))],
                      T=eq.Free(180.0), P=eq.Free(1.0e6), feed=feed, envelope=target)
steps = eq.Continuation(initial_step=0.05, minimum_step=1e-4, max_steps=2000, max_retries_per_step=5,
                        envelope_max_log_step=0.1, envelope_straddle=0.02)
trace = eq.continue_equilibrium(mix, envelope_at(math.log(1e6)), envelope_at(math.log(8e6)), steps)
print(trace.stop, len(trace.states), [(c.temperature, c.pressure) for c in trace.critical_points])
```

- LLE: `Discover()` finds neutral splits without guesses. With ions, declare
  two liquid phases with `composition_guess` vectors (one entry per component).
- Envelope mode needs `envelope_straddle > 0` and `2 * envelope_straddle <=
  envelope_max_log_step`, and T and P guesses through `Free(guess)`. It uses
  neither `initial_step` nor the target problem: a mixture trace closes at the
  start pressure on the other branch. Each ordinary step, in log units, is at
  most `envelope_max_log_step` (the predictor can take less); a rejected
  ordinary step halves, and the cap returns after an accepted step. A rejected
  critical-point crossing, closing step or terminal failure ends the trace at
  once, keeping the states accepted so far and that rejection's stop and
  message. `trace.path_values[k]` is the target of `trace.conditions[k]` (ln T,
  ln P or ln K of `component`); the traced coordinate can switch along the way.
- Ordinary continuation (no `envelope`) steps are fractions of the
  start-to-target path. A rejected step halves and never grows again, so
  `initial_step` is the largest step.
- In both modes, more than `max_retries_per_step` consecutive rejections of
  retryable steps stops with `budget_exhausted`, and a halved step below
  `minimum_step` stops with `step_too_small`; `cause_stop` and `cause_message`
  give the last rejected step's reason.
- Pathway-weighted association (Hong et al. 2027): a topology site declares
  `"pathway": "weighted"` or `"complement"`, a reactive site may add
  `"symmetric_reactive_site_correction": true`, and a pair may add a
  `k_ij_complement` temperature law. The top-level `pathway_weight` record names
  the loading components (`{"loading": {"numerator": "co2", "denominator": "mea"}}`)
  and three dimensionless `coefficients` with families `intercept`,
  `loading_slope` and `temperature_slope`. `state.pathway_weight` reports each
  phase's w; every derivative includes dw/dn and dw/dT. Zero slopes give the
  fixed pathway weight: not one fluid model across states.

The installed package transports the same native records with the same meanings
and SI molar units; Python performs no thermodynamic arithmetic. Thermal
intervals follow `Parameters.component_ids` order and every record field is
required. A model copies its complete physical inputs at construction; changing
an input record afterwards never alters the prepared model. Before construction,
reads of primitive vectors (`coefficients`, `indices`, `composition`) are Python
copies, so `coefficients[0] = ...` or `indices.append(...)` does not change the
record: replace the whole field. Bound record elements stay live, so
`record.component_intervals[0][0].lower = ...` and `interval.correlation.source_pressure = ...`
do change that input record.

```python
from epcsaft import IdealCorrelation, IdealInterval, IdealPolynomial, Mixture, Parameters, ThermochemistryRecord
from epcsaft.equilibrium import EOS_STANDARD_STATE_ID, Reaction, ReactionLogPolynomial

parameters = Parameters.from_json("data/packets/khudaida-2026-figure-2-electrolyte-lle/7/parameters/parameters.json",
                                  components=["water", "isobutanol"])
cp = IdealCorrelation(IdealPolynomial([80.0, 0.0], 300.0, 1000.0, 50.0), source_pressure=1.0e5)  # cp = 80 J/(mol K)
record = ThermochemistryRecord(1.0e5, [[IdealInterval(250.0, 450.0, True, True, cp)]] * 2)  # one list per component
model = Mixture(parameters, thermochemistry=record)           # omit the record for residual-only States
state = model.state(353.15, P=1.0e5, x=(0.25, 0.75), phase="liquid")
print(state.total_enthalpy, state.ideal_entropy)              # None when the record does not cover T
ln_k = ReactionLogPolynomial(2.0, -1000.0, 0.0, 0.0, 298.15, 273.15, 373.15, EOS_STANDARD_STATE_ID)  # a, b, c, d, T_ref, T_min, T_max
reaction = Reaction({"A": -1.0, "B": 1.0}, correlation=ln_k)  # exactly one of K, affinity or ln K(T)
```

A NASA9 record file (`nasa-glenn-nasa9-records` version 1, coefficient order a1..a7, b1, b2) loads once:
`packet = ThermochemistryPacket(path)` rescales all nine coefficients of every interval by
R_source/R_Engine in native code, so cp, h and s keep their source values, and refuses a malformed form or
version, duplicate species and an invalid gas constant, pressure, coefficient or interval chain. Intervals are
[lower, upper), the last closed. `packet.select(component_ids)` returns a `ThermochemistryRecord` in the
selection's order; it copies the prepared intervals and never rescales again.

Reaction sets come from the caller. `ReactionLogPolynomial` is
ln K(T) = a + b/T + c ln(T/T_ref) + d T + e/T² + f T², with trailing optional
`e=0.0` (K²) and `f=0.0` (K⁻²), on the Engine standard state
(`EOS_STANDARD_STATE_ID`); a K or correlation on a source basis (molality or
mole fraction at infinite dilution) also needs `Reaction(reference=ReactionReference(...))`
and the problem's `neutral_reference`. Data packets carry no complete reaction
set: `mea-co2-h2o-nine-species-estimation/5` holds candidate correlations for
R4 and R5 only. `Parameters.from_json` refuses a top-level field outside a
named set and names each such field. The set holds the fields it reads, record
metadata it admits unread (`document_id`, `document_version`, `purpose`,
`sources`, `domains`, `materialization`) and two caller-owned records it admits
unread (`reaction_correlations`, `empirical_density_correction`). Adopting reaction sets is
application work: the adopted MEA set (R1-R5, their standard-state offsets and
the Born constants `c_shell = c_dielectric = 1.0`, where the packet declares
0.0) lives in Amine-Thermodynamics, `src/MEA/common/mea_source_contracts.py`.

Actions are order one to three contractions along caller directions and keep the
observable's unit; an empty direction list returns the values with no action. A state direction holds K, mol/m^3 or Pa, a zero-sum
composition increment and native family/slot parameter increments; a solved-state
direction holds K, Pa, absolute feed mol (component width) and one increment per
active parameter (active width). A free T or P is an output: its entry is zero.
In the parameter regression module, `active_parameter(parameters, family, target)` names an active parameter
with the spelling of one `coordinate` target; `ActiveParameter(family, indices)`
takes native flat slots. In `solved_state_actions`, k directions (k ≤ 3) give one mixed
derivative of order k, D^k y[d1, …, dk]: two directions give ∂²y/∂a∂b, not a gradient.
`solved_state_first_actions` returns one first-order batch per direction, sharing one
center and one factorization; that is the gradient.
For one derivative, `eq.derivative(model, result, "Pressure", "temperature_k")`
uses a unit temperature increment and returns the native action record.

```python
import math
from epcsaft import (GAS_CONSTANT_J_PER_MOL_K, DensityActionDirection, Mixture, ParameterActionDirection, Parameters,
                     PropertyObservable)
from epcsaft.equilibrium import (MoleFractions, Phase, Problem, SolvedStateActionDirection, SolvedStateActionRequest,
                                 SolvedStateObservable, SolvedStateObservableKind as Kind, compile_problem,
                                 solve_equilibrium, solved_state_actions, solved_state_first_actions)
from epcsaft.regression import active_parameter

parameters = Parameters.from_json("data/packets/khudaida-2026-figure-2-electrolyte-lle/7/parameters/parameters.json",
                                  components=["water", "isobutanol"])  # sites: isobutanol a, b, water a, b
pair = active_parameter(parameters, "association_energy_over_k", (("isobutanol", "a"), ("isobutanol", "b")))  # slots (1, 4)
model = Mixture(parameters, active_parameters=[pair])
T, rho, x = 298.15, 12000.0, (0.3, 0.7)                        # K, mol/m^3, mole fractions
move = DensityActionDirection(1.0, 0.0, (0.0, 0.0), [ParameterActionDirection(pair.family, pair.indices, 0.03)])
batch = model.density_actions(T, rho, x=x, observables=[PropertyObservable.ResidualEnthalpy], directions=[move])
result = batch.results[0]                                     # J/mol; action along move, None beside a typed status
print(result.value, result.action, result.status)

problem = Problem(phases=[Phase("L1", kind="liquid", composition_guess=(0.46, 0.54)),
                          Phase("L2", kind="liquid", composition_guess=(0.99, 0.01))],
                  T=T, P=1.0e5, feed=MoleFractions({"water": 0.7, "isobutanol": 0.3}))
compiled = compile_problem(model, problem)
central = solve_equilibrium(model, problem, prepared=compiled)
warm = SolvedStateActionDirection(1.0, 0.0, [0.0, 0.0], [0.0])  # +1 K; T, P, feed mol, active parameters
activity = [SolvedStateObservable(Kind.PhaseLogActivity, 0, 1)]
request = SolvedStateActionRequest(activity, [warm])
row = solved_state_actions(compiled, central, request).results[0]
print(central.mole_fractions, row.value, row.action)         # ln a of isobutanol in L1; d ln a/dT in 1/K
# Caller-side conversion of the native activity, not an Engine calculation: ln a_i is on the EOS density
# basis, ln(x_i rho / (1 mol/m^3)) + mu_i^res/RT, so f_i = a_i R T (1 mol/m^3) in Pa.
fugacity = math.exp(row.value) * GAS_CONSTANT_J_PER_MOL_K * central.temperature
print(fugacity)
bond = SolvedStateActionDirection(0.0, 0.0, [0.0, 0.0], [1.0])  # +1 K in the active epsilon_AB/k
gradient = solved_state_first_actions(compiled, central, activity, [warm, bond])  # one batch per direction
print([batch.results[0].action for batch in gradient])        # d ln a/dT, d ln a/d(epsilon_AB/k), both 1/K
```

`solve_equilibrium` has no time limit; `solve_equilibrium_starts` tries declared
starts in order under shared work limits and stops at the first that succeeds with its requested tolerance met:

```python
from epcsaft import Mixture, Parameters, equilibrium

model = Mixture(Parameters.from_json("data/packets/khudaida-2026-figure-2-electrolyte-lle/7/parameters/parameters.json",
                                     components=["water", "isobutanol"]))
problem = equilibrium.Problem(phases=[equilibrium.Phase("L1", kind="liquid", composition_guess=(0.46, 0.54)),
                                      equilibrium.Phase("L2", kind="liquid", composition_guess=(0.99, 0.01))], T=298.15, P=1.0e5,
                              feed=equilibrium.MoleFractions({"water": 0.7, "isobutanol": 0.3}))
limits = equilibrium.EquilibriumWorkLimits(seconds=60.0, attempt_seconds=20.0)
tried = equilibrium.solve_equilibrium_starts(model, problem, [equilibrium.EquilibriumStart()], limits)
result = None if tried.selected is None else tried.results[tried.selected]  # tried.causes says why not
print(tried.selected, tried.causes, result.mole_fractions, tried.iterations)
```

A default `EquilibriumStart` runs the cold start of `solve_equilibrium`. If the limits are not exhausted, it
reaches the same state with the same work (#350), except where the plain solve's speciated seeded attempt fails:
`solve_equilibrium` then retries from its own start and the bounded start does not. A partial start generates only what it omits. Seed solves,
such as a reacting bubble's liquid pre-solve, spend the same limits, and both functions include their work in
the reported counts.

Invalid declarations and inputs raise `ParameterError` (a `ValueError`) before iterating. A
solve that runs reports non-convergence, structural infeasibility and rejected density
branches as `success=False` with `message` and `convergence.stop`, but a failure to
evaluate the returned point still raises `EosError` or `ParameterError`; handle both.
`solve_equilibrium_starts` records an attempt's exception in `causes` instead of raising.

For an equilibrium at fixed T and P of two declared free phases (two liquids, or a liquid and a vapor whose declared
support holds only zero-charge components), `equilibrium.asl_record`
constructs the immutable record consumed by the installed
`epcsaft_equilibrium_phase_component_amount` and `epcsaft_equilibrium_system_enthalpy` external functions:

```python
from epcsaft import Mixture, Parameters, equilibrium as eq

model = Mixture(Parameters.from_json("data/packets/khudaida-2026-figure-2-electrolyte-lle/7/parameters/parameters.json",
                                     components=["water", "isobutanol"]))
both = ("water", "isobutanol")                                # declared supports; an Amounts feed in mol
problem = eq.Problem(phases=[eq.Phase("L1", kind="liquid", support=both, composition_guess=(0.46, 0.54)),
                             eq.Phase("L2", kind="liquid", support=both, composition_guess=(0.99, 0.01))],
                     T=298.15, P=1.0e5, feed=eq.Amounts({"water": 0.7, "isobutanol": 0.3}))
continuation = eq.Continuation(initial_step=0.25, minimum_step=0.25, max_steps=4, max_retries_per_step=1)
feed_offset, feed_matrix = [0.0, 0.0], [[1.0, 0.0], [0.0, 1.0]]  # one control per component
anchor_controls, identity_component, minimum_gap = [0.7, 0.3], 1, 0.1  # isobutanol: x_L1 - x_L2 > 0.1
record = eq.asl_record(model, problem, continuation, feed_offset,
                       feed_matrix, anchor_controls, identity_component, minimum_gap)
# Pyomo ExternalFunction: (T, P, *controls, *theta, record, "0" or "1", str(component_index)) for an amount,
# (T, P, *controls, *theta, record) for the system enthalpy
print(len(record))                                            # characters in the encoded record
```

For reactive liquid–liquid equilibrium without solids, `asl_record(..., warm_start=True)` allows the callback to reuse
a nearby solution from the same record at the same T, P and active parameter values. The option defaults to false.
A warm start can reach a different stationary split than cold, so qualify it per use.

Controls and returned amounts are mol on the caller's declared batch basis. The system enthalpy is the total
enthalpy of the same solved state in J on that basis: neutral species take their ideal-gas part from the model
thermochemistry and ions theirs from the reaction references, so its zero is the declared thermochemistry's formation
basis at its standard pressure, and an energy balance needs every stream on that basis.
The real arguments are `q = (T [K], P [Pa], controls, theta)`: the problem's T and P
are the anchor values, and finite positive T and P move the fixed intensives. Theta
holds the model's active EOS parameters in `active_parameters()` order and native
units (a k_ij may be negative); a record built on a model without active parameters
takes no theta.
The record carries the active families and slots, not their values; the starting
theta is the model's `active_parameter_values`.
The feed is `n = feed_offset + feed_matrix @ controls`, with component rows and
control columns. Offset and columns must be charge neutral; physical feed and
controls are nonnegative, including zero incoming reactive complexes. The anchor
must reproduce the supplied absolute feed. The selected component mole-fraction
gap (phase 0 minus phase 1) must exceed `minimum_gap`; indices and supports follow
the supplied model order. Each reaction carries exactly one target: a scalar K, an
affinity in J/mol, or a ln K(T) correlation with all its fields and interval; a
reaction whose K underflows is declared by its affinity `-R T ln K`. Reaction
references, the problem's neutral reference and explicit standard Gibbs values are
transported. At a moved T a scalar K and an affinity stay constant, as in the native
problem, and a T outside a correlation's interval is the native refusal. With an
explicit standard Gibbs value and a T-varying target the native refuses every T
action (`missing_thermochemistry`); values are unaffected. Version 7 carries explicit
base-EOS and association selections, the active parameters, the model thermochemistry
in the property record's form, each phase's kind, the reaction laws and references and
the neutral reference; earlier records are rejected without guessed defaults.
Species-thermochemistry reaction targets are rejected rather than silently omitted.
Without model thermochemistry the enthalpy function returns `missing_thermochemistry`;
the amount function is unaffected.

The record also carries declared-present pure solids beside one declared liquid: pass
`Problem(phases=[one liquid], solids=[Solid(..., amount=Free())], neutral_reference=...)`
with `identity_component = 0` and `minimum_gap = 0`. Each solid needs a ln K(T) law; a
`Pinned(0)` or scalar-K solid is refused when the record is built, and a record without
solids keeps the version 8 layout apart from its tag `epcsaft.asl.equilibrium.v9`.
Version 9 carries each solid's optional caloric intervals after its molar volume.
Rebuild version 8 records from their original problem.
`epcsaft_equilibrium_solid_amount(q, record, str(s))` returns solid s in mol of its formula
unit from the same native batch as the liquid amounts, with exact first and second
actions in every q column. A solid absent at the solved state (amount 0) is
`phase_boundary_not_differentiable` ("solid <name> is absent at the solved state"); presence
is declared, never decided. A T outside a solid's law interval is `outside_interval` naming
the solid. There is no continuation with solids: a failed direct solve keeps its own status.
A present solid needs a caloric record for system enthalpy. The record also
anchors the dissolved species through the solid's ln K(T) law. The first case
is halite in water, with the 288.15–308.15 K dissolution law and the 298–1073 K
solid caloric record.

For an observable `y(T, P, n, theta)`, the callback returns the gradient and the packed
lower-triangle Hessian in `q`: native T and P actions in their columns, `J_y B` and
`B.T H_y B` in the control columns, where `B = feed_matrix`, and native parameter
actions in the theta columns, including every mixed entry. The native actions own the
ln K(T), reaction-reference and density chains in T and P. E5 owns these implicit actions, not a finite-difference
callback. Pyomo owns any additional control products, ratios and process units.
A real argument that is a constant of the caller's problem, which ASL marks in `arglist::dig`
(a fixed T, P, feed or parameter), costs no derivative work: its gradient column and Hessian
pairs are neither computed nor written, and every other entry is unchanged.
`epcsaft_equilibrium_phase_component_amount_first_order`, `epcsaft_equilibrium_system_enthalpy_first_order`
`epcsaft_equilibrium_solid_amount_first_order` and `epcsaft_pressure_property_first_order` take their exact counterparts' arguments
and record, share their cached state and return the same value and gradient. Every Hessian entry ASL reads is NaN because
these names compute only values and first derivatives. Use them with solvers that read only those orders, such as Ipopt
with `hessian_approximation limited-memory`. The function name in the problem file selects the order at each call site.

With Pyomo 6.10.1, construct `epcsaft.pynumero.EquilibriumPyomoNLP(model)` in place of
`PyomoNLP(model)` to defer the derivatives of the three exact equilibrium callbacks. The opt-in
uses separate ASL readers for objective and constraint values, first derivatives, and exact
Hessians. The readers share the same native cache. A value-only request solves the declared
equilibrium and evaluates the selected observable. Its call does not prepare or factor the
sensitivity system. The Jacobian and Hessian calls compute exact actions as needed.

The equilibrium functions share one solved state per record and `q`, and each fills only its own
rows: an enthalpy refusal fails only the enthalpy function. Each new `q` is first solved directly from the record's declared guesses in the
model at theta and kept only if the record's two-phase, tolerance and identity-gap
checks admit it. Otherwise it continues from the immutable anchor: a parameter
continuation at the anchor T, P and feed moves theta, then one continuation moves
T, P and the feed together in the model at theta, and the first stop is the reported
failure. A parameter value the
model refuses returns `OutsideInterval`. An admitted state need not be reachable by a straight path from the
anchor. Each distinct record, by
exact content, is prepared once per process and keeps its own model, anchor
and exact-iterate cache for the process lifetime; each preparation prints
`epcsaft_equilibrium prepared record <k>` on stderr. A failed
preparation retains no prepared record. An evaluation failure invalidates every record's
cached response, and each record recomputes at its next call.
Failed central/branch/action checks return nonfinite values
and derivatives with an observable-specific typed error, never a surrogate
fallback. Linux development, CI and wheel builds hide static Ipopt and MUMPS
in the native library and ASL adapter. An outer Ipopt can load the ASL adapter
and run a nested MUMPS solve across differing Ipopt or MUMPS ABIs. Linux
conda-forge builds hide static Ipopt and share the environment's ABI-pinned
`mumps-seq`. The retained live campaign uses the official IDAES executable
and verifies exact option-file readback.

`eos.property_asl_record(mixture)` constructs the immutable record of the installed
`epcsaft_pressure_property` external function (#73) for a mixture with document
parameters, optional active parameters and optional thermochemistry in any native form
(polynomial, Shomate, NASA7, NASA9 or DIPPR107; record `epcsaft.asl.property.v5`,
which lists each active parameter's family and native slots in model order).
`property_asl_record(mixture, solids=..., neutral_reference=...)` also carries pure
solids, each with its ln K(T) law (a scalar K is refused, because every row has a T
column; declare a constant law on its interval instead) and the neutral reference
of its source basis.
`regression.fitted_parameters` writes the fitted values back into the start
document's entries, so both records export a fit; a fit the document cannot
represent (a fitted slot with no entry, a value that does not rebuild bitwise in
its entry's unit) stays usable and the record builders raise that cause. The function's real
arguments are `q = (T K, P Pa, w_1..w_C, theta_1..theta_m)` with `x = w / sum(w)` and
`theta` the active parameters in their native family units (k_ij and l_ij -, eps/k K,
sigma Å, dielectric volume m3/mol; finite, and possibly negative), then the strings
record, row (`0` molar density mol/m3, `1` total molar enthalpy J/mol, `2 + i`
`ln(phi_i)`, `2 + C + s` the solid row `l_s`) and phase (`0` liquid, the highest stable density root; `1` vapor,
the lowest). It returns the value, gradient and packed Hessian in physical `q`
from the native pressure actions plus the exact normalization chain; a `theta` column
is one native parameter-direction action at fixed `(T, P, x)`. A real argument marked constant
in `arglist::dig` costs no derivative work: its gradient column and Hessian pairs are neither
computed nor written, and an action unavailable only in such a column does not fail the call.
At value order, or with T constant, the first native call at a `q` computes values only, and a
solid row computes reference jets only for its live parameters. At another `theta` the
record's model is rebuilt with every slot of each active parameter set to its value;
a value the model refuses returns `invalid_input`. IDAES `PressureProperties` declares
them as `epcsaft_active_parameter[k]` on the parameter block, dimensionless to Pyomo,
fixed at the model's `active_parameter_values`; unfix them to estimate. A zero
neutral weight follows the exact infinite-dilution limit when the weights sum
to a positive value. A zero ion weight has smooth ordinary property derivatives
when ionic strength is positive. At an ion-free solvent, density, enthalpy and
solvent fugacity admit first salt actions and mixed salt–tangent actions. Ion
fugacity salt slopes and two-salt curvatures are singular. Native mixed ion
fugacity actions are finite if the tangent leaves the leading screening
amplitude stationary. Native ideal and total entropy admit temperature–salt
actions because the singular ideal mixing term is temperature-independent.
An ASL request for a singular entry returns `support_insertion` for the selected row. Marking
salt weights constant retains the values and tangent Hessians. A resolved
opposite-side root is refused. A sole unclassified root is admitted
for ordinary property records; `require_phase_identity=True` refuses it for the
initial classified-root VLE domain. Public `pressure_actions` diagnostics expose
`branch`, `returned_branch` and `stable_root_count` for the endpoint audit.
Missing thermochemistry leaves density and ln(phi) available; enthalpy raises
`MissingThermochemistry`. Each distinct record is prepared once per process
and kept for its lifetime, as above (`epcsaft_property prepared record <k>`). A failure returns
nonfinite values with `epcsaft_property:<cause>:<PropertyActionStatus code>:...`,
the cause one of `invalid_input`, `support_insertion`, `no_density_root`,
`ambiguous_branch`, `nonmechanical_root`, `inner_iteration_failure` or
`unavailable_derivative`; an unavailable row leaves the other rows valid, and an
owned thermochemistry endpoint keeps its value while its temperature derivative is
unavailable. A record with charged components first refuses weights whose
normalized charge sum exceeds the native electroneutrality tolerance
(`invalid_input: non-electroneutral composition`). At the central point the
callback removes charge roundoff from the excess charge group before normalization
and preserves exact zero weights. The weight derivatives use
`P = I - z z^T / z^T z`, the projector onto the charge-null space.
Each weight column therefore differentiates along a sum- and
charge-free native direction; a single-ion column is the derivative of `f(Pw)`
(for NaCl, half the salt derivative). Only neutral combinations of single-ion
`ln(phi_i)` rows are physical. `epcsaft.idaes.property_configuration` declares
such a record as one `AqueousPhase` with `Cation`, `Anion` and `Solvent`
components and refuses vapor or VLE phases; it passes weights and rows in record
order. A start with an ion fraction within Ipopt's `bound_push` of zero is no
longer neutral after the push and is refused.

The solid row is `l_s(T, P; theta) = ln K_s^rho(T, P°) + V_s (P - P°)/RT - Δν ln(P/(RT rho0))`,
`rho0` = 1 mol/m3, with `ln K_s^rho(T, P°)` the same source law, common-molality scale and
infinite-dilution reference contraction the native solid row uses (EqID `solid_standard_gibbs`).
It needs no density root, is the same for both phase selectors and has exact first and second
derivatives in `(T, P, theta)`; its weight columns are zero. A present solid satisfies
`Σ_i ν_i (ln x_i + ln phi_i) = l_s`, which `epcsaft.idaes.solid_saturation(state, phase, s)`
returns as `ln 10 SI_s` for the `solids` given to `property_configuration`. The flowsheet
owns the solid amount, its material balance and whether the solid is present; the Engine
adds no presence logic, and a complementarity pairing is not qualified. A temperature
outside the law's interval returns `OutsideInterval` naming the solid; an unavailable
reference column returns `unavailable_derivative` with the native message.

Diagnostics keep their native meaning. `State.thermochemistry_status` separates a
missing record from a temperature outside its intervals; `density_branch` and
`stable_root_count` exist only after a pressure-root search, so a T-rho state reports
`Unspecified` and `None`.

`State.requested_density_branch` retains the branch passed to pressure closure and is
`Unspecified` for a direct-density State. `returned_density_branch` reads ALG-DENSITY's
existing finite-search evidence or locally admitted anchor label and is `Unspecified`
when no side is established. `density_branch_mismatch` is true only for explicit,
opposite requested and returned branches. False means no established mismatch; it does
not prove branch agreement or physical stability. A wrongly labelled external anchor
can conceal a mismatch. These attributes are read-only in Python.

`EquilibriumResult.multipliers` are the dimensionless
reduced-energy balance and charge coordinates of the solution;
`constraint_multipliers` are the optimizer's raw duals of its implemented, scaled
constraints (the non-chemical, non-pressure entries of `rows` in order, or every
row when a phase amount is pinned). Neither is a chemical or electric potential.
Read `requested_tolerance_met` independently of `success` (ALG-EQUILIBRIUM,
ALG-TERMINATION). A floor-limited point that Ipopt reports as successful is accepted
and keeps its state with `success = True` and `requested_tolerance_met = False`. A
tiny-step floor-limited point is rejected: `success = False`, finite row residuals, the
convergence record and the stopping cause remain, and the candidate state vectors are
cleared: in Python, `success` (equivalently non-empty state vectors) is the availability
predicate, the native `has_state()`.

Root setup installs this package editable; `tools/build-engine.sh` owns every
Engine build, including the wheels for application pins; A/B comparisons use prepared environments.

## Native dependency graph

The package owns one Meson graph and no installed cross-module SDK. Data
packet materializations are explicit and hash-bound. Installed-wheel analyses
live in the private validation repository. See `../AGENTS.md`, `../ARCHITECTURE.yaml`, and
`../docs/scientific/CONTEXT.md`.

Meson discovers threads natively; Ipopt exactly 3.14.20 and Eigen >=3.4,<3.5
through pkg-config; Ceres 2.2 through its CMake package metadata. Exact
archive wraps own CppAD 20250000.3 and HiGHS 1.15.1. CMake only resolves the
Ceres imported target; the Engine has no CMake build route.

The HiGHS tag archive replaces its same-version source release asset because
that asset embeds Git metadata. All archive URLs and SHA-256 values are pinned.
Downloads and extracted trees stay ignored under `engine/build/subprojects/`
and never enter the wheel.

## Conda package

See the [installation guide](../docs/site/installation.md#conda-package) for the
published package, supported platforms and Python versions. See [NOTICE](../NOTICE)
for corresponding source and third-party terms.

## Scientific specification and availability

The [scientific owner map](../docs/scientific/CONTEXT.md) identifies the
permanent equations and methods. The
[GitHub issue roadmap](https://github.com/tannerpolley/epcsaft/issues)
records implementation gaps. Do not infer
availability from historical usage examples or a registered equation.

## Solver stopping tolerances

`Mixture` and `Pure` accept `solver_options={name: value}` for association,
density and equilibrium rows. `Problem` accepts the row option as a declaration
override; `row_tolerance` writes that same slot. `FitControls` accepts all six
options, and its existing `function_tolerance`, `gradient_tolerance` and
`parameter_tolerance` arguments write the corresponding slots (zero means
omitted). Declaring the same slot by both spellings is an error. Point readers
(`differentiate` with parameters, `evaluate_coordinates`, `evaluate_checks`, and
the native point readers) accept the association, density and row names.

| Name | Default | Unit and stopping meaning |
|---|---:|---|
| `ASSOCIATION_RESIDUAL` | `2e-13` | Dimensionless mass-action infinity norm. |
| `DENSITY_ROOT_RESIDUAL` | `1e-12` | Dimensionless reduced pressure residual `(P_calc-P)/(rho R T)`, with a bracket-width check. |
| `EQUILIBRIUM_ROW_RESIDUAL` | `1e-10` | Dimensionless classified equilibrium-row infinity norm. |
| `FIT_FUNCTION_TOLERANCE` | `1e-12` | Relative least-squares cost decrease. |
| `FIT_GRADIENT_TOLERANCE` | `1e-12` | Projected gradient infinity norm, scaled objective per dimensionless optimizer coordinate. |
| `FIT_PARAMETER_TOLERANCE` | `1e-10` | Relative optimizer-coordinate step. |

For example, `Pure(parameters, solver_options={"DENSITY_ROOT_RESIDUAL": 1e-8})`
requests less density refinement. Model settings are immutable. A declaration
inherits its model's row setting; an explicit default value resets an inherited
custom value. Fit settings reach every constructed model and in-process C++
worker thread. Individual observation declarations can still override their own
row target.
Changing association stopping does not change the independent density default.

Values must be finite positive numbers, at most the largest representable
`double`. Unknown or fixed policies, names outside the owning input's scope,
booleans and nonnumeric values are rejected. A derived Ipopt target that
underflows or overflows is also rejected. There is no universal observable-error
bound or guaranteed speedup: reduced pressure error can amplify near a spinodal,
and loose central equilibrium states can fail the fixed derivative-admission
check. Search geometry, physical admission and derivative checks stay fixed.

`epcsaft.tolerances()` reports immutable source defaults. Each owning result's
`solver_options` lists effective names, values, units and defaults. Equilibrium
results also report consumed Ipopt `solver_settings`, including `bound_push`,
and the diagnostic options-file path when supplied. Newton-only solves have no
consumed Ipopt settings. Fit results' common
options do not replace heterogeneous row overrides retained by observations.
Achieved residuals, numerical floors and conditioning remain the evidence for
assessing a returned value; requested tolerances alone are not error estimates.

### IDAES property package

The optional `epcsaft.idaes` module supplies a `GenericParameterBlock`
configuration using native ASL properties, FTPx, LogBubbleDew and SmoothVLE.
See the [process-models guide](../docs/site/guide/process-models.md) for units,
root-domain restrictions, option-file setup and failure delivery, and run
`docs/site/examples/idaes-vle-flash.py` from the checkout root for a short
standard IDAES Flash. Detailed numerical assertions belong to
`validation/benchmarks/2026-idaes-asl-adapter/scripts/qualify_properties.py` in the validation checkout.
