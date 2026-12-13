# Scientific context

repository role: tool

## Agent role

agent role: chemical engineer specializing in electrolyte equations of state, phase and reaction equilibrium, and numerical thermodynamics

Maintain the Engine’s source-backed thermodynamic equations, shared native calculations, exact derivatives, equilibrium and fitting interfaces, and numerical qualification. Application chemistry, parameter adoption, process-specific transport and process models stay with Amine-Thermodynamics, MEA-Absorption-Column and Lithium_Extraction.

## Purpose and first acceptance

Build a general ePC-SAFT fluid thermodynamics platform: single-state properties,
phase and reaction equilibrium, exact derivative actions, and parameter fitting.
The three official applications are its first required acceptance uses, not
special cases encoded into the Engine. Generality means admitting physical
specifications and source-backed models within documented domains; it does not
promise every fluid, specification or derivative order before evidence exists.

Amine-Thermodynamics first requires reactive properties and fitting;
MEA-Absorption-Column requires consistent total caloric properties and the
solved-state actions its process equations consume; Lithium_Extraction requires
reactive liquid-liquid equilibrium and extraction observations. Their chemistry,
parameter adoption, equipment transport correlations and process models
belong to the applications. The Engine owns EOS-state-coupled properties.
Pure stoichiometric solids and cage hydrates use the one equilibrium driver
within the distinct limits of [ADR 0013](decisions/0013-pure-solids-one-driver.md).
Solid solutions remain deferred. Kinetics and process simulation stay outside
the Engine.

The [2026-12-12 decisions](README.md#scientific-scope) define scientific
scope. They confer neither installed capability nor numerical qualification.

## The project map

```mermaid
flowchart TD
  M[Mathematics and algorithm requirements] --> E[Engine: shared native calculations]
  D[Data: explicit scientific inputs] --> E
  E --> W[One installed wheel]
  W --> A[Analyses: numerical evidence and interpretation]
  W --> I[epcsaft-pse: process modeling interfaces]
  E --> C[Optional companions: cDFT, prediction and simulator bridges]
  W --> U[Applications: chemistry and process calculations]
  A --> R[Review agreement and limitations]
  U --> R
  R --> M
```

The review arrow means a discrepancy prompts diagnosis or a justified proposed
scientific revision. Code behavior never silently changes the mathematics.
GitHub leaf issues record missing and unqualified capability separately from
this intended architecture.

| Owner | Responsibility |
|---|---|
| `docs/scientific/` | This map, accepted decisions, review evidence and writing guidance |
| `engine/docs/` | Canonical equations, conventions, formulation and algorithms |
| `data/` | Reusable scientific inputs, provenance and explicit materialization |
| `engine/native/` | All ePC-SAFT numerical calculations and solves, including the `libepcsaft_asl` callbacks |
| `engine/src/epcsaft/` | Python input/output mapping, record serializers and the frozen `epcsaft.idaes` and `epcsaft.pynumero` hooks |
| `engine/tests/` | Compact numerical falsifiers of Engine claims |
| Private `tannerpolley/epcsaft-validation` repository | One-question calculations, retained results and interpretation using the installed wheel |
| `tannerpolley/epcsaft-pse` | Process blocks, stream adapters, solver integration and flowsheet templates |
| `epcsaft-dft` | One- and three-dimensional classical density functional theory ([#470](https://github.com/tannerpolley/epcsaft/issues/470)) |
| `epcsaft-predict` | Structure-based and statistical parameter prediction with explicit provenance ([#474](https://github.com/tannerpolley/epcsaft/issues/474)) |
| `epcsaft-cobia` | Binary COBIA and COM simulator bridges ([#476](https://github.com/tannerpolley/epcsaft/issues/476)) |
| Official application repositories | Application chemistry, parameter adoption, equipment transport correlations, process models and application acceptance |

Each companion depends on the Engine in one direction. The Engine requires
none of them. [ADR 0003](decisions/0003-explicit-parameter-inputs.md)
separates the BSD-3-Clause decision for the Engine and `epcsaft-pse`
from packet redistribution terms.

`epcsaft-pse` owns `EpcsaftBlock`, stream adapters for WaterTAP MCAS,
IDAES Generic and PrOMMiS MSContactor, `get_coupled_cyipopt_solver`
and CI against IDAES, WaterTAP, PrOMMiS and `reaktoro-pse`.

When available, the private repository is checked out at `validation/` inside
the Engine checkout. Validation paths below are relative to that private
repository.

The Engine ships its native Pyomo/IDAES adapter, `libepcsaft_asl.so`, in the
non-editable Engine wheel. Its neutral functions transport shared Helmholtz
pressure derivatives. The analysis in `benchmarks/2026-idaes-asl-adapter/README.md`
owns that qualification. Its equilibrium functions transport E5 phase-component amounts and the system enthalpy
with exact first/second temperature, pressure, feed and active EOS-parameter actions on a declared two-liquid or liquid-vapor branch,
or on one liquid beside declared-present pure solids, whose amounts they also return. With a present solid the amount
values and actions are available. System enthalpy includes each present solid when it carries a caloric record.
The Engine uses the solid record and its dissolution law to complete the neutral dissolved-species combination.
The Khudaida analysis in `benchmarks/2026-khudaida-idaes-settler/README.md` owns
the nonreactive qualification. Its pressure-property function transports pressure-chart
density, total enthalpy and component `ln(phi_i)` with exact first/second
derivatives in `(T, P, w)` and the model's active EOS parameters. The ASL adapter benchmark owns its qualification. It also returns each declared pure solid's saturation
right side `l_s(T, P; theta)`, so a flowsheet writes the solid's saturation row with the
`ln(phi_i)` rows; the flowsheet owns the solid amount and its presence. An explicit affine feed map, supports, reaction
targets and phase-identity criterion are caller inputs, not application
selectors. Each downstream application must qualify its own chemistry, input
chart, nonlinear process chain and operating domain; neither reference qualifies
reactive Lithium by implication.

## Engine responsibilities

The private repository's study index, `index.qmd`, organizes the validation
studies, and its checked analysis authority inventory lives at
`validation/analyses/authority.json` (with ignored `.pse-runs/` scratch and
verified remote `archive/<study>/<run>` tags).

Native dependencies run downward in `ARCHITECTURE.yaml`; the root
[native calculation rule](../../AGENTS.md#native-calculation-rule) owns execution.

| Layer | Owns | Boundary |
|---|---|---|
| core | Common constants, parameter coordinates, numerical policy and diagnostics | Small shared foundations; no phase or application selection |
| Contributions | Ideal-gas and residual Helmholtz terms, including multipoles, association and electrolytes | Preserve thermal correlations, ideal mixing and their derivative dependencies |
| Properties | State evaluation, density closure, reference conversions, EOS-coupled transport and planar interfacial tension | One native calculation; governing definitions determine assembly and derivative chains |
| equilibrium | Specification compilation, continuation, loci, diagrams, stability tests, discovery and solved-state actions | One driver and shared rows for all equilibrium specifications |
| `regression` | Observation composition, weighted fitting and fit diagnostics | Consumes model/equilibrium values and actions; does not implement them again |
| surface | Physical input resolution and admission | Explicit parameters, units, choices and applicability |
| bindings | The Python/native boundary | One extension; follow the [native calculation rule](../../AGENTS.md#native-calculation-rule) |

Equilibrium retains local checks and explicit tangent-plane testing.
The general and prepared pure-fluid entries share one two-density reduction
with the original-start general fallback. Bubble, dew and reactive
specifications share the driver across applications.

### Dependency view and scientific owners

Includes run only downward, in the `ARCHITECTURE.yaml` `layers` order; an arrow
below is an include edge present in the source, and every layer also includes
core. The execution order of one equilibrium solve is a
different view, kept in [ALG-EQUILIBRIUM](../../engine/docs/science/algorithms.md#execution-of-one-solve).

```mermaid
flowchart LR
  S[surface: parameter admission] --> P
  B[bindings and Python] --> S
  B --> R[regression: observations and fits]
  B --> Q[equilibrium: compile, rows, driver, actions]
  B --> P
  R --> Q
  R --> P
  Q --> P[properties: state, density, tapes, packing]
  Q --> C
  P --> C[contributions: Helmholtz terms and correlations]
  C --> K[core: constants, coordinates, policy]
```

Paths are under `engine/native/`. Equations keep their IDs in
[`equations.md`](../../engine/docs/equations.md); each owner below names the
symbol that evaluates them or identifies a planned owner explicitly.

| Question | Owner | Symbols |
|---|---|---|
| Which parameter document is admitted, and with what structure? | `surface/parameter_builder.cpp` | `build_parameters` |
| Which parameter values are admitted for a model? | `properties/helmholtz_model.cpp` | `HelmholtzModel` constructor |
| Segment sigma and diameter, including their temperature dependence | `contributions/helmholtz.hpp` | `segment_sigma`, `segment_diameter` |
| Residual and ideal Helmholtz terms | `contributions/` | `helmholtz.hpp`, `association.hpp`, `electrolyte.hpp`, `born.hpp`, `ideal.hpp` |
| State properties and their derivative tapes | `properties/helmholtz_model.cpp`, `properties/helmholtz_tape.hpp`, `properties/helmholtz_kernels.hpp` | `HelmholtzModel::state`, `HelmholtzTape`, `admitted_segment_geometry` |
| Packing coefficient read by compiled rows | `properties/helmholtz_kernels.hpp`, `properties/helmholtz_model.hpp` | `packing_terms`, `PackingTermsValues` |
| Density closure at T, P, x | `properties/density.cpp` | `solve_density` |
| Specification compilation | `equilibrium/request_compile.cpp` | `compile_problem` |
| Row values, Jacobians and Hessians | `equilibrium/row_evaluation.cpp` | `CompiledSystem::prepare`, `CompiledSystem::jacobian`, `CompiledSystem::hessian` |
| The one equilibrium driver | `equilibrium/gibbs_minimizer.cpp` | `solve_equilibrium`, `try_solve_compiled`, `run_driver` |
| Recovery and branch admission | `equilibrium/phase_boundary.cpp` | `recover_from_source`, `check_density_branches` |
| Equilibrium continuation | `equilibrium/continuation.cpp`, `equilibrium/continuation.hpp` | `continue_equilibrium` |
| Phase diagrams and critical loci (planned in [#473](https://github.com/tannerpolley/epcsaft/issues/473)) | `equilibrium/phase_diagram.cpp`, `equilibrium/critical_loci.cpp` | Diagram builders and critical-line searches |
| Stability testing and phase discovery | `equilibrium/phase_stability.cpp` | `stability_test`, `discover_phases` |
| Solved-state actions | `equilibrium/implicit_sensitivity.cpp` | `sensitivity` |
| Reaction activities of a returned state | `equilibrium/reaction_activities.cpp` | `reaction_activities` |
| Weighted fitting | `regression/fit.cpp` | `fit` |
| Python/native boundary | `bindings/`, `engine/src/epcsaft/` | `module.cpp`; `eos_bindings.cpp`, `equilibrium_bindings.cpp`, `regression_bindings.cpp`, `diagnostics_bindings.cpp`; `asl_adapter.cpp` |

Issue #225's reactive caloric actions, their numerical record and delivered review
are in `benchmarks/2026-reactive-caloric-actions/README.md`.

### Residual, ideal and state responsibilities

Contributions owns the ideal-gas Helmholtz formulation and the individual residual
formulations for hard chains, dispersion, multipoles, association and
electrolytes. [ADR 0015](decisions/0015-wertheim-ion-pair-edges.md) admits
optional ion-pair edges on a fully dissociated reference.
[ADR 0016](decisions/0016-segment-indexed-chain-kernel.md) assigns grouped
and ungrouped chains to one segment kernel.
Residual thermodynamics remains the scientific priority. Ideal thermal correlations
and mixing contain physical information; reference conventions set enthalpy/entropy
and other consistent offsets. Ideal thermodynamics is not a synonym for reference
conventions, and it does not need a separate parallel category.

Properties groups thermodynamic outputs by their governing definitions.

- **Ideal**: quantities derived from the ideal formulation.
- **Residual**: quantities derived from the residual formulation.
- **Total**: assembled physical quantities, including experimental observables,
  where supported. Assembly follows each quantity's governing definition; it is
  not always the arithmetic sum of identically named Ideal and Residual outputs.

Preserve the connected differentiation chain and shared calculations across these
responsibilities. Grouping and naming do not establish implemented availability.

Under [#470](https://github.com/tannerpolley/epcsaft/issues/470), Properties
also owns EOS-state-coupled entropy scaling for dynamic viscosity $\eta$,
thermal conductivity $\lambda$, self and Maxwell–Stefan diffusivities
$D_i,D_{ij}$, and ionic conductivity. Planar density gradient theory (DGT)
uses the same bulk chemical potentials and derivatives for vapor–liquid
and liquid–liquid interfacial tension. Require explicit coefficients and
model provenance. Transport comparisons and the DGT coexistence limits
need their own evidence. Full classical density functional theory belongs
to `epcsaft-dft`.

A caller supplies a parameter bundle once to a reusable mixture. Construction
validates and prepares species/site mappings and genuinely state-independent
quantities. Temperature-dependent parameters, association fractions, density
roots and properties require the state inputs and are evaluated there. Shared
intermediates and useful computed results are reused within the state; retained
mixture preparation must remain valid across changing temperature and composition.

State requests specify temperature, composition and either density or pressure.
A pressure request resolves the declared density branch and reuses that resolved
state. Support both a full bundle and selected properties, computing only the
required dependencies and derivative orders. Full output means supported
properties with explicit unavailability for missing required inputs, not invented
ideal thermal data. Missing ideal calorics must not disable valid residual work.
Python exposes these capabilities; native owners perform the science and reuse.

Contributions and Properties are the layer names; `engine/native/contributions/`
and `engine/native/properties/` implement their dependency boundary under the
same names. Callable names, output
container shape, default evaluation policy and pure-fluid/mixture interface
unification remain bounded design decisions. The plan distinguishes the accepted
Ideal/Residual/Total organization from currently implemented outputs.

**One equilibrium driver is an owner requirement.** It owns the solve lifecycle
for all admitted equilibrium specifications and uses one row assembly and one
thermodynamic implementation. This is stronger than a facade dispatching to
independent equilibrium solvers. Density and association remain lower-level
numerical kernels. Continuation and phase discovery control sequences of
problems and reuse the same equilibrium driver where equilibrium is solved;
their search operations do not duplicate it. The [ADR 0009 amendment](decisions/0009-general-platform-one-driver.md)
defines the Newton attempt inside that driver.
For the eligible fixed-temperature one-component two-density declaration,
the #854 amendment replaces that attempt with its exact log-density
reduction. Properties retains the shared isothermal projection, and the
driver retains starts, full-row publication, branch admission and the
original-start fallback. Complete preparation still owns derivative actions.
Conditional wider arithmetic reports its actual precision and a first-order
log-density error estimate; #860 is the future shared owner of that estimate.

The rule governs equilibrium specifications implemented inside the Engine
(owner decision, 2026-09-16). An external process model, such as an IDAES
`SmoothVLE` flowsheet, may assemble its own phase-equilibrium rows from
Engine-owned single-phase properties (density, caloric properties, component
`ln(phi_i)` and their derivative actions) without becoming a second Engine
driver. The Engine then owns only those properties; the external model owns its
equations, solve and claims, and no Engine equilibrium equation or solver is
copied into it.

The owner requires a single Ipopt driver with exact curvature, including bubble
and dew specifications, with the scoped Newton attempt in the
[ADR 0009 amendment](decisions/0009-general-platform-one-driver.md).
This does not certify the current implementation or
promise convergence for every input. Qualify its pinned/free-intensive equations,
derivatives and cost; report a demonstrated limitation for an owner decision
rather than substitute another equilibrium method.

Runtime accepts caller-supplied physical inputs and one documented unit system;
source-parameter validity ranges are the caller's responsibility. Mathematical
input validity and numerical diagnostics remain Engine responsibilities.
Phase counts/types/supports are declared unless the caller explicitly requests
`Discover()`. [ADR 0017](decisions/0017-equilibrium-specifications-and-paths.md)
admits fixed-source reacting, ionic and multiphase TV/UV, open-system and
Donnan specifications and phase-boundary paths. [ADR 0012](decisions/0012-native-tangent-plane-phase-discovery.md)
admits nested free-intensive discovery and opt-in stability tests. Retained
qualification for fixed-T/P testing and discovery covers the stated neutral
and admitted ionic/reacting cases reviewed independently.

An explicit `stability_test(...)` call tests a declared result, including
pinned/free-intensive snapshots at solved T/P with frozen actual standards.
Declared solves, unmonitored continuation, parameter fitting and ASL incur no implicit
trial solves, except the finite trial search a public fixed-T/P flash runs before
neutral recovery after its first run coalesced (owner, 2026-11-03); it refuses
without recovery when no recorded trial descends, which is no global certificate
and can refuse a case recovery would have solved.

[ALG-STABILITY](../../engine/docs/science/algorithms.md#alg-stability)
owns the finite native search through the shared driver. Mechanical/local checks
and limits on global claims remain required. Caller tolerances govern solve
requests; available candidates that miss them retain warnings and achieved
residuals. The required state/property derivative target is directional actions
through third order on admitted smooth branches, with correct implicit chains.

Fitting admits residual-EOS parameters and named source-basis reaction constants
(scalar ln K or stored a/b/c/d), with exact first derivatives, including
finite-addition enthalpy actions for referenced endpoints at fixed temperature;
reference declarations stay fixed. Referenced free-temperature finite-addition
endpoints consume the same H owner at each solved temperature; driven-T/P
apparent isobaric heat-capacity fitting consumes mixed thermal H actions.
The reaction-constant fitting notebook in `fits/2026-reaction-constant-fitting/notebook.qmd`
retains the manufactured first-derivative and recovery comparisons; it makes
no application or physical-validation claim. Concrete input forms and
outstanding qualification are recorded in the owning GitHub issues.

Declared PH/PS specifications, including charged and source-referenced reacting ones, use extensive caloric balances and exact
controls/actions in the existing driver. Declared neutral UV reuses the volume and caloric rows with both T/P free and complete smooth ideal records. Caloric properties/actions
consumed by MEA and the absorber remain current requirements. Fitting uses
density, total molar isobaric heat capacity with fixed thermochemistry,
finite-addition enthalpy with fixed ideal-gas records and declared reference
states, and phase observations. Public state units
follow SI molar conventions; composition actions use explicit zero-sum
directions. Owning GitHub issues record precise implementation inputs and
remaining work.

### Accepted cross-cutting scientific requirements

- Callers supply species, parameters and physical configuration. The Engine
  validates mathematics and reports numerical failure; it neither guesses inputs
  nor polices source-published fit ranges.
- Public state quantities use K, Pa, mol, m³, mol/m³, J/mol and J/(mol·K), with
  dimensionless mole fractions. Source-unit and reaction-convention conversions
  are explicit and never silently reinterpret parameter records.
- The single Ipopt driver uses exact curvature for admitted TP, bubble/dew and
  vapor-fraction specifications at fixed T or P, with the scoped Newton attempt
  in the [ADR 0009 amendment](decisions/0009-general-platform-one-driver.md). Phase fractions and absolute
  phase amounts are distinct. PH/PS and declared nonreacting UV use the same driver; explicit native
  fixed-T/P discovery has retained numerical qualification on the stated cases.

- Requests declare phase counts, types and supports or explicitly select
  discovery. Discover at initialization, then reuse its declared topology where
  that reuse is qualified. The retained 100 mol neutral case keeps its split from cold and reused starts. Native finite searches admit charge-neutral trials and conserved
  donor splits with estimated uncertainty; they supply no global certificate.
  Mechanical and local checks remain available; a declared result implies no
  unperformed search. [ADR 0012](decisions/0012-native-tangent-plane-phase-discovery.md)
  records the adopted choices, not numerical support.

- Charged trial supports in explicit testing/discovery count at every density
  under a bulk permittivity form with the vacuum limit: Schreckenberg
  `DensityTemperature` or Rueben `DipolarPerturbation` (full EOS §6.2/§6.4).
  Density-independent `IonSuppression` and `ComponentMixing` describe
  condensed-phase electrolyte terms: a charged trial point counts only at a
  stable density root of its own composition on the liquid side of that
  composition's loop (#423 classification, ADR 0012 #568 addendum). Vapor-side,
  loop-less and off-root points are unavailable with the cause "charged trial
  outside the condensed domain of density-independent permittivity". Neutral
  trials and declared calculations are unchanged. The retained solvent-only
  gas-density descent lies on a sole root without a loop and stays refused; its
  numerical operands remain available. Admission establishes neither physical
  validation nor global stability. No density cutoff, new tolerance or
  optimizer-success filter is introduced.
- Caller tolerances govern solve requests. Return finite candidates with achieved
  residuals and explicit unmet-tolerance warnings; return named absence and
  diagnostics when no finite candidate exists.
- Reaction conventions require explicit stoichiometry, standard concentration or
  molality, solvent basis and ionic gauge where applicable. Native `K(T)` uses
  `ln K = a + b/T + c ln(T/Tref) + dT` with explicit `Tref`; inconsistent supplied
  thermochemistry and `K(T)` remain an error rather than a hidden preference.
- Native calorics use caller-supplied references and supported polynomial,
  Shomate, NASA7, NASA9, DIPPR107, Planck–Einstein and RMG Wilhoit forms.
  Preserve source-owned piecewise endpoints, reject gaps or ambiguous overlaps,
  never smooth discontinuities or integrate an anchor through a gap, and require
  inputs only for consuming outputs.
- General directional actions cover admitted smooth observables through third
  order in composition, density, temperature, pressure and active parameters.
  Composition directions are caller-supplied and zero-sum; singular actions do
  not erase valid central values or other available actions.
- Built-in regression observations cover density, total molar isobaric heat
  capacity at fixed T/P/composition and branch, finite-addition enthalpy between
  two declared equilibrium states with an explicit feed state, direct
  source-basis ln K at fixed T for a named reaction, saturation/bubble/dew
  pressure or temperature, phase compositions, phase fractions and
  phase-component amount ratios. Fit residual-EOS parameters and named reaction
  constants, retain failed-trial causes, include complete
  implicit prediction Jacobians, distinguish absolute uncertainty from relative
  weights, and condition covariance claims on rank, bounds and stated assumptions.

### Electrolyte fitting quantities

The shared active `ParameterRecord<Scalar>` includes Born, Debye-Huckel and
packing diameters (Angstrom) and ion suppression (dimensionless charged slots).
Properties owns the exact pressure-closed fugacity/permittivity columns,
analytic solvent-limit references and electrolyte contractions. Parameter regression
owns five observations, the dependent hydration chart, unweighted final checks
and local SVD/covariance diagnostics; [ALG-FIT](../../engine/docs/science/algorithms.md#alg-fit)
owns execution doctrine. `CoordinateTarget` means one physical family and its
component or reciprocal-pair indices with a proportional coefficient, defined
by [the affine parameter map](../../engine/docs/equations.md#affine_parameter_coordinate_map).
`HydrationHold` means a single-ion solvation equality
with a dependent Born diameter. `ObservationEvaluator` means the shared native
point evaluator with caller-selected rows and exact columns. `MinimaxRequest`
means a scaled epigraph estimation problem with declared max/mean guards;
`MinimaxResult` means its local point, feasibility, multipliers and KKT diagnostics.
`MinimaxRow` labels a target/max/slack-link/mean inequality in the units defined
by [ALG-FIT](../../engine/docs/science/algorithms.md#alg-fit). These use the same
thermodynamic, coordinate, check and candidate owners as least squares.

The electrolyte parameter-gradient analysis in `benchmarks/2026-electrolyte-parameter-gradients/README.md`
retains installed-wheel numerical verification at 298.15 K, 1 bar and the
declared Figiel solvent/salt selections. This is no physical validation,
#209 refit, packet adoption or mixed-salt qualification. Methanol and ethanol
are separate solvent selections; the packet has no ethanol-methanol pair.

## How the setup evolves

1. Identify the physical question, requested observable, domain and existing owner.
2. Apply the current leaf issue's reuse decision and adoption gate. Inspect
   current and superseded owners/evidence, preserve justified behavior, and
   separate unresolved scientific decisions from specified implementation.
   Resolve the method/coordinate/domain questions and smallest falsifier before
   dependent coding; independent in-scope mapping work may proceed.
3. Change the smallest complete scientific slice, including required documentation
   and numerical evidence; preserve the one-driver and ownership requirements.
4. Review agreement and limitations, then update the owning issue and retained
   evidence against the actual code and installed wheel. Application acceptance
   remains distinct.

New capability must earn its equations, inputs, ownership and evidence.
Runtime line-ceiling enforcement is paused (see [code budgets](code-budgets.md)).
Follow the [coding standards](../../CODING_STANDARDS.md#budgets) by preferring
clean in-place rewrites and consolidation and avoiding layered band-aid fixes.
General-platform ambition does not authorize speculative frameworks.

Superseded setup documents, stage briefs and agent execution instructions live
only in Git history. Keep current decisions and scientifically useful evidence
with their owners. Consult old records only for an identified provenance or
recovery question. Historical stage completion is never current acceptance.

## Authority

| Subject | Sole owner |
|---|---|
| Equation definitions, stable equation IDs and source locators | [equations.md](../../engine/docs/equations.md); generated `equations_registry.yaml` is an index |
| EOS symbols, units, conventions and source validity | [full-eos.md](../../engine/docs/science/full-eos.md) |
| Equilibrium formulation and specification admission | [formulation.md](../../engine/docs/equilibrium/formulation.md) |
| Algorithms, derivative orders, initialization, termination and failures | [algorithms.md](../../engine/docs/science/algorithms.md) |
| Parameter regression observation and fit meaning | [parameter regression formulation](../../engine/docs/regression/science/pure-saturation-regression.md) and [reproduction classes](../../engine/docs/regression/science/literature-reproduction-contract.md) |
| Current implementation plan, prerequisites and acceptance | GitHub issues ([ADR 0010](decisions/0010-github-issue-roadmap-authority.md)) |
| Current code owners and required scientific evidence | This scientific context, canonical Engine documents, tests, analyses and dated reviews |
| Project structure: components, Engine layers, path ownership and file roles | `ARCHITECTURE.yaml` (`project_map`), resolved by `tools/project-map.py` |
| Runtime implementation and executable topology | `engine/native/`, `engine/src/epcsaft/`, `ARCHITECTURE.yaml` |
| Accepted decisions | [decisions/](decisions/README.md), sole sequence |
| Reusable source packets and source applicability | `data/packets/`, `data/docs/packet-contract.md` |
| Numerical claims and retained evidence | `engine/tests/`, studies in the private validation repository, dated reviews |
| Numerical policy values | `engine/native/core/numerical_policy.hpp`; algorithm requirements explain their meaning |
| Runtime source-size budgets (paused) | `ARCHITECTURE.yaml:code_budgets`; [counting and status](code-budgets.md) |
| Execution and check selection | root `AGENTS.md`, `tools/check-affected.sh` |

Mathematics defines required behavior. Code records actual behavior. Evidence
supports bounded claims about their agreement and physical adequacy. Neither
an architecture scan nor a successful solve proves model validity.

## Review rules

Reviewers apply these to every readiness and delivered review:

- **Falsifier tolerance.** A falsifier's tolerance is at least as tight as the
  claim it protects (a 1e-12 state-preservation claim needs a 1e-12 check, not
  an existing 1e-6 composition test).
- **Evaluation point.** Evidence is evaluated at the point the claim concerns:
  a solved-endpoint claim uses the Jacobian at the solved coordinates, not a
  generic-point rank; a returned-state claim compares returned states.
- **Causal claims.** "Caused by" needs an isolating comparison (one variable
  changed, the other inputs and the wheel identified). Otherwise report the
  difference and its conditions.
- **Numbers in prose** come from retained data or are computed inline from it.
- **Speed.** The owner's no-slowdown rule for ionic LLE and the MEA flash is
  judged on work counts (iterations, evaluations, Hessians); paired wall time is
  supporting evidence with its spread.

## Vocabulary and conventions

Project vocabulary: [GLOSSARY.md](../../GLOSSARY.md).

Use bubble, dew, saturation and flash as mathematical specifications or data
constructors. Shared solvers must not select physics by an application or paper
name. All equilibrium specifications use the one driver described above; lower-level
kernels and search controllers retain their distinct mathematical roles.
[ADR 0011](decisions/0011-optional-dipole-dipole-term.md) and
[ADR 0014](decisions/0014-optional-quadrupole-quadrupole-term.md) admit the
optional dipole and quadrupole residuals and their combined model with
$a^{\mu Q}$ in the [FeOs DQ35 convention](https://github.com/tannerpolley/epcsaft/issues/466#issuecomment-7667170205).
Only neutral models admit this combination. The optional second-order
QQ and DQ pair corrections are empirical. The [FeOs witness rows](../../engine/tests/cases/polar-mixtures/results/reference.csv)
test code agreement. Dipolar relative permittivity remains a distinct input and
equation. Under [#466](https://github.com/tannerpolley/epcsaft/issues/466),
sPC-SAFT, Crossover PC-SAFT, SAFT-VR Mie, PCIP-SAFT and Q-PC-SAFT each
remain deferred until a discriminating experimental dataset and matched
parameter packet support the variant.

Pathway-weighted association (Hong et al. 2027) is a site declaration, not a
species rule: declared sites form two blocks weighted by $w$ and $1-w$, a
symmetric reactive site may carry the $\omega_2=1-X$ correction, and a pair may
blend its $k_{ij}$ with a complement law. $w$ is a logistic function of
loading and temperature, so one Helmholtz energy holds across states and every
derivative carries $\partial w/\partial n$ and $\partial w/\partial T$. Zero
slopes give the fixed pathway weight: not one fluid model across states. Which
reactive-partner site bonds the reactive sites, and any adopted parameters,
belong to the application. [Full EOS §5](../../engine/docs/science/full-eos.md#5-association)
owns the declaration.


`DensityDiagnostics` means a bounded fixed-temperature/composition report of
pressure crossings, spinodals ($P_\rho=0$), declared connected cells and
finite-evaluation brackets; [ALG-DENSITY](../../engine/docs/science/algorithms.md#alg-density)
owns these operations. `DensityDiagnosticPoint` records SI density, packing,
pressure and slope only for available evaluations; `cause` marks unavailable
samples. Root brackets carry pressure residual in Pa or spinodal slope divided
by $RT$. For `finite_domain`, only density bounds, stopping cause and
availability cause are defined; `evaluation_order` names the consumed request.
`DensityDiagnosticBracket` retains the original declared-cell bounds and its
two pressure residuals in Pa. Its count excludes adaptive discoveries. These
quantities do not assert complete root enumeration or physical validation.

Declared equilibrium starts means caller-supplied initial physical guesses or full
compiled coordinates for one unchanged thermodynamic problem (ALG-EQUILIBRIUM).
`EquilibriumStart` carries those guesses; `EquilibriumWorkLimits` bounds attempts,
optimizer iterations and elapsed seconds; `EquilibriumStartsResult` records ordered
attempts, residual-bearing results, initialization causes, consumed work and the
first admitted index. `DriverLimits` passes the remaining work into the existing
Ipopt driver and the start's seed sub-solves. An empty or partial start uses the
cold start of `solve_equilibrium`; limits bound the work and never choose the start (#350). These names describe inputs, quantities and operations, not new
thermodynamic models.

## Implementation completion order

Completion order follows [ADR 0010](decisions/0010-github-issue-roadmap-authority.md); milestone numbering expresses
delivery priority, not an additional scientific dependency.
Finish and verify each prerequisite's current agreed scope before dependent
implementation. System-pressure reacting TV/UV remains deferred. Certified
TPD v1 follows the global search and comes last in #472.
Later integration defects reopen the affected earlier issue. Design readiness is
scoped to the affected slice; the leaf issue owns its gates and execution plan.
Infrastructure needed to execute checks is a prerequisite. Existing higher
layers may be used to verify a lower layer without claiming their own completion.

## Source/data adoption

source/data adoption: zotero
