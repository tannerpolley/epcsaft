---
status: accepted
date: 2026-12-16
---

# Rust native Engine succession

Kind: computational-architecture

## Choice and basis

Develop the Rust candidate in an in-tree Cargo workspace at `engine/rust/`.
Keep the shipped Meson/nanobind C++ Engine authoritative until the atomic
Stage 4 cutover. During migration its only role for the candidate is to
evaluate identical inputs as a temporary differential oracle. Rust must never
call it to supply missing physics. Staged comparisons isolate numerical drift
that a one-shot replacement could obscure. Permanent implementations would
give the same calculation two owners.

[#610](https://github.com/tannerpolley/epcsaft/issues/610) owns sequencing.
The [scientific owner map](../CONTEXT.md#authority) and
[equations](../../../engine/docs/equations.md) retain their authority.

## Native ownership and dependencies

Preserve the [accepted decisions](README.md) and their amendments, including
explicit admission (0003), one equilibrium driver with bounded recoveries
(0009), multipoles (0011 and 0014), search and stability scope (0012), solids
and hydrates (0013), dissociated-reference pairing (0015), segment and charge
graphs (0016), specifications and paths (0017), response and charging (0018),
and brine kernels and derivative limits (0019).

Keep defaults, typed refusals, identities, SI units, standard states, supported
charts, coordinate order and packet fingerprints. Species names, applications,
papers and sources never select physics. Centralize physical constants in
`physical_constants` and numerical criteria in `numerical_policy`. Differentially
check the latter against the authoritative C++ `core/numerical_policy.hpp`,
preserving criterion names, order, categories, sources, derivations, units and
caller overrides. Introduce no new scientific acceptance limits.

Python declares inputs and reads results. The [native calculation rule](../../../AGENTS.md#native-calculation-rule)
retains the process-level IDAES/Pyomo ASL exception and permits finite
differences only to verify exact derivatives. Keep the ASL library independent
of Python. On Linux link `libepcsaft_asl.so` with `-z nodelete` for unload
safety and verify `NODELETE` in the installed ELF dynamic flags.

## Exact derivatives and solver boundaries

Follow [ALG-ACTIONS](../../../engine/docs/science/algorithms.md#alg-actions).
Monomorphize tape-free kernels over fixed-size labelled `Jet<B, N>` values.
Third-order outputs can require energy contractions through E5. Evaluate only
requested directions, differentiate inner solves implicitly and preserve
unavailable orders. Keep core free of unsafe code and foreign links. For wider
refinement use an in-tree or vetted pure-Rust software extended binary float
as `B`, including elementary functions and a wider residual product before
checked narrowing. Never substitute binary64 for wider evaluation.

Under [ALG-EQUILIBRIUM](../../../engine/docs/science/algorithms.md#alg-equilibrium),
each mathematical row has one owner. Share a re-entrant `NlpBackend` with
backend-neutral callbacks and per-solve state. Equilibrium requires `Exact`
with no limited-memory fallback. Minimax and Pareto estimation may request
`LimitedMemory`. Stages 0–2 need no NLP dependency. Under the 2026-12-16
decision, Stage 3 qualifies `PounceBackend` directly against the retiring C++
Engine differential oracle. Use pure-Rust `pounce-rs` 0.20.0
(`jkitchin/pounce`, EPL-2.0) behind the solver-neutral `NlpBackend` without
a temporary C++ Ipopt FFI bridge.

In `pounce-rs` 0.20.0, restoration emits no `UserIterate` callbacks.
The inner restoration IPM forwards the public `DebugHook` at
`Checkpoint::IterStart`, where the adapter reads primal `x`, active relaxed
lower bounds and reduced bound multipliers and maps them to original variable
order without consulting ambient thread-local storage or mutating solver state.

In both normal and restoration modes observe the primal iterate and active
relaxed lower-bound slack in original variables. Use that base to enforce
`EQUILIBRIUM_AMOUNT_STEP_RETENTION` for changed free amounts. Backtrack on
refused trials, stop with a distinct cause on missing required slack and
disable watchdog rollback in both modes on every backend.

## Verification and limits

Match structure, units, support, branch, availability and classified cause
before comparing values. Require strict `1e-12` relative parity at every order
for each finite smooth component or action. Use the larger absolute magnitude
as scale, with predeclared physical scales in row units for expected zeros and
rounding-level rows. Require bit identity for guaranteed copies and unchanged
paths. At nonsmooth boundaries compare classifications, ties, admissibility,
one-sided limits and retained valid results.

An E4–E5 numerical miss may pass separately as rounding noise. For the
same state and mapped row, independently bound each implementation's change
by component relabeling or wider replay under a predeclared symmetric procedure.
Require two finite estimates in row units and a discrepancy no larger than
their sum. Retain both estimates and evidence, and report these passes
separately from strict passes. Missing evidence, larger discrepancies and
structural or status mismatches block qualification.

On 2026-12-16 the owner extended this separate category to diagnosed
lower-order binary64 cancellation. Strict parity at `limit = 1e-12 * scale`
remains mandatory by default. After a strict miss, only a predeclared,
diagnosed witness with a live `WiderFloat` replay of the same state, branch
and observable can pass as bounded rounding. Compute a finite, positive
budget of 32 binary64 epsilons times the sum of absolute wider endpoint
contributions in row units before subtraction, independently of either
binary64 result. Include composition weights, reference corrections and
unit conversions. Retain the wider value and both finite absolute errors
`est_cpp = |cpp - wider|` and `est_rust = |rust - wider|`. Require
`max(est_cpp, est_rust) > limit`, `est_cpp <= budget`,
`est_rust <= budget` and `|cpp - rust| <= est_cpp + est_rust`.
Stage 2 applies this rule only to aqueous mixing enthalpy, excess Gibbs
energy, relative apparent enthalpy, the Sechenov coefficient and the two
osmotic temperature actions. Report these passes separately.

For paired timing replay, liquid pressure has a predeclared physical scale
from `P = rho RT - RT F_V`. After a strict miss require the difference to
fit within 100 binary64 epsilons of the smaller ideal pressure across the
two images. This benchmark budget is tighter than `1e-12 * rho RT`. Report
each such row, scale, difference and bound separately. Same-image controls,
vapor pressure and all other quantities retain the strict test.

Both implementations can share errors. Require applicable analytic identities,
independent references and derivative witnesses alongside full differential
checks. Preserve computed values and causes on misses. Under
[ALG-TERMINATION](../../../engine/docs/science/algorithms.md#alg-termination),
finite searches cannot certify global stability and solver return codes alone
cannot establish physical infeasibility.

## Cutover and retirement

Require installed pure-Rust, zero-Fortran wheels on Linux, macOS and Windows,
the full Engine Python and ASL suites, real downstream `epcsaft-pse`
full-dependency tests, `epcsaft-validation` replays and the `time-key-solves`
work-count and wall-clock no-slowdown gates.

After full qualification, retain the final comparison with input and artifact
identities and a reproducible final C++ revision in Git. Switch implementation,
packaging and gates together in Stage 4. Remove the C++ runtime, obsolete Meson
builds, caches and dependencies, and migration-only adapters and oracle paths.
Keep independent Rust and consumer tests. Ship one Rust owner with no fallback
wheel, parallel extension, runtime selector or long-lived migration branch.
Rollback uses the prior qualified release.

## Cutover evidence, 21 December 2026

The annotated non-release tag `engine-cpp-final` identifies the Stage 4D
cutover base `0c707ccb13c3b8fee9b5277e6d104c4872b834d1`. The
[pre-deletion qualification record](../reviews/rust-engine-cutover-2026-12-21.md)
preserves the incumbent and candidate identities, comparisons, exceptions
and replay coverage. Rollback remains the preceding qualified release.
