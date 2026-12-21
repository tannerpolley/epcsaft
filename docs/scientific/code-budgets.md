# Engine code budgets

**Paused (owner decision, 2026-12-08; [#464](https://github.com/tannerpolley/epcsaft/issues/464)).**
Runtime line ceilings are paused for readiness and acceptance. Run
`python3 tools/diffstat.py --budgets` manually to display each count, ceiling
and band. The single numeric table is `ARCHITECTURE.yaml:code_budgets`.

Active review follows [Coding standards](../../CODING_STANDARDS.md#budgets).
Prefer clean in-place rewrites and consolidation, and avoid layering band-aid
patches over broken or awkward code. Duplication constraints and required
numerical evidence still apply.

## Counting and scope

The runtime scope comprises the seven numerical and binding crates under
`engine/rust/crates/` and the Python implementation in `engine/src/epcsaft/`.
The `epcsaft-architecture` checker is tooling. The `_core.pyi` interface is
checked against the installed extension by `tools/check-engine-architecture.py`.
Tests, documentation, source data, build outputs and third-party dependencies
are outside the runtime budget. None may hide runtime logic.

Use `tools/diffstat.py` for the current counting rules. Compare layers and the
total separately. Source size is a review aid and cannot establish scientific
complexity or rule out duplicated calculations.

## History

Past ceiling changes and their allowances are recorded in the owning issue
bodies and in `git log -p -- ARCHITECTURE.yaml`.

## Duplication constraints

One common Helmholtz definition supplies properties and their derivatives.
Association elimination, density closure, reference transformations, equilibrium
row assembly and physical-input resolution each retain their accountable owner.
Python maps inputs/outputs; applications supply chemistry and specifications as
data. All equilibrium specifications use one driver; association, density,
fitting and discovery retain their distinct numerical operations using the
shared owners. Existing architecture checks cover known
crate dependencies and restricted calls; size and regex checks cannot establish absence
of semantic duplication. Scientific/code review must inspect the actual calls.
