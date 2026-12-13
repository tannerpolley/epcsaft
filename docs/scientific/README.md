# Scientific records

This is the PSE owner map for the ePC-SAFT monorepo. Start with
[`CONTEXT.md`](CONTEXT.md) for mathematical authority, methods, implementation
and evidence owners. [ADRs](decisions/README.md) retain the sole accepted decision
sequence; editorial style is maintained in
`Publications/docs/scientific/writing/STYLE.md`.
Research documents and dated evidence keep their original source locators and
historical software names; they inform scientific choices but do not replace the
current specifications.

Canonical mathematics and algorithms use Markdown with LaTeX display equations
and plain pseudocode under `engine/docs/`. The equation definitions are edited
once; their YAML index is generated. Optional HTML/PDF views must render the
same source. Manuscripts may use LaTeX and analysis notebooks may use Quarto;
neither becomes a second Engine specification. This is the repository's accepted PSE Markdown layout.

[ADR 0010](decisions/0010-github-issue-roadmap-authority.md) gives GitHub issues the plan, scope and acceptance.
[Dated reviews](reviews/transfer-audit-2026-09-06.md) retain
numerical evidence and inspected limitations; they do not issue current
instructions. Keep a record only while it supports a scientific result,
derivation, accepted decision or diagnosis. Update current scientific owners in
place and remove duplicate progress summaries; Git preserves edit history.

[Code-budget enforcement](code-budgets.md) is paused. The reference retains
the counting rules and `ARCHITECTURE.yaml` owns the ceilings.
Follow the [coding standards](../../CODING_STANDARDS.md#budgets) by preferring
clean in-place rewrites and consolidation and avoiding layered band-aid fixes.

## Scientific scope

The owner adopted these scope changes on 2026-12-12 under
[#465](https://github.com/tannerpolley/epcsaft/issues/465). Admission
defines which models and specifications the Engine may implement. Check
the leaf issue for delivery and the retained comparisons for qualification.

- [ADR 0003](decisions/0003-explicit-parameter-inputs.md) governs explicit
  inputs and which cleared packets may ship.
- [ADR 0011](decisions/0011-optional-dipole-dipole-term.md) and
  [ADR 0014](decisions/0014-optional-quadrupole-quadrupole-term.md)
  admit the neutral DD + QQ + FeOs DQ35 model and optional reciprocal
  second-order QQ and DQ corrections. [Full EOS §4](../../engine/docs/science/full-eos.md#43-combined-neutral-multipoles)
  defines its physical scope.
- [ADR 0015](decisions/0015-wertheim-ion-pair-edges.md) covers ion pairing
  on a dissociated reference. [ADR 0016](decisions/0016-segment-indexed-chain-kernel.md)
  covers the shared segment kernel and the two hydrate comparisons.
- [ADR 0012](decisions/0012-native-tangent-plane-phase-discovery.md) governs
  discovery and stability evidence. [ADR 0013](decisions/0013-pure-solids-one-driver.md)
  covers pure solids and cage hydrates. [ADR 0017](decisions/0017-equilibrium-specifications-and-paths.md)
  covers flash, open-system and membrane specifications and phase-boundary paths.
- [Engine responsibilities](CONTEXT.md#engine-responsibilities) distinguish
  EOS-coupled transport and planar interfacial tension from application
  models and [companion packages](CONTEXT.md#the-project-map).

## Sources

The Zotero collection **ePC-SAFT-Favorites** (`YR8SNI5D`) is the Engine's reading
list, mirrored by the Zotero Companion project `epcsaft-equilibrium`. Start with
`pse-zotero wiki-context epcsaft-equilibrium --query "<terms>" --json` (add
`--global` when the project view is empty) and read exact passages with
`pse-zotero wiki-evidence <KEY> --query "<terms>" --json`. Equation text and
stable IDs stay in [equations.md](../../engine/docs/equations.md); Companion
`implementation_reference` records point to them. Read the source paper through Zotero before designating it a numerical
reference. Citation keys used by the
Engine docs are listed in `engine/docs/latex/cited_keys.txt`.

## Status report

`tools/report` writes `build/report.html` from retained test and key-solve records; the [test-system design](test-system-design.md) defines its one-way flow and
freshness flags.

## Maintaining agreement

`CODING_STANDARDS.md` owns revalidating the mathematics with a scientific
change; record that disposition in the change description.

Run `python3 engine/tools/sync_equation_registry.py` after editing
[definitions](../../engine/docs/equations.md), then `bash tools/check-affected.sh HEAD`
for uncommitted work. The normal checks reject malformed or duplicate equation
IDs, duplicate algorithm IDs, unresolved equation/algorithm references, and a
stale generated index. They cannot prove
scientific agreement: result-level numerical checks and review must falsify
wrong coefficients, derivative chains, bases and stopping claims. Update the
owning issue and retained evidence when a capability changes.
