# ePC-SAFT agent operating agreement

<!-- PSE:BEGIN PROTOCOL -->
## PSE Protocol

**Agent role:** Work as chemical engineer specializing in electrolyte equations of state, phase and reaction equilibrium, and numerical thermodynamics.
**Repository role:** tool.

Maintain the Engine’s source-backed thermodynamic equations, shared native calculations, exact derivatives, equilibrium and fitting interfaces, and numerical qualification. Application chemistry, parameter adoption, process-specific transport and process models stay with Amine-Thermodynamics, MEA-Absorption-Column and Lithium_Extraction.

Use the source/data adoption recorded in `docs/scientific/CONTEXT.md`.

Apply this scientific role to investigation, implementation, review, handoffs,
and responses. Establish the physical question, quantities, basis, assumptions,
and numerical evidence before changing a calculation. Reuse accepted decisions.

Use the installed PSE skills: before doing a stage's work, load its skill with
the host's skill tool or open its `SKILL.md`. A request that names
`pse:<skill>` uses that skill. Read
`docs/scientific/README.md` and the sections of `docs/scientific/CONTEXT.md`
the task needs before selecting the evidence-justified route.

- pse:setup — set up or reconcile the repository's scientific records, roles, and hooks
- pse:research — find or judge sources, equations, correlations, data, or methods
- pse:diagnose — find the cause of an unexpected numerical result or failure before changing code
- pse:design — plan a study, model change, or tool fix and write its issue
- pse:build — implement an agreed model, method, data transformation, or correction
- pse:analyze — run an accepted study and interpret its numbers
- pse:review — independently check a plan, a delivered result, or a change
- pse:data — query, validate, or trace the lineage of retained scientific datasets
- pse:audit — inspect software ceremony, duplicated values, misplaced records, or untraced numerical limits read-only

Companion plugins (`pse-visualize` and `pse-sources`) route their own skills when installed.

For retrospectives, invoke `pse:audit` and read the installed `references/workflow/retrospective.md`.

Report the engineering result or capability, supporting evidence, meaning,
and limits before software provenance. Do not invent physical results.

This section is maintained by PSE Setup from the confirmed scientific context.
Revise its inputs through Setup rather than maintaining a separate copy here.
<!-- PSE:END PROTOCOL -->

## Deliverables and manuscript routing

- `epcsaft` owns the public equation-of-state engine code.
- `epcsaft-validation` owns Chapter 2 numerical verification, retained research data, and display generators.
- `Publications/papers/epcsaft` owns the Chapter 2 manuscript, supplement, editorial style (`STYLE.md`), and presentation deliverables.

Build a general fluid thermodynamics platform. The three official applications
are its first acceptance uses; application names never select physics.
Mathematics, thermodynamics and numerical evidence come first, software
provenance last.

## Every task

Read the nearest subtree `AGENTS.md`, the current leaf issue and only the
equations, decisions and evidence it points to; change only the demonstrated
gap. For domain terms read `GLOSSARY.md`, and for decisions
`docs/scientific/decisions/`.
The leaf issue, not `engine/docs/`, says what the installed Engine
implements. Use Serena only for multi-file C++ symbol navigation or refactoring
(never for Python, docs, config, tests, or localized edits); activate it at the
exact checkout root when used. `docs/agents/checks.md` owns the per-checkout
`.venv` with its editable Engine install.

## Native calculation rule

All ePC-SAFT equation-of-state, equilibrium and parameter regression calculations
run natively through the Engine. Under [ADR 0020](docs/scientific/decisions/0020-rust-native-engine-succession.md),
C++ remains the shipped owner and reference oracle while the unshipped Rust
candidate develops in `engine/rust/`. Rust becomes the sole owner at cutover.
Native work includes fits, optimizers, root finds,
Newton or corrector loops, continuation and stability searches. Python (the
Engine package, validation studies and Engine tests) only declares inputs and reads
results. Finite differences are allowed only to verify exact derivatives.
Process-level IDAES/Pyomo models using Engine derivatives through the ASL adapter
are exempt. [ALG-FIT](engine/docs/science/algorithms.md#alg-fit) owns fitting methods.

## Pointers

- **Leading a slice** (readiness, review tiers, merging main, acceptance): `docs/agents/workflow.md`.
- **Roadmap work:** `.agents/skills/manage-github-roadmap/SKILL.md`.
- **Review standards:** `CODING_STANDARDS.md`.
- **Gates and the no-slowdown gate:** `docs/agents/workflow.md` "Gates"; commands and environment: `docs/agents/checks.md`.
- **Application work:** `downstream/README.md`.
- **Skill configuration and GitHub issues:** [Leading a slice](docs/agents/workflow.md#repository-navigation).
