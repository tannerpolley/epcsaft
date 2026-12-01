# Coding standards

Reviewers apply these judgement calls to every change, and builders meet them
before asking for review. Mechanical rules are owned by their checks:
`tools/check-engine-architecture.py` (layers, trace payloads, policy entries),
`tools/check-analysis-layout.py` and `tools/check-analysis-declarations.py`
(analysis structure and Engine declarations), `tools/check-notebook-numbers.py`
(hand-typed notebook numbers) and `python3 tools/diffstat.py --budgets` (code
budgets). The [native calculation rule](AGENTS.md#native-calculation-rule) is
owned by `AGENTS.md`.

## Numerical verification

Use Numerical Verification-Driven Development:

- A persistent test falsifies a claim through a value, identity, derivative,
  limit or justified reference case, at a tolerance at least as tight as the
  claim.
- For new and edited numerical comparisons, require finite operands and
  `|a − b| ≤ max(floor, rtol · scale)`. The normalized floor is 1e-12, so
  `floor = 1e-12 · scale` in the observable's unit. Same-Engine equivalence
  uses `rtol = 1e-10` (owner, 2026-10-06). Away from zero, use
  `scale = max(|a|, |b|)`. Use the largest magnitude in either vector only
  when its entries share a unit. For an expected zero or rounding-level value,
  use the observable's natural scale, such as state pressure for a pressure
  residual in Pa, RT for a molar energy difference, R for a molar entropy
  difference, or 1 for a reduced residual. Compare derived quantities that
  amplify cancellation through their solved values. Preserve existing
  declared rules and explicit caller tolerances. Require bit identity for a
  guaranteed copy, such as packet transport, cache reuse or an unchanged
  default path. A tighter tolerance needs a specific claim that requires it.
- Internal layouts, solver labels, call sequences and iteration counts are not
  correctness criteria; evaluation counts and timings are performance evidence
  for equivalent accepted work.
- A refused, unavailable or tolerance-gated result is a diagnosis to pursue,
  never an end state ([ALG-TERMINATION](engine/docs/science/algorithms.md)).
- A scientific change updates or explicitly revalidates its mathematics,
  algorithms, code and numerical evidence together; code behavior cannot
  redefine accepted doctrine.

## Stages and outcomes

- A stage, outcome or availability is one named value with one owner that
  decides every transition.
- New code never encodes one as a combination of flags, an absent value, a
  sentinel number or a label compared as text. Produce a user-visible label
  from the named value in one place.
- Not requested, unavailable and refused are different values.
- Convert an existing lifecycle when its owner changes for another reason.
  Numerical loops are exempt: their order of operations is numerical behavior.

## Checks, helpers and failures

- Admit each input once, at the boundary no caller can skip: native problem
  compilation owns declaration admission; the Helmholtz model constructor owns
  parameter admission. Python owns names, shapes and document structure.
- Past that boundary, do not re-test admitted data; check only what depends on
  the state.
- Return expected outcomes rather than throwing them. Exceptions cross only a
  real boundary (Ipopt callbacks, C callbacks, the Python boundary, a foreign
  library); a handler never replaces a cause. The density search's own fallback
  stays.
- Write a function with one caller at its use unless it names an equation or a
  documented method step.
- A result member has a writer and a reader, or it does not exist.

## Evidence

- Keep one independent witness on every Engine PR for each property or
  equilibrium category on each system class the Engine admits. Additional
  cases may run on changes to the code they verify or in release qualification.
  Keep a representative application check on PRs and run the remaining
  application checks in release qualification. Keep a case on PRs when it is
  the sole check of a general mechanism.
- Homogeneous numerical rows are retained once in CSV/TSV; JSON stays compact
  and carries diagnostics, provenance, failures and claim limits.
- Retained evidence applies to its stated inputs, domain and inspected snapshot.
- Expensive installed-wheel replays belong in `analyses/`.

## Engine runtime shape

- `engine/` is the sole `epcsaft` runtime: one Python build, one Meson graph,
  one version, one Python-free native shared library and one extension. ASL is
  the only shipped consumer of a private archive from the same PIC objects;
  uninstalled executables registered as Meson tests may link it to reach hidden
  symbols. Follow `ARCHITECTURE.yaml`
  dependency direction.
- Compatibility imports, alternate package identities, hidden physical defaults
  and a public C++ ABI each need an approved scope change and a real external
  consumer.
- The repository has no nested repositories or submodules; `downstream/` clones
  stay untracked. Runtime and tests resolve inputs explicitly. Copied Data fixtures are bound to
  their packet lock, and each materialization retains the packet fingerprint and
  exact file hashes. Analysis reproductions exercise the installed wheel through
  public interfaces.

## Budgets

A change stays within its issue's line allowance. `ARCHITECTURE.yaml:code_budgets`
owns the numbers and [code budgets](docs/scientific/code-budgets.md) the counting,
the band and when a ceiling is raised or lowered.

## Documentation

A change updates the authoritative docs it affects in the same commit and
removes the instructions it supersedes.
