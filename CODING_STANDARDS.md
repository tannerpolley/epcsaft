# Coding standards

Reviewers apply these judgement calls to every change, and builders meet them
before asking for review. `tools/check-engine-architecture.py` owns mechanical
checks for layers, trace payloads and policy entries. Runtime line-ceiling
enforcement is paused (see [code budgets](docs/scientific/code-budgets.md)).
`AGENTS.md` owns the [native calculation rule](AGENTS.md#native-calculation-rule).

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
- Expensive installed-wheel replays belong in the private validation repository.

## Engine runtime shape

- `engine/` is the sole `epcsaft` runtime. The shipped C++ incumbent has
  one Python build, one Meson graph, one version, one Python-free native
  shared library and one extension. ASL is
  the only shipped consumer of a private archive from the same PIC objects;
  uninstalled executables registered as Meson tests may link it to reach hidden
  symbols. Follow `ARCHITECTURE.yaml`
  dependency direction.
- [ADR 0020](docs/scientific/decisions/0020-rust-native-engine-succession.md)
  permits an unshipped Cargo workspace at `engine/rust/` during migration.
  At cutover Rust replaces C++ atomically as the sole shipped owner.
- Compatibility imports, alternate package identities, hidden physical defaults
  and a public C++ ABI each need an approved scope change and a real external
  consumer.
- The repository has no nested repositories or submodules; `downstream/` clones
  stay untracked. Runtime and tests resolve inputs explicitly. Copied Data fixtures are bound to
  their packet lock, and each materialization retains the packet fingerprint and
  exact file hashes. Analysis reproductions exercise the installed wheel through
  public interfaces.

## Budgets

Builders should rewrite and consolidate code cleanly in place and avoid
layering band-aid fixes over broken or awkward code. Reviewers apply the same
standard. The [paused code-budget policy](docs/scientific/code-budgets.md) retains
the counting rules, and `ARCHITECTURE.yaml:code_budgets` retains the ceilings.

## Documentation

A change updates the authoritative docs it affects in the same commit and
removes the instructions it supersedes.
