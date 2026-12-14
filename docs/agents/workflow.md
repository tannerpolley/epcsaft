# Leading a slice

One accountable lead owns each slice. Assign one writer per file.

## Repository navigation

Use [GLOSSARY.md](../../GLOSSARY.md) for domain terms and the [scientific map](../scientific/CONTEXT.md)
and [decisions](../scientific/decisions/README.md) for accepted boundaries.
Issues live at [tannerpolley/epcsaft](https://github.com/tannerpolley/epcsaft/issues).
Use the [roadmap skill](../../.agents/skills/manage-github-roadmap/SKILL.md) for issue
readiness, scope and closeout. The issue body is the current plan. A delegated
worker trusts the orchestrator's slice brief and fetches the full issue and
comments only when the brief asks for it or is ambiguous; the lead reads the
issue with comments. GitHub shares issue and PR numbers, so confirm the record
type when a reference is ambiguous.

## Before the build

Separate unresolved scientific choices from specified implementation before
dependent coding. Scope readiness to the slice being built: its equations,
consumed inputs and falsifying checks come before implementation. Runtime
line-ceiling enforcement is paused (see [code budgets](../scientific/code-budgets.md)).
Size a slice to deliver within a few rounds. Track coordinated slices in the umbrella checklist
and use `Part of #N` on their PRs. Give independently executable work a leaf
issue and close it once its acceptance is met. Use the issue body for scope and
readiness and the active task thread for ownership.

**Merge current main once before opening a PR, or when an actual conflict
arises, not at the start of every build round.**

## Builders

A builder is the sole writer in its worktree and starts no subagents, except
that a main `gpt-6.3-astra` builder may use bounded read-only cheap helpers
(`depth=1`, `fork_turns="none"`) as global policy allows. It may
implement and qualify a clear local defect fix of about 20 lines or fewer with an
obvious numerical falsifier. It stops and reports to the lead before an
unresolved scientific choice, a new solver, derivative or method design, or a
scope change. Prefer clean in-place rewrites and consolidation, and avoid
layering band-aid fixes over existing code. Follow the
[coding standards](../../CODING_STANDARDS.md#budgets).
It never loosens a tolerance or adds
per-case epsilons, application selectors or outer retries. When the
orchestrator's brief explicitly authorizes it, a task-branch builder or tester
may push CI-fix commits to its own PR branch. Otherwise it never pushes; it
never opens pull requests, merges or edits issue bodies or labels unless the
brief authorizes that action (comments are fine). It
keeps scratch output and logs under `build/`. A promoted study's producer,
unique inputs and run command live in its validation case.
The [native calculation rule](../../AGENTS.md#native-calculation-rule) applies
to every builder, including study drivers. For performance work, preserve
the requested density branch and physical acceptance before reducing native
work. Check which density-root, reference or derivative calls dominate work
on the affected state before changing them. Run the affected application
acceptance case on the current wheel before claiming the application is blocked. The current main wheel's
key-solve comparison is listed under `numerical_evidence` in the main checkout's
`build/wheels/main-<short-commit>/release.json`.

## Review tiers

- **Small change** (about 20 runtime lines or fewer, no new equation, criterion
  or physical claim): one independent review after the build.
- **Substantive change** (new equations, solvers or derivative behavior):
  readiness review before the build and delivered review after it. More than
  about 20 lines alone does not require readiness review; delivered review stays.
- **Reporting-only fixes** (wording, counts, labels; no numerical change): the
  lead verifies them against the finding without another review round.
- **Localized CI, lint or merge-conflict fixes** after a full review: a delta
  review of the fix only; the prior full review stands
  ([agentic-pse#124](https://github.com/agentic-pse/agentic-pse/issues/124)).

Reviewers apply `CODING_STANDARDS.md`.

## Development method

Use `tools/build-engine.sh` and `tools/native-run` to build the Engine.
`tools/locked-ninja` and the `.venv/bin/ninja` shim enforce the cap from
`tools/build-jobs`.

Develop with `nice -n 10 tools/native-run <program> [case]`, the native test
programs, or small C++ drivers that write CSV. Python declares inputs and reads
results. The runner prepares missing dependencies automatically; native iteration
needs no wheel or binding management. Use one-thread numerical pools only for
timing measurements.

Adapt justified existing native fitting and evaluator logic through the plan's
adoption gate, and implement only observation forms consumed by current scope;
the parameter regression formulation's broader algebra defines meaning rather
than requiring unused nodes.

Before adding a derivative, iteration, or action, name the returned quantity,
numerical step, or diagnostic that uses its result. Run the calculation only
when that consumer needs it (owner, 2026-11-13).

`CODING_STANDARDS.md` owns revalidating the mathematics with a scientific change
and treating a gated result as a diagnosis; run the owning issue's smallest
independent falsifier before acceptance (examples in ALG-TERMINATION
"Verification meaning").

## Gates

A band without a measured or cited origin is a diagnostic, not a gate. Report
gate outcomes as pass, decisive miss, or unresolved; an interval that straddles
the limit is unresolved.

A diagnosed harness or script defect may be fixed and rerun with the fix logged;
reuse results that already passed. Publication gates still apply.

Verify internal Engine changes locally with `tools/native-run`, the native
`*_checks` programs, or a small C++ driver. Keep the issue's numerical acceptance
evidence. GitHub Actions owns the machine-independent merge checks. The lead
runs the local timing checks on the frozen downstream wheel candidate. Compare
prepared Engine environments with verified source and loaded-library identities.
Use the previous qualified batch environment for A and keep it unchanged.

The [CI workflow](../../.github/workflows/ci.yml) owns merge check selection,
including the prose allowlist, and the
[qualification workflow](../../.github/workflows/qualification.yml) owns
release check execution. [Release maintenance](release-maintenance.md) owns
the supported release targets and archive contract.

| Owner | When | Run |
|---|---|---|
| Lead | Lead's batch, when it contains a change to Engine runtime code (`engine/native` or `engine/src`) | `tools/time-key-solves <prepared-A> <prepared-B> --pairs 1 --out build/<dir>` and an A=A control (two workers from A). Exit 0 is the gate. `tools/time-key-solves.md` owns its work-count, value and CPU limits. Falling counts pass and appear as `WORK CHANGE`. Use `--expect-change` only when a slice in the batch declares an intended change in native work. Report the printed A and B counts to the owner alongside the intended change and its slice. Every other count increase the option admits still needs its own explanation. The option preserves the existing value limits, CPU ceilings, and requirements for complete and repeatable evidence. If a batch comparison fails, narrow it down commit by commit using prepared environments for the revisions compared. |
| Lead | Lead's batch, when it contains a change to fit scheduling, caching, optimizer work, observation composition or derivatives, reference computations, equilibrium solve work, or density algorithms | Add `--fit --control <A=A-summary.json>` to the same key-solve command. First run A=A with `--fit` from the previous qualified batch environment to retain the same-host control. `tools/time-key-solves.md` owns the fit limits and measurement boundaries |

Run steps that share a Meson tree sequentially. Publish the downstream wheel
after the applicable checks pass.

Native tests use `MALLOC_PERTURB_=0`; set a nonzero byte to restore
random heap fill.

Work counts are the key-solve gate; `--pairs` above 1 is only for a timing
claim, run back to back with the A=A control and judged against its spread.
Rerun the affected native cases if the merge changed code used by the slice. If the frozen batch candidate changes, check the candidate used for wheel delivery. Reporting-only fixes get focused checks.

F1 and the reacting Cp row run once per environment in the default command. Full fits are explicit
because they repeat residual and Jacobian evaluations across optimizer steps;
input-mapping-only edits use the default command unless they change this work.
The fixed fixture, CPU ceiling and full-fit measurements are owned by the
key-solve command's manual, `tools/fixtures/mea-f1-identity.json` and `tools/fixtures/mea-cp-identity.json`.

## Acceptance

The lead checks reviewer findings against source and evidence; a build,
readiness label or reviewer opinion is not numerical acceptance. When a
capability claim changes, rewrite the issue body's current state and update
repository evidence together.

Fix before a negative disposition (owner decision 2026-09-23): no analysis,
qualification or issue closes on a result that is refused, failed, unavailable,
reference unresolved, tolerance gated or a supported negative until its cause
is diagnosed and a root-cause fix has been attempted and shown impossible, or
the state is shown outside the stated physical domain, with evidence. Reviews
ask whether the outcome could be fixed, not only whether its label is honest.
For a refused, failed or unavailable result, a difference only in its refusal
label goes through the reporting-only tier unless a retry, fallback or other
consumer acts on the label.
Missing accuracy/runtime thresholds are set by the lead from the design's
recommendation, with the threshold's origin named (owner standing delegation,
2026-11-18).

## Closeout

The lead handles routine issue triage, including closing or parking issues and
choosing the next issue.

After each merge, the lead runs `tools/prune-worktrees WORKTREE ...` (owner,
2026-10-20) on each task worktree whose agent task is terminal with no queued
turn and whose pull request is merged or issue closed. Report dirty or active
worktrees and leave them in place. The lead clears `build/` by hand when disk
pressure returns, and archives evidence before removing worktrees. The wrapper uses the shared
`prune-merged-worktrees` command on PATH for merge proofs.
