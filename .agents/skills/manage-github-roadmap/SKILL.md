---
name: manage-github-roadmap
description: Manage the issue-backed roadmap, readiness, dependencies, slices and handoffs.
---

# Manage the GitHub roadmap

[ADR 0010](../../../docs/scientific/decisions/0010-github-issue-roadmap-authority.md)
gives GitHub issues the plans, scope, acceptance, prerequisites and execution status.

## Before work

Read the complete current issue body, relevant comments, native parent and
`Blocked by` relationships. Read linked repository evidence. The issue body
holds the accepted plan, including any accepted amendments. Confirm the change,
its evidence and prerequisites before implementing. Record the accountable
worker in the active task thread. Readiness comes from the accepted plan and
satisfied prerequisites. The lead authorizes execution and integration.

## During work

Keep the issue body current and concise. Put review transcripts and run reports
in comments or retained evidence. Update the body when a proposed change to
scope or acceptance is approved. Keep one accountable body editor.
Use native `Blocked by` and preserve the relationship after delivery.

Use a checklist on an umbrella issue for coordinated slices. Use a native
sub-issue for an independently executable deliverable. Create descriptive
issue titles and capture the plan and acceptance in the body.

## Handoff and completion

Use `Part of #N` in a slice PR for its umbrella checklist. Mark the checklist
item after acceptance and close the umbrella once all items are complete.
Use `Closes #N` for a leaf that the PR completes. Close it only when its
acceptance is supported. Link the delivered revision or PR and the evidence and
limits from the issue. Reopen it if delivery or qualification is invalidated.
On closing an issue, search the current docs for statements that it remains
open and update them.
