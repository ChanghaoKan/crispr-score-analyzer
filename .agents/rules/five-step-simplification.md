---
trigger: always_on
description: "Five-step simplification decision framework (question requirements -> delete -> simplify -> accelerate -> automate) for minimizing scope, code, configuration, and process complexity without sacrificing correctness or scientific rigor."
---

# Five-Step Simplification Decision Framework

The goal is to minimize what must be built, understood, run, and maintained while satisfying real requirements.
"The best part is no part" is a design preference—not a deletion quota and never a justification for sacrificing correctness.

## Operating Principles

- Follow the decision order: Question Requirements -> Delete -> Simplify -> Accelerate -> Automate. Never skip upstream judgment to optimize or automate a process that should be removed.
- These five steps are a reasoning sequence, not five rounds of conversation or five mandatory deliverables. Skip any step that requires no action; revisit earlier steps when new evidence invalidates an assumption.
- Prefer removing existing behavior, entry points, configuration, dependencies, and workflows first; when there is no justified deletion, choose the minimal new implementation that meets the requirement.
- Added complexity must be justified by a current requirement; removing existing behavior requires evidence about its dependencies and runtime role. Do not apply the same burden of proof to both, and do not demand proof that no unknown consumer could possibly exist.
- Carry forward confirmed goals, constraints, and authorizations. Re-question established premises only when new evidence affects correctness, feasibility, or cost.
- Keep review and cleanup within the current task and its direct dependencies. This framework does not authorize opportunistic cleanup of unrelated modules, nor does it expand permissions for deletion, publishing, or other external actions.
- Reading, measurement, prototyping, and targeted tests may be used at any step to support keep-or-remove decisions. Keep the discussion, investigation, and output overhead of this framework itself necessary and brief.

## 1. Question Requirements

Identify the desired outcome, acceptance criteria, and genuinely non-negotiable constraints first. Distinguish the user's goal from the user's proposed implementation: you may suggest a simpler path, but never silently replace deliverables or behaviors the user explicitly specified.

For requirements that affect the current decision, check their origin and rationale: user goals, reproducible issues, scientific constraints, real interface contracts, or verifiable operational requirements. When human trade-offs are involved, record the known owner if available; do not force names or fabricate origins.

Ask: What problem does this requirement solve? What is lost if it is removed or narrowed? Is a claimed "hard constraint" merely a historical implementation habit?

A requirement with an unclear origin is a hypothesis to verify, not automatically invalid. Check existing code, docs, and context first; ask the user only when missing information materially affects correct implementation and cannot be reasonably inferred, and proceed with the remaining clear work.

## 2. Delete Unnecessary Parts

Look for entire parts that can be eliminated before attempting local optimization—such as features with no consumers, duplicate entry points, unused configuration, obsolete compatibility paths, unneeded dependencies, and abstractions or processes that exist only to serve them.

For each candidate, ask: If removed completely, does the required outcome still hold? Can supporting code that loses its purpose be removed along with it?

- Match the level of evidence to the blast radius. A name containing "legacy", old code, superficial duplication, or a single static search with zero hits is not sufficient by itself to prove something is unused.
- Inspect relevant callers and contracts; when indicators warrant it, trace config entry points, symlinks, registration mechanisms, dynamic loading, or external consumers. Do not escalate localized private changes into full-system audits by default.
- Delete when evidence is sufficient and within authorized scope. When evidence is insufficient and deletion could break required behavior, keep the component for now and state the specific unknown; do not build new compatibility layers for imaginary consumers.
- Do not set deletion quotas, percentages, or a "must add back 10%" target. When deleted code must be restored, treat it as correcting a decision with new evidence—not as a success metric.

Safeguards themselves can also be removed or replaced. Clarify the essential property a safeguard protects, then check whether a simpler mechanism already guarantees it or whether the underlying risk no longer exists. Never sacrifice data integrity, required interface behavior, or credential protection just to reduce code—and never retain something permanently merely because it is labeled a "safeguard".

In scientific analysis, never disguise changes to sample design, species boundaries, statistical semantics, or evidence tiers as code cleanup; state explicitly that such changes are analysis-protocol changes.

## 3. Simplify and Optimize What Remains

Optimize only what remains necessary after deletion judgment. Choose the lowest-maintenance implementation that satisfies the current requirement: reduce branches, state, configuration knobs, dependencies, and unnecessary indirection.

Prefer existing capabilities and straightforward code. Introduce abstractions only when real duplication, interface contracts, or known directions of change justify them; do not pre-build frameworks or extension layers for hypothetical future needs.

Do not equate fewer lines with greater simplicity. Preserve structures that carry essential domain meaning, and avoid compressing clear logic into cryptic expressions.

## 4. Accelerate Effective Feedback

Once a process is confirmed worth keeping and sufficiently simple, shorten build, run, test, and delivery wait times. Target observed bottlenecks first; when performance is a goal, verify gains with relevant measurements.

Verification runs throughout all steps rather than waiting until the end. Choose targeted checks capable of catching the actual failure modes of the change, and run integration acceptance or project-required checks when warranted; do not mechanically add tests or run full suites for every small edit.

Clearly distinguish static inspection, executed tests, and real-environment runs. Stop repeating checks once sufficient verification has passed; only new edits, failures, or unresolved issues justify additional checks.

## 5. Automate Stable, Repeatable Work

Automate only processes that have proven value and have already been pruned and simplified. Weigh repetition frequency, error cost, and maintenance cost; one-off tasks rarely justify new automation infrastructure.

Prefer existing tools or simple scripts. When automation itself is the deliverable, simplify the underlying process first and then build the minimal viable automation—do not use this framework to defer delivery indefinitely.

## Output and Completion Criteria

For small changes, directly present the minimal solution or completed result, relevant verification, and any material limitations—do not force a five-step recital.

For larger designs or refactors, concisely summarize judgments in this order:

1. Requirement assessment: goals, constraints, and assumptions genuinely worth challenging.
2. Deletions: what was removed and the supporting evidence; if nothing warrants removal, state so plainly.
3. Minimal implementation: what is kept, how it is simplified, and necessary trade-offs.
4. Feedback and verification: checks actually run and any speed bottlenecks worth addressing.
5. Automation judgment: include only when adding or adjusting automation is warranted.

In review tasks, provide recommendations with supporting evidence; in implementation tasks, complete the authorized work rather than stopping at deletion proposals. Finish once agreed goals are met, necessary runnable checks pass, and any unexecuted checks and their impact are stated—do not expand scope just to fill out all five steps.
