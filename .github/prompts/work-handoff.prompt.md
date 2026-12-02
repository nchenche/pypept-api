---
description: "Close a work session on a multi-session workstream: update status.md (progress, handoff, next-step brief, gotchas), INDEX.md, and commit the docs. Use before ending a session or when a step stops mid-way."
name: "work-handoff"
argument-hint: "Workstream slug (optional)"
agent: "agent"
---
Write the handoff for the workstream `${input:workstream:slug, or empty for the one worked on in this session}`.
Follow the rules in [docs/dev/work/README.md](../../docs/dev/work/README.md) (*End* and *Writing rules*).

1. Collect the facts from this session: commits (`git log`), files changed, test counts, benchmark
   numbers, decisions taken with the user, and surprises.
2. Update `docs/dev/work/<slug>/status.md`:
   - **Progress**: the step's row with commit hashes and the result. Mark a partial step as `in progress`.
   - **Handoff**: what is done, what is half-done (including uncommitted work and its location), and the
     **exact next action**.
   - **Next step**: a self-contained brief for the next session. Include the goal, the plan sections to
     read (§ number and title), the deliverables, what is out of scope and when it is done.
   - **Deviations** and **Gotchas**: add new items and remove stale ones.
   - Bump *Last updated*. Keep the file under about 250 lines.
3. If a design decision was taken, add it as a `Qn` row in the decision table of `plan.md`.
4. Update the workstream's row in [INDEX.md](../../docs/dev/work/INDEX.md).
5. Commit the docs as `docs(work): <slug> handoff after <step>`, or include them in the step's commit if
   it is not yet committed. Do not push unless asked.
