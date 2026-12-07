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
5. Commit the docs as `docs(work): <slug> handoff after <step> (OP#<task id>)`, or include them in the
   step's commit if it is not yet committed. Do not push unless asked. If the user asks for a PR (Q17 in the
   project-management plan): push the branch to GitHub and open it into `development` with `OP#<task id>`
   in the body (`gh pr create …`, see [project-management.md](../../docs/dev/project-management.md)
   §Pull requests); without `gh`, give the user the `pull/new/<branch>` URL and the body text.
6. **Sync to OpenProject** (rules: [project-management.md](../../docs/dev/project-management.md) §Sync rules;
   ids in the plan's header and `OP` column). If the tools are absent or fail, use
   `python3 scripts/openproject/op.py` (§Manual operations); if that fails too, write
   `OP sync skipped: <reason>` in the handoff and stop here.
   - Comment on the step's Task: commits, test counts, behaviour change, in a few lines for a colleague.
   - Set its status: Closed (12) if done, In testing (9) if a manual check is pending, or leave it In
     progress (7) if the step is partial. Set the month's version `YYYY-MM` when the work is merged.
   - Create a Feature (4) or Bug (7) WP, related to the Epic, for each new follow-up (version `Backlog`),
     and put its id next to the follow-up in `status.md`.
   - When the workstream becomes `done`: close the Epic and set its version.
   - Never call a delete tool without the user's explicit confirmation.
7. **Wiki**, only when the workstream becomes `done`: update the sources in
   `docs/dev/work/project-management/wiki/` as in [project-management.md](../../docs/dev/project-management.md)
   §Wiki upkeep (Changelog entry, a new workstream page and its row in `wiki/README.md`, Roadmap, Overview
   link), commit them with the handoff, and tell the user which wiki pages to create or re-paste.
