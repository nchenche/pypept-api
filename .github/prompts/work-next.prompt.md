---
description: "Continue a multi-session workstream: read its status, do exactly one step (PR), validate, then update status/handoff and commit. Use when the user says 'next', 'continue', or names a workstream step."
name: "work-next"
argument-hint: "Workstream slug (optional), e.g. embedding-refactor"
agent: "agent"
---
Continue the workstream `${input:workstream:slug, or empty for the single active one}` by **one step**.

Follow the session protocol in [docs/dev/work/README.md](../../docs/dev/work/README.md) exactly:

1. **Orient.**
   - Read [INDEX.md](../../docs/dev/work/INDEX.md), then `docs/dev/work/<slug>/status.md` in full.
   - Read only the `plan.md` sections cited in the status's **Next step**.
   - Check `git status`, the current branch and the recent commits against the status. Report any
     mismatch before you change anything.
   - **OpenProject**: set the step's Task (id in the plan's `OP` column) to *In progress* (7), and the
     Epic too if it is still New. If the tools are absent or fail, use `python3 scripts/openproject/op.py
     status <id> progress`; if that fails too, go on and note `OP sync skipped: <reason>`
     in the handoff. Rules: [project-management.md](../../docs/dev/project-management.md) §Sync rules.
2. **Confirm scope.**
   - Restate the step in 3–5 bullets.
   - If the brief is ambiguous, or the plan conflicts with the code, ask the user before coding.
3. **Implement only that step.**
   - Follow the repository conventions in `.github/copilot-instructions.md` and the status's
     *Gotchas*.
   - Keep the behaviour-change promise of the step's row in the plan.
4. **Validate** with the commands in the status's *Environment and commands*. Report the counts against
   the expected baseline. A new failure means the step is not done.
5. **Close the session**, as in [work-handoff](./work-handoff.prompt.md):
   - update the progress row, the handoff, the **Next step** brief for the following step, the
     deviations and the gotchas in `status.md`;
   - update `INDEX.md`, and the plan only if a decision changed;
   - commit following the branch convention in the status (with the Co-authored-by trailer and
     `OP#<task id>` in the message), and mirror the branch if the status says so;
   - sync OpenProject as in work-handoff step 6;
   - do not push unless asked.
6. **Report** in a few lines: what changed, the test results, and what the next session will do.
