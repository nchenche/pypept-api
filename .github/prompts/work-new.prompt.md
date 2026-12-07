---
description: "Start a new multi-session workstream (fix/improvement/refactor of a feature): explore the code, write plan.md and status.md from the templates, register it in INDEX.md, and ask design questions. Planning only, no code changes."
name: "work-new"
argument-hint: "Short slug and a description of the problem / goal"
agent: "agent"
---
Start a new workstream: `${input:request:slug and goal}`.

Read [docs/dev/work/README.md](../../docs/dev/work/README.md) for the convention. **Do not change code**
until the user approves the plan.

1. **Explore** the code involved. List the files, functions, endpoints and the call graph, plus any
   frontend or other repositories involved. Record the findings with numbers so steps can cite them.
2. **Create** `docs/dev/work/<slug>/` from [the templates](../../docs/dev/work/_templates/):
   - `plan.md`: current state, target design, a step table (one step = one session = one reviewable PR,
     each leaving the tests green, with its behaviour change stated), test plan, benchmarks or
     acceptance criteria, risks, open questions.
   - `status.md`: state `planning`, the baseline test command and counts, and the **Next step** set to
     step 1.
3. **Register** the workstream in [INDEX.md](../../docs/dev/work/INDEX.md).
4. **Ask** the open questions with the ask-user tool. Record the answers as `Qn` decisions in
   `plan.md`.
5. When the user approves the plan, set the state to `active`.
6. **Sync to OpenProject** (rules: [project-management.md](../../docs/dev/project-management.md) §Sync rules).
   If the `openproject` MCP tools are absent or fail, use `python3 scripts/openproject/op.py`
   (§Manual operations); if that fails too, skip this and write `OP sync skipped: <reason>` in
   `status.md`.
   - Look up first: if the plan header already has an `Epic: OP#<id>`, create nothing.
   - Create the Epic (type 5) in project 67 and one Task (type 1) per step, children of the Epic, status
     New, version per the guide. Ask the user before creating more than about 10 WPs.
   - Write the ids: `Epic: OP#<id>` in the plan header, the `OP` column of the step table, and the
     `INDEX.md` row.
   - Wiki: add the workstream under *In progress* in `docs/dev/work/project-management/wiki/Roadmap.md`
     (title, one-line goal, Epic link) and tell the user to re-paste the *Roadmap* page.
7. Commit as `docs(work): plan <slug>`.
