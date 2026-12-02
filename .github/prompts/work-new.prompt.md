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
5. When the user approves the plan, set the state to `active` and commit as
   `docs(work): plan <slug>`.
