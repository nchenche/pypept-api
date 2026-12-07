# Workstreams: multi-session feature work

A **workstream** is a bounded piece of work on one feature, such as a fix, an improvement or a refactor.
It is too large for one chat session, so it is split into **steps** that are usually reviewable PRs.
The rule is **one session = one step**. Each new session starts with no memory, so everything it needs is
in the workstream folder.

Workstreams are not tied to a global project roadmap. Each one stands alone, and [INDEX.md](INDEX.md)
lists all of them.

Colleagues follow the same work in OpenProject (project *PEP-EDIT*): each workstream is an Epic and each step
a Task, synced one way from git. See [project-management.md](../project-management.md) for the mapping,
the sync rules and the setup.

## Layout

```
docs/dev/work/
├── README.md                ← this file: the convention
├── INDEX.md                 ← one line per workstream, with its state and next step
├── _templates/              ← copy these to start a workstream
│   ├── plan.md
│   └── status.md
└── <slug>/                  ← one folder per workstream (kebab-case slug)
    ├── plan.md              ← design + decisions + step list. Stable; changes only by decision.
    ├── status.md            ← live state: progress, handoff, next step, gotchas. Updated every session.
    └── …                    ← optional artefacts (bench/, probes, diagrams)
```

Who owns what:

| File | Holds | Changes when |
|---|---|---|
| `plan.md` | Why, design, data models, decisions (`Qn` tables), numbered step list, test plan, risks | The user takes a decision or a step reveals a design flaw. Record any deviation in `status.md` too. |
| `status.md` | Progress table (step → commits → result), **Next step** brief, **Handoff** from the last session, deviations, environment facts and gotchas, known failing tests | At the end of every session, including a session that stops mid-step |
| `INDEX.md` | Slug, state, owner repo, one-line next step | When a workstream is created, finishes, pauses or changes step |

## Session protocol

### Start (read in this order, stop when you have enough)

1. Read [INDEX.md](INDEX.md) and pick the workstream. If none is named, choose the single `active` one,
   or ask the user.
2. Read `<slug>/status.md` in full. It is written to be short.
3. Read only the `plan.md` sections that the **Next step** brief points to. Do not read the whole plan.
4. Check that the repository matches the status: `git status`, `git log --oneline -5`, and the
   branch named in the status. If they disagree, report it before you change anything.

### Work

- Do **one** step, the one in **Next step**. If it turns out too large, split it, record the split in
  `status.md`, and deliver the first part.
- If you hit an open design question, ask the user and record the answer as a new `Qn` row in the plan's
  decision table.
- Validate with the commands listed in `status.md` (tests, benchmarks).

### End (always, even when the step is unfinished)

1. Update `status.md`:
   - progress row with commits and results;
   - **Handoff**: what was done, what is half-done, and the exact next action;
   - **Next step** brief for the following step;
   - new gotchas and deviations.
2. Update `INDEX.md` if the state or the next step changed.
3. Commit the code and the docs together, or the docs in a separate `docs(work): …` commit. Follow the
   branch convention in `status.md`.

## Writing rules for `status.md`

- Write for a reader with **zero context**. Use absolute facts: commit hashes, file paths, commands,
  numbers.
- Keep it short, about 250 lines at most. Move long write-ups into `plan.md` (design) or artefacts
  (results), and link to them.
- Point into the plan by section number and title, for example "§4.2 Residue classification". Line
  numbers go stale.
- Delete stale handoff text; git history keeps it.

## Workstreams across repositories

Keep the workstream folder in the repository that owns most of the work. For a step in another
repository, the status names that repository's path and branch. The session still reads and updates the
status here, and commits the doc changes in this repository.

Related repositories, each with a `.github/copilot-instructions.md` pointing back here:

| Path | Role |
|---|---|
| `/home/nche/projects/pp-editor` | Root of the PEP-EDIT frontend project (git root; also holds `specifications/`) |
| `/home/nche/projects/pp-editor/frontend` | Frontend code (React 18, Vite, MUI 6). Tests: `npm test`. Lint: `npm run lint`. |
| `/home/nche/projects/pypept-db` | `pypeptdb` library (no pointer yet) |

## Prompts and skills

These prompts live in `.github/prompts/` and are the single source of truth. In VS Code Copilot chat, type `/`
to run one. In Claude Code, the skills of the same name in `.claude/skills/` wrap them: run `/work-new`,
`/work-next` or `/work-handoff`. Claude Code also prints the open workstreams at session start through the
hook `.claude/hooks/session-context.sh`. `CLAUDE.md` imports `.github/copilot-instructions.md`, so edit the
conventions there.

| Prompt | Use |
|---|---|
| `/work-new` | Start a workstream: explore, write `plan.md` and `status.md` from the templates, ask questions. No code. |
| `/work-next` | Run the next step of a workstream, following the protocol above. |
| `/work-handoff` | Close the session cleanly: update `status.md` and `INDEX.md`, then commit. |
