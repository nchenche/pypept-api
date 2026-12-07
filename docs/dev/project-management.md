# Project management in OpenProject

PEP-EDIT work is tracked in two places with different readers:

| Where | For whom | Holds |
|---|---|---|
| git: [`docs/dev/work/`](work/README.md) (`plan.md`, `status.md`, `INDEX.md`) | agent sessions, developers | design, decisions (`Qn`), handoffs, commands, gotchas. **Source of truth.** |
| OpenProject: project [**PEP-EDIT**](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit) (`pep-edit`, id 67, under *Peptide editor*) | colleagues | what is planned, in progress and done, by when, with links to the code and docs |

Sync is **one-way, git → OpenProject**, done by the agent at fixed moments (see [Sync rules](#sync-rules)).
OpenProject holds nothing the agent needs to work: if the two disagree, git wins and OpenProject is
corrected.

Design and decisions: [workstream `project-management`](work/project-management/plan.md).

## Mapping

| git | OpenProject |
|---|---|
| Workstream `<slug>` | One **Epic** (type 5) |
| Step `n` of a workstream | One **Task** (type 1), child of the Epic |
| Follow-up found along the way | **Feature** (4) or **Bug** (7), related to the Epic, version `Backlog` unless scheduled |
| Session result (handoff) | A comment on the step's Task |
| Work merged into `development` in a month | Version `YYYY-MM` on the Epic and its Tasks |

### Subjects and descriptions

- Epic subject: the workstream title, i.e. the plan's heading without "— plan". Description: the problem and goal (two or three
  sentences, from the plan header), the repos involved, and a link to `plan.md` on GitHub, for example
  `https://github.com/nchenche/pypept-api/blob/development/docs/dev/work/<slug>/plan.md`.
- Task subject: `<slug> step <n>: <title>`. Description: the step row's *Content* and *Behaviour change*.
- Write in English, briefly, for a colleague who has not read the plan.
- Back-filled (already finished) steps carry their result in the description, with dates set to the
  commit date; live steps get the result as a comment at handoff.

### Statuses

Only these are used (ids are instance-wide):

| Status | Id | When |
|---|---|---|
| New | 1 | created, not started |
| In progress | 7 | the step is the current **Next step** and a session works on it |
| In testing | 9 | code done, waiting for a manual or browser check by the user |
| Closed | 12 | done (closing sets 100 %) |
| On hold | 13 | paused workstream or blocked step |
| Rejected | 14 | dropped (for example a step removed by a `Qn` decision) |

An Epic is *In progress* while any of its Tasks is open, and *Closed* when the workstream is `done`.

### Versions

- One version per month, named `YYYY-MM` (start = 1st, end = last day). It collects the work merged into
  `development` that month. Create the next one when the first WP needs it.
- `Backlog` (id 6) holds accepted but unscheduled work.
- Existing: `2026-12` (id 5), `Backlog` (id 6).

### Ids in git

- The plan's step table has a column `OP` with the Task id (`#412`); the plan header and `INDEX.md` give the
  Epic id.
- Commit messages reference the step's Task as `OP#<id>`, for example
  `feat(embedding): local rebuild (OP#412)`. This is for humans and search: **commits alone do not link**.
- **Pull requests link** (Q17): the GitHub integration attaches a PR to every WP whose `OP#<id>` (or WP URL)
  appears in the PR description or a PR comment; the WP's *GitHub* tab then shows the PR, its state and its
  checks, and the Activity tab records opened / ready for review / merged / closed. To make a step visible
  there, push its branch to GitHub (`nche` remote in pypept-api and pypept-db, `origin` in pp-editor) and
  open a PR into `development` whose description lists the Task, e.g. `OP#410`.
- `Developed` status is not used: a merged PR does not change the WP status; the handoff does.

## Sync rules

The workstream prompts (`.github/prompts/work-*.prompt.md`) do this when the OpenProject tools are
available. If they are not (no server, 401), skip the sync and write "OP sync skipped: <reason>" in
`status.md`.

| Moment | Action |
|---|---|
| `work-new`, after the plan is approved | Create the Epic and one Task per step (status New, version per plan). Write the ids into the plan and `INDEX.md`. |
| `work-next`, at the start | Set the step's Task to *In progress* (and the Epic, if New). |
| `work-handoff` | Comment on the Task: commits, test counts, behaviour change, a link to the commit or PR. Set it to *Closed*, or *In testing* if a manual check is pending, or leave it *In progress* if the step is partial. Create WPs for new follow-ups. |
| Workstream `done` | Close the Epic and set its version. Update the [wiki sources](#wiki-upkeep) and tell the user which pages to re-paste. |
| `work-new`, after the plan is approved (wiki) | Add the workstream to the *In progress* part of `wiki/Roadmap.md`; tell the user to re-paste *Roadmap*. |

Always **look up the ids in the plan before creating** anything, so that running a prompt twice creates no
duplicate.

### Wiki upkeep

The wiki sources are in [`work/project-management/wiki/`](work/project-management/wiki/README.md) (file →
page mapping and link conventions in its README). The agent edits them; the user pastes the changed pages.

| Event | Files to update |
|---|---|
| New workstream approved | `Roadmap.md`: a line under *In progress* (title, one-line goal, Epic link) |
| Workstream `done` | `Changelog.md`: an entry under its version `YYYY-MM` (what changed for users, Epic link); a new `workstream-<title>.md` page (why, what changed, key numbers, links; about one screen, like the existing ones) plus its row in `wiki/README.md`; `Roadmap.md`: move it from *In progress* to the finished table, add its open follow-ups; `Overview.md`: its link under *Pages* |
| Change outside a workstream that users notice | `Changelog.md`: one line under the month's version, with the WP link |

Commit the sources with the handoff, then list the pages to re-paste in the report to the user.

## Work outside a workstream

Not every change is a workstream. For a one-off fix, a small feature or a chore (one session, one commit
or PR):

1. **Create one WP** before or while working: `bug` for a fix, `feature` for new behaviour, `task` for docs,
   tooling or chores. No parent. If it relates to an Epic or an existing follow-up, add a `relates`
   relation. Version = the current month (`YYYY-MM`). If the change *is* an existing Backlog follow-up,
   reuse that WP instead (move it to the month's version).
2. Set it *In progress*, reference it as `OP#<id>` in the commit message, and in the PR description when
   the change goes through a PR.
3. When done: comment (commit or PR, tests, behaviour change, in two or three lines) and set it *Closed*.
   Add a Changelog line if users notice the change.

Skip the WP for trivial changes (typos, comments, formatting). A change big enough for several sessions
becomes a workstream (`/work-new`).

The commands are in [Manual operations](#manual-operations); the agent runs the same ones, or the MCP
tools.

## Manual operations

[`scripts/openproject/op.py`](../../scripts/openproject/op.py) wraps the REST calls for project `pep-edit`
(Python 3 stdlib, no venv needed). It reads `OPENPROJECT_URL` and `OPENPROJECT_API_KEY` from the
environment or from `.env` (only those two keys; it never sources the file or prints the token). Run it
from the repo root; add `--dry-run` before the command to print a write request instead of sending it.

```bash
OP="python3 scripts/openproject/op.py"

# Read
$OP get 410                         # one WP: type, status, version, subject, parent, URL
$OP list open                       # saved view "Open by version" (also: progress, recent, backlog)
$OP versions                        # versions of the project, with dates

# Create (types: task, feature, bug, epic)
$OP create bug "Report atom indices in delivered order" --version 2026-12 --relates 459 \
    --description "Markdown text"
$OP create task "step 3: Docs" --parent 409 --version 2026-12

# Update
$OP status 467 progress             # new | progress | testing | closed | hold | rejected
$OP version 466 2026-12             # move to a version (name or id)
$OP comment 467 "Done in \`abc1234\` (PR #2). Tests: 658, 2 known failures."
$OP relate 466 459                  # default kind: relates (also precedes, follows, blocks, …)

# Monthly version (Q13): create it when the first WP of a new month needs it
$OP new-version 2027-01
```

There is no delete command on purpose: delete in the UI (or ask the agent, which must get explicit
confirmation).

### Pull requests (GitHub)

A PR links to every WP whose `OP#<id>` is in its description or in a later comment (see
[Ids in git](#ids-in-git)). With the GitHub CLI (`gh`, installed; log in once with `gh auth login`):

```bash
git push nche <branch>              # pypept-api, pypept-db; in pp-editor the GitHub remote is origin
gh pr create --repo nchenche/pypept-api --base development --head <branch> \
    --title "docs(pm): …" --body "OP#467"
gh pr merge <number> --repo nchenche/pypept-api --merge   # or merge in the web UI
```

Then update the local branch and the lab GitLab: `git switch development && git pull --ff-only nche
development && git push origin development`.

Without `gh`, open `https://github.com/nchenche/<repo>/pull/new/<branch>` and put `OP#<id>` in the
description. A PR opened **before** the webhook existed, or without the id, is linked by a later comment
containing `OP#<id>`.

### GitLab

The lab GitLab is not integrated (Q17): merge requests there do not show in OpenProject. Put the WP URL in
the MR description for readers, and record the result with `$OP comment <id> "…"`.

## Done by hand

- **Wiki**: neither the API nor the MCP server can write wiki pages. The agent writes the page in Markdown;
  the user pastes it into the project wiki.
- **Project settings**: work package types, modules, boards, the overview page. Saved queries can be
  created by REST (`POST /api/v3/queries`, see `status.md` of the project-management workstream); the
  public ones are *Open by version* (66), *In progress* (67), *Recently closed* (68).
- **GitHub integration**: instance admin setup (Administration → Integrations → GitHub, webhook secret,
  bot user `github-bot` with a minimal role, one webhook per GitHub repo to `/webhooks/github?key=<bot token>`).

## Agent setup

1. Create an **API** token in OpenProject (*My account → Access tokens → API*) and put it in the repo's
   `.env`, which is gitignored:

   ```
   OPENPROJECT_URL=https://openproject.rpbs.univ-paris-diderot.fr
   OPENPROJECT_API_KEY=<token>
   ```

2. Install the MCP server (the community
   [openproject-mcp-server](https://github.com/AndyEverything/openproject-mcp-server), with a local patch
   for OpenProject 17.9):

   ```bash
   git clone https://github.com/AndyEverything/openproject-mcp-server ~/tools/openproject-mcp-server
   cd ~/tools/openproject-mcp-server
   git checkout -b pep-edit-fixes a3a71f4
   git am /home/nche/projects/pypept-api/scripts/openproject/openproject-mcp-server-pep-edit-fixes.patch
   uv sync
   ```

3. The clients are already configured: [`.vscode/mcp.json`](../../.vscode/mcp.json) and
   [`.mcp.json`](../../.mcp.json) run
   [`scripts/openproject/mcp-server.sh`](../../scripts/openproject/mcp-server.sh), which loads `.env`.
   - VS Code: *MCP: List Servers → openproject → Start/Restart*.
   - Claude Code: approve the server when `claude` asks; `/mcp` → *Reconnect* to restart.
4. Check: ask the agent to run `test_connection`, or from the repo root:

   ```bash
   python3 scripts/openproject/op.py versions
   ```

   Do not `source` `.env` in a shell: a malformed line makes bash echo it, value included.

If a tool misbehaves, use `op.py` or the REST API v3 with the same token. Known differences on 17.9: work packages
use `targetVersions` (a list), not `version`, while filters still use `version`.

## Safety rules

- Never print the token, paste it into a chat, or commit it. If it leaks, revoke it in *My account*.
- The token belongs to an instance admin. **Never call a delete tool** (`delete_work_package`,
  `delete_project`, `delete_membership`, …) without the user's explicit confirmation.
- Ask before bulk creation (more than about 10 WPs at once) and before changing other projects.
