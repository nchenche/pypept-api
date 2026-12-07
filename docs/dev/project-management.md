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
| Workstream `done` | Close the Epic and set its version. |

Always **look up the ids in the plan before creating** anything, so that running a prompt twice creates no
duplicate.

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
4. Check: ask the agent to run `test_connection`, or use REST:

   ```bash
   set -a; . ./.env; set +a
   curl -s -u "apikey:$OPENPROJECT_API_KEY" "$OPENPROJECT_URL/api/v3/projects/pep-edit" | head -c 200
   ```

If a tool misbehaves, use the REST API v3 with the same token. Known differences on 17.9: work packages
use `targetVersions` (a list), not `version`, while filters still use `version`.

## Safety rules

- Never print the token, paste it into a chat, or commit it. If it leaks, revoke it in *My account*.
- The token belongs to an instance admin. **Never call a delete tool** (`delete_work_package`,
  `delete_project`, `delete_membership`, …) without the user's explicit confirmation.
- Ask before bulk creation (more than about 10 WPs at once) and before changing other projects.
