# Project management with OpenProject — status

Plan: [`plan.md`](plan.md) · Index: [`../INDEX.md`](../INDEX.md) · Protocol: [`../README.md`](../README.md)

State: `done` · Last updated: 2026-12-07 (closed after step 7)

## Next step

None: the workstream is **closed** (all 7 steps done, Epic OP#409 Closed, version `2026-12`).
After closing (2026-12-07, Task **OP#467**, related to #409): `scripts/openproject/op.py` (manual
operations), the guide's *Wiki upkeep*, *Work outside a workstream* and *Manual operations* sections, the
wiki and PR steps in the `work-*` prompts, and `gh` 2.4.0 installed (apt) for `gh pr create`.
Possible follow-ups (not planned, no WP): a dedicated non-admin "agent" user for the MCP token (plan §6
risk); the GitLab integration for the lab remotes if MRs are ever used there (Q17 left it out).

## Handoff from the last session

- Done (step 7, OP#410 Closed, version `2026-12`):
  - Saved queries created by REST (`POST /api/v3/queries`), public + starred in project #67:
    *Open by version* **#66** (status open, grouped by `targetVersions`), *In progress* **#67** (status
    7 or 9, sorted by `updatedAt` desc), *Recently closed* **#68** (status closed, `updatedAt` last 30
    days; it holds the whole back-fill until early January because those WPs were updated 2026-12-07).
  - Board **Workflow** (grid #82, action board on `status`) and the project overview widgets (grid
    #81: description, WP table, WP graph, overview, news, members): set up by the user in the UI.
    The board was created with one list; the user adds the other status columns by hand.
  - GitHub integration (Q17): module present on 17.9.1; user `github-bot` (id 22) with role
    *Github bot* (id 14: View work packages, Add notes), member of #67 (membership #306, added by the
    agent: the user had not added it); admin webhook secret set; webhooks on `nchenche/pypept-api`,
    `pp-editor`, `pypept-db` (ping 200). **Verified**: PR
    [#1](https://github.com/nchenche/pypept-api/pull/1) (`docs/op-410-saved-views` → `development`)
    shows on WP #410's GitHub tab (REST `work_packages/410/github_pull_requests` total 1) after a PR
    comment `OP#410`.
  - Docs: the guide `docs/dev/project-management.md` (*Ids in git*: PRs link, commits do not; *Done by
    hand*: query ids, bot setup), plan Q17, wiki `Roadmap.md` (saved-view links, #409 finished) and
    `Development.md` (PR convention) — both re-pasted by the user.
  - Security incident: the user's first `.env` line for the bot token had an invalid name
    (`GITHUB-BOT_OP-API_KEY`); sourcing `.env` made bash echo it, token included, into the session
    output. The user revoked it, created a new token, updated the 3 webhooks and fixed `.env`
    (sources cleanly again, checked).
- Branch: the step's docs are on `docs/op-410-saved-views` (PR #1), not yet in `development`.
- Half-done / uncommitted: none.
- Exact next action: merge PR #1 on GitHub (the merge also shows in #410's Activity), then
  `git switch development && git pull --ff-only nche development` and push `origin` if wanted.

## Progress

| Step | Commits | Result |
|---|---|---|
| Plan | `aca0289` | approved 2026-12-07 |
| 1 Connect and create the project | `10bb6b5` (configs + wrapper) | stdio smoke test from `/tmp` with an empty env (`env -i`): `initialize` OK (server `openproject-mcp` 2.13.2), **62 tools**, `test_connection` OK (core 17.9.1), `list_types`, `list_statuses`, `get_project` OK, `create_project` OK → `pep-edit` #67. REST read-back: parent "Peptide editor", public false, types Task/Milestone/Phase, no members. `claude mcp get openproject` parses the config (pending approval). No app code; pytest not run (not affected). |
| 2 Survey and configure the project | server patch `83c47b5` (in `~/tools/openproject-mcp-server`, branch `pep-edit-fixes`), patch file + docs: see the handoff commit | Types and modules on #67 (user, UI); 2 memberships created (#298, #299; 6 more already there, kept); Nicolas → Project admin (membership #304); versions #5, #6. Tool check on #406–408: create, parent, status 1→7→12, comment, version filter and delete OK; `version_id` and the version `due_date` broken → patched, re-verified in a fresh process (REST read-back: `targetVersions` = `2026-12`, version end date 2026-12-31). Test objects deleted (confirmed). No app code; pytest not run. |
| 3 Conventions guide | see `git log -- docs/dev/project-management.md` | Guide written and linked; relative links checked (all resolve). Docs only; no tests. |
| 4 Sync in the workstream prompts (OP#413) | see `git log --grep OP#413` | 3 prompts and the plan template updated. Dry run: 8 WPs created (Epic #409 + 7 Tasks), REST-verified: no duplicates, parents and version correct, patch active after the restart. Docs only; no tests. |
| 5 Backfill (OP#412) | see `git log --grep OP#412` | 50 WPs created by REST (5 Epics, 36 Tasks, 9 follow-ups). REST check: #67 holds 58 WPs, no duplicate subjects, children 17/7/5/2/5, relations 2/5/0/0/2, Epics Closed; a re-run created 0. Docs only; no tests. |
| 6 Wiki (OP#411) | `7308faf` (pages), see `git log --grep OP#411` | 9 pages + README in `wiki/`, pasted by the user (confirmed); OP#411 Closed, version `2026-12`; `development` pushed to `nche` so the wiki's GitHub links resolve. Docs only; no tests. |
| 7 Views and GitHub integration (OP#410) | `642c1f8` + handoff, branch `docs/op-410-saved-views` (PR #1) | Queries #66/#67/#68 (REST, results 11/2/47), board #82, overview grid #81 (REST read-back); GitHub PR #1 linked to WP #410 (REST). Docs only; no tests. |

## Repository and branches

- Work branch: `development` (docs and config only); step 7 on `docs/op-410-saved-views` (PR #1 into
  `development`, the first step delivered as a PR, Q17).
- Pushed: `development` to GitHub `nche` at `e3e95f0`; GitLab `origin` at `7308faf` (pushed by the user).

## Environment and commands

- Instance: `https://openproject.rpbs.univ-paris-diderot.fr`, OpenProject **17.9.1**, user `nchevrollier`
  (instance admin). Project **`pep-edit`, id 67** (parent `peptide-editor` #10).
- Project #67: versions `2026-12` #5, `Backlog` #6; roles Member 9, Project admin 11; 8 members.
- Type ids: Task 1, Milestone 2, Phase 3, Feature 4, Epic 5, User story 6, Bug 7. Status ids: New 1,
  In specification 2, Specified 3, Confirmed 4, To be scheduled 5, Scheduled 6, In progress 7, In testing 9,
  Tested 10, Test failed 11, Closed 12 (closed), On hold 13, Rejected 14 (closed), Developed 15.
- `.env` (gitignored, `.gitignore:127`): `OPENPROJECT_API_KEY`, `OPENPROJECT_URL`. Never print the token or
  paste it into the chat.
- MCP server: `~/tools/openproject-mcp-server`, branch `pep-edit-fixes` = `a3a71f4` + `83c47b5`
  (`uv sync` from its `uv.lock`). Rebuild:
  `git clone https://github.com/AndyEverything/openproject-mcp-server ~/tools/openproject-mcp-server && cd ~/tools/openproject-mcp-server && git checkout -b pep-edit-fixes a3a71f4 && git am /home/nche/projects/pypept-api/scripts/openproject/openproject-mcp-server-pep-edit-fixes.patch && uv sync`.
  Started by `scripts/openproject/mcp-server.sh` (both clients). Tool arguments are wrapped: `{"input": {...}}`
  (e.g. `create_project`); read-only tools take plain args (`get_project {"project_id": 67}`).
- Smoke test without a client (for example right after patching the server): a stdio JSON-RPC script that
  runs `bash scripts/openproject/mcp-server.sh` and sends `initialize`, `notifications/initialized`,
  `tools/call` (~20 lines; not kept).
- REST probe / manual operations: `python3 scripts/openproject/op.py versions` (guide §Manual operations;
  added after closing, OP#467). Do not `set -a; . ./.env` in a shell.
- Built-in MCP: `/mcp` → `404 "MCP server is not available."` (disabled by choice, Q10).
- Tests: not affected (no app code). Last baseline from improvement-hydrogenation-handling: 658 tests,
  2 known failures (`tests/test_molecule_stereo_endpoints.py`).

## Deviations from the plan

- Project changed from `peptide-editor` to a new `pep-edit` subproject (Q8); access path from the built-in
  MCP to the community MCP plus REST (Q10).
- Step 1: the configs run a wrapper `scripts/openproject/mcp-server.sh` that loads `.env`, instead of
  client-side `envFile` / `${OPENPROJECT_API_KEY}` expansion (plan §2.3 updated). Reason: Claude Code only
  expands variables from the shell that launched it, so a plain `claude` start would have had no token.
- The server has 62 tools, not 63 (plan finding 12 corrected).
- Step 2: the server is patched locally (Q16), not used at the pristine pinned commit (Q11 amended).
- Step 2: 8 members instead of the 2 chosen. The other 6 appeared alongside, probably copied from the
  parent; kept by the user's choice (Q12).

## Gotchas

- The API v3 wiki is read-only, and neither MCP server has a wiki tool (plan §1 findings 5, 12): wiki pages
  are pasted by the user (Q4).
- API v3 cannot enable project **types or modules**: that is UI work (step 2, action 1).
- A new project gets only the default types (Task, Milestone, Phase).
- OpenProject 17.9: work packages have `targetVersions` (a list), not `version`. A REST PATCH with `version` returns
  200 and is ignored. Filters still use `version` (plan finding 14).
- Closing a WP (status 12) sets `percentageDone` 100. An Epic gets a derived due date from its children.
- `list_work_package_children` can show a stale child status; re-read the WP to be sure.
- `create_work_package` takes only `{"input": {...}}`: an extra top-level argument fails validation and
  creates nothing. Retry without it, and check the subjects for duplicates afterwards.
- API v3 on 17.9: `GET /api/v3/work_packages/{id}/relations` returns **308** (moved). Use
  `GET /api/v3/relations?filters=[{"involved":{"operator":"=","values":["<id>"]}}]`. Creating a relation still works
  with `POST /api/v3/work_packages/{id}/relations`.
- A WP created without dates gets today as its start date, which stretches its parent Epic's dates; set dates
  explicitly when back-filling.
- WP ids are allocated in call order, so parallel calls give ids out of step order: always map them by subject.
- If you get a 401, the token has expired or been revoked: create a new *API* token under *My account → Access tokens*
  and replace it in `.env`.
- The community server calls `load_dotenv()` from its own directory, not from this repo: the wrapper
  passes the env vars.
- The server exposes `delete_project`, `delete_work_package` and similar tools with an admin token. Never
  call a delete tool without explicit user confirmation.
- `claude mcp list` shows `openproject` as `⏸ Pending approval` until approved in an interactive `claude`.
- Wiki pages live in the OpenProject wiki **and** in `wiki/` here: edit the file first, then re-paste
  the whole page (mapping and link conventions in `wiki/README.md`). Cross-links use absolute URLs with
  the slugged page title (`…/wiki/3d-embedding-refactor`): renaming a page breaks them.
- `.env` must stay valid shell (`NAME=value`, name `[A-Za-z_][A-Za-z0-9_]*`): both the MCP wrapper and
  the REST recipe `set -a; . ./.env` source it, and a bad line makes bash echo it **with its value**.
  Safer REST loader: `eval "$(grep -E '^OPENPROJECT_(URL|API_KEY)=' .env | sed 's/^/export /')"`.
- GitHub integration links **PRs only**, from the text of each event: the PR description on
  `opened`/`edited`, the comment body on `issue_comment`. A PR opened before the webhook existed is
  linked only by a later event that contains `OP#<id>`. The webhook user must be a project member.
- Queries API: the version filter is `targetVersion`, the column and group-by `targetVersions`;
  operator hrefs must be URL-encoded (`/api/v3/queries/operators/%3Et-` for `>t-`).
