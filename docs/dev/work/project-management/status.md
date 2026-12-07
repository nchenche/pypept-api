# Project management with OpenProject — status

Plan: [`plan.md`](plan.md) · Index: [`../INDEX.md`](../INDEX.md) · Protocol: [`../README.md`](../README.md)

State: `active` · Last updated: 2026-12-07 (step 5 done)

## Next step

**Step 6: Wiki** (plan §3 row 6, Task **OP#411**; read §2.4 Wiki and documentation, decision Q4).

- Goal: colleagues get a readable entry point to PEP-EDIT in the `pep-edit` wiki.
- At the start: set OP#411 to In progress (7).
- Deliverables: Markdown pages in `docs/dev/work/project-management/wiki/` (committed, so they can be
  re-pasted after changes). The user pastes them into the wiki; neither the API nor MCP can write wiki pages.
  - `Overview.md`: what PEP-EDIT is, the architecture (frontend pp-editor, backend pypept-api, library
    pypeptdb, MongoDB), the repos with GitHub links. Sources: `README.md`, `docs/architecture-and-lifecycle.md`.
  - `Roadmap.md`: the current state and what comes next. Link to the open follow-ups (OP#435, #436,
    #445–#449, #465, #466; Backlog) and to the WP views (saved queries come in step 7, so link the plain
    project WP list for now).
  - `Changelog.md`: per version (`2026-12`), one entry per workstream: what changed for users, linking the
    Epic.
  - One page per finished workstream (5): summary, behaviour change, key numbers, Epic link, plan link on
    GitHub. Keep each to about a screen; the Epic holds the step details.
  - `Development.md`: dev setup and conventions in short (install, run, tests; the workstream process; the
    OpenProject conventions, linking `docs/dev/project-management.md` on GitHub).
- Ask the user: the wiki start page name (OpenProject's default is "Wiki"), the page names, and whether
  the GitHub repos are visible to colleagues (if they are private, the links need access).
- Out of scope: boards, queries, GitHub integration (step 7).
- Done when: the pages are committed, the user confirms they are pasted, and OP#411 is Closed with a comment.

## Handoff from the last session

- Done (step 5): back-fill of the 5 finished workstreams by an idempotent REST script, approved by
  the user; the script was kept outside the repo, in `/tmp`, and is now deleted.
  - Epics (all Closed, version `2026-12`): embedding-refactor **#417** (17 Tasks #418–#434; step 1b
    #419 Rejected), ss-constraints **#437** (#438–#444), template-viewer **#450** (#451–#455),
    keep-matching-atoms **#456** (#457–#458), improvement-hydrogenation-handling **#459** (#460–#464).
    Task dates come from their commit dates. Step 1b had no commit, so it got step 1's date, 2026-11-13.
  - Follow-ups (New, `Backlog`, `relates` to their Epic): #435, #436 (embedding-refactor); #445 Bug,
    #446, #447, #448, #449 Bug (ss-constraints); #465, #466 Bug (hydrogen).
  - The ids are written into the old plans (an `Epic: OP#` header line), `INDEX.md` and the follow-up bullets.
  - The guide's subject rule now uses the plan heading, plus a back-fill note.
- Not back-filled (on purpose): the embedding-refactor note "sweep ran before the `c8f3481` fixes",
  which is information, not work; the ss-constraints "Integration" follow-up, done by the 2026-12-02
  merge.
- Half-done / uncommitted: none.
- Exact next action: step 6, set OP#411 to In progress, ask the wiki questions.

## Progress

| Step | Commits | Result |
|---|---|---|
| Plan | `aca0289` | approved 2026-12-07 |
| 1 Connect and create the project | `10bb6b5` (configs + wrapper) | stdio smoke test from `/tmp` with an empty env (`env -i`): `initialize` OK (server `openproject-mcp` 2.13.2), **62 tools**, `test_connection` OK (core 17.9.1), `list_types`, `list_statuses`, `get_project` OK, `create_project` OK → `pep-edit` #67. REST read-back: parent "Peptide editor", public false, types Task/Milestone/Phase, no members. `claude mcp get openproject` parses the config (pending approval). No app code; pytest not run (not affected). |
| 2 Survey and configure the project | server patch `83c47b5` (in `~/tools/openproject-mcp-server`, branch `pep-edit-fixes`), patch file + docs: see the handoff commit | Types and modules on #67 (user, UI); 2 memberships created (#298, #299; 6 more already there, kept); Nicolas → Project admin (membership #304); versions #5, #6. Tool check on #406–408: create, parent, status 1→7→12, comment, version filter and delete OK; `version_id` and the version `due_date` broken → patched, re-verified in a fresh process (REST read-back: `targetVersions` = `2026-12`, version end date 2026-12-31). Test objects deleted (confirmed). No app code; pytest not run. |
| 3 Conventions guide | see `git log -- docs/dev/project-management.md` | Guide written and linked; relative links checked (all resolve). Docs only; no tests. |
| 4 Sync in the workstream prompts (OP#413) | see `git log --grep OP#413` | 3 prompts and the plan template updated. Dry run: 8 WPs created (Epic #409 + 7 Tasks), REST-verified: no duplicates, parents and version correct, patch active after the restart. Docs only; no tests. |
| 5 Backfill (OP#412) | see `git log --grep OP#412` | 50 WPs created by REST (5 Epics, 36 Tasks, 9 follow-ups). REST check: #67 holds 58 WPs, no duplicate subjects, children 17/7/5/2/5, relations 2/5/0/0/2, Epics Closed; a re-run created 0. Docs only; no tests. |

## Repository and branches

- Work branch: `development` (docs and config only).
- Pushed: no.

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
- REST probe: `set -a; . ./.env; set +a; curl -s -u "apikey:$OPENPROJECT_API_KEY" "$OPENPROJECT_URL/api/v3/projects/pep-edit" | head -c 300`.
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
