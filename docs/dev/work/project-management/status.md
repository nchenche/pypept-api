# Project management with OpenProject — status

Plan: [`plan.md`](plan.md) · Index: [`../INDEX.md`](../INDEX.md) · Protocol: [`../README.md`](../README.md)

State: `active` · Last updated: 2026-12-07 (step 4 done)

## Next step

**Step 5: Backfill finished workstreams and follow-ups** (plan §3 row 5, Task **OP#412**; decision Q5;
the rules are in `docs/dev/project-management.md` §Mapping and §Subjects and descriptions).

- Goal: colleagues see the history (what was done) and the open follow-ups in `pep-edit`.
- At the start: set OP#412 to In progress (7).
- For each of the 5 `done` workstreams in `INDEX.md` (embedding-refactor, ss-constraints, template-viewer,
  keep-matching-atoms, improvement-hydrogenation-handling):
  - Read its `status.md` Progress table, and the plan's step table.
  - Create one **Epic**, Closed, version `2026-12` (#5). They were all merged into `development` on
    2026-12-02/04. The description gives the problem and goal in 2–3 sentences, the repos, the closing
    commits, and a link to the plan on GitHub.
  - One child **Task** per step, Closed, each with a one-line result (commits and the main number) in the
    description, not as a comment. Dropped steps (for example embedding-refactor PR 1b, Q29) become
    Rejected (14).
  - Open follow-ups (status "follow-ups", plan §8): one **Feature** (4) or **Bug** (7) each, status New,
    version `Backlog` (#6), related to its Epic (`create_work_package_relation`, type `relates`).
  - Write `Epic: OP#<id>` into that workstream's plan header and its `INDEX.md` row. Add the WP ids next
    to the follow-ups in its `status.md`. Do not add `OP` columns to the old plans, to keep the diff small.
- **Volume**: probably 40–60 WPs. List them per workstream (subjects only) and ask the user before creating
  each batch (the guide's rule for more than about 10).
- Out of scope: editing the old workstreams' content; the wiki (step 6).
- Done when: 5 closed Epics with their Tasks and the open follow-ups exist, with no duplicates (check by REST,
  listing all WPs of #67), the ids are in the old plans and `INDEX.md`, and OP#412 is Closed with a
  comment.

## Handoff from the last session

- Done (step 4):
  - The three prompts now sync with OpenProject. `work-new` creates the Epic and step Tasks after
    approval, `work-next` sets the Task In progress at orient, and `work-handoff` comments, sets the
    status, creates follow-up WPs and closes the Epic when the workstream is `done`. All of them skip the sync
    with a note when the tools are absent.
  - The template `_templates/plan.md` gained an `Epic: OP#<id>` line and an `OP` column.
  - Dry run on this workstream: Epic **OP#409** and Tasks #415, #414, #416, #413, #412, #411, #410 for steps
    1–7 (ids not in step order, since they were created in parallel). Steps 1–3 Closed with result comments,
    step 4 In progress, then Closed at this handoff. All on version `2026-12`. REST check: 8 WPs, all
    children of #409, all `targetVersions` = `2026-12`, no duplicate subjects. Ids are in the plan (header +
    `OP` column) and `INDEX.md`.
- The `.claude/skills/work-*` wrappers needed no change; they delegate to the prompts.
- Half-done / uncommitted: none.
- Exact next action: step 5, set OP#412 to In progress, then read the 5 workstreams' statuses.

## Progress

| Step | Commits | Result |
|---|---|---|
| Plan | `aca0289` | approved 2026-12-07 |
| 1 Connect and create the project | `10bb6b5` (configs + wrapper) | stdio smoke test from `/tmp` with an empty env (`env -i`): `initialize` OK (server `openproject-mcp` 2.13.2), **62 tools**, `test_connection` OK (core 17.9.1), `list_types`, `list_statuses`, `get_project` OK, `create_project` OK → `pep-edit` #67. REST read-back: parent "Peptide editor", public false, types Task/Milestone/Phase, no members. `claude mcp get openproject` parses the config (pending approval). No app code; pytest not run (not affected). |
| 2 Survey and configure the project | server patch `83c47b5` (in `~/tools/openproject-mcp-server`, branch `pep-edit-fixes`), patch file + docs: see the handoff commit | Types and modules on #67 (user, UI); 2 memberships created (#298, #299; 6 more already there, kept); Nicolas → Project admin (membership #304); versions #5, #6. Tool check on #406–408: create, parent, status 1→7→12, comment, version filter and delete OK; `version_id` and the version `due_date` broken → patched, re-verified in a fresh process (REST read-back: `targetVersions` = `2026-12`, version end date 2026-12-31). Test objects deleted (confirmed). No app code; pytest not run. |
| 3 Conventions guide | see `git log -- docs/dev/project-management.md` | Guide written and linked; relative links checked (all resolve). Docs only; no tests. |
| 4 Sync in the workstream prompts (OP#413) | see `git log --grep OP#413` | 3 prompts and the plan template updated. Dry run: 8 WPs created (Epic #409 + 7 Tasks), REST-verified: no duplicates, parents and version correct, patch active after the restart. Docs only; no tests. |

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
- WP ids are allocated in call order, so parallel calls give ids out of step order: always map them by subject.
- If you get a 401, the token has expired or been revoked: create a new *API* token under *My account → Access tokens*
  and replace it in `.env`.
- The community server calls `load_dotenv()` from its own directory, not from this repo: the wrapper
  passes the env vars.
- The server exposes `delete_project`, `delete_work_package` and similar tools with an admin token. Never
  call a delete tool without explicit user confirmation.
- `claude mcp list` shows `openproject` as `⏸ Pending approval` until approved in an interactive `claude`.
