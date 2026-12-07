# Project management with OpenProject — status

Plan: [`plan.md`](plan.md) · Index: [`../INDEX.md`](../INDEX.md) · Protocol: [`../README.md`](../README.md)

State: `active` · Last updated: 2026-12-07 (step 2 done)

## Next step

**Step 3: Conventions guide** (plan §3 row 3; read §2.1 Division of labour, §2.2 Mapping, §2.3 Agent
integration, and decisions Q3, Q4, Q12–Q16).

- Goal: one short guide, readable by a colleague or a new agent session, that says how PEP-EDIT work is
  tracked in OpenProject and how git and OpenProject relate.
- Deliverable: `docs/dev/project-management.md` with these sections:
  - Where things live: git = agent memory, OpenProject = shared view.
  - Mapping: workstream → Epic, step → Task; Feature and Bug for follow-ups.
  - Subject formats: Epic = the workstream title; Task = `<slug> step <n>: <title>`.
  - Statuses (Q14), versions (Q13), and the `OP#<id>` convention in commits (Q15).
  - What the agent does at work-new, work-next and work-handoff (one-way, git → OP, idempotent: look up
    the ids in the plan first).
  - What is manual: wiki pasted by the user (Q4), types and modules, boards.
  - Setup: the `.env` keys, the server install and patch (Q11, Q16), the client approval, the REST probe.
  - Safety rules: never print the token; delete tools only with confirmation.
  Link it from `docs/dev/work/README.md` (section "Prompts and skills" or a new short section) and from
  `.github/copilot-instructions.md` (one bullet under "Multi-session work").
- Out of scope: editing the prompts (step 4); creating real WPs.
- Done when: the guide exists and is linked, and the ids and conventions in it match this status (project 67,
  versions 5/6, status and type ids).

## Handoff from the last session

- Done (step 2):
  - Types Epic, Feature, Bug and User story enabled by the user on #67; modules enabled by the user.
  - Members: 8 (the whole `peptide-editor` team; Q12). Nicolas is now Project admin.
  - Versions `2026-12` (#5, 2026-12-01 → 31) and `Backlog` (#6).
  - Write tools verified on throwaway WPs #406–408 and test version #7, all deleted after the user
    confirmed. The project holds **0 WPs**.
  - Two server bugs found and patched locally (plan finding 14, Q16).
- Half-done / uncommitted: none.
- **The patch is only active after a server restart.** An MCP process started before `83c47b5` still drops
  `version_id`: restart the `openproject` server in the client (or start a new session).
- Exact next action: write `docs/dev/project-management.md`.

## Progress

| Step | Commits | Result |
|---|---|---|
| Plan | `aca0289` | approved 2026-12-07 |
| 1 Connect and create the project | `10bb6b5` (configs + wrapper) | stdio smoke test from `/tmp` with an empty env (`env -i`): `initialize` OK (server `openproject-mcp` 2.13.2), **62 tools**, `test_connection` OK (core 17.9.1), `list_types`, `list_statuses`, `get_project` OK, `create_project` OK → `pep-edit` #67. REST read-back: parent "Peptide editor", public false, types Task/Milestone/Phase, no members. `claude mcp get openproject` parses the config (pending approval). No app code; pytest not run (not affected). |
| 2 Survey and configure the project | server patch `83c47b5` (in `~/tools/openproject-mcp-server`, branch `pep-edit-fixes`), patch file + docs: see the handoff commit | Types and modules on #67 (user, UI); 2 memberships created (#298, #299; 6 more already there, kept); Nicolas → Project admin (membership #304); versions #5, #6. Tool check on #406–408: create, parent, status 1→7→12, comment, version filter and delete OK; `version_id` and the version `due_date` broken → patched, re-verified in a fresh process (REST read-back: `targetVersions` = `2026-12`, version end date 2026-12-31). Test objects deleted (confirmed). No app code; pytest not run. |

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
- If you get a 401, the token has expired or been revoked: create a new *API* token under *My account → Access tokens*
  and replace it in `.env`.
- The community server calls `load_dotenv()` from its own directory, not from this repo: the wrapper
  passes the env vars.
- The server exposes `delete_project`, `delete_work_package` and similar tools with an admin token. Never
  call a delete tool without explicit user confirmation.
- `claude mcp list` shows `openproject` as `⏸ Pending approval` until approved in an interactive `claude`.
