# Project management with OpenProject — status

Plan: [`plan.md`](plan.md) · Index: [`../INDEX.md`](../INDEX.md) · Protocol: [`../README.md`](../README.md)

State: `active` · Last updated: 2026-12-07 (step 1 done)

## Next step

**Step 2: Survey and configure the project** (plan §3 row 2; read §2.2 Mapping, §2.5 Views, §1 finding 13).

- Goal: `pep-edit` (#67) is ready to receive the workstream WPs, and every MCP tool we will rely on is
  verified.
- Before you start: the user must have approved the `openproject` server (Claude Code asks at `claude`
  start; VS Code: *MCP: List Servers → openproject → Start*). If the MCP tools are absent in the session,
  use REST (see commands) and note it.
- Actions:
  1. Enable the types **Epic (5), Feature (4), Bug (7)** for #67 (only Task, Milestone and Phase today). The API v3 has no
     write endpoint for project types or modules: the user does it in *Project settings → Work package
     types* and *→ Modules* (wanted: Work packages, Wiki, Boards, Gantt, News, Calendar; optional
     Backlogs, Meetings, Documents). Then read back the types (`list_types` with `project_id`, or REST
     `/api/v3/projects/67/types`).
  2. Ask the user: members/colleagues to add, and with which role (`list_roles`, `create_membership`);
     first versions (proposal: one per merge into `development`, for example `2026-12` + `Backlog`) → `create_version`.
  3. Verify the write tools on one **throwaway** WP in #67: `create_work_package` (Epic) and a child Task
     (`set_work_package_parent`), `update_work_package` (status New → In progress → Closed, ids 1/7/12),
     `add_work_package_comment`, version assignment. Then delete both **after explicit user confirmation**
     (or set them to Rejected, id 14). Record any broken tool and the REST workaround.
  4. Fix the final mapping (§2.2) with the user: statuses used (proposal: New 1, In progress 7,
     In testing 9, Closed 12, On hold 13, Rejected 14), subject format, where the WP ids go in git.
- Out of scope: creating the real workstream WPs (steps 4–5), the wiki, boards and queries (steps 6–7).
- Done when: the types and modules are enabled, the versions exist, the tool check is recorded here, and
  the mapping decisions are recorded as new `Qn` rows in the plan.

## Handoff from the last session

- Done (step 1): server installed and pinned, configs committed (`10bb6b5`), project `pep-edit` created
  (id **67**, private, parent `peptide-editor` #10, description with the 3 GitHub repos) via MCP `create_project`.
- Half-done / uncommitted: none. `.env` gained `OPENPROJECT_URL=…` (local, gitignored).
- Not yet seen: the tools *inside* a real client session. Claude Code reports `⏸ Pending approval` until
  the user starts `claude` and approves; VS Code needs a window reload. Tested instead with a raw stdio
  client (below).
- Exact next action: the user approves or starts the server in their client; then step 2, action 1.

## Progress

| Step | Commits | Result |
|---|---|---|
| Plan | `aca0289` | approved 2026-12-07 |
| 1 Connect and create the project | `10bb6b5` (configs + wrapper) | stdio smoke test from `/tmp` with an empty env (`env -i`): `initialize` OK (server `openproject-mcp` 2.13.2), **62 tools**, `test_connection` OK (core 17.9.1), `list_types`, `list_statuses`, `get_project` OK, `create_project` OK → `pep-edit` #67. REST read-back: parent "Peptide editor", public false, types Task/Milestone/Phase, no members. `claude mcp get openproject` parses the config (pending approval). No app code; pytest not run (not affected). |

## Repository and branches

- Work branch: `development` (docs and config only).
- Pushed: no.

## Environment and commands

- Instance: `https://openproject.rpbs.univ-paris-diderot.fr`, OpenProject **17.9.1**, user `nchevrollier`
  (instance admin). Project **`pep-edit`, id 67** (parent `peptide-editor` #10).
- Type ids: Task 1, Milestone 2, Phase 3, Feature 4, Epic 5, User story 6, Bug 7. Status ids: New 1,
  In specification 2, Specified 3, Confirmed 4, To be scheduled 5, Scheduled 6, In progress 7, In testing 9,
  Tested 10, Test failed 11, Closed 12 (closed), On hold 13, Rejected 14 (closed), Developed 15.
- `.env` (gitignored, `.gitignore:127`): `OPENPROJECT_API_KEY`, `OPENPROJECT_URL`. Never print the token or
  paste it into the chat.
- MCP server: `~/tools/openproject-mcp-server` at `a3a71f4` (`uv sync` from its `uv.lock`), started by
  `scripts/openproject/mcp-server.sh` (both clients). Tool arguments are wrapped: `{"input": {...}}`
  (e.g. `create_project`); read-only tools take plain args (`get_project {"project_id": 67}`).
- Smoke test without a client: a stdio JSON-RPC script that runs `bash scripts/openproject/mcp-server.sh` and sends
  `initialize`, `notifications/initialized`, `tools/list`, `tools/call` (it was `/tmp/mcp_smoke.py`, now deleted;
  ~30 lines to rewrite if needed).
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

## Gotchas

- The API v3 wiki is read-only, and neither MCP server has a wiki tool (plan §1 findings 5, 12): wiki pages
  are pasted by the user (Q4).
- API v3 cannot enable project **types or modules**: that is UI work (step 2, action 1).
- A new project gets only the default types (Task, Milestone, Phase) and no members.
- If you get a 401, the token has expired or been revoked: create a new *API* token under *My account → Access tokens*
  and replace it in `.env`.
- The community server calls `load_dotenv()` from its own directory, not from this repo: the wrapper
  passes the env vars.
- The server exposes `delete_project`, `delete_work_package` and similar tools with an admin token. Never
  call a delete tool without explicit user confirmation.
- `claude mcp list` shows `openproject` as `⏸ Pending approval` until approved in an interactive `claude`.
