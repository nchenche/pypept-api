# Project management with OpenProject — status

Plan: [`plan.md`](plan.md) · Index: [`../INDEX.md`](../INDEX.md) · Protocol: [`../README.md`](../README.md)

State: `active` · Last updated: 2026-12-07 (plan approved)

## Next step

**Step 1: Connect and create the project** (plan §3 row 1; details in §1 findings 11–12, §2.3, decisions
Q8, Q10, Q11).

- Goal: in a fresh session the agent has working OpenProject MCP tools, and project `pep-edit` exists.
- Actions:
  1. `git clone https://github.com/AndyEverything/openproject-mcp-server ~/tools/openproject-mcp-server`,
     `git -C ~/tools/openproject-mcp-server checkout a3a71f4`, then `uv sync` there (install `uv` with
     `pip install --user uv` if it is missing).
  2. Add `OPENPROJECT_URL=https://openproject.rpbs.univ-paris-diderot.fr` to `.env` (not a secret).
  3. Write `.vscode/mcp.json` (stdio, `envFile: ${workspaceFolder}/.env`) and `.mcp.json` (stdio, `env`
     with `${OPENPROJECT_API_KEY}`). `.vscode/` is untracked today: commit only `mcp.json`.
  4. Smoke-test the server outside a client (a stdio `initialize` + `tools/list`, or `test_connection`).
     The user reloads the client, then in the new session: `test_connection`, `list_projects`,
     `list_types`, `list_statuses`.
  5. Create `pep-edit` (name "PEP-EDIT", identifier `pep-edit`, parent id 10 `peptide-editor`, short
     English description linking the 3 GitHub repos). Use `create_project`, or REST
     `POST /api/v3/projects` if that fails. Read back its enabled modules and types.
- Out of scope: creating work packages; changing other projects (Q9).
- Done when: the tools work in both clients (or the one in use, with the other noted), `pep-edit` is
  visible at `https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit`, `git grep -n -E '[0-9a-f]{64}'`
  finds no token, and the real tool list and any broken tools are recorded here.

## Handoff from the last session

- Done: exploration (plan §1), plan, decisions Q1–Q11, INDEX row. Token verified (finding 11).
- Half-done / uncommitted: none.
- Exact next action: step 1, action 1.

## Progress

| Step | Commits | Result |
|---|---|---|
| Plan | see `git log -- docs/dev/work/project-management` | approved 2026-12-07 |

## Repository and branches

- Work branch: `development` (docs and config only).
- Pushed: no.

## Environment and commands

- Instance: `https://openproject.rpbs.univ-paris-diderot.fr`, OpenProject **17.9.1**, user `nchevrollier`
  (instance admin). Target project `pep-edit` (to create; parent `peptide-editor`, id 10).
- Token: `OPENPROJECT_API_KEY` in the repo's `.env` (gitignored by `.gitignore:127`). Never print it and never
  paste it into the chat.
- Authenticated REST probe:
  `set -a; . ./.env; set +a; curl -s -u "apikey:$OPENPROJECT_API_KEY" https://openproject.rpbs.univ-paris-diderot.fr/api/v3/users/me | head -c 200`.
- Built-in MCP: `/mcp` → `404 "MCP server is not available."` (disabled by choice, Q10).
- Tests: not affected (no app code). Last baseline from improvement-hydrogenation-handling: 658 tests,
  2 known failures (`tests/test_molecule_stereo_endpoints.py`).

## Deviations from the plan

- Project changed from `peptide-editor` to a new `pep-edit` subproject (Q8). The access path changed
  from the built-in MCP to the community MCP plus REST (Q10).

## Gotchas

- The API v3 wiki is read-only, and neither MCP server has a wiki tool (plan §1 findings 5, 12): wiki pages
  are pasted by the user (Q4).
- The first `.env` token was rejected (finding 10). If you get a 401 again, the token has expired or been revoked:
  create a new *API* token under *My account → Access tokens*.
- The community server calls `load_dotenv()` from its own directory, not from this repo: the client must
  pass the env vars.
- The community server exposes `delete_project`, `delete_work_package` and similar tools with an admin
  token. Never call a delete tool without explicit user confirmation.
