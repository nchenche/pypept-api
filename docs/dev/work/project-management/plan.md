# Project management with OpenProject — plan

Status: **done** 2026-12-07 (approved 2026-12-07, decision rounds 1–3: Q1–Q16; Q17 in step 7; closed after step 7). Live progress: [`status.md`](status.md).
Epic: OP#409 ([PEP-EDIT](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/409)).
Scope: OpenProject instance `https://openproject.rpbs.univ-paris-diderot.fr`, new project
`pep-edit` (Q8; to be created in step 1 as a subproject of
[`peptide-editor`](https://openproject.rpbs.univ-paris-diderot.fr/projects/peptide-editor/)); in git, only the
agent configuration (MCP client config, no secrets), the workstream prompts (`.github/prompts/work-*.prompt.md`)
and the docs under `docs/dev/`. No application code changes.
Problem: PEP-EDIT work is tracked only in git (`docs/dev/work/*/plan.md|status.md`). That suits an agent
working across sessions, but colleagues cannot easily see the current state, progress and upcoming work.
The goal is to use the lab's OpenProject instance to add work packages, track them, document changes in a
wiki and share code, while the agent can read and update it.

### Decisions

| # | Topic | Decision |
|---|---|---|
| Q1 | Auth | Personal API token, stored as `OPENPROJECT_API_KEY` in the repo's `.env` (gitignored, `.gitignore:127`). The user is an **instance admin**, so admin settings (API tokens, GitHub integration, plugins) are in reach. |
| Q2 | MCP clients | Both: VS Code Copilot (`.vscode/mcp.json`) and Claude Code (`.mcp.json`), committed without secrets. |
| Q3 | Granularity | Workstream = *Epic*/*Feature* WP; each step = child *Task* WP (§2.2 as proposed). |
| Q4 | Wiki | The agent writes the pages in Markdown; the user pastes them into the wiki. No plugin. |
| Q5 | Backfill | Yes: closed epics for the 5 done workstreams (with their steps and commits) plus open WPs for their follow-ups. |
| Q6 | GitHub integration | Yes (step 7). |
| Q7 | Language | English. |
| Q8 | Project | A **new project `pep-edit`** (`https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit`), created by the agent in step 1 through the API, **subproject of `peptide-editor`** (id 10). The draft plan targeted `peptide-editor` itself. |
| Q9 | Existing related projects | Left untouched: `peptide-editor` (10), `pypept-api` (5), `pypept-db` (3), `pep-edit-to-af3-compatible-input` (54), `nar-pep-edit` (46), `software-development` (9). |
| Q10 | Agent access | The built-in MCP server stays **disabled**. Use the community stdio server [`AndyEverything/openproject-mcp-server`](https://github.com/AndyEverything/openproject-mcp-server) (finding 12), with **REST API v3** (token from `.env`) as the fallback for whatever it lacks or gets wrong. |
| Q11 | Install of the community server | Outside the repos (`~/tools/openproject-mcp-server`), pinned to reviewed commit `a3a71f4`, its own `uv` venv; the client passes `OPENPROJECT_URL` and `OPENPROJECT_API_KEY`. Upgrading means re-reviewing the diff, since it holds an admin token. **Amended by Q16**: local branch `pep-edit-fixes` (`83c47b5`) on top of `a3a71f4`. |
| Q12 | Members of `pep-edit` | 8 members with role Member (the whole `peptide-editor` team, kept as is); Nicolas Chevrollier (user 6) is *Project admin* + Member. |
| Q13 | Versions | Monthly versions named `YYYY-MM` (start = 1st, end = last day), for work merged into `development` that month, plus an open `Backlog`. Created: `2026-12` (#5), `Backlog` (#6). |
| Q14 | Statuses used by the agent | Lean set: New (1) → In progress (7) → In testing (9) → Closed (12); also On hold (13) and Rejected (14). The other statuses are not used. |
| Q15 | WP ids in git | In the plan step table (a column `OP`), in `INDEX.md`, and as `OP#<id>` in commit messages (needed for the GitHub integration, step 7). |
| Q16 | Server bugs on 17.9 | Patch the local checkout, branch `pep-edit-fixes`. The patch is kept in this repo at `scripts/openproject/openproject-mcp-server-pep-edit-fixes.patch` (finding 14). |
| Q17 | Code integration (step 7) | **GitHub integration via pull requests**: OpenProject links PRs (not plain commits) that mention `OP#<id>`, so steps meant to show on their WP are pushed to GitHub and opened as a PR into `development` with the Task id in the description. Webhook identity: a **dedicated bot user** with a minimal role (View work packages, Add notes), not the admin token. GitLab integration not set up. Asked 2026-12-07. |

---

## 1. Current state (exploration report, 2026-12-07)

1. **The instance is reachable** from this machine. nginx with Caddy in front. `GET /api/v3/configuration` returns
   200 without auth (`hoursPerDay 8`, feature flags `builtInOAuthApplications`, `wikiEnhancements`).
   Every other API v3 resource returns `401 Unauthenticated`, including `/api/v3/projects/peptide-editor`.
   **Nothing about the project is readable without credentials.**
2. **The built-in MCP server is enabled** at `/mcp`. An unauthenticated `initialize` returns `401` with
   `WWW-Authenticate: Bearer realm="OpenProject API", resource_metadata=".../.well-known/oauth-protected-resource", scope="mcp"`.
   So the instance runs a recent OpenProject (17.x, the version that ships MCP).
3. **Auth options** (see the [MCP doc](https://www.openproject.org/docs/system-admin-guide/ai/mcp-server/)):
   - *Personal API token*: works for a local MCP client used by one person. Needs the admin setting
     "Enable API tokens". The token carries that user's permissions and can expire. It is sent as
     `Authorization: Bearer <token>` to `/mcp`, or as HTTP Basic `apikey:<token>` to `/api/v3`.
   - *OAuth*: `/.well-known/oauth-authorization-server` lists `authorization_code`, `client_credentials`
     and `refresh_token` grants and the scopes `api_v3 mcp bcf_v2_1 scim_v2`. There is **no dynamic client
     registration endpoint**, so an admin must create a confidential OAuth application with the `mcp` scope
     under *Administration → Authentication → OAuth applications*.
4. **MCP tools available by default** (an admin can disable or rename them): `search_projects`,
   `search_work_packages`, `get_work_package_form`, `create_work_package`, `update_work_package`,
   `create_work_package_comment`, `list_work_package_comments`, `create|update|delete_work_package_relation`,
   `list_work_package_relations`, `list_statuses`, `list_types`, `search_versions`, `search_users`,
   `search_labels`, `search_custom_fields`, `search_custom_field_items`, `search_time_entries`,
   `create|update|delete_time_entry`, `current_user`, `search_portfolios|programs`. Resources: `project`,
   `work_package`, `version`, `status(_list)`, `type(_list)`, `user`, `label`, `custom_field`.
   Work package IDs accept the numeric or the semantic/display ID.
5. **No wiki tool in MCP. The API v3 wiki is read-only**: `GET /api/v3/wiki_pages/{id}` plus its attachments.
   Creating or editing wiki pages by API needs a third-party plugin (for example
   [`openproject_wiki_api`](https://github.com/NODMaster/openproject_wiki_api), an admin install) or the web
   UI. The agent can still *write* the page content (Markdown) for a person to paste, or attach files.
6. **No versions, boards or Gantt tools in MCP** apart from `search_versions`. Creating versions/milestones
   and boards is UI work, or API v3 (`POST /api/v3/projects/{id}/versions`) with an `api_v3` token.
7. **Code hosting**: all three repos are on GitHub (`github.com/nchenche/pypept-api`, `pp-editor`,
   `pypept-db`; pypeptdb also has a GitLab `origin`). OpenProject has a
   [GitHub integration](https://www.openproject.org/docs/system-admin-guide/integrations/github-integration/):
   a PR or commit that mentions `OP#<id>` shows on the work package's *GitHub* tab. It needs an admin, a
   GitHub webhook to the instance and a GitHub token. Without it, code is shared as plain links to
   commits or PRs in comments and descriptions.
8. **Existing tracking in git**: `docs/dev/work/INDEX.md` plus one folder per workstream (5 so far, all
   `done`: embedding-refactor, ss-constraints, template-viewer, keep-matching-atoms,
   improvement-hydrogenation-handling). Each has numbered steps, commits and results, and follow-ups in
   `status.md` or plan §8. The prompts `.github/prompts/work-{new,next,handoff}.prompt.md` (wrapped by
   `.claude/skills/`) drive the sessions.
9. **No MCP client config in the repos yet** (`.vscode/` is untracked and holds only `settings.json`;
   there is no `.mcp.json`). This session's agent has no OpenProject tool.
10. **The first token test failed (2026-12-07)**: the `.env` token (64 hex chars, parsed correctly) is
    rejected by `/api/v3/users/me` (`401 You did not provide the correct credentials`) and by `/mcp`
    (`401 invalid_token`). Probable causes, to check in step 1: *Administration → API and webhooks →
    Enable API tokens* is off, the token is the RSS token rather than an *API* one, or it was revoked or has expired.
11. **Second token test passed (2026-12-07, new token)**: `/api/v3/users/me` → `nchevrollier`, `admin: true`;
    `coreVersion` **17.9.1**. 63 projects visible; **no `pep-edit` project yet** (404). Global statuses:
    New, In specification, Specified, Confirmed, To be scheduled, Scheduled, In progress, In testing,
    Tested, Test failed, Closed, On hold, Rejected, Developed. With a valid token, `/mcp` now answers
    `404 "MCP server is not available."`: the built-in MCP server is disabled in the admin settings (Q10:
    keep it off).
12. **Community MCP server** `AndyEverything/openproject-mcp-server` (MIT, Python ≥3.10, FastMCP, stdio
    entry `openproject-mcp-fastmcp.py`; HTTP and SSE variants too). Reviewed at `a3a71f4` (2026-03-13): 62 tools (listed in step 1)
    over API v3, incl. `create_project`/`update_project`/`add_subproject`, `create_version`/`list_versions`,
    `create_work_package`/`update_work_package`/`set_work_package_parent`/`list_work_package_children`,
    comments, relations, `create_news`, memberships and roles, time entries, and the `generate_weekly_report`,
    `list_overdue_work_packages` and `detect_blockers` reports. **No wiki tool** (finding 5 still holds). It
    reads `OPENPROJECT_URL`/`OPENPROJECT_API_KEY` (and calls `load_dotenv()` from its own dir) and makes
    HTTP calls only to `OPENPROJECT_URL`. The README says "early-stage, WIP": verify each tool we rely on,
    and fall back to REST.
13. **Resolved in step 2**: types Epic, Feature, Bug and User story enabled by the user on #67 (Task, Milestone and Phase were there already);
    modules enabled by the user in the UI (the API cannot read or write them).
    Still unknown: whether the GitHub integration module is installed (step 7), and the per-type status
    workflows (if a transition is refused, the update returns an error).
14. **Community server vs OpenProject 17.9 (step 2)**: 17.9 replaced the work package link `version` with
    the multi-valued `targetVersions` (plus `observedInVersions`). A PATCH with `version` returns 200 but is
    ignored. The server's `create_work_package`/`update_work_package` sent `version`, so `version_id` was
    silently dropped. `create_version` dropped `due_date` (the client read `end_date`). Both were fixed in the local
    patch (Q16). The list filter name is still `version` (`targetVersions` is not a valid filter).
    Verified OK: `create_work_package` (Epic, Task), `set_work_package_parent`, `update_work_package`
    (status 1→7→12; closing sets 100 %), `add_work_package_comment` (Markdown), `list_work_packages`
    (version filter), `delete_work_package`, `create_membership`, `update_membership`, `create_version`.
    `list_work_package_children` showed a child's previous status once (stale); re-read before relying on it.

## 2. Target design

### 2.1 Division of labour: git vs OpenProject

- **git stays the source of truth for the agent's working memory**: `plan.md` (design, `Qn` decisions)
  and `status.md` (handoff, gotchas, commands). These are too detailed and too agent-oriented for
  colleagues.
- **OpenProject is the shared view for humans**: what is planned, what is in progress, what is done, by
  whom, by when, with links to the commits, PRs and docs.

### 2.2 Mapping (proposal, confirmed or changed by Q3)

| git | OpenProject |
|---|---|
| Workstream `<slug>` | Work package of type *Epic* or *Feature* (subject = title, description = problem + goal + link to `plan.md` on GitHub) |
| Step `n` of a workstream | Child work package of type *Task* (subject `<slug> step n: <title>`, description = the step row's content and behaviour change) |
| Step state (`Next step`, done) | WP status (Q14): New 1 → In progress 7 → In testing 9 → Closed 12; On hold 13, Rejected 14 |
| Session handoff / step result | WP comment: commits, test counts, behaviour change, links |
| Follow-ups, bugs found along the way | New WPs (*Bug* / *Feature*), related to the epic |
| Release / merge into `development` | Monthly version `YYYY-MM` set on the WPs (Q13); unscheduled follow-ups go to `Backlog` |
| `INDEX.md` row | Epic WP status + version; the link to the WP is stored in `INDEX.md` and `status.md` |

### 2.3 Agent integration

- **MCP client config committed without secrets** (Q10, Q11; done in step 1, `10bb6b5`): both clients
  run `bash scripts/openproject/mcp-server.sh`, which sources the repo's `.env` (gitignored), checks
  `OPENPROJECT_API_KEY` and execs `~/tools/openproject-mcp-server/.venv/bin/python …/openproject-mcp-fastmcp.py`
  (override the dir with `OPENPROJECT_MCP_DIR`). `.vscode/mcp.json` passes `${workspaceFolder}/scripts/…`;
  `.mcp.json` passes `${CLAUDE_PROJECT_DIR:-.}/scripts/…`. So no client needs the env vars in its own
  environment. The token lives only in `.env`, never in git.
- **REST fallback**: a small documented `curl -u "apikey:$OPENPROJECT_API_KEY"` recipe (or a script under
  `scripts/openproject/`, if needed) for operations the MCP server lacks or gets wrong.
- **Prompts gain an optional OpenProject sync**, skipped when the tools are absent:
  - `work-new`: create the epic and one task per step, then write the WP ids into `plan.md` §3 and `INDEX.md`.
  - `work-next`: set the step's WP to *In progress* at the start.
  - `work-handoff`: comment the result on the step WP, close it, set the next one *In progress*.
- A short guide `docs/dev/project-management.md`: conventions (types, statuses, naming, versions,
  `OP#id` in commit messages), the setup of the token or OAuth, what is manual (wiki, boards).

### 2.4 Wiki and documentation

Wiki pages are written in Markdown by the agent, from the existing docs (`docs/*.md`, closed workstream
summaries), and published according to Q4 (the user pastes them; a plugin or a GitHub-only index were rejected).
Pages link to GitHub for code and details. Proposed wiki structure: *Overview* (what PEP-EDIT is,
architecture, repos), *Roadmap / current state* (links to queries and boards), *Changelog* (per version),
one page per closed workstream (summary, behaviour change, commits), *How to contribute / dev setup*.

### 2.5 Views for colleagues (UI configuration, guided)

Saved work package queries (*Open by version*, *In progress*, *Recently closed*), a status board
(*New / In progress / Review / Done*), the Gantt for epics with dates, a project overview page with
widgets (description, open WPs by type, the Gantt, the news), and optionally *News* posts at each merge
into `development`.

## 3. Steps

Each step is one session. Except steps 3 and 4 (prompt and docs edits in this repo), the output lives in
OpenProject; the "PR" is then the docs commit recording what was done.

| # | Repo | Title | Content | Behaviour change | OP |
|---|---|---|---|---|---|
| 1 | pypept-api (config) + OpenProject | Connect and create the project | Install the community server at `a3a71f4` (Q11), commit the `.vscode/mcp.json` and `.mcp.json` of §2.3 without secrets. In a fresh session, verify the tools (`test_connection`, `list_projects`, `list_types`, `list_statuses`). Create project `pep-edit` (name "PEP-EDIT", English description, parent `peptide-editor`, Q8) with the MCP or REST, then check the modules it enables (work packages, wiki, boards, Gantt, news). | Agent can read and write OpenProject; project exists | #415 |
| 2 | OpenProject | Survey and configure the project | Inventory of `pep-edit`: modules, types (an *Epic* type available?), statuses and workflow, members, custom fields. Enable the types and modules needed, create the first versions. Record it in `status.md`. Decide the final mapping (§2.2) with the user. | none | #414 |
| 3 | pypept-api (docs) | Conventions guide | `docs/dev/project-management.md`: mapping, naming, statuses, versions, `OP#id` references, the git ↔ OP sync rules, and the setup. Link it from `docs/dev/work/README.md`. | none | #416 |
| 4 | pypept-api (prompts) | Sync in the workstream prompts | Edit `work-new`, `work-next` and `work-handoff` (and the Claude skills if needed) for the optional sync of §2.3. Dry-run on this workstream: create its epic and step tasks. | Workstream sessions update OpenProject | #413 |
| 5 | OpenProject | Backfill | Per Q5: create the epics (closed) of the 5 done workstreams with their summary and commits, and open WPs for the known follow-ups (plan §8 / status follow-ups of each). Assign versions. | none | #412 |
| 6 | OpenProject (wiki) | Wiki | Per Q4: write the overview, roadmap, changelog and workstream pages, then publish them. | none | #411 |
| 7 | OpenProject (UI) | Views and GitHub integration | Guided UI setup of the queries, board and overview page (§2.5). Per Q6, set up the GitHub integration (admin) and check that a PR with `OP#id` shows on its WP. | none | #410 |

## 4. Test plan

No application code changes, so the pytest suite is not affected; run it only if a step touches code by
mistake. Validation is functional:
- Step 1: the MCP tools list in both clients, `test_connection` passes, `pep-edit` exists under
  `peptide-editor`; `git grep -n -E '[0-9a-f]{64}'` finds no token.
- Step 4: a dry-run on this workstream creates the expected WPs, and running it twice creates no duplicate
  (the sync is idempotent: look up `OP#id` in `plan.md` before creating).
- Steps 5 and 6: a colleague's view (a non-admin member account, or the user's checklist) finds the state,
  the next work and the docs without reading git.

## 5. Acceptance criteria

- From a new chat session, the agent can list the open WPs of `pep-edit`, create one, comment on it
  and change its status.
- Every new workstream has an epic plus step tasks in OpenProject, kept in sync by the prompts.
- A colleague can answer "what is being done, what is done, what comes next" from the project's overview
  page, board or Gantt and the wiki.

## 6. Risks

- **Credentials**: a token in a committed file, or in a chat log. Mitigation: env var or input prompt
  only, `.gitignore` check, and the agent never prints the token.
- **Token expiry** silently breaks the sync. Mitigation: the prompts treat a missing or failing MCP as
  "skip and note in `status.md`"; the setup is in the guide.
- **Admin dependencies**: API tokens enabled, the OAuth app, the wiki plugin and the GitHub integration
  each need an instance admin.
- **Double bookkeeping** (git and OP drift apart). Mitigation: one-way, git → OP, done by the prompts at
  defined moments. OP holds no information that the agent needs to work.
- **Agent writes are visible to colleagues**: mis-created WPs or noisy comments. Mitigation: the agent
  confirms before bulk creation (backfill) and keeps comments short.
- **Third-party MCP server with an admin token** (Q10): it can do anything the user can, including
  deleting projects (`delete_project`). Mitigations: pinned reviewed commit; the agent never calls delete tools
  without explicit confirmation; consider a dedicated non-admin "agent" user with a token restricted to
  `pep-edit` membership later (open follow-up).
- **The community server is WIP**: tools may be buggy against 17.9.1. Mitigation: REST fallback, verify
  each tool on first use in step 1/2, and record the broken ones in `status.md`.

## 7. Open questions

All answered (rounds 1–2, see Decisions). Kept for the record:

- Q1 Auth: personal API token (needs "Enable API tokens") or OAuth application (admin)? Is the user an
  instance admin or only a project admin?
- Q2 MCP clients to configure: VS Code Copilot, Claude Code, or both?
- Q3 Granularity: workstream = epic + step = task (§2.2), or one WP per workstream only?
- Q4 Wiki publishing: paste by hand, install a wiki-API plugin, or keep docs on GitHub with the wiki as an
  index?
- Q5 Backfill the 5 done workstreams and their follow-ups?
- Q6 Set up the GitHub integration (`OP#id` in PRs and commits)?
- Q7 Language of the OpenProject content for colleagues (French or English)?
