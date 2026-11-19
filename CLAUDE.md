# pypept-api: Claude Code instructions

The repository conventions are shared with GitHub Copilot and live in one file. Edit that file, not this one:

@.github/copilot-instructions.md

## Claude Code specifics

### Workstreams (multi-session work)
- Protocol: [docs/dev/work/README.md](docs/dev/work/README.md). Index: [docs/dev/work/INDEX.md](docs/dev/work/INDEX.md).
- At startup (and after `/clear` or compaction), a SessionStart hook (`.claude/hooks/session-context.sh`) prints the open workstreams, the branch and each workstream's next step. This is orientation only. Still read `status.md` before you work.
- Skills (they wrap `.github/prompts/*.prompt.md`, which hold the actual steps):
  - `/work-new <slug> <goal>` plans a new workstream. No code.
  - `/work-next [slug]` does exactly one step, then the handoff.
  - `/work-handoff [slug]` closes the session: update `status.md` and `INDEX.md`, then commit.
- Where to keep what:
  - Workstream facts (progress, decisions, gotchas, next step) go **only** in the workstream's `status.md`/`plan.md`, in git, so Copilot sessions see them too.
  - Claude's auto-memory (`~/.claude/projects/.../memory/`) is only for cross-workstream preferences about how the user likes to work.
- Ask design questions with the AskUserQuestion tool and record each answer as a `Qn` row in `plan.md`.
- Sibling repositories (`/home/nche/projects/pp-editor`, `/home/nche/projects/pypept-db`) are added as working directories in `.claude/settings.json`. Commit there separately, and commit the workstream docs here.

### Commands
- Tests: `/home/nche/.virtualenvs/pypept-api/bin/python -m pytest -p no:cacheprovider tests --junitxml=/tmp/junit.xml -q`. The output is noisy with Mongo logs, so read the counts from the junit XML. The expected counts and known failures are in the active workstream's `status.md`.
- Do not push unless asked.
