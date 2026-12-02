#!/usr/bin/env bash
# SessionStart hook: inject workstream orientation into context (startup, resume, clear, compact).
# Output is short on purpose; the full protocol lives in docs/dev/work/README.md.
cd "${CLAUDE_PROJECT_DIR:-$(dirname "$0")/../..}" || exit 0
idx=docs/dev/work/INDEX.md
[ -f "$idx" ] || exit 0

echo "## Workstreams (from $idx)"
grep -E '^\| \[' "$idx" | grep -E '`(active|planning|paused)`' || echo "(no open workstream)"
echo
echo "Repo: branch \`$(git branch --show-current 2>/dev/null)\`, head \`$(git log -1 --format='%h %s' 2>/dev/null)\`,"
echo "$(git status --porcelain 2>/dev/null | grep -vc '^??') modified tracked file(s)."

for s in docs/dev/work/*/status.md; do
  [ -f "$s" ] || continue
  case "$s" in */_templates/*) continue;; esac
  grep -qE '^State: `(active|planning)`' "$s" || continue
  echo
  echo "### $(dirname "$s" | xargs basename): $(grep -m1 '^State:' "$s")"
  awk '/^## Next step/{f=1;next} f&&/^\*\*/{print;exit}' "$s"
done
echo
echo "If the user says \"next\"/\"continue\" or names a workstream, use the work-next skill. Before ending a workstream session, use work-handoff."
