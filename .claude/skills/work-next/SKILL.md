---
name: work-next
description: Continue a multi-session workstream by exactly one step (PR) - orient from status.md, implement, validate, then hand off and commit. Use when the user says "next", "continue", or names a workstream or step (e.g. "PR 12", "embedding-refactor").
argument-hint: "[workstream-slug]"
---

Workstream: `$ARGUMENTS`. If it is empty, use the single `active` one in `docs/dev/work/INDEX.md`, or ask the user.

Read `.github/prompts/work-next.prompt.md` and follow it exactly. It is the shared source of truth with Copilot. Read `${input:workstream:...}` in it as the workstream above. Its links are relative to `.github/prompts/`.

Claude Code adaptations:
- "Ask the user": use the AskUserQuestion tool.
- In step 2 (Confirm scope), give the 3–5 bullet restatement, then continue without waiting, unless something is ambiguous or conflicts with the code.
- For a step in a sibling repository (pp-editor, pypept-db), work in that path. Commit code there and the workstream docs here, in separate commits.
- Before you report results, use the `superpowers:verification-before-completion` discipline: give real test counts from the junit XML or the `npm test` output.
- Finish with the `work-handoff` skill steps (they are part of step 5).
