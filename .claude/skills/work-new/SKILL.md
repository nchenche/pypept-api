---
name: work-new
description: Start a new multi-session workstream (fix, improvement or refactor of a feature) - explore the code, write plan.md and status.md from the templates, register in INDEX.md, ask design questions. Planning only, no code changes. Use when the user wants to plan work too large for one session.
argument-hint: "<slug> <goal description>"
disable-model-invocation: true
---

Request: `$ARGUMENTS`

Read `.github/prompts/work-new.prompt.md` and follow it exactly. It is the shared source of truth with Copilot. Read `${input:request:...}` in it as the request above. Its links are relative to `.github/prompts/`.

Claude Code adaptations:
- Explore directly with Read/Grep/Bash. Use an Explore subagent only if the user asks for it.
- Ask the open questions with AskUserQuestion, in batches of up to 4. Record each answer as a `Qn` row.
- Do not change code until the user approves the plan.
