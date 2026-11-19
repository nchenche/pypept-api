---
name: work-handoff
description: Close a work session on a multi-session workstream - update status.md (progress, handoff, next-step brief, gotchas), INDEX.md, plan decisions, and commit the docs. Use before ending a workstream session, when a step stops mid-way, or before context runs out.
argument-hint: "[workstream-slug]"
---

Workstream: `$ARGUMENTS`. If it is empty, use the one worked on in this session.

Read `.github/prompts/work-handoff.prompt.md` and follow it exactly. It is the shared source of truth with Copilot. Its links are relative to `.github/prompts/`.

Claude Code adaptations:
- Write the handoff for a reader with zero context, which can be a Copilot session as well as a Claude session. Do not refer to "this conversation".
- Facts about the workstream go in `status.md`/`plan.md`, never in Claude auto-memory. Save to auto-memory only a lesson about how the user likes to work that applies to other workstreams too.
- If you stop mid-step, mark the step `in progress` and name any uncommitted files and their repository.
