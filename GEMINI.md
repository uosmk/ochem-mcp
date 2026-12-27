# OChem MCP Engine — Repository & Operating Guide

This repository hosts the zero-cost offline organic/general chemistry MCP calculation engine served by the Supabase Edge Function `mcp`.

## Autonomous Operating Rules

1. **Parallel & safe sequencing:** Split independent work into parallel tasks; serialize edits that touch the same file (`dist/engine.mjs`, `dist/data.json`).
2. **Cloud-first execution:** Run long builds, CI, and remote coding in the cloud (Antigravity Remote Agents / GitHub Actions); reserve local execution only for tasks requiring local hardware.
3. **Minimal interruptions:** Proceed autonomously without asking for routine steps. Pause for explicit approval ONLY before irreversible actions (deletions, force push, production deploy, billing, external transmission).
4. **Verify before reporting done:** Always run `.agents/skills/verify/SKILL.md` (mirrored at `.claude/skills/verify/SKILL.md`) and include real command/CI output as evidence.
5. **Decision gates & concise reports:** Stop only when a real architectural choice is needed (present options + rationale). Keep reports short: **Done / Verified / Remaining / Needs Decision**.

## Hard Invariants (Never Violate)

1. **Line 1 of `dist/engine.mjs` must stay exact:**
   `import DATA from './data.json' with {type:'json'};`
   No leading comments, blank lines, or BOM.
2. **Bundle size limit:** Keep `dist/engine.mjs` strictly under **2.0 MiB** (recommended safety ceiling: **1.92 MiB**).
3. **Zero HTML entity leaks:** Never commit `&lt;`, `&gt;`, `&quot;`, `&amp;` inside JS regexes or syntax.
4. **Preserve all 20 read-only MCP tools** (`T.LIST.length === 20`) and Deno / Node 22 ESM compatibility.
5. **CI & live check:** Ensure `.github/workflows/ci.yml` (`OChem Engine CI`) passes and verify `https://ehcvmmtolsvdgwbfptkk.supabase.co/functions/v1/mcp` after deploy.

## Shared AI OS Context

- **Automation Hubs (Google Drive):** `AI_GitHub_Hub` v2.1 (1-min Apps Script bridge), `AI_Notion_Hub`, `AI_OS_Hub` (`Outbox_Log`).
- **Canonical Operating Standard:** Notion `제미나이 작업공간` / `Gemini 운영 기준`.
