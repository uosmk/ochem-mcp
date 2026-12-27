# OChem MCP Engine — Repository Guide (Antigravity & AI OS)

This repository hosts the zero-cost offline organic/general chemistry MCP calculation engine served by the Supabase Edge Function `mcp`.

## Hard Invariants (Never Violate)

1. **Line 1 of `dist/engine.mjs` must stay exact:**
   `import DATA from './data.json' with {type:'json'};`
   Do not add comments, blank lines, or BOM before line 1. The Supabase Edge Function replaces `/^import DATA from/` without the multiline flag.
2. **Bundle size limit:** Keep `dist/engine.mjs` strictly under **2.0 MiB** (recommended safety ceiling: **1.92 MiB**).
3. **Zero HTML entity leaks:** Never commit escaped HTML entities (`&lt;`, `&gt;`, `&quot;`, `&amp;`) inside regex lookbehinds or JS syntax.
4. **Preserve all 20 read-only MCP tools** (`T.LIST.length === 20`) and Deno / Node 22 ESM compatibility.
5. **No regressions:** Before merging to `main`, ensure `.github/workflows/ci.yml` (`OChem Engine CI`) passes and verify the live MCP endpoint (`https://ehcvmmtolsvdgwbfptkk.supabase.co/functions/v1/mcp`).

## Shared AI OS Context

- **Automation Hubs (Google Drive):** `AI_GitHub_Hub` (1-min Apps Script bridge), `AI_Notion_Hub` (Notion sync), `AI_OS_Hub` (`Outbox_Log` & multi-agent coordination).
- **Canonical Operating Standard:** Notion `제미나이 작업공간` / `Gemini 운영 기준`.
