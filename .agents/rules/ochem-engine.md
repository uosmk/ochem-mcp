---
trigger: always_on
description: Enforce dist/engine.mjs header, 2 MiB size ceiling, ESM/Deno compatibility, and CI verification for uosmk/ochem-mcp.
---

# OChem Engine Safety Rules

- Always keep line 1 of `dist/engine.mjs` verbatim as `import DATA from './data.json' with {type:'json'};` with zero leading comments or blank lines.
- Always verify `dist/engine.mjs` is under `2,097,152` bytes (2 MiB) and passes `node --input-type=module -e "import T from './dist/engine.mjs'; console.log(T.LIST.length);"` before committing.
- Never introduce unescaped HTML entities (such as `(?&lt;!`) into JavaScript regexes or strings.
- Prefer Pull Requests or branch commits for large engine updates so `OChem Engine CI` validates the bundle before merging into `main`.
