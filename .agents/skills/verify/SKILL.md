---
name: verify
description: Self-verify uosmk/ochem-mcp engine invariants, ESM/Deno compatibility, 20 MCP tools, boundary cases, and live Supabase MCP endpoint before reporting completion.
---
# Verify — `uosmk/ochem-mcp`

Run every check below after any code or data change and include concrete command outputs as evidence in the final report.

## 1. Run & Smoke Check (Local / Cloud Shell)

```bash
node -e "
  const fs = require('fs');
  const buf = fs.readFileSync('dist/engine.mjs');
  const first = buf.toString('utf8').split(/\r?\n/)[0];
  const expected = \"import DATA from './data.json' with {type:'json'};\";
  if (first !== expected) throw new Error('Header mismatch: ' + first);
  if (buf.length > 2 * 1024 * 1024) throw new Error('Exceeds 2 MiB: ' + buf.length);
  if (/\(\?&lt;[!|=]/.test(buf.toString('utf8'))) throw new Error('HTML entity leak in regex');
  console.log('OK header & size:', buf.length, 'bytes');
"
```

```bash
node --input-type=module -e "
  import T from './dist/engine.mjs';
  if (!Array.isArray(T.LIST) || T.LIST.length !== 20) throw new Error('Tool count: ' + T.LIST?.length);
  const r = T.call('react', { substrate: 'CC=CCC', reagent: 'HBr' });
  if (!r || !r.ok) throw new Error('react failed: ' + JSON.stringify(r));
  console.log('OK tools:', T.LIST.length, '| react ok:', r.ok);
"
```

## 2. Boundary Conditions to Break-Test

- Empty or malformed SMILES input to `react` / lookup tools (must return structured error, never crash the process).
- Bundle size safety ceiling: warn if `dist/engine.mjs` exceeds `1.92 MiB`, fail if `>= 2.0 MiB`.
- Live Supabase MCP endpoint (`https://ehcvmmtolsvdgwbfptkk.supabase.co/functions/v1/mcp`) `tools/list` returns 20 tools after deployment.

## 3. Pass Criteria

- Header, size (< 2 MiB), and zero HTML entity check exit 0.
- All 20 MCP tools load in Node 22 ESM and smoke `react` returns `ok: true`.
- GitHub Actions `OChem Engine CI` passes on the pushed commit.
