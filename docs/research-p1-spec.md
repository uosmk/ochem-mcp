# Research P1 Specification (`uosmk/ochem-mcp`)

> **Status:** Draft on `feat/research-p1` (additive-only; `main` and `dist/engine.mjs` untouched)  
> **References:** AIRun (arXiv:2612.21382v2), Bridging Protocol and Production (arXiv:2603.13417), DianShi-RxnDB (arXiv:2609.06703v2), AskChem (arXiv:2607.28618)

## 1. MCP Tool Description Hardening (`tools/list`)

Apply failure-driven tool description boundaries (DO / DO NOT anti-patterns) to reduce external agent mis-invocations without altering core chemistry logic.

| Tool | Primary Scope (DO) | Anti-Pattern / Boundary (DO NOT) |
| :--- | :--- | :--- |
| `react` | Single/multi-step product prediction (`substrate`, `reagent`) | Do not call for concept explanations (`ask_offline`) or pKa comparison (`acid_base_equilibrium`). Do not guess ambiguous SMILES. |
| `ask_offline` | Natural-language concept Q&A, mechanism intuition, comparisons | Do not use as primary calculator for pure formula/atom counts (`atoms`) or deterministic product prediction (`react`). |
| `acid_base_equilibrium` | Acid-base equilibrium direction and pKa dominance | Do not call for SN1/SN2/E1/E2 competition (`substitution_elimination`). |
| `substitution_elimination` | Haloalkane/alcohol SN1/SN2/E1/E2 mechanism competition | Do not call for electrophilic aromatic substitution (`eas_position`). |
| `synthesis_route` | Multi-step retrosynthesis / forward route planning | Do not overuse for single-reagent transformations (`react`). |

## 2. Backward-Compatible `failureStage` Taxonomy

Keep all existing response keys (`ok`, `answered`, `abstained`, `answer`, `why`, `state`, `session_state`) unchanged. Add an optional `failureStage` enum string when abstaining or failing:

1. `INPUT_PARSE` — SMILES or reagent string failed to parse.
2. `ENTITY_UNRESOLVED` — Molecule name or term not found in `dist/data.json`.
3. `REAGENT_UNMAPPED` — Reagent parsed but no normalized reagent mapping exists.
4. `RULE_MISSING` — Valid substrate and reagent, but no matching reaction rule exists.
5. `SEMANTIC_GATE_ABSTAIN` — Blocked by Agent 5 semantic coherence gate to prevent hallucination.
6. `NO_REACTION_OR_PARTIAL` — Product identical to substrate or only partial multi-molecule reaction occurred.

## 3. Rollout & Merge Safety

- Keep `main` frozen while `haru-ochem/haru-ochem.github.io` is being updated via Antigravity.
- Verify `dist/engine.mjs` invariants via GitHub Actions CI before any future merge:
  - Line 1 verbatim: `import DATA from './data.json' with {type:'json'};`
  - Bundle size < 2 MiB
  - Exact 20 MCP tools in `T.LIST`
  - Smoke `react` test passing
