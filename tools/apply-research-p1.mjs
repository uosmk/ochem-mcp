#!/usr/bin/env node
/**
 * Safe, idempotent P1 patcher for uosmk/ochem-mcp (dist/engine.mjs).
 * Hardens MCP tool descriptions with DO / DO NOT call boundaries (AIRun-style)
 * without touching core chemistry logic or risking large-file truncation.
 *
 * Usage:
 *   node tools/apply-research-p1.mjs
 */

import fs from 'node:fs';
import path from 'node:path';
import { pathToFileURL } from 'node:url';

const ENGINE_PATH = path.resolve('dist/engine.mjs');
const REQUIRED_HEADER = "import DATA from './data.json' with {type:'json'};";
const MAX_BYTES = 2 * 1024 * 1024; // 2 MiB

const PATCHES = [
  {
    tool: 'react',
    oldStr: 'description:"기질과 시약으로 생성물을 반응 규칙으로 계산한다. 규칙에 없으면 ok:false를 준다(그때는 지어내지 말 것). certain:false면 warnings를 읽고 직접 판단한다. 입체 배치는 계산하지 않는다."',
    newStr: 'description:"기질과 시약으로 생성물을 반응 규칙으로 계산한다. 규칙에 없으면 ok:false를 준다(그때는 지어내지 말 것). certain:false면 warnings를 읽고 직접 판단한다. 입체 배치는 계산하지 않는다. [호출 경계] 개념 설명·원리 질문에는 호출 금지(ask_offline 사용), 산-염기 pKa 평형 비교에는 acid_base_equilibrium 사용. SMILES/시약이 모호하면 임의 추측 금지."'
  },
  {
    tool: 'ask_offline',
    oldStr: 'description:"질문 한 줄(및 선택적 이전 대화 상태 session_state)을 넣으면 AI 없이 결정론적 온톨로지·추론 엔진으로 답한다. 다중 턴 맥락 추적(Chemical DST)과 복합 다단계 계산을 지원한다."',
    newStr: 'description:"질문 한 줄(및 선택적 이전 대화 상태 session_state)을 넣으면 AI 없이 결정론적 온톨로지·추론 엔진으로 답한다. 다중 턴 맥락 추적(Chemical DST)과 복합 다단계 계산을 지원한다. [호출 경계] 순수 분자식·원자량·형식전하 단답은 molecule/atoms를, 정밀 단일 반응 생성물 계산은 react를 우선 사용."'
  },
  {
    tool: 'acid_base_equilibrium',
    oldStr: 'description:"산과 염기를 섞었을 때 평형 방향과 K를 준다."',
    newStr: 'description:"산과 염기를 섞었을 때 평형 방향과 K를 준다. [호출 경계] SN1/SN2/E1/E2 치환·제거 메커니즘 판별에는 호출 금지(substitution_elimination 사용)."'
  },
  {
    tool: 'substitution_elimination',
    oldStr: 'description:"SN1/SN2/E1/E2 가운데 주된 길, 섞이는 길, 까닭, 제거 생성물을 준다. reagent_class: strong_nucleophile(NaI,NaCN,NaN3,RSNa), strong_base(NaOH,NaOR), bulky_base(t-BuOK,DBU), weak(물,알코올)."',
    newStr: 'description:"SN1/SN2/E1/E2 가운데 주된 길, 섞이는 길, 까닭, 제거 생성물을 준다. reagent_class: strong_nucleophile(NaI,NaCN,NaN3,RSNa), strong_base(NaOH,NaOR), bulky_base(t-BuOK,DBU), weak(물,알코올). [호출 경계] 방향족 친전자성 치환(EAS) 지향성 질문에는 호출 금지(eas_position 사용)."'
  },
  {
    tool: 'synthesis_route',
    oldStr: 'description:"출발 물질에서 목표 물질까지, 가지고 있는 반응 규칙만으로 갈 수 있는 길을 찾는다(최대 3단계). 못 찾으면 found:false이고, 그때는 규칙 밖이라는 뜻이지 길이 없다는 뜻이 아니다."',
    newStr: 'description:"출발 물질에서 목표 물질까지, 가지고 있는 반응 규칙만으로 갈 수 있는 길을 찾는다(최대 3단계). 못 찾으면 found:false이고, 그때는 규칙 밖이라는 뜻이지 길이 없다는 뜻이 아니다. [호출 경계] 단일 시약 반응 확인에 남용 금지(react 사용)."'
  }
];

async function main() {
  let code = fs.readFileSync(ENGINE_PATH, 'utf8');

  const firstLine = code.split(/\r?\n/, 1)[0];
  if (firstLine !== REQUIRED_HEADER) {
    throw new Error(`Header invariant failed. Found: ${firstLine}`);
  }

  let applied = 0;
  let skipped = 0;

  for (const p of PATCHES) {
    if (code.includes(p.newStr)) {
      skipped++;
      continue;
    }
    const idx = code.indexOf(p.oldStr);
    if (idx === -1) {
      throw new Error(`Target description not found for tool: ${p.tool}`);
    }
    if (code.indexOf(p.oldStr, idx + 1) !== -1) {
      throw new Error(`Multiple matches found for tool: ${p.tool}`);
    }
    code = code.slice(0, idx) + p.newStr + code.slice(idx + p.oldStr.length);
    applied++;
  }

  const byteLen = Buffer.byteLength(code, 'utf8');
  if (byteLen >= MAX_BYTES) {
    throw new Error(`Bundle size invariant failed: ${byteLen} bytes >= 2 MiB`);
  }

  if (applied > 0) {
    fs.writeFileSync(ENGINE_PATH, code, 'utf8');
  }

  // Self-verification: dynamic import & smoke tests
  const mod = await import(pathToFileURL(ENGINE_PATH).href + '?v=' + Date.now());
  const T = mod.default;

  if (!T || !Array.isArray(T.LIST) || T.LIST.length !== 20) {
    throw new Error(`Tool count invariant failed: expected 20, got ${T?.LIST?.length}`);
  }

  const smoke = T.call('react', { substrate: 'CC=CCC', reagent: 'HBr' });
  if (!smoke || !smoke.ok) {
    throw new Error(`Smoke react test failed: ${JSON.stringify(smoke)}`);
  }

  console.log(JSON.stringify({
    ok: true,
    applied,
    skipped,
    bundleBytes: byteLen,
    toolCount: T.LIST.length,
    smokeRule: smoke.rule
  }, null, 2));
}

main().catch((err) => {
  console.error(err);
  process.exit(1);
});
