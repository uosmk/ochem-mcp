#!/usr/bin/env node
// tools/test_concept_v7.mjs
// Automated verification for First-Principles Concept Acquisition & Causal Derivation v7
import fs from 'node:fs';
import path from 'node:path';
import { pathToFileURL } from 'node:url';
import { verifyV7Integrity } from '../src/concept_derivation_v7.mjs';

const target = process.argv[2] || 'dist/engine.v7.mjs';
const absPath = path.resolve(target);

// 1. Structural & bundle checks
const buf = fs.readFileSync(absPath);
const firstLine = buf.toString('utf8').split(/\r?\n/)[0];
const EXPECTED_HEADER = "import DATA from './data.json' with {type:'json'};";
if (firstLine !== EXPECTED_HEADER) throw new Error(`Line 1 mismatch: ${firstLine}`);
if (buf.length > 2 * 1024 * 1024) throw new Error(`Bundle > 2 MiB: ${buf.length}`);
console.log(`[PASS] Bundle invariants OK (${buf.length} bytes = ${(buf.length / 1024 / 1024).toFixed(3)} MiB)`);

// 2. Graph integrity check
const gCheck = verifyV7Integrity();
if (!gCheck.ok) throw new Error('V7 graph integrity failed: ' + JSON.stringify(gCheck.errors));
console.log(`[PASS] V7 graph integrity OK: ${gCheck.elements} elements, ${gCheck.nodes} nodes, ${gCheck.edges} edges, ${gCheck.competingRules} competing rules`);

// 3. Load built engine
const T = (await import(pathToFileURL(absPath).href)).default;
if (!Array.isArray(T.LIST) || T.LIST.length !== 20) {
  throw new Error(`Expected 20 MCP tools, got ${T.LIST && T.LIST.length}`);
}

let passed = 0, failed = 0;
const failures = [];

function check(label, fn) {
  try {
    fn();
    passed++;
  } catch (err) {
    failed++;
    failures.push(`${label}: ${err.message}`);
    console.error(`[FAIL] ${label}: ${err.message}`);
  }
}

function ask(q, expectAnswered, mustInclude = [], mustExclude = []) {
  const r = T.call('ask_offline', { question: q });
  if (!r || !r.ok) throw new Error(`Tool error: ${JSON.stringify(r)}`);
  if (Boolean(r.answered) !== expectAnswered) {
    throw new Error(`Expected answered=${expectAnswered}, got ${r.answered} (method=${r.method}, answer=${String(r.answer || '').slice(0, 120)})`);
  }
  const ans = String(r.answer || '');
  if (/ð\u009f\u0092¡|ðŸ’¡/.test(ans)) throw new Error('Mojibake detected in answer!');
  for (const s of mustInclude) {
    const ok = s instanceof RegExp ? s.test(ans) : ans.includes(s);
    if (!ok) throw new Error(`Missing expected pattern ${s} in answer: ${ans.slice(0, 160)}`);
  }
  for (const s of mustExclude) {
    const bad = s instanceof RegExp ? s.test(ans) : ans.includes(s);
    if (bad) throw new Error(`Found forbidden pattern ${s} in answer: ${ans.slice(0, 160)}`);
  }
  return r;
}

// === Category A: Compact & Standard Element Queries (118 Elements) ===
check('A1. s원자량 (no-space lowercase)', () => ask('s원자량', true, ['32.06', '황']));
check('A2. S 원자량 (spaced uppercase)', () => ask('S 원자량', true, ['32.06', '황']));
check('A3. 황의 원자량', () => ask('황의 원자량', true, ['32.06']));
check('A4. Fe2+ 전자배치 (ion 4s-first)', () => ask('Fe2+ 전자배치', true, ['3d⁶'], ['4s']));
check('A5. Cu 전자배치 (Aufbau exception)', () => ask('Cu 전자배치', true, ['4s¹', '3d¹⁰']));
check('A6. cl전기음성도 (no-space)', () => ask('cl전기음성도', true, ['3.16', '염소']));
check('A7. o원자가전자 (no-space)', () => ask('o원자가전자', true, ['6', '산소']));
check('A8. C 결합 몇 개', () => ask('탄소는 중성 분자에서 결합 몇 개 만드나요?', true, ['4개']));
check('A9. 16번 원소 원자번호', () => ask('원자번호 16번 원소는?', true, ['황', 'S']));

// === Category B: Periodic Trends, Anomalies, Polarity, Formula MW ===
check('B1. F, O, N, C 전기음성도 순서', () => ask('F, O, N, C 전기음성도 순서', true, [/F.*>.*O.*>.*N.*>.*C/]));
check('B2. O와 S 원자반지름 비교', () => ask('O와 S 중 원자반지름이 더 큰 원소와 이유는?', true, [/S.*>.*O/, '껍질']));
check('B3. N vs O 이온화 에너지 예외', () => ask('왜 질소(N)가 산소(O)보다 제1이온화 에너지가 더 큰가요?', true, ['1402', '1314', /반발|2p/]));
check('B4. Be vs B 이온화 에너지 예외', () => ask('Be와 B 중 제1이온화 에너지가 더 큰 이유는?', true, ['899', '801']));
check('B5. C-O 결합 극성', () => ask('C-O 결합 극성 분석해줘', true, ['0.89', '극성 공유결합']));
check('B6. C-H 결합 극성', () => ask('C-H 결합은 극성 결합인가요?', true, ['0.35', /비극성|무극성/]));
check('B7. h2so4분자량 (compact lowercase)', () => ask('h2so4분자량', true, ['98.08']));
check('B8. Ca(OH)2 몰질량 (parentheses)', () => ask('Ca(OH)2 몰질량', true, ['74.09']));
check('B9. CuSO4·5H2O 분자량 (hydrate)', () => ask('CuSO4·5H2O 분자량', true, ['249.6']));

// === Category C: Multi-Hop First-Principles Causal Derivations ===
check('C1. 왜 sp 혼성 탄소가 sp3보다 산성이 더 강한가요?', () => {
  const r = ask('왜 sp 혼성 탄소가 sp3보다 산성이 더 강한가요?', true, ['50%', '짝염기', /25/], ['H₃PS']);
  if (r.state && Array.isArray(r.state.activeMolecules) && r.state.activeMolecules.some(m => m.formula === 'H₃PS')) {
    throw new Error('State polluted with H3PS!');
  }
});
check('C2. 공액 → UV 최대 흡수 파장', () => ask('왜 공액이 길어지면 UV 최대 흡수 파장이 길어지나요?', true, ['HOMO', 'LUMO']));
check('C3. 극성 비양성자성 용매 → SN2 속도', () => ask('극성 비양성자성 용매에서 SN2 반응 속도가 왜 빨라지나요?', true, ['용매화', '친핵성']));
check('C4. 가지치기 → 끓는점', () => ask('사슬에 가지가 많아지면 끓는점이 왜 낮아지나요?', true, ['분산력', '표면적']));
check('C5. 공액 → IR 파수 저하', () => ask('공액 카보닐은 왜 IR 흡수 파수가 낮아지나요?', true, ['공액', /파수|이중결합/]));
check('C6. 유효핵전하 → 원자 반지름', () => ask('유효핵전하가 커지면 왜 원자 반지름이 작아지나요?', true, ['유효핵전하', '작아']));
check('C7. 촉매 → 활성화 에너지 & 반응 속도', () => ask('촉매가 활성화 에너지와 반응 속도에 미치는 영향은?', true, ['활성화 에너지', '반응 속도']));
check('C8. 할로젠 EAS 이중성', () => ask('할로젠 치환기는 왜 비활성화기인데 ortho/para 지향인가요?', true, ['유도', '공명']));
check('C9. HI vs HF 산성도 (크기 > EN)', () => ask('HI가 HF보다 왜 더 강한 산인가요?', true, ['크기', /반지름|분산/]));
check('C10. 공명 vs 유도 우선순위', () => ask('공명 효과와 유도 효과가 충돌할 때 왜 공명이 보통 이기나요?', true, ['공명', '유도']));
check('C11. SN2 vs E2 경쟁', () => ask('SN2와 E2가 경쟁할 때 무엇이 주경로를 결정하나요?', true, ['SN2', 'E2']));

// === Category D: Anti-Collision Guards (Must NOT misfire as Element!) ===
check('D1. s 오비탈 (must not be Sulfur mass)', () => ask('s 오비탈이란 무엇인가요?', true, [/오비탈|구형|s/], ['32.06']));
check('D2. R/S 배치 (must not be Sulfur)', () => ask('CIP 우선순위 규칙으로 R/S 배치 판별 기준 알려줘', true, ['CIP'], ['32.06']));
check('D3. SN2 메커니즘 (must not be Sulfur/Nitrogen)', () => ask('SN2 반응 메커니즘 설명해줘', true, ['SN2'], ['32.06']));

// === Category E: Anti-Hallucination Abstention Guards ===
check('E1. 날씨 (off-topic abstain)', () => ask('오늘 서울 날씨 어때?', false));
check('E2. 김치찌개 레시피 (off-topic abstain)', () => ask('김치찌개 레시피 알려줘', false));
check('E3. 가짜 반응명 (fake term abstain)', () => ask('가나다-마바사 반응이 뭐야?', false));

// === Category F: JSON-RPC 2.0 + All 20 MCP Tools Smoke Test ===
check('F1. JSON-RPC tools/call ask_offline s원자량', () => {
  const rpcRes = T.rpc({ jsonrpc: '2.0', id: 77, method: 'tools/call', params: { name: 'ask_offline', arguments: { question: 's원자량' } } });
  const sc = rpcRes && rpcRes.result && rpcRes.result.structuredContent;
  if (!sc || !sc.answered || !String(sc.answer).includes('32.06')) {
    throw new Error('RPC ask_offline failed: ' + JSON.stringify(rpcRes));
  }
});

const SMOKE_TOOLS = [
  ['molecule', { molecule: 'CC(=O)O' }],
  ['compare', { property: 'acidity', molecules: ['CC(=O)O', 'CCO'] }],
  ['react', { substrate: 'CC=CCC', reagent: 'HBr' }],
  ['substitution_elimination', { substrate: 'CC(C)Br', reagent_class: 'strong_base' }],
  ['eas_position', { arene: 'Cc1ccccc1' }],
  ['cip_priority', { groups: ['OH', 'CHO', 'CH2OH', 'H'] }],
  ['acid_base_equilibrium', { acid: 'CC(=O)O', base: '[OH-]' }],
  ['numbers', { kind: 'ph_fraction', pH: 5, pKa: 4.76 }],
  ['same_molecule', { a: 'CCO', b: 'OCC' }],
  ['name', { molecule: 'CC(C)O' }],
  ['atoms', { molecule: 'CCOC' }],
  ['count_isomers', { formula: 'C4H10' }],
  ['stereoisomers', { molecule: 'CC(O)C(O)C' }],
  ['spectra', { molecule: 'CC(=O)OC' }],
  ['synthesis_route', { from: 'CC=C', to: 'CC(Br)C', max_steps: 1 }],
  ['stereochemistry', { smiles: 'C[C@H](O)CC' }],
  ['stereo_relation', { a: 'C[C@H](O)CC', b: 'C[C@@H](O)CC' }],
  ['reason_from_text', { text: 'A가 오르면 B가 줄어든다.', question: 'A가 오르면 B는?' }],
  ['search_notes', { query: 'SN2', limit: 2 }],
  ['ask_offline', { question: '아세트산과 에탄올 중 뭐가 더 센 산이야?' }]
];

for (const [name, args] of SMOKE_TOOLS) {
  check(`Tool smoke: ${name}`, () => {
    const r = T.call(name, args);
    if (!r || !r.ok) throw new Error(JSON.stringify(r));
  });
}

console.log(`\n=== V7 VERIFICATION SUMMARY: ${passed}/${passed + failed} PASSED (FAILED: ${failed}) ===`);
if (failed > 0) {
  console.error('Failures:\n' + failures.map(x => ' - ' + x).join('\n'));
  process.exit(1);
}
