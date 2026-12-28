#!/usr/bin/env node
/**
 * Independent failure-stage classifier for uosmk/ochem-mcp.
 * Classifies abstentions and errors into AIRun-style failureStage categories
 * without modifying dist/engine.mjs or tools/score.mjs.
 *
 * Usage:
 *   node tools/classify-failures.mjs [input.json]
 *
 * Input JSON format (array of cases):
 *   [{ "id": "q1", "tool": "react", "args": { "substrate": "CC=CCC", "reagent": "HBr" } }]
 */

import fs from 'node:fs';
import T from '../dist/engine.mjs';

export function classifyResult(tool, res) {
  if (!res || typeof res !== 'object') {
    return 'INPUT_PARSE';
  }
  const msg = [
    res.error || '',
    res.method || '',
    ...(Array.isArray(res.why) ? res.why : []),
    ...(Array.isArray(res.warnings) ? res.warnings : []),
  ].join(' ').toLowerCase();

  if (res.ok && res.answered !== false && !res.abstained && !res.error) {
    return 'SUCCESS';
  }
  if (msg.includes('의미정합성게이트') || msg.includes('환각 방지') || msg.includes('semantic')) {
    return 'SEMANTIC_GATE_ABSTAIN';
  }
  if (msg.includes('parse') || msg.includes('smiles') || msg.includes('형식') || msg.includes('파싱')) {
    return 'INPUT_PARSE';
  }
  if (msg.includes('시약') || msg.includes('reagent')) {
    return 'REAGENT_UNMAPPED';
  }
  if (msg.includes('찾을 수 없') || msg.includes('unknown') || msg.includes('not found') || msg.includes('사전')) {
    return 'ENTITY_UNRESOLVED';
  }
  if (msg.includes('동일') || msg.includes('일부만 반응') || msg.includes('no reaction')) {
    return 'NO_REACTION_OR_PARTIAL';
  }
  return 'RULE_MISSING';
}

function runSample() {
  const sampleCases = [
    { id: 'smoke-react', tool: 'react', args: { substrate: 'CC=CCC', reagent: 'HBr' } },
    { id: 'smoke-ask', tool: 'ask_offline', args: { question: '왜 sp 혼성 탄소가 sp3보다 산성이 더 강한가요?' } },
    { id: 'abstain-check', tool: 'ask_offline', args: { question: 's원자량' } },
  ];

  const inputPath = process.argv[2];
  const cases = inputPath ? JSON.parse(fs.readFileSync(inputPath, 'utf8')) : sampleCases;

  const counts = {};
  const details = [];

  for (const c of cases) {
    const res = T.call(c.tool, c.args || {});
    const stage = classifyResult(c.tool, res);
    counts[stage] = (counts[stage] || 0) + 1;
    if (stage !== 'SUCCESS') {
      details.push({ id: c.id, tool: c.tool, stage, error: res?.error || res?.method || null });
    }
  }

  console.log(JSON.stringify({ total: cases.length, counts, details }, null, 2));
}

runSample();
