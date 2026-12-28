#!/usr/bin/env node
/**
 * Regression tests for 3 chemistry verification bugs + ask_offline schema invariants.
 */
import assert from 'node:assert/strict';
import T from '../dist/engine.mjs';

const results = [];

function check(name, fn) {
  try {
    const info = fn();
    results.push({ name, ok: true, info });
  } catch (err) {
    results.push({ name, ok: false, error: err.message });
  }
}

// Schema invariant: ask_offline normal response
check('schema: ask_offline ethanol', () => {
  const r = T.call('ask_offline', { question: '에탄올의 작용기는?' });
  assert.equal(r.ok, true);
  assert.equal(r.answered, true);
  assert.equal(typeof r.answer, 'string');
  assert.equal(typeof r.session_state, 'string');
  assert.equal(r.state?.activeMolecules?.[0]?.smiles, 'CCO');
  return r.answer.slice(0, 40);
});

// Bug 1: p-methylcyclohexylbenzene + NBS, light should preserve aromatic ring
check('bug1: p-methylcyclohexylbenzene + NBS, light', () => {
  const r = T.call('react', { substrate: 'Cc1ccc(C2CCCCC2)cc1', reagent: 'NBS, light' });
  assert.equal(r.ok, true);
  const prods = (r.products || []).flat().map(p => p.smiles);
  assert.ok(prods.length > 0, 'no products');
  assert.ok(!prods.some(s => s.includes('C(=C2CCCCC2)')), `aromatic ring broken: ${prods.join(', ')}`);
  return prods;
});

// Bug 2: 2,5-dimethylhexanedioic acid IUPAC naming
check('bug2: 2,5-dimethylhexanedioic acid naming', () => {
  const r = T.call('name', { molecule: 'CC(CCC(C)C(=O)O)C(=O)O' });
  assert.equal(r.ok, true);
  assert.equal(r.iupac_name, '2,5-dimethylhexanedioic acid');
  return r.iupac_name;
});

// Bug 3: 3-methylhexan-3-ol dehydration products & naming
check('bug3: 3-methylhexan-3-ol dehydration', () => {
  const r = T.call('react', { substrate: 'CCCC(C)(O)CC', reagent: 'H2SO4, heat' });
  assert.equal(r.ok, true);
  const prods = (r.products || []).flat();
  const names = prods.map(p => p.name).filter(Boolean);
  assert.ok(!names.includes('4-methylhex-3-ene'), `misnamed as 4-methylhex-3-ene: ${names.join(', ')}`);
  return { count: prods.length, prods };
});

console.log(JSON.stringify(results, null, 2));
const failed = results.filter(r => !r.ok);
if (failed.length) {
  console.error(`Failed ${failed.length}/${results.length} checks.`);
  process.exit(1);
}
