#!/usr/bin/env node
// tools/apply_concept_v7.mjs
// Safely bundles src/concept_derivation_v7.mjs into dist/engine.mjs (or --out path)
// preserving line 1 verbatim and enforcing the 2 MiB ceiling.
import fs from 'node:fs';

const args = process.argv.slice(2);
const getArg = (flag, def) => {
  const i = args.indexOf(flag);
  return i >= 0 && args[i + 1] ? args[i + 1] : def;
};
const inFile = getArg('--in', 'dist/engine.mjs');
const outFile = args.includes('--inplace') ? inFile : getArg('--out', 'dist/engine.v7.mjs');
const v7File = getArg('--v7', 'src/concept_derivation_v7.mjs');

const EXPECTED_HEADER = "import DATA from './data.json' with {type:'json'};";
let base = fs.readFileSync(inFile, 'utf8');
const firstLine = base.split(/\r?\n/)[0];
if (firstLine !== EXPECTED_HEADER) {
  throw new Error(`Header mismatch on line 1: ${firstLine}`);
}

// Strip any previous v7 injection block for clean idempotency
const START_MARK = '\n/*__V7_CONCEPT_START__*/\n';
const END_MARK = '\n/*__V7_CONCEPT_END__*/\n';
if (base.includes(START_MARK) && base.includes(END_MARK)) {
  const s = base.indexOf(START_MARK);
  const e = base.indexOf(END_MARK) + END_MARK.length;
  base = base.slice(0, s) + base.slice(e);
}

// Identify the final export default identifier cleanly
const expMatch = base.match(/(?:export\s+default\s+([A-Za-z_$][\w$]*)\s*;?|export\s*\{\s*([A-Za-z_$][\w$]*)\s+as\s+default\s*\}\s*;?)\s*$/);
if (!expMatch) {
  throw new Error('Could not locate final export default statement in ' + inFile);
}
const exportVar = expMatch[1] || expMatch[2];
const exportStart = expMatch.index;
const exportStmt = base.slice(exportStart);

// Prepare embedded IIFE from src/concept_derivation_v7.mjs using engine's existing __d3i inflateRawSync
let v7Src = fs.readFileSync(v7File, 'utf8');
v7Src = v7Src
  .replace(/^import\s*\{[^}]*\}\s*from\s*['"]node:zlib['"];?\s*\n?/m, '')
  .replace(/__v7Inflate/g, '__d3i')
  .replace(/\bexport\s+function\s+/g, 'function ');

const injected = `${START_MARK}(()=>{${v7Src}\ninstallConceptDerivationV7(${exportVar});})();${END_MARK}`;
const combined = base.slice(0, exportStart) + injected + exportStmt;

// Safety invariants
if (combined.split(/\r?\n/)[0] !== EXPECTED_HEADER) {
  throw new Error('Line 1 invariant violated after injection!');
}
const byteLen = Buffer.byteLength(combined, 'utf8');
if (byteLen > 2 * 1024 * 1024) {
  throw new Error(`Bundle exceeds 2 MiB hard ceiling: ${byteLen} bytes`);
}
if (new RegExp('\\(\\?&' + 'lt;[!|=]').test(combined)) {
  throw new Error('Detected escaped HTML entity in regex lookbehind!');
}

fs.writeFileSync(outFile, combined, 'utf8');
console.log(`[OK] Built ${outFile}: ${byteLen} bytes (${(byteLen / 1024 / 1024).toFixed(3)} MiB), exportVar=${exportVar}`);
