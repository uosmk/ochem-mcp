/* 채점기 v2 — 생성물 목록과 정답 분할 목록을 멀티셋으로 맞춘다.
   ok=1 완전 일치(개수까지) / ok=2 부분·부생성물 포함 일치 / ok=0 오답 */
import fs from 'fs';

const ENGINE = process.argv[2] || 'engine.mjs';
const OUT = process.argv[3] || 'score.json';
const T = (await import('./' + ENGINE)).default;
const Q = JSON.parse(fs.readFileSync('/home/claude/eng/q.json', 'utf8'));
const norm = s => String(s || '').replace(/^§/, '').trim();

/* same_molecule 캐시 */
const memo = new Map();
const same = (a, b) => {
  if (a === b) return true;
  const k = a < b ? a + '\u0000' + b : b + '\u0000' + a;
  if (memo.has(k)) return memo.get(k);
  let v = false;
  try { const r = T.call('same_molecule', { a, b }); v = !!(r && r.ok && r.same_connectivity); } catch (e) { v = false; }
  memo.set(k, v);
  return v;
};

/* 멀티셋 매칭: want의 각 분자를 cand의 서로 다른 한 자리에 그리디로 붙인다 */
function matchMulti(cand, want) {
  const used = new Array(cand.length).fill(false);
  let hit = 0;
  for (const w of want) {
    const i = cand.findIndex((c, k) => !used[k] && same(c, w));
    if (i >= 0) { used[i] = true; hit++; }
  }
  return { hit, extra: used.filter(x => !x).length };
}

/* 후보 생성물 묶음(products[i] = 한 벌의 조각들) 가운데 가장 잘 맞는 것 */
function grade(products, wantStr) {
  const want = norm(wantStr).split('.').map(s => s.trim()).filter(Boolean);
  let best = { ok: 0, hit: 0, extra: 0, idx: -1 };
  products.forEach((set, idx) => {
    const cand = set.map(x => x.smiles);
    const { hit, extra } = matchMulti(cand, want);
    const ok = (hit === want.length && extra === 0) ? 1 : (hit > 0 ? 2 : 0);
    const better = ok === 1 ? 3 : ok === 2 ? 2 : 0;
    const bestScore = best.ok === 1 ? 3 : best.ok === 2 ? 2 : 0;
    if (better > bestScore || (better === bestScore && hit > best.hit)) best = { ok, hit, extra, idx };
  });
  return { ...best, wantN: want.length };
}

/* 정답 칸이 분자가 아닌 문제(예: "?")는 채점 대상에서 뺀다 */
const parsable = s => { try { const r = T.call('same_molecule', { a: s, b: s }); return !!(r && r.ok); } catch (e) { return false; } };

const rows = [];
function run(q, sub, rea, wantStr, kind) {
  const wp = norm(wantStr).split('.').map(s => s.trim()).filter(Boolean);
  if (!wp.length || !wp.every(parsable)) {
    rows.push({ id: q.id, u: q.u, t: kind, in: sub + ' + ' + rea, want: wantStr, st: 'unscorable' });
    return;
  }
  let r;
  try { r = T.call('react', { substrate: sub, reagent: rea }); }
  catch (e) { r = { ok: false, message: String(e) }; }
  const base = { id: q.id, u: q.u, t: kind, in: sub + ' + ' + rea, want: wantStr };
  if (!r || !r.ok) {
    rows.push({ ...base, st: 'abstain', why: String((r && r.message) || '').slice(0, 110) });
    return;
  }
  const products = (r.products || []).map(set => Array.isArray(set) ? set : [set]);
  const g = grade(products, wantStr);
  const flat = products.flat().map(x => x.smiles);
  rows.push({
    ...base,
    st: r.certain ? 'confident' : 'uncertain',
    ok: g.ok, hit: g.hit, extra: g.extra, wantN: g.wantN,
    firstSetOk: g.idx === 0,
    rule: r.rule,
    got: flat.slice(0, 4).join(' / '),
    nSet: products.length,
    warn: (r.warnings || []).join(' ').slice(0, 140)
  });
}

for (const q of Q.filter(q => q.t === 'draw' && q.x && q.f && q.g)) run(q, norm(q.f), q.x, q.g, 'draw');
for (const q of Q.filter(q => q.rx && q.rx.length === 3 && q.rx[1] && q.rx[1] !== '?' && q.rx[1] !== '가열')) {
  const [f, x, g] = q.rx;
  run(q, norm(f), x, g, 'rx');
}

/* 중복 문제: 기질+시약+정답이 같은 것들 */
const seen = new Map();
for (const r of rows) {
  const k = r.in + ' => ' + norm(r.want);
  if (!seen.has(k)) seen.set(k, []);
  seen.get(k).push(r.id);
}
const duplicate_ids = [...seen.values()].filter(v => v.length > 1);
const dupSet = new Set(duplicate_ids.flat());
for (const r of rows) if (dupSet.has(r.id)) r.dup = true;

fs.writeFileSync(OUT, JSON.stringify({ rows, duplicate_ids }, null, 0));

/* 리포트 */
const n = f => rows.filter(f).length;
const conf = rows.filter(r => r.st === 'confident');
const unc = rows.filter(r => r.st === 'uncertain');
const ab = rows.filter(r => r.st === 'abstain');
const uns = rows.filter(r => r.st === 'unscorable');
console.log('채점 불가(정답 칸이 분자가 아님)', uns.length, uns.map(r => r.id).join(', '));
const c1 = conf.filter(r => r.ok === 1).length, c2 = conf.filter(r => r.ok === 2).length, c0 = conf.filter(r => !r.ok).length;
const pc = (a, b) => b ? (a / b * 100).toFixed(1) + '%' : '-';
console.log('=== ' + ENGINE + ' ===');
console.log('총 대상', rows.length, '| 확신', conf.length, '| 경고(uncertain)', unc.length, '| 기권', ab.length);
console.log('확신: 완전일치 ok=1', c1, '| 부분일치 ok=2', c2, '| 오답 ok=0', c0);
console.log('확신 정답률(ok=1만)', pc(c1, conf.length), '| (ok=1+2)', pc(c1 + c2, conf.length));
console.log('응답 비율((확신+경고)/대상)', pc(conf.length + unc.length, rows.length));
console.log('경고: ok=1', unc.filter(r => r.ok === 1).length, '| ok=2', unc.filter(r => r.ok === 2).length, '| 오답', unc.filter(r => !r.ok).length);
console.log('중복 묶음', duplicate_ids.length, '개 /', dupSet.size, '문제');
const by = {};
for (const r of conf.filter(r => !r.ok)) by[r.rule] = (by[r.rule] || 0) + 1;
console.log('확신 오답 규칙별', JSON.stringify(by));
console.log('확신 오답 ID:', conf.filter(r => !r.ok).map(r => r.id).join(', '));
console.log('확신 부분일치 ID:', conf.filter(r => r.ok === 2).map(r => r.id + '(' + r.hit + '/' + r.wantN + '+' + r.extra + ')').join(', '));
