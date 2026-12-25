/* 두 채점 결과를 견준다. 회귀 = 앞 단계에서 ok=1이던 것이 ok=1이 아니게 된 것 */
import fs from 'fs';
const A = JSON.parse(fs.readFileSync(process.argv[2], 'utf8')).rows;
const B = JSON.parse(fs.readFileSync(process.argv[3], 'utf8')).rows;
const ma = new Map(A.map(r => [r.id, r])), mb = new Map(B.map(r => [r.id, r]));
const st = r => r.st === 'confident' ? (r.ok === 1 ? '확신정답' : r.ok === 2 ? '확신부분' : '확신오답')
  : r.st === 'uncertain' ? (r.ok === 1 ? '경고정답' : '경고오답')
    : r.st === 'abstain' ? '기권' : '채점불가';
const reg = [], fix = [], move = [];
for (const [id, a] of ma) {
  const b = mb.get(id); if (!b) continue;
  const x = st(a), y = st(b);
  if (x === y) continue;
  const line = `${id} | ${x} -> ${y} | ${b.rule || a.rule || ''} | ${b.in || a.in} | got=${b.got || ''} | want=${b.want}`;
  if (x === '확신정답' && y !== '확신정답') reg.push(line);
  else if (y === '확신정답' && x !== '확신정답') fix.push(line);
  else move.push(line);
}
console.log(`[회귀 — 확신정답이 깨진 것] ${reg.length}건`);
reg.forEach(l => console.log('  ' + l));
console.log(`\n[새로 해결 — 확신정답이 된 것] ${fix.length}건`);
fix.forEach(l => console.log('  ' + l));
console.log(`\n[그 밖의 상태 변화] ${move.length}건`);
move.forEach(l => console.log('  ' + l));
