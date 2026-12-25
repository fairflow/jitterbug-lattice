// Checks the geometry code of index.html: rigid triangles, shared beads, spin senses.
// Run:  node test/core.mjs   Exit code 0 if every check passes, 1 otherwise.
import { readFileSync } from 'node:fs';
const html = readFileSync(new URL('../index.html', import.meta.url), 'utf8');
const core = html.slice(html.indexOf('// CORE-BEGIN'), html.indexOf('// CORE-END'));
if (!html.includes('// CORE-BEGIN') || !html.includes('// CORE-END')) throw new Error('index.html has lost its CORE-BEGIN or CORE-END marker');
const m = {}; new Function('m', core + '; Object.assign(m,{cellPts,edgeSq,solveFree,cubicCell,FACES,FACE_SENSE,tOfU,phaseName,dist,add});')(m);
let fails = 0; const ok = (c, msg) => { if (!c) { fails++; console.log('FAIL', msg); } };
// 1 cubic path: all 24 edges sqrt 6, corners as flPts[t] in FlowerLattice.wl
for (const u of [0, 0.1, 0.191, 0.25, 0.309, 0.45, 0.4999]) {
  const g = m.cubicCell(u), P = m.cellPts(g.a, g.p);
  for (const f of m.FACES) for (let i = 0; i < 3; i++) ok(Math.abs(m.dist(P[f[i]], P[f[(i+1)%3]]) - Math.sqrt(6)) < 1e-9, `edge u=${u}`);
  ok(Math.abs(g.p[0] / g.a[0] - u) < 1e-12, `u roundtrip ${u}`);
  const t = g.t, c = Math.cos(t), s = Math.sqrt(3)*Math.sin(t);
  ok(m.dist(P[0], [0, c+s, c-s]) < 1e-12 && m.dist(P[8], [c+s, s-c, 0]) < 1e-12, 'corners as flPts');
}
// 2 free family: edges sqrt 6, beads shared with neighbouring cells
for (const uu of [[0.15,0.25,0.35],[0.05,0.45,0.2],[0.3,0.3,0.1]]) {
  const g = m.solveFree(uu); if (uu[1] === 0.45) { ok(!g.ok, 'unreachable offsets flagged'); continue; }
  ok(g.ok, 'free solved'); const P = m.cellPts(g.a, g.p);
  for (const f of m.FACES) for (let i = 0; i < 3; i++) ok(Math.abs(m.dist(P[f[i]], P[f[(i+1)%3]]) - Math.sqrt(6)) < 1e-8, `free edge ${uu}`);
  const Q = m.cellPts(g.a, g.p).map(x => m.add(x, [g.a[0],0,0]));
  ok(m.dist(P[8], Q[11]) < 1e-9 && m.dist(P[9], Q[10]) < 1e-9, 'shared beads across x-face');
  console.log('free', uu, 'cell', g.a.map(x => x.toFixed(4)));
}
// 3 spin senses alternate across octants
ok(JSON.stringify(m.FACE_SENSE.map(x => x.sense)) === JSON.stringify([-1,1,1,-1,-1,1,1,-1]), 'spin senses as in Mathematica');
console.log(fails ? `${fails} failures` : 'all core checks pass');
process.exitCode = fails ? 1 : 0;
