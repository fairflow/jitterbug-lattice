// Checks the mode analysis of index.html against the counts found in Mathematica, and the walk that keeps the edges rigid.
// Run:  node test/modes.mjs   Exit code 0 if every check passes, 1 otherwise.
import { readFileSync } from 'node:fs';
const html = readFileSync(new URL('../index.html', import.meta.url), 'utf8');
const core = html.slice(html.indexOf('// CORE-BEGIN'), html.indexOf('// MODES-END'));
if (!html.includes('// CORE-BEGIN') || !html.includes('// MODES-END')) throw new Error('index.html has lost its CORE-BEGIN or MODES-END marker');
const m = {}; new Function('m', core + '; Object.assign(m,{cubicCell,solveFree,analyseBlock,makeFollower,followStep,secondOrderScore,rigidity,matVec,vnorm});')(m);
let fails = 0; const ok = (c, msg) => { if (!c) { fails++; console.log('FAIL', msg); } else console.log('ok  ', msg); };
const u1 = (Math.sqrt(3)*Math.sin(1) - Math.cos(1)) / (2*(Math.cos(1) + Math.sqrt(3)*Math.sin(1)));   // t = 1, as in Mathematica
const expect = { 1: [6, 0], 2: [18, 0], 3: [30, 36] };
for (const n of [1, 2, 3]) {
  const t0 = Date.now(), an = m.analyseBlock(m.cubicCell(u1), n);
  ok(an.mechanisms === expect[n][0] && an.selfStresses === expect[n][1], `n=${n}: mechanisms ${an.mechanisms}, self-stresses ${an.selfStresses} (Mathematica ${expect[n]}) [${Date.now()-t0} ms]`);
  ok(an.modes.length === an.mechanisms, `n=${n}: ${an.modes.length} mode vectors`);
  // every mode is in the null space
  const worst = Math.max(...an.modes.map(md => m.vnorm(m.matVec(an.R, an.B, 3*an.J, md.v))));
  ok(worst < 1e-8, `n=${n}: |R v| <= ${worst.toExponential(1)}`);
  ok(an.modes.slice(0, 3).every(md => md.uniform && md.second < 1e-7), `n=${n}: three uniform modes pass second order`);
  console.log(`      second-order pass: ${an.modes.filter(md => md.second < 1e-7).length} of ${an.modes.length}`);
  if (n >= 2) for (const k of [0, 3, an.modes.length - 1]) {
    const f = m.makeFollower(an, an.modes[k]); for (let s = 0; s < 25; s++) m.followStep(an, f, 0.02);
    ok(f.res < 1e-9, `n=${n} follow ${an.modes[k].label}: s=${f.s.toFixed(2)} edge2 err ${f.res.toExponential(1)} min tangent kept ${f.minKeep.toFixed(4)}`);
  }
}
// a non-cubic member of the family
const g = m.solveFree([0.15, 0.25, 0.35]); const an = m.analyseBlock(g, 2);
ok(an.mechanisms === 18, `n=2 orthorhombic cell: mechanisms ${an.mechanisms}`);
console.log(fails ? `${fails} failures` : 'all mode checks pass');
process.exitCode = fails ? 1 : 0;
