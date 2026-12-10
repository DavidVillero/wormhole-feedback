/* Quantum tab under node.   node live/validate_quantum.js [radius in Planck lengths ...]
 *
 * 1. Twin test at b = 1e7 Planck lengths (small-noise regime): one seeded noisy run minus a noise-free twin of the
 *    same controller, RMS of the radius difference over 20 <= t <= 100.  The Python runs give 50-74 Planck lengths
 *    (results_quantum_noise.json); the test fails outside 35-110.  The page's own "Recent radius variation" readout
 *    is printed next to it to show that it is a different statistic (it includes the quiet run's own motion).
 * 2. Seeded runs at the given radii (default: the slider's 1e5 and 31,623): outcome, time, and the two fuel ratios.
 *    Seeds are fixed here so the output repeats; the page itself draws fresh noise on every run. */
const fs = require('fs'), path = require('path');
const rd = (f) => fs.readFileSync(path.join(__dirname, f), 'utf8');
const html = rd('../index.html');
const a = html.indexOf('const LIVE = ') + 13, b = html.indexOf('</script>', a);
const LIVE = JSON.parse(html.slice(a, b).trim().replace(/;$/, ''));
LIVE.quantum = JSON.parse(rd('../viz_quantum.json'));
let now = 0, pending = null; const frames = [];
const ctx = {};
new Function('postMessage', 'performance', 'setTimeout', 'ctx', rd('solver.js').replace(/if \(typeof module[^\n]*\n/, '') + '\n' + rd('solver_full.js').replace(/if \(typeof module[^\n]*\n/, '') + '\n' + rd('worker.js').replace(/\bonmessage = /, 'ctx.onmessage = '))
  ((m) => frames.push(m), { now: () => now }, (fn) => { pending = fn; }, ctx);
const run = (cfg, tEnd) => {
  frames.length = 0;
  ctx.onmessage({ data: { type: 'quantum', cfg: Object.assign({ speed: 12, auto: false, quiet: false, seed: undefined }, cfg) } });
  const R = []; let last = null, seen = 0;
  for (let k = 0; k < 400000; k++) {
    now += 250; const fn = pending; pending = null; fn();
    for (; seen < frames.length; seen++) { last = frames[seen]; if (last.hist) for (const v of last.hist) R.push(v); }
    frames.length = 0; seen = 0;
    if (last && (last.t >= tEnd || last.status !== 'alive')) break;
  }
  return { f: last, R };
};
ctx.onmessage({ data: { type: 'init', live: LIVE, cfg: { speed: 12, auto: false } } });
let ok = true;
{
  const bP = 1e7, quiet = run({ bP, quiet: true }, 100), noisy = run({ bP, seed: 1 }, 100);
  const n = Math.min(quiet.R.length, noisy.R.length, Math.round(100 / 0.05) + 1); let s = 0, m = 0;
  for (let i = Math.round(20 / 0.05); i < n; i++) { const d = (noisy.R[i] - quiet.R[i]) * bP; s += d * d; m++; }
  const rms = Math.sqrt(s / m), pass = rms > 35 && rms < 110 && quiet.f.status === 'alive' && noisy.f.status === 'alive';
  ok = ok && pass;
  console.log('twin test, b = 1e7: noisy-minus-quiet radius RMS over t = 20-100 =', rms.toFixed(1), 'Planck lengths (expected 35-110):', pass ? 'PASS' : 'FAIL');
  console.log('  page readout "Recent radius variation" at the end: noisy', (noisy.f.quantum.wobble * bP).toFixed(0), 'quiet', (quiet.f.quantum.wobble * bP).toFixed(0), 'Planck lengths (not the same statistic)');
}
for (const bP of (process.argv[2] ? process.argv.slice(2).map(Number) : [1e5, Math.pow(10, 4.5)])) {
  for (const seed of [1, 2, 3]) {
    const { f } = run({ bP, seed }, 110), q = f.quantum;
    console.log('b =', Math.round(bP), 'seed', seed, f.status, 'at t =', f.t.toFixed(1), 'R =', f.R0.toFixed(3), f.end && f.end.horizon ? 'trapped surface R = ' + f.end.horizon.toFixed(2) : '',
                '| background density / allowance x' + q.fuelShort.toExponential(1), '| worst pulse / allowance x' + q.pulseShort.toExponential(1));
  }
}
process.exit(ok ? 0 : 1);
