/* Quantum tab under node: steady wobble against the Python result (~54 Planck lengths at the stiff tuning),
 * and the fuel accounting.   node live/validate_quantum.js */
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
const pump = (tEnd) => { let last = null; for (let k = 0; k < 400000; k++) { now += 250; const fn = pending; pending = null; fn(); last = frames[frames.length - 1]; if (frames.length > 50) frames.splice(0, frames.length - 5); if (last && (last.t >= tEnd || last.status !== 'alive')) break; } return last; };
ctx.onmessage({ data: { type: 'init', live: LIVE, cfg: { speed: 12, auto: false } } });
for (const bP of (process.argv[2] ? process.argv.slice(2).map(Number) : [1e7, 1e4, 1e3, 300])) {
  ctx.onmessage({ data: { type: 'quantum', cfg: { bP, speed: 12, auto: false } } });
  const f = pump(110), q = f.quantum;
  console.log('bP', bP, f.status, 't', f.t.toFixed(1), 'wobble', q.wobble === null ? '-' : (q.wobble * bP).toFixed(1) + ' Planck lengths (' + (100 * q.wobble).toFixed(3) + '% of throat)',
              'fuel short x' + q.fuelShort.toExponential(1), 'worst pulse over allowance x' + q.pulseShort.toExponential(1));
}
