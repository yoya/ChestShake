// FEM 1条件の固有振動数と走行時の先端 (N3) の上下幅を測る。
import { makeBreast, N3 } from '../sim/lib/geometry.js';
import { inputs, REST } from '../sim/lib/motion.js';
import { createFem, equilibrium, pointDisp, simulate, tabulate } from './fem.mjs';

function frequency(fem, mesh, x0) {
  const x = Float64Array.from(x0), v = new Float64Array(x.length);
  for (let i = 0; i < x.length / 3; i++) if (!mesh.fixed[i]) v[3 * i + 1] = 0.08;
  const every = Math.round(2e-3 / fem.dt), h = every * fem.dt, y = new Float64Array(57), trace = [];
  for (let s = 0; s < 1.2 / fem.dt; s++) {
    fem.step(x, v, REST);
    if (s % every === 0) trace.push(pointDisp(mesh, x, x0, y)[3 * N3 + 1]);
  }
  let best = 0, f = 0;
  for (let q = 1.5; q <= 10; q += 0.02) {
    let re = 0, im = 0;
    for (let i = 0; i < trace.length; i++) {
      const w = (1 - i / trace.length) * trace[i];
      re += w * Math.cos(2 * Math.PI * q * i * h);
      im += w * Math.sin(2 * Math.PI * q * i * h);
    }
    if (re * re + im * im > best) { best = re * re + im * im; f = q; }
  }
  return f;
}

/** N3 の上下幅 [mm]。from 秒以降。 */
function amplitude(y, from) {
  let lo = Infinity, hi = -Infinity;
  for (let r = Math.round(from / 5e-3); r < y.length / 57; r++) {
    const u = y[57 * r + 3 * N3 + 1];
    lo = Math.min(lo, u);
    hi = Math.max(hi, u);
  }
  return hi - lo;
}

export function measure(job) {
  const mesh = makeBreast(job.volume, job.tension);
  const fem = createFem(mesh, job);
  const { x: x0 } = equilibrium(fem, 0.8);
  const f = frequency(fem, mesh, x0);
  const run = simulate(fem, x0, tabulate((t, o) => inputs('run', t, o), 2.1));
  const walk = simulate(fem, x0, tabulate((t, o) => inputs('walk', t, o), 1.7));
  return { f, run: amplitude(run.y, 1.4), walk: amplitude(walk.y, 0.65), minJ: Math.min(run.minJ, walk.minJ) };
}

/** 同定用: 1条件・1動作の 19点の時系列と、表面節点の静止形状・変位。 */
export function record(job) {
  const mesh = makeBreast(job.volume, job.tension);
  const fem = createFem(mesh, job);
  const { x: x0 } = equilibrium(fem, 0.8);
  const res = simulate(fem, x0, tabulate((t, o) => inputs(job.motion, t, o), job.duration));
  const skin = mesh.skin;
  const pick = a => Float32Array.from({ length: 3 * skin.length }, (_, i) => a[3 * skin[Math.floor(i / 3)] + (i % 3)]);
  return { y: res.y, x0: pick(x0), snaps: res.snaps.map(pick), minJ: res.minJ };
}
