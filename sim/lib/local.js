// 表示用の局所の揺れ。論文の式にはない。
// 式の19点出力を目標に、点ごとに固有振動数の違うばね・ダンパを追従させ、その遅れと行き過ぎを返す。
// 点の間で位相がずれるので、表面が一様に動かず局所的に歪む。
import { N3, TENSIONS } from './geometry.js';

const ZETA = 0.18;          // 減衰比
const LIMIT = 12;           // ずれの上限 [mm]
const FREQ = [4.2, 5.5, 8]; // 先端の固有振動数 [Hz]。TENSIONS の順
const GAIN = [0.6, 0.7, 0.6];

const lerp = (table, tension) => {
  const k = tension < TENSIONS[1] ? 0 : 1, a = (tension - TENSIONS[k]) / (TENSIONS[k + 1] - TENSIONS[k]);
  return (1 - a) * table[k] + a * table[k + 1];
};

/** points は 19点の静止位置 [m]。先端から遠い点ほど固有振動数が高く、ずれが小さい。 */
export function createLocal(points, tension) {
  const tip = points[N3];
  const far = points.map(p => Math.hypot(p[0] - tip[0], p[1] - tip[1]));
  const max = Math.max(...far);
  const omega = points.map((p, j) => 2 * Math.PI * lerp(FREQ, tension) * (1 + 0.8 * far[j] / max) * (p[1] < tip[1] ? 0.85 : 1));
  const weight = far.map(d => lerp(GAIN, tension) * (1 - 0.6 * d / max));
  const n = 3 * points.length;
  const x = new Float64Array(n), v = new Float64Array(n), last = new Float64Array(n), out = new Float64Array(n);
  let started = false;

  return {
    reset() { started = false; },
    step(target, dt) {
      if (!started) {
        x.set(target);
        last.set(target);
        v.fill(0);
        started = true;
      }
      for (let i = 0; i < n; i++) {
        const w = omega[Math.floor(i / 3)], rate = (target[i] - last[i]) / dt;
        v[i] += dt * (w * w * (target[i] - x[i]) + 2 * ZETA * w * (rate - v[i]));
        x[i] += dt * v[i];
        last[i] = target[i];
      }
    },
    /** 19点のずれ [mm]。amount は強さの倍率。 */
    offset(amount = 1) {
      for (let i = 0; i < n; i++) {
        const e = started ? amount * weight[Math.floor(i / 3)] * (x[i] - last[i]) : 0;
        out[i] = LIMIT * Math.tanh(e / LIMIT);
      }
      return out;
    }
  };
}
