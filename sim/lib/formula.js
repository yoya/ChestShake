// 論文の式 (1)〜(3) の形をした5自由度の低次元式。同定 (tools/identify.mjs) とブラウザで共用する。
// 係数は本実装の FEM から同定した値で、論文の係数ではない。
import { G } from './motion.js';

export const NQ = 5;
export const NR = 12;   // 非線形ばねの本数
export const N0 = 31;   // 基本写像 y0 の特徴数
export const NH = 49;   // 履歴補正の特徴数 (×4 段 = 196)
export const NY = 57;   // 19点 × XYZ
export const SUBSTEP = 5e-3 / 3; // 2 ms 以下
const W_RIDGE = 0.1;         // 非線形ばねの丸め幅 (式2 の w)

const Q_LIMIT = 0.060;
const LIMIT_GAIN = 1e4;
const CORRECTION_CLIP = 4; // mm
const TAU = [0.018, 0.075, 0.240];
const TAU_CASCADE = 0.030;
const TAU_SMOOTH = 0.030;

/** 半陰的中点法 (線形部は台形則) の1ステップ行列 (I + h/2 C + h²/4 K)⁻¹ */
function inverse(a, n) {
  const m = Array.from({ length: n }, (_, i) => [...a.slice(n * i, n * i + n), ...Array.from({ length: n }, (_, j) => (i === j ? 1 : 0))]);
  for (let c = 0; c < n; c++) {
    let p = c;
    for (let r = c + 1; r < n; r++) if (Math.abs(m[r][c]) > Math.abs(m[p][c])) p = r;
    [m[c], m[p]] = [m[p], m[c]];
    const d = m[c][c];
    for (let j = 0; j < 2 * n; j++) m[c][j] /= d;
    for (let r = 0; r < n; r++) {
      if (r === c) continue;
      const f = m[r][c];
      for (let j = 0; j < 2 * n; j++) m[r][j] -= f * m[c][j];
    }
  }
  return Float64Array.from(m.flatMap(row => row.slice(n)));
}

/** 5自由度の状態。step(input, h) で進める。input は motion.js の11成分 (左右どちらか片側)。 */
export function createOscillator(c) {
  const w = W_RIDGE;
  const q = new Float64Array(NQ), v = new Float64Array(NQ), u = new Float64Array(3);
  const rhs = new Float64Array(NQ), next = new Float64Array(NQ), mid = new Float64Array(NQ);
  let lastH = 0, inv = null;

  function step(input, h) {
    if (h !== lastH) {
      const m = new Float64Array(25);
      for (let i = 0; i < 25; i++) m[i] = (i % 6 === 0 ? 1 : 0) + h / 2 * c.C[i] + h * h / 4 * c.K[i];
      inv = inverse(m, NQ);
      lastH = h;
    }
    // r = r0 + Bᵀq, v = Bᵀq̇, u* = a*(r,v) − f0
    let rx = c.r0[0], ry = c.r0[1], rz = c.r0[2], vx = 0, vy = 0, vz = 0;
    for (let i = 0; i < NQ; i++) {
      rx += c.B[3 * i] * q[i]; ry += c.B[3 * i + 1] * q[i]; rz += c.B[3 * i + 2] * q[i];
      vx += c.B[3 * i] * v[i]; vy += c.B[3 * i + 1] * v[i]; vz += c.B[3 * i + 2] * v[i];
    }
    const wx = input[3], wy = input[4], wz = input[5], ax = input[6], ay = input[7], az = input[8], p = input[9];
    const cx = wy * rz - wz * ry, cy = wz * rx - wx * rz, cz = wx * ry - wy * rx;
    u[0] = input[0] - (ay * rz - az * ry) - (wy * cz - wz * cy) - 2 * (wy * vz - wz * vy);
    u[1] = input[1] - (az * rx - ax * rz) - (wz * cx - wx * cz) - 2 * (wz * vx - wx * vz) + G;
    u[2] = input[2] - (ax * ry - ay * rx) - (wx * cy - wy * cx) - 2 * (wx * vy - wy * vx);
    const o0 = wx * wx, o1 = wy * wy, o2 = wz * wz, o3 = wx * wy, o4 = wy * wz, o5 = wx * wz;

    let norm = 0;
    for (let i = 0; i < NQ; i++) { mid[i] = q[i] + h / 2 * v[i]; norm += mid[i] * mid[i]; }
    norm = Math.sqrt(norm);
    const lim = norm > Q_LIMIT ? LIMIT_GAIN * (norm - Q_LIMIT) / norm : 0;
    for (let i = 0; i < NQ; i++) {
      let s = c.B[3 * i] * u[0] + c.B[3 * i + 1] * u[1] + c.B[3 * i + 2] * u[2]
        + c.E[3 * i] * ax + c.E[3 * i + 1] * ay + c.E[3 * i + 2] * az
        + c.N[6 * i] * o0 + c.N[6 * i + 1] * o1 + c.N[6 * i + 2] * o2 + c.N[6 * i + 3] * o3 + c.N[6 * i + 4] * o4 + c.N[6 * i + 5] * o5
        + c.P[i] * p - lim * mid[i];
      for (let j = 0; j < NQ; j++) s -= c.K[5 * i + j] * q[j] + c.C[5 * i + j] * v[j] / 2 + h / 4 * c.K[5 * i + j] * v[j];
      rhs[i] = s;
    }
    for (let k = 0; k < NR; k++) {
      let x = -c.b[k], xd = 0;
      for (let i = 0; i < NQ; i++) { x += c.n[5 * k + i] * mid[i]; xd += c.n[5 * k + i] * v[i]; }
      const root = Math.sqrt(x * x + w * w), b = c.b[k];
      const phi = 0.5 * (x + root), phi0 = 0.5 * (-b + Math.sqrt(b * b + w * w)), dphi = 0.5 * (1 + x / root);
      const r = phi - phi0 + c.d[k] * dphi * xd;
      for (let i = 0; i < NQ; i++) rhs[i] -= c.n[5 * k + i] * r;
    }
    // v_{n+1} = M⁻¹ (v_n − h/2 C v_n − h²/4 K v_n + h (外力 − K q_n − R))
    for (let i = 0; i < NQ; i++) rhs[i] = v[i] + h * rhs[i];
    for (let i = 0; i < NQ; i++) {
      let s = 0;
      for (let j = 0; j < NQ; j++) s += inv[5 * i + j] * rhs[j];
      next[i] = s;
    }
    for (let i = 0; i < NQ; i++) { q[i] += h / 2 * (v[i] + next[i]); v[i] = next[i]; }
  }

  return { q, v, u, step };
}

/** y0 の平滑化加速度と履歴特徴の1次遅れ。oscillator の step と同じ h で push する。 */
export function createHistory() {
  const smooth = new Float64Array(3), x = new Float64Array(NH);
  const lag = new Float64Array(6 * NH);

  function push(input, osc, h) {
    const { q, v, u } = osc;
    const ks = 1 - Math.exp(-h / TAU_SMOOTH);
    for (let i = 0; i < 3; i++) smooth[i] += ks * (u[i] - smooth[i]);
    const a0 = Math.tanh(u[0] / 5), a1 = Math.tanh(u[1] / 5), a2 = Math.tanh(u[2] / 5);
    const o0 = Math.tanh(input[3] / 2.5), o1 = Math.tanh(input[4] / 2.5), o2 = Math.tanh(input[5] / 2.5), p = input[9];
    let n = 0;
    const add = value => { x[n++] = value; };
    add(a0); add(a1); add(a2); add(o0); add(o1); add(o2);
    add(Math.tanh(input[6] / 25)); add(Math.tanh(input[7] / 25)); add(Math.tanh(input[8] / 25)); add(p);
    add(a0 * a0); add(a1 * a1); add(a2 * a2); add(a0 * a1); add(a1 * a2); add(a0 * a2);
    add(o0 * o0); add(o1 * o1); add(o2 * o2); add(o0 * o1); add(o1 * o2); add(o0 * o2);
    add(a0 * p); add(a1 * p); add(a2 * p);
    add(o0 * a0); add(o0 * a1); add(o0 * a2); add(o1 * a0); add(o1 * a1); add(o1 * a2); add(o2 * a0); add(o2 * a1); add(o2 * a2);
    for (let i = 0; i < NQ; i++) add(Math.tanh(q[i] / 0.02));
    for (let i = 0; i < NQ; i++) add(Math.tanh(v[i] / 0.25));
    for (let i = 0; i < NQ; i++) add(Math.tanh(v[i] * Math.abs(v[i]) / 0.0625));
    const k0 = 1 - Math.exp(-h / TAU[0]), k1 = 1 - Math.exp(-h / TAU[1]), k2 = 1 - Math.exp(-h / TAU[2]), kc = 1 - Math.exp(-h / TAU_CASCADE);
    for (let i = 0; i < NH; i++) {
      lag[i] += k0 * (x[i] - lag[i]);
      lag[NH + i] += k1 * (x[i] - lag[NH + i]);
      lag[2 * NH + i] += k2 * (x[i] - lag[2 * NH + i]);
      lag[3 * NH + i] += kc * (x[i] - lag[3 * NH + i]);
      lag[4 * NH + i] += kc * (lag[3 * NH + i] - lag[4 * NH + i]);
      lag[5 * NH + i] += kc * (lag[4 * NH + i] - lag[5 * NH + i]);
    }
  }

  /** 196次元 h(t) */
  function features(out = new Float64Array(4 * NH)) {
    out.set(lag.subarray(0, 3 * NH));
    out.set(lag.subarray(5 * NH), 3 * NH);
    return out;
  }

  return { smooth, push, features };
}

export function baseFeatures(input, osc, history, out = new Float64Array(N0)) {
  const { q, v } = osc, p = input[9];
  let n = 0;
  for (let i = 0; i < NQ; i++) out[n++] = 100 * q[i];
  out[n++] = p;
  for (let i = 0; i < NQ; i++) for (let j = i; j < NQ; j++) out[n++] = 1e4 * q[i] * q[j] / 4;
  out[n++] = p * p;
  out[n++] = p * Math.abs(p);
  for (let i = 0; i < NQ; i++) out[n++] = 10 * v[i];
  for (let i = 0; i < 3; i++) out[n++] = history.smooth[i] / 5;
  return out;
}

/** y0 = θ φ に点ごとのなめらかな上限をかける。theta は行 = 出力 (57), 列 = 特徴 (31)。 */
export function baseOutput(c, phi, out) {
  for (let r = 0; r < NY; r++) {
    let s = 0;
    for (let j = 0; j < N0; j++) s += c.theta[r * N0 + j] * phi[j];
    out[r] = s;
  }
  for (let k = 0; k < 19; k++) {
    const len = Math.hypot(out[3 * k], out[3 * k + 1], out[3 * k + 2]), cap = c.clip[k];
    if (len <= cap) continue;
    const soft = 0.15 * cap;
    const scale = (cap + soft * Math.tanh((len - cap) / soft)) / len;
    for (let i = 0; i < 3; i++) out[3 * k + i] *= scale;
  }
  return out;
}

/** ŷ = y0 + clip(W h) [mm] */
export function correct(c, h, y) {
  const n = 4 * NH;
  for (let r = 0; r < NY; r++) {
    let s = 0;
    for (let j = 0; j < n; j++) s += c.W[r * n + j] * h[j];
    y[r] += Math.max(-CORRECTION_CLIP, Math.min(CORRECTION_CLIP, s));
  }
  return y;
}

/** 対称行列の固有分解 (Jacobi)。 */
export function eigenSymmetric(a, n) {
  const m = Float64Array.from(a), v = new Float64Array(n * n);
  for (let i = 0; i < n; i++) v[i * n + i] = 1;
  for (let sweep = 0; sweep < 60; sweep++) {
    let off = 0;
    for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) off += m[i * n + j] ** 2;
    if (off < 1e-22) break;
    for (let p = 0; p < n; p++) {
      for (let q = p + 1; q < n; q++) {
        if (Math.abs(m[p * n + q]) < 1e-14) continue;
        const th = 0.5 * Math.atan2(2 * m[p * n + q], m[q * n + q] - m[p * n + p]), cs = Math.cos(th), sn = Math.sin(th);
        for (let k = 0; k < n; k++) {
          const x = m[k * n + p], y = m[k * n + q];
          m[k * n + p] = cs * x - sn * y;
          m[k * n + q] = sn * x + cs * y;
        }
        for (let k = 0; k < n; k++) {
          const x = m[p * n + k], y = m[q * n + k];
          m[p * n + k] = cs * x - sn * y;
          m[q * n + k] = sn * x + cs * y;
          const s = v[k * n + p], t = v[k * n + q];
          v[k * n + p] = cs * s - sn * t;
          v[k * n + q] = sn * s + cs * t;
        }
      }
    }
  }
  return { values: Array.from({ length: n }, (_, i) => m[i * n + i]), vectors: v };
}

function rebuild(values, vectors, n) {
  const out = new Float64Array(n * n);
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) for (let k = 0; k < n; k++) out[i * n + j] += vectors[i * n + k] * values[k] * vectors[j * n + k];
  return out;
}

function root(a) {
  const { values, vectors } = eigenSymmetric(a, NQ);
  return rebuild(values.map(x => Math.sqrt(Math.max(0, x))), vectors, NQ);
}

function square(a) {
  const out = new Float64Array(25);
  for (let i = 0; i < 5; i++) for (let j = 0; j < 5; j++) for (let k = 0; k < 5; k++) out[5 * i + j] += a[5 * i + k] * a[5 * k + j];
  return out;
}

/** 体積の中間値: K^1/2, C^1/2 とその他の係数を log(体積) で線形補間する。 */
export function interpolate(lo, hi, t) {
  if (t <= 0) return lo;
  if (t >= 1) return hi;
  const mix = (a, b) => Float64Array.from(a, (x, i) => (1 - t) * x + t * b[i]);
  const out = {};
  for (const key of Object.keys(lo)) out[key] = mix(lo[key], hi[key]);
  out.K = square(mix(root(lo.K), root(hi.K)));
  out.C = square(mix(root(lo.C), root(hi.C)));
  return out;
}

/** 線形 RBF。centers の値から targets の値を作る重み行列 (targets × centers)。 */
export function rbfWeights(centers, targets) {
  const n = centers.length;
  const dist = (a, b) => Math.hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
  const inv = inverse(Float64Array.from({ length: n * n }, (_, k) => dist(centers[Math.floor(k / n)], centers[k % n])), n);
  return targets.map(t => {
    const phi = centers.map(c => dist(t, c));
    return Float64Array.from({ length: n }, (_, j) => phi.reduce((s, p, i) => s + p * inv[i * n + j], 0));
  });
}
