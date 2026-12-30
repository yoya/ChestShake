// 胸郭の動き。FEM・同定・ブラウザで共有する。座標は X 左, Y 上, Z 前 [m], 角度 [rad]。
import gait from '../data/gait.js';

const G = 9.80665;
const TAU = 2 * Math.PI;
const sin = Math.sin;

function series(c, phase) {
  let v = c[0];
  for (let k = 1; 2 * k < c.length; k++) v += c[2 * k - 1] * Math.cos(TAU * k * phase) + c[2 * k] * sin(TAU * k * phase);
  return v;
}

const clamp1 = v => Math.max(-1, Math.min(1, v));

function fromGait(g) {
  return t => {
    const ph = t / g.period;
    return [series(g.x, ph), series(g.y, ph), series(g.z, ph),
      series(g.yaw, ph), series(g.pitch, ph), series(g.roll, ph),
      clamp1(series(g.armL, ph) / 1.0), clamp1(series(g.armR, ph) / 1.0)];
  };
}

// 姿勢は [x, y, z, yaw, pitch, roll, armL, armR]
const POSES = {
  walk: fromGait(gait.walk),
  run: fromGait(gait.run),
  hop: t => [0, 0.035 * sin(TAU * t / 0.55) + 0.010 * sin(2 * TAU * t / 0.55 + 1.2), 0, 0, 0, 0, 0, 0],
  shake: t => {
    // 周波数を 5 秒周期で往復させる (1.1〜2.3 Hz と 1.8〜3.0 Hz)
    const m = 0.6 * 5 / TAU * sin(TAU * t / 5);
    const a = TAU * (1.7 * t - m), b = TAU * (2.4 * t - m);
    return [0.022 * sin(a), 0.014 * sin(b), 0.006 * sin(0.7 * a), 0, 0, 0, 0, 0];
  },
  bend: t => {
    const s = (1 - Math.cos(TAU * t / 2.6)) / 2;
    return [0, -0.05 * s, 0.08 * s, 0, 0.75 * s, 0, 0, 0];
  },
  twist: t => [0.01 * sin(TAU * 1.1 * t), 0.004 * sin(TAU * 2.2 * t), 0, 0.45 * sin(TAU * 1.1 * t), 0, 0.05 * sin(TAU * 1.1 * t),
    0.4 * sin(TAU * 1.1 * t), -0.4 * sin(TAU * 1.1 * t)],
  squat: t => {
    const s = (1 - Math.cos(TAU * t / 1.6)) / 2;
    return [0, -0.18 * s, -0.05 * s, 0, 0.3 * s, 0, 0.5 * s, 0.5 * s];
  },
  impact: t => {
    const u = (t % 0.9) - 0.35;
    return [0, -0.045 * Math.exp(-u * u / (2 * 0.055 * 0.055)), 0, 0, 0, 0, 0, 0];
  },
  sway: t => [0.03 * sin(TAU * 1.6 * t), 0, 0.022 * sin(TAU * 2.3 * t + 0.4), 0, 0.08 * sin(TAU * 0.8 * t), 0.12 * sin(TAU * 1.6 * t + 1), 0, 0],
  // 3軸の回転を同時に入れる加振 (回転の項の同定用)
  tumble: t => [0.008 * sin(TAU * 1.45 * t), 0.006 * sin(TAU * 2.6 * t + 0.5), 0.007 * sin(TAU * 1.75 * t + 2),
    0.35 * sin(TAU * 1.0 * t), 0.25 * sin(TAU * 0.7 * t + 0.6), 0.18 * sin(TAU * 1.4 * t + 1.2),
    0.4 * sin(TAU * 0.75 * t), 0.4 * sin(TAU * 1.2 * t + 1)],
  // 以下は同定に使わない検証用
  dance: t => [0.035 * sin(TAU * 1.05 * t), 0.022 * sin(TAU * 2.1 * t) + 0.005 * sin(TAU * 4.2 * t + 1), 0.014 * sin(TAU * 1.57 * t),
    0.3 * sin(TAU * 0.52 * t), 0.06 * sin(TAU * 1.3 * t), 0.1 * sin(TAU * 1.05 * t + 0.7),
    0.6 * sin(TAU * 1.05 * t), 0.5 * sin(TAU * 1.05 * t + 2.2)],
  random: t => [
    0.012 * sin(TAU * 0.71 * t) + 0.009 * sin(TAU * 1.93 * t + 2) + 0.004 * sin(TAU * 3.31 * t + 1),
    0.016 * sin(TAU * 1.37 * t + 1) + 0.008 * sin(TAU * 2.77 * t) + 0.003 * sin(TAU * 4.13 * t + 3),
    0.011 * sin(TAU * 1.11 * t + 4) + 0.006 * sin(TAU * 2.39 * t + 1),
    0.2 * sin(TAU * 0.83 * t), 0.15 * sin(TAU * 0.59 * t + 1), 0.1 * sin(TAU * 1.21 * t + 2),
    0.5 * sin(TAU * 0.9 * t), -0.5 * sin(TAU * 1.4 * t)]
};

export const MOTIONS = Object.keys(POSES);

const smooth = u => (u <= 0 ? 0 : u >= 1 ? 1 : u * u * u * (u * (6 * u - 15) + 10));

/** 静止姿勢から 0.4 秒で立ち上げた姿勢。 */
export function pose(name, t) {
  const p = POSES[name](t), k = smooth(t / 0.4);
  return p.map(v => v * k);
}

// R = Ry(yaw) Rx(pitch) Rz(roll), 行優先
export function rotation(yaw, pitch, roll) {
  const cy = Math.cos(yaw), sy = sin(yaw), cp = Math.cos(pitch), sp = sin(pitch), cr = Math.cos(roll), sr = sin(roll);
  return [cy * cr + sy * sp * sr, -cy * sr + sy * sp * cr, sy * cp,
    cp * sr, cp * cr, -sp,
    -sy * cr + cy * sp * sr, sy * sr + cy * sp * cr, cy * cp];
}

function omega(rm, r, rp, h) {
  // [ω]× = Rᵀ Ṙ
  const d = rp.map((v, i) => (v - rm[i]) / (2 * h));
  const col = (i, j) => r[i] * d[j] + r[3 + i] * d[3 + j] + r[6 + i] * d[6 + j];
  return [(col(2, 1) - col(1, 2)) / 2, (col(0, 2) - col(2, 0)) / 2, (col(1, 0) - col(0, 1)) / 2];
}

/**
 * 姿勢関数 at(t) から胸郭固定座標の入力を作る。
 * out = [fx, fy, fz, wx, wy, wz, ax, ay, az, armL, armR]
 * f = Rᵀ(g - a_O)。直立静止で (0, -G, 0)。
 */
export function inputsFrom(at, t, out = new Float64Array(11)) {
  const h = 2e-3;
  const p = [at(t - 2 * h), at(t - h), at(t), at(t + h), at(t + 2 * h)];
  const rs = p.map(q => rotation(q[3], q[4], q[5]));
  const r = rs[2];
  const a = [0, 1, 2].map(i => (p[3][i] - 2 * p[2][i] + p[1][i]) / (h * h));
  const g = [-a[0], -G - a[1], -a[2]];
  for (let i = 0; i < 3; i++) out[i] = r[i] * g[0] + r[3 + i] * g[1] + r[6 + i] * g[2];
  const w = omega(rs[1], r, rs[3], h);
  const wm = omega(rs[0], rs[1], r, h), wp = omega(r, rs[3], rs[4], h);
  for (let i = 0; i < 3; i++) {
    out[3 + i] = w[i];
    out[6 + i] = (wp[i] - wm[i]) / (2 * h);
  }
  out[9] = p[2][6];
  out[10] = p[2][7];
  return out;
}

export const inputs = (name, t, out) => inputsFrom(u => pose(name, u), t, out);

/** 左右反転した入力。右胸は左胸モデルにこれを与え、結果の X を反転する。 */
export function mirror(src, out = new Float64Array(11)) {
  out.set(src);
  out[0] = -src[0];
  out[4] = -src[4];
  out[5] = -src[5];
  out[7] = -src[7];
  out[8] = -src[8];
  out[9] = src[10];
  out[10] = src[9];
  return out;
}

export const REST = Float64Array.from([0, -G, 0, 0, 0, 0, 0, 0, 0, 0, 0]);
export { G };
