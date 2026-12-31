// 参照 FEM: 8節点六面体 (等容 neo-Hookean + 平均膨張 + 粘性 + 片効き繊維)、
// 予伸長した2段剛性の皮膚膜、簡略化した着衣 (カップ+ストラップの片効きばね)。陽解法。
import { NZ, nodeId, NS } from '../sim/lib/geometry.js';

// 論文 表1 の定数 (部位倍率適用前)
export const MATERIAL = {
  mu: 280.9, bulk: 40000, eta: 2.104, rho: 935, fiber: 2260,
  a1: 4.55, a2: 1748, prestretch: 1.065, onset: 0.301
};

// 着衣は非公開なので本実装の仮定。覆う範囲はここで決め、強さ (kn: 外向き [Pa/m], ks: 下がり [Pa/m],
// cd: 減衰 [Pa·s/m], slack: 締め込み [m]) は calibrate.mjs が論文の値に合わせて探す。
const smoothstep = x => (x <= 0 ? 0 : x >= 1 ? 1 : x * x * (3 - 2 * x));
const below = (t, edge) => smoothstep((edge - t) / 0.25 + 0.5);
const COVER = {
  bra: (s, t) => below(t, 0.35),
  sports: (s, t) => below(t, 0.75),
  bikini: (s, t) => below(t, 0.45) * below(-t, 0.55) * smoothstep((0.75 * (0.65 - t) - Math.abs(s)) / 0.25 + 0.5)
};

export const MAX_DT = 1e-4;
const ARM_ACCEL = 2.0; // 腕振りが上外側を引く加速度 [m/s²] (仮定)
// 要素反転を防ぐ積分点ごとの体積障壁
const J_BARRIER = 0.6;
const BARRIER = 4; // bulk に対する倍率

const ramp = (x, w) => 0.5 * (x + Math.sqrt(x * x + w * w));

/**
 * params: { stiff, visc, rim, fiberMul, pre, garment: 'bare'|..., spec: { kn, ks, cd, slack } }
 * stiff は mu, fiber, a1, a2 に、visc は eta にかける倍率。rim は周縁ばね [N/m]。
 * fiberMul は胸を上から吊る繊維の強さの倍率、pre はその初期張力 (基準形状で pre 倍に伸びた状態とみなす)。
 */
export function createFem(mesh, params) {
  const M = MATERIAL;
  const mu = M.mu * params.stiff, eta = M.eta * params.visc;
  const fiberMul = params.fiberMul ?? 1, pre = params.pre ?? 1, fiber = M.fiber * params.stiff * fiberMul;
  const A1 = M.a1 * params.stiff, A2 = M.a2 * params.stiff, bulk = M.bulk * Math.max(1, params.stiff / 2);
  const X = mesh.nodes, n = X.length / 3, ne = mesh.hexes.length / 8;
  const dN = new Float64Array(ne * 8 * 8 * 3), wg = new Float64Array(ne * 8), dir = new Float64Array(ne * 8 * 3);
  const V0 = new Float64Array(ne), mass = new Float64Array(n);
  const corner = [[-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1], [-1, -1, 1], [1, -1, 1], [1, 1, 1], [-1, 1, 1]];
  const G3 = 1 / Math.sqrt(3);
  let yTop = 0;
  for (let i = 0; i < n; i++) yTop = Math.max(yTop, X[3 * i + 1]);
  const anchor = [0, 1.3 * yTop, 0];

  for (let e = 0; e < ne; e++) {
    for (let g = 0; g < 8; g++) {
      const q = corner[g].map(c => c * G3);
      const d = corner.map(c => [0, 1, 2].map(k => {
        let v = c[k] / 8;
        for (let m = 0; m < 3; m++) if (m !== k) v *= 1 + c[m] * q[m];
        return v;
      }));
      const J = [0, 0, 0, 0, 0, 0, 0, 0, 0], P = [0, 0, 0];
      for (let a = 0; a < 8; a++) {
        const id = mesh.hexes[8 * e + a];
        let N = 0.125;
        for (let m = 0; m < 3; m++) N *= 1 + corner[a][m] * q[m];
        for (let i = 0; i < 3; i++) {
          P[i] += N * X[3 * id + i];
          for (let k = 0; k < 3; k++) J[3 * i + k] += X[3 * id + i] * d[a][k];
        }
      }
      const [a, b, c, dd, ee, f, gg, h, ii] = J;
      const det = a * (ee * ii - f * h) - b * (dd * ii - f * gg) + c * (dd * h - ee * gg);
      if (!(det > 0)) throw new Error(`inverted reference element ${e}`);
      const inv = [ee * ii - f * h, c * h - b * ii, b * f - c * ee,
        f * gg - dd * ii, a * ii - c * gg, c * dd - a * f,
        dd * h - ee * gg, b * gg - a * h, a * ee - b * dd].map(v => v / det);
      for (let n8 = 0; n8 < 8; n8++) {
        for (let j = 0; j < 3; j++) {
          dN[((e * 8 + g) * 8 + n8) * 3 + j] = d[n8][0] * inv[j] + d[n8][1] * inv[3 + j] + d[n8][2] * inv[6 + j];
        }
      }
      wg[e * 8 + g] = det;
      V0[e] += det;
      const v = [P[0] - anchor[0], P[1] - anchor[1], P[2] - anchor[2]];
      const len = Math.hypot(...v);
      for (let i = 0; i < 3; i++) dir[(e * 8 + g) * 3 + i] = v[i] / len;
    }
    for (let a = 0; a < 8; a++) mass[mesh.hexes[8 * e + a]] += M.rho * V0[e] / 8;
  }

  // 皮膚膜: 参照形状を prestretch で割った長さを自然長とする
  const nt = mesh.tris.length / 3;
  const Dinv = new Float64Array(nt * 4), area = new Float64Array(nt);
  const nodeArea = new Float64Array(n), normal = new Float64Array(3 * n);
  for (let k = 0; k < nt; k++) {
    const [i0, i1, i2] = mesh.tris.subarray(3 * k, 3 * k + 3);
    const e1 = [0, 1, 2].map(i => X[3 * i1 + i] - X[3 * i0 + i]);
    const e2 = [0, 1, 2].map(i => X[3 * i2 + i] - X[3 * i0 + i]);
    const l1 = Math.hypot(...e1);
    const u = e1.map(v => v / l1);
    const x2 = e2[0] * u[0] + e2[1] * u[1] + e2[2] * u[2];
    const nrm = [e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2], e1[0] * e2[1] - e1[1] * e2[0]];
    const len = Math.hypot(...nrm);
    const y2 = len / l1;
    const a = l1 / M.prestretch, b = x2 / M.prestretch, d = y2 / M.prestretch;
    Dinv.set([1 / a, -b / (a * d), 0, 1 / d], 4 * k);
    area[k] = a * d / 2;
    for (const id of [i0, i1, i2]) {
      nodeArea[id] += len / 6;
      for (let i = 0; i < 3; i++) normal[3 * id + i] += nrm[i];
    }
  }

  const skin = mesh.skin;
  const garment = params.garment === 'bare' ? null : { ...params.spec, cover: COVER[params.garment] };
  const cover = new Float64Array(n), armW = new Float64Array(n);
  for (const id of skin) {
    const len = Math.hypot(normal[3 * id], normal[3 * id + 1], normal[3 * id + 2]) || 1;
    for (let i = 0; i < 3; i++) normal[3 * id + i] /= len;
    if (garment) cover[id] = garment.cover(...mesh.st[id]);
  }
  for (let l = 1; l <= NZ; l++) {
    for (let j = 0; j <= NS; j++) {
      for (let i = 0; i <= NS; i++) {
        const s = 2 * i / NS - 1, t = 2 * j / NS - 1;
        armW[nodeId(i, j, l)] = smoothstep(s) * smoothstep(t);
      }
    }
  }

  const xe = new Float64Array(24), ve = new Float64Array(24);
  const F = new Float64Array(72), C = new Float64Array(72), Jg = new Float64Array(8);
  let minJ = 1;

  /** 内力を f に足し込む (elastic=false で粘性項のみ、viscous=false で弾性項のみ)。 */
  function forces(x, v, f, elastic = true, viscous = true) {
    minJ = Infinity;
    for (let e = 0; e < ne; e++) {
      for (let a = 0; a < 8; a++) {
        const id = 3 * mesh.hexes[8 * e + a];
        for (let i = 0; i < 3; i++) { xe[3 * a + i] = x[id + i]; ve[3 * a + i] = v[id + i]; }
      }
      let vol = 0;
      for (let g = 0; g < 8; g++) {
        let f0 = 0, f1 = 0, f2 = 0, f3 = 0, f4 = 0, f5 = 0, f6 = 0, f7 = 0, f8 = 0;
        const o = (e * 8 + g) * 24;
        for (let a = 0; a < 8; a++) {
          const bx = dN[o + 3 * a], by = dN[o + 3 * a + 1], bz = dN[o + 3 * a + 2];
          const px = xe[3 * a], py = xe[3 * a + 1], pz = xe[3 * a + 2];
          f0 += px * bx; f1 += px * by; f2 += px * bz;
          f3 += py * bx; f4 += py * by; f5 += py * bz;
          f6 += pz * bx; f7 += pz * by; f8 += pz * bz;
        }
        const k = 9 * g;
        F[k] = f0; F[k + 1] = f1; F[k + 2] = f2; F[k + 3] = f3; F[k + 4] = f4; F[k + 5] = f5; F[k + 6] = f6; F[k + 7] = f7; F[k + 8] = f8;
        C[k] = f4 * f8 - f5 * f7; C[k + 1] = f5 * f6 - f3 * f8; C[k + 2] = f3 * f7 - f4 * f6;
        C[k + 3] = f2 * f7 - f1 * f8; C[k + 4] = f0 * f8 - f2 * f6; C[k + 5] = f1 * f6 - f0 * f7;
        C[k + 6] = f1 * f5 - f2 * f4; C[k + 7] = f2 * f3 - f0 * f5; C[k + 8] = f0 * f4 - f1 * f3;
        const J = f0 * C[k] + f1 * C[k + 1] + f2 * C[k + 2];
        Jg[g] = J;
        if (J < minJ) minJ = J;
        vol += J * wg[e * 8 + g];
      }
      const pressure = elastic ? bulk * (vol / V0[e] - 1) : 0;
      for (let g = 0; g < 8; g++) {
        const k = 9 * g, o = (e * 8 + g) * 24;
        const J = Math.max(Jg[g], 0.05); // 反転しかけた要素で発散させない
        let p0 = 0, p1 = 0, p2 = 0, p3 = 0, p4 = 0, p5 = 0, p6 = 0, p7 = 0, p8 = 0;
        if (elastic) {
          const c = mu * Math.pow(J, -2 / 3);
          let I1 = 0;
          for (let i = 0; i < 9; i++) I1 += F[k + i] * F[k + i];
          const barrier = Jg[g] < J_BARRIER ? BARRIER * bulk * (Jg[g] - J_BARRIER) : 0;
          const q = pressure + barrier - c * I1 / (3 * J);
          p0 = c * F[k] + q * C[k]; p1 = c * F[k + 1] + q * C[k + 1]; p2 = c * F[k + 2] + q * C[k + 2];
          p3 = c * F[k + 3] + q * C[k + 3]; p4 = c * F[k + 4] + q * C[k + 4]; p5 = c * F[k + 5] + q * C[k + 5];
          p6 = c * F[k + 6] + q * C[k + 6]; p7 = c * F[k + 7] + q * C[k + 7]; p8 = c * F[k + 8] + q * C[k + 8];
          const d = (e * 8 + g) * 3, ax = dir[d], ay = dir[d + 1], az = dir[d + 2];
          const mx = F[k] * ax + F[k + 1] * ay + F[k + 2] * az;
          const my = F[k + 3] * ax + F[k + 4] * ay + F[k + 5] * az;
          const mz = F[k + 6] * ax + F[k + 7] * ay + F[k + 8] * az;
          const lam = Math.sqrt(mx * mx + my * my + mz * mz);
          if (lam * pre > 1) { // 繊維は引っ張りにだけ効く
            const s = fiber * pre * (lam * pre - 1) / lam;
            p0 += s * mx * ax; p1 += s * mx * ay; p2 += s * mx * az;
            p3 += s * my * ax; p4 += s * my * ay; p5 += s * my * az;
            p6 += s * mz * ax; p7 += s * mz * ay; p8 += s * mz * az;
          }
        }
        if (viscous) {
          let d0 = 0, d1 = 0, d2 = 0, d3 = 0, d4 = 0, d5 = 0, d6 = 0, d7 = 0, d8 = 0;
          for (let a = 0; a < 8; a++) {
            const bx = dN[o + 3 * a], by = dN[o + 3 * a + 1], bz = dN[o + 3 * a + 2];
            const px = ve[3 * a], py = ve[3 * a + 1], pz = ve[3 * a + 2];
            d0 += px * bx; d1 += px * by; d2 += px * bz;
            d3 += py * bx; d4 += py * by; d5 += py * bz;
            d6 += pz * bx; d7 += pz * by; d8 += pz * bz;
          }
          const c0 = C[k], c1 = C[k + 1], c2 = C[k + 2], c3 = C[k + 3], c4 = C[k + 4], c5 = C[k + 5], c6 = C[k + 6], c7 = C[k + 7], c8 = C[k + 8];
          // L = Ḟ F⁻¹, F⁻¹ = cofᵀ / J
          const l0 = (d0 * c0 + d1 * c1 + d2 * c2) / J, l1 = (d0 * c3 + d1 * c4 + d2 * c5) / J, l2 = (d0 * c6 + d1 * c7 + d2 * c8) / J;
          const l3 = (d3 * c0 + d4 * c1 + d5 * c2) / J, l4 = (d3 * c3 + d4 * c4 + d5 * c5) / J, l5 = (d3 * c6 + d4 * c7 + d5 * c8) / J;
          const l6 = (d6 * c0 + d7 * c1 + d8 * c2) / J, l7 = (d6 * c3 + d7 * c4 + d8 * c5) / J, l8 = (d6 * c6 + d7 * c7 + d8 * c8) / J;
          const tr = (l0 + l4 + l8) / 3;
          const s0 = 2 * eta * (l0 - tr), s4 = 2 * eta * (l4 - tr), s8 = 2 * eta * (l8 - tr);
          const s1 = eta * (l1 + l3), s2 = eta * (l2 + l6), s5 = eta * (l5 + l7);
          p0 += s0 * c0 + s1 * c3 + s2 * c6; p1 += s0 * c1 + s1 * c4 + s2 * c7; p2 += s0 * c2 + s1 * c5 + s2 * c8;
          p3 += s1 * c0 + s4 * c3 + s5 * c6; p4 += s1 * c1 + s4 * c4 + s5 * c7; p5 += s1 * c2 + s4 * c5 + s5 * c8;
          p6 += s2 * c0 + s5 * c3 + s8 * c6; p7 += s2 * c1 + s5 * c4 + s8 * c7; p8 += s2 * c2 + s5 * c5 + s8 * c8;
        }
        const w = wg[e * 8 + g];
        for (let a = 0; a < 8; a++) {
          const bx = dN[o + 3 * a] * w, by = dN[o + 3 * a + 1] * w, bz = dN[o + 3 * a + 2] * w;
          const id = 3 * mesh.hexes[8 * e + a];
          f[id] -= p0 * bx + p1 * by + p2 * bz;
          f[id + 1] -= p3 * bx + p4 * by + p5 * bz;
          f[id + 2] -= p6 * bx + p7 * by + p8 * bz;
        }
      }
    }
    if (elastic) membrane(x, f);
    garmentForces(x, v, f, elastic, viscous);
  }

  function membrane(x, f) {
    for (let k = 0; k < nt; k++) {
      const i0 = 3 * mesh.tris[3 * k], i1 = 3 * mesh.tris[3 * k + 1], i2 = 3 * mesh.tris[3 * k + 2];
      const a = Dinv[4 * k], b = Dinv[4 * k + 1], d = Dinv[4 * k + 3];
      const ux = x[i1] - x[i0], uy = x[i1 + 1] - x[i0 + 1], uz = x[i1 + 2] - x[i0 + 2];
      const vx = x[i2] - x[i0], vy = x[i2 + 1] - x[i0 + 1], vz = x[i2 + 2] - x[i0 + 2];
      const f00 = ux * a, f10 = uy * a, f20 = uz * a;
      const f01 = ux * b + vx * d, f11 = uy * b + vy * d, f21 = uz * b + vz * d;
      const c00 = f00 * f00 + f10 * f10 + f20 * f20, c11 = f01 * f01 + f11 * f11 + f21 * f21, c01 = f00 * f01 + f10 * f11 + f20 * f21;
      const mean = (c00 + c11) / 2, half = (c00 - c11) / 2, r = Math.sqrt(half * half + c01 * c01);
      const th = 0.5 * Math.atan2(c01, half), cs = Math.cos(th), sn = Math.sin(th);
      const l1 = Math.sqrt(mean + r), l2 = Math.sqrt(Math.max(mean - r, 1e-12));
      const tension = l => {
        const e = l - 1;
        return e <= 0 ? 0 : (e < M.onset ? A1 * e : A1 * M.onset + A2 * (e - M.onset)) / l;
      };
      const t1 = tension(l1), t2 = tension(l2);
      if (t1 === 0 && t2 === 0) continue;
      const s00 = t1 * cs * cs + t2 * sn * sn, s11 = t1 * sn * sn + t2 * cs * cs, s01 = (t1 - t2) * cs * sn;
      const A = area[k];
      for (let i = 0; i < 3; i++) {
        const fa = i === 0 ? f00 : i === 1 ? f10 : f20, fb = i === 0 ? f01 : i === 1 ? f11 : f21;
        const p0 = fa * s00 + fb * s01, p1 = fa * s01 + fb * s11;
        const g1 = A * (p0 * a + p1 * b), g2 = A * (p1 * d);
        f[i1 + i] -= g1;
        f[i2 + i] -= g2;
        f[i0 + i] += g1 + g2;
      }
    }
  }

  function garmentForces(x, v, f, elastic, viscous) {
    if (!garment) return;
    for (const id of skin) {
      const c = cover[id] * nodeArea[id];
      if (c === 0) continue;
      const o = 3 * id;
      if (elastic) {
        const dx = x[o] - X[o], dy = x[o + 1] - X[o + 1], dz = x[o + 2] - X[o + 2];
        const nx = normal[o], ny = normal[o + 1], nz = normal[o + 2];
        const push = garment.kn * c * ramp(dx * nx + dy * ny + dz * nz + garment.slack, 0.002);
        f[o] -= push * nx;
        f[o + 1] -= push * ny;
        f[o + 2] -= push * nz;
        f[o + 1] += garment.ks * c * ramp(-dy, 0.002);
      }
      if (viscous) {
        const k = garment.cd * c;
        for (let i = 0; i < 3; i++) f[o + i] -= k * v[o + i];
      }
    }
  }

  const f = new Float64Array(3 * n);
  // 陽解法の安定限界は最薄の要素厚の2乗にほぼ比例した (100〜985 mL の静止計算で確認した経験則)。
  // 5 ms を割り切る刻みにする。
  const h2 = mesh.layer * mesh.layer;
  // 硬い組織や強い繊維では刻みを細かくする
  const limit = Math.min(MAX_DT, 9 * h2, 0.4 * M.rho * h2 / (4 * eta)) * Math.min(1, 1.6 / (params.stiff * Math.sqrt(fiberMul)));
  const dt = 5e-3 / Math.ceil(5e-3 / limit);

  /** 1ステップ (fem.dt 秒)。input は motion.js の11成分。damp は質量比例の追加減衰 [1/s]。 */
  function step(x, v, input, damp = 0) {
    f.fill(0);
    forces(x, v, f);
    for (const id of mesh.rim) {
      const o = 3 * id, k = params.rim / NZ, c = 0.02 * k;
      for (let i = 0; i < 3; i++) f[o + i] -= k * (x[o + i] - X[o + i]) + c * v[o + i];
    }
    const fx = input[0], fy = input[1], fz = input[2], wx = input[3], wy = input[4], wz = input[5];
    const ax = input[6], ay = input[7], az = input[8], p = input[9] * ARM_ACCEL;
    for (let i = 0; i < n; i++) {
      if (mesh.fixed[i]) continue;
      const o = 3 * i, m = mass[i];
      const rx = x[o] + mesh.center[0], ry = x[o + 1] + mesh.center[1], rz = x[o + 2] + mesh.center[2];
      const vx = v[o], vy = v[o + 1], vz = v[o + 2];
      const cx = wy * rz - wz * ry, cy = wz * rx - wx * rz, cz = wx * ry - wy * rx;
      let gx = fx - (ay * rz - az * ry) - (wy * cz - wz * cy) - 2 * (wy * vz - wz * vy);
      let gy = fy - (az * rx - ax * rz) - (wz * cx - wx * cz) - 2 * (wz * vx - wx * vz);
      let gz = fz - (ax * ry - ay * rx) - (wx * cy - wy * cx) - 2 * (wx * vy - wy * vx);
      const a = p * armW[i];
      gx += 0.5 * a; gy += 0.5 * a; gz += 0.7 * a;
      // 胸壁へのめり込み
      const wall = x[o + 2] < 0 ? -x[o + 2] * 50 / m : 0;
      v[o] = vx + dt * (f[o] / m + gx - damp * vx);
      v[o + 1] = vy + dt * (f[o + 1] / m + gy - damp * vy);
      v[o + 2] = vz + dt * (f[o + 2] / m + gz + wall - damp * vz);
      x[o] += dt * v[o];
      x[o + 1] += dt * v[o + 1];
      x[o + 2] += dt * v[o + 2];
    }
  }

  return {
    mesh, mass, armW, ARM_ACCEL, forces, step, dt,
    get minJ() { return minJ; }
  };
}

const REST_INPUT = Float64Array.from([0, -9.80665, 0, 0, 0, 0, 0, 0, 0, 0, 0]);

/** 重力下の静止形状。 */
export function equilibrium(fem, duration = 1.2) {
  const x = Float64Array.from(fem.mesh.nodes), v = new Float64Array(x.length);
  const steps = Math.round(duration / fem.dt);
  for (let s = 0; s < steps; s++) fem.step(x, v, REST_INPUT, s < 0.85 * steps ? 25 : 60);
  let vmax = 0;
  for (const u of v) vmax = Math.max(vmax, Math.abs(u));
  if (!Number.isFinite(vmax)) throw new Error('equilibrium diverged');
  return { x, vmax };
}

export function pointDisp(mesh, x, x0, out, offset = 0) {
  mesh.points.forEach((p, k) => {
    for (let i = 0; i < 3; i++) {
      let s = 0;
      for (let a = 0; a < 4; a++) s += p.w[a] * (x[3 * p.ids[a] + i] - x0[3 * p.ids[a] + i]);
      out[offset + 3 * k + i] = s * 1000; // mm
    }
  });
  return out;
}

export const INPUT_DT = 1e-3;
export const RECORD_DT = 5e-3;
export const SNAP_DT = 40e-3;

/** 入力を 1 ms 刻みで表にする。 */
export function tabulate(inputFn, duration) {
  const n = Math.round(duration / INPUT_DT) + 2;
  const data = new Float64Array(n * 11);
  for (let i = 0; i < n; i++) inputFn(i * INPUT_DT, data.subarray(11 * i, 11 * i + 11));
  return { n, duration, data };
}

export function sampleInput(table, t, out) {
  const u = Math.min(table.n - 1.000001, t / INPUT_DT), i = Math.floor(u), a = u - i;
  for (let k = 0; k < 11; k++) out[k] = (1 - a) * table.data[11 * i + k] + a * table.data[11 * (i + 1) + k];
  return out;
}

/** 静止から動かして、19点の相対変位 [mm] (5 ms 刻み) と全節点の変位 (40 ms 刻み) を記録する。 */
export function simulate(fem, x0, table) {
  const x = Float64Array.from(x0), v = new Float64Array(x.length), input = new Float64Array(11);
  const perRecord = Math.round(RECORD_DT / fem.dt), perSnap = Math.round(SNAP_DT / RECORD_DT);
  const nrec = Math.round(table.duration / RECORD_DT);
  const y = new Float64Array(nrec * 57), snaps = [];
  let minJ = 1;
  for (let r = 0; r < nrec; r++) {
    for (let s = 0; s < perRecord; s++) {
      sampleInput(table, (r * perRecord + s + 0.5) * fem.dt, input);
      fem.step(x, v, input);
    }
    minJ = Math.min(minJ, fem.minJ);
    pointDisp(fem.mesh, x, x0, y, 57 * r);
    if (!Number.isFinite(y[57 * r])) throw new Error(`FEM diverged at t=${(r + 1) * RECORD_DT}`);
    if ((r + 1) % perSnap === 0) snaps.push(Float32Array.from(x, (u, i) => u - x0[i]));
  }
  return { y, snaps, minJ };
}
