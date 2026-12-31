// 1条件ぶんの3段階同定: ① 5自由度の力学 → ② 19点への基本写像 y0 → ③ 履歴補正 W。
import { makeBreast, N3 } from '../sim/lib/geometry.js';
import { inputs } from '../sim/lib/motion.js';
import {
  baseFeatures, baseOutput, correct, createHistory, createOscillator, eigenSymmetric,
  N0, NH, NQ, NR, NY, SUBSTEP
} from '../sim/lib/formula.js';

const RECORD_DT = 5e-3;
const SUB = Math.round(RECORD_DT / SUBSTEP);
export const Q_SCALE = 1000 * Math.sqrt(19); // q = Vᵀ y / Q_SCALE [m]
const K_FLOOR = (2 * Math.PI) ** 2; // 固有振動数 ≥ 1 Hz
const C_FLOOR = 1;                  // 極の実部 ≤ −0.5 s⁻¹
// 回転の項 E, N はてこの長さ (約 0.1 m) 程度、腕振り P は 1 m/s² 程度のはず。
// 仮想力は u* に入っているので、学習にない回転の組み合わせで暴れないよう 0 へ引き寄せる。
const SIGMA = i => (i < 45 ? 0 : i < 90 ? 0.1 : i < 95 ? 1 : 0); // p の添字 → 事前の広がり

const DIRS = [];
for (let i = 0; i < NQ; i++) for (const s of [1, -1]) DIRS.push(Array.from({ length: NQ }, (_, j) => (i === j ? s : 0)));
DIRS.push([Math.SQRT1_2, Math.SQRT1_2, 0, 0, 0], [-Math.SQRT1_2, -Math.SQRT1_2, 0, 0, 0]);

const WEIGHT_BASE = { run: 2.1, walk: 1.65, impact: 1.25 };       // ② の重み
const WEIGHT_HIST = { walk: 2.4, run: 2.25, twist: 1.22 };        // ③ の c_k

// ---- 線形代数 ----------------------------------------------------------
/** 対称正定値 A x = b (b は m 列, 行優先)。A は壊さない。 */
function cholSolve(A, b, n, m = 1) {
  const L = new Float64Array(n * n);
  for (let i = 0; i < n; i++) {
    for (let j = 0; j <= i; j++) {
      let s = A[i * n + j];
      for (let k = 0; k < j; k++) s -= L[i * n + k] * L[j * n + k];
      if (i === j) L[i * n + i] = Math.sqrt(Math.max(s, 1e-300));
      else L[i * n + j] = s / L[j * n + j];
    }
  }
  const x = Float64Array.from(b);
  for (let c = 0; c < m; c++) {
    for (let i = 0; i < n; i++) {
      let s = x[i * m + c];
      for (let k = 0; k < i; k++) s -= L[i * n + k] * x[k * m + c];
      x[i * m + c] = s / L[i * n + i];
    }
    for (let i = n - 1; i >= 0; i--) {
      let s = x[i * m + c];
      for (let k = i + 1; k < n; k++) s -= L[k * n + i] * x[k * m + c];
      x[i * m + c] = s / L[i * n + i];
    }
  }
  return x;
}

// ---- 入力と 5自由度の目標 ---------------------------------------------
function inputTable(name, nrec) {
  const data = new Float64Array(nrec * SUB * 11);
  for (let s = 0; s < nrec * SUB; s++) inputs(name, (s + 0.5) * SUBSTEP, data.subarray(11 * s, 11 * s + 11));
  return data;
}

function project(y, V) {
  const n = y.length / NY, q = new Float64Array(n * NQ);
  for (let r = 0; r < n; r++) {
    for (let i = 0; i < NQ; i++) {
      let s = 0;
      for (let k = 0; k < NY; k++) s += V[k * NQ + i] * y[r * NY + k];
      q[r * NQ + i] = s / Q_SCALE;
    }
  }
  return q;
}

/** 記録時刻 (5 ms ごと) の q を返す。each があれば各記録時刻で呼ぶ。 */
function rollout(coef, table, nrec, out, each) {
  const osc = createOscillator(coef), history = each ? createHistory() : null;
  for (let r = 0; r < nrec; r++) {
    for (let s = 0; s < SUB; s++) {
      const o = 11 * (r * SUB + s), input = table.subarray(o, o + 11);
      osc.step(input, SUBSTEP);
      history?.push(input, osc, SUBSTEP);
    }
    out?.set(osc.q, r * NQ);
    each?.(r, table.subarray(11 * (r * SUB + SUB - 1), 11 * (r * SUB + SUB)), osc, history);
  }
}

// ---- ① 力学の同定 ------------------------------------------------------
const symIndex = [];
for (let i = 0; i < NQ; i++) for (let j = i; j < NQ; j++) symIndex.push([i, j]);
const NP = 15 + 15 + 15 + 15 + 30 + 5 + NR + NR;

/** 最適化パラメータ → 係数。K, C は Cholesky 因子で正定値、非線形ばね・減衰は非負。 */
function unpack(p, thresholds, r0) {
  const psd = (offset, floor) => {
    const L = new Float64Array(25), out = new Float64Array(25);
    let k = offset;
    for (let i = 0; i < NQ; i++) for (let j = 0; j <= i; j++) L[5 * i + j] = p[k++];
    for (let i = 0; i < NQ; i++) {
      for (let j = 0; j < NQ; j++) {
        for (let m = 0; m < NQ; m++) out[5 * i + j] += L[5 * i + m] * L[5 * j + m];
        if (i === j) out[5 * i + j] += floor;
      }
    }
    return out;
  };
  const c = {
    K: psd(0, K_FLOOR), C: psd(15, C_FLOOR),
    B: p.slice(30, 45), E: p.slice(45, 60), N: p.slice(60, 90), P: p.slice(90, 95),
    n: new Float64Array(NR * NQ), b: new Float64Array(NR), d: new Float64Array(NR), r0
  };
  for (let k = 0; k < NR; k++) {
    const s = Math.abs(p[95 + k]);
    for (let i = 0; i < NQ; i++) c.n[5 * k + i] = s * DIRS[k][i];
    c.b[k] = s * thresholds[k];
    c.d[k] = p[95 + NR + k] ** 2;
  }
  return c;
}

/** 方程式誤差の最小二乗で初期値を作る (非線形ばねは 0 に近い値から始める)。 */
function initialGuess(targets, tables, r0) {
  const nx = 15 + 15 + 15 + 15 + 30 + 5;
  const A = new Float64Array(nx * nx), g = new Float64Array(nx), row = new Float64Array(nx);
  const coef0 = { r0, B: new Float64Array(15) };
  targets.forEach(({ q, nrec }, m) => {
    const at = (r, i) => q[Math.max(0, Math.min(nrec - 1, r)) * NQ + i];
    for (let r = 4; r < nrec - 4; r++) {
      const input = tables[m].subarray(11 * ((r + 1) * SUB - 1), 11 * (r + 1) * SUB);
      const w = [input[3], input[4], input[5]], al = [input[6], input[7], input[8]];
      const rr = coef0.r0;
      const c = [w[1] * rr[2] - w[2] * rr[1], w[2] * rr[0] - w[0] * rr[2], w[0] * rr[1] - w[1] * rr[0]];
      const u = [
        input[0] - (al[1] * rr[2] - al[2] * rr[1]) - (w[1] * c[2] - w[2] * c[1]),
        input[1] - (al[2] * rr[0] - al[0] * rr[2]) - (w[2] * c[0] - w[0] * c[2]) + 9.80665,
        input[2] - (al[0] * rr[1] - al[1] * rr[0]) - (w[0] * c[1] - w[1] * c[0])
      ];
      const omega = [w[0] * w[0], w[1] * w[1], w[2] * w[2], w[0] * w[1], w[1] * w[2], w[0] * w[2]];
      for (let e = 0; e < NQ; e++) {
        const acc = (at(r + 2, e) - 2 * at(r, e) + at(r - 2, e)) / (4 * RECORD_DT * RECORD_DT);
        row.fill(0);
        symIndex.forEach(([i, j], k) => {
          const pairs = i === e ? j : j === e ? i : -1;
          if (pairs < 0) return;
          row[k] = -at(r, pairs);
          row[15 + k] = -(at(r + 1, pairs) - at(r - 1, pairs)) / (2 * RECORD_DT);
        });
        for (let j = 0; j < 3; j++) { row[30 + 3 * e + j] = u[j]; row[45 + 3 * e + j] = al[j]; }
        for (let j = 0; j < 6; j++) row[60 + 6 * e + j] = omega[j];
        row[90 + e] = input[9];
        for (let i = 0; i < nx; i++) {
          if (row[i] === 0) continue;
          g[i] += row[i] * acc;
          for (let j = 0; j < nx; j++) A[i * nx + j] += row[i] * row[j];
        }
      }
    }
  });
  // nx の並びは p と同じ区分 (30 からは B, E, N, P) だが K, C は対称行列の成分
  for (let i = 0; i < nx; i++) {
    const sigma = SIGMA(i);
    A[i * nx + i] += 1e-6 * A[i * nx + i] + (sigma ? 1 / sigma ** 2 : 1e-3);
  }
  const x = cholSolve(A, g, nx);

  const p = new Float64Array(NP);
  for (const [offset, source, floor, fallback] of [[0, 0, K_FLOOR, 900], [15, 15, C_FLOOR, 8]]) {
    const M = new Float64Array(25);
    symIndex.forEach(([i, j], k) => { M[5 * i + j] = M[5 * j + i] = x[source + k]; });
    const { values, vectors } = eigenSymmetric(M, NQ);
    const clamped = values.map(v => Math.max(v - floor, fallback * 0.2));
    const S = new Float64Array(25);
    for (let i = 0; i < 5; i++) for (let j = 0; j < 5; j++) for (let k = 0; k < 5; k++) S[5 * i + j] += vectors[5 * i + k] * clamped[k] * vectors[5 * j + k];
    const L = new Float64Array(25);
    for (let i = 0; i < 5; i++) {
      for (let j = 0; j <= i; j++) {
        let s = S[5 * i + j];
        for (let k = 0; k < j; k++) s -= L[5 * i + k] * L[5 * j + k];
        L[5 * i + j] = i === j ? Math.sqrt(Math.max(s, 1e-6)) : s / L[5 * j + j];
      }
    }
    let k = offset;
    for (let i = 0; i < 5; i++) for (let j = 0; j <= i; j++) p[k++] = L[5 * i + j];
  }
  for (let i = 30; i < 95; i++) p[i] = x[i];
  for (let k = 0; k < NR; k++) { p[95 + k] = 3; p[95 + NR + k] = 0.05; }
  return p;
}

/** 出力誤差を Levenberg–Marquardt で最小化する。 */
function refine(p, thresholds, r0, targets, tables, lambda, iterations = 30) {
  const offsets = [];
  let total = 0;
  for (const t of targets) { offsets.push(total); total += t.nrec * NQ; }
  const prior = Float64Array.from(p);
  const tmp = targets.map(t => new Float64Array(t.nrec * NQ));
  const residual = params => {
    const coef = unpack(params, thresholds, r0);
    const out = new Float64Array(total + NP);
    targets.forEach((t, m) => {
      rollout(coef, tables[m], t.nrec, tmp[m]);
      for (let i = 0; i < tmp[m].length; i++) {
        const v = t.weight * (tmp[m][i] - t.q[i]);
        out[offsets[m] + i] = Number.isFinite(v) ? Math.max(-1e3, Math.min(1e3, v)) : 1e3;
      }
    });
    for (let i = 0; i < NP; i++) {
      const sigma = SIGMA(i);
      out[total + i] = sigma ? lambda * params[i] / sigma : 2e-3 * (params[i] - prior[i]) / (Math.abs(prior[i]) + 1);
    }
    return out;
  };
  const cost = r => r.reduce((s, v) => s + v * v, 0);
  let r = residual(p), best = cost(r), damp = 1e-2;
  const J = Array.from({ length: NP }, () => new Float64Array(total + NP));
  for (let it = 0; it < iterations; it++) {
    for (let j = 0; j < NP; j++) {
      const h = 1e-6 * (Math.abs(p[j]) + 0.1), q = Float64Array.from(p);
      q[j] += h;
      const rj = residual(q);
      for (let i = 0; i < rj.length; i++) J[j][i] = (rj[i] - r[i]) / h;
    }
    const A = new Float64Array(NP * NP), g = new Float64Array(NP);
    for (let a = 0; a < NP; a++) {
      let s = 0;
      for (let i = 0; i < r.length; i++) s -= J[a][i] * r[i];
      g[a] = s;
      for (let b = 0; b <= a; b++) {
        let t = 0;
        const Ja = J[a], Jb = J[b];
        for (let i = 0; i < r.length; i++) t += Ja[i] * Jb[i];
        A[a * NP + b] = A[b * NP + a] = t;
      }
    }
    let accepted = false;
    while (!accepted && damp < 1e7) {
      const M = Float64Array.from(A);
      for (let a = 0; a < NP; a++) M[a * NP + a] += damp * (A[a * NP + a] + 1e-9);
      const step = cholSolve(M, g, NP);
      const q = p.map((v, i) => v + step[i]);
      const rq = residual(q), c = cost(rq);
      if (c < best) {
        const gain = (best - c) / best;
        p = q; r = rq; best = c; damp = Math.max(1e-6, damp / 3); accepted = true;
        if (gain < 2e-4) return p;
      } else damp *= 8;
    }
    if (!accepted) break;
  }
  return p;
}

// ---- 指標 ---------------------------------------------------------------
const rms = a => Math.sqrt(a.reduce((s, v) => s + v * v, 0) / a.length);
const n3y = y => Float64Array.from({ length: y.length / NY }, (_, r) => y[r * NY + 3 * N3 + 1]);
const amp = u => Math.max(...u) - Math.min(...u);

export function metrics(pred, truth) {
  const u = n3y(truth), uh = n3y(pred);
  return {
    E: Math.sqrt(pred.reduce((s, v, i) => s + (v - truth[i]) ** 2, 0) / pred.length),
    EY: rms(uh.map((v, i) => v - u[i])),
    DA: Math.abs(amp(uh) - amp(u)),
    A: amp(u), rmsU: rms(u), rmsY: rms(truth)
  };
}
const score = m => 0.6 * m.E / (m.rmsY + 0.4) + 0.2 * m.EY / (m.rmsU + 0.4) + 0.2 * m.DA / (m.A + 1);

// ---- ③ 履歴補正 ---------------------------------------------------------
function fitHistory(sets) {
  const n = 4 * NH, col = 3 * N3 + 1;
  for (const s of sets) {
    const c = WEIGHT_HIST[s.name] ?? 1;
    const w = (c / (1 + 0.25 * rms(s.y))) ** 2 / s.nrec;
    s.G = new Float64Array(n * n);
    s.g = new Float64Array(n * NY);
    for (let r = 0; r < s.nrec; r++) {
      const h = s.h.subarray(r * n, (r + 1) * n);
      for (let i = 0; i < n; i++) {
        const hi = w * h[i];
        if (hi === 0) continue;
        for (let j = 0; j <= i; j++) s.G[i * n + j] += hi * h[j];
        for (let k = 0; k < NY; k++) s.g[i * NY + k] += hi * (s.y[r * NY + k] - s.y0[r * NY + k]);
      }
    }
    for (let i = 0; i < n; i++) for (let j = 0; j < i; j++) s.G[j * n + i] = s.G[i * n + j];
  }

  function solve(train, lambda, beta) {
    const G = new Float64Array(n * n), g = new Float64Array(n * NY);
    for (const s of train) {
      for (let i = 0; i < G.length; i++) G[i] += s.G[i];
      for (let i = 0; i < g.length; i++) g[i] += s.g[i];
    }
    for (let i = 0; i < n; i++) G[i * n + i] += lambda * lambda;
    const W = cholSolve(G, g, n, NY);
    if (beta > 0) {
      // 式(5): 先端の上下幅の罰則。最大・最小の時刻を更新しながら 60% 旧 + 40% 新で 12 回。
      let w = Float64Array.from({ length: n }, (_, i) => W[i * NY + col]);
      for (let it = 0; it < 12; it++) {
        const A = Float64Array.from(G), b = Float64Array.from({ length: n }, (_, i) => g[i * NY + col]);
        for (const s of train) {
          let hi = 0, lo = 0, vmax = -Infinity, vmin = Infinity;
          for (let r = 0; r < s.nrec; r++) {
            let v = s.y0[r * NY + col];
            for (let i = 0; i < n; i++) v += s.h[r * n + i] * w[i];
            if (v > vmax) { vmax = v; hi = r; }
            if (v < vmin) { vmin = v; lo = r; }
          }
          const A_k = amp(n3y(s.y));
          const k2 = (beta / (1 + 0.04 * A_k)) ** 2;
          const d = Float64Array.from({ length: n }, (_, i) => s.h[hi * n + i] - s.h[lo * n + i]);
          const target = A_k - (s.y0[hi * NY + col] - s.y0[lo * NY + col]);
          for (let i = 0; i < n; i++) {
            b[i] += k2 * d[i] * target;
            for (let j = 0; j < n; j++) A[i * n + j] += k2 * d[i] * d[j];
          }
        }
        const next = cholSolve(A, b, n);
        w = w.map((v, i) => 0.6 * v + 0.4 * next[i]);
      }
      for (let i = 0; i < n; i++) W[i * NY + col] = w[i];
    }
    const out = new Float64Array(NY * n);
    for (let k = 0; k < NY; k++) for (let i = 0; i < n; i++) out[k * n + i] = W[i * NY + k];
    return out;
  }

  const predict = (s, W) => {
    const out = Float64Array.from(s.y0);
    for (let r = 0; r < s.nrec; r++) correct({ W }, s.h.subarray(r * n, (r + 1) * n), out.subarray(r * NY, (r + 1) * NY));
    return out;
  };
  const mean = a => a.reduce((s, v) => s + v, 0) / a.length;

  let best = { value: Infinity };
  for (const lambda of [0.2, 0.5, 1, 2]) {
    for (const beta of [0, 0.35]) {
      const cv = mean(sets.map(held => score(metrics(predict(held, solve(sets.filter(s => s !== held), lambda, beta)), held.y))));
      const W = solve(sets, lambda, beta);
      const full = mean(sets.map(s => score(metrics(predict(s, W), s.y))));
      if (cv + 0.7 * full < best.value) best = { value: cv + 0.7 * full, lambda, beta, W };
    }
  }
  return best;
}

// ---- 全体 ---------------------------------------------------------------
export function fitCondition({ cond, V, fit, evaluate, lambda = 0.03 }) {
  const names = [...fit, ...evaluate];
  const tables = {}, truth = {};
  for (const name of names) {
    const y = cond.motions[name].y;
    truth[name] = { y, nrec: y.length / NY, q: project(y, V) };
    tables[name] = inputTable(name, truth[name].nrec);
  }

  // r0: 表面節点の平均 z の半分を底面中心に足す
  let z = 0;
  for (let i = 2; i < cond.x0.length; i += 3) z += cond.x0[i];
  const { center } = makeBreast(cond.volume, cond.tension);
  const r0 = Float64Array.from([center[0], center[1], center[2] + z / (cond.x0.length / 3) / 2]);

  const thresholds = DIRS.map(dir => {
    const xs = [];
    for (const name of fit) {
      const { q, nrec } = truth[name];
      for (let r = 0; r < nrec; r++) xs.push(dir.reduce((s, d, i) => s + d * q[r * NQ + i], 0));
    }
    xs.sort((a, b) => a - b);
    return Math.max(0.002, xs[Math.floor(0.8 * xs.length)]);
  });

  const targets = fit.map(name => {
    const t = truth[name];
    return { ...t, weight: (WEIGHT_BASE[name] ?? 1) / (rms(t.q) + 4e-4) / Math.sqrt(t.nrec) };
  });
  const fitTables = fit.map(n => tables[n]);
  let p = initialGuess(targets, fitTables, r0);
  p = refine(p, thresholds, r0, targets, fitTables, lambda);
  const coef = unpack(p, thresholds, r0);

  // ② 基本写像
  const sets = {};
  for (const name of names) {
    const { nrec } = truth[name];
    const phi = new Float64Array(nrec * N0), h = new Float64Array(nrec * 4 * NH), q = new Float64Array(nrec * NQ);
    rollout(coef, tables[name], nrec, q, (r, input, osc, history) => {
      baseFeatures(input, osc, history, phi.subarray(r * N0, (r + 1) * N0));
      history.features(h.subarray(r * 4 * NH, (r + 1) * 4 * NH));
    });
    sets[name] = { name, nrec, phi, h, y: truth[name].y, qError: rms(q.map((v, i) => v - truth[name].q[i])) / (rms(truth[name].q) + 1e-9) };
  }
  const scale = new Float64Array(N0);
  let count = 0;
  for (const name of fit) {
    const s = sets[name];
    for (let r = 0; r < s.nrec; r++) for (let j = 0; j < N0; j++) scale[j] += s.phi[r * N0 + j] ** 2;
    count += s.nrec;
  }
  for (let j = 0; j < N0; j++) scale[j] = Math.sqrt(scale[j] / count) + 1e-3;
  const G = new Float64Array(N0 * N0), g = new Float64Array(N0 * NY);
  for (const name of fit) {
    const s = sets[name], w = (WEIGHT_BASE[name] ?? 1) ** 2;
    for (let r = 0; r < s.nrec; r++) {
      for (let i = 0; i < N0; i++) {
        const a = w * s.phi[r * N0 + i] / scale[i];
        for (let j = 0; j < N0; j++) G[i * N0 + j] += a * s.phi[r * N0 + j] / scale[j];
        for (let k = 0; k < NY; k++) g[i * NY + k] += a * s.y[r * NY + k];
      }
    }
  }
  for (let i = 0; i < N0; i++) G[i * N0 + i] += 1e-4 * count;
  const sol = cholSolve(G, g, N0, NY);
  coef.theta = new Float64Array(NY * N0);
  for (let k = 0; k < NY; k++) for (let j = 0; j < N0; j++) coef.theta[k * N0 + j] = sol[j * NY + k] / scale[j];
  coef.clip = Float64Array.from({ length: 19 }, (_, k) => {
    let max = 0;
    for (const name of fit) {
      const s = sets[name];
      for (let r = 0; r < s.nrec; r++) max = Math.max(max, Math.hypot(s.y[r * NY + 3 * k], s.y[r * NY + 3 * k + 1], s.y[r * NY + 3 * k + 2]));
    }
    return 1.15 * max;
  });
  for (const name of names) {
    const s = sets[name];
    s.y0 = new Float64Array(s.nrec * NY);
    for (let r = 0; r < s.nrec; r++) baseOutput(coef, s.phi.subarray(r * N0, (r + 1) * N0), s.y0.subarray(r * NY, (r + 1) * NY));
  }

  // ③ 履歴補正
  const history = fitHistory(fit.map(n => sets[n]));
  coef.W = history.W;

  const report = {};
  for (const name of names) {
    const s = sets[name];
    const full = Float64Array.from(s.y0);
    for (let r = 0; r < s.nrec; r++) correct(coef, s.h.subarray(r * 4 * NH, (r + 1) * 4 * NH), full.subarray(r * NY, (r + 1) * NY));
    report[name] = { base: metrics(s.y0, s.y), full: metrics(full, s.y), qError: s.qError };
  }
  return { coef, report, lambda: history.lambda, beta: history.beta };
}
