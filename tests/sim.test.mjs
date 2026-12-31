// node --test tests/*.test.mjs
import { test } from 'node:test';
import assert from 'node:assert/strict';
import model from '../sim/data/model.js';
import { createBreast, createModel } from '../sim/lib/breast.js';
import { eigenSymmetric, rbfWeights, SUBSTEP } from '../sim/lib/formula.js';
import { GARMENTS, makeBreast, N3, TENSIONS, VOLUMES } from '../sim/lib/geometry.js';
import { createLocal } from '../sim/lib/local.js';
import { inputs, mirror, MOTIONS, REST } from '../sim/lib/motion.js';

const coefficients = createModel(model);

function run(coef, inputAt, seconds) {
  const breast = createBreast(coef), out = [];
  for (let s = 1; s * SUBSTEP <= seconds; s++) {
    breast.step(inputAt(s * SUBSTEP), SUBSTEP);
    if (s % 3 === 0) out.push(Float64Array.from(breast.output()));
  }
  return out;
}

const n3Range = out => {
  const y = out.map(o => o[3 * N3 + 1]);
  return Math.max(...y) - Math.min(...y);
};

test('全108条件の係数があり、K と C は正定値', () => {
  for (const tension of TENSIONS) {
    for (const volume of VOLUMES) {
      for (const garment of GARMENTS) {
        const c = coefficients(volume, garment, tension);
        for (const key of ['K', 'C']) {
          const { values } = eigenSymmetric(c[key], 5);
          assert.ok(Math.min(...values) > 0, `${volume} ${garment} ${tension} ${key}: ${values}`);
        }
      }
    }
  }
});

test('静止していれば変位は 0 のまま', () => {
  for (const garment of GARMENTS) {
    const out = run(coefficients(400, garment), () => REST, 1);
    assert.ok(Math.max(...out.at(-1).map(Math.abs)) < 1e-6);
  }
});

test('全動作・全条件で発散せず、変位は 150 mm 未満', () => {
  for (const volume of [100, 400, 743.54, 984.55]) {
    for (const garment of GARMENTS) {
      for (const tension of TENSIONS) {
        const coef = coefficients(volume, garment, tension);
        for (const name of MOTIONS) {
          for (const o of run(coef, t => inputs(name, t), 6)) {
            assert.ok(o.every(v => Number.isFinite(v) && Math.abs(v) < 150), `${volume} ${garment} ${tension} ${name}`);
          }
        }
      }
    }
  }
});

test('激しい入力の後で静止に戻る', () => {
  const coef = coefficients(984.55, 'bare');
  const out = run(coef, t => (t < 0.5 ? Float64Array.from([30, -40, 30, 5, 5, 5, 50, 50, 50, 1, 1]) : REST), 8);
  assert.ok(Math.max(...out.at(-1).map(Math.abs)) < 1, `${Math.max(...out.at(-1).map(Math.abs))}`);
});

test('走行の先端の上下幅は、着衣なし > ブラ、大 > 小', () => {
  const at = (v, g) => n3Range(run(coefficients(v, g), t => inputs('run', t), 2.7).slice(280));
  assert.ok(at(400, 'bare') > at(400, 'bra'));
  assert.ok(at(400, 'bra') > at(400, 'sports'));
  assert.ok(at(743.54, 'bare') > at(200, 'bare'));
});

// 大きいサイズは固有振動数が走行の上下動 (約 3 Hz) に近く、張りで上下幅がほとんど変わらないので対象外。
test('400 mL 以下では、走行の先端の上下幅は張りが強いほど小さい', () => {
  for (const volume of [100, 200, 400]) {
    const [soft, standard, firm] = TENSIONS.map(s => n3Range(run(coefficients(volume, 'bare', s), t => inputs('run', t), 2.7).slice(280)));
    assert.ok(soft > standard && standard > firm, `${volume}: ${soft} ${standard} ${firm}`);
  }
});

test('張りの補間は表の値の近くで連続', () => {
  for (const tension of [0, 0.5, 1]) {
    const a = coefficients(400, 'bare', tension), b = coefficients(400, 'bare', Math.abs(tension - 1e-5));
    for (const key of ['K', 'C', 'B', 'theta', 'x0']) {
      const scale = Math.max(...a[key].map(Math.abs));
      a[key].forEach((v, i) => assert.ok(Math.abs(v - b[key][i]) < 1e-3 * scale, `${tension} ${key}[${i}]`));
    }
  }
});

test('左右の胸は静止時に重ならず、間隔は 45 mm 以下', () => {
  for (const volume of VOLUMES) {
    const mesh = makeBreast(volume);
    const gap = 2000 * (mesh.center[0] - Math.max(...mesh.skin.map(id => mesh.nodes[3 * id])));
    assert.ok(gap > 0 && gap < 45, `${volume}: ${gap}`);
  }
});

test('静止時の先端は、張りが強いほど高い', () => {
  for (const volume of VOLUMES) {
    const mesh = makeBreast(volume), tip = mesh.points[N3];
    const [soft, standard, firm] = TENSIONS.map(s => {
      const { x0 } = coefficients(volume, 'bare', s);
      return tip.ids.reduce((sum, id, a) => sum + tip.w[a] * x0[3 * mesh.skin.indexOf(id) + 1], 0);
    });
    assert.ok(soft < standard && standard < firm, `${volume}: ${soft} ${standard} ${firm}`);
  }
});

test('体積の補間は表の値の近くで連続', () => {
  const a = coefficients(400, 'bare'), b = coefficients(400.01, 'bare');
  for (const key of ['K', 'C', 'B', 'theta']) {
    const scale = Math.max(...a[key].map(Math.abs));
    a[key].forEach((v, i) => assert.ok(Math.abs(v - b[key][i]) < 1e-3 * scale, `${key}[${i}]`));
  }
});

const localPeak = (tension, amount, hz) => {
  const mesh = makeBreast(400);
  const points = mesh.points.map(p => [0, 1, 2].map(i => p.ids.reduce((s, id, a) => s + p.w[a] * mesh.nodes[3 * id + i], 0)));
  const local = createLocal(points, tension), target = new Float64Array(57);
  let peak = 0;
  for (let s = 0; s * SUBSTEP < 3; s++) {
    for (let j = 0; j < 19; j++) target[3 * j + 1] = 30 * Math.sin(2 * Math.PI * hz * s * SUBSTEP);
    local.step(target, SUBSTEP);
    peak = Math.max(peak, ...local.offset(amount).map(Math.abs));
  }
  return { peak, spread: Math.max(...local.offset(amount)) - Math.min(...local.offset(amount).filter((_, i) => i % 3 === 1)) };
};

test('局所の揺れは、静止と強さ0では 0、大きさに上限があり、点ごとに異なる', () => {
  assert.equal(localPeak(0.5, 1, 0).peak, 0);
  assert.equal(localPeak(0.5, 0, 2.7).peak, 0);
  for (const tension of TENSIONS) {
    const { peak, spread } = localPeak(tension, 2, 2.7);
    assert.ok(peak > 1 && peak <= 12, `${tension}: ${peak}`);
    assert.ok(spread > 0.5, `${tension}: ${spread}`);
  }
  assert.ok(localPeak(0, 1, 2.7).peak > localPeak(1, 1, 2.7).peak);
});

test('mirror は2回で元に戻る', () => {
  const x = inputs('dance', 1.234);
  assert.deepEqual(mirror(mirror(x)), x);
});

test('線形 RBF は中心の値を再現する', () => {
  const mesh = makeBreast(400);
  const points = mesh.points.map(p => [0, 1, 2].map(i => p.ids.reduce((s, id, a) => s + p.w[a] * mesh.nodes[3 * id + i], 0)));
  const w = rbfWeights(points, points);
  w.forEach((row, i) => row.forEach((v, j) => assert.ok(Math.abs(v - (i === j ? 1 : 0)) < 1e-8)));
});

test('メッシュの体積は指定値と一致する', () => {
  for (const volume of VOLUMES) {
    const mesh = makeBreast(volume);
    let v = 0;
    for (let k = 0; k < mesh.tris.length; k += 3) {
      const [a, b, c] = [0, 1, 2].map(i => mesh.tris[k + i]);
      const P = id => [0, 1, 2].map(i => mesh.nodes[3 * id + i]);
      const [p, q, r] = [P(a), P(b), P(c)];
      const area = 0.5 * ((q[0] - p[0]) * (r[1] - p[1]) - (r[0] - p[0]) * (q[1] - p[1]));
      v += area * (p[2] + q[2] + r[2]) / 3;
    }
    // 12分割の面は連続形状より小さい (約 2.6%)
    assert.ok(Math.abs(v * 1e6 - volume) / volume < 0.03, `${volume}: ${v * 1e6}`);
  }
});
