import model from './data/model.js';
import { createBreast, createModel } from './lib/breast.js';
import { rbfWeights, SUBSTEP } from './lib/formula.js';
import { GARMENT_EDGES } from './lib/garment.js';
import { APEX_T, bilinear, makeBreast, nodeId, N3, NS, NZ } from './lib/geometry.js';
import { createLocal } from './lib/local.js';
import { G, inputsFrom, mirror, pose, rotation } from './lib/motion.js';

const $ = id => document.getElementById(id);
const coefficients = createModel(model);

const ui = { volume: 300, tension: 0.5, garment: 'bare', motion: 'run' };
let coef, left, right, surface, shown, cos, sin, wobble;
let t = 0, playing = true, camera = { yaw: 40 * Math.PI / 180, pitch: 0.08 };
const trace = [];

// ---- 表面: 19点 + 周縁の固定点から線形 RBF ------------------------------
const mesh = makeBreast(400);
const skinIndex = new Map(mesh.skin.map((id, k) => [id, k]));
const anchors = [];
for (let j = 0; j <= NS; j += 3) {
  for (let i = 0; i <= NS; i += 3) if (i === 0 || j === 0 || i === NS || j === NS) anchors.push(skinIndex.get(nodeId(i, j, NZ)));
}

const MIDLINE = 0.0003; // 左右はこの面で接し、重ならない [m]
/** 胸壁の表示面の奥行き [m] */
const torsoZ = (x, y) => -0.004 - 0.07 * (x / 0.175) ** 4 - 0.01 * ((y + 0.005) / 0.17) ** 2;

// 体積に応じた表示の形。大きいほど中央が詰まり、横と縦へ広がる
const SIZES = [100, 400, 600, 985];         // mL
const INNER = [0.018, 0.016, 0.004, -0.008];  // 内側の端の位置 [m]。負の分は中央で押し合って平らになる
const SPREAD = [0, 0.08, 0.14, 0.24];       // 横の拡大率の増分
const OUTWARD = [12, 10, 8, 5];             // 体の丸みに沿って左右を外へ向ける角度 [度]
// 突出の倍率。小さい胸は底面の割に薄いので、体積を保ったまま前後を縮めて縦横を広げる
const DEPTH = [0.55, 0.9, 1, 1];
// 裾の指数。1 より大きいと縁が段にならず、胸板へなだらかにつながる
const SKIRT = [1.7, 1.15, 1, 1];
// 底面を横長にする倍率 (横, 縦)。FEM の底面は縦横が同じなので、高さ÷幅が約 0.8 になるよう直す
const WIDE = 1.08, SHORT = 0.9;

/** 表の値を log(体積) で折れ線補間する。 */
function bySize(table) {
  let i = 0;
  while (i < SIZES.length - 2 && ui.volume > SIZES[i + 1]) i++;
  const a = Math.max(0, Math.min(1, Math.log(ui.volume / SIZES[i]) / Math.log(SIZES[i + 1] / SIZES[i])));
  return (1 - a) * table[i] + a * table[i + 1];
}

/** 胸ローカルの変位を外向きの角度だけ回す。 */
const turn = d => [cos * d[0] + sin * d[2], d[1], cos * d[2] - sin * d[0]];

/**
 * FEM の静止形状を表示用の左胸の位置へ置く。輪郭を丸くし、周縁は胸壁へなじませて、
 * 内側の縁を支点に外へ向けたあと、体積に応じて中央へ寄せて広げる。動きの計算には影響しない。
 */
function place(rest) {
  const form = makeBreast(ui.volume);
  const half = Math.max(...form.skin.map(id => form.nodes[3 * id])), edge = form.layer * NZ;
  const angle = bySize(OUTWARD) * Math.PI / 180;
  cos = Math.cos(angle);
  sin = Math.sin(angle);
  const top = Math.max(...rest.map(p => p[2]));
  const depth = bySize(DEPTH), widen = 1 / Math.sqrt(depth), skirt = bySize(SKIRT);
  const placed = rest.map((p, k) => {
    const [s, t] = form.st[form.skin[k]];
    const x = p[0] * Math.sqrt((1 - t * t / 2) / (1 - 0.4 * t * t));
    const y = p[1] * Math.sqrt((1 - s * s / 2) / (1 - 0.4 * s * s));
    const Z0 = p[2] - edge * Math.max(Math.abs(s), Math.abs(t)) ** 4;
    const Z = Z0 > 0 ? top * (Z0 / top) ** skirt : Z0;
    const q = turn([x * WIDE * widen, y * SHORT * widen, Z * depth]);
    return { p: [form.center[0] + q[0], q[1], q[2] - half * WIDE * widen * sin], high: p[2] > 0.3 * top };
  });
  // 内側の端はふくらみの部分で測る (胸壁ぎわの縁ではなく、ふくらみ同士が接するように)
  const edgeX = Math.min(...placed.filter(v => v.high).map(v => v.p[0]));
  const spread = bySize(SPREAD);
  return placed.map(({ p }) => {
    const X = Math.max(MIDLINE, bySize(INNER) + (p[0] - edgeX) * (1 + spread)), Y = p[1] * (1 + 0.3 * spread);
    // 縁が胸壁の表示面より奥に沈むと、側面が黒い欠けに見える
    return [X, Y, Math.max(p[2], torsoZ(X, Y) - 0.001)];
  });
}

function rebuild() {
  coef = coefficients(ui.volume, ui.garment, ui.tension);
  left ??= createBreast(coef);
  right ??= createBreast(coef);
  left.setCoefficients(coef);
  right.setCoefficients(coef);
  const rest = Array.from({ length: mesh.skin.length }, (_, k) => [coef.x0[3 * k], coef.x0[3 * k + 1], coef.x0[3 * k + 2]]);
  shown = place(rest);
  const points = mesh.points.map(p => [0, 1, 2].map(i => p.ids.reduce((s, id, a) => s + p.w[a] * rest[skinIndex.get(id)][i], 0)));
  const marks = mesh.points.map(p => [0, 1, 2].map(i => p.ids.reduce((s, id, a) => s + p.w[a] * shown[skinIndex.get(id)][i], 0)));
  surface = { marks, weights: rbfWeights([...points, ...anchors.map(k => rest[k])], rest) };
  wobble = [createLocal(points, ui.tension), createLocal(points, ui.tension)];
}

// ---- 入力 ---------------------------------------------------------------
// 手で動かすモード: 目標位置に臨界減衰で追従させ、加速度を有界にする
const hand = { pos: [0, 0, 0], vel: [0, 0, 0], acc: [0, 0, 0], target: [0, 0, 0] };

function handInput(dt) {
  const w = 22;
  for (let i = 0; i < 3; i++) {
    const a = Math.max(-3 * G, Math.min(3 * G, w * w * (hand.target[i] - hand.pos[i]) - 2 * w * hand.vel[i]));
    hand.acc[i] = a;
    hand.vel[i] += a * dt;
    hand.pos[i] += hand.vel[i] * dt;
  }
  return Float64Array.from([-hand.acc[0], -G - hand.acc[1], -hand.acc[2], 0, 0, 0, 0, 0, 0, 0, 0]);
}

const currentPose = () => (ui.motion === 'drag' ? [...hand.pos, 0, 0, 0, 0, 0] : pose(ui.motion, t));

function advance(seconds) {
  let steps = Math.round(seconds / SUBSTEP);
  while (steps-- > 0) {
    t += SUBSTEP;
    const input = ui.motion === 'drag' ? handInput(SUBSTEP) : inputsFrom(u => pose(ui.motion, u), t - SUBSTEP / 2);
    left.step(input, SUBSTEP);
    right.step(mirror(input), SUBSTEP);
    wobble[0].step(left.output($('history').checked), SUBSTEP);
    wobble[1].step(right.output($('history').checked), SUBSTEP);
  }
}

// ---- 描画 ---------------------------------------------------------------
function fit(canvas) {
  const ratio = window.devicePixelRatio || 1;
  const w = Math.round(canvas.clientWidth * ratio), h = Math.round(canvas.clientHeight * ratio);
  if (canvas.width !== w || canvas.height !== h) { canvas.width = w; canvas.height = h; }
  const ctx = canvas.getContext('2d');
  ctx.setTransform(ratio, 0, 0, ratio, 0, 0);
  return ctx;
}

const STOPS = [[68, 58, 130], [49, 110, 142], [38, 156, 137], [110, 196, 90], [240, 220, 60]];
function colormap(u) {
  const x = Math.max(0, Math.min(0.9999, u)) * (STOPS.length - 1), i = Math.floor(x), a = x - i;
  return STOPS[i].map((v, k) => v + a * (STOPS[i + 1][k] - v));
}

/** 変形後の表面節点 (胸郭座標) と変位の大きさ [mm]。後ろに胸壁側の周縁を足す。 */
function deformed(y, side) {
  const skin = shown.map((p, k) => {
    const w = surface.weights[k], d = [0, 0, 0];
    for (let j = 0; j < 19; j++) for (let i = 0; i < 3; i++) d[i] += w[j] * y[3 * j + i];
    const u = turn(d);
    const x = Math.max(MIDLINE, p[0] + u[0] / 1000), y1 = p[1] + u[1] / 1000;
    return {
      p: [side * x, y1, Math.max(p[2] + u[2] / 1000, torsoZ(x, y1) - 0.001)],
      mm: Math.hypot(...d)
    };
  });
  // 側面は胸壁側だけを塞ぐ。表面の縁が胸壁に接する所では面積が 0 になる
  return skin.concat(RIM.map(k => ({ p: [side * shown[k][0], shown[k][1], torsoZ(shown[k][0], shown[k][1]) - 0.001], mm: 0 })));
}

function torso() {
  const nx = 14, ny = 12, verts = [];
  for (let j = 0; j <= ny; j++) {
    for (let i = 0; i <= nx; i++) {
      const u = 2 * i / nx - 1, v = 2 * j / ny - 1;
      const x = 0.175 * u, y = 0.17 * v - 0.005;
      verts.push({ p: [x, y, torsoZ(x, y)], mm: null });
    }
  }
  const quads = [];
  for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) quads.push([j * (nx + 1) + i, j * (nx + 1) + i + 1, (j + 1) * (nx + 1) + i + 1, (j + 1) * (nx + 1) + i]);
  return { verts, quads };
}
const TORSO = torso();
const QUADS = [];
for (let j = 0; j < NS; j++) {
  for (let i = 0; i < NS; i++) {
    const n = NS + 1;
    QUADS.push([j * n + i, j * n + i + 1, (j + 1) * n + i + 1, (j + 1) * n + i]);
  }
}

// 周縁を一周する節点。胸壁 (z = 0) との間を側面で塞ぐ。
const n = NS + 1;
const RIM = [
  ...Array.from({ length: NS }, (_, i) => i),
  ...Array.from({ length: NS }, (_, j) => j * n + NS),
  ...Array.from({ length: NS }, (_, i) => NS * n + NS - i),
  ...Array.from({ length: NS }, (_, j) => (NS - j) * n)
];
RIM.forEach((k, m) => {
  const next = (m + 1) % RIM.length;
  QUADS.push([k, n * n + m, n * n + next, RIM[next]]);
});

// 着衣の色と、肩ひも・下帯の幅 [m]。neck があるひもは首もとへ寄せる。覆う範囲は lib/garment.js
const FABRIC = {
  bra: { color: [212, 204, 222], strap: 0.008, band: 0.014 },
  sports: { color: [64, 118, 142], strap: 0.022, band: 0.03 },
  bikini: { color: [188, 68, 96], strap: 0.0035, band: 0.005, neck: 0.018 }
};

/** 面座標 (s,t) の位置。points は表面節点の座標。 */
function onSurface(points, s, t) {
  const b = bilinear(s, t);
  return [0, 1, 2].map(k => b.ids.reduce((sum, id, m) => sum + b.w[m] * points[skinIndex.get(id)][k], 0));
}

/** 面座標の範囲 (margins がすべて正) で多角形を切り取る。頂点は { p, m }。 */
function clipToGarment(polygon) {
  let out = polygon;
  for (let e = 0; e < polygon[0].m.length && out.length; e++) {
    const next = [];
    out.forEach((u, i) => {
      const v = out[(i + 1) % out.length];
      if (u.m[e] > 0) next.push(u);
      if ((u.m[e] > 0) !== (v.m[e] > 0)) {
        const f = u.m[e] / (u.m[e] - v.m[e]), mix = (a, b) => a.map((x, j) => x + f * (b[j] - x));
        next.push({ p: mix(u.p, v.p), m: mix(u.m, v.m) });
      }
    });
    out = next;
  }
  return out;
}

// 胸の面の各頂点の面座標。側面の胸壁側の頂点は、対応する周縁と同じ
const UV = [...mesh.skin, ...RIM.map(k => mesh.skin[k])].map(id => mesh.st[id]);

function draw() {
  const canvas = $('view'), ctx = fit(canvas);
  const width = canvas.clientWidth, height = canvas.clientHeight;
  ctx.clearRect(0, 0, width, height);
  const dark = matchMedia('(prefers-color-scheme: dark)').matches;
  const scale = Math.min(width / 0.46, height / 0.40);
  const moving = $('body').checked ? currentPose() : [0, 0, 0, 0, 0, 0];
  const R = rotation(moving[3], moving[4], moving[5]);
  const cy = Math.cos(camera.yaw), sy = Math.sin(camera.yaw), cp = Math.cos(camera.pitch), sp = Math.sin(camera.pitch);
  const view = p => {
    const w = [0, 1, 2].map(i => R[3 * i] * p[0] + R[3 * i + 1] * p[1] + R[3 * i + 2] * p[2] + moving[i]);
    const x = cy * w[0] - sy * w[2], z = sy * w[0] + cy * w[2];
    return [x, cp * w[1] - sp * z, sp * w[1] + cp * z];
  };
  const screen = v => [width / 2 + v[0] * scale, height / 2 - v[1] * scale];
  const contour = $('contour').checked;
  const yl = left.output($('history').checked), yr = right.output($('history').checked);
  // 表示する19点の変位は、式の出力に局所の揺れを足したもの (グラフと数値は式の出力のまま)
  const amount = +$('local').value;
  const [dl, dr] = [yl, yr].map((y, i) => wobble[i].offset(amount).map((e, k) => e + y[k]));
  const shapes = [deformed(dl, 1), deformed(dr, -1)];
  const vmax = Math.max(10, ...shapes[0].map(v => v.mm), ...shapes[1].map(v => v.mm));
  draw.range = draw.range ? Math.max(vmax, draw.range * 0.995) : vmax;

  const fabric = FABRIC[ui.garment], edges = GARMENT_EDGES[ui.garment];
  const paint = (color, shade) => `rgb(${color.map(v => Math.round(v * shade)).join(',')})`;
  const faces = [];
  const add = (verts, quads, isTorso, side) => {
    const pts = verts.map(v => view(v.p));
    for (const q of quads) {
      const [a, b, c, d] = q.map(k => pts[k]);
      const e1 = [c[0] - a[0], c[1] - a[1], c[2] - a[2]], e2 = [d[0] - b[0], d[1] - b[1], d[2] - b[2]];
      const n = [e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2], e1[0] * e2[1] - e1[1] * e2[0]];
      const len = Math.hypot(...n) || 1;
      const sign = side < 0 ? -1 : 1; // 鏡映側は頂点の巻きが逆
      const light = Math.max(0, sign * (0.3 * n[0] + 0.7 * n[1] + 0.65 * n[2]) / len); // 上からの光で上下の形を見せる
      const shade = 0.4 + 0.65 * light;
      let color;
      if (isTorso) color = dark ? [72, 72, 78] : [196, 196, 190];
      else if (contour) color = colormap(q.reduce((s, k) => s + verts[k].mm, 0) / 4 / draw.range);
      else color = [205, 165, 148];
      // 着衣が覆う部分は、同じ面の上に切り抜いた多角形を重ねる (色分け中は塗らない)
      const cloth = fabric && !isTorso && !contour ? clipToGarment([a, b, c, d].map((p, m) => ({ p, m: edges(...UV[q[m]]) }))) : [];
      faces.push({
        // 正面側から見るとき、胸壁は必ず胸より奥なので先に描く (面の平均奥行きでは縁が欠ける)
        depth: (a[2] + b[2] + c[2] + d[2]) / 4 - (isTorso ? (cy > -0.05 ? 10 : 0.005) : 0),
        pts: [a, b, c, d].map(screen),
        color: paint(color, shade),
        over: cloth.length > 2 && { pts: cloth.map(v => screen(v.p)), color: paint(fabric.color, shade) }
      });
    }
  };
  add(TORSO.verts, TORSO.quads, true, 1);
  add(shapes[0], QUADS, false, 1);
  add(shapes[1], QUADS, false, -1);
  if ($('nipple').checked) {
    const unit = a => { const l = Math.hypot(...a) || 1; return a.map(v => v / l); };
    const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
    for (const [shape, side] of [[shapes[0], 1], [shapes[1], -1]]) {
      // 変形後の先端 (N3 と同じ点) の位置と面の向きから、小さな円錐を立てる
      const skin = shape.map(v => v.p), at = (s, t) => onSurface(skin, s, t);
      const du = at(0.12, APEX_T).map((v, k) => v - at(-0.12, APEX_T)[k]), dv = at(0, APEX_T + 0.12).map((v, k) => v - at(0, APEX_T - 0.12)[k]);
      const normal = unit(cross(du, dv)).map(v => side * v), e1 = unit(du), e2 = cross(normal, e1);
      const base = at(0, APEX_T).map((v, k) => v + 0.0005 * normal[k]);
      if (view(base.map((v, k) => v + normal[k]))[2] - view(base)[2] < -0.4) continue; // 裏側は描かない
      const tip = view(base.map((v, k) => v + 0.008 * normal[k]));
      const ring = Array.from({ length: 10 }, (_, m) => {
        const a = 2 * Math.PI * m / 10;
        return view(base.map((v, k) => v + 0.0065 * (Math.cos(a) * e1[k] + Math.sin(a) * e2[k])));
      });
      ring.forEach((p, m) => {
        const q = ring[(m + 1) % ring.length];
        const n = unit(cross(q.map((v, k) => v - p[k]), tip.map((v, k) => v - p[k])));
        const shade = 0.55 + 0.6 * Math.max(0, 0.3 * n[0] + 0.7 * n[1] + 0.65 * n[2]);
        faces.push({
          depth: (p[2] + q[2] + tip[2]) / 3 + 0.015, // 下の面に埋もれないよう手前に寄せる
          pts: [p, q, tip].map(screen),
          color: paint(fabric ? [250, 200, 60] : [158, 92, 84], shade)
        });
      });
    }
  }
  if (fabric && cy > -0.05) { // 肩ひも・下帯・左右をつなぐ部分。背面からは描かない
    // path に沿った帯を面に分けて足す
    const ribbon = (path, width, depthOf, color) => {
      for (let i = 0; i + 1 < path.length; i++) {
        const a = path[i], b = path[i + 1], len = Math.hypot(b[0] - a[0], b[1] - a[1]) || 1;
        const w = [-(b[1] - a[1]) / len * width / 2, (b[0] - a[0]) / len * width / 2];
        const pts = [[a, 1], [b, 1], [b, -1], [a, -1]].map(([p, k]) => view([p[0] + k * w[0], p[1] + k * w[1], p[2]]));
        faces.push({ depth: depthOf(pts.reduce((s, p) => s + p[2], 0) / 4), pts: pts.map(screen), color });
      }
    };
    const lift = p => [p[0], p[1], p[2] + 0.002];
    const onTorso = (x, y) => [x, y, torsoZ(x, y) + 0.002];
    const bandY = Math.min(...shown.map(p => p[1])) + 0.003 - fabric.band / 2;
    ribbon(Array.from({ length: 15 }, (_, i) => onTorso(0.35 * i / 14 - 0.175, bandY)), fabric.band, d => d - 9.9, paint(fabric.color, 0.75));
    const top = edges(0, 0)[0], inner = [];
    for (const [shape, side] of [[shapes[0], 1], [shapes[1], -1]]) {
      const skin = shape.map(v => v.p);
      const path = [0, 1, 2, 3].map(k => lift(onSurface(skin, 0, top + (1 - top) * k / 3)));
      const [x0, y0, z0] = path[3], x1 = side * (fabric.neck ?? onSurface(shown, 0, 1)[0]);
      for (let k = 1; k <= 4; k++) {
        const u = k / 4, x = x0 + u * (x1 - x0), y = y0 + u * (0.163 - y0);
        path.push([x, y, Math.max((1 - u) * z0, torsoZ(x, y) + 0.002)]);
      }
      ribbon(path, fabric.strap, d => d + 0.012, paint(fabric.color, 0.85));
      inner.push(lift(onSurface(skin, -1, -0.2)));
    }
    const mid = [0, (inner[0][1] + inner[1][1]) / 2];
    ribbon([inner[0], onTorso(...mid), inner[1]], fabric.band * 0.8, d => d + 0.002, paint(fabric.color, 0.75));
  }
  faces.sort((a, b) => a.depth - b.depth);
  for (const f of faces) {
    for (const part of [f, f.over]) {
      if (!part) continue;
      ctx.beginPath();
      part.pts.forEach((p, i) => (i ? ctx.lineTo(...p) : ctx.moveTo(...p)));
      ctx.closePath();
      ctx.fillStyle = part.color;
      ctx.fill();
      ctx.strokeStyle = part.color;
      ctx.stroke();
    }
  }
  if ($('dots').checked) {
    ctx.fillStyle = dark ? '#fff' : '#000';
    for (const [y, side] of [[dl, 1], [dr, -1]]) {
      surface.marks.forEach((p, j) => {
        const u = turn([y[3 * j], y[3 * j + 1], y[3 * j + 2]]);
        const [x, v] = screen(view([side * (p[0] + u[0] / 1000), p[1] + u[1] / 1000, p[2] + u[2] / 1000 + 0.001]));
        ctx.fillRect(x - 1.5, v - 1.5, 3, 3);
      });
    }
  }
  if (contour) {
    for (let i = 0; i < 100; i++) {
      ctx.fillStyle = `rgb(${colormap(i / 99).map(Math.round).join(',')})`;
      ctx.fillRect(12 + i, height - 22, 1.5, 8);
    }
    ctx.fillStyle = dark ? '#ccc' : '#444';
    ctx.font = '11px system-ui';
    ctx.fillText(`変位 0 – ${draw.range.toFixed(0)} mm`, 12, height - 28);
  }
  if (playing) trace.push([t, yl[3 * N3 + 1], yr[3 * N3 + 1]]);
}

function chart() {
  const canvas = $('chart'), ctx = fit(canvas);
  const width = canvas.clientWidth, height = canvas.clientHeight, span = 4;
  ctx.clearRect(0, 0, width, height);
  while (trace.length && trace[0][0] < t - span) trace.shift();
  const peak = Math.max(10, ...trace.map(r => Math.max(Math.abs(r[1]), Math.abs(r[2]))));
  const Y = v => height / 2 - v / peak * (height / 2 - 14);
  const dark = matchMedia('(prefers-color-scheme: dark)').matches;
  ctx.strokeStyle = dark ? '#3a3a3e' : '#d8d8d2';
  ctx.beginPath(); ctx.moveTo(0, height / 2); ctx.lineTo(width, height / 2); ctx.stroke();
  for (const [k, color] of [[1, dark ? '#6ea8ff' : '#2a6fdb'], [2, '#d9822b']]) {
    ctx.strokeStyle = color;
    ctx.beginPath();
    trace.forEach((r, i) => {
      const x = width - (t - r[0]) / span * width;
      if (i) ctx.lineTo(x, Y(r[k])); else ctx.moveTo(x, Y(r[k]));
    });
    ctx.stroke();
  }
  ctx.fillStyle = dark ? '#a0a09a' : '#66665f';
  ctx.font = '11px system-ui';
  ctx.fillText(`先端の上下変位 ±${peak.toFixed(0)} mm (青: 左 / 橙: 右)`, 8, 12);
  if (trace.length) {
    const ys = trace.map(r => r[1]);
    $('stats').textContent = `左先端の上下幅 (直近4秒): ${(Math.max(...ys) - Math.min(...ys)).toFixed(1)} mm`;
  }
}

// ---- 操作 ---------------------------------------------------------------
function sync() {
  ui.volume = +$('volume').value;
  ui.tension = +$('tension').value;
  ui.garment = $('garment').value;
  $('volumeOut').textContent = `${ui.volume.toFixed(0)} mL`;
  $('tensionOut').textContent = `${Math.round(100 * ui.tension)}% ${ui.tension < 0.35 ? 'まるみ' : ui.tension > 0.65 ? '張り' : '標準'}`;
  $('localOut').textContent = `×${(+$('local').value).toFixed(1)}`;
  $('speedOut').textContent = `×${(+$('speed').value).toFixed(2)}`;
}
$('volume').addEventListener('input', () => { sync(); rebuild(); trace.length = 0; });
$('tension').addEventListener('input', () => { sync(); rebuild(); trace.length = 0; });
$('garment').addEventListener('change', () => { sync(); rebuild(); trace.length = 0; });
$('speed').addEventListener('input', sync);
$('local').addEventListener('input', sync);
$('motion').addEventListener('change', () => {
  ui.motion = $('motion').value;
  t = 0;
  trace.length = 0;
  for (const w of wobble) w.reset();
  for (const k of ['pos', 'vel', 'acc', 'target']) hand[k] = [0, 0, 0];
});
$('play').addEventListener('click', () => {
  playing = !playing;
  $('play').textContent = playing ? '一時停止' : '再生';
});
for (const button of document.querySelectorAll('[data-yaw]')) {
  button.addEventListener('click', () => { camera = { yaw: button.dataset.yaw * Math.PI / 180, pitch: 0.08 }; });
}
let dragging = null;
$('view').addEventListener('pointerdown', e => {
  dragging = { x: e.clientX, y: e.clientY, target: [...hand.target] };
  $('view').setPointerCapture(e.pointerId);
});
$('view').addEventListener('pointermove', e => {
  if (!dragging) return;
  const dx = e.clientX - dragging.x, dy = e.clientY - dragging.y;
  if (ui.motion === 'drag') {
    const k = 0.4 / $('view').clientWidth, clamp = v => Math.max(-0.12, Math.min(0.12, v));
    hand.target = [clamp(dragging.target[0] + dx * k * Math.cos(camera.yaw)), clamp(dragging.target[1] - dy * k), clamp(dragging.target[2] - dx * k * Math.sin(camera.yaw))];
  } else {
    camera.yaw += dx * 0.01;
    camera.pitch = Math.max(-1, Math.min(1, camera.pitch + dy * 0.01));
    dragging.x = e.clientX;
    dragging.y = e.clientY;
  }
});
$('view').addEventListener('pointerup', () => { dragging = null; });
$('view').addEventListener('pointercancel', () => { dragging = null; });

let previous = null;
function frame(now) {
  const elapsed = previous === null ? 0 : Math.min(0.05, (now - previous) / 1000);
  previous = now;
  if (playing) advance(elapsed * +$('speed').value);
  draw();
  chart();
  requestAnimationFrame(frame);
}

sync();
rebuild();
window.chest = { advance, get t() { return t; }, left: () => left.output(), ui };
requestAnimationFrame(frame);
