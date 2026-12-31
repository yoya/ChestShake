// 成人の左胸を想定した六面体メッシュ。胸壁は z = 0 の平面、(0,0) が底面の中心。
export const VOLUMES = [100, 200, 300, 400, 534.21, 635.07, 743.54, 859.93, 984.55]; // mL
export const GARMENTS = ['bare', 'bra', 'sports', 'bikini'];
/** 張り。0: やわらかく丸い、0.5: 標準、1: 張りがあり先が上向き */
export const TENSIONS = [0, 0.5, 1];
export const NS = 12; // 面内の分割数
export const NZ = 3;  // 厚み方向の分割数

const ROUND = 0.8;
// 底面の半幅 a, b, 周縁の厚み h0 [m] (V1 を基準に体積へ相似拡大)
const BASE = { a: 0.062, b: 0.062, h0: 0.012 };
// 張りで変える形: 突出 H [m]、頂点を下げる量 drop、ドームの指数 power (大きいほど尖る)。TENSIONS の順
const SHAPES = { H: [0.052, 0.055, 0.060], drop: [0.22, 0.15, -0.03], power: [0.45, 0.6, 0.85] };

function shapeOf(tension) {
  const u = Math.max(0, Math.min(1, tension)) * 2, i = Math.min(1, Math.floor(u)), a = u - i;
  return Object.fromEntries(Object.entries(SHAPES).map(([key, v]) => [key, (1 - a) * v[i] + a * v[i + 1]]));
}

function shape(s, t, { H, drop, power }) {
  const x = s * Math.sqrt(1 - ROUND * t * t / 2);
  const y = t * Math.sqrt(1 - ROUND * s * s / 2);
  const tw = t + drop * (1 - t * t);
  const dome = Math.pow(Math.max(0, (1 - s * s) * (1 - tw * tw)), power);
  return [x * BASE.a, y * BASE.b, BASE.h0 + H * dome];
}

function unitVolume(form) {
  const n = 80;
  let v = 0;
  for (let j = 0; j < n; j++) {
    for (let i = 0; i < n; i++) {
      const c = [[i, j], [i + 1, j], [i + 1, j + 1], [i, j + 1]].map(([a, b]) => shape(2 * a / n - 1, 2 * b / n - 1, form));
      const area = 0.5 * Math.abs((c[2][0] - c[0][0]) * (c[3][1] - c[1][1]) - (c[3][0] - c[1][0]) * (c[2][1] - c[0][1]));
      v += area * (c[0][2] + c[1][2] + c[2][2] + c[3][2]) / 4;
    }
  }
  return v;
}


/** 論文 図1a の19点。先端 N3 からの相対位置 [図上の mm] を面座標 (s,t) にする。 */
const POINT_MM = {
  T1: [-48, 76], T2: [-24, 76],
  U1: [-57, 63], U2: [-30, 64], U3: [5, 62], U4: [38, 55], U5: [66, 53],
  M1: [-66, 18], M2: [-42, 27], M3: [3, 30], M4: [53, 25], M5: [76, 15],
  N1: [-67, -7], N2: [-43, -1], N3: [0, 0], N4: [53, -3], N5: [74, -8],
  B2: [-34, -48], B3: [-1, -37]
};
export const POINT_NAMES = Object.keys(POINT_MM);
export const N3 = POINT_NAMES.indexOf('N3');
const APEX_T = -0.15;

export const nodeId = (i, j, l) => (l * (NS + 1) + j) * (NS + 1) + i;

export function bilinear(s, t) {
  const u = (s + 1) / 2 * NS, v = (t + 1) / 2 * NS;
  const i = Math.max(0, Math.min(NS - 1, Math.floor(u))), j = Math.max(0, Math.min(NS - 1, Math.floor(v)));
  const a = u - i, b = v - j;
  return {
    ids: [nodeId(i, j, NZ), nodeId(i + 1, j, NZ), nodeId(i + 1, j + 1, NZ), nodeId(i, j + 1, NZ)],
    w: [(1 - a) * (1 - b), a * (1 - b), a * b, (1 - a) * b]
  };
}

export function makeBreast(volumeMl, tension = 0.5) {
  const form = shapeOf(tension);
  const k = Math.cbrt(volumeMl * 1e-6 / unitVolume(form));
  const n = (NS + 1) * (NS + 1) * (NZ + 1);
  const nodes = new Float64Array(3 * n);
  const fixed = new Uint8Array(n);
  const st = [], rim = [];
  for (let l = 0; l <= NZ; l++) {
    for (let j = 0; j <= NS; j++) {
      for (let i = 0; i <= NS; i++) {
        const s = 2 * i / NS - 1, t = 2 * j / NS - 1, p = shape(s, t, form), id = nodeId(i, j, l);
        nodes.set([p[0] * k, p[1] * k, p[2] * k * l / NZ], 3 * id);
        fixed[id] = l === 0 ? 1 : 0; // 胸壁側の面は固定。周縁はばね支持 (fem.mjs)
        if (l > 0 && (i === 0 || j === 0 || i === NS || j === NS)) rim.push(id);
        if (l === NZ) st[id] = [s, t];
      }
    }
  }
  const hexes = [], tris = [];
  for (let l = 0; l < NZ; l++) {
    for (let j = 0; j < NS; j++) {
      for (let i = 0; i < NS; i++) {
        hexes.push(nodeId(i, j, l), nodeId(i + 1, j, l), nodeId(i + 1, j + 1, l), nodeId(i, j + 1, l),
          nodeId(i, j, l + 1), nodeId(i + 1, j, l + 1), nodeId(i + 1, j + 1, l + 1), nodeId(i, j + 1, l + 1));
      }
    }
  }
  for (let j = 0; j < NS; j++) {
    for (let i = 0; i < NS; i++) {
      const a = nodeId(i, j, NZ), b = nodeId(i + 1, j, NZ), c = nodeId(i + 1, j + 1, NZ), d = nodeId(i, j + 1, NZ);
      tris.push(a, b, c, a, c, d);
    }
  }
  const points = POINT_NAMES.map(name => {
    const [dx, dy] = POINT_MM[name];
    return bilinear(dx / 90, APEX_T + dy / 100);
  });
  const skin = [];
  for (let j = 0; j <= NS; j++) for (let i = 0; i <= NS; i++) skin.push(nodeId(i, j, NZ));
  // 胸郭座標の原点 (胸の正中) から底面中心まで [m]。内側の間隔が体に近くなるよう大きさに合わせる
  const center = [0.035 + 0.55 * BASE.a * k, 0, 0];
  return { volume: volumeMl, center, skin, scale: k, layer: BASE.h0 * k / NZ, nodes, fixed, st, rim, hexes: Int32Array.from(hexes), tris: Int32Array.from(tris), points };
}
