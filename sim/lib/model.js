// sim/data/model.js の係数を復元する。
const FIELDS = [['K', 25], ['C', 25], ['B', 15], ['E', 15], ['N', 30], ['P', 5], ['n', 60], ['b', 12], ['d', 12], ['r0', 3], ['theta', 57 * 31], ['clip', 19], ['x0', 3 * 169]];
const W_LENGTH = 57 * 196;

/** 係数表のキー。標準の張りは接尾辞なし。 */
export const conditionKey = (volume, garment, tension = 0.5) => `${volume}_${garment}${tension === 0.5 ? '' : `_${tension}`}`;

const bytes = base64 => Uint8Array.from(atob(base64), c => c.charCodeAt(0));
const base64 = array => {
  const u8 = new Uint8Array(array.buffer);
  let s = '';
  for (let i = 0; i < u8.length; i += 0x8000) s += String.fromCharCode(...u8.subarray(i, i + 0x8000));
  return btoa(s);
};

export function encode(coef) {
  const f = new Float32Array(FIELDS.reduce((s, [, n]) => s + n, 0));
  let o = 0;
  for (const [key, n] of FIELDS) {
    if (coef[key].length !== n) throw new Error(`${key}: ${coef[key].length} != ${n}`);
    f.set(coef[key], o);
    o += n;
  }
  const scale = coef.W.reduce((m, v) => Math.max(m, Math.abs(v)), 1e-12) / 32767;
  const w = Int16Array.from(coef.W, v => Math.round(v / scale));
  return { f: base64(f), w: base64(w), ws: scale };
}

export function decode(entry) {
  const f = new Float32Array(bytes(entry.f).buffer), w = new Int16Array(bytes(entry.w).buffer);
  const out = {};
  let o = 0;
  for (const [key, n] of FIELDS) {
    out[key] = Float64Array.from(f.subarray(o, o + n));
    o += n;
  }
  out.W = new Float64Array(W_LENGTH);
  for (let i = 0; i < W_LENGTH; i++) out.W[i] = w[i] * entry.ws;
  return out;
}
