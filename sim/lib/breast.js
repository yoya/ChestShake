// 片側ぶんの実行時状態。式(1)〜(3) を進めて 19点の変位を返す。
import { baseFeatures, baseOutput, correct, createHistory, createOscillator, interpolate, N0, NH, NY } from './formula.js';
import { decode } from './model.js';
import { VOLUMES } from './geometry.js';

export function createModel(model) {
  const cache = new Map();
  const load = key => {
    if (!cache.has(key)) cache.set(key, decode(model.conditions[key]));
    return cache.get(key);
  };
  /** 体積と着衣の係数。表の体積の間は補間する。 */
  return function coefficients(volume, garment) {
    let i = 0;
    while (i < VOLUMES.length - 2 && volume > VOLUMES[i + 1]) i++;
    const t = Math.log(volume / VOLUMES[i]) / Math.log(VOLUMES[i + 1] / VOLUMES[i]);
    return interpolate(load(`${VOLUMES[i]}_${garment}`), load(`${VOLUMES[i + 1]}_${garment}`), t);
  };
}

export function createBreast(coef) {
  let c = coef;
  let osc = createOscillator(c);
  const history = createHistory();
  const phi = new Float64Array(N0), h = new Float64Array(4 * NH), y = new Float64Array(NY);
  let input = new Float64Array(11);

  return {
    step(next, dt) {
      input = next;
      osc.step(next, dt);
      history.push(next, osc, dt);
    },
    /** 19点の胸郭固定座標での変位 [mm] */
    output(withHistory = true) {
      baseOutput(c, baseFeatures(input, osc, history, phi), y);
      return withHistory ? correct(c, history.features(h), y) : y;
    },
    setCoefficients(next) {
      const old = osc;
      c = next;
      osc = createOscillator(c);
      osc.q.set(old.q);
      osc.v.set(old.v);
    }
  };
}
