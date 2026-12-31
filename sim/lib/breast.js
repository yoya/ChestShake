// 片側ぶんの実行時状態。式(1)〜(3) を進めて 19点の変位を返す。
import { baseFeatures, baseOutput, correct, createHistory, createOscillator, interpolate, N0, NH, NY } from './formula.js';
import { conditionKey, decode } from './model.js';
import { TENSIONS, VOLUMES } from './geometry.js';

export function createModel(model) {
  const cache = new Map();
  const load = key => {
    if (!cache.has(key)) cache.set(key, decode(model.conditions[key]));
    return cache.get(key);
  };
  /** 体積・着衣・張りの係数。表の体積と張りの間は補間する。 */
  return function coefficients(volume, garment, tension = 0.5) {
    let i = 0;
    while (i < VOLUMES.length - 2 && volume > VOLUMES[i + 1]) i++;
    const t = Math.log(volume / VOLUMES[i]) / Math.log(VOLUMES[i + 1] / VOLUMES[i]);
    const at = level => interpolate(load(conditionKey(VOLUMES[i], garment, level)), load(conditionKey(VOLUMES[i + 1], garment, level)), t);
    if (tension === 0.5) return at(0.5);
    const k = tension < 0.5 ? 0 : 1;
    return interpolate(at(TENSIONS[k]), at(TENSIONS[k + 1]), (tension - TENSIONS[k]) / (TENSIONS[k + 1] - TENSIONS[k]));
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
