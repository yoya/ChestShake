// 全108条件 (9体積 × 4着衣 × 3段階の張り) の FEM を動かし、out/fem.bin に保存する (12並列で2時間以上)。
// 1本ごとに out/cache/ へ保存するので、中断しても同じコマンドで続きから計算する。
//     node tools/generate.mjs
import { createHash } from 'node:crypto';
import { existsSync, mkdirSync, readFileSync, renameSync, writeFileSync } from 'node:fs';
import { deserialize, serialize } from 'node:v8';
import { GARMENTS, TENSIONS, VOLUMES } from '../sim/lib/geometry.js';
import { conditionKey } from '../sim/lib/model.js';
import { createPool, rng } from './pool.mjs';

export const FIT = { walk: 2.6, run: 2.7, bend: 3.0, twist: 2.8, squat: 3.2, impact: 2.8, sway: 3.0, shake: 3.2, tumble: 3.5 };
export const EVAL = { dance: 3.0, random: 3.2 };

const params = JSON.parse(readFileSync(new URL('../sim/data/fem-params.json', import.meta.url), 'utf8'));
const [lo, hi] = Object.keys(params.volumes).map(Number).sort((a, b) => a - b);

/** 体積の間は剛性・粘性を log(体積) で補間し、外側は端の値を使う。 */
function material(volume) {
  const t = Math.max(0, Math.min(1, Math.log(volume / lo) / Math.log(hi / lo)));
  const mix = key => params.volumes[lo][key] ** (1 - t) * params.volumes[hi][key] ** t;
  return { stiff: mix('stiff'), visc: mix('visc') };
}

// 張りは胸を上から吊る繊維の強さと初期張力だけを変える。組織・皮膚・周縁の硬さと粘性は共通
const FIBER = { 0: { fiberMul: 0.3, pre: 0.8 }, 0.5: { fiberMul: 1, pre: 1 }, 1: { fiberMul: 3, pre: 1.3 } };

const jobs = [];
for (const tension of TENSIONS) {
  for (const volume of VOLUMES) {
    const { stiff, visc } = material(volume);
    for (const garment of GARMENTS) {
      for (const [motion, duration] of Object.entries({ ...FIT, ...EVAL })) {
        jobs.push({ volume, garment, tension, motion, duration, rim: params.rim, spec: params.garments[garment], stiff, visc, ...FIBER[tension] });
      }
    }
  }
}
// キャッシュ名に条件と計算コードの内容を含め、どれかが変われば計算し直す
const sources = ['../sim/lib/garment.js', '../sim/lib/geometry.js', '../sim/lib/motion.js', '../sim/data/gait.js', './fem.mjs', './measure.mjs']
  .map(f => readFileSync(new URL(f, import.meta.url), 'utf8')).join('');
const cache = new URL('../out/cache/', import.meta.url);
mkdirSync(cache, { recursive: true });
const files = jobs.map(job => new URL(`${createHash('sha1').update(JSON.stringify(job) + sources).digest('hex')}.bin`, cache));
const results = files.map(f => (existsSync(f) ? deserialize(readFileSync(f)) : null));

// 進み具合から残り時間を見積もれるよう、重い条件が偏らない順にする
const random = rng(1);
const todo = [...jobs.keys()].filter(i => !results[i]).map(i => [random(), i]).sort((a, b) => a[0] - b[0]).map(e => e[1]);
console.log(`${jobs.length} 本中 ${jobs.length - todo.length} 本は計算済み`);
const started = Date.now();
let done = 0;
const pool = createPool(new URL('./measure.mjs', import.meta.url), 'record');
await pool.map(todo.map(i => jobs[i]), (r, k) => {
  const i = todo[k];
  results[i] = r;
  if (!r.error) {
    const partial = new URL(`${files[i].href}.part`);
    writeFileSync(partial, serialize(r));
    renameSync(partial, files[i]);
  }
  if (++done % 20 === 0 || done === todo.length) {
    const minutes = (Date.now() - started) / 60000;
    console.log(`${done}/${todo.length} 経過 ${minutes.toFixed(0)} 分, 残り約 ${(minutes * (todo.length - done) / done).toFixed(0)} 分`);
  }
});
await pool.close();

const data = {};
jobs.forEach((job, i) => {
  const r = results[i], key = conditionKey(job.volume, job.garment, job.tension);
  if (r.error) throw new Error(`${key} ${job.motion}: ${r.error}`);
  data[key] ??= { volume: job.volume, garment: job.garment, tension: job.tension, x0: r.x0, motions: {} };
  data[key].motions[job.motion] = { y: r.y, snaps: r.snaps, minJ: r.minJ, duration: job.duration };
});
writeFileSync(new URL('../out/fem.bin', import.meta.url), serialize({ fit: Object.keys(FIT), eval: Object.keys(EVAL), data }));
const minJ = Math.min(...results.map(r => r.minJ));
console.log(`${Object.keys(data).length} 条件, ${jobs.length} 本, min J = ${minJ.toFixed(2)}`);
