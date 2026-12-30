// 全36条件 (9体積 × 4着衣) の FEM を動かし、out/fem.bin に保存する (10〜20分)。
//     node tools/generate.mjs
import { mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { serialize } from 'node:v8';
import { GARMENTS, VOLUMES } from '../sim/lib/geometry.js';
import { createPool } from './pool.mjs';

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

const jobs = [];
for (const volume of VOLUMES) {
  for (const garment of GARMENTS) {
    for (const [motion, duration] of Object.entries({ ...FIT, ...EVAL })) {
      jobs.push({ volume, garment, motion, duration, rim: params.rim, spec: params.garments[garment], ...material(volume) });
    }
  }
}
const pool = createPool(new URL('./measure.mjs', import.meta.url), 'record');
const results = await pool.map(jobs);
await pool.close();

const data = {};
jobs.forEach((job, i) => {
  const r = results[i], key = `${job.volume}_${job.garment}`;
  if (r.error) throw new Error(`${key} ${job.motion}: ${r.error}`);
  data[key] ??= { volume: job.volume, garment: job.garment, x0: r.x0, motions: {} };
  data[key].motions[job.motion] = { y: r.y, snaps: r.snaps, minJ: r.minJ, duration: job.duration };
});
mkdirSync(new URL('../out/', import.meta.url), { recursive: true });
writeFileSync(new URL('../out/fem.bin', import.meta.url), serialize({ fit: Object.keys(FIT), eval: Object.keys(EVAL), data }));
const minJ = Math.min(...results.map(r => r.minJ));
console.log(`${Object.keys(data).length} 条件, ${jobs.length} 本, min J = ${minJ.toFixed(2)}`);
