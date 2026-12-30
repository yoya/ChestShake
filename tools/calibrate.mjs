// 非公開の FEM パラメータを、論文の固有振動数 (§2.2)・走行時の上下幅 (表4)・
// 着衣の効き方 (表5) に合わせて探す (交差エントロピー法)。
//     node tools/calibrate.mjs            # sim/data/fem-params.json を書く (30〜60分)
import { writeFileSync } from 'node:fs';
import { createPool, rng } from './pool.mjs';

const VOLUMES = [400, 743.54];
// 目標: 固有振動数 [Hz], 走行の上下幅 [mm], その重み (論文で要素反転・皮膚交差がある値は軽くする)
const TARGET = {
  bare: { f: [4.4, 2.8], run: [57.4, 84.8], w: [1, 0.5] },
  bra: { f: [4.7, 3.1], run: [37.1, 73.7], w: [1, 1], walk: 0.42 },
  bikini: { f: [4.6, 3.0], run: [49.4, 73.8], w: [1, 0.5], walk: 0.61 },
  sports: { f: [5.2, 3.4], run: [30.2, 54.8], w: [0.5, 0.5], walk: 0.25 }
};
const sq = x => x * x;

function loss(garment, k, m, bareWalk) {
  if (m.error) return 1e6;
  const t = TARGET[garment];
  let v = sq((m.f - t.f[k]) / 0.35) + t.w[k] * sq((m.run - t.run[k]) / (0.1 * t.run[k]));
  v += sq(Math.max(0, 0.35 - m.minJ) / 0.05);
  if (t.walk) v += 0.2 * sq((m.walk / bareWalk[k] - t.walk) / 0.15);
  return v;
}

const pool = createPool(new URL('./measure.mjs', import.meta.url), 'measure');
const random = rng(20261230);
const gauss = () => Math.sqrt(-2 * Math.log(1 - random())) * Math.cos(2 * Math.PI * random());

async function search(label, mean, sd, decode, jobsOf, score, generations, size = 18, elite = 4) {
  let best = { value: Infinity };
  for (let g = 0; g < generations; g++) {
    const cands = Array.from({ length: size }, (_, i) => mean.map((m, d) => (g === 0 && i === 0 ? m : m + sd[d] * gauss())));
    const jobs = cands.map(c => jobsOf(decode(c)));
    const results = await pool.map(jobs.flat());
    let o = 0;
    const scored = cands.map((c, i) => {
      const r = results.slice(o, o += jobs[i].length);
      return { c, r, value: score(decode(c), r) };
    }).sort((a, b) => a.value - b.value);
    if (scored[0].value < best.value) best = scored[0];
    const top = scored.slice(0, elite);
    mean = mean.map((_, d) => top.reduce((s, x) => s + x.c[d], 0) / elite);
    sd = sd.map((s, d) => Math.max(0.3 * s, Math.sqrt(top.reduce((a, x) => a + sq(x.c[d] - mean[d]), 0) / elite)));
    console.log(`${label} ${g + 1}/${generations} best=${best.value.toFixed(2)} ` +
      best.r.map(m => `f=${m.f?.toFixed(2)} run=${m.run?.toFixed(1)} walk=${m.walk?.toFixed(1)} J=${m.minJ?.toFixed(2)}`).join(' | '));
  }
  return { params: decode(best.c), results: best.r };
}

const bare = await search('bare',
  [Math.log(30), Math.log(1.4), Math.log(3), Math.log(1), Math.log(5)],
  [0.5, 0.25, 0.4, 0.25, 0.4],
  c => ({ rim: Math.exp(c[0]), stiff: [Math.exp(c[1]), Math.exp(c[3])], visc: [Math.min(8, Math.exp(c[2])), Math.min(8, Math.exp(c[4]))] }),
  p => VOLUMES.map((volume, k) => ({ volume, garment: 'bare', rim: p.rim, stiff: p.stiff[k], visc: p.visc[k] })),
  (p, r) => r.reduce((s, m, k) => s + loss('bare', k, m), 0),
  6);

const out = {
  note: '論文の非公開パラメータではなく、本実装で探索した値',
  rim: bare.params.rim,
  volumes: Object.fromEntries(VOLUMES.map((v, k) => [v, { stiff: bare.params.stiff[k], visc: bare.params.visc[k] }])),
  garments: {}
};
const bareWalk = bare.results.map(m => m.walk);
const measured = { bare: bare.results };

for (const garment of ['bra', 'bikini', 'sports']) {
  const found = await search(garment,
    [Math.log(5e3), Math.log(5e3), Math.log(100), 0.5],
    [1, 1, 1, 0.5],
    c => ({ kn: Math.exp(c[0]), ks: Math.exp(c[1]), cd: Math.min(2000, Math.exp(c[2])), slack: 0.001 * Math.max(0, Math.min(3, c[3])) }),
    spec => VOLUMES.map((volume, k) => ({ volume, garment, spec, rim: out.rim, ...out.volumes[volume] })),
    (spec, r) => r.reduce((s, m, k) => s + loss(garment, k, m, bareWalk), 0),
    5);
  out.garments[garment] = found.params;
  measured[garment] = found.results;
}
out.measured = measured;
await pool.close();
writeFileSync(new URL('../sim/data/fem-params.json', import.meta.url), JSON.stringify(out, null, 2) + '\n');
