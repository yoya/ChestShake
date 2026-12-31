// worker_threads で関数を並列に呼ぶ。module は export を持つモジュールの URL。
import { Worker, isMainThread, parentPort, workerData } from 'node:worker_threads';
import { availableParallelism } from 'node:os';

if (!isMainThread) {
  const fn = (await import(workerData.module))[workerData.name];
  parentPort.on('message', async job => {
    try {
      parentPort.postMessage({ value: await fn(job) });
    } catch (e) {
      parentPort.postMessage({ value: { error: e.message } });
    }
  });
}

export function createPool(module, name, size = availableParallelism() - 2) {
  const workers = Array.from({ length: size }, () => new Worker(new URL(import.meta.url), { workerData: { module: module.href ?? module, name } }));
  return {
    map(jobs, onResult) {
      return new Promise((resolve, reject) => {
        const out = new Array(jobs.length);
        let next = 0, done = 0;
        const feed = w => {
          if (next >= jobs.length) return;
          const i = next++;
          w.removeAllListeners('message');
          w.once('message', m => {
            out[i] = m.value;
            onResult?.(m.value, i);
            if (++done === jobs.length) resolve(out);
            else feed(w);
          });
          w.removeAllListeners('error');
          w.once('error', reject);
          w.postMessage(jobs[i]);
        };
        if (!jobs.length) resolve(out);
        workers.forEach(feed);
      });
    },
    close: () => Promise.all(workers.map(w => w.terminate()))
  };
}

export function rng(seed) {
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6D2B79F5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}
