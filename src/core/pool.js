import { mergeAccumulators } from './ensemble.js';

const inNode = typeof Worker === 'undefined';
const WorkerImpl = inNode ? (await import('node:worker_threads')).Worker : Worker;
const defaultJobs = inNode ? (await import('node:os')).availableParallelism() : navigator.hardwareConcurrency || 4;
const workerUrl = new URL('./worker.js', import.meta.url);

/** A set of workers (Web Workers in browsers, worker threads in Node) that run realisations in parallel. */
export class Pool {
  #workers = [];
  #pending = new Map();
  #nextId = 0;

  constructor(jobs = defaultJobs) {
    this.jobs = Math.max(1, jobs);
    this.#spawn();
  }

  #spawn() {
    this.#workers = Array.from({ length: this.jobs }, () => {
      const worker = new WorkerImpl(workerUrl, { type: 'module' });
      const receive = (msg) => {
        const task = this.#pending.get(msg.id);
        if (msg.progress) return task.onProgress?.();
        this.#pending.delete(msg.id);
        msg.error === undefined ? task.resolve(msg.result) : task.reject(new Error(msg.error));
      };
      if (inNode) worker.on('message', receive);
      else worker.onmessage = (e) => receive(e.data);
      return worker;
    });
  }

  #call(worker, type, payload, onProgress) {
    return new Promise((resolve, reject) => {
      const id = this.#nextId++;
      this.#pending.set(id, { resolve, reject, onProgress });
      worker.postMessage({ id, type, payload });
    });
  }

  /** Compute the shared geometry off the calling thread and hand the data set to every worker. */
  async load(contacts, target = 1) {
    const geometry = await this.#call(this.#workers[0], 'prepare', { contacts, target });
    const dataset = { contacts, graph: geometry.graph, areas: geometry.areas };
    await Promise.all(this.#workers.map((w) => this.#call(w, 'load', dataset)));
    return geometry;
  }

  /**
   * Run `opts.runs` realisations split across the workers. The result does not depend on the number
   * of workers: realisation r always uses seed `opts.seed + r`, and `bins` is realisation 0.
   */
  async bin({ runs = 1, seed = 0, ...opts } = {}, onProgress) {
    const share = Math.ceil(runs / this.jobs);
    const parts = await Promise.all(
      this.#workers.flatMap((w, j) => {
        const first = j * share;
        const count = Math.min(share, runs - first);
        return count > 0 ? [this.#call(w, 'bin', { opts: { ...opts, runs: count, seed: seed + first } }, onProgress)] : [];
      }),
    );
    return { acc: parts.map((p) => p.acc).reduce(mergeAccumulators), bins: parts[0].bins };
  }

  /** Stop the workers; pending calls reject. */
  terminate() {
    for (const w of this.#workers) w.terminate();
    for (const task of this.#pending.values()) task.reject(new Error('cancelled'));
    this.#pending.clear();
  }
}
