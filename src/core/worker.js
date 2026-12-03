import { prepare } from './geometry.js';
import { runEnsemble } from './ensemble.js';

const inNode = typeof self === 'undefined';
const port = inNode ? (await import('node:worker_threads')).parentPort : self;
let data;

const handlers = {
  prepare: ({ contacts, target }) => prepare(contacts, target),
  load: (dataset) => void (data = dataset),
  bin: ({ opts }, progress) => runEnsemble(data.graph, data.contacts, data.areas, { ...opts, onRun: progress }),
};

const serve = ({ id, type, payload }) => {
  try {
    port.postMessage({ id, result: handlers[type](payload, () => port.postMessage({ id, progress: 1 })) });
  } catch (error) {
    port.postMessage({ id, error: error.message });
  }
};
if (inNode) port.on('message', serve);
else port.onmessage = (e) => serve(e.data);
