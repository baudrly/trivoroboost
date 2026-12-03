#!/usr/bin/env node
// Write a synthetic pair with known truth as dense matrices: <out>.A.csv, <out>.B.csv, <out>.truth.csv
import { writeFile } from 'node:fs/promises';
import { parseArgs } from 'node:util';
import { synthesize, toCsv } from '../src/core/index.js';

const { values: o } = parseArgs({ options: { n: { type: 'string', default: '256' }, depth: { type: 'string', default: '2e5' }, seed: { type: 'string', default: '1' }, null: { type: 'boolean' }, out: { type: 'string', default: 'synthetic' } } });
const n = +o.n;
const { contacts, truth } = synthesize({ n, depth: +o.depth, seed: +o.seed, differential: !o.null });
const dense = contacts.counts.map((counts) => {
  const m = new Float32Array(n * n);
  counts.forEach((v, i) => (m[contacts.row[i] * n + contacts.col[i]] = m[contacts.col[i] * n + contacts.row[i]] = v));
  return m;
});
await Promise.all([['A', dense[0]], ['B', dense[1]], ['truth', truth]].map(([name, m]) => writeFile(`${o.out}.${name}.csv`, toCsv(m, n))));
console.log(JSON.stringify({ n, points: contacts.row.length, totals: contacts.totals }));
