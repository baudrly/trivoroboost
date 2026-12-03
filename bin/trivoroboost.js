#!/usr/bin/env node
import { readFile, writeFile } from 'node:fs/promises';
import { gunzipSync } from 'node:zlib';
import { parseArgs } from 'node:util';
import { tokenize, buildContacts, finalize, paint, resultColumns, toTsv, toCsv, Pool } from '../src/core/index.js';

const USAGE = `Usage: trivoroboost <A> [B] [options]

Voronoi-bin one contact map, or a pair of maps jointly (log2 ratio A/B).
Inputs are dense matrices or sparse "row col value" tables (csv/tsv/space separated, optionally .gz).
A single 4-column table "row col valueA valueB" is treated as a pair.

  -t, --threshold <x>   minimum contacts per bin and per map [20]; with --criterion se,
                        the largest tolerated standard error of the log2 value
  -c, --criterion <c>   count | se [count]
  -p, --policy <p>      random | distance | nearest | weakest [random]
  -r, --runs <n>        random realisations to average [20]
  -s, --seed <n>        random seed [0]
  -j, --jobs <n>        worker threads [all cores]
  -o, --out <prefix>    output prefix [trivoroboost]
  -d, --dense           also write dense matrices (<prefix>.<map>.csv)
      --symmetric <m>   auto | yes | no [auto]
  -h, --help
`;

const { values: o, positionals } = parseArgs({
  allowPositionals: true,
  options: {
    threshold: { type: 'string', short: 't', default: '20' },
    criterion: { type: 'string', short: 'c', default: 'count' },
    policy: { type: 'string', short: 'p', default: 'random' },
    runs: { type: 'string', short: 'r', default: '20' },
    seed: { type: 'string', short: 's', default: '0' },
    jobs: { type: 'string', short: 'j' },
    out: { type: 'string', short: 'o', default: 'trivoroboost' },
    dense: { type: 'boolean', short: 'd' },
    symmetric: { type: 'string', default: 'auto' },
    help: { type: 'boolean', short: 'h' },
  },
});
if (o.help || positionals.length < 1 || positionals.length > 2) {
  process.stdout.write(USAGE);
  process.exit(o.help ? 0 : 1);
}

const read = async (path) => {
  const bytes = await readFile(path);
  return tokenize((path.endsWith('.gz') ? gunzipSync(bytes) : bytes).toString('latin1'));
};
const started = performance.now();
const contacts = buildContacts(await Promise.all(positionals.map(read)), { symmetric: { auto: 'auto', yes: true, no: false }[o.symmetric] });
const pool = new Pool(o.jobs && +o.jobs);
const geometry = await pool.load(contacts);
const { acc, bins } = await pool.bin({ threshold: +o.threshold, criterion: o.criterion, policy: o.policy, runs: +o.runs, seed: +o.seed });
pool.terminate();
const res = finalize(acc);

const columns = resultColumns(contacts, bins, res);
const outputs = [writeFile(`${o.out}.bins.tsv`, toTsv(columns))];
if (o.dense) for (const name of Object.keys(columns).slice(columns.count_b ? 5 : 4)) outputs.push(writeFile(`${o.out}.${name}.csv`, toCsv(paint(geometry.labels, columns[name]), geometry.grid[1])));
await Promise.all(outputs);
console.log(JSON.stringify({ shape: contacts.shape, symmetric: contacts.symmetric, points: contacts.row.length, totals: contacts.totals, runs: res.runs, meanBins: res.meanBins, jobs: pool.jobs, seconds: +((performance.now() - started) / 1000).toFixed(3) }));
