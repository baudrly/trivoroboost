import test from 'node:test';
import assert from 'node:assert/strict';
import { rng, poisson, delaunayGraph, agglomerate, labelGrid, cellAreas, gridFor, tokenize, detectFormat, buildContacts, contactsFromDense, synthesize, voronoiBin, prepare, runEnsemble, mergeAccumulators, finalize } from '../src/core/index.js';

const sum = (a) => a.reduce((s, v) => s + v, 0);

function randomPoints(n, side, seed) {
  const rand = rng(seed);
  const seen = new Set();
  while (seen.size < n) seen.add(Math.floor(rand() * side) * side + Math.floor(rand() * side));
  const keys = [...seen];
  return { row: Uint32Array.from(keys, (k) => Math.floor(k / side)), col: Uint32Array.from(keys, (k) => k % side) };
}

test('rng is reproducible and poisson has the right mean and variance', () => {
  assert.equal(rng(7)(), rng(7)());
  for (const mean of [0.3, 4, 50, 900]) {
    const rand = rng(1);
    const draws = Array.from({ length: 40000 }, () => poisson(mean, rand));
    const m = sum(draws) / draws.length;
    const v = sum(draws.map((d) => (d - m) ** 2)) / draws.length;
    assert.ok(Math.abs(m - mean) < 0.03 * mean + 0.02, `mean ${m} vs ${mean}`);
    assert.ok(Math.abs(v - mean) < 0.06 * mean + 0.02, `variance ${v} vs ${mean}`);
  }
});

test('delaunay graph is symmetric and connected, including degenerate inputs', () => {
  const cases = [randomPoints(500, 60, 3), { row: [0, 0, 0, 0], col: [3, 0, 2, 1] }, { row: [5, 9], col: [1, 1] }, { row: [4], col: [4] }, { row: [], col: [] }];
  for (const { row, col } of cases) {
    const n = row.length;
    const { offsets, targets } = delaunayGraph(row, col);
    const edges = new Set();
    for (let u = 0; u < n; u++) for (let e = offsets[u]; e < offsets[u + 1]; e++) edges.add(`${u},${targets[e]}`);
    assert.equal(edges.size, targets.length, 'no duplicate edges');
    for (const e of edges) assert.ok(edges.has(e.split(',').reverse().join(',')), 'symmetric');
    const seen = new Set(n ? [0] : []);
    for (const u of seen) for (let e = offsets[u]; e < offsets[u + 1]; e++) seen.add(targets[e]);
    assert.equal(seen.size, n, 'connected');
  }
});

test('agglomeration conserves counts, meets the threshold and yields connected bins', () => {
  const { row, col } = randomPoints(3000, 120, 5);
  const rand = rng(9);
  const counts = [0, 1].map(() => Float64Array.from(row, () => poisson(2, rand)));
  const graph = delaunayGraph(row, col);
  for (const policy of ['random', 'distance', 'nearest', 'weakest']) {
    const bins = agglomerate(graph, row, col, counts, { threshold: 15, policy, seed: 2 });
    assert.ok(bins.nBins > 1 && bins.nBins < row.length);
    counts.forEach((c, k) => {
      assert.equal(sum(bins.sums[k]), sum(c));
      assert.ok(bins.sums[k].every((v) => v >= 15));
    });
    assert.equal(sum(bins.size), row.length);
    const uf = Int32Array.from(row, (_, i) => i);
    const find = (i) => (uf[i] === i ? i : (uf[i] = find(uf[i])));
    for (let u = 0; u < row.length; u++) for (let e = graph.offsets[u]; e < graph.offsets[u + 1]; e++) if (bins.label[u] === bins.label[graph.targets[e]]) uf[find(u)] = find(graph.targets[e]);
    assert.equal(new Set(Array.from(uf, (_, i) => find(i))).size, bins.nBins, `${policy}: every bin is one connected piece`);
    const cx = new Float64Array(bins.nBins);
    const w = new Float64Array(bins.nBins);
    row.forEach((_, i) => {
      const t = counts[0][i] + counts[1][i];
      cx[bins.label[i]] += t * col[i];
      w[bins.label[i]] += t;
    });
    cx.forEach((v, b) => assert.ok(Math.abs(v / w[b] - bins.cx[b]) < 1e-6, 'centroid is the count-weighted mean'));
  }
});

test('agglomeration is deterministic per seed, a no-op at threshold 0, and collapses when unreachable', () => {
  const { row, col } = randomPoints(400, 40, 1);
  const counts = [Float64Array.from(row, () => 1)];
  const graph = delaunayGraph(row, col);
  assert.deepEqual(agglomerate(graph, row, col, counts, { seed: 4 }).label, agglomerate(graph, row, col, counts, { seed: 4 }).label);
  assert.notDeepEqual(agglomerate(graph, row, col, counts, { seed: 4 }).label, agglomerate(graph, row, col, counts, { seed: 5 }).label);
  assert.equal(agglomerate(graph, row, col, counts, { threshold: 0 }).nBins, 400);
  assert.equal(agglomerate(graph, row, col, counts, { threshold: 1e9 }).nBins, 1);
  const se = agglomerate(graph, row, col, counts, { criterion: 'se', threshold: 0.5 });
  assert.ok(se.sums[0].every((v) => 1 / Math.sqrt(v) / Math.LN2 <= 0.5));
});

test('label grid matches brute-force nearest neighbours', () => {
  const { row, col } = randomPoints(60, 37, 11);
  for (const [grid, symmetric] of [[[37, 37], false], [[74, 111], false]]) {
    const labels = labelGrid(row, col, [37, 37], grid, symmetric);
    const [gh, gw] = grid;
    const pos = (i) => [Math.floor(((row[i] + 0.5) * gh) / 37), Math.floor(((col[i] + 0.5) * gw) / 37)];
    for (let y = 0; y < gh; y++)
      for (let x = 0; x < gw; x++) {
        const d = (i) => (pos(i)[0] - y) ** 2 + (pos(i)[1] - x) ** 2;
        let best = Infinity;
        for (let i = 0; i < row.length; i++) best = Math.min(best, d(i));
        assert.equal(d(labels[y * gw + x]), best);
      }
    assert.ok(Math.abs(sum(cellAreas(labels, row.length, [37, 37], grid)) - 37 * 37) < 1e-9);
  }
  assert.deepEqual(gridFor([100, 50], 768), [800, 400]);
  assert.deepEqual(gridFor([8192, 8192], 768), [4096, 4096]);
  assert.ok(labelGrid([], [], [4, 4], [4, 4]).every((v) => v === -1));
});

test('parsing: dense, COO, paired COO, headers and symmetry folding', () => {
  const dense = tokenize('# comment\n0 2 0\n2,0;5\r\n0\t5 1e0\n');
  assert.deepEqual([...dense.ends], [3, 6, 9]);
  assert.equal(detectFormat(dense).format, 'dense');
  const c = buildContacts([dense]);
  assert.equal(c.symmetric, true);
  assert.deepEqual([...c.row], [0, 1, 2]);
  assert.deepEqual([...c.col], [1, 2, 2]);
  assert.deepEqual([...c.counts[0]], [2, 5, 1]);
  assert.equal(buildContacts([tokenize('0 2 0\n1 0 5\n0 5 1')]).symmetric, false);

  const coo = tokenize('row,col,value\n0,1,3\n0,1,2\n4,2,7\n1,1,1\n');
  assert.equal(detectFormat(coo).format, 'coo');
  const s = buildContacts([coo], { symmetric: false });
  assert.deepEqual(s.shape, [5, 3]);
  assert.deepEqual([...s.counts[0]], [5, 7, 1]);

  const graal = tokenize('10\t10\t3\n0\t3\t4\n2\t9\t1\n5\t5\t2\n');
  assert.equal(detectFormat(graal).header, true);
  assert.deepEqual(buildContacts([graal]).shape, [10, 10]);

  const pair = buildContacts([tokenize('0 1 3 0\n1 2 0 4\n2 3 1 1\n0 3 1 1\n0 3 1 1\n')]);
  assert.deepEqual(pair.totals, [6, 7]);
  const two = buildContacts([tokenize('0 1 3\n2 3 1\n0 3 2\n3 3 9\n'), tokenize('1 2 4\n2 3 1\n0 3 2\n1 1 1\n')]);
  assert.equal(two.row.length, 6);
  assert.deepEqual(two.totals, [15, 8]);
  assert.equal(contactsFromDense([Float64Array.of(0, 1, 2, 0, 0, 3)], [2, 3]).row.length, 3);
});

test('end to end: binning recovers a known differential signal better than the raw ratio', () => {
  const { contacts, truth } = synthesize({ n: 120, depth: 6e4, seed: 3 });
  const res = voronoiBin(contacts, { threshold: 20, runs: 8, seed: 1 });
  const map = res.raster(res.logRatio);
  let seBinned = 0;
  let seRaw = 0;
  let m = 0;
  const [a, b] = contacts.counts;
  const offset = Math.log2(contacts.totals[0] / contacts.totals[1]);
  contacts.row.forEach((r, i) => {
    if (a[i] === 0 || b[i] === 0) return;
    const t = truth[r * 120 + contacts.col[i]];
    seBinned += (res.logRatio[i] - t) ** 2;
    seRaw += (Math.log2(a[i] / b[i]) - offset - t) ** 2;
    m++;
  });
  assert.ok(map.every(Number.isFinite), 'the binned map has no holes');
  assert.ok(Math.sqrt(seBinned / m) < 0.6 * Math.sqrt(seRaw / m), `rmse ${Math.sqrt(seBinned / m)} vs raw ${Math.sqrt(seRaw / m)}`);
  for (let i = 0; i < 120; i++) for (let j = 0; j < i; j++) assert.equal(map[i * 120 + j], map[j * 120 + i]);
});

test('z-scores are calibrated on a null pair and parallel accumulators merge', () => {
  const { contacts } = synthesize({ n: 150, depth: 1e5, seed: 8, differential: false });
  const geometry = prepare(contacts);
  const whole = runEnsemble(geometry.graph, contacts, geometry.areas, { runs: 4, seed: 10 });
  const z = finalize(runEnsemble(geometry.graph, contacts, geometry.areas, { runs: 1, seed: 10 }).acc).z;
  const perBin = new Map();
  const { label } = runEnsemble(geometry.graph, contacts, geometry.areas, { runs: 1, seed: 10 }).bins;
  label.forEach((b, i) => perBin.set(b, z[i]));
  const zs = [...perBin.values()];
  const sd = Math.sqrt(sum(zs.map((v) => v * v)) / zs.length);
  assert.ok(sd > 0.85 && sd < 1.15, `null z-score spread ${sd}`);
  const halves = [10, 12].map((seed) => runEnsemble(geometry.graph, contacts, geometry.areas, { runs: 2, seed }).acc);
  const merged = finalize(mergeAccumulators(...halves)).logRatio;
  finalize(whole.acc).logRatio.forEach((v, i) => assert.ok(Math.abs(v - merged[i]) < 1e-12));
});
