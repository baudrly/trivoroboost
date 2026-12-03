import { buildContacts, synthesize, finalize, resultColumns, toTsv, toCsv, Pool } from '../core/index.js';
import { DIVERGING, SEQUENTIAL, UNDEFINED, EMPTY, lut } from './colormaps.js';
import { describeMaps, colourIndex, rasterise } from './maps.js';
import { MapGrid } from './view2d.js';
import { Terrain } from './view3d.js';
import { readTable, fetchTable, download } from './io.js';

const DISPLAY_CELLS = 768;
const TERRAIN_CELLS = 320;
const DEFAULT_THRESHOLD = { count: 20, se: 0.5 };
const THRESHOLD_LABEL = { count: 'Minimum contacts per bin', se: 'Largest standard error (log₂ units)' };

const $ = (id) => document.getElementById(id);
const number = (id) => +$(id).value;
const pool = new Pool();
const state = { tables: null, contacts: null, truth: null, geometry: null, bins: null, res: null, maps: [], selected: null, hidden: new Set(['sd', 'raw0', 'raw1', 'density1']), busy: false, stale: false, elapsed: 0 };

const grid = new MapGrid($('maps'), {
  onHover: probe,
  onSelect: (id) => {
    state.selected = id;
    grid.select(id);
    showTerrain();
  },
  onSave: (id, blob) => download(`trivoroboost-${id}.png`, blob),
});
const terrain = new Terrain($('terrain'));

function status(text, isError = false) {
  $('status').textContent = text;
  $('status').classList.toggle('error', isError);
}

/** Run `task`, reporting failures in the status line. */
async function guarded(task) {
  try {
    await task();
  } catch (error) {
    status(error.message, true);
  }
}

async function loadSource() {
  const source = $('source').value;
  for (const el of document.querySelectorAll('[data-source]')) el.hidden = el.dataset.source !== source;
  $('symmetric').disabled = source === 'synthetic';
  if (source === 'synthetic') {
    status('Generating a synthetic pair');
    state.tables = null;
    const { contacts, truth } = synthesize({ n: number('synthSize'), depth: number('synthDepth'), seed: number('synthSeed') });
    return setContacts(contacts, truth);
  }
  const tables =
    source === 'demo'
      ? [fetchTable('demos/A.csv'), fetchTable('demos/B.csv')]
      : source === 'files'
        ? [...$('files').files].sort((a, b) => a.name.localeCompare(b.name)).slice(0, 2).map(readTable)
        : [$('urlA').value, $('urlB').value].filter(Boolean).map(fetchTable);
  if (!tables.length) return status(source === 'files' ? 'Choose one or two files' : 'Enter a URL for map A');
  status('Reading the data');
  state.tables = await Promise.all(tables);
  return rebuild();
}

function rebuild() {
  if (!state.tables) return undefined;
  const contacts = buildContacts(state.tables, { symmetric: { auto: 'auto', yes: true, no: false }[$('symmetric').value] });
  if (!contacts.row.length) throw new Error('No positive values were found in the input.');
  return setContacts(contacts, null);
}

async function setContacts(contacts, truth) {
  status('Triangulating');
  Object.assign(state, { contacts, truth, geometry: await pool.load(contacts, DISPLAY_CELLS), res: null });
  return run();
}

/** Bin with the current settings; a change made while busy triggers one more run afterwards. */
async function run() {
  if (!state.geometry) return;
  if (state.busy) {
    state.stale = true;
    return;
  }
  state.busy = true;
  do {
    state.stale = false;
    const runs = number('runs');
    const started = performance.now();
    let done = 0;
    status('Binning');
    const { acc, bins } = await pool.bin({ threshold: number('threshold'), criterion: $('criterion').value, policy: $('policy').value, runs, seed: number('seed') }, () => ($('progress').value = ++done / runs));
    state.elapsed = performance.now() - started;
    Object.assign(state, { bins, res: finalize(acc) });
  } while (state.stale);
  state.busy = false;
  $('progress').value = 0;
  show();
}

/** Recolour and redraw everything from the current result. */
function show() {
  const { contacts, geometry, bins, res } = state;
  if (!res) return;
  const all = describeMaps(state);
  const boxes = all.map((map) => {
    const label = document.createElement('label');
    label.className = 'check';
    const box = Object.assign(document.createElement('input'), { type: 'checkbox', checked: !state.hidden.has(map.id) });
    box.onchange = () => {
      state.hidden[box.checked ? 'delete' : 'add'](map.id);
      show();
    };
    label.append(box, ` ${map.title}`);
    return label;
  });
  $('visible').replaceChildren($('visible').firstElementChild, ...boxes);

  state.maps = all.filter((map) => !state.hidden.has(map.id));
  for (const map of state.maps) {
    map.colormap = $(map.family).value;
    Object.assign(map, colourIndex(map, number('range')));
    map.cells = rasterise(map, state, geometry.grid, map.index, EMPTY);
  }
  if (!state.maps.some((map) => map.id === state.selected)) state.selected = (state.maps.find((map) => !map.raw) ?? state.maps[0])?.id;
  grid.setData(state);
  grid.setMaps(state.maps, state.selected);
  showTerrain();

  const binArea = new Float64Array(bins.nBins);
  bins.label.forEach((b, i) => (binArea[b] += geometry.areas[i]));
  const sorted = binArea.slice().sort();
  const n = contacts.row.length;
  const median = +sorted[sorted.length >> 1].toPrecision(3);
  const facts = {
    'Matrix': `${contacts.shape[0]} × ${contacts.shape[1]}${contacts.symmetric ? ', symmetric' : ''}`,
    'Contacts': contacts.totals.map((t) => t.toLocaleString('en')).join(' and '),
    'Non-empty pixels': n.toLocaleString('en'),
    'Bins': `${Math.round(res.meanBins).toLocaleString('en')} on average (${(n / res.meanBins).toFixed(1)} pixels merged per bin)`,
    'Median bin area': `${median} pixel${median === 1 ? '' : 's'}`,
    'Computed in': `${Math.round(state.elapsed)} ms on ${Math.min(pool.jobs, res.runs)} thread${Math.min(pool.jobs, res.runs) > 1 ? 's' : ''}`,
  };
  $('stats').replaceChildren(...Object.entries(facts).map(([term, value]) => definition(term, value)));
  drawHistogram(sorted);
  status(`${res.runs} realisation${res.runs > 1 ? 's' : ''} averaged`);
}

function definition(term, value) {
  const row = document.createElement('div');
  row.append(Object.assign(document.createElement('dt'), { textContent: term }), Object.assign(document.createElement('dd'), { textContent: value }));
  return row;
}

function showTerrain() {
  const map = state.maps.find((m) => m.id === state.selected);
  if (!map) return;
  const [gh, gw] = state.geometry.grid;
  const shrink = Math.max(1, Math.max(gh, gw) / TERRAIN_CELLS);
  const size = [Math.round(gh / shrink), Math.round(gw / shrink)];
  const own = $('elevation').value === 'map';
  const relief = own ? map : { scale: 'log', values: state.res.density.reduce((sum, d) => sum.map((v, i) => v + d[i])) };
  const colour = rasterise(map, state, size, map.index, EMPTY);
  const elevation = own ? colour : rasterise(relief, state, size, colourIndex(relief).index, EMPTY);
  const field = new Float32Array(2 * colour.length);
  for (let p = 0; p < colour.length; p++) {
    field[2 * p] = colour[p] >= UNDEFINED ? -1 : colour[p] / 255;
    field[2 * p + 1] = elevation[p] >= UNDEFINED ? -1 : elevation[p] / 255;
  }
  terrain.setField(field, size, lut(map.colormap), own && map.family === 'diverging' ? 0.5 : 0);
  $('stageTitle').textContent = own ? map.title : `${map.title}, draped over contact density`;
}

/** Bar chart of the number of bins per doubling of area. */
function drawHistogram(sortedAreas) {
  const canvas = $('histogram');
  const ctx = canvas.getContext('2d');
  const { width, height } = canvas;
  const buckets = new Float64Array(Math.max(1, Math.ceil(Math.log2(sortedAreas.at(-1) + 1e-9)) + 1));
  for (const a of sortedAreas) buckets[Math.max(0, Math.floor(Math.log2(a) + 1e-9))]++;
  const top = Math.max(...buckets);
  const [left, bottom, right, head] = [92, 36, 30, 14];
  const step = (width - left - right) / buckets.length;
  ctx.clearRect(0, 0, width, height);
  ctx.font = '22px system-ui, sans-serif';
  ctx.fillStyle = '#2f8f86';
  buckets.forEach((count, k) => {
    const h = (count / top) * (height - bottom - head);
    ctx.fillRect(left + k * step + 2, height - bottom - h, step - 4, h);
  });
  ctx.fillStyle = '#5d6f7c';
  ctx.textAlign = 'center';
  const every = Math.ceil(buckets.length / 8);
  for (let k = 0; k <= buckets.length; k += every) ctx.fillText(2 ** k >= 1024 ? `${2 ** (k - 10)}k` : 2 ** k, left + k * step, height - 8);
  ctx.textAlign = 'right';
  ctx.fillText(top.toLocaleString('en'), left - 8, head + 16);
  ctx.fillText('0', left - 8, height - bottom);
  ctx.fillRect(left, height - bottom, width - left - right, 1);
}

/** Describe grid cell `p` (or clear the probe when `p` is negative). */
function probe(p) {
  const { contacts, geometry, bins, res } = state;
  const i = p < 0 ? -1 : geometry.labels[p];
  if (i < 0) return $('probe').replaceChildren(definition('Under the cursor', 'Point at a map'));
  const [gh, gw] = geometry.grid;
  const r = Math.floor((Math.floor(p / gw) + 0.5) * (contacts.shape[0] / gh));
  const c = Math.floor(((p % gw) + 0.5) * (contacts.shape[1] / gw));
  const [pr, pc] = contacts.symmetric && r > c ? [c, r] : [r, c];
  const own = contacts.row[i] === pr && contacts.col[i] === pc;
  const [a, b] = contacts.counts;
  const j = bins.label[i];
  const facts = { 'Row, column': `${r}, ${c}`, 'Contacts here': b ? `${own ? a[i] : 0} and ${own ? b[i] : 0}` : `${own ? a[i] : 0}`, 'Its bin holds': `${bins.sums.map((s) => s[j].toLocaleString('en')).join(' and ')} contacts over ${bins.size[j]} pixel${bins.size[j] > 1 ? 's' : ''}` };
  if (b) Object.assign(facts, { 'log₂ ratio': `${res.logRatio[i].toFixed(2)} ± ${res.sd[i].toFixed(2)}`, 'z-score': res.z[i].toFixed(2) });
  return $('probe').replaceChildren(...Object.entries(facts).map(([term, value]) => definition(term, value)));
}

for (const [id, names] of [['diverging', DIVERGING], ['sequential', SEQUENTIAL]]) $(id).replaceChildren(...names.map((name) => new Option(name[0].toUpperCase() + name.slice(1), name)));
for (const id of ['source', 'synthSize', 'synthDepth', 'synthSeed', 'files']) $(id).onchange = () => guarded(loadSource);
$('loadUrl').onclick = () => guarded(loadSource);
$('symmetric').onchange = () => guarded(rebuild);
$('criterion').onchange = () => {
  $('threshold').value = DEFAULT_THRESHOLD[$('criterion').value];
  $('threshold').step = $('criterion').value === 'se' ? 0.05 : 1;
  $('thresholdLabel').textContent = THRESHOLD_LABEL[$('criterion').value];
  guarded(run);
};
for (const id of ['threshold', 'policy', 'runs', 'seed']) $(id).onchange = () => guarded(run);
for (const id of ['range', 'diverging', 'sequential']) $(id).onchange = show;
for (const id of ['edges', 'mesh', 'points'])
  $(id).onchange = () => {
    grid.overlays[id] = $(id).checked;
    grid.draw();
  };
$('elevation').onchange = showTerrain;
$('relief').oninput = () => {
  terrain.height = number('relief');
  terrain.draw();
};
$('saveBins').onclick = () => state.res && download('trivoroboost-bins.tsv', toTsv(resultColumns(state.contacts, state.bins, state.res)));
$('saveMatrix').onclick = () => {
  const map = state.maps.find((m) => m.id === state.selected);
  if (map) download(`trivoroboost-${map.id}.csv`, toCsv(rasterise(map, state, state.contacts.shape, map.values, map.raw && map.scale === 'log' ? 0 : NaN), state.contacts.shape[1]));
};
addEventListener('dragover', (e) => e.preventDefault());
addEventListener('drop', (e) => {
  e.preventDefault();
  if (!e.dataTransfer.files.length) return;
  $('files').files = e.dataTransfer.files;
  $('source').value = 'files';
  guarded(loadSource);
});
guarded(loadSource);
