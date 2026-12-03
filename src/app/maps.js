import { UNDEFINED } from './colormaps.js';

/** Quantile `q` of the finite (optionally only the positive) entries of `values`, estimated from about 20 000 samples. */
function quantile(values, q, positiveOnly = false) {
  const step = Math.max(1, Math.floor(values.length / 20000));
  const sample = [];
  for (let i = 0; i < values.length; i += step) if (Number.isFinite(values[i]) && (!positiveOnly || values[i] > 0)) sample.push(values[i]);
  sample.sort((a, b) => a - b);
  return sample.length ? sample[Math.min(sample.length - 1, Math.floor(q * sample.length))] : 0;
}

const SCALES = {
  /** Symmetric about zero; infinities saturate. */
  diverging: (values, range) => ({ lo: -range, hi: range, norm: (v) => 0.5 + v / (2 * range) }),
  log: (values) => {
    const lo = Math.log(quantile(values, 0, true) || 1);
    const hi = Math.max(lo + 1e-9, Math.log(quantile(values, 0.999, true) || 1));
    return { lo: Math.exp(lo), hi: Math.exp(hi), norm: (v) => (Math.log(v) - lo) / (hi - lo) };
  },
  linear: (values) => {
    const hi = quantile(values, 0.995) || 1;
    return { lo: 0, hi, norm: (v) => v / hi };
  },
};

/**
 * The maps available for a result. Each has per-point `values`, a `scale`, a colormap family and,
 * for unbinned inputs, `raw: true` (only the pixel that holds the count is painted, not its Voronoi cell).
 */
export function describeMaps({ contacts, res, truth }) {
  const [a, b] = contacts.counts;
  const maps = [];
  if (b) {
    const offset = Math.log2(contacts.totals[0] / contacts.totals[1]);
    maps.push(
      { id: 'rawRatio', title: 'Pixel-wise log₂ ratio', family: 'diverging', scale: 'diverging', raw: true, values: Float64Array.from(a, (v, i) => Math.log2(v / b[i]) - offset) },
      { id: 'ratio', title: 'Voronoi-binned log₂ ratio', family: 'diverging', scale: 'diverging', values: res.logRatio },
    );
    if (truth) maps.push({ id: 'truth', title: 'True log₂ ratio', family: 'diverging', scale: 'diverging', values: Float64Array.from(a, (_, i) => truth[contacts.row[i] * contacts.shape[1] + contacts.col[i]]) });
    maps.push({ id: 'z', title: 'z-score', family: 'diverging', scale: 'diverging', range: 5, values: res.z }, { id: 'sd', title: 'Spread across realisations', family: 'sequential', scale: 'linear', values: res.sd });
  }
  maps.push({ id: 'area', title: 'Bin area (pixels)', family: 'sequential', scale: 'log', values: res.binArea });
  [a, b].forEach((counts, k) => {
    if (!counts) return;
    const name = b ? ` ${'AB'[k]}` : '';
    maps.push({ id: `raw${k}`, title: `Contacts${name}`, family: 'sequential', scale: 'log', raw: true, values: counts }, { id: `density${k}`, title: `Voronoi-binned density${name}`, family: 'sequential', scale: 'log', values: res.density[k] });
  });
  return maps;
}

/** Per-point colormap index (0-255, or UNDEFINED) of a map, with the legend bounds. */
export function colourIndex(map, ratioRange) {
  const { lo, hi, norm } = SCALES[map.scale](map.values, map.range ?? ratioRange);
  return { lo, hi, index: Uint16Array.from(map.values, (v) => (v !== v ? UNDEFINED : Math.max(0, Math.min(255, Math.round(255 * norm(v))))) ) };
}

/**
 * Sample a per-point array onto an `h` x `w` raster laid over the matrix. Each raster cell takes the
 * value of the point whose Voronoi cell covers its centre; for `map.raw`, only cells inside the
 * point's own pixel do. Uncovered cells are `blank`.
 */
export function rasterise(map, { contacts, geometry }, [h, w], perPoint, blank) {
  const { labels, grid } = geometry;
  const [gh, gw] = grid;
  const { row, col, shape, symmetric } = contacts;
  const out = new Float32Array(h * w);
  for (let y = 0, p = 0; y < h; y++) {
    const r = Math.floor(((y + 0.5) * shape[0]) / h);
    const base = Math.floor(((y + 0.5) * gh) / h) * gw;
    for (let x = 0; x < w; x++, p++) {
      const c = Math.floor(((x + 0.5) * shape[1]) / w);
      const i = labels[base + Math.floor(((x + 0.5) * gw) / w)];
      const own = i >= 0 && (symmetric && r > c ? row[i] === c && col[i] === r : row[i] === r && col[i] === c);
      out[p] = i < 0 || (map.raw && !own) ? blank : perPoint[i];
    }
  }
  return out;
}
