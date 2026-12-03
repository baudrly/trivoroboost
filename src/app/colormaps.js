const STOPS = {
  pastelpentine: ['#2c4254', '#b3cde3', '#ffffff', '#fbb4ae', '#5a2b28'],
  redblue: ['#053061', '#2166ac', '#4393c3', '#92c5de', '#d1e5f0', '#f7f7f7', '#fddbc7', '#f4a582', '#d6604d', '#b2182b', '#67001f'],
  tealamber: ['#0f4c5c', '#2f8f86', '#9fd3c7', '#fbf7ee', '#f6cf7d', '#e2823f', '#8a2f1d'],
  ember: ['#fffaf3', '#fde3c0', '#f9b97c', '#ee8148', '#d24a2c', '#96231f', '#4a0f1a'],
  viridis: ['#440154', '#482878', '#3e4989', '#31688e', '#26828e', '#1f9e89', '#35b779', '#6ece58', '#b5de2b', '#fde725'],
  magma: ['#000004', '#180f3d', '#440f76', '#721f81', '#9e2f7f', '#cd4071', '#f1605d', '#fd9668', '#feca8d', '#fcfdbf'],
};

export const DIVERGING = ['pastelpentine', 'redblue', 'tealamber'];
export const SEQUENTIAL = ['ember', 'viridis', 'magma'];
/** Colour indices past the 256-step ramp: undefined values and empty pixels. */
export const UNDEFINED = 256;
export const EMPTY = 257;

const cache = new Map();
const channel = (hex, k) => parseInt(hex.slice(1 + 2 * k, 3 + 2 * k), 16);

/** 258 little-endian RGBA words: a 256-step ramp, then the colours for undefined and empty pixels. */
export function lut(name) {
  if (cache.has(name)) return cache.get(name);
  const stops = STOPS[name];
  const out = new Uint32Array(258);
  for (let i = 0; i < 256; i++) {
    const u = (i / 255) * (stops.length - 1);
    const s = Math.min(stops.length - 2, Math.floor(u));
    const [r, g, b] = [0, 1, 2].map((k) => Math.round(channel(stops[s], k) + (channel(stops[s + 1], k) - channel(stops[s], k)) * (u - s)));
    out[i] = 0xff000000 | (b << 16) | (g << 8) | r;
  }
  out[UNDEFINED] = 0xffc9c4bd;
  out[EMPTY] = 0xfff3f1ee;
  cache.set(name, out);
  return out;
}
