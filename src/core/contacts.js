/**
 * Parse delimited numeric text (commas, semicolons, tabs or spaces). Lines holding any
 * non-numeric token (headers, comments) are skipped.
 * @returns {{values: Float64Array, ends: Uint32Array}} Flat values and the end offset of each row.
 */
export function tokenize(text) {
  let values = new Float64Array(1 << 16);
  let ends = new Uint32Array(1 << 10);
  let nv = 0;
  let nr = 0;
  let rowStart = 0;
  let valid = true;
  const len = text.length;
  for (let i = 0; i <= len; ) {
    const c = i < len ? text.charCodeAt(i) : 10;
    if (c === 10 || c === 13) {
      if (!valid) nv = rowStart;
      else if (nv > rowStart) {
        if (nr === ends.length) ends = grow(ends, Uint32Array);
        ends[nr++] = nv;
      }
      rowStart = nv;
      valid = true;
      i++;
    } else if (c === 32 || c === 9 || c === 44 || c === 59) i++;
    else {
      let j = i + 1;
      for (; j < len; j++) {
        const d = text.charCodeAt(j);
        if (d === 10 || d === 13 || d === 32 || d === 9 || d === 44 || d === 59) break;
      }
      const x = +text.slice(i, j);
      if (x !== x) valid = false;
      else if (valid) {
        if (nv === values.length) values = grow(values, Float64Array);
        values[nv++] = x;
      }
      i = j;
    }
  }
  return { values: values.subarray(0, nv), ends: ends.subarray(0, nr) };
}

function grow(a, Type) {
  const b = new Type(2 * a.length);
  b.set(a);
  return b;
}

/**
 * Classify a tokenised table: 'dense' matrix, 'coo' (row, col, value) or 'coo2' (row, col, valueA, valueB).
 * A leading `rows cols nnz` line (hicstuff/GRAAL convention) that bounds every coordinate is reported as `header`.
 */
export function detectFormat({ values, ends }) {
  const rows = ends.length;
  const width = ends[0];
  for (let r = 1; r < rows; r++) if (ends[r] - ends[r - 1] !== width) return { format: 'dense' };
  if ((width !== 3 && width !== 4) || width === rows) return { format: 'dense' };
  let header = width === 3 && rows > 1 && values[2] === rows - 1;
  for (let p = 3; header && p < values.length; p += 3) header = values[p] < values[0] && values[p + 1] < values[1];
  return { format: width === 3 ? 'coo' : 'coo2', header };
}

/** Stream (row, col, values...) triplets of a tokenised table to `emit`; returns the table's [rows, cols]. */
function forEachEntry(table, format, header, emit) {
  const { values, ends } = table;
  if (format === 'dense') {
    let cols = 0;
    for (let r = 0, start = 0; r < ends.length; start = ends[r++]) {
      cols = Math.max(cols, ends[r] - start);
      for (let p = start; p < ends[r]; p++) if (values[p] > 0) emit(r, p - start, values[p]);
    }
    return [ends.length, cols];
  }
  const width = format === 'coo' ? 3 : 4;
  const shape = header ? [values[0], values[1]] : [0, 0];
  for (let p = header ? width : 0; p < values.length; p += width) {
    const r = values[p];
    const c = values[p + 1];
    if (!header) {
      shape[0] = Math.max(shape[0], r + 1);
      shape[1] = Math.max(shape[1], c + 1);
    }
    emit(r, c, values[p + 2], values[p + 3]);
  }
  return shape;
}

/**
 * Assemble the point set from one or two tokenised tables (a single 'coo2' table carries both channels).
 * Duplicate coordinates are summed. Symmetric maps are folded onto their upper triangle: a map given
 * as one triangle only is used as is; a full matrix equal to its transpose has its lower triangle dropped.
 * @param {{values: Float64Array, ends: Uint32Array, format?: string, header?: boolean}[]} tables  A preset `format` skips detection.
 * @param {{symmetric?: 'auto'|boolean}} [opts]
 * @returns {{shape: [number, number], symmetric: boolean, row: Uint32Array, col: Uint32Array, counts: Float64Array[], totals: number[]}}
 */
export function buildContacts(tables, { symmetric = 'auto' } = {}) {
  const formats = tables.map((t) => (t.format ? t : detectFormat(t)));
  const K = formats[0].format === 'coo2' ? 2 : tables.length;
  const index = new Map();
  const rows = [];
  const cols = [];
  const vals = Array.from({ length: K }, () => []);
  const shape = [0, 0];
  const stride = 2 ** 26;
  const add = (r, c, k, v) => {
    if (!(v > 0)) return;
    const key = r * stride + c;
    let i = index.get(key);
    if (i === undefined) {
      index.set(key, (i = rows.length));
      rows.push(r);
      cols.push(c);
      for (const ch of vals) ch.push(0);
    }
    vals[k][i] += v;
  };
  tables.forEach((table, t) => {
    const s = forEachEntry(table, formats[t].format, formats[t].header, (r, c, a, b) => {
      add(r, c, t, a);
      if (K > tables.length) add(r, c, 1, b);
    });
    shape[0] = Math.max(shape[0], s[0]);
    shape[1] = Math.max(shape[1], s[1]);
  });

  const n = rows.length;
  let upper = 0;
  let lower = 0;
  let mirrored = 0;
  for (let i = 0; i < n; i++) {
    if (rows[i] === cols[i]) continue;
    rows[i] < cols[i] ? upper++ : lower++;
    const j = index.get(cols[i] * stride + rows[i]);
    if (j !== undefined && vals.every((ch) => ch[i] === ch[j])) mirrored++;
  }
  const oneSided = upper === 0 || lower === 0;
  const fold = symmetric === 'auto' ? oneSided || mirrored === upper + lower : symmetric;
  if (fold) shape[0] = shape[1] = Math.max(shape[0], shape[1]);
  const keep = [];
  for (let i = 0; i < n; i++) if (!fold || oneSided || rows[i] <= cols[i]) keep.push(i);
  const row = Uint32Array.from(keep, (i) => (fold ? Math.min(rows[i], cols[i]) : rows[i]));
  const col = Uint32Array.from(keep, (i) => (fold ? Math.max(rows[i], cols[i]) : cols[i]));
  const counts = vals.map((ch) => Float64Array.from(keep, (i) => ch[i]));
  return { shape, symmetric: fold, row, col, counts, totals: counts.map(sum) };
}

function sum(a) {
  let s = 0;
  for (let i = 0; i < a.length; i++) s += a[i];
  return s;
}

/** Contacts from in-memory dense matrices (row-major arrays of `shape[0] * shape[1]` values), one per channel. */
export function contactsFromDense(matrices, shape, opts) {
  const ends = Uint32Array.from({ length: shape[0] }, (_, r) => (r + 1) * shape[1]);
  return buildContacts(matrices.map((values) => ({ values, ends, format: 'dense' })), opts);
}
