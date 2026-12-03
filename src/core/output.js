/** Per-point result columns, in output order, for a single map or a pair. */
export function resultColumns(contacts, bins, res) {
  const paired = contacts.counts.length > 1;
  return {
    row: contacts.row,
    col: contacts.col,
    count_a: contacts.counts[0],
    ...(paired && { count_b: contacts.counts[1] }),
    bin: bins.label,
    density_a: res.density[0],
    ...(paired && { density_b: res.density[1], log2_ratio: res.logRatio, log2_ratio_sd: res.sd, z: res.z }),
    bin_area: res.binArea,
  };
}

/** Tab-separated table with one line per non-empty pixel. */
export function toTsv(columns) {
  const names = Object.keys(columns);
  const lines = [names.join('\t')];
  for (let i = 0; i < columns.row.length; i++) lines.push(names.map((k) => +columns[k][i].toPrecision(7)).join('\t'));
  return lines.join('\n') + '\n';
}

/** Comma-separated dense matrix from a row-major raster of width `gw`. */
export function toCsv(map, gw) {
  const lines = [];
  for (let start = 0; start < map.length; start += gw) lines.push(Array.from(map.subarray(start, start + gw), (v) => +v.toPrecision(6)).join(','));
  return lines.join('\n') + '\n';
}
