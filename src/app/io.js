import { tokenize } from '../core/index.js';

const isGzip = (bytes) => bytes[0] === 0x1f && bytes[1] === 0x8b;

/** Tokenise a File, Blob or fetch Response holding delimited text, transparently inflating gzip. */
export async function readTable(source) {
  const buffer = await source.arrayBuffer();
  const stream = isGzip(new Uint8Array(buffer, 0, Math.min(2, buffer.byteLength))) ? new Blob([buffer]).stream().pipeThrough(new DecompressionStream('gzip')) : null;
  return tokenize(stream ? await new Response(stream).text() : new TextDecoder().decode(buffer));
}

/** Fetch and tokenise a URL. */
export async function fetchTable(url) {
  const response = await fetch(url);
  if (!response.ok) throw new Error(`Could not load ${url} (HTTP ${response.status}).`);
  return readTable(response);
}

/** Offer `content` (string or Blob) as a download. */
export function download(name, content) {
  const link = document.createElement('a');
  link.href = URL.createObjectURL(content instanceof Blob ? content : new Blob([content], { type: 'text/plain' }));
  link.download = name;
  link.click();
  URL.revokeObjectURL(link.href);
}
