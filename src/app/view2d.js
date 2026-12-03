import { lut } from './colormaps.js';

const EDGE = 0x8c3a271c;
const MAX_VECTOR_POINTS = 40000;
const fmt = (v) => (Math.abs(v) >= 1000 || (Math.abs(v) < 0.01 && v !== 0) ? v.toExponential(1) : +v.toPrecision(3));

function layer(width, height, fill) {
  const canvas = Object.assign(document.createElement('canvas'), { width, height });
  const ctx = canvas.getContext('2d');
  const image = ctx.createImageData(width, height);
  fill(new Uint32Array(image.data.buffer));
  ctx.putImageData(image, 0, 0);
  return canvas;
}

/** A grid of linked map panels sharing one zoom, pan and cursor. */
export class MapGrid {
  #panels = [];
  #view = { k: 1, x: 0, y: 0 };
  #cursor = null;
  #frame = 0;
  #data = null;
  #edges = null;
  #mesh = null;

  /** @param {HTMLElement} root  @param {{onHover: Function, onSelect: Function, onSave: Function}} handlers */
  constructor(root, handlers) {
    this.root = root;
    this.handlers = handlers;
    this.overlays = { edges: false, mesh: false, points: false };
    new ResizeObserver(() => this.draw()).observe(root);
  }

  /** Replace the data set (keeps the current zoom when the grid shape is unchanged). */
  setData(data) {
    const [gh, gw] = data.geometry.grid;
    const same = this.#data && this.#data.geometry.grid.join() === data.geometry.grid.join();
    if (!same) this.#view = { k: 1, x: 0, y: 0 };
    this.#data = data;
    const { labels } = data.geometry;
    const bin = data.bins.label;
    this.#edges = layer(gw, gh, (px) => {
      for (let y = 0, p = 0; y < gh; y++)
        for (let x = 0; x < gw; x++, p++) {
          const b = bin[labels[p]];
          if ((x + 1 < gw && bin[labels[p + 1]] !== b) || (y + 1 < gh && bin[labels[p + gw]] !== b)) px[p] = EDGE;
        }
    });
    this.#mesh = null;
  }

  /** Show `maps` (each with `cells`, `lo`, `hi`, `colormap`, `title`, `id`); `selected` is highlighted. */
  setMaps(maps, selected) {
    const [gh, gw] = this.#data.geometry.grid;
    this.root.replaceChildren();
    this.#panels = maps.map((map) => {
      const colours = lut(map.colormap);
      const image = layer(gw, gh, (px) => {
        for (let p = 0; p < px.length; p++) px[p] = colours[map.cells[p]];
      });
      const figure = document.createElement('figure');
      figure.className = 'map';
      figure.classList.toggle('selected', map.id === selected);
      figure.innerHTML = `<figcaption><span></span><button type="button" data-act="select" title="Show this map in 3D">3D</button><button type="button" data-act="save" title="Save this map as a PNG image">PNG</button></figcaption>
        <canvas class="map-canvas" style="aspect-ratio:${gw}/${gh}"></canvas>
        <div class="legend"><span>${fmt(map.lo)}</span><canvas width="256" height="1"></canvas><span>${fmt(map.hi)}</span></div>`;
      figure.querySelector('span').textContent = map.title;
      const bar = figure.querySelector('.legend canvas').getContext('2d');
      const strip = bar.createImageData(256, 1);
      new Uint32Array(strip.data.buffer).set(colours.subarray(0, 256));
      bar.putImageData(strip, 0, 0);
      const canvas = figure.querySelector('.map-canvas');
      this.#bind(canvas);
      figure.querySelector('[data-act=select]').onclick = () => this.handlers.onSelect(map.id);
      figure.querySelector('[data-act=save]').onclick = () => canvas.toBlob((blob) => this.handlers.onSave(map.id, blob));
      this.root.append(figure);
      return { map, image, canvas, figure };
    });
    this.draw();
  }

  select(id) {
    for (const { map, figure } of this.#panels) figure.classList.toggle('selected', map.id === id);
  }

  #bind(canvas) {
    const at = (e) => {
      const box = canvas.getBoundingClientRect();
      const v = this.#view;
      return [v.x + (e.clientX - box.left) / box.width / v.k, v.y + (e.clientY - box.top) / box.height / v.k];
    };
    const clamp = () => {
      const v = this.#view;
      v.x = Math.max(0, Math.min(1 - 1 / v.k, v.x));
      v.y = Math.max(0, Math.min(1 - 1 / v.k, v.y));
    };
    let drag = null;
    canvas.onwheel = (e) => {
      e.preventDefault();
      const [u, w] = at(e);
      const v = this.#view;
      const k = Math.max(1, Math.min(64, v.k * Math.exp(-e.deltaY * 0.0015)));
      v.x = u - ((u - v.x) * v.k) / k;
      v.y = w - ((w - v.y) * v.k) / k;
      v.k = k;
      clamp();
      this.draw();
    };
    canvas.onpointerdown = (e) => {
      drag = { at: at(e) };
      canvas.setPointerCapture(e.pointerId);
    };
    canvas.onpointerup = () => (drag = null);
    canvas.onpointermove = (e) => {
      const [u, w] = at(e);
      if (drag) {
        this.#view.x += drag.at[0] - u;
        this.#view.y += drag.at[1] - w;
        clamp();
      } else this.#hover(u, w);
      this.draw();
    };
    canvas.onpointerleave = () => {
      this.#hover(-1, -1);
      this.draw();
    };
    canvas.ondblclick = () => {
      this.#view = { k: 1, x: 0, y: 0 };
      this.draw();
    };
  }

  #hover(u, w) {
    const [gh, gw] = this.#data.geometry.grid;
    const inside = u >= 0 && u < 1 && w >= 0 && w < 1;
    this.#cursor = inside ? [u, w] : null;
    this.handlers.onHover(inside ? Math.floor(w * gh) * gw + Math.floor(u * gw) : -1);
  }

  /** Delaunay edges and points as a Path2D pair in matrix coordinates (built on first use). */
  #vectors() {
    if (this.#mesh) return this.#mesh;
    const { contacts, geometry } = this.#data;
    const { row, col } = contacts;
    const t = geometry.graph.triangles;
    const edges = new Path2D();
    const points = new Path2D();
    for (let e = 0; e < t.length; e += 3) {
      edges.moveTo(col[t[e]] + 0.5, row[t[e]] + 0.5);
      edges.lineTo(col[t[e + 1]] + 0.5, row[t[e + 1]] + 0.5);
      edges.lineTo(col[t[e + 2]] + 0.5, row[t[e + 2]] + 0.5);
      edges.closePath();
    }
    for (let i = 0; i < row.length; i++) points.rect(col[i] + 0.35, row[i] + 0.35, 0.3, 0.3);
    return (this.#mesh = { edges, points });
  }

  /** Schedule a repaint of every panel. */
  draw() {
    cancelAnimationFrame(this.#frame);
    this.#frame = requestAnimationFrame(() => {
      if (!this.#data) return;
      const { contacts, geometry } = this.#data;
      const [gh, gw] = geometry.grid;
      const { k, x, y } = this.#view;
      const vectors = contacts.row.length <= MAX_VECTOR_POINTS && (this.overlays.mesh || this.overlays.points) ? this.#vectors() : null;
      for (const { image, canvas } of this.#panels) {
        const ratio = window.devicePixelRatio || 1;
        const w = Math.round(canvas.clientWidth * ratio);
        const h = Math.round(canvas.clientHeight * ratio);
        if (canvas.width !== w || canvas.height !== h) Object.assign(canvas, { width: w, height: h });
        const ctx = canvas.getContext('2d');
        ctx.setTransform(1, 0, 0, 1, 0, 0);
        ctx.imageSmoothingEnabled = false;
        ctx.drawImage(image, x * gw, y * gh, gw / k, gh / k, 0, 0, w, h);
        if (this.overlays.edges) ctx.drawImage(this.#edges, x * gw, y * gh, gw / k, gh / k, 0, 0, w, h);
        if (vectors) {
          const sx = (w * k) / contacts.shape[1];
          const sy = (h * k) / contacts.shape[0];
          ctx.lineWidth = ratio / sx;
          ctx.strokeStyle = 'rgba(28, 49, 68, 0.45)';
          ctx.fillStyle = 'rgba(28, 49, 68, 0.9)';
          for (const mirrored of contacts.symmetric ? [false, true] : [false]) {
            if (mirrored) ctx.setTransform(0, sy, sx, 0, -x * w * k, -y * h * k);
            else ctx.setTransform(sx, 0, 0, sy, -x * w * k, -y * h * k);
            if (this.overlays.mesh) ctx.stroke(vectors.edges);
            if (this.overlays.points) ctx.fill(vectors.points);
          }
          ctx.setTransform(1, 0, 0, 1, 0, 0);
        }
        if (this.#cursor) {
          const cx = Math.round((this.#cursor[0] - x) * k * w) + 0.5;
          const cy = Math.round((this.#cursor[1] - y) * k * h) + 0.5;
          ctx.lineWidth = ratio;
          ctx.strokeStyle = 'rgba(28, 49, 68, 0.7)';
          ctx.beginPath();
          ctx.moveTo(cx, 0);
          ctx.lineTo(cx, h);
          ctx.moveTo(0, cy);
          ctx.lineTo(w, cy);
          ctx.stroke();
        }
      }
    });
  }
}
