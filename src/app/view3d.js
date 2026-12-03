const VERTEX = `#version 300 es
precision highp float;
uniform sampler2D uField;
uniform mat4 uMvp;
uniform ivec2 uSize;
uniform vec2 uSpan;
uniform float uHeight;
uniform float uMid;
flat out float vT;
out vec3 vPos;
void main() {
  int stride = 2 * uSize.x;
  ivec2 v = ivec2(gl_VertexID % stride, gl_VertexID / stride);
  vec2 cell = texelFetch(uField, v >> 1, 0).rg;
  vec2 xy = vec2((v + 1) >> 1) / vec2(uSize) - 0.5;
  vPos = vec3(xy.x * uSpan.x, cell.g < 0.0 ? 0.0 : (cell.g - uMid) * uHeight, xy.y * uSpan.y);
  vT = cell.r;
  gl_Position = uMvp * vec4(vPos, 1.0);
}`;

const FRAGMENT = `#version 300 es
precision highp float;
uniform sampler2D uLut;
uniform vec3 uEye;
uniform vec3 uBlank;
flat in float vT;
in vec3 vPos;
out vec4 colour;
void main() {
  vec3 n = normalize(cross(dFdx(vPos), dFdy(vPos)));
  if (dot(n, uEye - vPos) < 0.0) n = -n;
  float light = 0.42 + 0.58 * max(dot(n, normalize(vec3(0.35, 0.85, 0.4))), 0.0);
  vec3 base = vT < 0.0 ? uBlank : texture(uLut, vec2((clamp(vT, 0.0, 1.0) * 255.0 + 0.5) / 256.0, 0.5)).rgb;
  colour = vec4(base * light, 1.0);
}`;

function perspective(fov, aspect, near, far) {
  const f = 1 / Math.tan(fov / 2);
  return [f / aspect, 0, 0, 0, 0, f, 0, 0, 0, 0, (far + near) / (near - far), -1, 0, 0, (2 * far * near) / (near - far), 0];
}

function lookAt(eye, target, up = [0, 1, 0]) {
  const norm = (v) => v.map((c) => c / Math.hypot(...v));
  const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const z = norm(eye.map((c, k) => c - target[k]));
  const x = norm(cross(up, z));
  const y = cross(z, x);
  return [x[0], y[0], z[0], 0, x[1], y[1], z[1], 0, x[2], y[2], z[2], 0, -dot(x, eye), -dot(y, eye), -dot(z, eye), 1];
}

function multiply(a, b) {
  const out = new Float32Array(16);
  for (let c = 0; c < 4; c++) for (let r = 0; r < 4; r++) for (let k = 0; k < 4; k++) out[c * 4 + r] += a[k * 4 + r] * b[c * 4 + k];
  return out;
}

/** WebGL2 terrain: every grid cell is extruded to a flat-topped column, so bins read as plateaus. */
export class Terrain {
  #gl;
  #uniforms = {};
  #indexCount = 0;
  #size = [0, 0];
  #camera = { azimuth: 0.7, elevation: 0.62, distance: 2.3 };
  #frame = 0;
  #mid = 0;
  #spin = !matchMedia('(prefers-reduced-motion: reduce)').matches;
  height = 0.5;

  constructor(canvas) {
    this.canvas = canvas;
    const gl = (this.#gl = canvas.getContext('webgl2', { antialias: true, alpha: true }));
    if (!gl) throw new Error('WebGL2 is not available in this browser.');
    const program = gl.createProgram();
    for (const [type, source] of [[gl.VERTEX_SHADER, VERTEX], [gl.FRAGMENT_SHADER, FRAGMENT]]) {
      const shader = gl.createShader(type);
      gl.shaderSource(shader, source);
      gl.compileShader(shader);
      if (!gl.getShaderParameter(shader, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(shader));
      gl.attachShader(program, shader);
    }
    gl.linkProgram(program);
    gl.useProgram(program);
    for (const name of ['uField', 'uLut', 'uMvp', 'uSize', 'uSpan', 'uHeight', 'uMid', 'uEye', 'uBlank']) this.#uniforms[name] = gl.getUniformLocation(program, name);
    for (const unit of [0, 1]) {
      gl.activeTexture(gl.TEXTURE0 + unit);
      gl.bindTexture(gl.TEXTURE_2D, gl.createTexture());
      for (const p of [gl.TEXTURE_MIN_FILTER, gl.TEXTURE_MAG_FILTER]) gl.texParameteri(gl.TEXTURE_2D, p, gl.NEAREST);
      for (const p of [gl.TEXTURE_WRAP_S, gl.TEXTURE_WRAP_T]) gl.texParameteri(gl.TEXTURE_2D, p, gl.CLAMP_TO_EDGE);
    }
    gl.uniform1i(this.#uniforms.uField, 0);
    gl.uniform1i(this.#uniforms.uLut, 1);
    gl.uniform3f(this.#uniforms.uBlank, 0.93, 0.92, 0.9);
    gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER, gl.createBuffer());
    gl.enable(gl.DEPTH_TEST);
    gl.clearColor(0, 0, 0, 0);

    let last = null;
    canvas.onpointerdown = (e) => {
      last = [e.clientX, e.clientY];
      this.#spin = false;
      canvas.setPointerCapture(e.pointerId);
    };
    canvas.onpointerup = () => (last = null);
    canvas.onpointermove = (e) => {
      if (!last) return;
      const c = this.#camera;
      c.azimuth -= (e.clientX - last[0]) * 0.008;
      c.elevation = Math.max(0.08, Math.min(1.55, c.elevation + (e.clientY - last[1]) * 0.006));
      last = [e.clientX, e.clientY];
      this.draw();
    };
    canvas.onwheel = (e) => {
      e.preventDefault();
      this.#camera.distance = Math.max(0.6, Math.min(5, this.#camera.distance * Math.exp(e.deltaY * 0.001)));
      this.draw();
    };
    new ResizeObserver(() => this.draw()).observe(canvas);
  }

  /**
   * @param {Float32Array} field  Row-major (colour, elevation) pairs in [0, 1]; negative marks a blank cell.
   * @param {[number, number]} size  [height, width] of the field.
   * @param {Uint32Array} colours  Colormap as RGBA words (first 256 are used).
   * @param {number} mid  The elevation drawn at ground level (0.5 for diverging maps, 0 otherwise).
   */
  setField(field, [h, w], colours, mid) {
    const gl = this.#gl;
    gl.activeTexture(gl.TEXTURE0);
    gl.pixelStorei(gl.UNPACK_ALIGNMENT, 1);
    gl.texImage2D(gl.TEXTURE_2D, 0, gl.RG32F, w, h, 0, gl.RG, gl.FLOAT, field);
    gl.activeTexture(gl.TEXTURE1);
    gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA, 256, 1, 0, gl.RGBA, gl.UNSIGNED_BYTE, new Uint8Array(colours.buffer, 0, 1024));
    gl.uniform1f(this.#uniforms.uMid, (this.#mid = mid));
    if (this.#size[0] !== h || this.#size[1] !== w) {
      this.#size = [h, w];
      const stride = 2 * w;
      const rows = 2 * h;
      const indices = new Uint32Array(6 * ((stride - 1) * (rows - 1) - (w - 1) * (h - 1)));
      let n = 0;
      for (let j = 0; j + 1 < rows; j++)
        for (let i = 0; i + 1 < stride; i++) {
          if (i & j & 1) continue;
          const v = j * stride + i;
          indices[n++] = v;
          indices[n++] = v + 1;
          indices[n++] = v + stride;
          indices[n++] = v + 1;
          indices[n++] = v + stride + 1;
          indices[n++] = v + stride;
        }
      gl.bufferData(gl.ELEMENT_ARRAY_BUFFER, indices, gl.STATIC_DRAW);
      this.#indexCount = n;
      gl.uniform2i(this.#uniforms.uSize, w, h);
      gl.uniform2f(this.#uniforms.uSpan, w / Math.max(w, h), h / Math.max(w, h));
    }
    this.draw();
  }

  /** Schedule a repaint (and keep turning slowly until the user takes the camera). */
  draw() {
    cancelAnimationFrame(this.#frame);
    this.#frame = requestAnimationFrame(() => {
      const gl = this.#gl;
      const { canvas } = this;
      const ratio = Math.min(2, window.devicePixelRatio || 1);
      const w = Math.round(canvas.clientWidth * ratio);
      const h = Math.round(canvas.clientHeight * ratio);
      if (!w || !h || !this.#indexCount) return;
      if (canvas.width !== w || canvas.height !== h) Object.assign(canvas, { width: w, height: h });
      gl.viewport(0, 0, w, h);
      const c = this.#camera;
      if (this.#spin) c.azimuth += 0.0015;
      const eye = [c.distance * Math.cos(c.elevation) * Math.sin(c.azimuth), c.distance * Math.sin(c.elevation), c.distance * Math.cos(c.elevation) * Math.cos(c.azimuth)];
      const target = [0, (0.5 - this.#mid) * 0.6 * this.height, 0];
      eye[1] += target[1];
      gl.uniformMatrix4fv(this.#uniforms.uMvp, false, multiply(perspective(0.6, w / h, 0.05, 20), lookAt(eye, target)));
      gl.uniform3fv(this.#uniforms.uEye, eye);
      gl.uniform1f(this.#uniforms.uHeight, this.height);
      gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);
      gl.drawElements(gl.TRIANGLES, this.#indexCount, gl.UNSIGNED_INT, 0);
      if (this.#spin) this.draw();
    });
  }
}
