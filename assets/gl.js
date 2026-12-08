/* Tiny dependency-free WebGL point-cloud viewer with orbit camera. */
(function () {
  const VS = `
attribute vec3 p; attribute vec4 c; attribute float s;
uniform mat4 m; uniform float k; uniform float ps;
varying vec4 vc;
void main(){
  vec4 q = m * vec4(p,1.0);
  gl_Position = q;
  gl_PointSize = clamp(ps * s * k / q.w, 1.0, 64.0);
  vc = c;
}`;
  const FS = `
precision mediump float;
varying vec4 vc; uniform float pt; uniform float glow;
void main(){
  float a = 1.0;
  if (pt > 0.5) {
    vec2 d = gl_PointCoord - 0.5;
    float r = length(d) * 2.0;
    if (r > 1.0) discard;
    float core = 1.0 - smoothstep(0.55, 1.0, r);
    float halo = exp(-r * r * 3.5);
    a = mix(core, halo, glow);
  }
  gl_FragColor = vec4(vc.rgb, vc.a * a);
}`;

  function sh(gl, type, src) {
    const s = gl.createShader(type); gl.shaderSource(s, src); gl.compileShader(s);
    if (!gl.getShaderParameter(s, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(s));
    return s;
  }
  const mul = (a, b) => { const o = new Float32Array(16);
    for (let c = 0; c < 4; c++) for (let r = 0; r < 4; r++) {
      let v = 0; for (let k = 0; k < 4; k++) v += a[k * 4 + r] * b[c * 4 + k]; o[c * 4 + r] = v; }
    return o; };
  const persp = (f, a, n, fa) => { const t = 1 / Math.tan(f / 2);
    return new Float32Array([t / a, 0, 0, 0, 0, t, 0, 0, 0, 0, (fa + n) / (n - fa), -1, 0, 0, 2 * fa * n / (n - fa), 0]); };
  const norm = v => { const l = Math.hypot(v[0], v[1], v[2]) || 1; return [v[0] / l, v[1] / l, v[2] / l]; };
  const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  function lookAt(e, c, u) {
    const z = norm([e[0] - c[0], e[1] - c[1], e[2] - c[2]]), x = norm(cross(u, z)), y = cross(z, x);
    return new Float32Array([x[0], y[0], z[0], 0, x[1], y[1], z[1], 0, x[2], y[2], z[2], 0, -dot(x, e), -dot(y, e), -dot(z, e), 1]);
  }

  class Viewer {
    constructor(canvas, opt = {}) {
      this.c = canvas; this.opt = Object.assign({ interactive: true, additive: true, fov: 0.75, ps: 0.034, glow: 0.35 }, opt);
      const gl = this.gl = canvas.getContext('webgl', { antialias: true, alpha: true, premultipliedAlpha: true });
      this.ok = !!gl;
      if (!gl) { const d = document.createElement('div'); d.className = 'nogl'; d.textContent = 'WebGL is not available in this browser, so the 3D view cannot be shown.'; canvas.parentNode.appendChild(d); return; }
      const pr = this.pr = gl.createProgram();
      gl.attachShader(pr, sh(gl, gl.VERTEX_SHADER, VS)); gl.attachShader(pr, sh(gl, gl.FRAGMENT_SHADER, FS)); gl.linkProgram(pr);
      gl.useProgram(pr);
      this.L = { p: gl.getAttribLocation(pr, 'p'), c: gl.getAttribLocation(pr, 'c'), s: gl.getAttribLocation(pr, 's') };
      this.U = { m: gl.getUniformLocation(pr, 'm'), k: gl.getUniformLocation(pr, 'k'), ps: gl.getUniformLocation(pr, 'ps'),
                 pt: gl.getUniformLocation(pr, 'pt'), glow: gl.getUniformLocation(pr, 'glow') };
      this.bP = gl.createBuffer(); this.bC = gl.createBuffer(); this.bS = gl.createBuffer();
      this.lP = gl.createBuffer(); this.lC = gl.createBuffer(); this.lS = gl.createBuffer();
      this.n = 0; this.ln = 0;
      this.cam = { theta: 1.1, phi: 1.05, dist: 4.4, tx: 0, ty: 0, tz: 0 };
      this.camT = Object.assign({}, this.cam);
      this.auto = 0; this.visible = true; this.dirty = true; this.mvp = null;
      this.onFrame = null; this.onHover = null; this.onClick = null; this.onDrag = null;
      if (this.opt.interactive) this.bind();
      new IntersectionObserver(es => { this.visible = es[0].isIntersecting; }, { threshold: 0 }).observe(canvas);
      const loop = t => { if (this.visible) this.frame(t); requestAnimationFrame(loop); };
      requestAnimationFrame(loop);
    }
    setPoints(P, C, S) {
      const gl = this.gl; if (!gl) return;
      this.P = P; this.C = C; this.S = S; this.n = P.length / 3;
      gl.bindBuffer(gl.ARRAY_BUFFER, this.bP); gl.bufferData(gl.ARRAY_BUFFER, P, gl.DYNAMIC_DRAW);
      gl.bindBuffer(gl.ARRAY_BUFFER, this.bC); gl.bufferData(gl.ARRAY_BUFFER, C, gl.DYNAMIC_DRAW);
      gl.bindBuffer(gl.ARRAY_BUFFER, this.bS); gl.bufferData(gl.ARRAY_BUFFER, S, gl.DYNAMIC_DRAW);
    }
    updatePoints() {
      const gl = this.gl; if (!gl) return;
      gl.bindBuffer(gl.ARRAY_BUFFER, this.bP); gl.bufferSubData(gl.ARRAY_BUFFER, 0, this.P);
      gl.bindBuffer(gl.ARRAY_BUFFER, this.bC); gl.bufferSubData(gl.ARRAY_BUFFER, 0, this.C);
      gl.bindBuffer(gl.ARRAY_BUFFER, this.bS); gl.bufferSubData(gl.ARRAY_BUFFER, 0, this.S);
    }
    setLines(P, C) { // P: xyz per vertex, C: rgba per vertex, pairs form segments
      const gl = this.gl; if (!gl) return;
      this.ln = P ? P.length / 3 : 0; if (!this.ln) return;
      gl.bindBuffer(gl.ARRAY_BUFFER, this.lP); gl.bufferData(gl.ARRAY_BUFFER, P, gl.DYNAMIC_DRAW);
      gl.bindBuffer(gl.ARRAY_BUFFER, this.lC); gl.bufferData(gl.ARRAY_BUFFER, C, gl.DYNAMIC_DRAW);
      gl.bindBuffer(gl.ARRAY_BUFFER, this.lS); gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(this.ln).fill(1), gl.DYNAMIC_DRAW);
    }
    size() {
      const dpr = Math.min(window.devicePixelRatio || 1, 2), w = this.c.clientWidth, h = this.c.clientHeight;
      if (this.c.width !== Math.round(w * dpr) || this.c.height !== Math.round(h * dpr)) { this.c.width = Math.round(w * dpr); this.c.height = Math.round(h * dpr); }
      this.w = w; this.h = h; this.dpr = dpr;
    }
    eye(cm) {
      return [cm.tx + cm.dist * Math.sin(cm.phi) * Math.cos(cm.theta), cm.ty + cm.dist * Math.cos(cm.phi), cm.tz + cm.dist * Math.sin(cm.phi) * Math.sin(cm.theta)];
    }
    frame(t) {
      const gl = this.gl; if (!gl) return;
      this.size();
      const a = this.cam, b = this.camT;
      if (this.auto) { b.theta += this.auto; }
      for (const k of ['theta', 'phi', 'dist', 'tx', 'ty', 'tz']) a[k] += (b[k] - a[k]) * 0.1;
      if (this.onFrame) this.onFrame(t);
      gl.viewport(0, 0, this.c.width, this.c.height);
      gl.clearColor(0, 0, 0, 0); gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);
      const asp = this.w / Math.max(1, this.h), f = this.opt.fov;
      this.mvp = mul(persp(f, asp, 0.05, 60), lookAt(this.eye(a), [a.tx, a.ty, a.tz], [0, 1, 0]));
      gl.useProgram(this.pr);
      gl.uniformMatrix4fv(this.U.m, false, this.mvp);
      gl.uniform1f(this.U.k, this.c.height / 2 / Math.tan(f / 2));
      gl.uniform1f(this.U.ps, this.opt.ps);
      gl.uniform1f(this.U.glow, this.opt.glow);
      gl.enable(gl.BLEND);
      if (this.opt.additive) { gl.blendFuncSeparate(gl.SRC_ALPHA, gl.ONE, gl.ONE, gl.ONE); gl.disable(gl.DEPTH_TEST); }
      else { gl.blendFuncSeparate(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA, gl.ONE, gl.ONE_MINUS_SRC_ALPHA); gl.enable(gl.DEPTH_TEST); }
      const draw = (bp, bc, bs, mode, n, pt) => {
        gl.uniform1f(this.U.pt, pt);
        gl.bindBuffer(gl.ARRAY_BUFFER, bp); gl.enableVertexAttribArray(this.L.p); gl.vertexAttribPointer(this.L.p, 3, gl.FLOAT, false, 0, 0);
        gl.bindBuffer(gl.ARRAY_BUFFER, bc); gl.enableVertexAttribArray(this.L.c); gl.vertexAttribPointer(this.L.c, 4, gl.FLOAT, false, 0, 0);
        gl.bindBuffer(gl.ARRAY_BUFFER, bs); gl.enableVertexAttribArray(this.L.s); gl.vertexAttribPointer(this.L.s, 1, gl.FLOAT, false, 0, 0);
        gl.drawArrays(mode, 0, n);
      };
      if (this.ln) { gl.disable(gl.DEPTH_TEST); draw(this.lP, this.lC, this.lS, gl.LINES, this.ln, 0); if (!this.opt.additive) gl.enable(gl.DEPTH_TEST); }
      if (this.n) draw(this.bP, this.bC, this.bS, gl.POINTS, this.n, 1);
    }
    project(x, y, z) {
      const m = this.mvp; if (!m) return null;
      const cx = m[0] * x + m[4] * y + m[8] * z + m[12], cy = m[1] * x + m[5] * y + m[9] * z + m[13], cw = m[3] * x + m[7] * y + m[11] * z + m[15];
      if (cw <= 0) return null;
      return [(cx / cw + 1) / 2 * this.w, (1 - cy / cw) / 2 * this.h, cw];
    }
    bind() {
      const c = this.c; let drag = null, moved = 0;
      c.addEventListener('pointerdown', e => { drag = { x: e.clientX, y: e.clientY, b: e.button, sh: e.shiftKey }; moved = 0; c.setPointerCapture(e.pointerId); });
      c.addEventListener('pointermove', e => {
        const r = c.getBoundingClientRect();
        if (drag) {
          const dx = e.clientX - drag.x, dy = e.clientY - drag.y; moved += Math.abs(dx) + Math.abs(dy);
          drag.x = e.clientX; drag.y = e.clientY;
          if (drag.b === 2 || drag.sh) { // pan
            const s = this.camT.dist * 0.0016, th = this.camT.theta;
            this.camT.tx -= Math.sin(th) * dx * s; this.camT.tz += Math.cos(th) * dx * s; this.camT.ty += dy * s;
          } else {
            this.camT.theta += dx * 0.008;
            this.camT.phi = Math.min(Math.PI / 2 + 0.6, Math.max(0.02, this.camT.phi - dy * 0.008));
          }
          if (this.onDrag) this.onDrag();
        } else if (this.onHover) this.onHover(e.clientX - r.left, e.clientY - r.top);
      });
      c.addEventListener('pointerup', e => {
        const r = c.getBoundingClientRect();
        if (drag && moved < 5 && this.onClick) this.onClick(e.clientX - r.left, e.clientY - r.top);
        drag = null;
      });
      c.addEventListener('pointerleave', () => { if (this.onHover) this.onHover(-1, -1); });
      c.addEventListener('contextmenu', e => e.preventDefault());
      c.addEventListener('wheel', e => {
        e.preventDefault();
        this.camT.dist = Math.min(14, Math.max(0.9, this.camT.dist * Math.exp(e.deltaY * 0.0012)));
      }, { passive: false });
    }
  }
  window.Viewer = Viewer;
})();
