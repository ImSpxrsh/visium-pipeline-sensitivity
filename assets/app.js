/* Interactive companion to Roy et al., "Sensitivity of Expression-Derived Domains to Analysis Choices in Three Visium Sections".
   All data comes from window.PAPER (assets/data.js), built from the repository's results/ files. */
(function () {
  const D = window.PAPER, N = D.x.length, K = D.K, NS = 'http://www.w3.org/2000/svg';
  const $ = s => document.querySelector(s), $$ = s => Array.from(document.querySelectorAll(s));

  /* ---------- colour ---------- */
  const DOM = ['#d1495b', '#edae49', '#2a9d8f', '#7fb069', '#9b72cf', '#e07a5f', '#4f86c6', '#e9d8a6', '#c06c84', '#5fb3b3'];
  const OVF = ['#8a857c', '#6f6a62', '#a39e94', '#5d5952', '#9a8f80', '#7b7f86', '#857a6f', '#6a7066', '#b0a899', '#77726a', '#948b8f', '#666159', '#a1a69c'];
  const hex = h => [parseInt(h.slice(1, 3), 16) / 255, parseInt(h.slice(3, 5), 16) / 255, parseInt(h.slice(5, 7), 16) / 255];
  const labHex = v => v < K ? DOM[v % DOM.length] : OVF[(v - K) % OVF.length];
  const LABRGB = Array.from({ length: 40 }, (_, v) => hex(labHex(v)));
  const STOPS = [[0, [1, .24, .1]], [.5, [.91, .64, .24]], [.8, [.62, .6, .55]], [1, [.93, .91, .86]]];
  function cmap(v) { v = Math.max(0, Math.min(1, v));
    for (let i = 1; i < STOPS.length; i++) if (v <= STOPS[i][0]) { const [a, ca] = STOPS[i - 1], [b, cb] = STOPS[i], t = (v - a) / (b - a); return [0, 1, 2].map(k => ca[k] + (cb[k] - ca[k]) * t); }
    return STOPS[3][1]; }
  const css = c => `rgb(${c.map(v => Math.round(v * 255)).join(',')})`;
  const RESCOL = { '0.3': '#6b7a8f', '0.5': '#c9b98f', '0.8': '#e8a33d', '1.2': '#ff5a36' };
  const ACC = [1, .35, .21], DIM = [.33, .31, .28], BONE = [.86, .83, .77];

  /* ---------- data ---------- */
  const PNUM = {}; D.paperOrder.forEach((n, i) => PNUM[n] = i + 1);
  const S3 = D.s3, CONS = D.cons;
  const LABS = {}; for (const n in D.labels) { const s = D.labels[n], a = new Uint8Array(N); for (let i = 0; i < N; i++) a[i] = s.charCodeAt(i) - 48; LABS[n] = a; }
  const SPECS = D.specs.map(r => { const a = LABS[r.spec_name]; let ag = 0; for (let i = 0; i < N; i++) if (a[i] === CONS[i]) ag++;
    return Object.assign({}, r, { n_domains: +r.n_domains, runtime_s: +r.runtime_s, agree: ag / N, num: PNUM[r.spec_name] }); })
    .sort((a, b) => a.n_domains - b.n_domains || a.num - b.num);
  const NAMEIDX = {}; SPECS.forEach((s, i) => NAMEIDX[s.spec_name] = i);
  const LAB = SPECS.map(s => LABS[s.spec_name]);
  const byNum = n => NAMEIDX[D.paperOrder[n - 1]];
  const CANON = SPECS[byNum(1)];
  const NORM = { log1p: 'log', sqrt: 'sqrt', total: 'none' }, HVG = { seurat: 'SE', scanpy: 'CR' };
  const PARAMS = [['normalization', 'Norm', v => NORM[v]], ['hvg_method', 'HVG', v => HVG[v]], ['hvg_n', 'n', v => v], ['pca_components', 'PCs', v => v],
    ['graph_k', 'k', v => v], ['clustering', 'Alg', v => v === 'leiden' ? 'Le' : 'Lo'], ['resolution', 'Res', v => v]];
  let xmin = 1e9, xmax = -1e9, ymin = 1e9, ymax = -1e9;
  for (let i = 0; i < N; i++) { xmin = Math.min(xmin, D.x[i]); xmax = Math.max(xmax, D.x[i]); ymin = Math.min(ymin, D.y[i]); ymax = Math.max(ymax, D.y[i]); }
  const SC = 2.6 / Math.max(xmax - xmin, ymax - ymin);
  const X = new Float32Array(N), Z = new Float32Array(N);
  for (let i = 0; i < N; i++) { X[i] = (D.x[i] - (xmin + xmax) / 2) * SC; Z[i] = (D.y[i] - (ymin + ymax) / 2) * SC; }
  const HX = (xmax - xmin) * SC / 2 + .07, HZ = (ymax - ymin) * SC / 2 + .07;
  // boundary spots: any of 6 nearest spatial neighbours has a different modal label (paper §III-D)
  const BND = new Uint8Array(N);
  (function () { const d = new Float64Array(N);
    for (let i = 0; i < N; i++) { for (let j = 0; j < N; j++) { const a = D.x[i] - D.x[j], b = D.y[i] - D.y[j]; d[j] = a * a + b * b; } d[i] = Infinity;
      const idx = []; for (let k = 0; k < 6; k++) { let m = -1, mv = Infinity; for (let j = 0; j < N; j++) if (d[j] < mv) { mv = d[j]; m = j; } idx.push(m); d[m] = Infinity; }
      BND[i] = idx.some(j => CONS[j] !== CONS[i]) ? 1 : 0; } })();
  let bS = 0, bN = 0, iS = 0, iN = 0; for (let i = 0; i < N; i++) if (BND[i]) { bS += S3[i]; bN++; } else { iS += S3[i]; iN++; }
  const BSTAT = { b: bS / bN, i: iS / iN, nb: bN };

  /* ---------- Multiverse 3D scene ---------- */
  class Multi {
    constructor(canvas, opt = {}) {
      this.st = Object.assign({ view: 'stack', color: 'domain', focus: byNum(1), spacing: 0.1, thr: 0.5, fragOnly: false, sel: -1, ghost: 1, height: 0.9 }, opt.state || {});
      this.V = new Viewer(canvas, { interactive: opt.interactive !== false, additive: true, ps: opt.ps || 0.032, glow: 0.12 });
      this.ok = this.V.ok; if (!this.ok) return;
      const M = this.M = SPECS.length * N;
      this.tP = new Float32Array(M * 3); this.tC = new Float32Array(M * 4); this.tS = new Float32Array(M);
      this.cP = new Float32Array(M * 3); this.cC = new Float32Array(M * 4); this.cS = new Float32Array(M);
      this.targets(); this.cP.set(this.tP); for (let j = 0; j < M; j++) this.cP[j * 3 + 1] = -0.6;
      this.cS.set(this.tS); this.V.setPoints(this.cP, this.cC, this.cS); this.anim = true;
      this.V.onFrame = () => this.step();
    }
    y(L, i) { const s = this.st;
      if (s.view === 'stack') return (L - (SPECS.length - 1) / 2) * s.spacing;
      if (s.view === 'terrain') return (1 - S3[i]) * s.height - 0.35;
      return 0; }
    targets() {
      const s = this.st, ghost = s.view === 'stack' ? Math.min(0.11, s.spacing * 1.1) * s.ghost : 0;
      const { tP, tC, tS } = this;
      for (let L = 0; L < SPECS.length; L++) { const lab = LAB[L], f = L === s.focus;
        for (let i = 0; i < N; i++) { const j = L * N + i;
          tP[j * 3] = X[i]; tP[j * 3 + 1] = this.y(L, i); tP[j * 3 + 2] = Z[i];
          let a = f ? 1 : ghost, c;
          switch (s.color) {
            case 'plain': c = BONE; a *= .85; break;
            case 's3': c = cmap(S3[i]); break;
            case 'diff': if (lab[i] !== CONS[i]) c = ACC; else { c = DIM; a *= f ? .55 : .25; } break;
            case 'boundary': if (BND[i]) c = ACC; else { c = DIM; a *= .6; } break;
            default: c = LABRGB[lab[i]];
          }
          if (s.fragOnly && S3[i] >= s.thr) a *= .04;
          let sz = f ? 1 : .7; if (i === s.sel) { sz = f ? 2.6 : 1.6; a = Math.max(a, .9); }
          tC[j * 4] = c[0]; tC[j * 4 + 1] = c[1]; tC[j * 4 + 2] = c[2]; tC[j * 4 + 3] = a; tS[j] = sz; } }
      this.anim = true; this.lines();
    }
    lines() {
      const s = this.st, P = [], C = [];
      const seg = (a, b, c) => { P.push(...a, ...b); C.push(...c, ...c); };
      const rect = (y, al) => { const c = [[-HX, -HZ], [HX, -HZ], [HX, HZ], [-HX, HZ]]; for (let k = 0; k < 4; k++) seg([c[k][0], y, c[k][1]], [c[(k + 1) % 4][0], y, c[(k + 1) % 4][1]], [.6, .57, .52, al]); return c; };
      if (s.view === 'stack' && s.spacing > 0.004) {
        for (let L = 0; L < SPECS.length; L++) rect(this.y(L), L === s.focus ? .55 : .07);
        if (s.sel >= 0) seg([X[s.sel], this.y(0) - .12, Z[s.sel]], [X[s.sel], this.y(SPECS.length - 1) + .12, Z[s.sel]], [1, .4, .25, .9]);
      } else { const y0 = s.view === 'terrain' ? -0.37 : -0.005; rect(y0, .25);
        if (s.sel >= 0) seg([X[s.sel], y0, Z[s.sel]], [X[s.sel], this.y(s.focus, s.sel) + .3, Z[s.sel]], [1, .4, .25, .9]); }
      this.V.setLines(new Float32Array(P), new Float32Array(C));
    }
    set(o) { Object.assign(this.st, o); if (this.ok) this.targets(); }
    step() {
      if (!this.anim) return; const { tP, tC, tS, cP, cC, cS } = this; let md = 0;
      for (let k = 0; k < cP.length; k++) { const d = tP[k] - cP[k]; cP[k] += d * .12; const a = d < 0 ? -d : d; if (a > md) md = a; }
      for (let k = 0; k < cC.length; k++) { const d = tC[k] - cC[k]; cC[k] += d * .12; const a = d < 0 ? -d : d; if (a > md) md = a; }
      for (let k = 0; k < cS.length; k++) cS[k] += (tS[k] - cS[k]) * .2;
      if (md < .002) { cP.set(tP); cC.set(tC); cS.set(tS); this.anim = false; }
      this.V.updatePoints();
    }
    cam(name, extra) {
      const P = { iso: { theta: Math.PI / 2 - .6, phi: 1.12, dist: 5.2 }, top: { theta: Math.PI / 2, phi: .02, dist: 4.0 }, side: { theta: Math.PI / 2, phi: Math.PI / 2 - .05, dist: 4.6 },
        terrain: { theta: Math.PI / 2 - .45, phi: .95, dist: 3.8 }, low: { theta: Math.PI / 2 - .3, phi: .85, dist: 3.6 } }[name];
      const p = Object.assign({ tx: 0, ty: 0, tz: 0 }, P, extra || {}), cur = this.V.camT.theta;
      Object.assign(this.V.camT, p, { theta: p.theta + 2 * Math.PI * Math.round((cur - p.theta) / (2 * Math.PI)) });
    }
    pick(mx, my) {
      if (mx < 0) return -1; let best = -1, bd = 196; const L = this.st.focus;
      for (let i = 0; i < N; i++) { const j = L * N + i; if (this.cC[j * 4 + 3] < .2) continue;
        const p = this.V.project(this.cP[j * 3], this.cP[j * 3 + 1], this.cP[j * 3 + 2]); if (!p) continue;
        const dx = p[0] - mx, dy = p[1] - my, d = dx * dx + dy * dy; if (d < bd) { bd = d; best = i; } }
      return best;
    }
  }
  const legendHTML = st => {
    if (st.color === 's3') return `<span>S³ 0 <i class="ramp" style="background:linear-gradient(90deg,${[0, .25, .5, .75, 1].map(v => css(cmap(v))).join(',')})"></i> 1</span>`;
    if (st.color === 'diff') return `<span><i style="background:#ff5a36"></i>matched label ≠ modal label</span><span><i style="background:#54504a"></i>same</span>`;
    if (st.color === 'boundary') return `<span><i style="background:#ff5a36"></i>boundary spot (${BSTAT.nb.toLocaleString()})</span><span><i style="background:#54504a"></i>interior</span>`;
    if (st.color === 'plain') return '';
    const lab = LAB[st.focus], k = Math.max(...lab) + 1;
    return Array.from({ length: Math.min(k, K) }, (_, d) => `<span><i style="background:${DOM[d]}"></i>${d}</span>`).join('') + (k > K ? `<span><i style="background:${OVF[0]}"></i>unmatched to #1 (${k - K})</span>` : '');
  };
  const specLine = s => `<b>#${s.num}</b> ${s.spec_name} · ${s.n_domains} domains`;

  /* ================= HERO ================= */
  const hero = new Multi($('#heroCanvas'), { interactive: false, ps: .036, state: { view: 'terrain', color: 's3', height: 1.0 } });
  if (hero.ok) { Object.assign(hero.V.cam, { theta: Math.PI / 2 - .9, phi: .9, dist: 6.5 }); hero.cam('terrain', { dist: 3.6, theta: Math.PI / 2 - .7, phi: 1.0 }); hero.V.auto = .0016;
    addEventListener('mousemove', e => { hero.V.camT.phi = 1.0 + (e.clientY / innerHeight - .5) * .25; }, { passive: true }); }

  /* ================= STORY ================= */
  const story = new Multi($('#storyCanvas'), { interactive: false, ps: .034, state: { view: 'flat', color: 'plain' } });
  let resTimer = null, curStep = -1;
  const RESSEQ = [10, 1, 11, 12].map(byNum);
  function storyStep(k) {
    if (!story.ok || k === curStep) return; curStep = k;
    clearInterval(resTimer); resTimer = null; $('#storyLive').textContent = '';
    story.V.auto = 0;
    const note = (h) => { $('#storyNote').innerHTML = h; $('#storyLegend').innerHTML = legendHTML(story.st); };
    if (k === 0) { story.set({ view: 'flat', color: 'plain', focus: byNum(1), sel: -1 }); story.cam('top'); note('mouse-brain H&amp;E section · 2,688 spots'); }
    if (k === 1) { story.set({ view: 'flat', color: 'domain', focus: byNum(1) }); story.cam('low'); story.V.auto = .0012; note(specLine(SPECS[byNum(1)])); }
    if (k === 2) { let r = 0; story.V.auto = .0012; story.cam('low');
      const tick = () => { const L = RESSEQ[r % 4], s = SPECS[L]; story.set({ view: 'flat', color: 'domain', focus: L }); note(specLine(s) + ` · resolution ${s.resolution}`);
        $('#storyLive').textContent = `resolution ${s.resolution} → ${s.n_domains} domains`; r++; };
      tick(); resTimer = setInterval(tick, 1700); }
    if (k === 3) { story.set({ view: 'stack', color: 'diff', spacing: .085, focus: SPECS.length - 1 }); story.cam('iso', { dist: 6.6, phi: 1.05 }); story.V.auto = .0015;
      note('30 curated pipelines, stacked by domain count · top layer: ' + specLine(SPECS[SPECS.length - 1])); }
    if (k === 4) { story.set({ view: 'terrain', color: 's3', focus: byNum(1) }); story.cam('terrain'); story.V.auto = .0015; note('per-spot S³ across 30 pipelines · height = 1 − S³'); }
    if (k === 5) { story.set({ view: 'terrain', color: 'boundary', focus: byNum(1) }); story.cam('terrain', { phi: .7 }); story.V.auto = .0012;
      note(`boundary spots mean S³ ${BSTAT.b.toFixed(2)} · interior ${BSTAT.i.toFixed(2)}`); }
  }
  const STEPS = $$('.step');
  function pickStep() { const mid = innerHeight / 2; let best = 0, bd = Infinity;
    STEPS.forEach((s, i) => { const r = s.getBoundingClientRect(), d = Math.abs((r.top + r.bottom) / 2 - mid); if (d < bd) { bd = d; best = i; } });
    STEPS.forEach((s, i) => s.classList.toggle('on', i === best)); storyStep(+STEPS[best].dataset.step); }
  addEventListener('scroll', pickStep, { passive: true }); addEventListener('resize', pickStep);


  /* ================= EXPLORER ================= */
  const ex = new Multi($('#tissue'), { interactive: true });
  const st = ex.st;
  if (ex.ok) { Object.assign(ex.V.cam, { theta: Math.PI / 2 - .6, phi: 1.12, dist: 9 }); ex.cam('iso'); ex.V.auto = .0015; }
  function specCard() {
    const s = SPECS[st.focus];
    $('#specCard').innerHTML = `<p class="lab">Pipeline in focus</p><p class="pname"><em>#${s.num}</em> ${s.spec_name}</p>
      <div class="chips">${PARAMS.map(([k, l, f]) => `<span class="chip ${s[k] !== CANON[k] ? 'd' : ''}">${l} ${f(s[k])}</span>`).join('')}</div>
      <div class="kv"><span>Domains</span><span>${s.n_domains}</span><span>Spots at modal label</span><span>${(s.agree * 100).toFixed(1)}%</span>
      <span>Classifier accuracy</span><span>${(+s.accuracy).toFixed(3)}</span><span>Brier score</span><span>${(+s.brier).toFixed(3)}</span><span>Runtime</span><span>${s.runtime_s.toFixed(0)} s</span></div>
      <p class="note" style="margin:10px 0 0">Red-outlined settings differ from pipeline #1.</p>`;
  }
  function spotCard() {
    const i = st.sel; if (i < 0) { $('#spotCard').innerHTML = '<p class="lab">Spot</p><p class="note">Click a spot in the 3D view.</p>'; return; }
    let off = 0; const cells = SPECS.map((s, L) => { const v = LAB[L][i], d = v !== CONS[i]; if (d) off++;
      return `<i class="${d ? 'x' : ''} ${L === st.focus ? 'cur' : ''}" data-l="${L}" style="background:${labHex(v)}" title="#${s.num} ${s.spec_name}: ${v < K ? 'label ' + v : 'unmatched'}"></i>`; }).join('');
    $('#spotCard').innerHTML = `<p class="lab">Spot ${i}</p>
      <div class="row" style="justify-content:space-between;align-items:flex-end"><div><div class="big-num" style="color:${css(cmap(S3[i]))}">${S3[i].toFixed(2)}</div><span class="note">S³</span></div>
      <div class="note" style="text-align:right">modal label ${CONS[i]}<br>${BND[i] ? 'boundary spot' : 'interior spot'}</div></div>
      <div class="strip">${cells}</div>
      <p class="note" style="margin:8px 0 0">One bar per pipeline, ordered by domain count. Underlined: label differs from the modal label (${off} of 30). Click a bar to focus it.</p>`;
    $$('#spotCard .strip i').forEach(c => c.onclick = () => setFocus(+c.dataset.l));
  }
  function stageTitle() { $('#stageTitle').innerHTML = specLine(SPECS[st.focus]) + '<br>' + { stack: 'all 30 pipelines, by domain count', terrain: 'height = 1 − S³', flat: 'slide view' }[st.view]; $('#legend').innerHTML = legendHTML(st); }
  function drawS3Hist() {
    const svg = $('#s3hist'); clear(svg); const B = 30, cnt = new Array(B + 1).fill(0);
    for (let i = 0; i < N; i++) cnt[Math.round(S3[i] * B)]++;
    const mx = Math.max(...cnt), w = 260 / (B + 1);
    cnt.forEach((c, k) => { const h = c / mx * 92; S('rect', { x: k * w + .5, y: 98 - h, width: w - 1, height: h, fill: css(cmap(k / B)), opacity: k / B < st.thr ? 1 : .35 }, svg); });
    const tx = st.thr * B * w + w / 2; S('line', { x1: tx, x2: tx, y1: 0, y2: 100, stroke: '#ece7dc', 'stroke-dasharray': '2 3' }, svg);
    T('0', { x: 0, y: 116 }, svg); T('S³', { x: 124, y: 116 }, svg); T('1', { x: 252, y: 116 }, svg);
  }
  function thrInfo() { let n = 0; for (let i = 0; i < N; i++) if (S3[i] < st.thr) n++;
    $('#thrVal').textContent = st.thr.toFixed(2); $('#thrInfo').textContent = `${n.toLocaleString()} spots (${(n / N * 100).toFixed(0)}%) below the cut-off.`; drawS3Hist(); }
  function setFocus(L, scroll) {
    st.focus = Math.max(0, Math.min(SPECS.length - 1, L));
    $('#specSlider').value = st.focus; $('#specSelect').value = st.focus;
    if (ex.ok) ex.targets(); specCard(); spotCard(); stageTitle(); drawCurve(); drawTable();
    if (scroll) $('#explore').scrollIntoView({ behavior: 'smooth' });
  }
  SPECS.forEach((s, i) => { const o = document.createElement('option'); o.value = i; o.textContent = `#${s.num} ${s.spec_name} (${s.n_domains})`; $('#specSelect').appendChild(o); });
  $('#specSelect').onchange = e => setFocus(+e.target.value);
  $('#specSlider').oninput = e => setFocus(+e.target.value);
  $('#prevSpec').onclick = () => setFocus(st.focus - 1); $('#nextSpec').onclick = () => setFocus(st.focus + 1);
  let play = null;
  $('#playBtn').onclick = e => { const b = e.currentTarget; if (play) { clearInterval(play); play = null; b.textContent = '▶'; b.classList.remove('on'); }
    else { play = setInterval(() => setFocus((st.focus + 1) % SPECS.length), 1200); b.textContent = '❚❚'; b.classList.add('on'); } };
  function seg(id, key, cb) { $$(id + ' button').forEach(b => b.onclick = () => { $$(id + ' button').forEach(x => x.classList.remove('on')); b.classList.add('on'); cb(b.dataset[key]); }); }
  seg('#viewSeg', 'v', v => { st.view = v; $('#spaceCtl').style.opacity = v === 'stack' ? 1 : .35; ex.targets(); stageTitle(); ex.cam(v === 'flat' ? 'top' : v === 'terrain' ? 'terrain' : 'iso');
    if (v === 'flat') { $('#autoRot').checked = false; ex.V.auto = 0; } });
  seg('#colorSeg', 'c', c => { st.color = c; ex.targets(); stageTitle(); });
  $('#spacing').oninput = e => { st.spacing = +e.target.value; $('#spacingVal').textContent = st.spacing.toFixed(3); ex.targets(); };
  $('#spacingVal').textContent = st.spacing.toFixed(3);
  $('#thr').oninput = e => { st.thr = +e.target.value; thrInfo(); if (st.fragOnly) ex.targets(); };
  $('#fragOnly').onchange = e => { st.fragOnly = e.target.checked; ex.targets(); };
  $('#autoRot').onchange = e => { ex.V.auto = e.target.checked ? .0015 : 0; };
  $('#snapIso').onclick = () => ex.cam('iso'); $('#snapTop').onclick = () => { ex.cam('top'); $('#autoRot').checked = false; ex.V.auto = 0; }; $('#snapSide').onclick = () => ex.cam('side');
  if (ex.ok) {
    let q = null;
    ex.V.onHover = (mx, my) => { if (q) return; q = requestAnimationFrame(() => { q = null; const i = ex.pick(mx, my);
      if (i < 0) return tip($('#tip'), $('#stage')); const v = LAB[st.focus][i];
      tip($('#tip'), $('#stage'), mx, my, `spot ${i} · S³ ${S3[i].toFixed(2)}<br>modal label ${CONS[i]} · #${SPECS[st.focus].num}: ${v < K ? 'label ' + v : 'unmatched'}`); }); };
    ex.V.onClick = (mx, my) => { st.sel = ex.pick(mx, my); ex.targets(); spotCard(); };
    ex.V.onDrag = () => tip($('#tip'), $('#stage'));
  }

  /* ---------- svg helpers ---------- */
  function S(tag, at, p) { const e = document.createElementNS(NS, tag); for (const k in at) e.setAttribute(k, at[k]); if (p) p.appendChild(e); return e; }
  function T(txt, at, p) { const e = S('text', at, p); e.textContent = txt; return e; }
  function clear(el) { while (el.firstChild) el.removeChild(el.firstChild); }
  function tip(el, wrap, x, y, html) { if (html == null) return el.classList.remove('on'); el.innerHTML = html; el.classList.add('on');
    el.style.left = Math.min(wrap.clientWidth - el.offsetWidth - 6, Math.max(6, x + 14)) + 'px'; el.style.top = (y + 14) + 'px'; }
  function tween(ms, fn) { const t0 = performance.now(); const f = t => { const k = Math.min(1, (t - t0) / ms); fn(1 - Math.pow(1 - k, 3)); if (k < 1) requestAnimationFrame(f); }; requestAnimationFrame(f); }
  const RULE = '#2b2925', INK = '#ece7dc', MUT = '#a29d92';

  /* ================= TABLE I ================= */
  let tsort = { k: 'num', dir: 1 };
  function drawTable() {
    const cols = [['num', '#', s => s.num], ...PARAMS.map(([k, l, f]) => [k, l, s => f(s[k])]), ['n_domains', 'Domains', s => s.n_domains], ['agree', 'Agree', s => (s.agree * 100).toFixed(0) + '%'],
      ['accuracy', 'Acc', s => (+s.accuracy).toFixed(3)], ['brier', 'Brier', s => (+s.brier).toFixed(3)]];
    const num = k => ['num', 'n_domains', 'agree', 'accuracy', 'brier', 'hvg_n', 'pca_components', 'graph_k', 'resolution'].includes(k);
    const rows = SPECS.map((s, i) => ({ s, i })).sort((a, b) => { const k = tsort.k, va = a.s[k], vb = b.s[k]; return (num(k) ? va - vb : String(va).localeCompare(vb)) * tsort.dir || a.s.num - b.s.num; });
    $('#specTable').innerHTML = `<thead><tr>${cols.map(([k, l]) => `<th data-k="${k}">${l}${tsort.k === k ? (tsort.dir > 0 ? ' ↑' : ' ↓') : ''}</th>`).join('')}</tr></thead><tbody>` +
      rows.map(({ s, i }) => `<tr data-i="${i}" class="${i === st.focus ? 'cur' : ''}">${cols.map(([k, , f]) => `<td class="${PARAMS.some(p => p[0] === k) && s[k] !== CANON[k] ? 'd' : ''}">${f(s)}</td>`).join('')}</tr>`).join('') + '</tbody>';
    $$('#specTable th').forEach(th => th.onclick = () => { const k = th.dataset.k; tsort = { k, dir: tsort.k === k ? -tsort.dir : 1 }; drawTable(); });
    $$('#specTable tbody tr').forEach(tr => tr.onclick = () => setFocus(+tr.dataset.i, true));
  }

  /* ================= SPEC CURVE ================= */
  let curveMetric = 'n_domains';
  const ROWS = []; PARAMS.forEach(([k, l, f]) => [...new Set(SPECS.map(s => s[k]))].sort((a, b) => isNaN(a) ? a.localeCompare(b) : a - b).forEach(v => ROWS.push([k, v, `${l} ${f(v)}`])));
  function drawCurve() {
    const svg = $('#curveSvg'); clear(svg);
    const W = 1000, L = 120, R = 16, top = 30, PH = 170, rh = 14, mTop = top + PH + 30, H = mTop + ROWS.length * rh + 6;
    svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
    const ord = SPECS.map((_, i) => i).sort((a, b) => (SPECS[a][curveMetric] - SPECS[b][curveMetric]) || SPECS[a].num - SPECS[b].num);
    const vals = ord.map(i => +SPECS[i][curveMetric]); let lo = Math.min(...vals), hi = Math.max(...vals); const pd = (hi - lo) * .12; lo -= pd; hi += pd;
    const cw = (W - L - R) / ord.length, xp = k => L + cw * (k + .5), yp = v => top + PH - (v - lo) / (hi - lo) * PH;
    for (let t = 0; t <= 4; t++) { const v = lo + (hi - lo) * t / 4; S('line', { x1: L, x2: W - R, y1: yp(v), y2: yp(v), stroke: RULE }, svg); T(curveMetric === 'n_domains' ? v.toFixed(0) : curveMetric === 'agree' ? (v * 100).toFixed(0) + '%' : v.toFixed(3), { x: L - 8, y: yp(v) + 4, 'text-anchor': 'end' }, svg); }
    T('resolution', { x: L, y: 12 }, svg); Object.entries(RESCOL).forEach(([r, c], n) => { S('circle', { cx: L + 90 + n * 56, cy: 8, r: 4.5, fill: c }, svg); T(r, { x: L + 98 + n * 56, y: 12 }, svg); });
    ord.forEach((i, k) => { const s = SPECS[i], f = i === st.focus;
      if (f) S('rect', { x: xp(k) - cw / 2, y: top - 6, width: cw, height: H - top + 6, fill: '#ff5a3618' }, svg);
      S('line', { x1: xp(k), x2: xp(k), y1: top + PH, y2: yp(+s[curveMetric]), stroke: RULE }, svg);
      S('circle', { cx: xp(k), cy: yp(+s[curveMetric]), r: f ? 6.5 : 5, fill: RESCOL[s.resolution], stroke: f ? INK : 'none', 'stroke-width': 1.5 }, svg);
      T('#' + s.num, { x: xp(k), y: top + PH + 16, 'text-anchor': 'middle', 'font-size': 9, class: f ? 'hi' : '' }, svg); });
    let last = null;
    ROWS.forEach(([k, v, lab], r) => { const y = mTop + r * rh; if (k !== last) { S('line', { x1: 0, x2: W - R, y1: y - 3, y2: y - 3, stroke: RULE }, svg); last = k; }
      T(lab, { x: L - 8, y: y + 8, 'text-anchor': 'end', 'font-size': 10 }, svg);
      ord.forEach((i, c) => { const on = SPECS[i][k] === v; S('rect', { x: xp(c) - 4, y: y + 1, width: 8, height: 8, fill: on ? (k === 'resolution' ? RESCOL[v] : INK) : '#ffffff08' }, svg); }); });
    const hit = S('rect', { x: L, y: 0, width: W - L - R, height: H, fill: 'transparent', style: 'cursor:pointer' }, svg), wrap = svg.parentNode;
    const col = e => { const r = svg.getBoundingClientRect(); return Math.max(0, Math.min(ord.length - 1, Math.floor(((e.clientX - r.left) / r.width * W - L) / cw))); };
    hit.onmousemove = e => { const s = SPECS[ord[col(e)]], r = wrap.getBoundingClientRect();
      tip($('#curveTip'), wrap, e.clientX - r.left, e.clientY - r.top, `#${s.num} ${s.spec_name}<br>${s.n_domains} domains · agree ${(s.agree * 100).toFixed(0)}%<br>acc ${(+s.accuracy).toFixed(3)} · Brier ${(+s.brier).toFixed(3)}`); };
    hit.onmouseleave = () => tip($('#curveTip'), wrap); hit.onclick = e => setFocus(ord[col(e)], true);
  }
  seg('#curveMetric', 'm', m => { curveMetric = m; drawCurve(); });

  /* ================= ARI ================= */
  (function heat() {
    const cv = $('#heat'), ctx = cv.getContext('2d'), n = SPECS.length, cs = cv.width / n, ai = SPECS.map(s => D.ariNames.indexOf(s.spec_name));
    const col = v => css(cmap((v - .45) / .45 * .85 + .1));
    let hl = null;
    const draw = () => { ctx.fillStyle = '#0d0c0b'; ctx.fillRect(0, 0, cv.width, cv.height);
      for (let r = 0; r < n; r++) for (let c = 0; c < n; c++) { ctx.fillStyle = r === c ? '#2b2925' : col(D.ari[ai[r]][ai[c]]); ctx.fillRect(c * cs + .5, r * cs + .5, cs - 1, cs - 1); }
      if (hl) { ctx.strokeStyle = '#fff'; ctx.lineWidth = 1.5; ctx.strokeRect(0, hl[0] * cs, cv.width, cs); ctx.strokeRect(hl[1] * cs, 0, cs, cv.height); } };
    draw(); const wrap = cv.parentNode;
    const at = e => { const r = cv.getBoundingClientRect(); return [Math.floor((e.clientY - r.top) / r.height * n), Math.floor((e.clientX - r.left) / r.width * n)]; };
    cv.onmousemove = e => { const [r, c] = at(e); if (r < 0 || c < 0 || r >= n || c >= n) return; hl = [r, c]; draw(); const w = wrap.getBoundingClientRect();
      tip($('#heatTip'), wrap, e.clientX - w.left, e.clientY - w.top, `#${SPECS[r].num} ${SPECS[r].spec_name}<br>#${SPECS[c].num} ${SPECS[c].spec_name}<br>ARI ${D.ari[ai[r]][ai[c]].toFixed(3)}`); };
    cv.onmouseleave = () => { hl = null; draw(); tip($('#heatTip'), wrap); };
    cv.onclick = e => setFocus(at(e)[0], true);
  })();

  /* ================= VARIANCE (paper numbers) ================= */
  (function variance() {
    const VD = { cb: [['resolution', 80, 57, 91], ['k', 10, 2, 25], ['normalization', 1, 0, 7], ['HVG method', 0, 0, 4], ['residual', 7, 1, 10]],
      ct: [['resolution', 73, 47, 87], ['k', 10, 1, 27], ['normalization', 6, 0, 21], ['HVG method', 1, 0, 6], ['residual', 10, 1, 15]],
      fb: [['resolution', 81, 79, 82], ['k', 10, 9, 11], ['normalization', 1, 0, 1], ['HVG method', 0, 0, 0], ['residual', 6, 6, 7]],
      ft: [['resolution', 63, 60, 66], ['k', 8, 7, 10], ['normalization', 1, 1, 2], ['HVG method', 6, 5, 8], ['residual', 20, 19, 22]] };
    const svg = $('#varSvg'), L = 110, W = 520, R = 40, rh = 42, top = 12, xp = v => L + v / 100 * (W - L - R);
    [0, 25, 50, 75, 100].forEach(v => { S('line', { x1: xp(v), x2: xp(v), y1: top, y2: top + 5 * rh, stroke: RULE }, svg); T(v + '%', { x: xp(v), y: top + 5 * rh + 16, 'text-anchor': 'middle' }, svg); });
    const els = VD.cb.map((r, i) => { const y = top + i * rh + 10; T(r[0], { x: L - 8, y: y + 13, 'text-anchor': 'end', class: i === 0 ? 'hi' : '' }, svg);
      return { bar: S('rect', { x: L, y, width: 0, height: 18, fill: i === 0 ? '#ff5a36' : i === 4 ? '#4a4741' : '#8a857c' }, svg),
        ci: S('line', { y1: y + 9, y2: y + 9, stroke: INK, 'stroke-width': 1.5 }, svg), lab: T('', { y: y + 13, class: 'hi' }, svg) }; });
    let cur = VD.cb.map(() => [0, 0, 0]);
    const go = d => { const from = cur.map(a => a.slice()), to = VD[d].map(r => r.slice(1));
      tween(700, k => els.forEach((e, i) => { const v = from[i].map((a, j) => a + (to[i][j] - a) * k); cur[i] = v;
        e.bar.setAttribute('width', xp(v[0]) - L); e.ci.setAttribute('x1', xp(v[1])); e.ci.setAttribute('x2', xp(v[2]));
        e.lab.setAttribute('x', Math.max(xp(v[0]), xp(v[2])) + 6); e.lab.textContent = Math.round(v[0]) + '%'; })); };
    svg._show = () => go('cb'); seg('#varSeg', 'd', go);
  })();

  /* ================= REGIONS ================= */
  (function regions() {
    const svg = $('#regionSvg'), L = 180, W = 520, R = 16, rh = 24, top = 10, lo = .2, hi = 1, xp = v => L + (v - lo) / (hi - lo) * (W - L - R), n = D.regions.length;
    for (let v = .2; v <= 1.001; v += .2) { S('line', { x1: xp(v), x2: xp(v), y1: top, y2: top + n * rh, stroke: RULE }, svg); T(v.toFixed(1), { x: xp(v), y: top + n * rh + 16, 'text-anchor': 'middle' }, svg); }
    T('mean S³', { x: W - R, y: top + n * rh + 32, 'text-anchor': 'end' }, svg);
    D.regions.forEach((r, i) => { const y = top + i * rh + rh / 2, ci = D.regionCI[r.region] || [r.mean, r.mean], sig = r.p < .05, c = css(cmap(r.mean));
      T(r.region.replace(/_/g, ' '), { x: L - 10, y: y + 4, 'text-anchor': 'end', class: sig ? 'hi' : '' }, svg);
      S('line', { x1: xp(ci[0]), x2: xp(ci[1]), y1: y, y2: y, stroke: c, 'stroke-width': 2 }, svg);
      const d = S('circle', { cx: xp(r.mean), cy: y, r: 5, fill: sig ? c : '#0d0c0b', stroke: c, 'stroke-width': 1.5 }, svg);
      S('title', {}, d).textContent = `${r.region}: mean S³ ${r.mean.toFixed(3)}, permutation p = ${r.p.toFixed(3)}, ${r.n} spots`; });
  })();

  /* ================= GENES ================= */
  (function genes() {
    const G = D.genes, svg = $('#geneHist'), B = 30, cnt = new Array(B + 1).fill(0); G.forEach(([, s]) => cnt[Math.round(s * B)]++);
    const W = 520, H = 220, L = 10, top = 26, bot = 26, mx = Math.sqrt(Math.max(...cnt)), bw = (W - L - 10) / (B + 1), yp = c => H - bot - Math.sqrt(c) / mx * (H - top - bot);
    cnt.forEach((c, k) => { const r = S('rect', { x: L + k * bw + 1, y: yp(c), width: bw - 2, height: H - bot - yp(c), fill: k / B > .8 ? '#ece7dc' : k / B >= .5 ? '#8a857c' : '#4a4741' }, svg); S('title', {}, r).textContent = `selected in ${k}/30 pipelines: ${c} genes`; });
    [0, .5, .8, 1].forEach(v => T(v, { x: L + v * B * bw + bw / 2, y: H - 8, 'text-anchor': 'middle' }, svg));
    T('per-gene S³ (√ of gene count)', { x: L, y: 10 }, svg);
    const mk = S('g', { opacity: 0 }, svg), ml = S('line', { y1: top - 4, y2: H - bot, stroke: '#ff5a36', 'stroke-width': 2 }, mk), mt = T('', { y: top - 8, 'text-anchor': 'middle', class: 'hi' }, mk);
    const show = (n, s) => { const x = L + s * B * bw + bw / 2; ml.setAttribute('x1', x); ml.setAttribute('x2', x); mt.setAttribute('x', Math.min(W - 60, Math.max(60, x))); mt.textContent = `${n}: ${Math.round(s * 30)}/30 pipelines`; mk.setAttribute('opacity', 1); };
    const res = $('#geneResults'), q = $('#geneQ');
    function search(v, exact) { v = v.trim().toLowerCase(); if (!v) { res.innerHTML = ''; return; }
      const hits = G.filter(([n]) => n.toLowerCase().startsWith(v)).sort((a, b) => a[0].length - b[0].length).slice(0, 6);
      res.innerHTML = hits.length ? hits.map(([n, s]) => `<div class="gres" data-n="${n}" data-s="${s}"><span>${n}</span><div class="bar1"><i style="width:${s * 100}%;background:${s > .8 ? '#ece7dc' : s >= .5 ? '#8a857c' : '#ff5a36'}"></i></div><span style="text-align:right">${Math.round(s * 30)}/30</span></div>`).join('')
        : '<p class="note">Not among the ~7.4k genes tested.</p>';
      $$('#geneResults .gres').forEach(r => r.onclick = () => { $$('#geneResults .gres').forEach(x => x.classList.remove('on')); r.classList.add('on'); show(r.dataset.n, +r.dataset.s); });
      if (hits[0] && (exact || hits[0][0].toLowerCase() === v)) { show(hits[0][0], hits[0][1]); res.querySelector('.gres').classList.add('on'); } }
    q.oninput = () => search(q.value); q.value = 'Hpca'; search('Hpca', true);
  })();

  /* ================= DOWNSTREAM ================= */
  (function ds() {
    const svg = $('#dsSvg'), W = 520, H = 360, L = 56, R = 16, top = 34, B = 44, ax = [.885, .945], ay = [.08, .17];
    const xp = v => L + (v - ax[0]) / (ax[1] - ax[0]) * (W - L - R), yp = v => top + (v - ay[0]) / (ay[1] - ay[0]) * (H - top - B);
    for (let v = .89; v <= .941; v += .01) { S('line', { x1: xp(v), x2: xp(v), y1: top, y2: H - B, stroke: RULE }, svg); T(v.toFixed(2), { x: xp(v), y: H - B + 16, 'text-anchor': 'middle' }, svg); }
    for (let v = .08; v <= .171; v += .02) { S('line', { x1: L, x2: W - R, y1: yp(v), y2: yp(v), stroke: RULE }, svg); T(v.toFixed(2), { x: L - 8, y: yp(v) + 4, 'text-anchor': 'end' }, svg); }
    T('accuracy →', { x: W - R, y: H - 8, 'text-anchor': 'end' }, svg); T('Brier score ↓ (lower is better)', { x: L, y: top - 10 }, svg);
    const wrap = svg.parentNode;
    SPECS.forEach((s, i) => { const c = S('circle', { cx: xp(+s.accuracy), cy: yp(+s.brier), r: 2.5 + s.n_domains * .33, fill: RESCOL[s.resolution], 'fill-opacity': .85, stroke: '#0d0c0b', style: 'cursor:pointer' }, svg);
      c.onmouseenter = e => { c.setAttribute('stroke', INK); const r = wrap.getBoundingClientRect(); tip($('#dsTip'), wrap, e.clientX - r.left, e.clientY - r.top, `#${s.num} ${s.spec_name}<br>acc ${(+s.accuracy).toFixed(3)} · Brier ${(+s.brier).toFixed(3)}<br>${s.n_domains} domains · res ${s.resolution}`); };
      c.onmouseleave = () => { c.setAttribute('stroke', '#0d0c0b'); tip($('#dsTip'), wrap); }; c.onclick = () => setFocus(i, true); });
  })();

  /* ================= PATHOLOGY ================= */
  (function path() {
    const svg = $('#pathSvg'), pc = D.pathology.per_category_mean_s3, cats = Object.entries(pc).sort((a, b) => b[1] - a[1]);
    const W = 520, L = 150, R = 50, top = 6, rh = 48, lo = .6, hi = .9, xp = v => L + (v - lo) / (hi - lo) * (W - L - R);
    [.6, .7, .8, .9].forEach(v => { S('line', { x1: xp(v), x2: xp(v), y1: top, y2: top + cats.length * rh, stroke: RULE }, svg); T(v.toFixed(1), { x: xp(v), y: top + cats.length * rh + 16, 'text-anchor': 'middle' }, svg); });
    const bars = cats.map(([c, v], i) => { const y = top + i * rh + 12, m = /Surrounding/.test(c);
      T(c, { x: L - 10, y: y + 14, 'text-anchor': 'end', class: m ? 'hi' : '' }, svg);
      return { r: S('rect', { x: L, y, width: 0, height: 20, fill: m ? '#ff5a36' : '#8a857c' }, svg), t: T(v.toFixed(2), { x: L + 6, y: y + 14, class: 'hi' }, svg), v }; });
    T('mean S³ (axis starts at 0.6)', { x: W - R, y: top + cats.length * rh + 32, 'text-anchor': 'end' }, svg);
    svg._show = () => tween(900, k => bars.forEach(b => { const w = (xp(b.v) - L) * k; b.r.setAttribute('width', w); b.t.setAttribute('x', L + w + 6); }));
  })();

  /* ================= CONSENSUS ================= */
  (function cons() {
    const svg = $('#consSvg'), W = 520, H = 320, L = 46, R = 110, top = 16, B = 40, ks = D.consensusRec.map(r => r.k), k0 = Math.min(...ks), k1 = Math.max(...ks), y0 = .5, y1 = .82;
    const xp = k => L + (k - k0) / (k1 - k0) * (W - L - R), yp = v => top + (1 - (v - y0) / (y1 - y0)) * (H - top - B);
    S('rect', { x: L, width: W - L - R, y: yp(.77), height: yp(.55) - yp(.77), fill: '#ffffff08' }, svg);
    for (let v = .5; v <= .81; v += .05) { S('line', { x1: L, x2: W - R, y1: yp(v), y2: yp(v), stroke: RULE }, svg); T(v.toFixed(2), { x: L - 8, y: yp(v) + 4, 'text-anchor': 'end' }, svg); }
    for (let k = k0; k <= k1; k++) T(k, { x: xp(k), y: H - B + 16, 'text-anchor': 'middle' }, svg);
    T('consensus clusters', { x: (L + W - R) / 2, y: H - 6, 'text-anchor': 'middle' }, svg);
    [['best single', .77], ['median single', .67], ['worst single', .55]].forEach(([l, v]) => { S('line', { x1: L, x2: W - R, y1: yp(v), y2: yp(v), stroke: MUT, 'stroke-dasharray': '3 4' }, svg); T(`${l} ${v.toFixed(2)}`, { x: W - R + 6, y: yp(v) + 4 }, svg); });
    const by = {}; D.consensusRec.forEach(r => (by[r.linkage] = by[r.linkage] || []).push(r));
    const LC = { average: '#ff5a36', complete: '#e8a33d' };
    Object.entries(by).forEach(([lk, a], n) => { a.sort((p, q) => p.k - q.k); const c = LC[lk] || INK;
      S('path', { d: a.map((r, i) => (i ? 'L' : 'M') + xp(r.k) + ' ' + yp(r.ari)).join(''), fill: 'none', stroke: c, 'stroke-width': 2 }, svg);
      a.forEach(r => S('circle', { cx: xp(r.k), cy: yp(r.ari), r: 3, fill: c }, svg)); T(lk + ' linkage', { x: L + 8, y: top + 12 + n * 15, fill: c, style: `fill:${c}` }, svg); });
    S('circle', { cx: xp(15), cy: yp(.780), r: 8, fill: 'none', stroke: INK }, svg); T('silhouette pick', { x: xp(15), y: yp(.780) - 13, 'text-anchor': 'middle', class: 'hi' }, svg);
  })();

  /* ================= PREDICTION ================= */
  (function frag() {
    const svg = $('#fragSvg'), it = [['random 5-fold CV', .75, .722, .777], ['spatial blocks', .70, .665, .732], ['blocks + buffer', .68, .647, .718]];
    const W = 520, L = 140, R = 40, top = 8, rh = 46, lo = .4, hi = .85, xp = v => L + (v - lo) / (hi - lo) * (W - L - R);
    [.4, .5, .6, .7, .8].forEach(v => { S('line', { x1: xp(v), x2: xp(v), y1: top, y2: top + it.length * rh, stroke: v === .5 ? MUT : RULE, 'stroke-dasharray': v === .5 ? '3 4' : '' }, svg); T(v.toFixed(1), { x: xp(v), y: top + it.length * rh + 16, 'text-anchor': 'middle' }, svg); });
    T('ROC AUC (0.5 = chance)', { x: W - R, y: top + it.length * rh + 32, 'text-anchor': 'end' }, svg);
    const els = it.map(([l, v, a, b], i) => { const y = top + i * rh + 14; T(l, { x: L - 10, y: y + 13, 'text-anchor': 'end', class: i === 0 ? 'hi' : '' }, svg);
      return { r: S('rect', { x: xp(lo), y, height: 18, width: 0, fill: i === 0 ? '#ff5a36' : '#8a857c' }, svg), c: S('line', { x1: xp(a), x2: xp(b), y1: y + 9, y2: y + 9, stroke: INK, 'stroke-width': 1.5, opacity: 0 }, svg), t: T(v.toFixed(2), { x: xp(b) + 6, y: y + 13, class: 'hi', opacity: 0 }, svg), v }; });
    svg._show = () => tween(900, k => els.forEach(e => { e.r.setAttribute('width', (xp(e.v) - xp(lo)) * k); e.c.setAttribute('opacity', k); e.t.setAttribute('opacity', k); }));
  })();

  /* ================= page behaviour ================= */
  setFocus(st.focus); thrInfo(); pickStep();
  const io = new IntersectionObserver(es => es.forEach(e => { if (!e.isIntersecting) return; e.target.classList.add('in');
    e.target.querySelectorAll('svg').forEach(s => { if (s._show && !s._shown) { s._shown = 1; s._show(); } }); io.unobserve(e.target); }), { rootMargin: '0px 0px -10% 0px' });
  $$('.fig, .panel, .numbers > div, .abstract, .gallery figure').forEach(el => { el.classList.add('reveal'); io.observe(el); });
  $$('#tumor .fig, #exploratory .fig, #brain .fig').forEach(el => el.querySelectorAll('svg').forEach(s => { if (s._show) io.observe(el); }));
  const links = $$('.bar nav a'), secs = links.map(a => $(a.getAttribute('href')));
  addEventListener('scroll', () => { const h = document.documentElement; $('#progress').style.width = (h.scrollTop / (h.scrollHeight - h.clientHeight) * 100) + '%';
    let c = -1; secs.forEach((s, i) => { if (s && s.getBoundingClientRect().top < 120) c = i; }); links.forEach((a, i) => a.classList.toggle('on', i === c)); }, { passive: true });
  const lb = $('#lightbox');
  $$('[data-zoom]').forEach(img => img.onclick = () => { lb.querySelector('img').src = img.src; lb.hidden = false; });
  lb.onclick = () => lb.hidden = true; addEventListener('keydown', e => { if (e.key === 'Escape') lb.hidden = true; });
  $$('[data-copy]').forEach(b => b.onclick = () => { navigator.clipboard && navigator.clipboard.writeText($('#' + b.dataset.copy).textContent); b.textContent = 'copied'; setTimeout(() => b.textContent = 'copy', 1200); });
  
})();
