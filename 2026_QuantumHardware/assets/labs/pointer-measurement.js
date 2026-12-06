/* pointer-measurement: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['pointer-measurement'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // Module 29's lab, redesigned 2026-12-02: a meter with a spread reads one qubit, weakly or strongly.
  // The model is the Gaussian-pointer panel (m29-der-gaussian-pointer). The qubit, the system, starts in
  //   |psi> = cos(theta/2)|0> + e^{i phi} sin(theta/2)|1>,  Bloch vector (sin theta cos phi, sin theta sin phi, cos theta).
  // It is coupled at once through H = -lambda sigma_z z to a meter whose momentum amplitude is a Gaussian of spread sigma,
  // with hbar = 1: |0> kicks the meter's momentum by +p_0, |1> by -p_0. Momenta in units of sigma: the kick over the
  // spread is d = p_0/sigma and the reading is r = p/sigma.
  //   reading density         P(r) = cos^2(theta/2) G(r - d) + sin^2(theta/2) G(r + d),  G(u) = exp(-u^2/2)/sqrt(2 pi)
  //   state after reading r   amplitudes cos(theta/2) and e^{i phi} sin(theta/2) e^{-x}, x = d r (panel rows (d), (e)),
  //                           so m_z(r) = tanh(x + a), a = artanh(cos theta), the transverse length is 1/cosh(x + a)
  //                           and the azimuth stays phi (rows (g), (i)); at theta = 0 and 180 degrees nothing moves
  //   unrecorded average      m_z unchanged, transverse components times C = exp(-d^2/2) (the panel's closing display)
  //   distinguishability      D = 1 - 2 P_err = erf(d/sqrt 2), P_err = erfc(d/sqrt 2)/2 (the panel's closing display)
  // The draw button: reading j (j = 1, 2, ...) is r_j = (u_j < cos^2(theta/2) ? d : -d) + z_j from one fixed list of
  // uniform numbers u_j and Gaussian numbers z_j, so a given j always uses the same two random numbers. Each draw is a
  // fresh qubit prepared in the state of the knobs and read once. The list: mulberry32 seeded with SEED, each draw the
  // unsigned 32-bit output divided by 2^32; the first MAX_DRAWS draws are u_1..u_MAX, the next MAX_DRAWS form Box-Muller
  // pairs, u1 = 1 - draw first and u2 = draw second, z = sqrt(-2 ln u1) cos(2 pi u2) and sqrt(-2 ln u1) sin(2 pi u2).
  // Pure arithmetic: no DOM, no storage, no clock and no hidden randomness.

  const MINUS = '−';
  const SEED = 20261202;
  const UINT32 = 4294967296;
  const MAX_DRAWS = 1000;
  const MANY = 100;                         // the second draw button draws this many

  // Frames and grids
  const READING_FRAME = [-8, 8];
  const DENSITY_FRAME = [0, 0.6];
  const BLOCH_FRAME = [-1.3, 1.3];
  const STRENGTH_FRAME = [0, 5];
  const CURVE_POINTS = 641;                 // readings every 0.025 across the frame
  const STRENGTH_POINTS = 501;              // strengths every 0.01
  const CIRCLE_POINTS = 181;
  const BIN_WIDTH = 0.5;
  const BINS = 32;

  // Controls: ranges, steps and defaults
  const THETA = Object.freeze({ range: Object.freeze([0, 180]), step: 5, default: 60, name: 'Polar angle' });
  const PHI = Object.freeze({ range: Object.freeze([0, 360]), step: 5, default: 0, name: 'Azimuth' });
  const D = Object.freeze({ range: Object.freeze([0.1, 5]), step: 0.1, default: 1, name: 'Kick over spread' });
  const GRIDS = Object.freeze({ theta: THETA, phi: PHI, d: D });
  const IDS = Object.freeze(['theta', 'phi', 'd']);
  const DEFAULTS = Object.freeze({ theta: THETA.default, phi: PHI.default, d: D.default });
  const GRID_TOLERANCE = 1e-9;

  // The regime notes: weak up to d = 0.5, strong from d = 3 (in tenths of d)
  const WEAK_MAX_TENTHS = 5;
  const STRONG_MIN_TENTHS = 30;
  const NOTES = Object.freeze({
    none: 'Press Draw a reading. Each press prepares a fresh qubit in the state set by the knobs, lets it kick the meter once and reads the meter.',
    weak: 'Weak meter: the two Gaussians overlap almost completely, so one reading tells little about the qubit and tips its state only a little.',
    strong: 'Strong meter: the two Gaussians barely overlap, so the sign of a reading tells the qubit\'s state almost surely, and the reading leaves the qubit close to $|0\\rangle$ or $|1\\rangle$.',
    eigenstate: 'The qubit starts in $|0\\rangle$ or $|1\\rangle$, a state of definite $\\hat\\sigma_z$: one Gaussian is missing, and no reading moves the state.'
  });
  const NOTE_ORDER = Object.freeze(['none', 'weak', 'strong', 'eigenstate']);

  const READOUTS = Object.freeze([
    ['reading', 'Latest reading $r=p/\\sigma$'],
    ['count', 'Readings drawn'],
    ['mz', 'After it: $m_z$'],
    ['mperp', 'After it: transverse length'],
    ['dist', 'Distinguishability $1-2P_{\\text{err}}$'],
    ['coh', 'Coherence left $e^{-d^2/2}$']
  ].map(Object.freeze));

  // -------------------------------------------------------------------------- parameters
  function finite(value, name) {
    if (typeof value !== 'number' || !Number.isFinite(value)) throw new TypeError(`${name} must be a finite number`);
  }
  // The integer k with value = k step, within GRID_TOLERANCE of a step and inside the range
  function gridIndex(value, id) {
    const g = GRIDS[id];
    finite(value, g.name);
    const k = Math.round(value / g.step);
    if (Math.abs(value - k * g.step) > GRID_TOLERANCE * g.step) throw new RangeError(`${g.name} must lie on its grid of ${g.step}, not ${value}`);
    if (k < Math.round(g.range[0] / g.step) || k > Math.round(g.range[1] / g.step)) throw new RangeError(`${g.name} must lie from ${g.range[0]} to ${g.range[1]}, not ${value}`);
    return k + 0;
  }
  function parameters(params) {
    if (params === null || typeof params !== 'object') throw new TypeError('parameters must be an object');
    for (const key of Object.keys(params)) if (!Object.hasOwn(DEFAULTS, key)) throw new RangeError(`Unknown parameter ${key}`);
    const p = { ...DEFAULTS, ...params };
    const j = gridIndex(p.theta, 'theta'), q = gridIndex(p.phi, 'phi'), kd = gridIndex(p.d, 'd');
    return { values: { theta: j * THETA.step, phi: q * PHI.step, d: kd / 10 }, j, q, kd };
  }
  function checkCount(n) {
    if (!Number.isInteger(n) || n < 0 || n > MAX_DRAWS) throw new RangeError(`the number of readings must be an integer from 0 to ${MAX_DRAWS}, not ${n}`);
    return n;
  }

  // -------------------------------------------------------------------------- the fixed random numbers
  function mulberry32(state) {
    let a = state >>> 0;
    return function draw() {
      a = (a + 0x6D2B79F5) | 0;
      let t = Math.imul(a ^ (a >>> 15), 1 | a);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
      return ((t ^ (t >>> 14)) >>> 0) / UINT32;
    };
  }
  function buildList() {
    const draw = mulberry32(SEED), U = new Float64Array(MAX_DRAWS), Z = new Float64Array(MAX_DRAWS), TWO_PI = 2 * Math.PI;
    for (let j = 0; j < MAX_DRAWS; j++) U[j] = draw();
    for (let k = 0; k < MAX_DRAWS / 2; k++) {
      const u1 = 1 - draw(), u2 = draw(), R = Math.sqrt(-2 * Math.log(u1));
      Z[2 * k] = R * Math.cos(TWO_PI * u2);
      Z[2 * k + 1] = R * Math.sin(TWO_PI * u2);
    }
    return { U, Z };
  }
  const LIST = buildList();
  // Copies of the first n uniform and Gaussian numbers
  function randomNumbers(n = MAX_DRAWS) {
    checkCount(n);
    return { u: Array.from(LIST.U.subarray(0, n)), z: Array.from(LIST.Z.subarray(0, n)) };
  }

  // -------------------------------------------------------------------------- closed forms
  // cos and sin of an angle in degrees, exact at multiples of 90
  function trig(deg) {
    finite(deg, 'angle');
    const m = ((deg % 360) + 360) % 360;
    if (m === 0) return { c: 1, s: 0 };
    if (m === 90) return { c: 0, s: 1 };
    if (m === 180) return { c: -1, s: 0 };
    if (m === 270) return { c: 0, s: -1 };
    const t = m * Math.PI / 180;
    return { c: Math.cos(t), s: Math.sin(t) };
  }
  // The populations cos^2(theta/2) = (1 + cos theta)/2 and sin^2(theta/2)
  function populations(thetaDeg) {
    const { c } = trig(thetaDeg);
    return { up: (1 + c) / 2, down: (1 - c) / 2 };
  }
  function initialVector(thetaDeg, phiDeg) {
    const t = trig(thetaDeg), f = trig(phiDeg);
    return { mx: t.s * f.c, my: t.s * f.s, mz: t.c };
  }

  // erfc(x): the series of erf below 2 and the continued fraction from 2 up (modified Lentz)
  function erfc(x) {
    finite(x, 'erfc argument');
    if (x < 0) return 2 - erfc(-x);
    if (x < 2) {
      let term = x, sum = x;
      for (let n = 1; n < 200; n++) {
        term *= 2 * x * x / (2 * n + 1);
        sum += term;
        if (term <= 1e-17 * sum) break;
      }
      return 1 - 2 / Math.sqrt(Math.PI) * Math.exp(-x * x) * sum;
    }
    const TINY = 1e-300;
    let f = x, C = x, Dl = 0;
    for (let n = 1; n < 500; n++) {
      const a = n / 2;
      Dl = x + a * Dl; Dl = 1 / (Math.abs(Dl) < TINY ? TINY : Dl);
      C = x + a / C; if (Math.abs(C) < TINY) C = TINY;
      const delta = C * Dl;
      f *= delta;
      if (Math.abs(delta - 1) < 1e-16) break;
    }
    return Math.exp(-x * x) / Math.sqrt(Math.PI) / f;
  }
  const gauss = u => Math.exp(-u * u / 2) / Math.sqrt(2 * Math.PI);
  const signError = d => 0.5 * erfc(d / Math.SQRT2);
  const distinguishability = d => 1 - 2 * signError(d);
  const coherence = d => Math.exp(-d * d / 2);
  function density(r, d, thetaDeg) {
    const w = populations(thetaDeg);
    return w.up * gauss(r - d) + w.down * gauss(r + d);
  }
  // The state a reading r leaves: pure, with the azimuth unchanged
  function conditional(r, d, thetaDeg, phiDeg) {
    finite(r, 'reading'); finite(d, 'Kick over spread');
    const t = trig(thetaDeg), f = trig(phiDeg);
    if (t.s === 0) return { mx: 0, my: 0, mz: t.c, mperp: 0 };
    const y = d * r + Math.atanh(t.c), mperp = 1 / Math.cosh(y);
    return { mx: mperp * f.c, my: mperp * f.s, mz: Math.tanh(y), mperp };
  }
  // The average state when the reading is not recorded
  function unrecorded(d, thetaDeg, phiDeg) {
    const v = initialVector(thetaDeg, phiDeg), C = coherence(d);
    return { mx: v.mx * C, my: v.my * C, mz: v.mz };
  }

  // -------------------------------------------------------------------------- readings
  // Readings 1..n at d and theta, from the fixed list, with their histogram: bins of BIN_WIDTH on the reading frame,
  // a reading outside the frame counted in the end bin, heights count/(n BIN_WIDTH)
  function readings(d, thetaDeg, n) {
    checkCount(n);
    const w0 = populations(thetaDeg).up, values = new Array(n), counts = new Array(BINS).fill(0);
    let positive = 0;
    for (let j = 0; j < n; j++) {
      const r = (LIST.U[j] < w0 ? d : -d) + LIST.Z[j];
      values[j] = r;
      counts[Math.min(BINS - 1, Math.max(0, Math.floor((r - READING_FRAME[0]) / BIN_WIDTH)))]++;
      if (r > 0) positive++;
    }
    return { n, values, counts, heights: counts.map(k => (n ? k / (n * BIN_WIDTH) : 0)), positive };
  }

  // -------------------------------------------------------------------------- formatting
  function formatDecimals(value, digits = 3) {
    if (!Number.isFinite(value)) throw new RangeError('formatDecimals needs a finite value');
    const s = Math.abs(value).toFixed(digits);
    return Number(s) === 0 || value >= 0 ? s : MINUS + s;
  }
  // Four significant figures; a power of ten in TeX below 1e-3
  function formatSmall(value) {
    if (!Number.isFinite(value)) throw new RangeError('formatSmall needs a finite value');
    if (value === 0) return '0';
    if (Math.abs(value) < 1e-3) {
      const [mantissa, exponent] = Math.abs(value).toExponential(3).split('e'), p = Number(exponent);
      return `$${value < 0 ? MINUS : ''}${mantissa}\\times10^{${p < 0 ? MINUS : ''}${Math.abs(p)}}$`;
    }
    const s = Math.abs(value).toPrecision(4);
    return value < 0 ? MINUS + s : s;
  }

  function notes(kd, j, n) {
    const on = { none: n === 0, weak: kd <= WEAK_MAX_TENTHS, strong: kd >= STRONG_MIN_TENTHS, eigenstate: j === 0 || j === THETA.range[1] / THETA.step };
    return NOTE_ORDER.filter(id => on[id]);
  }

  // -------------------------------------------------------------------------- one update
  function compute(params = {}, n = 0) {
    const p = parameters(params), { theta, phi, d } = p.values;
    checkCount(n);
    const w = populations(theta), sample = readings(d, theta, n);
    const latest = n ? sample.values[n - 1] : null;
    const initial = initialVector(theta, phi);
    const after = latest === null ? { ...initial, mperp: Math.hypot(initial.mx, initial.my) } : conditional(latest, d, theta, phi);
    const average = unrecorded(d, theta, phi);
    const Dv = distinguishability(d), Cv = coherence(d);

    const [r0, r1] = READING_FRAME, total = [], up = [], down = [];
    for (let i = 0; i < CURVE_POINTS; i++) {
      const x = r0 + (r1 - r0) * i / (CURVE_POINTS - 1), a = w.up * gauss(x - d), b = w.down * gauss(x + d);
      total.push([x, a + b]); up.push([x, a]); down.push([x, b]);
    }
    const histogram = [];
    if (n) sample.heights.forEach((h, k) => {
      const x0 = r0 + k * BIN_WIDTH, x1 = x0 + BIN_WIDTH, y = Math.min(h, DENSITY_FRAME[1]);
      histogram.push([x0, y], [x1, y]);
    });
    const circle = [];
    for (let i = 0; i < CIRCLE_POINTS; i++) { const t = 2 * Math.PI * i / (CIRCLE_POINTS - 1); circle.push([Math.cos(t), Math.sin(t)]); }
    const strength = [], coh = [];
    for (let i = 0; i < STRENGTH_POINTS; i++) {
      const s = STRENGTH_FRAME[0] + (STRENGTH_FRAME[1] - STRENGTH_FRAME[0]) * i / (STRENGTH_POINTS - 1);
      strength.push([s, distinguishability(s)]); coh.push([s, coherence(s)]);
    }
    const values = { reading: latest, count: n, mz: after.mz, mperp: after.mperp, dist: Dv, coh: Cv, positive: sample.positive };
    const strings = {
      reading: latest === null ? 'none yet' : formatDecimals(latest, 3), count: String(n),
      mz: formatDecimals(after.mz, 3), mperp: formatDecimals(after.mperp, 3), dist: formatSmall(Dv), coh: formatSmall(Cv)
    };
    const noteIds = notes(p.kd, p.j, n);
    return {
      params: p.values, kd: p.kd, j: p.j, q: p.q, n, latest, initial, after, average, values,
      readouts: READOUTS.map(([id, label]) => ({ id, label, value: strings[id] })),
      notes: noteIds, note: noteIds.map(id => NOTES[id]).join(' '),
      sample,
      plots: {
        density: { total, up, down, histogram, latest },
        bloch: { circle, initial, after, average },
        tradeoff: { distinguishability: strength, coherence: coh, at: { d, D: Dv, C: Cv } }
      }
    };
  }

  return {
    MINUS, SEED, UINT32, MAX_DRAWS, MANY, READING_FRAME, DENSITY_FRAME, BLOCH_FRAME, STRENGTH_FRAME, CURVE_POINTS,
    STRENGTH_POINTS, CIRCLE_POINTS, BIN_WIDTH, BINS, THETA, PHI, D, IDS, DEFAULTS, GRID_TOLERANCE,
    WEAK_MAX_TENTHS, STRONG_MIN_TENTHS, NOTES, NOTE_ORDER, READOUTS,
    parameters, gridIndex, checkCount, mulberry32, randomNumbers, trig, populations, initialVector, erfc, gauss,
    signError, distinguishability, coherence, density, conditional, unrecorded, readings, formatDecimals, formatSmall,
    notes, compute
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // The view of the redesigned pointer lab (2026-12-02). Four SDK plots: the pointer readings (the predicted density,
  // its two parts and a histogram of the readings drawn so far, with the latest reading marked), the Bloch vector in the
  // x-z plane and in the x-y plane (before, after the latest reading, and the average when readings are not recorded),
  // and the information and disturbance curves against the kick over the spread, with this meter's value marked.
  // Three buttons draw readings: one, a hundred more, or none (start over). The number of readings drawn lives in the
  // view, not in the lab state, so a reload starts with none. Line styles: solid, dashed 6 4, dotted 2 3, dash-dot
  // 8 3 2 3 and long dashes 12 5; every legend entry carries a sample of its line, so color never carries meaning alone.

  const MINUS = '−';
  const SVG_NS = 'http://www.w3.org/2000/svg';
  const STYLE = Object.freeze({ solid: null, dashed: '6 4', dotted: '2 3', dashDot: '8 3 2 3', long: '12 5' });
  const CELL_GAP = 16;
  const HEAD_FRACTION = 0.14;     // the solid head piece of a vector, as a fraction of its length

  function vectorSeries(id, label, role, dash, x, y) {
    const len = Math.hypot(x, y), shaft = { id, label, role, kind: 'line', width: 2, points: [[0, 0], [x, y]] };
    if (dash) shaft.dash = dash;
    const out = [shaft];
    if (len > 0.02) {
      const f = 1 - HEAD_FRACTION;
      out.push({ id: id + '-head', legend: false, role, kind: 'arrows', width: 2, head: 8, points: [[f * x, f * y, x, y]] });
    }
    return out;
  }

  StudyLab.register('pointer-measurement', function mount(root, ctx) {
    const model = ctx.model, doc = root.ownerDocument || document;
    const make = (tag, parent, className, text) => {
      const e = doc.createElement(tag);
      if (className) e.className = className;
      if (text !== undefined) e.textContent = text;
      if (parent) parent.appendChild(e);
      return e;
    };
    const layout = ctx.layout(root);
    ctx.controls.fromCard(layout.controls);

    // The draw buttons, between the knobs and the presets
    const drawBox = make('div', null, 'lab-draw');
    Object.assign(drawBox.style, { display: 'flex', flexWrap: 'wrap', gap: '6px', margin: '0 0 22px', gridColumn: '1 / -1' });
    const drawTitle = make('span', drawBox, 'control-label', 'Readings');
    drawTitle.style.flexBasis = '100%';
    let n = 0;
    const one = ctx.controls.button(drawBox, { label: 'Draw a reading', onClick: () => { n = Math.min(model.MAX_DRAWS, n + 1); draw(); } });
    const many = ctx.controls.button(drawBox, { label: `Draw ${model.MANY} more`, onClick: () => { n = Math.min(model.MAX_DRAWS, n + model.MANY); draw(); } });
    const clear = ctx.controls.button(drawBox, { label: 'Clear readings', onClick: () => { n = 0; draw(); } });
    one.title = 'Prepare a fresh qubit in the state set by the knobs, let it kick the meter and read the meter once.';
    many.title = `Repeat that ${model.MANY} times.`;
    clear.title = 'Remove every reading drawn so far.';
    const presets = layout.controls.querySelector(':scope > .presets');
    if (presets) layout.controls.insertBefore(drawBox, presets); else layout.controls.appendChild(drawBox);

    // The plots: the readings and the trade-off on full rows, the two Bloch planes side by side when each gets 300 px
    const grid = make('div', layout.plots, 'lab-plot-row');
    Object.assign(grid.style, { display: 'flex', flexWrap: 'wrap', gap: `0 ${CELL_GAP}px`, alignItems: 'flex-start' });
    const cell = (half) => {
      const c = make('div', grid, 'lab-plot-cell');
      Object.assign(c.style, { flex: half ? `1 1 max(300px, calc(50% - ${CELL_GAP / 2}px))` : '1 1 100%', minWidth: '0' });
      return c;
    };
    const [R0, R1] = model.READING_FRAME, [B0, B1] = model.BLOCH_FRAME;
    const plots = {
      density: ctx.plot(cell(false), { title: 'Pointer readings', x: { label: 'reading r = p/σ', domain: [R0, R1] }, y: { label: 'density per unit of r', domain: model.DENSITY_FRAME } }),
      xz: ctx.plot(cell(true), { title: 'Bloch vector, x-z plane', aspect: 'equal', x: { label: 'm_x', domain: [B0, B1] }, y: { label: 'm_z', domain: [B0, B1] } }),
      xy: ctx.plot(cell(true), { title: 'Bloch vector, x-y plane', aspect: 'equal', x: { label: 'm_x', domain: [B0, B1] }, y: { label: 'm_y', domain: [B0, B1] } }),
      tradeoff: ctx.plot(cell(false), { title: 'Information and disturbance', x: { label: 'kick over spread d = p₀/σ', domain: model.STRENGTH_FRAME }, y: { label: 'fraction', domain: [0, 1.05] } })
    };

    // The legend under a plot: one entry per series that has a label, each with a sample of its line or marker
    function legend(plot, series) {
      const box = plot.svg.parentElement && plot.svg.parentElement.querySelector('.plot-legend');
      if (!box) return;
      box.replaceChildren();
      for (const s of series) {
        if (s.legend === false || !s.label) continue;
        const item = make('span', box, 'legend-item'), svg = doc.createElementNS(SVG_NS, 'svg');
        svg.setAttribute('viewBox', '0 0 30 10'); svg.setAttribute('aria-hidden', 'true'); svg.setAttribute('focusable', 'false');
        Object.assign(svg.style, { width: '30px', height: '10px', minWidth: '30px', flex: '0 0 30px' });
        const color = `var(--plot-${s.role})`;
        if (s.kind === 'scatter') {
          const c = doc.createElementNS(SVG_NS, 'circle');
          c.setAttribute('cx', '15'); c.setAttribute('cy', '5'); c.setAttribute('r', '3.5'); c.setAttribute('fill', color);
          svg.appendChild(c);
        } else {
          const line = doc.createElementNS(SVG_NS, 'path');
          line.setAttribute('d', 'M 0 5 H 30'); line.setAttribute('fill', 'none'); line.setAttribute('stroke', color);
          line.setAttribute('stroke-width', String(s.width || 2)); if (s.dash) line.setAttribute('stroke-dasharray', s.dash);
          svg.appendChild(line);
        }
        item.appendChild(svg);
        make('span', item, '', s.label);
      }
    }
    // Tick numerals with a true minus sign
    function minus(plot) {
      for (const t of plot.svg.querySelectorAll('.plot-axis text')) if (/^-\d/.test(t.textContent)) t.textContent = MINUS + t.textContent.slice(1);
    }
    function show(plot, series, annotations = []) { plot.update(series, annotations); legend(plot, series); minus(plot); }

    let destroyed = false, last = null;
    function draw() {
      if (destroyed) return;
      const r = model.compute(ctx.state.all(), n);
      last = r;
      const P = r.plots, top = model.DENSITY_FRAME[1];
      show(plots.density, [
        { id: 'histogram', label: `readings drawn (${r.n}), as a density`, role: 'reference', kind: 'line', width: 1.5, points: P.density.histogram },
        { id: 'total', label: 'predicted density P(r)', role: 'primary', kind: 'line', width: 2.5, points: P.density.total },
        { id: 'up', label: '|0⟩ part, area cos²(θ/2)', role: 'secondary', kind: 'line', width: 2, dash: STYLE.dashed, points: P.density.up },
        { id: 'down', label: '|1⟩ part, area sin²(θ/2)', role: 'tertiary', kind: 'line', width: 2, dash: STYLE.dotted, points: P.density.down },
        { id: 'latest', label: 'latest reading', role: 'accent', kind: 'line', width: 1.5, dash: STYLE.dashDot, points: P.density.latest === null ? [] : [[P.density.latest, 0], [P.density.latest, top]] }
      ]);
      const B = P.bloch, circle = { id: 'circle', label: 'unit circle: the pure states', role: 'reference', kind: 'line', width: 1, points: B.circle };
      const vectors = (a, b) => [circle,
        ...vectorSeries('before', 'before the reading', 'tertiary', STYLE.dotted, B.initial[a], B.initial[b]),
        ...vectorSeries('average', 'average, readings not recorded', 'secondary', STYLE.dashed, B.average[a], B.average[b]),
        ...vectorSeries('after', r.n ? 'after the latest reading' : 'after the latest reading (none yet)', 'primary', STYLE.solid, B.after[a], B.after[b])];
      show(plots.xz, vectors('mx', 'mz'), [{ type: 'label', x: 0.06, y: B1, text: '|0⟩' }, { type: 'label', x: 0.06, y: -1.03, text: '|1⟩' }]);
      show(plots.xy, vectors('mx', 'my'));
      const T = P.tradeoff, [S0, S1] = model.STRENGTH_FRAME;
      show(plots.tradeoff, [
        { id: 'limit', label: 'projective limit: 1 and 0', role: 'bound', kind: 'line', width: 1, dash: STYLE.long, points: [[S0, 1], [S1, 1]] },
        { id: 'distinguishability', label: 'distinguishability 1 − 2P_err = erf(d/√2)', role: 'primary', kind: 'line', width: 2.5, points: T.distinguishability },
        { id: 'coherence', label: 'coherence left exp(−d²/2)', role: 'secondary', kind: 'line', width: 2, dash: STYLE.dashed, points: T.coherence },
        { id: 'this-d', label: 'this meter', role: 'accent', kind: 'line', width: 1.5, dash: STYLE.dashDot, points: [[T.at.d, 0], [T.at.d, 1.05]] },
        { id: 'this-d-values', label: 'its two values', role: 'accent', kind: 'scatter', width: 3, points: [[T.at.d, T.at.D], [T.at.d, T.at.C]] }
      ]);
      ctx.readouts(layout.readouts, r.readouts);
      ctx.notes(layout.notes, r.note);
      one.disabled = many.disabled = r.n >= model.MAX_DRAWS;
      clear.disabled = r.n === 0;
    }
    layout.notes.setAttribute('role', 'status');
    layout.notes.setAttribute('aria-live', 'polite');
    const unsubscribe = ctx.state.onChange(draw);
    draw();
    return {
      destroy() { destroyed = true; unsubscribe(); last = null; },
      // For the checks
      plots, buttons: { one, many, clear }, get count() { return n; }, get last() { return last; }, vectorSeries
    };
  });
})();

}).call(window);
