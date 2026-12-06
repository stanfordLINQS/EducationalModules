/* position-force-quantum-limit: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else ((root.StudyLabModels = root.StudyLabModels || {})['position-force-quantum-limit'] = api);
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // The local, stationary noise budget of a coherent, resonant phase readout of a high-quality-factor mirror, in the
  // normalized units of the module's scaled-spectra and force-referral panels. Every quantity is a closed form:
  //   h(u) = 1/(1 + 4u^2), b_T = 2 n_th + 1,
  //   D = 1/(eta mu) + mu h + 2 b_T h            (units x_zpf^2/gamma_i),
  //   F = D/(2h) = 1/(2 eta mu h) + mu/2 + b_T   (units hbar m omega_m gamma_i),
  //   mu_* = 1/sqrt(eta h), D_* = 2 sqrt(h/eta) + 2 b_T h, F_* = 1/sqrt(eta h) + b_T,
  //   R/omega_m = mu q/4, D/q = S_xx omega_m/x_zpf^2, qF = S_FF/(hbar m omega_m^2).
  // No time trajectory, no integration and no random sampling.

  const IDS = Object.freeze(['strength', 'offset', 'efficiency', 'damping', 'occupation']);
  const RANGES = Object.freeze({
    strength: Object.freeze([0.01, 100]),
    offset: Object.freeze([-10, 10]),
    efficiency: Object.freeze([0.1, 1]),
    damping: Object.freeze([0.0005, 0.005]),
    occupation: Object.freeze([0, 10])
  });
  const DEFAULTS = Object.freeze({ strength: 0.5, offset: 2, efficiency: 1, damping: 0.002, occupation: 0.5 });
  const KAPPA_OVER_OMEGA = 100;                 // the fixed cavity linewidth, kappa/omega_m
  const LOCAL_LIMIT = 0.05;                     // the declared local domain |u| q <= 0.05
  // The strength knob: positions k = 0..200 at mu = 10^(-2 + k/50), one position a factor 10^0.02 (four decades)
  const STRENGTH_PER_DECADE = 50;
  const STRENGTH_POSITIONS = 200;
  const STRENGTH_STEP = Math.pow(10, 1 / STRENGTH_PER_DECADE);
  // The sampled curves: 401 strengths 0.01 decade apart in log10 mu, 801 offsets 0.025 apart (resonance at index 400)
  const STRENGTH_SAMPLES = 401;
  const OFFSET_SAMPLES = 801;
  const OFFSET_PER_UNIT = 40;
  // The fixed frames of the three plots (the drawing has none)
  const FRAMES = Object.freeze({
    strength: Object.freeze([0.01, 100]),
    offset: Object.freeze([-10, 10]),
    position: Object.freeze([1e-3, 1e4]),
    force: Object.freeze([1e-3, 1e6])
  });
  const PARTS = Object.freeze(['imprecision', 'backaction', 'bath']);

  function finite(v, id) {
    const n = Number(v);
    if (typeof v === 'boolean' || v === null || v === '' || !Number.isFinite(n)) throw new RangeError(`${id} must be a finite number`);
    return n;
  }
  // The inputs, checked: positive strength, damping and efficiency (at most 1), a nonnegative occupation and a finite
  // offset. Out-of-range values are rejected, never clamped into a different model. Missing keys take the defaults.
  function validate(params = {}) {
    const p = {};
    for (const id of IDS) p[id] = finite(params[id] === undefined ? DEFAULTS[id] : params[id], id);
    if (!(p.strength > 0)) throw new RangeError('strength must be positive');
    if (!(p.efficiency > 0 && p.efficiency <= 1)) throw new RangeError('efficiency must lie in (0, 1]');
    if (!(p.damping > 0)) throw new RangeError('damping must be positive');
    if (!(p.occupation >= 0)) throw new RangeError('occupation must be nonnegative');
    return p;
  }

  const response = u => 1 / (1 + 4 * u * u);
  const bathFactor = n => 2 * n + 1;
  // The normalized displacement contributions at strength mu and offset u
  function positionParts(mu, u, eta, n) {
    const h = response(u);
    const imprecision = 1 / (eta * mu), backaction = mu * h, bath = 2 * bathFactor(n) * h;
    return { imprecision, backaction, bath, total: imprecision + backaction + bath, h };
  }
  // The same contributions referred to force: each divided by 2h
  function forceParts(mu, u, eta, n) {
    const h = response(u);
    const imprecision = 1 / (2 * eta * mu * h), backaction = mu / 2, bath = bathFactor(n);
    return { imprecision, backaction, bath, total: imprecision + backaction + bath, h };
  }
  // The detector optimum at offset u: the strength that balances imprecision and back-action motion
  function optimum(u, eta, n) {
    const h = response(u), b = bathFactor(n), mu = 1 / Math.sqrt(eta * h);
    return { mu, position: 2 * Math.sqrt(h / eta) + 2 * b * h, force: 1 / Math.sqrt(eta * h) + b, detector: 2 * Math.sqrt(h / eta) };
  }

  // The knob: position k to strength, strength to the nearest position, and one multiplicative step from a value
  const strengthAt = k => Math.pow(10, -2 + Math.max(0, Math.min(STRENGTH_POSITIONS, Math.round(k))) / STRENGTH_PER_DECADE);
  const strengthPosition = mu => Math.max(0, Math.min(STRENGTH_POSITIONS, Math.round(STRENGTH_PER_DECADE * (Math.log10(mu) + 2))));
  function stepStrength(mu, direction) {
    const next = direction > 0 ? mu * STRENGTH_STEP : mu / STRENGTH_STEP;
    return Math.max(RANGES.strength[0], Math.min(RANGES.strength[1], next));
  }

  // The sample grids; the current strength and the optimum, and the selected offset, are inserted exactly
  const STRENGTH_GRID = Object.freeze(Array.from({ length: STRENGTH_SAMPLES }, (_, k) => Math.pow(10, -2 + 4 * k / (STRENGTH_SAMPLES - 1))));
  const OFFSET_GRID = Object.freeze(Array.from({ length: OFFSET_SAMPLES }, (_, k) => (k - (OFFSET_SAMPLES - 1) / 2) / OFFSET_PER_UNIT));
  function withPoints(grid, extra) {
    const out = grid.slice();
    for (const x of extra) if (!out.some(v => v === x)) out.push(x);
    return out.sort((a, b) => a - b);
  }

  // Four significant digits; scientific (as inline TeX) below 1e-3 and from 1e5
  function format4(v) {
    if (!Number.isFinite(v)) return 'none';
    if (v === 0) return '0';
    const a = Math.abs(v);
    if (a >= 1e-3 && a < 1e5) {
      const s = v.toPrecision(4);
      return /e/.test(s) ? format4sci(v) : s.replace('-', '−');
    }
    return format4sci(v);
  }
  function format4sci(v) {
    let e = Math.floor(Math.log10(Math.abs(v)));
    let m = (v / Math.pow(10, e)).toPrecision(4);
    if (Math.abs(Number(m)) >= 10) { e += 1; m = (v / Math.pow(10, e)).toPrecision(4); }
    return `$${m}\\times10^{${e}}$`;
  }
  // A knob value as the knob prints it: at most four significant digits, no padded zeros
  function formatKnob(v) {
    if (v === 0) return '0';
    const r = Number(v.toPrecision(4)), a = Math.abs(r);
    if (a < 1e-3 || a >= 1e5) return r.toExponential().replace('e+', 'e');
    return String(r).replace('-', '−');
  }

  const READOUTS = Object.freeze([
    Object.freeze({ id: 'optimal-strength', label: 'Best strength here $\\mu_*$', units: '' }),
    Object.freeze({ id: 'position-total', label: 'Position noise $D$', units_tex: 'x_{\\rm zpf}^2/\\gamma_i' }),
    Object.freeze({ id: 'force-total', label: 'Force noise $F$', units_tex: '\\hbar m\\omega_m\\gamma_i' }),
    Object.freeze({ id: 'detector-position', label: 'Detector position noise', units_tex: 'x_{\\rm zpf}^2/\\gamma_i' }),
    Object.freeze({ id: 'intrinsic-position', label: 'Intrinsic position noise', units_tex: 'x_{\\rm zpf}^2/\\gamma_i' }),
    Object.freeze({ id: 'measurement-rate', label: 'Measurement rate $R$', units_tex: '\\omega_m' }),
    Object.freeze({ id: 'position-scaled', label: 'Position density scale', units_tex: 'x_{\\rm zpf}^2/\\omega_m' }),
    Object.freeze({ id: 'force-scaled', label: 'Force density scale', units_tex: '\\hbar m\\omega_m^2' })
  ]);

  function compute(params) {
    const p = validate(params);
    const mu = p.strength, u = p.offset, eta = p.efficiency, q = p.damping, n = p.occupation;
    const D = positionParts(mu, u, eta, n), F = forceParts(mu, u, eta, n), best = optimum(u, eta, n);
    const rate = mu * q / 4;
    const values = {
      h: D.h, bathFactor: bathFactor(n), strength: mu, offset: u, efficiency: eta, damping: q, occupation: n,
      position: { imprecision: D.imprecision, backaction: D.backaction, bath: D.bath, total: D.total },
      force: { imprecision: F.imprecision, backaction: F.backaction, bath: F.bath, total: F.total },
      optimum: best,
      detectorPosition: D.imprecision + D.backaction,
      intrinsicPosition: D.bath,
      rate,
      positionScaled: D.total / q,
      forceScaled: q * F.total,
      // The declared local and fast-cavity ratios at this setting
      localParameter: Math.abs(u) * q,
      omegaOverKappa: (1 + u * q) / KAPPA_OVER_OMEGA,
      couplingOverKappa: Math.sqrt(rate / (4 * KAPPA_OVER_OMEGA)),
      inLocalDomain: Math.abs(u) * q <= LOCAL_LIMIT + 1e-12,
      // |chi_local|^2/|chi_viscous|^2 - 1 at the selected offset: what the local response gives up
      viscousDeparture: viscousDeparture(u, q)
    };
    const shares = {};
    for (const k of PARTS) shares[k] = D[k] / D.total;
    const numbers = {
      'optimal-strength': best.mu, 'position-total': D.total, 'force-total': F.total,
      'detector-position': values.detectorPosition, 'intrinsic-position': values.intrinsicPosition,
      'measurement-rate': rate, 'position-scaled': values.positionScaled, 'force-scaled': values.forceScaled
    };
    const readouts = READOUTS.map(r => {
      const out = { id: r.id, label: r.label, value: format4(numbers[r.id]), number: numbers[r.id] };
      if (r.units_tex) out.units_tex = r.units_tex;
      return out;
    });

    // The strength sweep at the selected offset, with the current and best strengths inserted
    const strengths = withPoints(STRENGTH_GRID, [mu, best.mu]);
    const sweep = { imprecision: [], backaction: [], bath: [], total: [] };
    for (const m of strengths) {
      const s = positionParts(m, u, eta, n);
      for (const k of [...PARTS, 'total']) sweep[k].push([m, s[k]]);
    }
    // The frequency traces at the current strength, with the selected offset inserted; the lowest total at each offset
    const offsets = withPoints(OFFSET_GRID, [u, 0]);
    const pos = { imprecision: [], backaction: [], bath: [], total: [], envelope: [] };
    const frc = { imprecision: [], backaction: [], bath: [], total: [], envelope: [] };
    for (const x of offsets) {
      const a = positionParts(mu, x, eta, n), b = forceParts(mu, x, eta, n), o = optimum(x, eta, n);
      for (const k of [...PARTS, 'total']) { pos[k].push([x, a[k]]); frc[k].push([x, b[k]]); }
      pos.envelope.push([x, o.position]);
      frc.envelope.push([x, o.force]);
    }
    return {
      values, shares, readouts,
      plots: {
        'strength-budget': { series: sweep, current: [mu, D.total], optimum: [best.mu, best.position], selected: u, frame: { x: FRAMES.strength, y: FRAMES.position } },
        'position-spectrum': { series: pos, current: [u, D.total], frame: { x: FRAMES.offset, y: FRAMES.position } },
        'force-spectrum': { series: frc, current: [u, F.total], frame: { x: FRAMES.offset, y: FRAMES.force } }
      }
    };
  }

  // The phase of the known-phase tone estimator of the module's force/window result. A settled force F0 cos(Omega t)
  // drives x = Re[chi_m F0 e^{-i Omega t}] = |chi_m| F0 cos(Omega t - arg chi_m), so the weight 2 cos(Omega t + phi)/tau
  // returns +|chi_m| F0 only for phi = -arg chi_m. With the local response chi_m = -[m omega_m gamma_i (2u + i)]^{-1},
  // proportional to (-2u + i) h, phi = -atan2(h, -2u h); on resonance phi = -pi/2. The lab draws densities only; this
  // is exported so that the sign convention is checked with the lab.
  function tonePhase(u) { const h = response(finite(u, 'offset')); return -Math.atan2(h, -2 * u * h); }

  // The local response against the full viscous one, chi_v = [m(omega_m^2 - Omega^2 - i gamma_i Omega)]^{-1}, at
  // Omega = omega_m(1 + q u): |chi_local|^2/|chi_viscous|^2 - 1 = |omega_m^2 - Omega^2 - i gamma_i Omega|^2 / (omega_m gamma_i)^2 h - 1
  function viscousDeparture(u, q) {
    const W = 1 + q * u, re = 1 - W * W, im = q * W;
    return (re * re + im * im) * response(u) / (q * q) - 1;
  }
  // The line under the key: the local parameter |u|q and the departure, as printed
  function formatLocal(v) { return v === 0 ? '0' : String(Number(v.toPrecision(4))); }
  function formatDeparture(v) {
    const t = (100 * Math.abs(v)).toFixed(2);
    return t === '0.00' ? '0.00%' : (v < 0 ? '\u2212' : '+') + t + '%';
  }

  // The state that Optimize here leaves: only the strength changes, to the best strength at the selected offset
  function optimize(params) {
    const p = validate(params);
    return { ...p, strength: optimum(p.offset, p.efficiency, p.occupation).mu };
  }

  return {
    IDS, RANGES, DEFAULTS, KAPPA_OVER_OMEGA, LOCAL_LIMIT, STRENGTH_PER_DECADE, STRENGTH_POSITIONS, STRENGTH_STEP,
    STRENGTH_SAMPLES, OFFSET_SAMPLES, OFFSET_PER_UNIT, FRAMES, PARTS, READOUTS, STRENGTH_GRID, OFFSET_GRID,
    validate, response, bathFactor, positionParts, forceParts, optimum, compute, optimize, tonePhase,
    viscousDeparture, formatLocal, formatDeparture,
    strengthAt, strengthPosition, stepStrength, format4, formatKnob
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // A drawing of the measurement, a shared key and three plots, then eight readouts.
  //
  // The drawing (fixed frame of 380 by 240 units, drawn at the width of its cell up to 470 px): the coherent beam
  // and the mirror on its spring; the back-action force F_BA (dotted, plot-tertiary) from the light and the bath
  // force F_i (dash-dot, plot-accent) through the support; the reflected beam, the loss eta with its vacuum port, the
  // phase detector with the phase noise that reaches it (dashed, plot-secondary), and the two calibrations, divide
  // by the gain to x_est and divide by chi_m to F_est. Each noise arrow is 1.5 + 5.5 s units thick, s its share of D
  // at the current setting; the loss port is faint when eta = 1, since nothing enters there.
  //
  // The plots are each drawn at the measured width of their cell (300 to 640 units, one unit a CSS pixel), so the
  // 12-unit text stays 12 px: a 180-unit plot rectangle starting 50 units from the left (tick labels right-aligned
  // at 44, the rotated axis title centered at 13) and ending 12 from the right; tick labels 16 units and the axis
  // title 33 units below the rectangle. Vertical axes are logarithmic and fixed (position 1e-3 to 1e4, force 1e-3
  // to 1e6, a labeled grid line at each decade); lines leaving the frame are cut by a clip path. The strength sweep
  // has a logarithmic axis from 0.01 to 100, the spectra a linear one from -10 to 10.
  //
  // One style per contribution everywhere: imprecision plot-secondary dashed 7 4, back-action plot-tertiary round
  // dots, bath plot-accent dash-dot 9 3 2 3, total plot-primary solid and thicker; the lowest total at each offset
  // plot-bound solid and thin; the best strength a plot-bound dashed vertical with an open circle on the total; the
  // selected offset a plot-input dashed vertical; the current setting a filled dot on the total. Hovering a key
  // entry, focusing it or pointing near a line picks out that contribution in every panel and the drawing; a click,
  // Enter or Space keeps it, Escape releases it.
  //
  // Controls: the strength on a drawn logarithmic knob (201 positions mu = 10^(-2 + k/50); an arrow key multiplies
  // or divides the value in force by 10^0.02), the other four the SDK's sliders, then Optimize here, the presets
  // and Defaults. In the one-column layout the controls stand above the plots.

  const SVG_NS = 'http://www.w3.org/2000/svg';
  const MINUS = '−';
  const FONT = 12;                                   // plot text, units (= px)
  const SUB = 3;                                     // a subscript's drop, units
  const LEFT = 50, RIGHT = 12, TOP = 10, RECT_H = 180;
  const TICK_DY = 20, TITLE_DY = 37, BOTTOM = 45;
  const TICK_GAP = 6, Y_TITLE_X = 13;
  const W_MIN = 300, W_MAX = 640, W_DEFAULT = 318;
  const GRID_MIN = 300, GRID_GAP = 16;
  const DOT_R = 4.5, RING_R = 5.5;
  const DIM = 0.16;                                  // the opacity of a line that is not picked out
  const PICK_PX = 14;                                // a pointer this close to a line picks it out
  const HALO = ' paint-order="stroke" stroke="var(--panel)" stroke-width="3" stroke-linejoin="round"';
  const DRAW = Object.freeze({ W: 380, H: 240, FONT: 15, SUBFONT: 13, MAX_PX: 470, BASE: 1.5, SPAN: 5.5 });
  const PLOT_IDS = Object.freeze(['strength-budget', 'position-spectrum', 'force-spectrum']);
  const CONTRIBUTIONS = Object.freeze(['imprecision', 'backaction', 'bath', 'total']);

  const STYLES = Object.freeze({
    imprecision: Object.freeze({ role: 'secondary', dash: '7 4', width: 2 }),
    backaction: Object.freeze({ role: 'tertiary', dash: '0.5 4', width: 3, cap: 'round' }),
    bath: Object.freeze({ role: 'accent', dash: '9 3 2 3', width: 2 }),
    total: Object.freeze({ role: 'primary', dash: null, width: 2.75 }),
    envelope: Object.freeze({ role: 'bound', dash: null, width: 1.25 }),
    optimum: Object.freeze({ role: 'bound', dash: '3 3', width: 1.25 }),
    selected: Object.freeze({ role: 'input', dash: '3 3', width: 1.25 }),
    beam: Object.freeze({ role: 'input', dash: null, width: 2 })
  });
  const color = role => (role === 'text' ? 'var(--text)' : `var(--plot-${role})`);

  // The key, shared by the three plots: [id, text, kind]; the first four pick out a contribution
  const KEY = Object.freeze([
    Object.freeze(['imprecision', 'imprecision (dashed)', 'line']),
    Object.freeze(['backaction', 'back-action (dotted)', 'line']),
    Object.freeze(['bath', 'bath (dash-dot)', 'line']),
    Object.freeze(['total', 'total (solid)', 'line']),
    Object.freeze(['envelope', 'lowest at each *u* (thin)', 'line']),
    Object.freeze(['optimum', 'best strength *μ*_{∗}', 'ring']),
    Object.freeze(['current', 'current setting', 'dot'])
  ]);
  const PANELS = Object.freeze({
    'strength-budget': Object.freeze({
      log: true, xTicks: Object.freeze([[0.01, '0.01'], [0.1, '0.1'], [1, '1'], [10, '10'], [100, '100']]),
      xTitle: 'Measurement strength *μ* = 4*R*/*γ*_{*i*}', yTitle: '*D* and parts (*x*_{zpf}²/*γ*_{*i*})'
    }),
    'position-spectrum': Object.freeze({
      log: false, xTicks: Object.freeze([[-10, MINUS + '10'], [-5, MINUS + '5'], [0, '0'], [5, '5'], [10, '10']]),
      xTitle: 'Probe offset *u* = (Ω − *ω*_{*m*})/*γ*_{*i*}', yTitle: '*D* and parts (*x*_{zpf}²/*γ*_{*i*})'
    }),
    'force-spectrum': Object.freeze({
      log: false, xTicks: Object.freeze([[-10, MINUS + '10'], [-5, MINUS + '5'], [0, '0'], [5, '5'], [10, '10']]),
      xTitle: 'Probe offset *u* = (Ω − *ω*_{*m*})/*γ*_{*i*}', yTitle: '*F* and parts (*ħmω*_{*m*}*γ*_{*i*})'
    })
  });
  const SUPER = { '-': '⁻', 0: '⁰', 1: '¹', 2: '²', 3: '³', 4: '⁴', 5: '⁵', 6: '⁶', 7: '⁷', 8: '⁸', 9: '⁹' };
  // A decade's tick label: 0.01 to 100 as decimals, the others as powers of ten
  function decadeLabel(e) {
    if (e >= -2 && e <= 2) return e < 0 ? '0.' + '0'.repeat(-e - 1) + '1' : '1' + '0'.repeat(e);
    return '10' + String(e).split('').map(c => SUPER[c]).join('');
  }
  const DEFAULT_SHOWS = 'Starting setting: μ = 0.5, u = 2, η = 1, q = 0.002 and n_th = 0.5.';
  const OPTIMIZE_TITLE = 'Set the strength to the best strength at the selected probe offset and collection efficiency; nothing else changes.';

  const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
  const r2 = v => String(Math.round(v * 100) / 100 + 0);
  // Inline TeX made plain for a tooltip
  const TEX_PLAIN = [[/\\Omega/g, 'Ω'], [/\\kappa/g, 'κ'], [/\\mu/g, 'μ'], [/\\eta/g, 'η'], [/n_\{\\rm th\}/g, 'n_th'], [/\\omega_m/g, 'ω_m'], [/\\gamma_i/g, 'γ_i'], [/\$/g, '']];
  const plainTex = s => TEX_PLAIN.reduce((t, [a, b]) => t.replace(a, b), String(s || ''));

  // A text in a small markup: *x* italic, _{x} a subscript
  function runs(s) {
    const out = [];
    let italic = false, sub = false, buf = '';
    const push = () => { if (buf) out.push({ text: buf, italic, sub }); buf = ''; };
    for (let i = 0; i < s.length; i++) {
      const c = s[i];
      if (c === '*') { push(); italic = !italic; }
      else if (c === '_' && s[i + 1] === '{') { push(); sub = true; i++; }
      else if (c === '}' && sub) { push(); sub = false; }
      else buf += c;
    }
    push();
    return out;
  }
  const plain = s => runs(s).map(r => r.text).join('');
  function svgText(s, subSize) {
    let shift = 0, out = '';
    for (const r of runs(s)) {
      const want = r.sub ? SUB + (subSize ? 1 : 0) : 0, dy = want - shift;
      shift = want;
      const attrs = (dy ? ` dy="${dy}"` : '') + (r.italic ? ' font-style="italic"' : '') + (r.sub && subSize ? ` font-size="${subSize}"` : '');
      out += attrs ? `<tspan${attrs}>${esc(r.text)}</tspan>` : esc(r.text);
    }
    return out;
  }
  const strokeAttrs = st => `stroke="${color(st.role)}" stroke-width="${st.width}" fill="none"${st.dash ? ` stroke-dasharray="${st.dash}"` : ''}${st.cap ? ` stroke-linecap="${st.cap}"` : ''}`;

  // ---- The plots ---------------------------------------------------------------------------------------------------
  const drawnWidth = px => (Number.isFinite(px) && px > 0 ? Math.max(W_MIN, Math.min(W_MAX, Math.round(px))) : W_DEFAULT);
  function frameOf(id, data, W) {
    const spec = PANELS[id], left = LEFT, right = W - RIGHT, top = TOP, bottom = TOP + RECT_H;
    const [x0, x1] = data.frame.x, [y0, y1] = data.frame.y;
    const lx0 = Math.log10(y0), lx1 = Math.log10(y1);
    const X = spec.log ? v => left + (right - left) * (Math.log10(v) - Math.log10(x0)) / (Math.log10(x1) - Math.log10(x0))
      : v => left + (right - left) * (v - x0) / (x1 - x0);
    const Y = v => bottom - (bottom - top) * (Math.log10(v) - lx0) / (lx1 - lx0);
    return { id, spec, W, H: bottom + BOTTOM, left, right, top, bottom, X, Y, decades: [Math.round(lx0), Math.round(lx1)] };
  }
  const pathOf = (points, f) => points.map((p, i) => `${i ? 'L' : 'M'}${r2(f.X(p[0]))} ${r2(f.Y(p[1]))}`).join('');
  function lineGroup(key, st, d, clip, contribution) {
    return `<g class="plot-series" data-series-kind="line" data-series="${key}" data-role="${st.role}" data-contribution="${contribution}" clip-path="url(#${clip})"><path d="${d}" ${strokeAttrs(st)}/></g>`;
  }
  function plotMarkup(id, data, W, clipId, values) {
    const f = frameOf(id, data, W), spec = f.spec;
    let axes = '<g class="plot-axis">';
    for (const [v] of spec.xTicks) axes += `<path class="plot-grid" d="M${r2(f.X(v))} ${f.top}V${f.bottom}" fill="none"/>`;
    for (let e = f.decades[0]; e <= f.decades[1]; e++) axes += `<path class="plot-grid" d="M${f.left} ${r2(f.Y(10 ** e))}H${f.right}" fill="none"/>`;
    axes += `<path d="M${f.left} ${f.top}V${f.bottom}H${f.right}V${f.top}Z" fill="none"/>`;
    for (const [v, t] of spec.xTicks) axes += `<text x="${r2(f.X(v))}" y="${f.bottom + TICK_DY}" text-anchor="middle" font-size="${FONT}" data-tick="x">${esc(t)}</text>`;
    for (let e = f.decades[0]; e <= f.decades[1]; e++) axes += `<text x="${f.left - TICK_GAP}" y="${r2(f.Y(10 ** e) + 4)}" text-anchor="end" font-size="${FONT}" data-tick="y">${esc(decadeLabel(e))}</text>`;
    axes += `<text x="${r2((f.left + f.right) / 2)}" y="${f.bottom + TITLE_DY}" text-anchor="middle" font-size="${FONT}" data-axis="x" fill="var(--text)">${svgText(spec.xTitle)}</text>`;
    axes += `<text x="0" y="0" text-anchor="middle" font-size="${FONT}" data-axis="y" fill="var(--text)" transform="translate(${Y_TITLE_X + 4} ${r2((f.top + f.bottom) / 2)}) rotate(-90)">${svgText(spec.yTitle)}</text>`;
    axes += '</g>';
    const clip = `<defs><clipPath id="${clipId}"><rect x="${f.left}" y="${f.top}" width="${r2(f.right - f.left)}" height="${RECT_H}"/></clipPath></defs>`;
    let body = '';
    const S = data.series;
    if (S.envelope) body += lineGroup('envelope', STYLES.envelope, pathOf(S.envelope, f), clipId, 'envelope');
    for (const key of ['bath', 'backaction', 'imprecision', 'total']) body += lineGroup(key, STYLES[key], pathOf(S[key], f), clipId, key);
    let marks = '', labels = '';
    if (id === 'strength-budget') {
      const xo = f.X(data.optimum[0]);
      marks += `<g data-mark="optimum" data-contribution="total"><path d="M${r2(xo)} ${f.top}V${f.bottom}" ${strokeAttrs(STYLES.optimum)}/>` +
        `<circle cx="${r2(xo)}" cy="${r2(f.Y(data.optimum[1]))}" r="${RING_R}" fill="var(--panel)" stroke="${color(STYLES.optimum.role)}" stroke-width="2"/></g>`;
      const nearRight = xo > f.right - 30;
      labels += `<text x="${r2(nearRight ? xo - 5 : xo + 5)}" y="${f.top + 15}" text-anchor="${nearRight ? 'end' : 'start'}" font-size="${FONT}" fill="${color(STYLES.optimum.role)}" data-label="optimum"${HALO}>${svgText('*μ*_{∗}')}</text>`;
      labels += `<text x="${f.left + 6}" y="${f.top + 15}" text-anchor="start" font-size="${FONT}" fill="var(--text)" data-label="held"${HALO}>${svgText(`at *u* = ${values.offsetText}`)}</text>`;
    } else {
      const xs = f.X(data.current[0]);
      marks += `<g data-mark="selected"><path d="M${r2(xs)} ${f.top}V${f.bottom}" ${strokeAttrs(STYLES.selected)}/></g>`;
      labels += `<text x="${f.left + 6}" y="${f.top + 15}" text-anchor="start" font-size="${FONT}" fill="var(--text)" data-label="held"${HALO}>${svgText(`at *μ* = ${values.strengthText}`)}</text>`;
    }
    const cy = f.Y(data.current[1]);
    if (cy >= f.top && cy <= f.bottom) marks += `<g data-mark="current" data-contribution="total"><circle cx="${r2(f.X(data.current[0]))}" cy="${r2(cy)}" r="${DOT_R}" fill="${color(STYLES.total.role)}" stroke="var(--panel)" stroke-width="1.5"/></g>`;
    const svg = `<svg xmlns="${SVG_NS}" viewBox="0 0 ${f.W} ${f.H}" width="100%" role="img" aria-label="${esc(id)}" data-output="${id}" style="min-width:${W_MIN}px;display:block;font-family:var(--sans)">` +
      clip + axes + body + marks + labels + '</svg>';
    return { svg, frame: f };
  }

  // ---- The drawing -------------------------------------------------------------------------------------------------
  function dtext(x, y, s, anchor, fill, extra = '') {
    return `<text x="${x}" y="${y}" text-anchor="${anchor}" font-size="${DRAW.FONT}" fill="${fill}"${extra}>${svgText(s, DRAW.SUBFONT)}</text>`;
  }
  function dline(points, stroke, width, dash, cap = 'round') {
    return `<path d="M${points.map(p => p.map(r2).join(' ')).join('L')}" fill="none" stroke="${stroke}" stroke-width="${r2(width)}" stroke-linecap="${cap}" stroke-linejoin="round"${dash ? ` stroke-dasharray="${dash}"` : ''}/>`;
  }
  // An arrow from (x1, y1) to (x2, y2): its shaft in a dash style, its head a filled triangle ending at (x2, y2)
  function darrow(x1, y1, x2, y2, stroke, width, dash, cap = 'butt') {
    const a = Math.atan2(y2 - y1, x2 - x1), L = 6 + 1.3 * width, hw = 3 + 0.9 * width;
    const bx = x2 - L * Math.cos(a), by = y2 - L * Math.sin(a);
    const p1 = [bx + hw * Math.sin(a), by - hw * Math.cos(a)], p2 = [bx - hw * Math.sin(a), by + hw * Math.cos(a)];
    return dline([[x1, y1], [bx, by]], stroke, width, dash, cap) +
      `<path d="M${r2(x2)} ${r2(y2)}L${r2(p1[0])} ${r2(p1[1])}L${r2(p2[0])} ${r2(p2[1])}Z" fill="${stroke}" stroke="none"/>`;
  }
  const thickness = share => DRAW.BASE + DRAW.SPAN * share;
  function drawingMarkup(r) {
    const ink = 'var(--text)', light = color(STYLES.beam.role);
    const w = { imprecision: thickness(r.shares.imprecision), backaction: thickness(r.shares.backaction), bath: thickness(r.shares.bath) };
    const lossFaint = r.values.efficiency >= 1;
    let s = `<svg xmlns="${SVG_NS}" viewBox="0 0 ${DRAW.W} ${DRAW.H}" width="100%" role="img" data-output="drawing" ` +
      'aria-label="A coherent beam reflects from a mirror on a spring. Back-action and bath forces push the mirror; the reflected light passes a loss port and reaches a phase detector, whose record is divided by the gain to give the displacement estimate and then by the mechanical response to give the force estimate." ' +
      Object.entries(w).map(([k, v]) => `data-width-${k}="${r2(v)}"`).join(' ') + ` data-loss-port="${lossFaint ? 'closed' : 'open'}" ` +
      `style="display:block;width:100%;max-width:${DRAW.MAX_PX}px;height:auto;font-family:var(--sans)">`;
    // the light: in along the top, reflected back, down and into the detection row
    s += dtext(8, 38, 'coherent input', 'start', ink);
    s += darrow(8, 50, 178, 50, light, 2, null);
    s += dline([[178, 84], [36, 84], [36, 200], [56, 200]], light, 2, null);
    s += `<path d="M90 84L100 79.5L100 88.5Z" fill="${light}"/><path d="M36 150L31.5 140L40.5 140Z" fill="${light}"/>`;
    // the mirror, its spring and the wall
    s += dtext(188, 16, 'mirror', 'middle', ink);
    s += `<rect x="180" y="24" width="16" height="88" rx="2" fill="var(--raised)" stroke="${ink}" stroke-width="1.75"/>`;
    const zig = [[196, 62], [202, 62]];
    for (let k = 0; k < 7; k++) zig.push([206 + 6 * k, k % 2 ? 69 : 55]);
    zig.push([248, 62], [252, 62]);
    s += dline(zig, ink, 1.5, null);
    s += dtext(223, 44, '*χ*_{*m*}', 'middle', ink);
    s += dline([[254, 30], [254, 120]], ink, 2.5, null, 'butt');
    for (let y = 36; y <= 116; y += 12) s += dline([[255, y], [262, y - 7]], ink, 1, null);
    // the bath, beyond the support
    s += `<rect x="268" y="70" width="100" height="44" rx="4" fill="none" stroke="${color(STYLES.bath.role)}" stroke-width="1.5"/>`;
    s += dtext(318, 88, 'bath', 'middle', ink) + dtext(318, 106, '*n*_{th}', 'middle', ink);
    // the two forces on the mirror
    s += `<g data-contribution="backaction" data-part="force-ba">${darrow(118, 66, 178, 66, color(STYLES.backaction.role), w.backaction, `0.5 ${r2(w.backaction + 2.5)}`, 'round')}` +
      dtext(112, 71, '*F*_{BA}', 'end', color(STYLES.backaction.role)) + '</g>';
    s += `<g data-contribution="bath" data-part="force-bath">${darrow(266, 98, 198, 98, color(STYLES.bath.role), w.bath, '9 3 2 3')}` +
      dtext(226, 124, '*F*_{*i*}', 'middle', color(STYLES.bath.role)) + '</g>';
    // the detection row: loss, detector, the two calibrations
    s += dline([[58, 208], [74, 192]], ink, 2, null);
    s += dtext(66, 184, '*η*', 'middle', ink);
    s += `<g data-contribution="imprecision" data-part="loss-port"${lossFaint ? ' opacity="0.35"' : ''}>${darrow(66, 236, 66, 207, color(STYLES.imprecision.role), 1.5, '4 3')}` +
      dtext(74, 234, 'vacuum', 'start', color(STYLES.imprecision.role)) + '</g>';
    s += darrow(74, 200, 92, 200, light, 2, null);
    s += `<rect x="94" y="180" width="70" height="40" rx="4" fill="none" stroke="${ink}" stroke-width="1.5"/>`;
    s += dtext(129, 195, 'phase', 'middle', ink) + dtext(129, 214, 'detector', 'middle', ink);
    s += `<g data-contribution="imprecision" data-part="phase-noise">${darrow(129, 136, 129, 178, color(STYLES.imprecision.role), w.imprecision, '7 4')}` +
      dtext(138, 150, 'phase noise', 'start', color(STYLES.imprecision.role)) + '</g>';
    s += darrow(164, 200, 190, 200, ink, 1.5, null);
    s += `<rect x="192" y="182" width="54" height="36" rx="4" fill="none" stroke="${ink}" stroke-width="1.5"/>` + dtext(219, 205, '÷ gain', 'middle', ink);
    s += darrow(246, 200, 284, 200, ink, 1.5, null) + dtext(265, 192, '*x*_{est}', 'middle', ink);
    s += `<rect x="286" y="182" width="54" height="36" rx="4" fill="none" stroke="${ink}" stroke-width="1.5"/>` + dtext(313, 205, '÷ *χ*_{*m*}', 'middle', ink);
    s += darrow(340, 200, 376, 200, ink, 1.5, null) + dtext(358, 192, '*F*_{est}', 'middle', ink);
    return s + '</svg>';
  }

  // ---- The key -----------------------------------------------------------------------------------------------------
  function swatch(id, kind) {
    if (kind === 'dot') return `<circle cx="11" cy="7" r="${DOT_R}" fill="${color(STYLES.total.role)}" stroke="var(--panel)" stroke-width="1.5"/>`;
    if (kind === 'ring') return `<path d="M11 0V14" ${strokeAttrs(STYLES.optimum)}/><circle cx="11" cy="7" r="${RING_R - 1}" fill="var(--panel)" stroke="${color(STYLES.optimum.role)}" stroke-width="2"/>`;
    return `<path d="M1 7H21" ${strokeAttrs(STYLES[id])}/>`;
  }

  StudyLab.register('position-force-quantum-limit', function mount(root, ctx) {
    const model = ctx.model;
    const doc = root.ownerDocument || document;
    const view = typeof window !== 'undefined' ? window : null;
    const make = (tag, parent, className) => {
      const e = doc.createElement(tag);
      if (className) e.className = className;
      if (parent) parent.appendChild(e);
      return e;
    };
    const param = id => ctx.card.parameters.find(p => p.id === id);
    const layout = ctx.layout(root);
    if (layout.plots && layout.plots.style) { layout.plots.style.paddingLeft = '0'; layout.plots.style.paddingRight = '0'; }
    const cleanups = [];
    const listen = (el, type, fn) => { el.addEventListener(type, fn); cleanups.push(() => el.removeEventListener(type, fn)); };

    // ---- Controls: the drawn strength knob, four SDK sliders, Optimize here, the presets and Defaults
    const strength = param('strength');
    const compiled = ctx.card.rendered && ctx.card.rendered.parameters && ctx.card.rendered.parameters.strength;
    const knob = make('label', layout.controls, 'lab-control');
    const knobLabel = make('span', knob, 'control-label');
    knobLabel.innerHTML = ((compiled && compiled.symbol) || ctx.tex(strength.symbol)) + ' ' + esc(strength.label);
    knob.title = plainTex(strength.meaning);
    const knobInput = make('input', knob);
    knobInput.type = 'range';
    knobInput.min = '0';
    knobInput.max = String(model.STRENGTH_POSITIONS);
    knobInput.step = '1';
    knobInput.id = `${ctx.id}-strength`;
    const knobOutput = make('output', knob);
    knobOutput.htmlFor = knobInput.id;
    listen(knobInput, 'input', () => ctx.state.set('strength', model.strengthAt(Number(knobInput.value))));
    const STEPS = { ArrowRight: 1, ArrowUp: 1, ArrowLeft: -1, ArrowDown: -1 };
    listen(knobInput, 'keydown', event => {
      if (!Object.hasOwn(STEPS, event.key)) return;
      event.preventDefault();
      ctx.state.set('strength', model.stepStrength(ctx.state.get('strength'), STEPS[event.key]));
    });
    function refreshKnob() {
      const v = ctx.state.get('strength');
      knobInput.value = String(model.strengthPosition(v));
      const text = model.formatKnob(v);
      knobInput.setAttribute('aria-valuetext', `μ = ${text}`);
      knobOutput.textContent = text;
    }
    // The SDK sliders: plain tooltips (the SDK keeps TeX commands in them), and damping printed as a plain decimal
    const sliderOutputs = {};
    for (const id of ['offset', 'efficiency', 'damping', 'occupation']) {
      const input = ctx.controls.slider(layout.controls, param(id));
      const holder = input && input.parentNode;
      if (holder && param(id).meaning) holder.title = plainTex(param(id).meaning);
      sliderOutputs[id] = holder && typeof holder.querySelector === 'function' ? holder.querySelector('output') : null;
    }
    const plainDecimal = v => String(Number(Number(v).toPrecision(4)));
    const actions = make('div', layout.controls, 'presets');
    const optimizeButton = ctx.controls.button(actions, { label: 'Optimize here', onClick: () => ctx.state.set('strength', model.optimize(ctx.state.all()).strength) });
    optimizeButton.title = OPTIMIZE_TITLE;
    optimizeButton.dataset.action = 'optimize';
    const bar = make('div', layout.controls, 'presets');
    const presetButtons = (ctx.card.presets || []).map(p => {
      const b = ctx.controls.button(bar, { label: p.label, onClick: () => ctx.state.applyPreset(p.id) });
      b.title = plainTex(p.shows);
      b.dataset.preset = p.id;
      return b;
    });
    const defaultsButton = ctx.controls.button(bar, { label: 'Defaults', onClick: () => ctx.state.reset() });
    defaultsButton.title = DEFAULT_SHOWS;
    // One column: the controls above the plots, so a knob and the first panels are in view together
    const wrap = layout.controls && layout.controls.parentNode;
    let controlsFirst = null;
    function placeControls() {
      if (!wrap || !view || typeof view.getComputedStyle !== 'function' || !layout.controls.style) return;
      const first = String(view.getComputedStyle(wrap).gridTemplateColumns || '').trim().split(/\s+/).filter(Boolean).length === 1;
      if (first === controlsFirst) return;
      controlsFirst = first;
      layout.controls.style.order = first ? '-1' : '';
      layout.controls.style.borderTop = first ? '0' : '';
      layout.plots.style.borderTop = first ? '1px solid var(--line)' : '';
    }
    placeControls();

    // ---- The key, the drawing and the plots
    const keyBar = make('div', layout.plots, 'lab-plot-key');
    Object.assign(keyBar.style, { display: 'flex', flexWrap: 'wrap', gap: '4px 14px', fontSize: '12px', padding: '6px 14px 2px', lineHeight: '1.5' });
    const keyEntries = KEY.map(([id, label, kind]) => {
      const entry = make('span', keyBar, 'lab-key-entry');
      entry.dataset.key = id;
      Object.assign(entry.style, { display: 'inline-flex', alignItems: 'center', gap: '5px', borderRadius: '3px', padding: '1px 3px' });
      const interactive = CONTRIBUTIONS.includes(id);
      if (interactive) {
        entry.dataset.contribution = id;
        entry.setAttribute('role', 'button');
        entry.setAttribute('tabindex', '0');
        entry.setAttribute('aria-pressed', 'false');
        entry.title = 'Pick out this contribution in every panel; click to keep it.';
        entry.style.cursor = 'pointer';
      }
      const sw = make('span', entry);
      sw.setAttribute('aria-hidden', 'true');
      sw.innerHTML = `<svg viewBox="0 0 22 14" width="22" height="14">${swatch(id, kind)}</svg>`;
      const text = make('span', entry);
      for (const run of runs(label)) {
        const part = make(run.sub ? 'sub' : 'span', text);
        if (run.italic) part.style.fontStyle = 'italic';
        part.textContent = run.text;
      }
      return { id, entry, interactive };
    });
    // The model's limit stays in view with the card closed: the local parameter and what the local response gives up
    const localNote = make('p', layout.plots, 'lab-local-note');
    Object.assign(localNote.style, { margin: '2px 14px 0', fontSize: '12px', lineHeight: '1.5', color: 'var(--muted)' });
    function localNoteHTML(v) {
      return 'Local high-Q response: |<i>u</i>|<i>q</i> = ' + model.formatLocal(v.localParameter) + ' (limit 0.05); local |<i>χ</i><sub>m</sub>|² departs from the viscous one by ' + model.formatDeparture(v.viscousDeparture) + '.';
    }
    const grid = make('div', layout.plots, 'lab-plot-grid');
    Object.assign(grid.style, { display: 'grid', gridTemplateColumns: `repeat(auto-fill, minmax(${GRID_MIN}px, 1fr))`, columnGap: `${GRID_GAP}px`, rowGap: '0', alignItems: 'start' });
    const outputs = ctx.card.outputs || [];
    const titleOf = id => (outputs.find(o => o.id === id) || {}).title || id;
    function cell(id) {
      const c = make('div', grid, 'lab-plot-cell');
      c.style.minWidth = '0';
      const figure = make('figure', c, 'study-plot');
      Object.assign(figure.style, { margin: '8px 0', overflowX: 'auto' });
      figure.dataset.output = id;
      const caption = make('figcaption', figure, 'plot-title');
      caption.textContent = titleOf(id);
      const holder = make('div', figure, 'plot-svg');
      return { id, cell: c, figure, caption, holder, shown: null, width: null, frame: null, screen: null };
    }
    const drawing = cell('drawing');
    const plots = PLOT_IDS.map(cell);
    const measure = p => drawnWidth(p.holder && typeof p.holder.getBoundingClientRect === 'function' ? p.holder.getBoundingClientRect().width : NaN);

    // ---- Picking out one contribution
    let hover = null, pinned = null;
    function applyPick() {
      const active = hover || pinned;
      if (typeof root.querySelectorAll === 'function') {
        for (const el of root.querySelectorAll('svg [data-contribution]')) el.style.opacity = !active || el.dataset.contribution === active ? '' : String(DIM);
        for (const el of root.querySelectorAll('svg [data-series="envelope"]')) el.style.opacity = active && active !== 'total' ? String(DIM) : '';
      }
      for (const k of keyEntries) {
        if (!k.interactive) continue;
        k.entry.setAttribute('aria-pressed', String(pinned === k.id));
        k.entry.style.outline = active === k.id ? '1px solid var(--line)' : '';
        k.entry.style.background = pinned === k.id ? 'var(--raised)' : '';
      }
      if (root.dataset) root.dataset.picked = active || '';
    }
    function setHover(id) { if (hover !== id) { hover = id; applyPick(); } }
    function togglePin(id) { pinned = pinned === id ? null : id; applyPick(); }
    for (const k of keyEntries) {
      if (!k.interactive) continue;
      listen(k.entry, 'mouseenter', () => setHover(k.id));
      listen(k.entry, 'mouseleave', () => setHover(null));
      listen(k.entry, 'focus', () => setHover(k.id));
      listen(k.entry, 'blur', () => setHover(null));
      listen(k.entry, 'click', () => togglePin(k.id));
      listen(k.entry, 'keydown', event => {
        if (event.key === 'Enter' || event.key === ' ') { event.preventDefault(); togglePin(k.id); }
        else if (event.key === 'Escape') { pinned = null; applyPick(); }
      });
    }
    // A pointer within PICK_PX of a line (vertically, at the pointer's column) picks it out
    function nearest(p, x, y) {
      if (!p.screen) return null;
      let best = null, dist = PICK_PX;
      for (const key of CONTRIBUTIONS) {
        const pts = p.screen[key];
        let lo = 0, hi = pts.length - 1;
        if (x < pts[lo][0] || x > pts[hi][0]) continue;
        while (hi - lo > 1) { const mid = (lo + hi) >> 1; if (pts[mid][0] <= x) lo = mid; else hi = mid; }
        const [xa, ya] = pts[lo], [xb, yb] = pts[hi], t = xb > xa ? (x - xa) / (xb - xa) : 0, yy = ya + t * (yb - ya);
        if (Math.abs(yy - y) < dist) { dist = Math.abs(yy - y); best = key; }
      }
      return best;
    }
    for (const p of plots) {
      listen(p.holder, 'pointermove', event => {
        const svg = p.holder.querySelector && p.holder.querySelector('svg');
        if (!svg || !p.frame) return;
        const box = svg.getBoundingClientRect(), k = p.frame.W / box.width;
        const x = (event.clientX - box.left) * k, y = (event.clientY - box.top) * k;
        setHover(x >= p.frame.left && x <= p.frame.right && y >= p.frame.top && y <= p.frame.bottom ? nearest(p, x, y) : null);
      });
      listen(p.holder, 'pointerleave', () => setHover(null));
    }

    // ---- Drawing and redrawing
    let destroyed = false, last = null;
    const shownText = () => ({ offsetText: model.formatKnob(last.values.offset), strengthText: model.formatKnob(last.values.strength) });
    function drawPlot(p) {
      p.width = measure(p);
      const data = last.plots[p.id], out = plotMarkup(p.id, data, p.width, `${ctx.id}-${p.id}-clip`, shownText());
      p.frame = out.frame;
      p.screen = Object.fromEntries(CONTRIBUTIONS.map(k => [k, data.series[k].map(([a, b]) => [out.frame.X(a), out.frame.Y(b)])]));
      if (out.svg !== p.shown) { p.holder.innerHTML = out.svg; p.shown = out.svg; }
    }
    function draw() {
      if (destroyed) return;
      last = model.compute(ctx.state.all());
      refreshKnob();
      if (sliderOutputs.damping) sliderOutputs.damping.textContent = plainDecimal(last.values.damping);
      const d = drawingMarkup(last);
      if (d !== drawing.shown) { drawing.holder.innerHTML = d; drawing.shown = d; }
      for (const p of plots) drawPlot(p);
      const note = localNoteHTML(last.values);
      if (localNote.innerHTML !== note) localNote.innerHTML = note;
      ctx.readouts(layout.readouts, last.readouts.map(({ label, value, units_tex }) => (units_tex ? { label, value, units_tex } : { label, value })));
      const group = layout.readouts && typeof layout.readouts.querySelector === 'function' ? layout.readouts.querySelector(':scope > .readout-items') : null;
      if (group) [...group.children].forEach((node, i) => { if (last.readouts[i]) node.dataset.readout = last.readouts[i].id; });
      applyPick();
    }
    let pending = null;
    const raf = view && typeof view.requestAnimationFrame === 'function' ? cb => view.requestAnimationFrame(cb) : cb => setTimeout(cb, 0);
    const caf = view && typeof view.cancelAnimationFrame === 'function' ? id => view.cancelAnimationFrame(id) : id => clearTimeout(id);
    function resized() {
      if (destroyed || pending !== null) return;
      pending = raf(() => {
        pending = null;
        if (destroyed || !last) return;
        placeControls();
        let changed = false;
        for (const p of plots) if (measure(p) !== p.width) { drawPlot(p); changed = true; }
        if (changed) applyPick();
      });
    }
    const observer = view && typeof view.ResizeObserver === 'function' ? new view.ResizeObserver(resized) : null;
    if (observer) { for (const p of plots) observer.observe(p.holder); if (wrap) observer.observe(wrap); }
    else if (view && typeof view.addEventListener === 'function') view.addEventListener('resize', resized);
    const unsubscribe = ctx.state.onChange(draw);
    draw();
    return {
      destroy() {
        destroyed = true; unsubscribe(); last = null;
        for (const off of cleanups) off();
        if (observer) observer.disconnect(); else if (view && typeof view.removeEventListener === 'function') view.removeEventListener('resize', resized);
        if (pending !== null) caf(pending);
      },
      // For the checks
      plots, drawing, keyEntries, localNote, localNoteHTML, knobInput, knobOutput, optimizeButton, presetButtons, defaultsButton,
      STYLES, KEY, PANELS, DRAW, FONT, LEFT, RIGHT, TOP, RECT_H, W_MIN, W_MAX, DIM, PICK_PX, DEFAULT_SHOWS, OPTIMIZE_TITLE,
      runs, plain, svgText, decadeLabel, plainTex, plainDecimal, sliderOutputs, frameOf, drawnWidth, nearest,
      plotMarkup: (id, r, W = W_DEFAULT) => plotMarkup(id, r.plots[id], W, `check-${id}`, { offsetText: model.formatKnob(r.values.offset), strengthText: model.formatKnob(r.values.strength) }),
      drawingMarkup, setHover, togglePin,
      get picked() { return hover || pinned; }, get pinned() { return pinned; }, get last() { return last; }, get controlsFirst() { return controlsFirst; }
    };
  });
})();

}).call(window);
