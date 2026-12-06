/* cavity-input-output: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['cavity-input-output'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // Module 17's lab: the panel "Reflection from a driven cavity" (m17-der-reflection) made interactive.
  // One cavity mode with a coupling port of rate kappa_ex (a waveguide) and an internal loss of rate
  // kappa_0 (a second, independent bath in its vacuum), kappa = kappa_ex + kappa_0, each bath's shift
  // absorbed into omega_a. A coherent tone <a_in(t)> = alpha_0 e^{-i omega_d t} is on for 0 <= t < t_off;
  // the cavity is empty at t = 0. Units: kappa_ex = 1, times in 1/kappa_ex, the incident flux
  // F = |alpha_0|^2 / kappa_ex in photons per 1/kappa_ex; alpha_0 = sqrt(F kappa_ex), taken real.
  //
  // In the frame of the drive, abar(t) = <a(t)> e^{i omega_d t} and delta = omega_d - omega_a, the panel
  // derives, row by row:
  //   (b) d abar/dt = -(kappa/2 - i delta) abar - sqrt(kappa_ex) alpha_0
  //   (c) abar_ss = -sqrt(kappa_ex) alpha_0 / (kappa/2 - i delta)
  //   (f) r = ((kappa_0 - kappa_ex)/2 - i delta) / ((kappa_0 + kappa_ex)/2 - i delta)
  //   (h) |r - (1 - kappa_ex/kappa)| = kappa_ex/kappa, a circle through r = 1
  //   (i) 1 - |r|^2 = kappa_0 kappa_ex / ((kappa/2)^2 + delta^2)
  //   (j) |abar_ss|^2 = kappa_ex |alpha_0|^2 / ((kappa/2)^2 + delta^2)
  //   (k) abar(t) = abar_ss (1 - e^{-(kappa/2 - i delta) t}),            0 <= t <= t_off
  //   (l) output alpha_0 + sqrt(kappa_ex) abar(t),                        0 <= t < t_off
  //   (m) abar(t) = abar(t_off) e^{-(kappa/2 - i delta)(t - t_off)},      t >= t_off
  //   (n) output sqrt(kappa_ex) abar(t),                                  t > t_off
  // With A = (kappa_0 - kappa_ex)/2 and B = kappa/2, row (f) is r = (A - i delta)/(B - i delta), so
  //   Re r = (A B + delta^2)/(B^2 + delta^2), Im r = (A - B) delta/(B^2 + delta^2) = -kappa_ex delta/(B^2 + delta^2),
  //   |r|^2 = (A^2 + delta^2)/(B^2 + delta^2).
  // Stored photons |abar|^2 and the output flux |output|^2 are drawn divided by F, so the frames do
  // not depend on F. Closed forms only: no integration in the page. Pure arithmetic: no DOM, no
  // storage, no randomness.
  //
  // Every knob value is replaced by the nearest point of its step grid, n / G with the integer
  // n = round(v G) (G = 20 for the detuning and the loss, 10 for the flux, 2 for the switch-off time),
  // and every condition that compares knob values (the regime, critical coupling, delta = 0, the note
  // thresholds) compares the integers n, so slider arithmetic never flips a tie.

  const PI = Math.PI;
  const MINUS = '−';
  const KEX = 1;                       // the coupling rate, the unit of every rate
  const IDS = Object.freeze(['delta', 'loss', 'flux', 'toff']);
  const RANGES = Object.freeze({
    delta: Object.freeze([-4, 4]), loss: Object.freeze([0, 4]),
    flux: Object.freeze([0.1, 10]), toff: Object.freeze([1, 20])
  });
  const STEPS = Object.freeze({ delta: 0.05, loss: 0.05, flux: 0.1, toff: 0.5 });
  const GRID = Object.freeze({ delta: 20, loss: 20, flux: 10, toff: 2 });   // a value is n / GRID[id]
  const DEFAULTS = Object.freeze({ delta: 0.5, loss: 0.5, flux: 1, toff: 12 });

  // Fixed frames: nothing rescales while a control moves
  const PLANE_AXIS = Object.freeze([-1.2, 1.2]);
  const DETUNING_AXIS = Object.freeze([-4, 4]);
  const REFLECTED_AXIS = Object.freeze([0, 1.05]);
  const PHASE_AXIS = Object.freeze([-1.05, 1.05]);
  const TIME_AXIS = Object.freeze([0, 30]);
  const TRACE_AXIS = Object.freeze([0, 4.2]);

  // Samples in exact arithmetic, so that the special points are samples: delta_k = (k - 200)/50 for
  // k = 0..400 (delta = 0 at k = 200), t_k = k/20 for k = 0..600 (every t_off on its grid is a sample)
  const DETUNING_SAMPLES = 401, DETUNING_CENTER = 200, DETUNING_DIVISOR = 50;
  const TIME_SAMPLES = 601, TIME_DIVISOR = 20;
  const CIRCLE_SAMPLES = 361;          // the full circle by angle, delta = (kappa/2) tan(theta)
  const UNIT_CIRCLE_SAMPLES = 361;
  const ORIGIN_SAMPLES = 49, ORIGIN_RADIUS = 0.04;
  const UNIT_RADIUS = 1;
  const ZERO_R = 1e-12;                // |r| below this is r = 0

  // Note thresholds: (e) the stored field still more than FILL_FRACTION from its steady value when the
  // tone stops, e^{-kappa t_off / 2} > FILL_FRACTION, that is kappa t_off < 2 ln(1/FILL_FRACTION);
  // (f) |delta| >= FAR_FACTOR kappa
  const FILL_FRACTION = 0.05;
  const FILL_LIMIT = 2 * Math.log(1 / FILL_FRACTION);
  const FAR_FACTOR = 2;

  const NOTES = Object.freeze({
    a: 'There is no internal loss: in steady state every photon comes back, and only the phase of r changes with the detuning.',
    b: 'Critical coupling: the internal loss equals the coupling, and on resonance nothing comes back in steady state.',
    c: 'Over-coupled: the steady-state circle of r encloses the origin, and its phase turns through a full cycle as the detuning sweeps through all values.',
    d: 'Under-coupled: the steady-state circle of r does not enclose the origin, and its phase swings out and back.',
    e: `The tone stops before the cavity has filled: the stored field is still more than ${Math.round(FILL_FRACTION * 100)} percent from its steady value.`,
    f: 'The tone is far from resonance: almost all of it is reflected, and few photons enter.',
    g: 'On resonance at critical coupling r = 0, so its phase is undefined.'
  });
  const NOTE_ORDER = Object.freeze(['a', 'b', 'c', 'd', 'e', 'f', 'g']);
  const REGIMES = Object.freeze({ lossless: 'lossless', over: 'over-coupled', critical: 'critically coupled', under: 'under-coupled' });
  const PHASE_UNDEFINED = 'undefined (r = 0)';

  // Readouts in display order: [id, label, key, units_tex]; fixed four decimals except the regime
  // The flux unit carries two line-break points, so a readout in a narrow column wraps instead of overflowing
  const FLUX_UNITS = '\\text{photons }\\allowbreak\\text{per }\\allowbreak 1/\\kappa_{\\mathrm{ex}}';
  const READOUTS = Object.freeze([
    ['reflectance', 'Reflected fraction', 'reflectance', null],
    ['phase', 'Reflection phase / π', 'phase', null],
    ['absorbed', 'Lost inside the cavity', 'absorbed', null],
    ['photons', 'Stored photons, steady state', 'photons', null],
    ['output-flux', 'Reflected photon flux', 'outputFlux', FLUX_UNITS],
    ['ring-down', 'Ring-down time', 'ringDown', '1/\\kappa_{\\mathrm{ex}}'],
    ['release-flux', 'Output just after switch-off', 'releaseFlux', FLUX_UNITS],
    ['regime', 'Coupling regime', 'regime', null]
  ]);
  const READOUT_IDS = Object.freeze(READOUTS.map(r => r[0]));
  const READOUT_LABELS = Object.freeze(Object.fromEntries(READOUTS.map(([id, label]) => [id, label])));
  const DECIMALS = 4;
  // A displayed half within this relative distance is a tie: on the grids the error of the ratios at a half
  // is below 1e-15, and a ratio of the grid integers that is not a half lies more than 3e-10 from one
  const TIE_TOLERANCE = 1e-14;
  const EXACT_RATIOS = Object.freeze(['reflectance', 'absorbed', 'photons', 'outputFlux', 'ringDown']);

  // ---------------------------------------------------------------------------
  // Parameters
  // ---------------------------------------------------------------------------

  // Card values (ids of lab.yaml), clamped to their ranges and snapped to their step grids. Returns the
  // values and the integers n (value = n / GRID).
  function parameters(params) {
    if (params === null || typeof params !== 'object') throw new TypeError('parameters must be an object');
    for (const key of Object.keys(params)) if (!Object.hasOwn(DEFAULTS, key)) throw new RangeError(`Unknown parameter ${key}`);
    const p = { ...DEFAULTS, ...params }, values = {}, n = {};
    for (const key of IDS) {
      const v = p[key], [lo, hi] = RANGES[key], G = GRID[key];
      if (typeof v !== 'number' || !Number.isFinite(v)) throw new TypeError(`${key} must be a finite number`);
      const k = Math.min(Math.round(hi * G), Math.max(Math.round(lo * G), Math.round(v * G))) + 0;
      n[key] = k;
      values[key] = k / G;
    }
    return { values, n };
  }

  // Everything that depends only on the controls
  function prepare(params) {
    const { values, n } = parameters(params);
    const delta = values.delta, loss = values.loss, flux = values.flux, toff = values.toff;
    const kappa = KEX + loss, A = (loss - KEX) / 2, B = kappa / 2;
    const alpha0 = Math.sqrt(flux * KEX), root = Math.sqrt(KEX);
    const den = B * B + delta * delta;
    // (c): abar_ss = -sqrt(kappa_ex) alpha_0 (B + i delta) / (B^2 + delta^2)
    const ssRe = -root * alpha0 * B / den, ssIm = delta === 0 ? 0 : -root * alpha0 * delta / den;
    return { params: values, n, delta, loss, flux, toff, kappa, A, B, alpha0, root, den, ssRe, ssIm };
  }

  // ---------------------------------------------------------------------------
  // The reflection coefficient, rows (f) to (j)
  // ---------------------------------------------------------------------------

  // r at the detuning d for the loss of q: (A - i d)/(B - i d)
  function reflection(q, d) {
    const den = q.B * q.B + d * d;
    return { re: (q.A * q.B + d * d) / den, im: d === 0 ? 0 : (q.A - q.B) * d / den };
  }
  const reflectance = (q, d) => (q.A * q.A + d * d) / (q.B * q.B + d * d);
  const lostFraction = (q, d) => q.loss * KEX / (q.B * q.B + d * d);

  // arg r / pi in (-1, 1]; null when |r| < 1e-12. A signed zero in Im r would give -pi at r = -1, so
  // -1 maps to +1.
  function phaseOverPi(re, im) {
    if (Math.hypot(re, im) < ZERO_R) return null;
    const p = Math.atan2(im, re) / PI;
    return p <= -1 ? 1 : p;
  }

  // abar at the time t in the frame of the drive, rows (k) and (m): driven for t <= t_off, free after
  function field(q, t) {
    if (t <= q.toff) {
      const e = Math.exp(-q.B * t), c = 1 - e * Math.cos(q.delta * t), s = -e * Math.sin(q.delta * t);
      return { re: q.ssRe * c - q.ssIm * s, im: q.ssRe * s + q.ssIm * c };
    }
    const off = field(q, q.toff), u = t - q.toff, e = Math.exp(-q.B * u), c = e * Math.cos(q.delta * u), s = e * Math.sin(q.delta * u);
    return { re: off.re * c - off.im * s, im: off.re * s + off.im * c };
  }
  // The output field at the coupling port, rows (l) and (n): side 'left' takes the drive on at t = t_off
  function output(q, t, side = 'right') {
    const a = field(q, t), on = t < q.toff || (t === q.toff && side === 'left');
    return on ? { re: q.alpha0 + q.root * a.re, im: q.root * a.im } : { re: q.root * a.re, im: q.root * a.im };
  }

  // The time trace on t_k = k/20 as typed arrays (photons and photons per 1/kappa_ex, not divided by F):
  // the stored photons |abar|^2 at every sample, the output flux at every sample other than t_off, and
  // the two limits of the output at t_off
  function trace(input) {
    const q = input && input.n ? input : prepare(input);
    const n = TIME_SAMPLES, kOff = q.n.toff * (TIME_DIVISOR / GRID.toff);
    const times = new Float64Array(n), stored = new Float64Array(n), flux = new Float64Array(n);
    const B = q.B, d = q.delta, a0 = q.alpha0, r0 = q.root, sr = q.ssRe, si = q.ssIm;
    let offRe = 0, offIm = 0;
    for (let k = 0; k <= kOff; k++) {
      const t = k / TIME_DIVISOR, e = Math.exp(-B * t), c = 1 - e * Math.cos(d * t), s = -e * Math.sin(d * t);
      const re = sr * c - si * s, im = sr * s + si * c, oRe = a0 + r0 * re, oIm = r0 * im;
      times[k] = t; stored[k] = re * re + im * im; flux[k] = oRe * oRe + oIm * oIm;
      if (k === kOff) { offRe = re; offIm = im; }
    }
    const left = flux[kOff], right = KEX * (offRe * offRe + offIm * offIm);
    flux[kOff] = NaN;
    for (let k = kOff + 1; k < n; k++) {
      const t = k / TIME_DIVISOR, u = (k - kOff) / TIME_DIVISOR, e = Math.exp(-B * u), c = e * Math.cos(d * u), s = e * Math.sin(d * u);
      const re = offRe * c - offIm * s, im = offRe * s + offIm * c;
      times[k] = t; stored[k] = re * re + im * im; flux[k] = KEX * stored[k];
    }
    return { times, stored, flux, left, right, kOff, toff: q.toff };
  }

  // ---------------------------------------------------------------------------
  // Readouts, notes and the equation display
  // ---------------------------------------------------------------------------

  // |value| to fixed decimals. A quantity that is a ratio of the grid integers (EXACT_RATIOS, and Re r
  // and Im r in the result row of the equation display) can sit exactly on a half of the last digit,
  // which floating point would round up or down by its last-bit error: a value within TIE_TOLERANCE
  // (relative) of a half is that half and goes to the even digit, so that complementary readouts such as
  // 0.53125 and 0.46875 print 0.5312 and 0.4688 and sum to 1. The phase and the output just after
  // switch-off (atan, exp) are never an exact half and round to the nearest (halves = false).
  function fixedDigits(value, digits = DECIMALS, halves = true) {
    if (!halves) return Math.abs(value).toFixed(digits);
    const scale = 10 ** digits, scaled = Math.abs(value) * scale, low = Math.floor(scaled);
    const n = Math.abs(scaled - low - 0.5) <= TIE_TOLERANCE * scaled ? low + (low % 2) : Math.round(scaled);
    return (n / scale).toFixed(digits);
  }
  // Fixed decimals; negatives with U+2212; a value that rounds to zero prints without a sign
  function formatFixed(value, digits = DECIMALS, halves = true) {
    if (value === null || value === undefined || !Number.isFinite(value)) return 'n/a';
    const s = fixedDigits(value, digits, halves);
    if (Number(s) === 0) return s;
    return value < 0 ? MINUS + s : s;
  }

  function regimeOf(q) {
    const nl = q.n.loss, critical = Math.round(KEX * GRID.loss);
    if (nl === 0) return REGIMES.lossless;
    if (nl < critical) return REGIMES.over;
    if (nl === critical) return REGIMES.critical;
    return REGIMES.under;
  }

  // Each note is true of the displayed state; the conditions compare the integers of the step grids
  function notes(q) {
    const nl = q.n.loss, nd = q.n.delta, nt = q.n.toff, critical = Math.round(KEX * GRID.loss);
    // kappa t_off = (G_loss + n_loss)/G_loss * n_toff/G_toff; |delta| >= 2 kappa <=> |n_delta| >= 2 (G_loss + n_loss)
    const kappaToff = (GRID.loss + nl) * nt / (GRID.loss * GRID.toff);
    const on = {
      a: nl === 0,
      b: nl === critical,
      c: nl > 0 && nl < critical,
      d: nl > critical,
      e: kappaToff < FILL_LIMIT,
      f: Math.abs(nd) * GRID.loss >= FAR_FACTOR * (GRID.loss * KEX + nl) * GRID.delta,
      g: nl === critical && nd === 0
    };
    return NOTE_ORDER.filter(id => on[id]);
  }

  // The equation display: the symbolic r, the substitution with the current values and the result.
  // Each substituted number is its exact decimal on the knob grid (at most three decimals, trailing
  // zeros dropped); the i delta term carries its sign and is omitted at delta = 0; a zero real part is
  // omitted when the i delta term is present; a coefficient 1 of i is written as i. The result has four
  // decimals, the imaginary part omitted when it rounds to zero, the real part omitted when it rounds to
  // zero and the imaginary part does not, and r = 0 when |r| < 1e-12; the four decimals follow the
  // readouts' rounding rule (fixedDigits).
  const SYMBOLIC = 'r=\\dfrac{(\\kappa_0-\\kappa_{\\mathrm{ex}})/2-i\\delta}{(\\kappa_0+\\kappa_{\\mathrm{ex}})/2-i\\delta}';
  const gridDecimal = x => String(Number(x.toFixed(3)) + 0);
  function detuningTerm(d) {
    if (d === 0) return '';
    const m = Math.abs(d), coefficient = m === 1 ? '' : gridDecimal(m);
    return `${d > 0 ? '-' : '+'}${coefficient}i`;
  }
  function complexSum(real, d) {
    const term = detuningTerm(d);
    if (term === '') return gridDecimal(real);
    if (real === 0) return term.startsWith('+') ? term.slice(1) : term;
    return gridDecimal(real) + term;
  }
  function resultTex(re, im) {
    if (Math.hypot(re, im) < ZERO_R) return 'r=0';
    const fr = fixedDigits(re), fi = fixedDigits(im);
    const realZero = Number(fr) === 0, imagZero = Number(fi) === 0;
    const real = (re < 0 && !realZero ? '-' : '') + fr;
    if (imagZero) return `r=${realZero ? fr : real}`;
    const imag = `${fi}i`;
    if (realZero) return `r=${im < 0 ? '-' : ''}${imag}`;
    return `r=${real}${im < 0 ? '-' : '+'}${imag}`;
  }
  function definition(q, r) {
    return {
      title: 'The reflection coefficient, with the current values',
      rows: [SYMBOLIC, `r=\\dfrac{${complexSum(q.A, q.delta)}}{${complexSum(q.B, q.delta)}}`, resultTex(r.re, r.im)]
    };
  }

  function readouts(values) {
    return READOUTS.map(([id, label, key, unitsTex]) => {
      const v = values[key];
      const value = key === 'regime' ? v : key === 'phase' && v === null ? PHASE_UNDEFINED : formatFixed(v, DECIMALS, EXACT_RATIOS.includes(key));
      const item = { id, label, value };
      if (unitsTex) item.units_tex = unitsTex;
      return item;
    });
  }

  // ---------------------------------------------------------------------------
  // One update
  // ---------------------------------------------------------------------------

  // The readouts, notes and equation display, without the drawn curves
  function summary(params = {}) {
    const q = prepare(params), d = q.delta, r = reflection(q, d);
    const off = field(q, q.toff);
    const values = {
      re: r.re, im: r.im,
      reflectance: reflectance(q, d),
      phase: phaseOverPi(r.re, r.im),
      absorbed: lostFraction(q, d),
      photons: KEX * q.alpha0 * q.alpha0 / q.den,
      outputFlux: reflectance(q, d) * q.flux,
      ringDown: 1 / q.kappa,
      releaseFlux: KEX * (off.re * off.re + off.im * off.im),
      regime: regimeOf(q)
    };
    const noteIds = notes(q);
    return {
      params: q.params, q, values, readouts: readouts(values),
      notes: noteIds, note: noteIds.map(id => NOTES[id]).join(' '),
      definition: definition(q, r)
    };
  }

  const detuningAt = k => (k - DETUNING_CENTER) / DETUNING_DIVISOR;

  // The steady-state circle over all detunings, 361 points by angle: theta_j = -pi/2 + j pi/360,
  // delta = (kappa/2) tan(theta_j); the two ends are the limit delta -> -+infinity, r = 1 exactly
  function fullCircle(q) {
    const out = [];
    for (let j = 0; j < CIRCLE_SAMPLES; j++) {
      if (j === 0 || j === CIRCLE_SAMPLES - 1) { out.push([1, 0]); continue; }
      const theta = -PI / 2 + j * PI / (CIRCLE_SAMPLES - 1), d = j === (CIRCLE_SAMPLES - 1) / 2 ? 0 : q.B * Math.tan(theta);
      const r = reflection(q, d);
      out.push([r.re, r.im]);
    }
    return out;
  }
  function ring(radius, count) {
    const out = [];
    for (let j = 0; j < count; j++) {
      const phi = 2 * PI * j / (count - 1);
      out.push(j === count - 1 ? out[0].slice() : [radius * Math.cos(phi), radius * Math.sin(phi)]);
    }
    return out;
  }

  // The phase against the detuning: a non-finite point wherever consecutive samples differ by more
  // than 1, and in place of a sample where r = 0 (critical coupling at delta = 0)
  function phaseSeries(q) {
    const out = [];
    let previous = null;
    for (let k = 0; k < DETUNING_SAMPLES; k++) {
      const d = detuningAt(k), r = reflection(q, d), p = phaseOverPi(r.re, r.im);
      if (p === null) { out.push([NaN, NaN]); previous = null; continue; }
      if (previous !== null && Math.abs(p - previous) > 1) out.push([NaN, NaN]);
      out.push([d, p]);
      previous = p;
    }
    return out;
  }

  // The full update: the summary and every drawn curve
  function compute(params = {}) {
    const s = summary(params), q = s.q, F = q.flux;
    const arc = [], reflected = [], lost = [];
    for (let k = 0; k < DETUNING_SAMPLES; k++) {
      const d = detuningAt(k), r = reflection(q, d);
      arc.push([r.re, r.im]);
      reflected.push([d, reflectance(q, d)]);
      lost.push([d, lostFraction(q, d)]);
    }
    const tr = trace(q), stored = [], out = [];
    for (let k = 0; k < TIME_SAMPLES; k++) {
      stored.push([tr.times[k], tr.stored[k] / F]);
      if (k < tr.kOff || k > tr.kOff) out.push([tr.times[k], tr.flux[k] / F]);
      else out.push([q.toff, tr.left / F], [NaN, NaN], [q.toff, tr.right / F]);
    }
    const d = q.delta, T = q.toff;
    return {
      ...s,
      trace: tr,
      plots: {
        plane: {
          circle: fullCircle(q), arc, unit: ring(UNIT_RADIUS, UNIT_CIRCLE_SAMPLES),
          current: [[s.values.re, s.values.im]], origin: ring(ORIGIN_RADIUS, ORIGIN_SAMPLES)
        },
        spectrum: { reflected, lost, marker: [[d, REFLECTED_AXIS[0]], [d, REFLECTED_AXIS[1]]] },
        phase: { phase: phaseSeries(q), marker: [[d, PHASE_AXIS[0]], [d, PHASE_AXIS[1]]] },
        trace: {
          stored, output: out,
          incident: [[TIME_AXIS[0], 1], [T, 1], [NaN, NaN], [T, 0], [TIME_AXIS[1], 0]],
          marker: [[T, TRACE_AXIS[0]], [T, TRACE_AXIS[1]]]
        }
      }
    };
  }

  return {
    PI, MINUS, KEX, IDS, RANGES, STEPS, GRID, DEFAULTS,
    PLANE_AXIS, DETUNING_AXIS, REFLECTED_AXIS, PHASE_AXIS, TIME_AXIS, TRACE_AXIS,
    DETUNING_SAMPLES, TIME_SAMPLES, CIRCLE_SAMPLES, UNIT_CIRCLE_SAMPLES, ORIGIN_SAMPLES, ORIGIN_RADIUS, UNIT_RADIUS, ZERO_R,
    FILL_FRACTION, FILL_LIMIT, FAR_FACTOR,
    NOTES, NOTE_ORDER, REGIMES, PHASE_UNDEFINED, READOUTS, READOUT_IDS, READOUT_LABELS, DECIMALS, TIE_TOLERANCE, EXACT_RATIOS, SYMBOLIC,
    parameters, prepare, reflection, reflectance, lostFraction, phaseOverPi, field, output, trace,
    fixedDigits, formatFixed, regimeOf, notes, gridDecimal, resultTex, definition, readouts, summary,
    detuningAt, fullCircle, ring, phaseSeries, compute
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // Roles and line styles, shared with the module's figures: a first curve plot-primary, solid; a second
  // plot-secondary, dashed 6 4; a limit or reference plot-reference, dash-dot 8 3 2 3, 1.5 px; a bound or
  // guide plot-bound, long dashes 12 5, 1 px for the unit circle. Each legend label names its line style,
  // since the SDK's legend shows a color swatch and the label only. The markers at the current detuning
  // and at the switch-off time are two-point line series (the SDK's vline is always dashed 4 4 and has no
  // legend entry), 1.5 px: a 1 px vertical line falls across two device pixels at half coverage and reads
  // faint at 1x on the light themes. The current r is a scatter dot; the origin is a small closed line
  // series, which the equal aspect of the complex plane keeps round. Every plot is made once with fixed
  // domains and only updated, so nothing rescales while a control moves; every series is clipped at the
  // plot area.
  const DASHED = '6 4';
  const DASH_DOT = '8 3 2 3';
  const LONG_DASH = '12 5';
  const MARKER_WIDTH = 1.5;
  // Two plots in a row when each gets at least the SDK's 300 px, one column otherwise
  const CELL_FLEX = '1 1 max(300px, calc(50% - 8px))';
  // xTicks: the horizontal tick count asked of the SDK's tick rule at every width (see tickedPlot)
  const PLOTS = Object.freeze([
    { id: 'r-plane', title: 'Reflection on the complex plane', x: 'Re r', y: 'Im r', domains: ['PLANE_AXIS', 'PLANE_AXIS'], aspect: 'equal', xTicks: 5 },
    { id: 'r-spectrum', title: 'Reflected fraction', x: 'δ/κ_ex', y: '|r|²', domains: ['DETUNING_AXIS', 'REFLECTED_AXIS'], xTicks: 5 },
    { id: 'phase-spectrum', title: 'Reflection phase', x: 'δ/κ_ex', y: 'arg r / π', domains: ['DETUNING_AXIS', 'PHASE_AXIS'], xTicks: 5 },
    { id: 'time-trace', title: 'Ring-up and ring-down', x: 't κ_ex', y: 'photons / F, flux / F', domains: ['TIME_AXIS', 'TRACE_AXIS'], xTicks: null }
  ]);
  // The Defaults button's tooltip: the default setting described, as a preset's shows is
  const DEFAULT_SHOWS = 'A tone just off resonance on a cavity with some loss.';

  // A plot narrower than 420 px gets three horizontal ticks from the SDK, which on the detuning range
  // [-4, 4] rounds to a step of 5 and leaves the single label 0 (and on the widened Re r range does the
  // same at some widths). Each plot is therefore drawn with the SDK's own layout and SVG markup at its
  // measured width, with the horizontal tick count it asks for (xTicks; null keeps the SDK's count).
  // ctx.plot still supplies the figure, its title and the legend; its resize observer is replaced by
  // the one here, which redraws when the width changes, as the SDK's does.
  function tickedPlot(ctx, cell, options, xTicks, uid) {
    const chart = ctx.plot(cell, options), svg = chart.svg, figure = svg.parentNode;
    if (typeof chart.destroy === 'function') chart.destroy();
    const legend = figure && typeof figure.querySelector === 'function' ? figure.querySelector('.plot-legend') : null;
    const widthOf = node => (node && typeof node.getBoundingClientRect === 'function' ? node.getBoundingClientRect().width : 0);
    const measure = () => widthOf(figure) || widthOf(cell) || 600;
    const layoutAt = width => { const size = StudyLab.plotLayout(width, options); if (xTicks) size.xTicks = xTicks; return size; };
    let series = [], annotations = [], size = null, stopped = false;
    function render() {
      if (stopped) return;
      const measured = measure();
      size = layoutAt(measured);
      svg.setAttribute('viewBox', `0 0 ${size.width} ${size.height}`);
      svg.innerHTML = StudyLab.plotSVG(series, options, annotations, uid, size);
      const scrolls = measured < size.minWidth;
      if (figure) {
        figure.tabIndex = scrolls ? 0 : -1;
        figure.setAttribute('aria-label', scrolls ? 'Plot; scroll horizontally to see all labels' : options.title);
      }
      if (legend) legend.style.flexDirection = size.narrow ? 'column' : 'row';
    }
    function resize() {
      if (stopped || (size && StudyLab.plotLayout(measure(), options).width === size.width)) return;
      render();
    }
    const host = typeof window !== 'undefined' ? window : null;
    const observer = typeof ResizeObserver === 'function' && figure ? new ResizeObserver(resize) : null;
    if (observer) observer.observe(figure);
    else if (host && typeof host.addEventListener === 'function') host.addEventListener('resize', resize);
    render();
    return {
      svg, figure, layoutAt, resize,
      get size() { return size; },
      update(nextSeries, nextAnnotations = []) {
        series = nextSeries; annotations = nextAnnotations;
        chart.update(series, annotations);      // the SDK's legend
        render();
      },
      destroy() {
        stopped = true;
        if (observer) observer.disconnect();
        else if (host && typeof host.removeEventListener === 'function') host.removeEventListener('resize', resize);
      }
    };
  }

  StudyLab.register('cavity-input-output', function mount(root, ctx) {
    const model = ctx.model;
    const doc = root.ownerDocument || document;
    const make = (tag, parent, className) => {
      const e = doc.createElement(tag);
      if (className) e.className = className;
      if (parent) parent.appendChild(e);
      return e;
    };

    // The equation display at the top of the interactive area: three display blocks, each wrapping
    // on its own (the symbolic r, the substitution with the current values, the result)
    const definition = make('section', root, 'lab-state-definition');
    Object.assign(definition.style, { padding: '16px 20px', minWidth: '0', fontSize: '14px' });
    definition.setAttribute('aria-label', 'The reflection coefficient with the current values');
    definition.setAttribute('aria-live', 'polite');
    const definitionTitle = make('strong', definition);
    const definitionRows = make('div', definition);
    Object.assign(definitionRows.style, { display: 'flex', flexWrap: 'wrap', alignItems: 'center', columnGap: '28px', maxWidth: '100%' });
    const rowNames = ['Symbolic form', 'Current values', 'Result'];
    const rows = rowNames.map(name => {
      const row = make('div', definitionRows);
      Object.assign(row.style, { flex: '0 1 auto', minWidth: '0', maxWidth: '100%', overflowX: 'auto' });
      row.setAttribute('tabindex', '0');
      row.setAttribute('role', 'group');
      row.setAttribute('aria-label', name);
      return row;
    });
    const shownTex = [null, null, null];

    const layout = ctx.layout(root);
    ctx.controls.fromCard(layout.controls);
    // The SDK's Defaults button carries no tooltip; give it the default's description
    if (layout.controls && typeof layout.controls.querySelectorAll === 'function') {
      for (const button of layout.controls.querySelectorAll('.presets button')) {
        if (button.textContent === 'Defaults') button.title = DEFAULT_SHOWS;
      }
    }

    // Fixed frames: each plot is made once with explicit domains and only updated
    const grid = make('div', layout.plots, 'lab-plot-row');
    Object.assign(grid.style, { display: 'flex', flexWrap: 'wrap', gap: '0 16px', alignItems: 'flex-start' });
    const charts = {}, options = {};
    for (const p of PLOTS) {
      const cell = make('div', grid, 'lab-plot-cell');
      Object.assign(cell.style, { flex: CELL_FLEX, minWidth: '0' });
      options[p.id] = {
        title: p.title,
        x: { label: p.x, domain: model[p.domains[0]].slice() },
        y: { label: p.y, domain: model[p.domains[1]].slice() },
        legend: true
      };
      if (p.aspect) options[p.id].aspect = p.aspect;
      charts[p.id] = tickedPlot(ctx, cell, options[p.id], p.xTicks, `${ctx.id}-${p.id}`);
      if (charts[p.id].svg && charts[p.id].svg.setAttribute) charts[p.id].svg.setAttribute('data-output', p.id);
    }

    // The series of each plot, in drawing order
    function series(r) {
      const P = r.plots;
      return {
        'r-plane': [
          { id: 'circle', label: 'all detunings (dash-dot)', role: 'reference', kind: 'line', width: 1.5, dash: DASH_DOT, points: P.plane.circle },
          { id: 'arc', label: 'knob range (solid)', role: 'primary', kind: 'line', width: 2, points: P.plane.arc },
          { id: 'unit-circle', label: `|r| = ${model.UNIT_RADIUS} (long dashes)`, role: 'bound', kind: 'line', width: 1, dash: LONG_DASH, points: P.plane.unit },
          { id: 'current', label: 'this detuning (dot)', role: 'primary', kind: 'scatter', width: 2, points: P.plane.current },
          { id: 'origin', label: 'r = 0 (open circle)', role: 'reference', kind: 'line', width: 1.5, points: P.plane.origin }
        ],
        'r-spectrum': [
          { id: 'reflected', label: 'reflected (solid)', role: 'primary', kind: 'line', width: 2, points: P.spectrum.reflected },
          { id: 'lost', label: 'lost inside (dashed)', role: 'secondary', kind: 'line', width: 2, dash: DASHED, points: P.spectrum.lost },
          { id: 'detuning-marker', label: 'this detuning (long dashes)', role: 'bound', kind: 'line', width: MARKER_WIDTH, dash: LONG_DASH, points: P.spectrum.marker }
        ],
        'phase-spectrum': [
          { id: 'phase', label: 'phase of r (solid)', role: 'primary', kind: 'line', width: 2, points: P.phase.phase },
          { id: 'detuning-marker', label: 'this detuning (long dashes)', role: 'bound', kind: 'line', width: MARKER_WIDTH, dash: LONG_DASH, points: P.phase.marker }
        ],
        'time-trace': [
          { id: 'stored', label: 'stored photons (solid)', role: 'primary', kind: 'line', width: 2, points: P.trace.stored },
          { id: 'output', label: 'output flux (dashed)', role: 'secondary', kind: 'line', width: 2, dash: DASHED, points: P.trace.output },
          { id: 'incident', label: 'incident flux (dash-dot)', role: 'reference', kind: 'line', width: 1.5, dash: DASH_DOT, points: P.trace.incident },
          { id: 'switch-off-marker', label: 'tone stops (long dashes)', role: 'bound', kind: 'line', width: MARKER_WIDTH, dash: LONG_DASH, points: P.trace.marker }
        ]
      };
    }

    let destroyed = false, last = null;
    function draw() {
      if (destroyed) return;
      const r = model.compute(ctx.state.all());
      last = r;
      definitionTitle.textContent = r.definition.title;
      r.definition.rows.forEach((tex, i) => {
        if (tex === shownTex[i]) return;
        rows[i].innerHTML = ctx.tex(tex, { display: true });
        shownTex[i] = tex;
      });
      const s = series(r);
      for (const p of PLOTS) charts[p.id].update(s[p.id], []);
      ctx.readouts(layout.readouts, r.readouts);
      ctx.notes(layout.notes, r.note);
    }

    const unsubscribe = ctx.state.onChange(draw);
    draw();
    return {
      destroy() {
        destroyed = true;
        unsubscribe();
        for (const p of PLOTS) charts[p.id].destroy();
        last = null;
      },
      // For the checks: the plots, their options, the equation display and the last update
      charts, options, DEFAULT_SHOWS, PLOTS,
      definition: { section: definition, title: definitionTitle, rows },
      get last() { return last; }
    };
  });
})();

}).call(window);
