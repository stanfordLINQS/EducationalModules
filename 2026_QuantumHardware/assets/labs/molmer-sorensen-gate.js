/* molmer-sorensen-gate: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['molmer-sorensen-gate'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // Module 13's lab: two ions share one
  // motional mode, driven by two beams at omega_eg +- (omega_m - epsilon), just inside the motional
  // sidebands. In the interaction picture of the free ions and the
  // free oscillator, equation 13.15:
  //   H_I/hbar = (eta Omega / 2)(b^dagger e^{i eps t} + b e^{-i eps t}) S_y,
  //   S_y = sigma_y^(1) + sigma_y^(2), sigma_y = i sigma_- - i sigma_+, eigenvalues s = 2, 0, 0, -2.
  // Its exact propagator, equation 13.17: U = D(alpha(t) S_y) e^{i Phi(t) S_y^2} with
  //   alpha(t) = (eta Omega / 2 eps)(1 - e^{i eps t}), Phi(t) = lambda (t - sin(eps t)/eps),
  //   lambda = eta^2 Omega^2 / 4 eps.
  // The lab draws beta(t) = 2 alpha(t) = r (1 - e^{i eps t}), r = eta Omega / eps, the displacement
  // of the motion for s = 2 (and -beta for s = -2). For thermal motion of mean phonon number nbar,
  // equation 13.18 with a = exp(-(nbar + 1/2)|beta|^2) and c = a^4:
  //   P_gg = (3 + c + 4 a cos 4 Phi)/8, P_ee = (3 + c - 4 a cos 4 Phi)/8, P_eg + P_ge = (1 - c)/4,
  //   fidelity to (|gg> - i|ee>)/sqrt2: F = (3 + c)/8 + (a/2) sin 4 Phi.
  // The effective model, equation 13.16: P_ee = sin^2(2 lambda t) for every nbar.
  // Frequencies are entered as f/2pi in kHz and multiplied by 2pi here; the model works in MHz and
  // microseconds, so angular frequencies are in rad/us. The trap frequency is fixed at 1 MHz; neither
  // the closed form nor the effective model uses it. The full model (equation 13.14 without its
  // optical terms) is never integrated here: at the four presets with data its P_ee is read from
  // full-model.json, which the course's data script computed once offline.
  // Pure arithmetic: no DOM, no storage, no randomness.

  const PI = Math.PI;
  const TAU = 2 * PI;
  const MINUS = '−';
  const IDS = Object.freeze(['rabi', 'eta', 'eps', 'nbar', 't']);
  const RANGES = Object.freeze({
    rabi: Object.freeze([10, 500]), eta: Object.freeze([0.02, 0.30]), eps: Object.freeze([2, 100]),
    nbar: Object.freeze([0, 10]), t: Object.freeze([1, 200])
  });
  const DEFAULTS = Object.freeze({ rabi: 100, eta: 0.10, eps: 20, nbar: 0, t: 100 });
  const TRAP_MHZ = 1;              // omega_m / 2pi, fixed

  // Fixed frames: nothing rescales while a control moves
  const TIME_AXIS = Object.freeze([0, 200]);
  const POPULATION_AXIS = Object.freeze([0, 1]);
  const PHASE_AXIS = Object.freeze([-2.5, 2.5]), PHASE_X = Object.freeze([-5, 5]);

  // Sampling: n = min(20001, max(2001, ceil(20 T (f_eps + 4 f_lambda))))
  // equally spaced times of [0, T], both ends included; at most 2001 samples per loop curve
  const MIN_SAMPLES = 2001;
  const MAX_SAMPLES = 20001;
  const SAMPLES_PER = 20;
  const LOOP_SAMPLES = 2001;
  const MAX_BINS = 2000;           // drawn population curves: at most 2000 bins, each by its extremes
  const MARKERS = 40;              // the full model's markers at t = jT/40, j = 0..40

  // Note thresholds
  const CLOSED = 0.002;            // (a) alpha-end at most 0.002 and eps T/2pi at least 0.98; (b) above
  const CLOSED_LOOPS = 0.98;
  const STRONG_KHZ = 200;          // (c) Omega/2pi >= 200 kHz, Omega/omega_m >= 0.2
  const SPREAD = 0.06;             // (d) eta^2 (2 nbar + 1) >= 0.06
  const K_TOLERANCE = 0.02;        // (h) |K - round(K)| > 0.02 or round(K) = 0
  const RELATIVE = 1e-12;          // a threshold met to rounding counts as met

  // The precomputed full model: the data file and its presets
  const DATA_FILE = 'full-model.json';
  const DATA_PRESETS = Object.freeze(['gate', 'mismatch', 'strong', 'lamb-dicke']);
  const MATCH = 1e-9;              // "equal" to a preset's value: |v - p| <= 1e-9 max(1, |p|)

  const NOTES = Object.freeze({
    a: 'The loops have closed to within 0.002: the motion is nearly back in its initial state, and the populations at $T$ barely depend on the mean phonon number.',
    b: 'The loops are open at $T$: the motion is still displaced, the ions remain entangled with it, and $P_{eg}+P_{ge}$ rises with the mean phonon number.',
    c: 'The drive is not weak against the trap frequency: the carrier terms that equation 13.15 drops no longer average out well.',
    d: 'The motion spreads the light\'s phase: the terms of order $\\eta^2$ that equation 13.15 drops are no longer small.',
    e: 'The displacement leaves the phase-space plot, and the loops are cut at its edge.',
    h: 'The detuning is not $2\\eta\\Omega\\sqrt K$ for a whole number $K$: at the entangling time the loops are open.'
  });

  // Readouts in display order: [id, label, key, decimals, units]; the coupling has its own rule
  const READOUTS = Object.freeze([
    ['lambda', 'Coupling $\\lambda/2\\pi$', 'lambdaKHz', null, null],
    ['loop-period', 'Loop period $2\\pi/\\epsilon$', 'loopPeriod', 2, 'μs'],
    ['phase-time', 'Entangling time of 13.16, $\\pi/8\\lambda$', 'phaseTime', 2, 'μs'],
    ['loops', 'Loops in that time, $K$', 'loops', 3, null],
    ['p-gg', '$P_{gg}$ at $T$', 'pgg', 3, null],
    ['p-ee', '$P_{ee}$ at $T$', 'pee', 3, null],
    ['p-mixed', '$P_{eg}+P_{ge}$ at $T$', 'pmixed', 3, null],
    ['alpha-max', 'Largest displacement $|\\beta|$', 'alphaMax', 3, null],
    ['alpha-end', 'Displacement $|\\beta|$ at $T$', 'alphaEnd', 3, null],
    ['fidelity', 'Fidelity to the entangled state', 'fidelity', 3, null],
    ['p-gg-full', '$P_{gg}$ at $T$, full model', 'pggFull', 3, null],
    ['p-ee-full', '$P_{ee}$ at $T$, full model', 'peeFull', 3, null],
    ['fidelity-full', 'Fidelity, full model', 'fidelityFull', 3, null]
  ]);
  const READOUT_LABELS = Object.freeze(Object.fromEntries(READOUTS.map(([id, label]) => [id, label])));

  // ---------------------------------------------------------------------------
  // Parameters
  // ---------------------------------------------------------------------------

  // Card values (ids of lab.yaml), clamped to their ranges
  function parameters(params) {
    if (params === null || typeof params !== 'object') throw new TypeError('parameters must be an object');
    for (const key of Object.keys(params)) if (!Object.hasOwn(DEFAULTS, key)) throw new RangeError(`Unknown parameter ${key}`);
    const p = { ...DEFAULTS, ...params };
    for (const [key, [lo, hi]] of Object.entries(RANGES)) {
      const v = p[key];
      if (typeof v !== 'number' || !Number.isFinite(v)) throw new TypeError(`${key} must be a finite number`);
      p[key] = Math.min(hi, Math.max(lo, v));
    }
    return p;
  }
  // The model's quantities: f in MHz (cycles per us), angular frequencies in rad/us, T in us
  function internal(p) {
    const fO = p.rabi / 1000, fE = p.eps / 1000, coupling = p.eta * p.rabi;   // eta Omega / 2pi in kHz
    const lambdaKHz = coupling * coupling / (4 * p.eps);             // lambda/2pi = eta^2 f_Omega^2 / 4 f_eps
    return {
      rabi: p.rabi, eta: p.eta, eps: p.eps, nbar: p.nbar, T: p.t,
      fO, fE, omega: TAU * fO, epsilon: TAU * fE,
      r: coupling / p.eps,                                            // eta Omega / eps, the loop radius for s = 2
      lambdaKHz, fL: lambdaKHz / 1000, lambda: TAU * lambdaKHz / 1000,
      K: (p.eps / (2 * coupling)) ** 2                                // eps^2 / 4 eta^2 Omega^2
    };
  }

  // ---------------------------------------------------------------------------
  // The closed form (equations 13.17 and 13.18) and the effective model (13.16)
  // ---------------------------------------------------------------------------

  // beta(t) = r (1 - e^{i eps t}) for s = 2, |beta| = 2 r |sin(eps t / 2)|, and Phi(t)
  function loop(q, t) {
    const x = q.epsilon * t, half = Math.sin(x / 2);
    return {
      re: 2 * q.r * half * half,
      im: -q.r * Math.sin(x),
      modulus: 2 * q.r * Math.abs(half),
      phase: q.lambda * (t - Math.sin(x) / q.epsilon)
    };
  }
  // Populations and fidelity at time t for thermal motion of mean phonon number nbar
  function state(q, t) {
    const l = loop(q, t);
    const a = Math.exp(-(q.nbar + 0.5) * l.modulus * l.modulus), c = a ** 4;
    const c4 = Math.cos(4 * l.phase), s4 = Math.sin(4 * l.phase);
    return {
      pgg: (3 + c + 4 * a * c4) / 8, pee: (3 + c - 4 * a * c4) / 8, pmixed: (1 - c) / 4,
      fidelity: (3 + c) / 8 + a * s4 / 2, a, c, loop: l
    };
  }
  function effective(q, t) {
    const s = Math.sin(2 * q.lambda * t);
    return s * s;
  }
  // The largest |beta| on [0, T], from the closed form
  function largestDisplacement(q) {
    return q.epsilon * q.T >= PI ? 2 * q.r : 2 * q.r * Math.sin(q.epsilon * q.T / 2);
  }
  function sampleCount(q) {
    return Math.min(MAX_SAMPLES, Math.max(MIN_SAMPLES, Math.ceil(SAMPLES_PER * q.T * (q.fE + 4 * q.fL) - 1e-9)));
  }
  const sampleTime = (k, n, T) => (k === n - 1 ? T : k * T / (n - 1));

  // The phase-space curves: beta for s = 2 and -beta for s = -2 at LOOP_SAMPLES times of [0, T]
  function loops(q) {
    const plus = [], minus = [];
    let largestCoordinate = 0, largestRe = 0, largestIm = 0;
    for (let k = 0; k < LOOP_SAMPLES; k++) {
      const l = loop(q, sampleTime(k, LOOP_SAMPLES, q.T));
      plus.push([l.re, l.im]);
      minus.push([-l.re, -l.im]);
      largestCoordinate = Math.max(largestCoordinate, Math.abs(l.re), Math.abs(l.im));
      largestRe = Math.max(largestRe, Math.abs(l.re));
      largestIm = Math.max(largestIm, Math.abs(l.im));
    }
    return { plus, minus, largestCoordinate, largestRe, largestIm };
  }

  // ---------------------------------------------------------------------------
  // The precomputed full model
  // ---------------------------------------------------------------------------

  const matches = (v, p) => typeof p === 'number' && Math.abs(v - p) <= MATCH * Math.max(1, Math.abs(p));
  // The data set whose five control values equal the current ones, or null; recomputed on every call
  function dataset(p, data) {
    if (!data || !Array.isArray(data.presets)) return null;
    for (const entry of data.presets) {
      if (!entry || !DATA_PRESETS.includes(entry.id) || !entry.values) continue;
      if (IDS.every(id => matches(p[id], entry.values[id]))) return entry;
    }
    return null;
  }
  function fullSeries(entry) {
    const M = entry.steps, T = entry.values.t, pee = entry.p_ee;
    const line = pee.map((v, k) => [k === M ? T : k * T / M, v]);
    const markers = [];
    for (let j = 0; j <= MARKERS; j++) {
      const k = j * M / MARKERS;
      markers.push([j === MARKERS ? T : j * T / MARKERS, pee[k]]);
    }
    return { line, markers };
  }

  // ---------------------------------------------------------------------------
  // Readouts, notes and the equation display
  // ---------------------------------------------------------------------------

  // Fixed decimals; negatives with U+2212; a value that rounds to zero prints without a sign
  function formatFixed(value, digits) {
    if (value === null || value === undefined) return 'n/a';
    if (!Number.isFinite(value)) return '—';
    const s = Math.abs(value).toFixed(digits);
    if (Number(s) === 0) return s;
    return value < 0 ? MINUS + s : s;
  }
  // Three significant digits without an exponent
  function sig3(value) {
    const r = Number(value.toPrecision(3));
    const decimals = r === 0 ? 2 : Math.max(0, 2 - Math.floor(Math.log10(Math.abs(r))));
    return formatFixed(r, decimals);
  }
  // A frequency given in kHz: three significant digits, in Hz below 1 kHz and in kHz otherwise
  function frequency(kHz) {
    const hz = Number((kHz * 1000).toPrecision(3));
    if (Math.abs(hz) < 1000) return { value: sig3(kHz * 1000), units: 'Hz' };
    return { value: sig3(kHz), units: 'kHz' };
  }
  function readouts(values) {
    return READOUTS.map(([id, label, key, digits, units]) => {
      if (id === 'lambda') {
        const f = frequency(values.lambdaKHz);
        return { id, label, value: f.value, units: f.units };
      }
      const item = { id, label, value: formatFixed(values[key], digits) };
      if (units && item.value !== 'n/a') item.units = units;
      return item;
    });
  }
  const atLeast = (x, threshold) => x >= threshold * (1 - RELATIVE);

  // Each note is true of the displayed state
  function notes(q, values) {
    const out = [];
    const loopsAtT = q.fE * q.T;                       // eps T / 2pi
    if (values.alphaEnd <= CLOSED && atLeast(loopsAtT, CLOSED_LOOPS)) out.push('a');
    if (values.alphaEnd > CLOSED) out.push('b');
    if (atLeast(q.rabi, STRONG_KHZ)) out.push('c');
    if (atLeast(q.eta * q.eta * (2 * q.nbar + 1), SPREAD)) out.push('d');
    if (values.largestRe > PHASE_X[1] || values.largestIm > PHASE_AXIS[1]) out.push('e');
    const whole = Math.round(q.K);
    if (Math.abs(q.K - whole) > K_TOLERANCE || whole === 0) out.push('h');
    return out;
  }

  // Up to two decimals, no trailing zeros, no negative zero
  const trim = v => String(Math.abs(Math.round(v * 100) / 100));
  function definition(q) {
    const coupling = frequency(q.eta * q.rabi / 2), lambda = frequency(q.lambdaKHz);
    const unit = u => `\\ \\mathrm{${u}}`;
    return {
      title: 'The interaction, the effective model and the start',
      tex: '\\begin{gathered}' +
        `\\hat H_I/\\hbar=2\\pi\\times${coupling.value}${unit(coupling.units)}\\,\\bigl(\\hat b^\\dagger e^{i\\epsilon t}+\\hat b\\,e^{-i\\epsilon t}\\bigr)\\hat S_y,\\qquad\\epsilon/2\\pi=${trim(q.eps)}${unit('kHz')}\\\\` +
        `\\hat H_{\\mathrm{eff}}/\\hbar=-2\\pi\\times${lambda.value}${unit(lambda.units)}\\,\\hat S_y^2\\\\` +
        `|gg\\rangle,\\ \\text{thermal motion with }\\bar n=${trim(q.nbar)}` +
        '\\end{gathered}'
    };
  }

  // ---------------------------------------------------------------------------
  // One update
  // ---------------------------------------------------------------------------

  // Everything but the population curves: the readouts, the notes and the loops
  function summary(params = {}, data = null) {
    const p = parameters(params), q = internal(p);
    const end = state(q, q.T), loopCurves = loops(q), entry = dataset(p, data);
    const values = {
      lambdaKHz: q.lambdaKHz, loopPeriod: 1 / q.fE, phaseTime: 1 / (16 * q.fL), loops: q.K,
      pgg: end.pgg, pee: end.pee, pmixed: end.pmixed, fidelity: end.fidelity,
      alphaMax: largestDisplacement(q), alphaEnd: end.loop.modulus,
      pggFull: entry ? entry.end.p_gg : null, peeFull: entry ? entry.end.p_ee : null,
      fidelityFull: entry ? entry.end.fidelity : null,
      phaseEnd: end.loop.phase, largestCoordinate: loopCurves.largestCoordinate,
      largestRe: loopCurves.largestRe, largestIm: loopCurves.largestIm
    };
    const noteIds = notes(q, values);
    return {
      params: p, q, values, entry, loops: loopCurves, end,
      readouts: readouts(values), notes: noteIds, note: noteIds.map(id => NOTES[id]).join(' '),
      definition: definition(q)
    };
  }

  // Min/max decimation of a uniformly sampled curve into at most MAX_BINS bins, ends kept
  function decimate(values, T, n, bins = MAX_BINS) {
    if (n <= 2 * bins) return Array.from(values, (v, k) => [sampleTime(k, n, T), v]);
    const out = [];
    for (let b = 0; b < bins; b++) {
      const i0 = Math.floor(b * n / bins), i1 = Math.floor((b + 1) * n / bins);
      let lo = i0, hi = i0;
      for (let i = i0 + 1; i < i1; i++) { if (values[i] < values[lo]) lo = i; if (values[i] > values[hi]) hi = i; }
      const first = Math.min(lo, hi), second = Math.max(lo, hi);
      if (b === 0 && first !== 0) out.push([0, values[0]]);
      out.push([sampleTime(first, n, T), values[first]]);
      if (second !== first) out.push([sampleTime(second, n, T), values[second]]);
      if (b === bins - 1 && second !== n - 1) out.push([T, values[n - 1]]);
    }
    return out;
  }

  // The full update: the summary and every drawn curve
  function compute(params = {}, data = null) {
    const s = summary(params, data), q = s.q, n = sampleCount(q), T = q.T;
    const pee = new Float64Array(n), pgg = new Float64Array(n), pmixed = new Float64Array(n), peeEffective = new Float64Array(n);
    for (let k = 0; k < n; k++) {
      const t = sampleTime(k, n, T), x = state(q, t);
      pee[k] = x.pee; pgg[k] = x.pgg; pmixed[k] = x.pmixed; peeEffective[k] = effective(q, t);
    }
    const full = s.entry ? fullSeries(s.entry) : null;
    const endPlus = [s.end.loop.re, s.end.loop.im];
    return {
      ...s, samples: n,
      curves: { pee, pgg, pmixed, peeEffective },
      plots: {
        populations: {
          pee: decimate(pee, T, n), pgg: decimate(pgg, T, n), pmixed: decimate(pmixed, T, n),
          peeEffective: decimate(peeEffective, T, n),
          full: full ? full.line : null, fullMarkers: full ? full.markers : null, duration: T
        },
        phase: {
          plus: s.loops.plus, minus: s.loops.minus, origin: [[0, 0]],
          endPlus: [endPlus], endMinus: [[-endPlus[0], -endPlus[1]]]
        }
      },
      axes: { time: TIME_AXIS, population: POPULATION_AXIS, phase: { x: PHASE_X, y: PHASE_AXIS } }
    };
  }

  return {
    PI, TAU, MINUS, IDS, RANGES, DEFAULTS, TRAP_MHZ, TIME_AXIS, POPULATION_AXIS, PHASE_AXIS, PHASE_X,
    MIN_SAMPLES, MAX_SAMPLES, SAMPLES_PER, LOOP_SAMPLES, MAX_BINS, MARKERS,
    CLOSED, CLOSED_LOOPS, STRONG_KHZ, SPREAD, K_TOLERANCE, DATA_FILE, DATA_PRESETS, MATCH,
    NOTES, READOUTS, READOUT_LABELS,
    parameters, internal, loop, state, effective, largestDisplacement, sampleCount, loops,
    dataset, fullSeries, formatFixed, sig3, frequency, readouts, notes, definition, summary, decimate, compute
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // Roles and line styles. Populations: the closed-form P_ee
  // plot-primary solid 2 px, P_gg plot-input dash-dot 8 3 2 3, P_eg + P_ge plot-tertiary dotted
  // 2 3, the effective P_ee plot-secondary dashed 6 4 drawn over the exact one, and, only while the
  // five controls equal one of the four presets with data, the precomputed full model's P_ee
  // plot-reference dotted 2 3 with a companion scatter of filled circles at t = jT/40 (one legend
  // entry, "full model (presets), dotted with dots"); the marker at T is the SDK's vline. Phase
  // space: the s = 2 displacement plot-primary solid, s = -2 plot-secondary dashed 6 4, s = 0 a
  // plot-reference point at the origin, the end points at T as dots in the colors of their curves.
  // Each legend label names its line style. Both plots are made once with fixed domains and only
  // updated, so nothing rescales while a control is dragged; the SDK clips every series at the plot
  // area. The active data set is recomputed from the current values after every change of a
  // control (the engine keeps no preset state).
  const DASH_DOT = '8 3 2 3';
  const DASHED = '6 4';
  const DOTTED = '2 3';
  const TIME_LABEL = 't (μs)';
  const OPTIONS = Object.freeze({
    populations: { title: 'Populations', y: 'population' },
    'phase-space': { title: 'Motion in phase space', x: 'Re β', y: 'Im β' }
  });

  // The SDK's legend lists every series; a companion (the markers of a curve) shares its curve's
  // entry, so its legend item is removed after each update
  function pruneLegend(chart, series) {
    const figure = chart.svg && chart.svg.parentNode;
    const legend = figure && typeof figure.querySelector === 'function' ? figure.querySelector('.plot-legend') : null;
    if (!legend) return;
    const items = Array.from(legend.children);
    series.forEach((s, i) => { if (s.companion && items[i]) items[i].remove(); });
  }

  StudyLab.register('molmer-sorensen-gate', function mount(root, ctx) {
    const model = ctx.model;
    const data = ctx.data ? ctx.data[model.DATA_FILE] || null : null;
    const doc = root.ownerDocument || document;
    const make = (tag, parent, className) => {
      const e = doc.createElement(tag);
      if (className) e.className = className;
      if (parent) parent.appendChild(e);
      return e;
    };

    // The equation display stays at the top of the interactive area (the pattern of Modules 9 to 12)
    const definition = make('section', root, 'lab-state-definition');
    Object.assign(definition.style, { padding: '16px 20px', minWidth: '0', fontSize: '14px' });
    definition.setAttribute('aria-label', 'Interaction with the current values');
    definition.setAttribute('aria-live', 'polite');
    const definitionTitle = make('strong', definition);
    const definitionEquation = make('div', definition);
    Object.assign(definitionEquation.style, { maxWidth: '100%', overflowX: 'auto' });
    definitionEquation.setAttribute('tabindex', '0');
    definitionEquation.setAttribute('role', 'group');
    definitionEquation.setAttribute('aria-label', 'Equation with the current values');
    let definitionTex = null;

    const layout = ctx.layout(root);
    ctx.controls.fromCard(layout.controls);

    // Fixed frames: each plot is made once with explicit domains and only updated
    const charts = {
      populations: ctx.plot(layout.plots, {
        title: OPTIONS.populations.title,
        x: { label: TIME_LABEL, domain: model.TIME_AXIS.slice() },
        y: { label: OPTIONS.populations.y, domain: model.POPULATION_AXIS.slice() },
        legend: true
      }),
      'phase-space': ctx.plot(layout.plots, {
        title: OPTIONS['phase-space'].title,
        x: { label: OPTIONS['phase-space'].x, domain: model.PHASE_X.slice() },
        y: { label: OPTIONS['phase-space'].y, domain: model.PHASE_AXIS.slice() },
        aspect: 'equal',
        legend: true
      })
    };
    for (const [id, chart] of Object.entries(charts)) if (chart.svg && chart.svg.setAttribute) chart.svg.setAttribute('data-output', id);

    // The series of each plot, in drawing order; the full model only while a preset with data is active
    function series(r) {
      const p = r.plots.populations, ph = r.plots.phase;
      const populations = [
        { id: 'pee', label: 'P_ee (solid)', role: 'primary', kind: 'line', width: 2, points: p.pee },
        { id: 'pgg', label: 'P_gg (dash-dot)', role: 'input', kind: 'line', width: 2, dash: DASH_DOT, points: p.pgg },
        { id: 'pmixed', label: 'P_eg + P_ge (dotted)', role: 'tertiary', kind: 'line', width: 2, dash: DOTTED, points: p.pmixed },
        { id: 'pee-effective', label: 'P_ee effective (dashed)', role: 'secondary', kind: 'line', width: 2, dash: DASHED, points: p.peeEffective }
      ];
      if (p.full) {
        populations.push({ id: 'pee-full', label: 'full model (presets), dotted with dots', role: 'reference', kind: 'line', width: 1.5, dash: DOTTED, points: p.full });
        populations.push({ id: 'pee-full-markers', label: 'full model (presets), dotted with dots', role: 'reference', kind: 'scatter', width: 1.5, points: p.fullMarkers, companion: true });
      }
      const phase = [
        { id: 'loop-plus', label: 's = 2 (solid)', role: 'primary', kind: 'line', width: 2, points: ph.plus },
        { id: 'loop-minus', label: 's = −2 (dashed)', role: 'secondary', kind: 'line', width: 2, dash: DASHED, points: ph.minus },
        { id: 'origin', label: 's = 0 (point)', role: 'reference', kind: 'scatter', width: 3, points: ph.origin },
        { id: 'end-plus', label: 's = 2 at T (dot)', role: 'primary', kind: 'scatter', width: 2, points: ph.endPlus, companion: true },
        { id: 'end-minus', label: 's = −2 at T (dot)', role: 'secondary', kind: 'scatter', width: 2, points: ph.endMinus, companion: true }
      ];
      return { populations, 'phase-space': phase };
    }
    const annotations = r => ({ populations: [{ type: 'vline', x: r.plots.populations.duration, label: 'T' }], 'phase-space': [] });

    let destroyed = false, last = null;
    function draw() {
      if (destroyed) return;
      const r = model.compute(ctx.state.all(), data);
      last = r;
      if (r.definition.tex !== definitionTex) {
        definitionTitle.textContent = r.definition.title;
        definitionEquation.innerHTML = ctx.tex(r.definition.tex, { display: true });
        definitionTex = r.definition.tex;
      }
      const s = series(r), a = annotations(r);
      for (const id of Object.keys(charts)) {
        charts[id].update(s[id], a[id]);
        pruneLegend(charts[id], s[id]);
      }
      ctx.readouts(layout.readouts, r.readouts);
      ctx.notes(layout.notes, r.note);
    }

    const unsubscribe = ctx.state.onChange(draw);
    draw();
    return {
      destroy() {
        destroyed = true;
        unsubscribe();
        last = null;
      },
      // For the checks: the plots, the equation display and the last update
      charts, data, definition: { section: definition, title: definitionTitle, equation: definitionEquation },
      get last() { return last; }
    };
  });
})();

}).call(window);
