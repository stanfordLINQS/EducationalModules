/* dephasing-bloch: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['dephasing-bloch'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // Dephasing as an average over runs (m7, plan section 7 as amended by section 13).
  // hbar = 1. For runs j = 0, ..., N - 1, each starting in |+>, equation 7.1 (eq-m7-01) gives
  //   U_j(t) = exp(i (Delta/2) sigma_z t - i theta_j(t) sigma_z),
  //   m_j(t) = (cos phi_j, sin phi_j, 0),  phi_j = 2 theta_j(t) - Delta t,
  //   mbar(t) = (1/N) sum_j m_j(t),
  // with theta_j(t) = int_0^t eta_z,j sampled on the grid t_k = k h, h = 0.01 us, k = 0..1000.
  // White noise (tau_c = 0): theta_{k+1} = theta_k + sqrt(h/(2 T2)) xi_2, the Markov variance
  // gamma_phi h/2 of equation 7.6 (eq-m7-06) over one step.
  // Correlated noise (tau_c > 0): eta_z is the stationary Ornstein-Uhlenbeck process of
  // equation 7.9, variance s^2 = 1/(4 T2 tau_c), started from eta_0 = s z_0, and the pair
  // (eta, theta) advances by its exact one-step Gaussian update (plan section 7):
  //   x = h/tau_c, a = e^{-x}, s1^2 = s^2 (1 - a^2), c = s^2 tau_c (1 - a)^2,
  //   v2 = 2 s^2 tau_c^2 f(x), f(x) = x - 2(1 - e^{-x}) + (1/2)(1 - e^{-2x})
  //   (for x < 0.01 the series x^3/3 - x^4/4 + 7x^5/60 - x^6/24),
  //   theta_{k+1} = theta_k + tau_c (1 - a) eta_k + (c/s1) xi_1 + sqrt(v2 - c^2/s1^2) xi_2,
  //   eta_{k+1} = a eta_k + s1 xi_1,
  // so the runs' phase variance follows equation 7.10 (eq-m7-add-ou-variance) at every grid time.
  // Pseudo-random numbers: mulberry32, one stream per run with seed (20261114 + 2654435761 j)
  // mod 2^32; normals by Box-Muller in pairs, u1 = 1 - rand(), u2 = rand(),
  // (r cos 2 pi u2, r sin 2 pi u2), r = sqrt(-2 ln u1); per run one pair for z_0 (its first
  // member used), then one pair (xi_1, xi_2) per step, also for white noise (which uses xi_2).
  // Predictions: e^{-t/T2} from the master equation (eq-m7-04) and e^{-2<theta^2>} from the
  // Gaussian average (eq-m7-add-coherence), with <theta^2> = t/(2 T2) for tau_c = 0 and
  // equation 7.10 otherwise. Lab units: times in microseconds, Delta = 2 pi (Delta/2pi in MHz).
  // Pure functions only: no DOM, no storage, no hidden randomness (the seeds are fixed).

  const TWO_PI = 2 * Math.PI;
  const H = 0.01;                    // grid step, microseconds
  const STEPS_PER_US = 100;          // 1/h, so that t_k = k/100 is correctly rounded
  const STEPS = 1000;                // t_k = k h for k = 0..1000, from 0 to 10 microseconds
  const POINTS = STEPS + 1;
  const SEED = 20261114, SEED_STRIDE = 2654435761, TWO_32 = 4294967296;
  const SERIES_BELOW = 0.01;         // f(x) by its series below this x
  // A correlation time below this (not reachable with the control's 0.05 step) is the white limit.
  const WHITE_BELOW = 1e-9;
  const RANGES = Object.freeze({
    t2: Object.freeze([0.5, 10]),
    'tau-c': Object.freeze([0, 4]),
    runs: Object.freeze([1, 200]),
    time: Object.freeze([0, 10]),
    detuning: Object.freeze([-1, 1])
  });
  const DEFAULTS = Object.freeze({ t2: 2, 'tau-c': 0, runs: 40, time: 1.5, detuning: 0 });
  // Fixed frames (Amir, 2026-11-14): nothing rescales while a control is dragged.
  const VIEW_AXIS = Object.freeze([-1.15, 1.15]);
  const TIME_AXIS = Object.freeze([0, 10]);
  const VALUE_AXIS = Object.freeze([-1.05, 1.05]);
  const CIRCLE_POINTS = 241;         // the unit circle and the circle of the Gaussian prediction
  const DOT_RADIUS = 0.04;           // open dots of the runs, in data units (equal scales)
  const DOT_POINTS = 13;             // 12 chords per open dot
  const MINUS = '−';
  const NOTES = Object.freeze({
    white: 'With white noise the two predictions are the same curve.',
    oneRun: 'With one run the average is that run\'s vector, of length 1: a single run is a pure state.',
    sampling: 'The predicted length is below $1/\\sqrt N$, the typical length of an average of $N$ randomly directed unit vectors, so the plotted length mostly shows the finite number of runs.'
  });

  // ---------------------------------------------------------------------------
  // Parameters
  // ---------------------------------------------------------------------------

  // Clamp to the ranges; N is a whole number of runs.
  function parameters(params = {}) {
    if (params === null || typeof params !== 'object' || Array.isArray(params)) throw new TypeError('Parameters must be an object.');
    for (const id of Object.keys(params))
      if (!Object.prototype.hasOwnProperty.call(DEFAULTS, id)) throw new RangeError('Unknown parameter: ' + id);
    const p = Object.assign({}, DEFAULTS, params);
    const out = {};
    for (const id of Object.keys(RANGES)) {
      const v = p[id];
      if (typeof v !== 'number' || !Number.isFinite(v)) throw new TypeError(id + ' must be a finite number.');
      out[id] = Math.min(RANGES[id][1], Math.max(RANGES[id][0], v));
    }
    out.runs = Math.round(out.runs);
    return out;
  }

  // The grid index of a time: the nearest t_k.
  const gridIndex = t => Math.min(STEPS, Math.max(0, Math.round(t * STEPS_PER_US)));
  const gridTime = k => k / STEPS_PER_US;

  // ---------------------------------------------------------------------------
  // Pseudo-random numbers (plan section 7)
  // ---------------------------------------------------------------------------

  // mulberry32: a 32-bit state advanced by 0x6D2B79F5, mixed, returned in [0, 1).
  function mulberry32(seed) {
    let a = seed >>> 0;
    return function rand() {
      a = (a + 0x6D2B79F5) | 0;
      let t = Math.imul(a ^ (a >>> 15), 1 | a);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
      return ((t ^ (t >>> 14)) >>> 0) / TWO_32;
    };
  }

  // Run j's seed, (20261114 + 2654435761 j) mod 2^32 (exact in doubles for j < 3e6).
  function runSeed(j) {
    if (!Number.isInteger(j) || j < 0 || j > 3e6) throw new RangeError('Run index must be a whole number from 0 to 3e6.');
    return (SEED + SEED_STRIDE * j) % TWO_32;
  }

  // Box-Muller: u1 = 1 - rand() lies in (0, 1], so the logarithm is finite.
  function normalPair(rand) {
    const u1 = 1 - rand(), u2 = rand();
    const r = Math.sqrt(-2 * Math.log(u1));
    return [r * Math.cos(TWO_PI * u2), r * Math.sin(TWO_PI * u2)];
  }

  // ---------------------------------------------------------------------------
  // The exact one-step update
  // ---------------------------------------------------------------------------

  // f(x) = x - 2(1 - e^{-x}) + (1/2)(1 - e^{-2x}), with 1 - e^{-y} written as -expm1(-y).
  const fDirect = x => x + 2 * Math.expm1(-x) - 0.5 * Math.expm1(-2 * x);
  const fSeries = x => x * x * x * (1 / 3 - x * (1 / 4 - x * (7 / 60 - x / 24)));
  const f = x => (x < SERIES_BELOW ? fSeries(x) : fDirect(x));

  const isWhite = tauC => tauC < WHITE_BELOW;

  // The coefficients of one step of length h. White noise: theta gains sd * xi_2. Correlated
  // noise: theta gains gain * eta_k + b1 * xi_1 + b2 * xi_2 and eta becomes a * eta_k + s1 * xi_1.
  // 1 - a and 1 - a^2 are computed with expm1, which equals the plan's formulas without cancellation.
  function stepCoefficients(t2, tauC) {
    if (isWhite(tauC)) return { white: true, sd: Math.sqrt(H / (2 * t2)) };
    const s2 = 1 / (4 * t2 * tauC), x = H / tauC, a = Math.exp(-x);
    const oneMinusA = -Math.expm1(-x), oneMinusA2 = -Math.expm1(-2 * x);
    const s1 = Math.sqrt(s2 * oneMinusA2);
    const c = s2 * tauC * oneMinusA * oneMinusA;
    const v2 = 2 * s2 * tauC * tauC * f(x);
    const b1 = c / s1;
    return { white: false, s: Math.sqrt(s2), s2, x, a, s1, c, v2, gain: tauC * oneMinusA, b1, b2: Math.sqrt(v2 - b1 * b1) };
  }

  // One run: theta on the whole grid (and eta for correlated noise), from run j's own stream.
  // The step loops write normalPair out in place (the same operations, without a new array
  // per step); white noise draws both uniforms of each pair and uses only xi_2.
  function simulateRun(j, t2, tauC) {
    const rand = mulberry32(runSeed(j));
    const z0 = normalPair(rand)[0];
    const co = stepCoefficients(t2, tauC);
    const theta = new Float64Array(POINTS);
    if (co.white) {
      const sd = co.sd;
      for (let k = 0; k < STEPS; k++) {
        const u1 = 1 - rand(), u2 = rand();
        theta[k + 1] = theta[k] + sd * (Math.sqrt(-2 * Math.log(u1)) * Math.sin(TWO_PI * u2));
      }
      return { theta, eta: null, z0 };
    }
    const eta = new Float64Array(POINTS);
    const { gain, b1, b2, a, s1 } = co;
    eta[0] = co.s * z0;
    for (let k = 0; k < STEPS; k++) {
      const u1 = 1 - rand(), u2 = rand();
      const r = Math.sqrt(-2 * Math.log(u1));
      const xi1 = r * Math.cos(TWO_PI * u2), xi2 = r * Math.sin(TWO_PI * u2);
      theta[k + 1] = theta[k] + gain * eta[k] + b1 * xi1 + b2 * xi2;
      eta[k + 1] = a * eta[k] + s1 * xi1;
    }
    return { theta, eta, z0 };
  }

  // ---------------------------------------------------------------------------
  // Predictions
  // ---------------------------------------------------------------------------

  // <theta^2(t)>: t/(2 T2) for white noise (equation 7.6), equation 7.10 otherwise,
  // (tau_c/(2 T2)) (x - 1 + e^{-x}) with x = t/tau_c, written as x + expm1(-x).
  function phaseVariance(t, t2, tauC) {
    if (isWhite(tauC)) return t / (2 * t2);
    const x = t / tauC;
    return tauC / (2 * t2) * (x + Math.expm1(-x));
  }
  const markovLength = (t, t2) => Math.exp(-t / t2);
  const gaussianLength = (t, t2, tauC) => Math.exp(-2 * phaseVariance(t, t2, tauC));

  // ---------------------------------------------------------------------------
  // Runs, averages and curves (cached by the view: the runs change only with T2, tau_c and N,
  // the averages also with the detuning)
  // ---------------------------------------------------------------------------

  const simulationKey = p => `${p.t2}|${p['tau-c']}|${p.runs}`;
  const curveKey = p => `${simulationKey(p)}|${p.detuning}`;

  function simulate(p) {
    const t2 = p.t2, tauC = p['tau-c'], N = p.runs;
    const theta = new Array(N);
    for (let j = 0; j < N; j++) theta[j] = simulateRun(j, t2, tauC).theta;
    const times = new Float64Array(POINTS), markov = new Float64Array(POINTS), gaussian = new Float64Array(POINTS);
    for (let k = 0; k < POINTS; k++) {
      times[k] = gridTime(k);
      markov[k] = markovLength(times[k], t2);
      gaussian[k] = gaussianLength(times[k], t2, tauC);
    }
    return {
      key: simulationKey(p), t2, tauC, runs: N, white: isWhite(tauC), theta, times, markov, gaussian,
      plots: {
        markov: Array.from(times, (t, k) => [t, markov[k]]),
        gaussian: Array.from(times, (t, k) => [t, gaussian[k]])
      }
    };
  }

  // The azimuth of run j at grid index k: phi = 2 theta_j(t_k) - Delta t_k.
  const azimuth = (theta, k, omega, t) => 2 * theta[k] - omega * t;

  // The average of the runs' vectors at every grid time, each run's vector computed directly.
  function averageCurve(sim, detuning) {
    const omega = TWO_PI * detuning, N = sim.runs;
    const mx = new Float64Array(POINTS), my = new Float64Array(POINTS), length = new Float64Array(POINTS);
    for (let k = 0; k < POINTS; k++) {
      const t = sim.times[k];
      let sx = 0, sy = 0;
      for (let j = 0; j < N; j++) {
        const phi = azimuth(sim.theta[j], k, omega, t);
        sx += Math.cos(phi); sy += Math.sin(phi);
      }
      mx[k] = sx / N; my[k] = sy / N; length[k] = Math.hypot(mx[k], my[k]);
    }
    return {
      key: `${sim.key}|${detuning}`, detuning, omega, mx, my, length,
      plots: {
        length: Array.from(sim.times, (t, k) => [t, length[k]]),
        mx: Array.from(sim.times, (t, k) => [t, mx[k]])
      }
    };
  }

  // ---------------------------------------------------------------------------
  // Formatting (plan section 4 rounding rule: lab readouts to three decimals)
  // ---------------------------------------------------------------------------

  // Fixed decimals with a true minus sign (U+2212); a value that rounds to zero prints
  // without a sign, so no readout shows "−0.000".
  function formatFixed(value, digits) {
    if (!Number.isFinite(value)) return '—';
    const s = Math.abs(value).toFixed(digits);
    if (Number(s) === 0) return s;
    return value < 0 ? MINUS + s : s;
  }

  // Readouts named in words, with the stable ids of plan section 7.
  function readouts(r) {
    return [
      { id: 'mean-x', label: 'Average Bloch vector, $x$ component', value: formatFixed(r.mean[0], 3) },
      { id: 'mean-y', label: 'Average Bloch vector, $y$ component', value: formatFixed(r.mean[1], 3) },
      { id: 'mean-z', label: 'Average Bloch vector, $z$ component', value: formatFixed(r.mean[2], 3) },
      { id: 'length', label: 'Length of the average, $|\\bar{\\mathbf m}|$', value: formatFixed(r.length, 3) },
      { id: 'markov', label: 'Master-equation prediction, $e^{-t/T_2}$', value: formatFixed(r.markov, 3) },
      { id: 'gaussian', label: 'Gaussian prediction, $e^{-2\\langle\\theta^2\\rangle_\\eta}$', value: formatFixed(r.gaussian, 3) },
      { id: 'purity', label: 'Purity of the averaged state, $(1+|\\bar{\\mathbf m}|^2)/2$', value: formatFixed(r.purity, 3) },
      { id: 'phase-variance', label: 'Phase variance of the noise model, $\\langle\\theta^2(t)\\rangle_\\eta$ in rad²', value: formatFixed(r.phaseVariance, 3) }
    ];
  }

  // Each sentence is true of the displayed run; order (a), (b), (c); no other messages.
  function notes(r) {
    const parts = [];
    if (r.white) parts.push(NOTES.white);
    if (r.params.runs === 1) parts.push(NOTES.oneRun);
    if (r.params.runs >= 2 && r.time > 0 && r.gaussian < 1 / Math.sqrt(r.params.runs)) parts.push(NOTES.sampling);
    return parts;
  }

  // ---------------------------------------------------------------------------
  // Plot data
  // ---------------------------------------------------------------------------

  const circle = radius => Array.from({ length: CIRCLE_POINTS }, (_, k) => {
    const a = TWO_PI * k / (CIRCLE_POINTS - 1);
    return [radius * Math.cos(a), radius * Math.sin(a)];
  });
  const UNIT_CIRCLE = Object.freeze(circle(1).map(p => Object.freeze(p)));

  // Open dots as small closed polygons, separated by breaks (the SDK fills scatter markers).
  function openDots(points) {
    const out = [];
    points.forEach(([x, y], i) => {
      if (i) out.push([NaN, NaN]);
      for (let q = 0; q < DOT_POINTS; q++) {
        const a = TWO_PI * q / (DOT_POINTS - 1);
        out.push([x + DOT_RADIUS * Math.cos(a), y + DOT_RADIUS * Math.sin(a)]);
      }
    });
    return out;
  }

  // ---------------------------------------------------------------------------
  // One update. `previous` (an earlier result of compute) lends its runs and averages when
  // T2, tau_c and N (and, for the averages, the detuning) are unchanged; the result is the same.
  // ---------------------------------------------------------------------------

  function compute(params = {}, previous = null) {
    const p = parameters(params);
    const sim = previous && previous.simulation && previous.simulation.key === simulationKey(p)
      ? previous.simulation : simulate(p);
    const curve = previous && previous.curve && previous.curve.key === curveKey(p)
      ? previous.curve : averageCurve(sim, p.detuning);
    const k = gridIndex(p.time), t = gridTime(k), N = p.runs, omega = TWO_PI * p.detuning;

    // The runs' vectors at the current time, each (cos phi, sin phi, 0).
    const runs = new Array(N);
    for (let j = 0; j < N; j++) {
      const phi = azimuth(sim.theta[j], k, omega, t);
      runs[j] = [Math.cos(phi), Math.sin(phi), 0];
    }
    const mean = [curve.mx[k], curve.my[k], 0];
    const length = curve.length[k];
    const variance = phaseVariance(t, sim.t2, sim.tauC);
    const markov = sim.markov[k], gaussian = sim.gaussian[k];
    const path = new Array(k + 1);
    for (let i = 0; i <= k; i++) path[i] = [curve.mx[i], curve.my[i]];

    const result = {
      params: p, index: k, time: t, white: sim.white,
      simulation: sim, curve,
      runs, mean, length, markov, gaussian,
      purity: (1 + length * length) / 2,
      phaseVariance: variance,
      plots: {
        top: {
          circle: UNIT_CIRCLE,
          gaussianCircle: circle(gaussian),
          runs: openDots(runs),
          path,
          arrow: length > 1e-9 ? [[0, 0, mean[0], mean[1]]] : []
        },
        coherence: {
          length: curve.plots.length,
          mx: curve.plots.mx,
          markov: sim.plots.markov,
          gaussian: sim.plots.gaussian,
          current: [t, length]
        },
        viewDomain: VIEW_AXIS, timeDomain: TIME_AXIS, valueDomain: VALUE_AXIS
      }
    };
    result.readouts = readouts(result);
    result.notes = notes(result);
    result.note = result.notes.join(' ');
    return result;
  }

  return {
    DEFAULTS, RANGES, VIEW_AXIS, TIME_AXIS, VALUE_AXIS, H, STEPS, POINTS, SEED, SEED_STRIDE,
    SERIES_BELOW, WHITE_BELOW, CIRCLE_POINTS, DOT_RADIUS, DOT_POINTS, NOTES,
    parameters, gridIndex, gridTime, mulberry32, runSeed, normalPair,
    fDirect, fSeries, f, stepCoefficients, simulateRun, phaseVariance, markovLength, gaussianLength,
    simulationKey, simulate, averageCurve, formatFixed, readouts, notes, openDots, compute
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // Roles as in the module's figures (plan/figures-m7.md, shared contract): the average over
  // runs is primary and solid (arrow and curve); the master-equation result e^{-t/T2} is the
  // reference, dashed 6 4, in the lower plot only; the Gaussian prediction e^{-2<theta^2>} is
  // secondary, long dashes 12 5, in both plots (the top view shows it alone, plan section 14
  // item 10); the runs are tertiary open dots; the path of the average and its x component are
  // the input role, dotted 2 3; the unit circle is the reference, thin; the current time is
  // the accent. Legend labels name the line style, since the legend swatch shows only colour.
  const DASHED = '6 4';
  const LONG_DASHES = '12 5';
  const DOTTED = '2 3';

  StudyLab.register('dephasing-bloch', function mount(root, ctx) {
    const layout = ctx.layout(root);
    ctx.controls.fromCard(layout.controls);
    const model = ctx.model;

    // The top view above, the plot against time below it (the card calls it the lower plot),
    // each at the full width of the plot column. Fixed frames: each plot is made once with
    // explicit domains and only updated.
    const top = ctx.plot(layout.plots, {
      title: 'Runs and their average, seen from +z',
      x: { label: 'x component of the Bloch vector', domain: model.VIEW_AXIS.slice() },
      y: { label: 'y component', domain: model.VIEW_AXIS.slice() },
      aspect: 'equal',
      legend: true
    });
    const coherence = ctx.plot(layout.plots, {
      title: 'Length of the average against time',
      x: { label: 'time t (μs)', domain: model.TIME_AXIS.slice() },
      y: { label: 'length or component', domain: model.VALUE_AXIS.slice() },
      legend: true
    });
    for (const [chart, id] of [[top, 'top-view'], [coherence, 'coherence']])
      if (chart.svg && chart.svg.setAttribute) chart.svg.setAttribute('data-output', id);

    function drawTop(d) {
      top.update([
        { id: 'unit-circle', label: 'unit circle (thin)', role: 'reference', kind: 'line', width: 1, points: d.circle },
        { id: 'gaussian-circle', label: 'Gaussian prediction of the length (long dashes)', role: 'secondary', kind: 'line', width: 2, dash: LONG_DASHES, points: d.gaussianCircle },
        { id: 'runs', label: 'runs (open dots)', role: 'tertiary', kind: 'line', width: 1.25, points: d.runs },
        { id: 'path', label: 'path of the average (dotted)', role: 'input', kind: 'line', width: 1.5, dash: DOTTED, points: d.path },
        { id: 'average', label: 'average of the runs (arrow)', role: 'primary', kind: 'arrows', width: 2.5, points: d.arrow }
      ]);
    }

    function drawCoherence(d) {
      coherence.update([
        { id: 'master-equation', label: 'master equation (dashed)', role: 'reference', kind: 'line', width: 2, dash: DASHED, points: d.markov },
        { id: 'gaussian', label: 'Gaussian average (long dashes)', role: 'secondary', kind: 'line', width: 2, dash: LONG_DASHES, points: d.gaussian },
        { id: 'mean-x', label: 'x component of the average (dotted)', role: 'input', kind: 'line', width: 1.5, dash: DOTTED, points: d.mx },
        { id: 'length', label: 'length of the average (solid)', role: 'primary', kind: 'line', width: 2, points: d.length },
        { id: 'current-time', label: 'current time (dot)', role: 'accent', kind: 'scatter', width: 3, points: [d.current] }
      ]);
    }

    // The last result lends its runs (unchanged T2, tau_c and N) and its averages (also an
    // unchanged detuning) to the next update, so moving the time redraws without new runs.
    let destroyed = false, last = null;
    function draw() {
      if (destroyed) return;
      const r = model.compute(ctx.state.all(), last);
      last = r;
      drawTop(r.plots.top);
      drawCoherence(r.plots.coherence);
      ctx.readouts(layout.readouts, r.readouts);
      ctx.notes(layout.notes, r.note);
    }

    // Every change redraws at once (the browser delivers slider input at most once per frame).
    const unsubscribe = ctx.state.onChange(draw);
    draw();
    return {
      destroy() {
        destroyed = true;
        unsubscribe();
        last = null;
      }
    };
  });
})();

}).call(window);
