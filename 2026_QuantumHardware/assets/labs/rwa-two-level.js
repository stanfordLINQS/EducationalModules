/* rwa-two-level: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['rwa-two-level'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // Exact and rotating-wave dynamics of a driven two-level system (m5, plan section 7 as
  // amended by sections 13 to 15; section 14 items 3 and 10).
  // The text's first example: H0 = hbar w1 |1><1| (|0> lower, energy 0; |1> upper, energy
  // hbar w1) and the drive hbar Omega (|1><0| + |0><1|) cos(w_d t), with w_d = w1 + delta.
  // In the frame of the drive, |psi>_T = b0|0> + b1|1>, |psi> = U_T(t)|psi>_T,
  // eq-m5-add-drive-frame (equation 6.1), every term kept:
  //   i b0' = (Omega/2)(1 + e^{-2i w_d t}) b1,   i b1' = -delta b1 + (Omega/2)(1 + e^{2i w_d t}) b0.
  // The lab-frame coefficients are d0 = b0, d1 = e^{-i w_d t} b1, so |b1|^2 is the lab-frame population.
  // Rotating-wave population, eq-m5-add-rabi (equation 6.3):
  //   P1 = (Omega^2/Omega_R^2) sin^2(Omega_R t/2),  Omega_R = sqrt(Omega^2 + delta^2).
  // Reference scale, eq-m5-add-dropped-integral (equation 6.2): Omega/(2 w_d), the largest size
  // of the dropped term's integral with b0 frozen; not a bound on the difference of populations.
  // Units: w1 = 1, so Omega = strength and delta = detuning * strength; hbar cancels. The time
  // control counts resonant Rabi periods 2 pi/Omega: t = 2 pi * duration / Omega.
  // Classical fourth-order Runge-Kutta with N equal steps,
  //   N = max(4000, ceil(t * max(2 w_d, |delta|, Omega) / 2 pi * 200)).
  // Pure functions only: no DOM, no storage, no randomness.

  const TWO_PI = 2 * Math.PI;
  const RANGES = Object.freeze({
    strength: Object.freeze([0.01, 0.4]),
    detuning: Object.freeze([-2, 2]),
    duration: Object.freeze([0.5, 5])
  });
  const DEFAULTS = Object.freeze({ strength: 0.05, detuning: 0, duration: 2 });
  const MIN_STEPS = 4000;
  const STEPS_PER_PERIOD = 200;              // per period of the fastest rate
  const PLOT_POINTS_PER_DRIVE_PERIOD = 16;   // at least this many plotted points per drive period
  const MIN_PLOT_INTERVALS = 2000;           // and at least this many plotted intervals (never more than N)
  // Fixed frames (Amir, 2026-11-14): the axes never rescale while the controls move.
  const TIME_AXIS = Object.freeze([0, 5]);
  const POPULATION_AXIS = Object.freeze([-0.02, 1.02]);
  const DIFFERENCE_AXIS = Object.freeze([-0.15, 0.15]);
  const DIFFERENCE_LIMIT = 0.15;             // note (a): the difference leaves the plotted range
  const EXCESS_LIMIT = 0.05;                 // note (b): exact maximum above Omega^2/Omega_R^2 by more than this
  const NOTES = Object.freeze({
    range: 'The difference leaves the plotted range; the readout gives its largest size.',
    excess: 'The exact population rises well above the rotating-wave maximum: the dropped terms are not small at these settings.'
  });

  // ---------------------------------------------------------------------------
  // Parameters
  // ---------------------------------------------------------------------------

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
    return out;
  }

  // Rates in units of w1 and the elapsed time in units of 1/w1.
  function rates(p) {
    const Omega = p.strength;
    const delta = p.detuning * p.strength;
    const omegaD = 1 + delta;
    const OmegaR = Math.hypot(Omega, delta);
    const time = TWO_PI * p.duration / Omega;
    return {
      Omega, delta, omegaD, OmegaR, time,
      fastest: Math.max(2 * omegaD, Math.abs(delta), Omega),
      drivePeriods: omegaD * p.duration / Omega,          // w_d t / 2 pi
      referenceScale: Omega / (2 * omegaD),               // equation 6.2
      rabiRatio: OmegaR / Omega,                          // Omega_R / Omega
      rwaMax: (Omega * Omega) / (OmegaR * OmegaR)         // Omega^2 / Omega_R^2
    };
  }

  // N = max(4000, ceil(t * max(2 w_d, |delta|, Omega) / 2 pi * 200)), evaluated in double
  // precision in the order the plan writes it, with t = 2 pi * duration / Omega as in rates().
  // At the preset `detuned` the product is 17600.000000000004, so N = 17601, the grid of the
  // planner's prototype and of the independent review; every other preset is an exact integer.
  function stepCount(p) {
    const q = parameters(p), r = rates(q);
    return Math.max(MIN_STEPS, Math.ceil(r.time * r.fastest / TWO_PI * STEPS_PER_PERIOD));
  }

  // ---------------------------------------------------------------------------
  // Equation 5.1 by classical fourth-order Runge-Kutta
  // ---------------------------------------------------------------------------

  // Right-hand side of equation 6.1 at a time where e^{2i w_d t} = c2 + i s2.
  // g = (Omega/2)(1 + e^{2i w_d t}) = gr + i gi; the first line uses its conjugate.
  //   b0' = -i conj(g) b1,   b1' = i delta b1 - i g b0.
  // out = [Re b0', Im b0', Re b1', Im b1'].
  function rhsTrig(Omega, delta, c2, s2, ar, ai, cr, ci, out) {
    const gr = 0.5 * Omega * (1 + c2), gi = 0.5 * Omega * s2;
    out[0] = gr * ci - gi * cr;
    out[1] = -(gr * cr + gi * ci);
    out[2] = -delta * ci + gr * ai + gi * ar;
    out[3] = delta * cr - gr * ar + gi * ai;
  }

  // Exported form with complex pairs [re, im], at time t (units of 1/w1).
  function rhs(t, b, Omega, delta) {
    const omegaD = 1 + delta, out = new Float64Array(4);
    rhsTrig(Omega, delta, Math.cos(2 * omegaD * t), Math.sin(2 * omegaD * t), b[0][0], b[0][1], b[1][0], b[1][1], out);
    return [[out[0], out[1]], [out[2], out[3]]];
  }

  // Integrate equation 6.1 from b0 = 1, b1 = 0 over the elapsed time with N equal steps
  // (default: the step rule). Stage times t_k, t_k + h/2, t_k + h. The phase factor
  // e^{2i w_d t} at the midpoint and the end of a step is the factor at the start turned by
  // e^{i w_d h} once and twice; the start is recomputed from cos and sin of 2 w_d k h every
  // RESYNC steps, so rounding in the factor stays near 1e-14. Records |b1|^2 at every step
  // (N + 1 values, the first 0) and returns the final amplitudes.
  // options: steps (override N), onStep(k, t_k, Re b0, Im b0, Re b1, Im b1).
  const RESYNC = 64;
  function integrate(params = {}, options = {}) {
    const p = parameters(params), r = rates(p);
    const N = options.steps ?? stepCount(p);
    if (!Number.isInteger(N) || N < 1) throw new RangeError('steps must be a positive integer.');
    const onStep = typeof options.onStep === 'function' ? options.onStep : null;
    const { Omega, delta, omegaD, time } = r;
    const h = time / N, hh = h / 2, h6 = h / 6, w2 = 2 * omegaD;
    const cr1 = Math.cos(w2 * hh), sr1 = Math.sin(w2 * hh);    // e^{i 2 w_d h/2}
    const k1 = new Float64Array(4), k2 = new Float64Array(4), k3 = new Float64Array(4), k4 = new Float64Array(4);
    const population = new Float64Array(N + 1);
    let ar = 1, ai = 0, cr = 0, ci = 0;          // b0 = 1, b1 = 0
    let c2 = 1, s2 = 0;                          // e^{2i w_d t} at t = 0
    for (let k = 0; k < N; k++) {
      if (k % RESYNC === 0 && k > 0) {
        const th = w2 * (k * h);
        c2 = Math.cos(th); s2 = Math.sin(th);
      }
      const c2M = c2 * cr1 - s2 * sr1, s2M = c2 * sr1 + s2 * cr1;
      const c2E = c2M * cr1 - s2M * sr1, s2E = c2M * sr1 + s2M * cr1;
      rhsTrig(Omega, delta, c2, s2, ar, ai, cr, ci, k1);
      rhsTrig(Omega, delta, c2M, s2M, ar + hh * k1[0], ai + hh * k1[1], cr + hh * k1[2], ci + hh * k1[3], k2);
      rhsTrig(Omega, delta, c2M, s2M, ar + hh * k2[0], ai + hh * k2[1], cr + hh * k2[2], ci + hh * k2[3], k3);
      rhsTrig(Omega, delta, c2E, s2E, ar + h * k3[0], ai + h * k3[1], cr + h * k3[2], ci + h * k3[3], k4);
      ar += h6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]);
      ai += h6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]);
      cr += h6 * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2]);
      ci += h6 * (k1[3] + 2 * k2[3] + 2 * k3[3] + k4[3]);
      c2 = c2E; s2 = s2E;
      population[k + 1] = cr * cr + ci * ci;
      if (onStep) onStep(k + 1, (2 * k + 2) * hh, ar, ai, cr, ci);
    }
    return { params: p, steps: N, h, time, population, final: [ar, ai, cr, ci] };
  }

  // Equation 5.3 at time t (units of 1/w1).
  function rwaPopulation(Omega, delta, t) {
    const OmegaR = Math.hypot(Omega, delta);
    const s = Math.sin(OmegaR * t / 2);
    return (Omega * Omega) / (OmegaR * OmegaR) * s * s;
  }

  // ---------------------------------------------------------------------------
  // Formatting (plan section 4 rounding rule, section 7 readouts)
  // ---------------------------------------------------------------------------

  // Fixed decimals; a value that rounds to zero prints without a minus sign.
  function formatFixed(value, digits) {
    if (!Number.isFinite(value)) return '—';
    const s = value.toFixed(digits);
    return Number(s) === 0 ? (0).toFixed(digits) : s;
  }

  // Readouts named in words, with the stable ids of section 14 item 10.
  function readouts(r) {
    return [
      { id: 'rabi-ratio', label: 'Rotating-wave oscillation frequency in units of the drive strength, $\\Omega_R/\\Omega$', value: formatFixed(r.rates.rabiRatio, 3) },
      { id: 'rwa-max', label: 'Largest rotating-wave population, $\\Omega^2/\\Omega_R^2$', value: formatFixed(r.rates.rwaMax, 4) },
      { id: 'exact-max', label: 'Largest exact population so far', value: formatFixed(r.exactMax, 4) },
      { id: 'exact-max-time', label: 'Time of the largest exact population, in resonant Rabi periods', value: formatFixed(r.exactMaxTime, 2) },
      { id: 'diff-max', label: 'Largest size of the difference so far', value: formatFixed(r.differenceMax, 4) },
      { id: 'reference-scale', label: 'Reference scale for the dropped term\'s integral, $\\Omega/(2\\omega_d)$', value: formatFixed(r.rates.referenceScale, 4) },
      { id: 'drive-periods', label: 'Elapsed drive periods, $\\omega_dt/2\\pi$', value: formatFixed(r.rates.drivePeriods, 2) }
    ];
  }

  // Each sentence is true of the displayed run; no other messages (plan section 7).
  function note(r) {
    const parts = [];
    if (r.differenceMax > DIFFERENCE_LIMIT) parts.push(NOTES.range);
    if (r.exactMax > r.rates.rwaMax + EXCESS_LIMIT) parts.push(NOTES.excess);
    return parts.join(' ');
  }

  // The drive frequency beside the detuning control, w_d/w1 = 1 + delta, three decimals
  // (exact on the control grid: detuning steps of 0.1 times strength steps of 0.01).
  function driveFrequencyText(p) {
    const q = parameters(p);
    return `drive frequency $\\omega_d=${formatFixed(rates(q).omegaD, 3)}\\,\\omega_1$`;
  }

  // ---------------------------------------------------------------------------
  // One update
  // ---------------------------------------------------------------------------

  // Plotted indices: every step thinned to at least 16 points per drive period and at least
  // 2000 intervals, never more than N; the last step is always included.
  function plotIndices(N, drivePeriods) {
    const target = Math.max(Math.ceil(PLOT_POINTS_PER_DRIVE_PERIOD * drivePeriods), MIN_PLOT_INTERVALS);
    const stride = Math.max(1, Math.floor(N / target));
    const idx = [];
    for (let k = 0; k <= N; k += stride) idx.push(k);
    if (idx[idx.length - 1] !== N) idx.push(N);
    return { stride, indices: idx };
  }

  function compute(params = {}, options = {}) {
    const run = integrate(params, options);
    const p = run.params, r = rates(p), N = run.steps;
    const exact = run.population;
    const rwa = new Float64Array(N + 1), difference = new Float64Array(N + 1);
    const amplitude = r.rwaMax, halfRate = r.OmegaR / 2;     // equation 6.3, constants hoisted
    let exactMax = -Infinity, exactMaxIndex = 0, differenceMax = 0, differenceMaxIndex = 0;
    for (let k = 0; k <= N; k++) {
      const s = Math.sin(halfRate * (k * run.h));
      rwa[k] = amplitude * s * s;
      difference[k] = exact[k] - rwa[k];
      if (exact[k] > exactMax) { exactMax = exact[k]; exactMaxIndex = k; }
      const size = Math.abs(difference[k]);
      if (size > differenceMax) { differenceMax = size; differenceMaxIndex = k; }
    }
    // Time of step k in resonant Rabi periods: duration * k / N.
    const tau = k => p.duration * k / N;
    const thin = plotIndices(N, r.drivePeriods);
    const series = (values) => thin.indices.map(k => [tau(k), values[k]]);
    const [ar, ai, cr, ci] = run.final;
    const result = {
      params: p, rates: r, steps: N, h: run.h, time: run.time,
      exact, rwa, difference,
      exactMax, exactMaxIndex, exactMaxTime: tau(exactMaxIndex),
      differenceMax, differenceMaxIndex, differenceMaxTime: tau(differenceMaxIndex),
      norm: ar * ar + ai * ai + cr * cr + ci * ci,
      final: run.final,
      plots: {
        stride: thin.stride,
        indices: thin.indices,
        population: {
          exact: series(exact), rwa: series(rwa),
          rwaMax: [[TIME_AXIS[0], r.rwaMax], [TIME_AXIS[1], r.rwaMax]],
          xDomain: TIME_AXIS, yDomain: POPULATION_AXIS
        },
        difference: {
          difference: series(difference),
          reference: [[TIME_AXIS[0], r.referenceScale], [TIME_AXIS[1], r.referenceScale], [NaN, NaN],
            [TIME_AXIS[0], -r.referenceScale], [TIME_AXIS[1], -r.referenceScale]],
          referenceInside: r.referenceScale <= DIFFERENCE_AXIS[1],
          clipped: differenceMax > DIFFERENCE_LIMIT,
          xDomain: TIME_AXIS, yDomain: DIFFERENCE_AXIS
        }
      }
    };
    result.readouts = readouts(result);
    result.note = note(result);
    result.driveFrequency = driveFrequencyText(p);
    return result;
  }

  return {
    DEFAULTS, RANGES, MIN_STEPS, STEPS_PER_PERIOD, PLOT_POINTS_PER_DRIVE_PERIOD, MIN_PLOT_INTERVALS,
    TIME_AXIS, POPULATION_AXIS, DIFFERENCE_AXIS, DIFFERENCE_LIMIT, EXCESS_LIMIT, NOTES,
    parameters, rates, stepCount, rhs, integrate, rwaPopulation, plotIndices,
    formatFixed, readouts, note, driveFrequencyText, compute
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // Roles as in m3 and m4 and in the module's figures: the exact curve is primary and solid,
  // the rotating-wave curve secondary and dashed; Omega^2/Omega_R^2 is the thin reference line;
  // the reference scale +-Omega/(2 w_d) of equation 6.2 is dash-dot in the bound role.
  const DASHED = '7 5';
  const DASH_DOT = '9 4 2 4';
  const TIME_LABEL = 'time in resonant Rabi periods, Ωt/2π';
  const POPULATION_TITLE = 'Population of the upper level';
  const DIFFERENCE_TITLE = 'Exact minus rotating-wave population';

  const escapeText = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', '\'': '&#39;' }[c]));

  StudyLab.register('rwa-two-level', function mount(root, ctx) {
    const layout = ctx.layout(root);
    const doc = root.ownerDocument || (typeof document !== 'undefined' ? document : null);
    ctx.controls.fromCard(layout.controls);
    const model = ctx.model;

    // The drive frequency, a derived value, shown beside the detuning control.
    let derived = null;
    const detuningInput = typeof layout.controls.querySelector === 'function'
      ? layout.controls.querySelector(`[id="${ctx.id}-detuning"]`) : null;
    const holder = detuningInput && typeof detuningInput.closest === 'function' ? detuningInput.closest('.lab-control') : null;
    if (holder && doc) {
      derived = doc.createElement('small');
      derived.className = 'lab-derived';
      holder.appendChild(derived);
    }
    const withTex = text => String(text).split(/(\$[^$]+\$)/).map(part =>
      (part.length > 1 && part.startsWith('$') && part.endsWith('$') && typeof ctx.tex === 'function'
        ? ctx.tex(part.slice(1, -1)) : escapeText(part))).join('');

    // Fixed frames: both plots are made once with explicit domains and only updated.
    const populationOptions = {
      title: POPULATION_TITLE,
      x: { label: TIME_LABEL, domain: model.TIME_AXIS.slice() },
      y: { label: 'population of |1⟩', domain: model.POPULATION_AXIS.slice() },
      legend: true
    };
    const differenceOptions = {
      title: DIFFERENCE_TITLE,
      x: { label: TIME_LABEL, domain: model.TIME_AXIS.slice() },
      y: { label: 'exact minus rotating-wave population', domain: model.DIFFERENCE_AXIS.slice() },
      legend: true
    };
    const population = ctx.plot(layout.plots, populationOptions);
    if (population.svg && population.svg.setAttribute) population.svg.setAttribute('data-output', 'population');
    const difference = ctx.plot(layout.plots, differenceOptions);
    if (difference.svg && difference.svg.setAttribute) difference.svg.setAttribute('data-output', 'difference');

    function drawPopulation(r) {
      const d = r.plots.population;
      population.update([
        { id: 'rwa-max', label: 'rotating-wave maximum (thin)', role: 'reference', kind: 'line', width: 1.25, points: d.rwaMax },
        // The exact curve is drawn wide underneath, so the dashed curve stays visible on top of it.
        { id: 'exact', label: 'Exact, every term kept (solid)', role: 'primary', kind: 'line', width: 2.5, points: d.exact },
        { id: 'rwa', label: 'Rotating-wave approximation, equation 6.3 (dashed)', role: 'secondary', kind: 'line', width: 2, dash: DASHED, points: d.rwa }
      ]);
    }

    function drawDifference(r) {
      const d = r.plots.difference;
      const where = d.referenceInside ? '' : ', outside the plotted range';
      difference.update([
        { id: 'reference-scale', label: `reference scale, plus and minus the readout below (dash-dot)${where}`, role: 'bound', kind: 'line', width: 1.5, dash: DASH_DOT, points: d.reference },
        { id: 'difference', label: 'Exact minus rotating-wave (solid)', role: 'primary', kind: 'line', width: 1.5, points: d.difference }
      ]);
    }

    let destroyed = false;
    function draw() {
      if (destroyed) return;
      const r = model.compute(ctx.state.all());
      drawPopulation(r);
      drawDifference(r);
      ctx.readouts(layout.readouts, r.readouts);
      ctx.notes(layout.notes, r.note);
      if (derived) derived.innerHTML = withTex(r.driveFrequency);
    }

    // One update integrates at most 204,000 steps; every change redraws at once.
    const unsubscribe = ctx.state.onChange(draw);
    draw();
    return {
      destroy() {
        destroyed = true;
        unsubscribe();
        if (derived && derived.remove) derived.remove();
      }
    };
  });
})();

}).call(window);
