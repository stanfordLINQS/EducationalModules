/* random-walk-to-rest: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else ((root.StudyLabModels = root.StudyLabModels || {})['random-walk-to-rest'] = api);
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // Module 32 lab "From a random walk to Brownian motion and back to rest".
  //
  // An ensemble of PATHS paths of the recursion x_{n+1} = (1 - gamma dt) x_n + dW_n (equation 32.19) from x_0 = 0
  // over 0 <= t <= T_END. gamma = 0 is the free random walk of equation 32.6; gamma > 0 the Euler-Maruyama recursion
  // of the Ornstein-Uhlenbeck process (equation 32.24).
  //
  // Every path's steps are drawn once on the finest grid, FINE_PER_UNIT steps per unit time. A coarser time step dt
  // uses as its step the sum of the m = dt FINE_PER_UNIT fine steps it spans, so changing dt refines the same paths
  // instead of drawing new ones (at gamma = 0 the coarse walk is the fine walk read every m points).
  //
  // Two noise sources. Gaussian steps: each fine step is sqrt(1/FINE_PER_UNIT) times a standard normal number, so a
  // step of length dt has variance dt. Arrivals: each path receives arrivals at independent random times at the mean
  // rate N (exponential gaps of mean 1/N), and a step is the centred, scaled count (dN - N dt)/sqrt(N), whose variance
  // is dt because a Poisson count's variance equals its mean N dt.
  //
  // The exact variance v_n of the recursion follows v_{n+1} = r^2 v_n + dt with r = 1 - gamma dt and v_0 = 0; it uses
  // only the independence of the steps and their variance, so it holds for both sources. The continuum variance is
  // (1 - e^{-2 gamma t})/(2 gamma), which is t at gamma = 0.
  //
  // Randomness: mulberry32 streams, one per path j, seeded by (s + 2654435761 j) mod 2^32 for the Gaussian steps and
  // (s + 2654435761 (j + 10^6)) mod 2^32 for the arrivals, s the Random seed. Normal numbers by Box-Muller from two
  // uniform numbers U_1, U_2 with u_1 = 1 - U_1, the cosine value first and the sine value second.

  const T_END = 4;                          // time units
  const FINE_PER_UNIT = 256;                // fine steps per unit time
  const FINE_STEPS = T_END * FINE_PER_UNIT; // 1024 fine steps per path
  const PATHS = 500;                        // paths in the ensemble
  const SHOWN = 10;                         // paths drawn
  const DT_CHOICES = Object.freeze([0.25, 0.0625, 0.015625, 0.00390625]);
  const DT_LABELS = Object.freeze(['1/4', '1/16', '1/64', '1/256']);
  const GAMMA_RANGE = Object.freeze([0, 2]);
  const RATE_RANGE = Object.freeze([1, 1000]);
  const SEED_RANGE = Object.freeze([1, 9999]);
  const SEED_STRIDE = 2654435761;
  const ARRIVAL_OFFSET = 1000000;
  const TWO_32 = 4294967296;
  const TWO_PI = 2 * Math.PI;
  const NICE_HALF = Object.freeze([0.5, 1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10, 12]);
  const NICE_VAR = Object.freeze([0.25, 0.5, 0.75, 1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10]);
  const DEFAULTS = Object.freeze({ source: 'gauss', gamma: 0, dt: 0.0625, rate: 16, seed: 1 });

  // ---------------------------------------------------------------------------
  // Parameters
  // ---------------------------------------------------------------------------

  function clamp(v, [lo, hi]) { return Math.min(hi, Math.max(lo, v)); }
  // The parameters the model uses, with the card's ranges; dt snaps to the nearest allowed step
  function parameters(params = {}) {
    const p = Object.assign({}, DEFAULTS, params);
    const source = p.source === 'arrivals' ? 'arrivals' : 'gauss';
    const gamma = clamp(Number.isFinite(+p.gamma) ? +p.gamma : DEFAULTS.gamma, GAMMA_RANGE);
    const want = Number.isFinite(+p.dt) && +p.dt > 0 ? +p.dt : DEFAULTS.dt;
    const dt = DT_CHOICES.reduce((a, b) => (Math.abs(Math.log(b / want)) < Math.abs(Math.log(a / want)) ? b : a));
    const rate = clamp(Number.isFinite(+p.rate) ? +p.rate : DEFAULTS.rate, RATE_RANGE);
    const seed = Math.round(clamp(Number.isFinite(+p.seed) ? +p.seed : DEFAULTS.seed, SEED_RANGE));
    return { source, gamma, dt, rate, seed };
  }

  // ---------------------------------------------------------------------------
  // Pseudo-random numbers
  // ---------------------------------------------------------------------------

  // mulberry32: a 32-bit state advanced by 0x6D2B79F5, mixed, returned in [0, 1) as the output over 2^32
  function mulberry32(seed) {
    let a = seed >>> 0;
    return function rand() {
      a = (a + 0x6D2B79F5) | 0;
      let t = Math.imul(a ^ (a >>> 15), 1 | a);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
      return ((t ^ (t >>> 14)) >>> 0) / TWO_32;
    };
  }
  // The seeds of path j (exact in doubles: the products stay below 2^53)
  const pathSeed = (s, j) => (s + SEED_STRIDE * j) % TWO_32;
  const arrivalSeed = (s, j) => (s + SEED_STRIDE * (j + ARRIVAL_OFFSET)) % TWO_32;

  // ---------------------------------------------------------------------------
  // The fine steps of every path (depend on the source, the rate and the seed only)
  // ---------------------------------------------------------------------------

  // Returns {key, source, rate, seed, steps (PATHS x FINE_STEPS, path-major), counts (arrivals per path by T_END, or
  // null), arrivals (the arrival times of the first path, or null)}
  function fineSteps(params = {}) {
    const { source, rate, seed } = parameters(params);
    const steps = new Float64Array(PATHS * FINE_STEPS);
    if (source === 'gauss') {
      const scale = Math.sqrt(1 / FINE_PER_UNIT);
      for (let j = 0; j < PATHS; j++) {
        const rand = mulberry32(pathSeed(seed, j)), base = j * FINE_STEPS;
        for (let k = 0; k < FINE_STEPS; k += 2) {
          const u1 = 1 - rand(), u2 = rand(), radius = Math.sqrt(-2 * Math.log(u1));
          steps[base + k] = scale * radius * Math.cos(TWO_PI * u2);
          steps[base + k + 1] = scale * radius * Math.sin(TWO_PI * u2);
        }
      }
      return { key: fineKey({ source, rate, seed }), source, rate, seed, steps, counts: null, arrivals: null };
    }
    const counts = new Float64Array(PATHS), mean = rate / FINE_PER_UNIT, inv = 1 / Math.sqrt(rate);
    const bins = new Float64Array(FINE_STEPS);
    let firstArrivals = null;
    for (let j = 0; j < PATHS; j++) {
      const rand = mulberry32(arrivalSeed(seed, j)), base = j * FINE_STEPS, times = j === 0 ? [] : null;
      bins.fill(0);
      let t = 0, total = 0;
      for (;;) {
        t += -Math.log(1 - rand()) / rate;
        if (t >= T_END) break;
        bins[Math.min(FINE_STEPS - 1, Math.floor(t * FINE_PER_UNIT))] += 1;
        total += 1;
        if (times) times.push(t);
      }
      counts[j] = total;
      if (times) firstArrivals = times;
      for (let k = 0; k < FINE_STEPS; k++) steps[base + k] = (bins[k] - mean) * inv;
    }
    return { key: fineKey({ source, rate, seed }), source, rate, seed, steps, counts, arrivals: firstArrivals };
  }
  function fineKey(params) {
    const { source, rate, seed } = parameters(params);
    return source === 'gauss' ? `gauss|${seed}` : `arrivals|${rate}|${seed}`;
  }

  // ---------------------------------------------------------------------------
  // Exact quantities
  // ---------------------------------------------------------------------------

  // v_0 .. v_N by v_{n+1} = r^2 v_n + dt from v_0 = 0, r = 1 - gamma dt
  function varianceRecursion(gamma, dt, N) {
    const r = 1 - gamma * dt, v = new Float64Array(N + 1);
    for (let n = 0; n < N; n++) v[n + 1] = r * r * v[n] + dt;
    return v;
  }
  // The continuum variance (1 - e^{-2 gamma t})/(2 gamma), and t at gamma = 0
  function continuumVariance(gamma, t) {
    if (gamma === 0) return t;
    return -Math.expm1(-2 * gamma * t) / (2 * gamma);
  }
  // The settled variance of the recursion, 1/[gamma (2 - gamma dt)], for 0 < gamma dt < 2; Infinity at gamma = 0
  function settledRecursion(gamma, dt) {
    return gamma > 0 && gamma * dt < 2 ? 1 / (gamma * (2 - gamma * dt)) : Infinity;
  }
  // The fourth cumulant of x_N: sum over the steps j of r^{4(N-1-j)} times the fourth cumulant of one step, which is 0
  // for Gaussian steps and N dt / N^2 = dt / N for the centred, scaled Poisson count
  function fourthCumulant(source, gamma, dt, rate, N) {
    if (source === 'gauss') return 0;
    const r4 = Math.pow(1 - gamma * dt, 4);
    let sum = 0, w = 1;
    for (let j = 0; j < N; j++) { sum += w; w *= r4; }
    return sum * dt / rate;
  }

  // The smallest entry of a list at least v
  function niceCeil(v, list) {
    for (const x of list) if (x >= v - 1e-12) return x;
    return list[list.length - 1];
  }

  // ---------------------------------------------------------------------------
  // The ensemble
  // ---------------------------------------------------------------------------

  // The paths on the grid dt: x[j][n] for n = 0 .. N, from the fine steps; returns the shown paths and the ensemble
  // mean of x_n^2 at every n
  function ensemble(fine, gamma, dt) {
    const m = Math.round(dt * FINE_PER_UNIT), N = FINE_STEPS / m, r = 1 - gamma * dt;
    const sumSq = new Float64Array(N + 1), shown = [], last = new Float64Array(PATHS);
    for (let j = 0; j < PATHS; j++) {
      const base = j * FINE_STEPS, keep = j < SHOWN ? new Float64Array(N + 1) : null;
      let x = 0;
      for (let n = 0; n < N; n++) {
        let dW = 0;
        for (let k = n * m; k < (n + 1) * m; k++) dW += fine.steps[base + k];
        x = r * x + dW;
        sumSq[n + 1] += x * x;
        if (keep) keep[n + 1] = x;
      }
      last[j] = x;
      if (keep) shown.push(keep);
    }
    const sample = Array.from(sumSq, s => s / PATHS);
    return { m, N, r, shown, sample, last };
  }

  // ---------------------------------------------------------------------------
  // Readout strings
  // ---------------------------------------------------------------------------

  function fmt(v, d) {
    if (!Number.isFinite(v)) return String(v);
    const s = v.toFixed(d);
    return /^-0(\.0+)?$/.test(s) ? s.slice(1) : s.replace('-', '−');
  }
  function sig(v, digits = 3) {
    if (!Number.isFinite(v)) return String(v);
    if (v === 0) return '0';
    const p = Math.floor(Math.log10(Math.abs(v)));
    const d = Math.max(0, digits - 1 - p);
    return fmt(Number(v.toFixed(d)), d);
  }

  // ---------------------------------------------------------------------------
  // compute
  // ---------------------------------------------------------------------------

  // fine: an optional result of fineSteps for the same source, rate and seed (the view keeps the last one)
  function compute(params = {}, fine = null) {
    const P = parameters(params);
    const F = fine && fine.key === fineKey(P) ? fine : fineSteps(P);
    const { gamma, dt, source, rate } = P;
    const E = ensemble(F, gamma, dt), N = E.N;
    const exact = varianceRecursion(gamma, dt, N);
    const times = Array.from({ length: N + 1 }, (_, n) => n * dt);
    const fineTimes = Array.from({ length: FINE_STEPS + 1 }, (_, k) => k / FINE_PER_UNIT);
    const continuum = fineTimes.map(t => continuumVariance(gamma, t));
    const vN = exact[N], cT = continuumVariance(gamma, T_END);
    const kappa4 = fourthCumulant(source, gamma, dt, rate, N);
    const se = Math.sqrt((2 * vN * vN + kappa4) / PATHS);
    const sampleT = E.sample[N];
    const settled = settledRecursion(gamma, dt), settledC = gamma > 0 ? 1 / (2 * gamma) : Infinity;

    // counts by T_END over the paths (arrivals only)
    let countMean = NaN, countVar = NaN;
    if (source === 'arrivals') {
      let s = 0; for (let j = 0; j < PATHS; j++) s += F.counts[j];
      countMean = s / PATHS;
      let q = 0; for (let j = 0; j < PATHS; j++) q += (F.counts[j] - countMean) ** 2;
      countVar = q / (PATHS - 1);
    }

    // frames
    const vMax = Math.max(...exact);
    const pathsHalf = niceCeil(3 * Math.sqrt(vMax), NICE_HALF);
    const varMax = niceCeil(1.2 * Math.max(vMax, Math.max(...E.sample), Math.max(...continuum)), NICE_VAR);

    // series (the SDK splits a line at a non-finite point, so several paths share one series)
    const gap = [NaN, NaN];
    const thin = [];
    E.shown.slice(1).forEach((x, i) => { if (i) thin.push(gap); x.forEach((v, n) => thin.push([times[n], v])); });
    const first = Array.from(E.shown[0], (v, n) => [times[n], v]);
    const envelope = [...times.map((t, n) => [t, Math.sqrt(exact[n])]), gap, ...times.map((t, n) => [t, -Math.sqrt(exact[n])])];
    const pathsSeries = [
      { id: 'paths', label: 'Nine more paths (thin)', role: 'primary', kind: 'line', width: 1, points: thin },
      { id: 'path-1', label: 'Path 1 (thick)', role: 'accent', kind: 'line', width: 2.25, points: first },
      { id: 'envelope', label: 'Plus and minus the exact standard deviation (dashed)', role: 'secondary', kind: 'line', width: 2, dash: '6 4', points: envelope }
    ];
    const varianceSeries = [
      { id: 'sample', label: `Ensemble variance of ${PATHS} paths (solid)`, role: 'primary', kind: 'line', width: 2, points: times.map((t, n) => [t, E.sample[n]]) },
      { id: 'exact', label: 'Exact variance of the recursion (dashed)', role: 'secondary', kind: 'line', width: 2, dash: '6 4', points: times.map((t, n) => [t, exact[n]]) },
      { id: 'continuum', label: 'Continuum variance (dotted)', role: 'tertiary', kind: 'line', width: 2.5, dash: '2 3', points: fineTimes.map((t, k) => [t, continuum[k]]) }
    ];
    if (gamma > 0) varianceSeries.push({ id: 'free', label: 'Free walk, variance t (long dashes)', role: 'bound', kind: 'line', width: 1.5, dash: '12 5', points: [[0, 0], [T_END, T_END]] });

    // readouts
    const readouts = [
      { id: 'r-dt', label: 'Time step $\\Delta t$', value: DT_LABELS[DT_CHOICES.indexOf(dt)] },
      { id: 'r-steps', label: `Steps to $t=${T_END}$`, value: String(N) },
      { id: 'r-gdt', label: 'Product $\\gamma\\Delta t$', value: gamma > 0 ? sig(gamma * dt, 3) : '0' },
      { id: 'r-sample', label: `Ensemble variance at $t=${T_END}$`, value: `${sig(sampleT, 3)} ± ${sig(se, 2)}` },
      { id: 'r-exact', label: `Exact $v_N$ of the recursion`, value: sig(vN, 4) },
      { id: 'r-continuum', label: `Continuum variance at $t=${T_END}$`, value: sig(cT, 4) },
      { id: 'r-settled', label: 'Settled, recursion $1/[\\gamma(2-\\gamma\\Delta t)]$', value: gamma > 0 ? sig(settled, 4) : 'none: grows as $t$' },
      { id: 'r-settled-c', label: 'Settled, continuum $1/(2\\gamma)$', value: gamma > 0 ? sig(settledC, 4) : 'none: grows as $t$' }
    ];
    if (source === 'arrivals') {
      readouts.push(
        { id: 'r-count-expected', label: `Expected count $\\overline{\\dot N}\\,t$ at $t=${T_END}$`, value: sig(rate * T_END, 4) },
        { id: 'r-count-mean', label: 'Count, mean over the paths', value: sig(countMean, 4) },
        { id: 'r-count-var', label: 'Count, variance over the paths', value: sig(countVar, 4) }
      );
    }

    return {
      params: P, fineKey: F.key, fine: F, N, m: E.m, r: E.r, times, exact: Array.from(exact), sample: E.sample, continuum, fineTimes,
      shown: E.shown.map(x => Array.from(x)), last: Array.from(E.last), vN, cT, sampleT, se, kappa4, settled, settledContinuum: settledC,
      countMean, countVar, counts: F.counts ? Array.from(F.counts) : null,
      frames: { pathsHalf, varMax, t: [0, T_END] },
      series: { paths: pathsSeries, variance: varianceSeries },
      readouts
    };
  }

  return {
    compute, fineSteps, fineKey, parameters, ensemble, varianceRecursion, continuumVariance, settledRecursion, fourthCumulant,
    niceCeil, mulberry32, pathSeed, arrivalSeed,
    constants: Object.freeze({ T_END, FINE_PER_UNIT, FINE_STEPS, PATHS, SHOWN, DT_CHOICES, DT_LABELS, GAMMA_RANGE, RATE_RANGE, SEED_RANGE,
      SEED_STRIDE, ARRIVAL_OFFSET, NICE_HALF, NICE_VAR, DEFAULTS })
  };
});

}).call(window);
(function(){
StudyLab.register('random-walk-to-rest', function mount(root, ctx) {
  'use strict';

  // Two SDK plots: the paths with the exact one-standard-deviation envelope, and the variance against time. The model
  // builds every series and readout; the view keeps the fine steps of the last source, rate and seed, so moving Time
  // step or Restoring rate recomputes only the recursion. Several paths share one line series (the SDK splits a line at
  // a non-finite point). Line styles and widths differ for every pair of curves, and each legend entry names its style,
  // so that color alone never tells two curves apart.

  const C = ctx.model.constants;
  const layout = ctx.layout(root);
  ctx.controls.fromCard(layout.controls);
  ctx.controls.button(layout.controls, {
    label: 'Draw new paths',
    onClick: () => {
      const s = Math.round(Number(ctx.state.get('seed')) || 1);
      ctx.state.set('seed', s >= C.SEED_RANGE[1] ? C.SEED_RANGE[0] : s + 1);
    }
  });

  const pathOpts = {
    title: 'Paths',
    x: { label: 'time t (time unit)', domain: [0, C.T_END] },
    y: { label: 'x (square root of the time unit)', domain: [-6, 6] },
    legend: true
  };
  const varOpts = {
    title: 'Variance against time',
    x: { label: 'time t (time unit)', domain: [0, C.T_END] },
    y: { label: 'variance of x (time unit)', domain: [0, 5] },
    legend: true
  };
  const pathsPlot = ctx.plot(layout.plots, pathOpts);
  const varPlot = ctx.plot(layout.plots, varOpts);

  let fine = null;
  function draw() {
    const params = ctx.state.all();
    const key = ctx.model.fineKey(params);
    if (!fine || fine.key !== key) fine = ctx.model.fineSteps(params);
    const r = ctx.model.compute(params, fine);
    pathOpts.y.domain = [-r.frames.pathsHalf, r.frames.pathsHalf];
    varOpts.y.domain = [0, r.frames.varMax];
    pathsPlot.update(r.series.paths);
    varPlot.update(r.series.variance);
    ctx.readouts(layout.readouts, r.readouts);
  }
  const unsubscribe = ctx.state.onChange(draw);
  draw();
  return { destroy() { unsubscribe(); } };
});

}).call(window);
