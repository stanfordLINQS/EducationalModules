/* pumped-cavity-quadratures: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else ((root.StudyLabModels = root.StudyLabModels || {})['pumped-cavity-quadratures'] = api);
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // A degenerate parametric cavity with a measured port and an unobserved loss port, both fed by vacuum.
  // Units: the total energy decay rate kappa = kappa_e + kappa_i is 1, so every rate and offset is in units of kappa.
  // Quadratures X = (a + a^dagger)/2, Y = (a - a^dagger)/(2i); vacuum variance 1/4. q = (X, Y)^T.
  //   pump      g = rho sqrt(Delta^2 + 1/4) e^{i psi} = u + i v
  //   drift     dq/dt = M q - sum_j sqrt(kappa_j) q_j,  M = [[-1/2 - u, v - Delta], [v + Delta, -1/2 + u]]
  //   poles     lambda = -1/2 +- sqrt(|g|^2 - Delta^2)
  //   cavity    V = (1/4) int_0^inf e^{Mt} e^{M^T t} dt, closed form of the Lyapunov equation M V + V M^T = -I/4
  //   output    R = (-i nu I - M)^{-1}, T_e = I - kappa_e R, T_i = -sqrt(kappa_e kappa_i) R
  //   noise     4 S_theta = e^T (T_e T_e^dagger + T_i T_i^dagger) e, e = (cos theta, sin theta)
  //   gain      G_theta = |e^T T_e e|^2, and the same at theta + pi/2
  // With w = e^T R and r = w e, the projections reduce to 4 S_theta = 1 - 2 epsilon Re r + epsilon |w|^2 (loss part
  // epsilon (1 - epsilon) |w|^2) and G_theta = |1 - epsilon r|^2; the detuning cancels from r but not from w.

  const LAB_ID = 'pumped-cavity-quadratures';
  const PI = Math.PI;
  const DEFAULTS = Object.freeze({ pump_fraction: 0.6, pump_phase: 0, detuning: 0, escape: 1, homodyne_angle: 0 });
  const IDS = Object.freeze(Object.keys(DEFAULTS));
  const PHASE_STEP = PI / 60;               // the pump phase and the homodyne angle move in steps of pi/60
  const SEEDS = 801;                         // offsets of the seed grid, zero at the center
  const POLE_SPAN = 6;                       // pole neighborhoods reach 6 gamma from the pole frequency
  const POLE_DIVISIONS = 20;                 // with samples every gamma/20
  const TOL_ABS = 1e-8, TOL_REL = 1e-3;      // straight-line tolerance at a fresh midpoint
  const MAX_SAMPLES = 60000;                 // refinement cap
  const MAX_DEPTH = 24;                      // an interval is halved at most 24 times
  const EXTREMA_PER_CURVE = 16;              // local extrema polished per curve
  const ZOOM_RATE = 0.1;                     // a zoom panel when the slowest decay rate is below 0.1 kappa
  const ZOOM_SPAN = 10;                      // zoom half-width in units of that rate
  const LOG_FLOOR = 1e-5, LOG_CEIL = 1e5;    // logarithmic frames never pass these
  const ELLIPSE_ZOOM_HALF = 0.75;            // half-width of the panel near the vacuum circle
  const ELLIPSE_ZOOM_ABOVE = 1.5;            // that panel appears when the full frame is wider than this
  const POLE_FRAME = Object.freeze({ x: Object.freeze([-1.75, 0.75]), y: Object.freeze([-2.25, 2.25]) });
  const CURVES = Object.freeze(['noise', 'noiseOrth', 'gain', 'gainOrth']);
  const MINUS = '−';

  function params(p = {}) {
    const out = {};
    for (const id of IDS) {
      const v = p[id] === undefined ? DEFAULTS[id] : Number(p[id]);
      if (!Number.isFinite(v)) throw new RangeError(`${id} must be finite`);
      out[id] = v;
    }
    if (out.pump_fraction < 0) throw new RangeError('pump_fraction must be nonnegative');
    if (out.escape < 0 || out.escape > 1) throw new RangeError('escape must lie in [0, 1]');
    return out;
  }

  // The complex pump rate in units of kappa
  function pump(p) {
    const q = params(p), D = q.detuning;
    const gthr = Math.sqrt(D * D + 0.25), gabs = q.pump_fraction * gthr;
    return { gthr, gabs, u: gabs * Math.cos(q.pump_phase), v: gabs * Math.sin(q.pump_phase) };
  }

  // Drift matrix, eigenvalues and stability margin. The margin -max Re lambda is written so that it is exactly
  // zero at rho = 1 and accurate near it: 1/2 - sqrt(s2) = (1 - rho^2)(Delta^2 + 1/4)/(1/2 + sqrt(s2)).
  function drift(p) {
    const q = params(p), D = q.detuning, rho = q.pump_fraction, { u, v } = pump(q);
    const M = [[-0.5 - u, v - D], [v + D, -0.5 + u]];
    const s2 = rho * rho * 0.25 - (1 - rho * rho) * D * D;      // |g|^2 - Delta^2
    let lambdas, margin, slowRate, fastRate, real;
    if (s2 >= 0) {
      const r = Math.sqrt(s2);
      margin = (1 - rho * rho) * (D * D + 0.25) / (0.5 + r);
      lambdas = [{ re: -margin, im: 0 }, { re: -0.5 - r, im: 0 }];
      slowRate = margin; fastRate = 0.5 + r; real = true;
    } else {
      const w = Math.sqrt(-s2);
      margin = 0.5;
      lambdas = [{ re: -0.5, im: w }, { re: -0.5, im: -w }];
      slowRate = 0.5; fastRate = 0.5; real = false;
    }
    const regime = margin > 0 ? 'stable' : margin === 0 ? 'threshold' : 'growing';
    return { M, s2, lambdas, margin, regime, real, slowRate, fastRate, oscillation: real ? 0 : lambdas[0].im };
  }

  // The stationary covariance by its closed form, with B = 1 + 4 Delta^2 and L = B - 4|g|^2 = (1 - rho^2) B
  function covariance(p) {
    const q = params(p), D = q.detuning, rho = q.pump_fraction;
    if (!(rho < 1)) return null;
    const { u, v } = pump(q);
    const B = 1 + 4 * D * D, L = (1 - rho * rho) * B;
    const x = (B - 2 * u - 4 * D * v) / (4 * L), y = (B + 2 * u + 4 * D * v) / (4 * L), z = (2 * v - 4 * D * u) / (4 * L);
    const mean = (x + y) / 2, half = Math.hypot((x - y) / 2, z);
    const min = mean - half, max = mean + half;
    // direction of the larger eigenvalue; the squeezed axis is perpendicular
    const angleMajor = half > 0 ? Math.atan2(2 * z, x - y) / 2 : PI / 2;
    return { x, y, z, min, max, det: x * y - z * z, angleMajor, angleMinor: angleMajor - PI / 2 };
  }

  // The resolvent R = (-i nu I - M)^{-1} by its adjugate, and the two port maps, as complex 2 by 2 matrices
  // [[{re, im}, {re, im}], [{re, im}, {re, im}]]
  function resolvent(p, nu) {
    const q = params(p), D = q.detuning, rho = q.pump_fraction, { u, v } = pump(q);
    const P = (1 - rho * rho) * (D * D + 0.25);               // det at nu = 0: 1/4 + Delta^2 - |g|^2
    const dr = P - nu * nu, di = -nu, n2 = dr * dr + di * di;
    // multiply a numerator (ar + i ai) by conj(det)/|det|^2
    const over = (ar, ai) => ({ re: (ar * dr + ai * di) / n2, im: (ai * dr - ar * di) / n2 });
    return [[over(0.5 - u, -nu), over(v - D, 0)], [over(v + D, 0), over(0.5 + u, -nu)]];
  }
  function transfer(p, nu) {
    const q = params(p), e = q.escape, R = resolvent(q, nu), s = -Math.sqrt(e * (1 - e));
    const Te = R.map((row, i) => row.map((c, j) => ({ re: (i === j ? 1 : 0) - e * c.re, im: -e * c.im })));
    const Ti = R.map(row => row.map(c => ({ re: s * c.re, im: s * c.im })));
    return { R, Te, Ti };
  }

  // The prepared state of one setting: everything the projections need, computed once
  function prepare(p) {
    const q = params(p), D = q.detuning, rho = q.pump_fraction, { u, v } = pump(q);
    const c = Math.cos(q.homodyne_angle), s = Math.sin(q.homodyne_angle);
    return { q, D, u, v, e: q.escape, P: (1 - rho * rho) * (D * D + 0.25), c, s };
  }
  // Projections at one offset for the direction (c, s): [4 S, loss part of 4 S, G]
  function project(st, nu, c, s) {
    const dr = st.P - nu * nu, n2 = dr * dr + nu * nu;     // |det|^2, det = dr - i nu
    const { u, v, D, e } = st;
    // numerators of w = e^T R and of r = w e (before division by det)
    const w1r = c * (0.5 - u) + s * (v + D), w1i = -c * nu;
    const w2r = c * (v - D) + s * (0.5 + u), w2i = -s * nu;
    const rr = 0.5 - u * (c * c - s * s) + 2 * v * c * s, ri = -nu;
    // r = (rr + i ri) conj(det)/|det|^2 with conj(det) = dr + i nu
    const reR = (rr * dr - ri * nu) / n2, imR = (ri * dr + rr * nu) / n2;
    const w2 = (w1r * w1r + w1i * w1i + w2r * w2r + w2i * w2i) / n2;
    const loss = e * (1 - e) * w2;
    const noise = 1 - 2 * e * reR + e * w2;
    const gr = 1 - e * reR, gi = -e * imR;
    return [noise, loss, gr * gr + gi * gi];
  }
  // The four plotted ordinates at one offset
  function evaluate(st, nu) {
    const a = project(st, nu, st.c, st.s), b = project(st, nu, -st.s, st.c);
    return [a[0], b[0], a[2], b[2]];
  }
  function point(p, nu) {
    const st = prepare(p), a = project(st, nu, st.c, st.s), b = project(st, nu, -st.s, st.c);
    return { noise: a[0], noiseLoss: a[1], gain: a[2], noiseOrth: b[0], noiseOrthLoss: b[1], gainOrth: b[2] };
  }

  const tolerance = y => TOL_ABS + TOL_REL * Math.abs(y);

  // The offset grid: the seeds, the pole neighborhoods, midpoint refinement and polished extrema.
  // Only called for a stationary setting.
  function spectra(p, options = {}) {
    const st = prepare(p), dr = drift(st.q);
    const maxSamples = options.maxSamples ?? MAX_SAMPLES, maxDepth = options.maxDepth ?? MAX_DEPTH;
    const numax = Math.max(4, 3 * Math.abs(st.D));
    const half = (SEEDS - 1) / 2;
    const raw = [];
    for (let k = 0; k < SEEDS; k++) raw.push(numax * (k - half) / half);
    // pole neighborhoods: each pole oscillates at its frequency |Im lambda| and decays at -Re lambda
    const neighborhoods = dr.real
      ? [[0, dr.slowRate], [0, dr.fastRate]]
      : [[dr.oscillation, 0.5], [-dr.oscillation, 0.5]];
    let poleSamples = 0;
    for (const [center, gamma] of neighborhoods) {
      const step = gamma / POLE_DIVISIONS, n = POLE_SPAN * POLE_DIVISIONS;
      for (let j = -n; j <= n; j++) {
        const nu = center + j * step;
        if (Math.abs(nu) <= numax) { raw.push(nu); poleSamples++; }
      }
    }
    raw.sort((a, b) => a - b);
    const seeds = [];
    const merge = 1e-13 * numax;
    for (const nu of raw) if (!seeds.length || nu - seeds[seeds.length - 1] > merge) seeds.push(nu);
    // exact zero survives the merge (it is a seed); make sure of it
    const zeroAt = seeds.findIndex(nu => Math.abs(nu) <= merge);
    if (zeroAt >= 0) seeds[zeroAt] = 0;

    const nus = [], ys = CURVES.map(() => []);
    const failed = CURVES.map(() => false);
    let evaluations = 0, midpoints = 0;
    const evalAt = nu => { evaluations++; return evaluate(st, nu); };
    const push = (nu, y) => { nus.push(nu); for (let c = 0; c < 4; c++) ys[c].push(y[c]); };
    const minWidth = 2 * numax * 2 ** -maxDepth;
    function refine(a, ya, b, yb, depth) {
      const m = (a + b) / 2, ym = evalAt(m);
      midpoints++;
      let ok = true;
      const bad = [];
      for (let c = 0; c < 4; c++) if (!(Math.abs(ym[c] - (ya[c] + yb[c]) / 2) <= tolerance(ym[c]))) { ok = false; bad.push(c); }
      if (ok) return;
      if (depth >= maxDepth || b - a <= minWidth || nus.length + 2 > maxSamples) {
        for (const c of bad) failed[c] = true;
        return;
      }
      refine(a, ya, m, ym, depth + 1);
      push(m, ym);
      refine(m, ym, b, yb, depth + 1);
    }
    let prev = seeds[0], yPrev = evalAt(prev);
    push(prev, yPrev);
    for (let i = 1; i < seeds.length; i++) {
      const nu = seeds[i], y = evalAt(nu);
      refine(prev, yPrev, nu, y, 0);
      push(nu, y);
      prev = nu; yPrev = y;
    }

    // Polish interior local extrema of each curve by golden-section search between the neighbors. Every curve is
    // even in nu (T(-nu) is the complex conjugate of T(nu)), so an extremum at the zero sample is exact already.
    const extra = [];
    for (let c = 0; c < 4; c++) {
      const y = ys[c];
      let count = 0;
      for (let i = 1; i < nus.length - 1 && count < EXTREMA_PER_CURVE; i++) {
        const lo = y[i] < y[i - 1] && y[i] <= y[i + 1], hi = y[i] > y[i - 1] && y[i] >= y[i + 1];
        if ((!lo && !hi) || nus[i] === 0) continue;
        const scale = 1e-12 * (1 + Math.abs(y[i]));
        if (Math.abs(y[i] - y[i - 1]) <= scale && Math.abs(y[i + 1] - y[i]) <= scale) continue;
        count++;
        const sign = lo ? 1 : -1;
        const f = nu => sign * evalAt(nu)[c];
        let a = nus[i - 1], b = nus[i + 1];
        const r = (Math.sqrt(5) - 1) / 2;
        let x1 = b - r * (b - a), x2 = a + r * (b - a), f1 = f(x1), f2 = f(x2);
        for (let it = 0; it < 80 && b - a > 1e-13 * (1 + Math.abs(a)); it++) {
          if (f1 <= f2) { b = x2; x2 = x1; f2 = f1; x1 = b - r * (b - a); f1 = f(x1); }
          else { a = x1; x1 = x2; f1 = f2; x2 = a + r * (b - a); f2 = f(x2); }
        }
        const best = (a + b) / 2;
        if (Math.abs(best - nus[i]) > 1e-13 * (1 + Math.abs(best))) extra.push(best);
      }
    }
    if (extra.length) {
      const all = nus.map((nu, i) => [nu, [ys[0][i], ys[1][i], ys[2][i], ys[3][i]]]);
      for (const nu of extra) all.push([nu, evalAt(nu)]);
      all.sort((x, y) => x[0] - y[0]);
      nus.length = 0; for (const y of ys) y.length = 0;
      let last = -Infinity;
      for (const [nu, y] of all) if (nu - last > 1e-14 * (1 + Math.abs(nu))) { push(nu, y); last = nu; }
    }

    const zoom = dr.real && dr.slowRate < ZOOM_RATE ? { lo: -ZOOM_SPAN * dr.slowRate, hi: ZOOM_SPAN * dr.slowRate } : null;
    const out = {
      nu: nus, numax, zoom, evaluations, midpoints, poleSamples, seeds: SEEDS, samples: nus.length,
      resolved: Object.fromEntries(CURVES.map((id, c) => [id, !failed[c]]))
    };
    CURVES.forEach((id, c) => { out[id] = ys[c]; });
    out.noiseDomain = logDomain([out.noise, out.noiseOrth]);
    out.gainDomain = logDomain([out.gain, out.gainOrth]);
    return out;
  }

  // Whole decades containing the positive values, never narrower than [0.1, 10] nor wider than [1e-5, 1e5]
  function logDomain(arrays) {
    let lo = Infinity, hi = -Infinity;
    for (const a of arrays) for (const y of a) if (y > 0 && Number.isFinite(y)) { if (y < lo) lo = y; if (y > hi) hi = y; }
    const loExp = Number.isFinite(lo) ? Math.floor(Math.log10(lo) + 1e-12) : -1;
    const hiExp = Number.isFinite(hi) ? Math.ceil(Math.log10(hi) - 1e-12) : 1;
    return [Math.max(LOG_FLOOR, Math.min(0.1, 10 ** loExp)), Math.min(LOG_CEIL, Math.max(10, 10 ** hiExp))];
  }

  // The full frame of the ellipse panel: the smallest of 1, 1.5, 2, 3, 4, 6, 8 times a power of ten (and 0.75)
  // at least 1.12 times the larger semiaxis
  function ellipseFrame(semiMajor) {
    const want = 1.12 * Math.max(semiMajor, 0.5);
    if (want <= ELLIPSE_ZOOM_HALF) return ELLIPSE_ZOOM_HALF;
    const p = 10 ** Math.floor(Math.log10(want));
    for (const m of [1, 1.5, 2, 3, 4, 6, 8, 10]) if (m * p >= want - 1e-12) return m * p;
    return 10 * p;
  }

  // Printed numbers: four significant digits, trailing zeros trimmed, U+2212 for minus; scientific in TeX below
  // 1e-3 or from 1e5
  // Below 1e-12 a printed value is rounding residue: the smallest physical readout on the knob grid is about 2.5e-5
  const SNAP = 1e-12;
  function trimZeros(s) { return s.includes('.') ? s.replace(/0+$/, '').replace(/\.$/, '') : s; }
  function formatNumber(v) {
    if (!Number.isFinite(v)) return 'not finite';
    if (Math.abs(v) < SNAP) return '0';                 // rounding residue of an exact cancellation
    const a = Math.abs(v), sign = v < 0 ? MINUS : '';
    if (a < 1e-3 || a >= 1e5) {
      const [m, e] = a.toExponential(3).split('e');
      return `$${v < 0 ? '-' : ''}${trimZeros(m)}\\times10^{${Number(e)}}$`;
    }
    // Number(...) rewrites toPrecision's exponential form (3.960e+4 for 39600) as plain digits below 1e5
    return sign + String(Number(a.toPrecision(4)));
  }
  function formatEigenvalues(d) {
    const [a, b] = d.lambdas;
    if (a.im === 0) return `${formatNumber(a.re)} and ${formatNumber(b.re)}`;
    return `${formatNumber(a.re)} ± ${formatNumber(Math.abs(a.im))}i`;
  }
  // Multiples of pi/60 as fractions of pi
  function formatPhase(v) {
    const k = Math.round(v / PHASE_STEP);
    if (Math.abs(v - k * PHASE_STEP) > 1e-9) return formatNumber(v);
    if (k === 0) return '0';
    const gcd = (x, y) => (y ? gcd(y, x % y) : x);
    const g = gcd(Math.abs(k), 60), n = Math.abs(k) / g, d = 60 / g;
    return (k < 0 ? MINUS : '') + (n === 1 ? '' : n) + 'π' + (d === 1 ? '' : '/' + d);
  }
  const plainText = s => String(s).replace(/\$([^$]*)\$/g, (_, t) => t.replace(/\\times10\^\{(-?\d+)\}/, ' × 10^$1'));

  const READOUTS = Object.freeze([
    ['threshold_rate', 'Threshold rate $g_{\\rm thr}/\\kappa$'],
    ['drift_eigenvalues', 'Drift eigenvalues $\\lambda_\\pm/\\kappa$'],
    ['stability_margin', 'Stability margin $-\\max\\operatorname{Re}\\lambda_\\pm/\\kappa$'],
    ['variance_min', 'Smallest cavity variance (vacuum $1/4$)'],
    ['variance_max', 'Largest cavity variance (vacuum $1/4$)'],
    ['noise_zero', 'Output noise $4S_\\theta(0)$ (vacuum $1$)'],
    ['noise_zero_loss', 'Loss-port part of $4S_\\theta(0)$'],
    ['gain_zero', 'Same-axis power gain $\\mathcal G_\\theta(0)$'],
    ['bandwidth_excess', 'Excess-gain bandwidth $B_{\\rm ex}/\\kappa$']
  ]);
  const NO_STATE = 'No stationary state';
  const NOT_SCALAR = 'not a scalar resonant bandwidth';
  const NO_PEAK = 'no excess-gain peak';
  const NEAR = 1e-12;

  // The scalar resonant bandwidth applies to a real positive pump on resonance, ideal escape, and a homodyne
  // angle on a principal axis (theta = 0 or pi/2 mod pi), where one plotted curve is the amplified axis
  function bandwidthCase(q) {
    if (q.pump_fraction === 0) return 'off';
    const real = Math.abs(Math.sin(q.pump_phase)) <= NEAR && Math.cos(q.pump_phase) > 0;
    const principal = Math.abs(Math.sin(2 * q.homodyne_angle)) <= NEAR;
    return real && Math.abs(q.detuning) <= NEAR && Math.abs(1 - q.escape) <= NEAR && principal ? 'scalar' : 'other';
  }

  function compute(p) {
    const q = params(p), pm = pump(q), dr = drift(q);
    const stationary = dr.regime === 'stable';
    const cov = stationary ? covariance(q) : null;
    const sp = stationary ? spectra(q) : null;
    const zero = stationary ? point(q, 0) : null;
    const bw = bandwidthCase(q);
    const values = {
      threshold_rate: pm.gthr,
      drift_eigenvalues: dr.lambdas.map(l => [l.re, l.im]),
      stability_margin: dr.margin,
      variance_min: cov ? cov.min : null,
      variance_max: cov ? cov.max : null,
      noise_zero: zero ? zero.noise : null,
      noise_zero_loss: zero ? zero.noiseLoss : null,
      gain_zero: zero ? zero.gain : null,
      bandwidth_excess: stationary && bw === 'scalar' ? 1 - 2 * pm.gabs : null
    };
    const text = {
      threshold_rate: formatNumber(values.threshold_rate),
      drift_eigenvalues: formatEigenvalues(dr),
      stability_margin: formatNumber(values.stability_margin),
      variance_min: cov ? formatNumber(cov.min) : NO_STATE,
      variance_max: cov ? formatNumber(cov.max) : NO_STATE,
      noise_zero: zero ? formatNumber(zero.noise) : NO_STATE,
      noise_zero_loss: zero ? formatNumber(zero.noiseLoss) : NO_STATE,
      gain_zero: zero ? formatNumber(zero.gain) : NO_STATE,
      bandwidth_excess: !stationary ? NO_STATE : bw === 'scalar' ? formatNumber(values.bandwidth_excess) : bw === 'off' ? NO_PEAK : NOT_SCALAR
    };
    const readouts = READOUTS.map(([id, label]) => ({ id, label, value: text[id] }));

    let warning = null;
    if (dr.regime === 'threshold') warning = 'At threshold one drift eigenvalue is zero: vacuum noise accumulates along that direction without bound, so there is no stationary ellipse, spectrum or gain.';
    else if (dr.regime === 'growing') warning = 'Above threshold a drift eigenvalue is positive: this linear model grows without bound. A saturated oscillator needs pump depletion or a Kerr shift, which the model omits.';
    let note = null;
    if (q.escape === 0) note = 'At zero escape the measured port only reflects its own incident vacuum: unit gain and vacuum noise, whatever the cavity does.';
    else if (sp && Object.values(sp.resolved).some(r => !r)) note = 'Sampling unresolved: the marked curve is drawn as separate samples.';

    const ellipse = cov ? (() => {
      const semiMajor = Math.sqrt(cov.max), semiMinor = Math.sqrt(cov.min), frame = ellipseFrame(semiMajor);
      return {
    formatNumber, stationary: true, semiMajor, semiMinor, angleMajor: cov.angleMajor, frame, zoom: frame > ELLIPSE_ZOOM_ABOVE ? ELLIPSE_ZOOM_HALF : null };
    })() : { stationary: false };

    return {
      params: q, pump: pm, drift: dr, stationary, covariance: cov, spectra: sp, values, readouts, warning, note,
      plots: {
        ports: { escape: q.escape, kappaE: q.escape, kappaI: 1 - q.escape, gabs: pm.gabs, psi: q.pump_phase, detuning: q.detuning, theta: q.homodyne_angle, regime: dr.regime },
        ellipse,
        poles: { lambdas: dr.lambdas, regime: dr.regime, frame: POLE_FRAME },
        spectra: sp
      }
    };
  }

  return {
    LAB_ID, DEFAULTS, IDS, PHASE_STEP, SEEDS, POLE_SPAN, POLE_DIVISIONS, TOL_ABS, TOL_REL, MAX_SAMPLES, MAX_DEPTH, ZOOM_RATE, ZOOM_SPAN,
    LOG_FLOOR, LOG_CEIL, ELLIPSE_ZOOM_HALF, ELLIPSE_ZOOM_ABOVE, POLE_FRAME, CURVES, READOUTS, NO_STATE, NOT_SCALAR, NO_PEAK,
    params, pump, drift, covariance, resolvent, transfer, point, spectra, logDomain, ellipseFrame, bandwidthCase,
    formatNumber, formatPhase, formatEigenvalues, plainText, compute
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // The view draws, in one column at the measured width of the plot area (CSS pixels, so every text is 12 px):
  //   1. the cavity and its ports: the pumped mode, the measured port (solid, plot-primary) to the homodyne detector,
  //      the loss port (dashed, plot-secondary) to an unobserved load, each line as thick as its rate, the pump arrow
  //      (plot-accent) with |g|/kappa and a dial at psi;
  //   2. a row of square panels: the cavity ellipse in a frame holding all of it, the same near the vacuum circle when
  //      the full frame is wider than +-1.5 (marked by a dashed square), and the drift eigenvalues;
  //   3. the output noise and 4. the projected power gain against the offset on logarithmic axes, each with a zoom
  //      panel when the slower drift rate is below 0.1 kappa (shaded on the full view).
  // Solid lines belong to the homodyne angle theta, dashed to theta + pi/2, dotted to vacuum or unit gain.
  // At and above threshold the ellipse, spectra and gains are replaced by "No stationary state".

  const SVG_NS = 'http://www.w3.org/2000/svg';
  const FONT = 12, SMALL = 9;                 // px: every text, and sub- and superscripts
  const GAP = 8;                              // px between panels
  const MIN_WIDTH = 280, FALLBACK_WIDTH = 520;
  const PANEL_MAX = 280, PANEL_MIN3 = 160;    // square panels: at most 280 px; three per row from 3 x 160 px
  const SIDE_BY_SIDE = 560;                   // a spectrum and its zoom side by side from this width
  const MINUS = '−';
  const STYLES = Object.freeze({
    main: Object.freeze({ role: 'primary', dash: null, width: 2 }),
    orth: Object.freeze({ role: 'secondary', dash: '6 4', width: 2 }),
    ref: Object.freeze({ role: 'reference', dash: '2 3', width: 1.5 }),
    ellipse: Object.freeze({ role: 'primary', dash: null, width: 2 }),
    axes: Object.freeze({ role: 'primary', dash: null, width: 1.25 }),
    vacuum: Object.freeze({ role: 'reference', dash: '5 4', width: 1.5 }),
    half: Object.freeze({ role: 'tertiary', dash: '1.5 3', width: 1.5 }),
    zoom: Object.freeze({ role: 'accent', dash: '4 3', width: 1.25 }),
    boundary: Object.freeze({ role: 'warning', dash: '5 4', width: 1.5 }),
    measured: Object.freeze({ role: 'primary', dash: null }),
    loss: Object.freeze({ role: 'secondary', dash: '6 4' }),
    pump: Object.freeze({ role: 'accent', dash: null, width: 2 })
  });
  const NO_STATE = 'No stationary state';
  const LEGENDS = Object.freeze({
    ports: Object.freeze([['measured', 'measured port, to the detector', 'line'], ['loss', 'loss port, not observed', 'line'], ['pump', 'pump', 'arrow']]),
    state: Object.freeze([['ellipse', 'cavity ellipse and its axes', 'line'], ['vacuum', 'vacuum circle', 'line'], ['half', 'half the vacuum variance', 'line'],
      ['zoom', 'zoomed region', 'line'], ['plus', '*λ*_{+}', 'circle'], ['minus', '*λ*_{−}', 'square'], ['boundary', 'Re *λ* = 0', 'line']]),
    noise: Object.freeze([['main', '4*S*_{*θ*}', 'line'], ['orth', '4*S*_{*θ*+π/2}', 'line'], ['ref', 'vacuum', 'line'], ['zoom', 'zoomed band', 'line']]),
    gain: Object.freeze([['main', '𝒢_{*θ*}', 'line'], ['orth', '𝒢_{*θ*+π/2}', 'line'], ['ref', 'unit gain', 'line'], ['zoom', 'zoomed band', 'line']])
  });

  const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
  const f1 = v => String(Math.round(v * 10) / 10 + 0);
  const signed = s => String(s).replace(/^-/, MINUS);

  // A small markup for SVG text: *x* italic, _{x} subscript, ^{x} superscript
  function runs(s) {
    const out = [];
    let italic = false, mode = null, buf = '';
    const push = () => { if (buf) out.push({ text: buf, italic, mode }); buf = ''; };
    for (let i = 0; i < s.length; i++) {
      const c = s[i];
      if (c === '*') { push(); italic = !italic; }
      else if ((c === '_' || c === '^') && s[i + 1] === '{') { push(); mode = c === '_' ? 'sub' : 'sup'; i++; }
      else if (c === '}' && mode) { push(); mode = null; }
      else buf += c;
    }
    push();
    return out;
  }
  const plain = s => runs(s).map(r => r.text).join('');
  function tspans(s) {
    let shift = 0, out = '';
    for (const r of runs(s)) {
      const want = r.mode === 'sub' ? 3 : r.mode === 'sup' ? -5 : 0, dy = want - shift;
      shift = want;
      const attrs = (dy ? ` dy="${dy}"` : '') + (r.italic ? ' font-style="italic"' : '') + (r.mode ? ` font-size="${SMALL}"` : '');
      out += attrs ? `<tspan${attrs}>${esc(r.text)}</tspan>` : esc(r.text);
    }
    return out;
  }
  function text(x, y, s, { anchor = 'start', fill = 'var(--text)', kind = 'label', rotate = false } = {}) {
    const pos = rotate ? `x="0" y="0" transform="translate(${f1(x)} ${f1(y)}) rotate(-90)"` : `x="${f1(x)}" y="${f1(y)}"`;
    return `<text ${pos} text-anchor="${anchor}" fill="${fill}" font-size="${FONT}" data-text="${kind}">${tspans(s)}</text>`;
  }
  const stroke = (st, w) => `stroke="var(--plot-${st.role})" stroke-width="${w ?? st.width}"${st.dash ? ` stroke-dasharray="${st.dash}"` : ''}`;
  const svgOpen = (id, w, h, label) => `<svg xmlns="${SVG_NS}" width="${w}" height="${h}" viewBox="0 0 ${w} ${h}" role="img" aria-label="${esc(label)}" data-output="${id}" style="display:block;width:${w}px;max-width:100%;height:auto;font-family:var(--sans,sans-serif);overflow:visible">`;

  // Path data from points mapped to pixels; points within half a pixel of the last kept one are dropped
  function pathData(pts, X, Y) {
    let d = '', lx = NaN, ly = NaN, open = false;
    for (const [x, y] of pts) {
      if (!Number.isFinite(x) || !Number.isFinite(y)) { open = false; continue; }
      const px = X(x), py = Y(y);
      if (open && Math.abs(px - lx) < 0.5 && Math.abs(py - ly) < 0.5) continue;
      d += `${open ? 'L' : 'M'}${f1(px)} ${f1(py)}`;
      lx = px; ly = py; open = true;
    }
    return d;
  }

  // Nice linear ticks
  function niceTicks(lo, hi, count = 5) {
    const span = hi - lo, raw = span / Math.max(1, count - 1), p = 10 ** Math.floor(Math.log10(raw));
    const step = [1, 2, 2.5, 5, 10].map(m => m * p).find(s => s >= raw * 0.999) || 10 * p;
    const out = [];
    for (let k = Math.ceil(lo / step - 1e-9); k * step <= hi + 1e-9 * step; k++) out.push(Math.abs(k * step) < 1e-12 * step ? 0 : k * step);
    return { values: out, step };
  }
  function tickLabel(v, step) {
    const m = step / 10 ** Math.floor(Math.log10(step) + 1e-12);
    const decimals = Math.max(0, Math.ceil(-Math.log10(step) - 1e-9) + (Math.abs(m - 2.5) < 1e-9 ? 1 : 0));
    return signed(Number(v.toFixed(Math.min(decimals, 6))).toString());
  }
  // The ellipse panels: ticks at 0 and at plus and minus the largest of 0.5, 1, 2, 3, 4, 5, 6, 8, 10, ... within the frame
  function ellipseTicks(F) {
    let t = 0.5;
    for (const n of [1, 2, 3, 4, 5, 6, 8]) if (n <= F + 1e-12) t = n;
    for (let p = 10; p <= F + 1e-12; p *= 10) for (const n of [1, 2, 3, 4, 5, 6, 8]) if (n * p <= F + 1e-12) t = n * p;
    return [-t, 0, t];
  }
  const SUPER = { '-': '⁻', 0: '⁰', 1: '¹', 2: '²', 3: '³', 4: '⁴', 5: '⁵', 6: '⁶', 7: '⁷', 8: '⁸', 9: '⁹' };
  function decadeLabel(e) {
    if (e >= -2 && e <= 3) return String(10 ** e >= 1 ? 10 ** e : Number((10 ** e).toFixed(-e)));
    return '10' + String(e).split('').map(c => SUPER[c]).join('');
  }

  // A rectangular plot frame: title, grid, box, ticks and axis labels. Returns markup and the mapping.
  function frame({ x0, y0, w, h, title, xLabel, yLabel, xTicks, yTicks, X, Y, border = null, yLabelX = 13 }) {
    let s = text(x0 + w / 2, 16, title, { anchor: 'middle', kind: 'title' });
    s += '<g data-part="grid">';
    for (const t of xTicks) s += `<path d="M${f1(X(t.v))} ${y0}V${y0 + h}" stroke="var(--line)" stroke-width="1" fill="none"/>`;
    for (const t of yTicks) s += `<path d="M${x0} ${f1(Y(t.v))}H${x0 + w}" stroke="var(--line)" stroke-width="1" fill="none"/>`;
    s += '</g>';
    s += `<rect x="${x0}" y="${y0}" width="${w}" height="${h}" fill="none" ${border ? stroke(border) : 'stroke="var(--muted)" stroke-width="1"'}/>`;
    for (const t of xTicks) if (t.label !== null) s += text(X(t.v), y0 + h + 20, t.label, { anchor: 'middle', fill: 'var(--muted)', kind: 'tick' });
    for (const t of yTicks) if (t.label !== null) s += text(x0 - 5, Y(t.v) + 4, t.label, { anchor: 'end', fill: 'var(--muted)', kind: 'tick' });
    s += text(x0 + w / 2, y0 + h + 37, xLabel, { anchor: 'middle', fill: 'var(--muted)', kind: 'axis' });
    s += text(yLabelX, y0 + h / 2, yLabel, { anchor: 'middle', fill: 'var(--muted)', kind: 'axis', rotate: true });
    return s;
  }
  function masked(x0, y0, w, h, lines) {
    return `<rect x="${x0}" y="${y0}" width="${w}" height="${h}" fill="var(--plot-warning)" fill-opacity="0.06" stroke="none" data-mask="true"/>` +
      lines.map((line, i) => text(x0 + w / 2, y0 + h / 2 + (i - (lines.length - 1) / 2) * 17 + 4, line, { anchor: 'middle', fill: i ? 'var(--muted)' : 'var(--plot-warning)', kind: 'mask' })).join('');
  }
  function arrowHead(x, y, angle, size = 7) {
    const a = 0.45;
    return `M${f1(x - size * Math.cos(angle - a))} ${f1(y - size * Math.sin(angle - a))}L${f1(x)} ${f1(y)}L${f1(x - size * Math.cos(angle + a))} ${f1(y - size * Math.sin(angle + a))}`;
  }

  // ---------------------------------------------------------------------------------------------------------------
  // 1. The cavity and its ports
  // ---------------------------------------------------------------------------------------------------------------
  function portsMarkup(model, r, W) {
    const P = r.plots.ports, H = 150, cx = W / 2, cy = 94, ch = 48;
    const cw = Math.max(100, Math.min(170, Math.round(0.32 * W)));
    const xl = cx - cw / 2, xr = cx + cw / 2, xd = 30, xt = W - 30;
    const warn = P.regime !== 'stable';
    let s = svgOpen('cavity_ports', W, H, 'The cavity and its ports');
    // ports: thickness 1.5 + 5 kappa_j / kappa; a closed port is a thin dotted line
    const port = (x0, x1, kappa, st, id) => {
      const closed = kappa <= 0;
      return `<path data-series="${id}" d="M${f1(x0)} ${cy}H${f1(x1)}" fill="none" stroke="var(--plot-${st.role})" stroke-width="${closed ? 1 : f1(1.5 + 5 * kappa)}"${closed ? ' stroke-dasharray="1.5 3"' : st.dash ? ` stroke-dasharray="${st.dash}"` : ''}/>`;
    };
    s += port(xd, xl, P.kappaE, STYLES.measured, 'measured') + port(xr, xt, P.kappaI, STYLES.loss, 'loss');
    // flow arrows: vacuum in above each line, outputs below
    const flow = (x0, x1, y, id) => {
      const ang = Math.atan2(0, x1 - x0);
      return `<path data-flow="${id}" d="M${f1(x0)} ${y}H${f1(x1)}${arrowHead(x1, y, ang)}" fill="none" stroke="var(--muted)" stroke-width="1.25"/>`;
    };
    const lm = (xd + xl) / 2, rm = (xr + xt) / 2, la = Math.min(22, (xl - xd) / 2 - 6), ra = Math.min(22, (xt - xr) / 2 - 6);
    s += flow(lm - la, lm + la, cy - 10, 'in-measured') + flow(lm + la, lm - la, cy + 10, 'out-measured');
    s += flow(rm + ra, rm - ra, cy - 10, 'in-loss') + flow(rm - ra, rm + ra, cy + 10, 'out-loss');
    s += text(lm, cy - 20, 'vacuum in', { anchor: 'middle', fill: 'var(--muted)' }) + text(rm, cy - 20, 'vacuum in', { anchor: 'middle', fill: 'var(--muted)' });
    s += text(lm, cy + 26, 'output', { anchor: 'middle', fill: 'var(--muted)' }) + text(rm, cy + 26, 'lost', { anchor: 'middle', fill: 'var(--muted)' });
    s += text(lm, cy + 44, `*κ*_{e} = ${model.formatNumber(P.kappaE)}*κ*`, { anchor: 'middle', kind: 'rate' });
    s += text(rm, cy + 44, `*κ*_{i} = ${model.formatNumber(P.kappaI)}*κ*`, { anchor: 'middle', kind: 'rate' });
    // detector: a D shape at the left end, its label above
    s += `<path data-part="detector" d="M4 ${cy - 12}H16A12 12 0 0 1 16 ${cy + 12}H4Z" fill="none" stroke="var(--plot-${STYLES.measured.role})" stroke-width="2"/>`;
    s += text(4, 16, 'homodyne', { fill: 'var(--muted)' }) + text(4, 32, `*θ* = ${model.formatPhase(P.theta)}`, { kind: 'theta' });
    // unobserved load at the right end
    s += `<path data-part="load" d="M${W - 26} ${cy - 12}h18v24h-18Z M${W - 26} ${cy + 12}L${W - 8} ${cy - 12}" fill="none" stroke="var(--plot-${STYLES.loss.role})" stroke-width="1.5"/>`;
    // the cavity
    s += `<rect data-part="cavity" x="${f1(xl)}" y="${cy - ch / 2}" width="${cw}" height="${ch}" rx="10" fill="var(--plot-primary)" fill-opacity="0.08" stroke="${warn ? 'var(--plot-warning)' : 'var(--text)'}" stroke-width="1.5"/>`;
    s += text(cx, cy - 4, 'mode *a*', { anchor: 'middle' }) + text(cx, cy + 14, `*Δ*/*κ* = ${model.formatNumber(P.detuning)}`, { anchor: 'middle', kind: 'detuning' });
    // the pump arrow, its rate, and a dial at psi
    s += `<path data-series="pump" d="M${f1(cx)} 4V${cy - ch / 2 - 2}${arrowHead(cx, cy - ch / 2 - 2, Math.PI / 2, 8)}" fill="none" ${stroke(STYLES.pump)}/>`;
    s += text(cx + 8, 18, 'pump at 2*ω*_{d}', { fill: 'var(--muted)' }) + text(cx + 8, 34, `|*g*|/*κ* = ${model.formatNumber(P.gabs)}`, { kind: 'pump-rate' });
    const dx = cx - 36, dy = 30, R = 12;
    s += `<g data-part="dial"><circle cx="${f1(dx)}" cy="${dy}" r="${R}" fill="none" stroke="var(--muted)" stroke-width="1"/>` +
      `<path d="M${f1(dx)} ${dy}H${f1(dx + R)}" stroke="var(--muted)" stroke-width="1" stroke-dasharray="1.5 2" fill="none"/>` +
      `<path data-series="psi" d="M${f1(dx)} ${dy}L${f1(dx + R * Math.cos(P.psi))} ${f1(dy - R * Math.sin(P.psi))}" stroke="var(--plot-${STYLES.pump.role})" stroke-width="2" fill="none"/></g>`;
    s += text(cx - 8, 60, `*ψ* = ${model.formatPhase(P.psi)}`, { anchor: 'end', kind: 'psi' });
    return s + '</svg>';
  }

  // ---------------------------------------------------------------------------------------------------------------
  // 2. The cavity ellipse, the panel near the vacuum circle and the drift eigenvalues
  // ---------------------------------------------------------------------------------------------------------------
  function panelGeometry(S) {
    const ml = 40, mr = 8, top = 26, Q = S - ml - mr;
    return { ml, top, Q, H: top + Q + 43 };
  }
  function ellipseMarkup(model, r, S, zoomPanel, uid) {
    const E = r.plots.ellipse, g = panelGeometry(S), id = zoomPanel ? 'cavity_ellipse_zoom' : 'cavity_ellipse';
    const title = zoomPanel ? 'Zoom near vacuum' : 'Cavity ellipse';
    const F = zoomPanel ? E.zoom : E.stationary ? E.frame : 0.75;
    const X = x => g.ml + g.Q * (x + F) / (2 * F), Y = y => g.top + g.Q * (F - y) / (2 * F);
    const ticks = ellipseTicks(F).map(v => ({ v, label: tickLabel(v, Math.abs(v) || 1) }));
    let s = svgOpen(id, S, g.H, title);
    s += frame({ x0: g.ml, y0: g.top, w: g.Q, h: g.Q, title, xLabel: '*X*', yLabel: '*Y*', xTicks: ticks, yTicks: ticks, X, Y, border: zoomPanel ? STYLES.zoom : null });
    if (!E.stationary) return s + masked(g.ml, g.top, g.Q, g.Q, [NO_STATE]) + '</svg>';
    const clip = `${uid}-clip-${id}`;
    s += `<defs><clipPath id="${clip}"><rect x="${g.ml}" y="${g.top}" width="${g.Q}" height="${g.Q}"/></clipPath></defs><g clip-path="url(#${clip})">`;
    const circle = (rad, st, sid) => `<circle data-series="${sid}" cx="${f1(X(0))}" cy="${f1(Y(0))}" r="${f1(rad * g.Q / (2 * F))}" fill="none" ${stroke(st)}/>`;
    s += circle(Math.sqrt(1 / 8), STYLES.half, 'half') + circle(0.5, STYLES.vacuum, 'vacuum');
    const c = Math.cos(E.angleMajor), sn = Math.sin(E.angleMajor), a = E.semiMajor, b = E.semiMinor, pts = [];
    for (let k = 0; k <= 96; k++) {
      const t2 = 2 * Math.PI * k / 96, x = a * Math.cos(t2), y = b * Math.sin(t2);
      pts.push([x * c - y * sn, x * sn + y * c]);
    }
    s += `<path data-series="ellipse" d="${pathData(pts, X, Y)}Z" fill="var(--plot-primary)" fill-opacity="0.12" ${stroke(STYLES.ellipse)}/>`;
    s += `<path data-series="axes" d="M${f1(X(-a * c))} ${f1(Y(-a * sn))}L${f1(X(a * c))} ${f1(Y(a * sn))}M${f1(X(b * sn))} ${f1(Y(-b * c))}L${f1(X(-b * sn))} ${f1(Y(b * c))}" fill="none" ${stroke(STYLES.axes)}/>`;
    if (!zoomPanel && E.zoom) {
      const z = E.zoom;
      s += `<rect data-series="zoom" x="${f1(X(-z))}" y="${f1(Y(z))}" width="${f1(X(z) - X(-z))}" height="${f1(Y(-z) - Y(z))}" fill="none" ${stroke(STYLES.zoom)}/>`;
    }
    return s + '</g></svg>';
  }
  function polesMarkup(model, r, S) {
    const P = r.plots.poles, g = panelGeometry(S), [x0, x1] = P.frame.x, [y0, y1] = P.frame.y;
    const X = x => g.ml + g.Q * (x - x0) / (x1 - x0), Y = y => g.top + g.Q * (y1 - y) / (y1 - y0);
    const xTicks = [-1.5, -1, -0.5, 0, 0.5].map(v => ({ v, label: v === -1 || v === 0 ? tickLabel(v, 1) : null }));
    const yTicks = [-2, -1, 0, 1, 2].map(v => ({ v, label: v % 2 === 0 ? tickLabel(v, 1) : null }));
    let s = svgOpen('drift_poles', S, g.H, 'Drift eigenvalues');
    s += frame({ x0: g.ml, y0: g.top, w: g.Q, h: g.Q, title: 'Drift eigenvalues', xLabel: 'Re *λ*/*κ*', yLabel: 'Im *λ*/*κ*', xTicks, yTicks, X, Y });
    s += `<rect data-part="growth" x="${f1(X(0))}" y="${g.top}" width="${f1(X(x1) - X(0))}" height="${g.Q}" fill="var(--plot-warning)" fill-opacity="0.08" stroke="none"/>`;
    s += `<path data-series="boundary" d="M${f1(X(0))} ${g.top}V${g.top + g.Q}" fill="none" ${stroke(STYLES.boundary)}/>`;
    const clampX = v => Math.max(x0, Math.min(x1, v)), clampY = v => Math.max(y0, Math.min(y1, v));
    const [lp, lm] = P.lambdas;
    const qx = X(clampX(lm.re)), qy = Y(clampY(lm.im));
    s += `<rect data-series="minus" x="${f1(qx - 4.5)}" y="${f1(qy - 4.5)}" width="9" height="9" fill="var(--plot-secondary)" stroke="none"/>`;
    s += `<circle data-series="plus" cx="${f1(X(clampX(lp.re)))}" cy="${f1(Y(clampY(lp.im)))}" r="6" fill="none" stroke="var(--plot-primary)" stroke-width="2"/>`;
    return s + '</svg>';
  }
  function stateLayout(W, count) {
    const cols = Math.min(count, W >= 3 * PANEL_MIN3 + 2 * GAP ? 3 : 2);
    return { cols, S: Math.min(PANEL_MAX, Math.floor((W - (cols - 1) * GAP) / cols)) };
  }
  function stateMarkups(model, r, W, uid) {
    const E = r.plots.ellipse, zoom = Boolean(E.stationary && E.zoom), count = zoom ? 3 : 2, { S } = stateLayout(W, count);
    const out = [{ id: 'cavity_ellipse', svg: ellipseMarkup(model, r, S, false, uid) }];
    if (zoom) out.push({ id: 'cavity_ellipse_zoom', svg: ellipseMarkup(model, r, S, true, uid) });
    out.push({ id: 'drift_poles', svg: polesMarkup(model, r, S) });
    return { S, panels: out };
  }

  // ---------------------------------------------------------------------------------------------------------------
  // 3, 4. Output noise and projected power gain
  // ---------------------------------------------------------------------------------------------------------------
  const SPECTRA = Object.freeze({
    noise: Object.freeze({ id: 'noise_spectrum', title: 'Output noise', yLabel: 'noise / vacuum', keys: ['noise', 'noiseOrth'], domain: 'noiseDomain' }),
    gain: Object.freeze({ id: 'power_gain', title: 'Projected power gain', yLabel: 'power gain', keys: ['gain', 'gainOrth'], domain: 'gainDomain' })
  });
  function spectrumPanel(model, r, kind, x0w, w, h, range, zoomPanel, uid) {
    const spec = SPECTRA[kind], sp = r.spectra, ml = 50, mr = 10, top = 26;
    const pw = w - ml - mr, x0 = x0w + ml;
    const [lo, hi] = sp ? sp[spec.domain] : [0.1, 10];
    const L0 = Math.log10(lo), L1 = Math.log10(hi);
    const X = x => x0 + pw * (x - range[0]) / (range[1] - range[0]);
    const Y = y => top + h - h * (Math.log10(Math.max(y, lo / 10)) - L0) / (L1 - L0);
    const nt = niceTicks(range[0], range[1], 5);
    const xTicks = nt.values.map(v => ({ v, label: tickLabel(v, nt.step) }));
    const decades = [];
    for (let e = Math.round(L0); e <= Math.round(L1); e++) decades.push(e);
    const every = decades.length > 7 ? 2 : 1;
    const yTicks = decades.map(e => ({ v: 10 ** e, label: (e - decades[0]) % every === 0 || e === 0 ? decadeLabel(e) : null }));
    const title = zoomPanel ? `Zoom: |*ν*|/*κ* ≤ ${model.formatNumber(range[1])}` : spec.title;
    let s = frame({ x0, y0: top, w: pw, h, title, xLabel: 'offset *ν*/*κ*', yLabel: spec.yLabel, xTicks, yTicks, X, Y, border: zoomPanel ? STYLES.zoom : null, yLabelX: 13 + x0w });
    if (!sp) return s + masked(x0, top, pw, h, [NO_STATE, r.drift.regime === 'threshold' ? 'threshold: a zero drift eigenvalue' : 'above threshold: the drift grows']);
    const clip = `${uid}-clip-${spec.id}-${zoomPanel ? 'zoom' : 'main'}`;
    s += `<defs><clipPath id="${clip}"><rect x="${x0}" y="${top}" width="${pw}" height="${h}"/></clipPath></defs><g clip-path="url(#${clip})">`;
    if (!zoomPanel && sp.zoom) s += `<rect data-series="zoom" x="${f1(X(sp.zoom.lo))}" y="${top}" width="${f1(X(sp.zoom.hi) - X(sp.zoom.lo))}" height="${h}" fill="var(--plot-accent)" fill-opacity="0.12" ${stroke(STYLES.zoom)}/>`;
    s += `<path data-series="ref" d="M${x0} ${f1(Y(1))}H${x0 + pw}" fill="none" ${stroke(STYLES.ref)}/>`;
    const pick = key => {
      const pts = [];
      for (let i = 0; i < sp.nu.length; i++) if (sp.nu[i] >= range[0] - 1e-12 && sp.nu[i] <= range[1] + 1e-12) pts.push([sp.nu[i], sp[key][i]]);
      return pts;
    };
    const unresolved = [];
    spec.keys.forEach((key, i) => {
      const st = i ? STYLES.orth : STYLES.main, sid = i ? 'orth' : 'main', pts = pick(key);
      if (sp.resolved[key]) s += `<g class="plot-series" data-series-kind="line"><path data-series="${sid}" d="${pathData(pts, X, Y)}" fill="none" ${stroke(st)} stroke-linejoin="round"/></g>`;
      else {
        unresolved.push(key);
        s += `<g data-series="${sid}" data-unresolved="true" fill="var(--plot-${st.role})">${pts.map(([x, y]) => `<circle cx="${f1(X(x))}" cy="${f1(Y(y))}" r="1.5"/>`).join('')}</g>`;
      }
    });
    s += '</g>';
    if (unresolved.length) s += text(x0 + 6, top + 16, 'Sampling unresolved', { fill: 'var(--plot-warning)', kind: 'unresolved' });
    return s;
  }
  function spectrumLayout(W, zoom) {
    if (!zoom) return { side: false, panels: [{ x: 0, w: W, h: Math.max(150, Math.min(210, Math.round(0.42 * W))) }] };
    if (W >= SIDE_BY_SIDE) {
      const wm = Math.floor(0.6 * (W - GAP)), h = Math.max(150, Math.min(210, Math.round(0.42 * wm)));
      return { side: true, panels: [{ x: 0, w: wm, h }, { x: wm + GAP, w: W - GAP - wm, h }] };
    }
    const h = Math.max(150, Math.min(210, Math.round(0.42 * W)));
    return { side: false, panels: [{ x: 0, w: W, h }, { x: 0, w: W, h: Math.max(130, h - 30) }] };
  }
  function spectrumMarkup(model, r, kind, W, uid) {
    const spec = SPECTRA[kind], sp = r.spectra, zoom = sp && sp.zoom;
    const lay = spectrumLayout(W, zoom);
    const full = sp ? [-sp.numax, sp.numax] : [-4, 4];
    let body = '', y = 0, height = 0;
    lay.panels.forEach((p, i) => {
      const range = i ? [zoom.lo, zoom.hi] : full, ph = p.h + 26 + 43;
      const top = lay.side ? 0 : y;
      body += `<g transform="translate(0 ${top})" data-panel="${i ? 'zoom' : 'main'}">${spectrumPanel(model, r, kind, p.x, p.w, p.h, range, i === 1, uid)}</g>`;
      if (!lay.side) y += ph + (i ? 0 : GAP);
      height = Math.max(height, lay.side ? ph : y);
    });
    return svgOpen(spec.id, W, height, spec.title) + body + '</svg>';
  }

  // ---------------------------------------------------------------------------------------------------------------
  // Legends, knobs and the mount
  // ---------------------------------------------------------------------------------------------------------------
  function swatch(key, kind) {
    const st = STYLES[key];
    if (kind === 'circle') return '<circle cx="10" cy="8" r="5" fill="none" stroke="var(--plot-primary)" stroke-width="2"/>';
    if (kind === 'square') return '<rect x="5.5" y="3.5" width="9" height="9" fill="var(--plot-secondary)"/>';
    if (kind === 'arrow') return `<path d="M1 8H18${arrowHead(18, 8, 0, 6)}" fill="none" ${stroke(st)}/>`;
    const w = st.width ?? 3;
    return `<path d="M1 8H19" fill="none" stroke="var(--plot-${st.role})" stroke-width="${w}"${st.dash ? ` stroke-dasharray="${st.dash}"` : ''}/>`;
  }
  const tip = s => String(s || '').replace(/\$([^$]*)\$/g, (_, t) => t
    .replace(/\\(rm|mathrm)\s*/g, '').replace(/\\sqrt\{([^}]*)\}/g, '√($1)').replace(/\\(Delta|omega|kappa|rho|psi|theta|epsilon|pi|lambda)/g, (m, n) =>
      ({ Delta: 'Δ', omega: 'ω', kappa: 'κ', rho: 'ρ', psi: 'ψ', theta: 'θ', epsilon: 'ε', pi: 'π', lambda: 'λ' }[n]))
    .replace(/\\arg\s*/g, 'arg ').replace(/\\(cos|sin)/g, '$1').replace(/\\dots/g, '…').replace(/[{}]/g, '').replace(/-/g, MINUS));

  StudyLab.register('pumped-cavity-quadratures', function mount(root, ctx) {
    const model = ctx.model;
    const doc = root.ownerDocument || document;
    const make = (tag, parent, className) => {
      const e = doc.createElement(tag);
      if (className) e.className = className;
      if (parent) parent.appendChild(e);
      return e;
    };
    const param = id => ctx.card.parameters.find(p => p.id === id);
    const layout = ctx.layout(root);

    // Controls: three SDK sliders and two phase knobs on the pi/60 grid
    const knobs = [];
    function phaseKnob(id, kmin, kmax) {
      const spec = param(id), compiled = ctx.card.rendered && ctx.card.rendered.parameters && ctx.card.rendered.parameters[id];
      const holder = make('label', layout.controls, 'lab-control');
      const label = make('span', holder, 'control-label');
      label.innerHTML = ((compiled && compiled.symbol) || ctx.tex(spec.symbol)) + ' ' + esc(spec.label);
      holder.title = tip(spec.meaning);
      make('small', holder).innerHTML = (compiled && compiled.units) || esc(spec.units);
      const input = make('input', holder);
      input.type = 'range'; input.min = '0'; input.max = String(kmax - kmin); input.step = '1';
      input.id = `${ctx.id}-${id}`;
      const output = make('output', holder);
      output.htmlFor = input.id;
      const valueAt = pos => ((pos + kmin) / 60) * Math.PI;
      const positionOf = v => Math.max(0, Math.min(kmax - kmin, Math.round(v / model.PHASE_STEP) - kmin));
      const onInput = () => ctx.state.set(id, valueAt(Number(input.value)));
      input.addEventListener('input', onInput);
      const knob = {
        id, holder, input, output, onInput, valueAt, positionOf,
        refresh() {
          const v = ctx.state.get(id), t = model.formatPhase(v);
          input.value = String(positionOf(v));
          input.setAttribute('aria-valuetext', t + ' rad');
          output.textContent = t;
        }
      };
      knobs.push(knob);
      return knob;
    }
    const sliderTip = id => { const input = ctx.controls.slider(layout.controls, param(id)); if (input && input.parentNode) input.parentNode.title = tip(param(id).meaning); return input; };
    sliderTip('pump_fraction');
    phaseKnob('pump_phase', -60, 60);
    sliderTip('detuning');
    sliderTip('escape');
    phaseKnob('homodyne_angle', 0, 60);
    const bar = make('div', layout.controls, 'presets');
    const presetButtons = (ctx.card.presets || []).map(p => {
      const b = ctx.controls.button(bar, { label: p.label, onClick: () => ctx.state.applyPreset(p.id) });
      b.title = p.shows || '';
      if (b.dataset) b.dataset.preset = p.id;
      return b;
    });
    const defaultsButton = ctx.controls.button(bar, { label: 'Defaults', onClick: () => ctx.state.reset() });
    defaultsButton.title = 'Pump fraction 0.6 on resonance, pump phase 0, ideal escape, homodyne angle 0.';

    // The plot column
    const column = make('div', layout.plots, 'lab-plot-column');
    Object.assign(column.style, { display: 'flex', flexDirection: 'column', gap: '6px', minWidth: '0' });
    function figure(id, label, legendKey) {
      const fig = make('figure', column, 'study-plot');
      Object.assign(fig.style, { margin: '6px 0', minWidth: '0', overflow: 'hidden' });
      fig.setAttribute('aria-label', label);
      fig.dataset.figure = id;
      const holder = make('div', fig, 'plot-svg');
      if (id === 'state') Object.assign(holder.style, { display: 'flex', flexWrap: 'wrap', gap: `${GAP}px`, alignItems: 'flex-start' });
      const legend = make('figcaption', fig, 'lab-plot-legend');
      Object.assign(legend.style, { display: 'flex', flexWrap: 'wrap', gap: '4px 12px', fontSize: '12px' });
      const entries = {};
      for (const [key, labelText, kind] of LEGENDS[legendKey]) {
        const entry = make('span', legend);
        entry.dataset.key = key;
        Object.assign(entry.style, { display: 'inline-flex', alignItems: 'center', gap: '4px' });
        const sw = make('span', entry);
        sw.setAttribute('aria-hidden', 'true');
        sw.innerHTML = `<svg viewBox="0 0 20 16" width="20" height="16" style="display:block;width:20px;height:16px">${swatch(key, kind)}</svg>`;
        const name = make('span', entry);
        for (const run of runs(labelText)) {
          const part = make(run.mode === 'sub' ? 'sub' : run.mode === 'sup' ? 'sup' : 'span', name);
          if (run.italic) part.style.fontStyle = 'italic';
          part.textContent = run.text;
        }
        entries[key] = entry;
      }
      return { id, fig, holder, legend, entries, shown: null };
    }
    const figs = {
      ports: figure('ports', 'The cavity and its ports', 'ports'),
      state: figure('state', 'Cavity ellipse and drift eigenvalues', 'state'),
      noise: figure('noise', 'Output noise', 'noise'),
      gain: figure('gain', 'Projected power gain', 'gain')
    };

    function measure() {
      const el = layout.plots;
      let w = 0;
      if (el && typeof el.getBoundingClientRect === 'function') {
        const cs = typeof getComputedStyle === 'function' ? getComputedStyle(el) : null;
        const pad = cs ? (parseFloat(cs.paddingLeft) || 0) + (parseFloat(cs.paddingRight) || 0) : 16;
        w = el.getBoundingClientRect().width - pad;
      }
      return Math.max(MIN_WIDTH, Math.floor(w > 0 ? w : FALLBACK_WIDTH));
    }
    const uid = String(ctx.id || 'lab').replace(/[^A-Za-z0-9-]/g, '-');
    function markups(r, W) {
      const st = stateMarkups(model, r, W, uid);
      return { ports: portsMarkup(model, r, W), state: st.panels.map(p => p.svg).join(''), noise: spectrumMarkup(model, r, 'noise', W, uid), gain: spectrumMarkup(model, r, 'gain', W, uid), S: st.S };
    }
    let destroyed = false, last = null, width = null, computes = 0, timing = { compute: 0, draw: 0 };
    function paint() {
      const t0 = typeof performance !== 'undefined' ? performance.now() : 0;
      const m = markups(last, width);
      for (const key of ['ports', 'state', 'noise', 'gain']) if (figs[key].shown !== m[key]) { figs[key].holder.innerHTML = m[key]; figs[key].shown = m[key]; }
      const ellipseZoom = Boolean(last.plots.ellipse.stationary && last.plots.ellipse.zoom), bandZoom = Boolean(last.spectra && last.spectra.zoom);
      figs.state.entries.zoom.style.display = ellipseZoom ? 'inline-flex' : 'none';
      figs.noise.entries.zoom.style.display = figs.gain.entries.zoom.style.display = bandZoom ? 'inline-flex' : 'none';
      timing.draw = (typeof performance !== 'undefined' ? performance.now() : 0) - t0;
    }
    function draw() {
      if (destroyed) return;
      const t0 = typeof performance !== 'undefined' ? performance.now() : 0;
      last = model.compute(ctx.state.all());
      computes++;
      timing.compute = (typeof performance !== 'undefined' ? performance.now() : 0) - t0;
      for (const k of knobs) k.refresh();
      width = measure();
      paint();
      ctx.readouts(layout.readouts, last.readouts.map(({ label, value }) => ({ label, value })));
      const group = layout.readouts && typeof layout.readouts.querySelector === 'function' ? layout.readouts.querySelector(':scope > .readout-items') : null;
      if (group) [...group.children].forEach((node, i) => { if (last.readouts[i]) node.dataset.readout = last.readouts[i].id; });
      ctx.warn(layout.notes, last.warning);
      ctx.notes(layout.notes, last.note || '');
    }
    const unsubscribe = ctx.state.onChange(draw);
    let observer = null;
    const host = typeof window !== 'undefined' ? window : null;
    const onResize = () => { if (destroyed || !last) return; const w = measure(); if (w !== width) { width = w; paint(); } };
    if (host && host.ResizeObserver && layout.plots) { observer = new host.ResizeObserver(onResize); observer.observe(layout.plots); }
    else if (host && host.addEventListener) host.addEventListener('resize', onResize);
    draw();
    return {
      destroy() {
        destroyed = true;
        unsubscribe();
        if (observer) observer.disconnect(); else if (host && host.removeEventListener) host.removeEventListener('resize', onResize);
        for (const k of knobs) k.input.removeEventListener('input', k.onInput);
        last = null;
      },
      // For the checks
      figs, knobs, presetButtons, defaultsButton, STYLES, LEGENDS, FONT, GAP, MIN_WIDTH, PANEL_MAX, SIDE_BY_SIDE,
      runs, plain, niceTicks, tickLabel, ellipseTicks, decadeLabel, pathData, tip, stateLayout, spectrumLayout, panelGeometry,
      markups: (r, W) => markups(r, W), resize: onResize,
      get last() { return last; }, get width() { return width; }, get computes() { return computes; }, get timing() { return timing; }
    };
  });
})();

}).call(window);
