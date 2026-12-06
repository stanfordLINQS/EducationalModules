/* filtered-noise: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['filtered-noise'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // One seeded record of noise through a boxcar average or an RC low-pass filter, in ms, mV and kHz.
  //
  // The record: N = 400,000 samples h = 0.01 ms apart (4000 ms), zero mean. Uniform numbers come from
  // mulberry32 seeded with (20261125 + 2654435761 seed) mod 2^32, computed exactly; normal numbers from
  // Box-Muller, z = sqrt(-2 ln(1 - u1)) cos(2 pi u2), with u1 the first uniform of each pair and one normal per
  // two uniforms.
  //   white noise:       x_n = sqrt(S0/h) z_n, with S0 = 1 mV^2 ms, so R_xx = S0 delta(tau)
  //   correlated noise:  x_0 = sigma z_0, x_{n+1} = a x_n + sigma sqrt(1 - a^2) z_{n+1}, a = exp(-h/tau_c),
  //                      sigma^2 = 1 mV^2, the exact update of R_xx = sigma^2 exp(-|tau|/tau_c) at the sample times
  // The record depends on the noise type, tau_c and the seed only.
  //
  // The filters:
  //   boxcar:  the mean of M = round(T_int/h) samples over each full window x_j..x_{j+M-1}, j = 0..N-M, at
  //            its center t = (j + (M-1)/2) h; nothing is padded
  //   RC:      y_n = b y_{n-1} + (1 - b) x_n for n >= 0, b = exp(-h/RC), y_{-1} = 0, the outputs n < K =
  //            round(10 RC/h) dropped: the exact update for an input held constant over each step
  // Every variance is the centered sum of squares over all retained samples divided by their number L.
  //
  // The plotted curves are the continuum results: the gains |sqrt(2 pi) w| = |sin(pi f T_int)/(pi f T_int)|
  // and |sqrt(2 pi) H| = 1/sqrt(1 + (2 pi f RC)^2), with f = omega/2 pi in kHz; the variances S0/T_int and
  // 2 sigma^2 (tau_c/T)[1 - (tau_c/T)(1 - exp(-T/tau_c))] for the boxcar, S0/2RC and sigma^2 tau_c/(RC + tau_c)
  // for the RC filter. The 3 dB point of the boxcar is the root of sin u/u = 1/sqrt 2 itself.
  //
  // The sweep of the bottom plot: T_k = 0.1 * 40^(k/24) ms, k = 0..24; the boxcar at M_k = round(T_k/h)
  // samples, drawn at its duration M_k h, and the RC filter at RC = T_k.
  //
  // Pure arithmetic: no DOM, no storage, no clock and no hidden randomness. compute(params, previous) may borrow
  // the record and the sweep of a previous result when their keys match, and gives the same result either way.

  const MINUS = '−';

  // The fixed record, in ms and mV
  const STEP_MS = 0.01;                                 // h
  const RECORD_SAMPLES = 400000;                        // N
  const RECORD_MS = 4000;                               // N h
  const S0 = 1;                                         // mV^2 ms, the level of the white noise
  const SIGMA2 = 1;                                     // mV^2, the variance of the correlated noise
  const SEED_BASE = 20261125;
  const SEED_STRIDE = 2654435761;
  const UINT32 = 4294967296;                            // 2^32
  const RC_SETTLE = 10;                                 // the RC output is kept from t = 10 RC on

  // The controls
  const NOISES = Object.freeze(['white', 'correlated']);
  const FILTERS = Object.freeze(['boxcar', 'rc']);
  const IDS = Object.freeze(['noise', 'filter', 't-avg', 'tau-c', 'seed']);
  const DEFAULTS = Object.freeze({ noise: 'white', filter: 'boxcar', 't-avg': 0.5, 'tau-c': 0.2, seed: 31 });
  const T_AVG_RANGE = Object.freeze([0.1, 4]);          // ms
  const T_AVG_STEP = 0.05;                              // ms
  const TAU_C_RANGE = Object.freeze([0.05, 2]);         // ms
  const TAU_C_STEP = 0.05;                              // ms
  const SEED_RANGE = Object.freeze([1, 999]);
  const SEED_STEP = 1;
  const GRID_TOL = 1e-9;                                // ms: an averaging time this close to its grid is on it

  // Fixed frames: nothing rescales while a control moves
  const TRACE_WINDOW_MS = Object.freeze([40, 60]);
  const TRACE_FRAME_WHITE = Object.freeze([-40, 40]);   // mV
  const TRACE_FRAME_CORRELATED = Object.freeze([-4, 4]); // mV
  const GAIN_MAX_KHZ = 10;
  const GAIN_FLOOR = 1e-3;
  const GAIN_FRAME = Object.freeze([1e-3, 1]);
  const VARIANCE_T_FRAME = Object.freeze([0.1, 4]);     // ms
  const VARIANCE_FRAME = Object.freeze([1e-3, 1e2]);    // mV^2
  const FRAME_TOL = 1e-12;                              // relative: a point this close to an edge lies on it

  // The sweep and the drawn curves
  const SWEEP_POINTS = 25;
  const SWEEP_RATIO = 40;
  const SWEEP_START_MS = 0.1;
  const THEORY_POINTS = 241;                            // the theory curve, log-spaced over the frame
  const GAIN_SAMPLES_MIN = 400;                         // at least this many intervals on [0, 10] kHz
  const GAIN_LOBE_MIN = 16;                             // and at least this many in each lobe of the boxcar
  const RC_GAIN_INTERVALS = 400;

  const SIG_DIGITS = 4;

  // The 3 dB root of sin u/u = 1/sqrt 2 on [1, 2], by bisection to the last representable bracket
  function bisect(g, lo, hi) {
    let glo = g(lo);
    for (let k = 0; k < 2000; k++) {
      const mid = lo + (hi - lo) / 2;
      if (mid <= lo || mid >= hi) break;
      const gm = g(mid);
      if (gm === 0) return mid;
      if ((gm > 0) === (glo > 0)) { lo = mid; glo = gm; } else hi = mid;
    }
    return Math.abs(g(lo)) <= Math.abs(g(hi)) ? lo : hi;
  }
  const U_3DB = bisect(u => Math.sin(u) / u - Math.SQRT1_2, 1, 2);
  const F3DB_T = U_3DB / Math.PI;                       // f_3dB T_int = 2 u/(2 pi)

  const READOUTS = Object.freeze([
    Object.freeze({ id: 'var-filtered', label: 'Filtered variance', units_tex: '\\mathrm{mV}^2' }),
    Object.freeze({ id: 'var-theory', label: 'Variance from theory', units_tex: '\\mathrm{mV}^2' }),
    Object.freeze({ id: 'var-ratio', label: 'Filtered over theory' }),
    Object.freeze({ id: 'f-3db', label: '3 dB frequency', units: 'kHz' }),
    Object.freeze({ id: 'time-average', label: 'Time average of the record', units: 'mV' })
  ]);
  const READOUT_IDS = Object.freeze(READOUTS.map(r => r.id));

  // ---------------------------------------------------------------------------
  // The generator
  // ---------------------------------------------------------------------------

  // The 32-bit state of a seed, (20261125 + 2654435761 seed) mod 2^32: the product stays below 2^53, so it is exact
  function seedState(seed) {
    checkSeed(seed);
    return (SEED_BASE + SEED_STRIDE * seed) % UINT32;
  }
  // mulberry32 from a 32-bit state: uniform numbers k/2^32 in [0, 1)
  function mulberry32(state) {
    let a = state >>> 0;
    return function next() {
      a = (a + 0x6D2B79F5) >>> 0;
      let t = a;
      t = Math.imul(t ^ (t >>> 15), t | 1);
      t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
      return ((t ^ (t >>> 14)) >>> 0) / UINT32;
    };
  }
  // The first n standard normal numbers of a seed, one per two uniforms, the cosine of each pair only
  function normals(seed, n, out) {
    const z = out || new Float64Array(n), next = mulberry32(seedState(seed)), TWO_PI = 2 * Math.PI;
    for (let k = 0; k < n; k++) {
      const u1 = next(), u2 = next();
      z[k] = Math.sqrt(-2 * Math.log(1 - u1)) * Math.cos(TWO_PI * u2);
    }
    return z;
  }

  // ---------------------------------------------------------------------------
  // Parameters
  // ---------------------------------------------------------------------------

  function checkChoice(value, list, name) {
    if (typeof value !== 'string') throw new TypeError(`${name} must be a string`);
    if (!list.includes(value)) throw new RangeError(`${name} must be one of ${list.join(', ')}, not ${value}`);
  }
  function checkNumber(value, name) {
    if (typeof value !== 'number' || !Number.isFinite(value)) throw new TypeError(`${name} must be a finite number`);
  }
  function checkSeed(seed) {
    checkNumber(seed, 'seed');
    if (!Number.isInteger(seed) || seed < SEED_RANGE[0] || seed > SEED_RANGE[1]) throw new RangeError(`seed must be an integer from 1 to 999, not ${seed}`);
  }
  function checkTauC(tauC) {
    checkNumber(tauC, 'tau-c');
    if (tauC < TAU_C_RANGE[0] - GRID_TOL || tauC > TAU_C_RANGE[1] + GRID_TOL) throw new RangeError(`tau-c must lie from 0.05 to 2 ms, not ${tauC}`);
  }
  // The averaging time on its grid: k/20 ms with k = round(20 T), k = 2..80, within 1e-9 ms of the grid
  function averagingTime(t) {
    checkNumber(t, 't-avg');
    const k = Math.round(t / T_AVG_STEP);
    if (Math.abs(t - k * T_AVG_STEP) > GRID_TOL) throw new RangeError(`t-avg must lie on its 0.05 ms grid, not ${t}`);
    if (k < Math.round(T_AVG_RANGE[0] / T_AVG_STEP) || k > Math.round(T_AVG_RANGE[1] / T_AVG_STEP)) throw new RangeError(`t-avg must lie from 0.1 to 4 ms, not ${t}`);
    return { k, T: k / Math.round(1 / T_AVG_STEP) };
  }
  // Card values, checked; the averaging time is taken on its grid
  function parameters(params) {
    if (params === null || typeof params !== 'object') throw new TypeError('parameters must be an object');
    for (const key of Object.keys(params)) if (!Object.hasOwn(DEFAULTS, key)) throw new RangeError(`Unknown parameter ${key}`);
    const p = { ...DEFAULTS, ...params };
    checkChoice(p.noise, NOISES, 'noise');
    checkChoice(p.filter, FILTERS, 'filter');
    const avg = averagingTime(p['t-avg']);
    checkTauC(p['tau-c']);
    checkSeed(p.seed);
    return { noise: p.noise, filter: p.filter, T: avg.T, tAvgSteps: avg.k, tauC: p['tau-c'], seed: p.seed };
  }
  const recordKey = (noise, tauC, seed) => `${noise}|${tauC}|${seed}`;
  const sweepKey = (noise, tauC, seed, filter) => `${recordKey(noise, tauC, seed)}|${filter}`;

  // ---------------------------------------------------------------------------
  // The record
  // ---------------------------------------------------------------------------

  // The record of a noise type, correlation time and seed, with its mean (the time average over the whole record)
  function record(noise, tauC, seed) {
    checkChoice(noise, NOISES, 'noise'); checkTauC(tauC); checkSeed(seed);
    const N = RECORD_SAMPLES, x = normals(seed, N);
    if (noise === 'white') {
      const s = Math.sqrt(S0 / STEP_MS);
      for (let n = 0; n < N; n++) x[n] = s * x[n];
    } else {
      const sigma = Math.sqrt(SIGMA2), a = Math.exp(-STEP_MS / tauC), c = sigma * Math.sqrt(1 - a * a);
      x[0] = sigma * x[0];
      for (let n = 1; n < N; n++) x[n] = a * x[n - 1] + c * x[n];
    }
    let sum = 0;
    for (let n = 0; n < N; n++) sum += x[n];
    return { key: recordKey(noise, tauC, seed), noise, tauC, seed, x, mean: sum / N };
  }

  // ---------------------------------------------------------------------------
  // The filters and their statistics
  // ---------------------------------------------------------------------------

  // The boxcar length M = round(T/h) and the RC start K = round(10 RC/h), in samples
  const boxcarLength = T => Math.round(T / STEP_MS);
  const rcStart = RC => Math.round(RC_SETTLE * RC / STEP_MS);

  // The mean and the variance (divisor L) of the boxcar's outputs over the N - M + 1 full windows. The sums run on
  // the outputs less the record's mean, which leaves the centered sum of squares unchanged and keeps it accurate.
  function boxcarStats(rec, M) {
    const x = rec.x, N = x.length, c = rec.mean;
    if (!Number.isInteger(M) || M < 1 || M > N) throw new RangeError('the window must hold 1 to N samples');
    let s = 0;
    for (let n = 0; n < M; n++) s += x[n];
    let d = s / M - c, acc = d, acc2 = d * d;
    for (let n = M; n < N; n++) {
      s += x[n] - x[n - M];
      d = s / M - c; acc += d; acc2 += d * d;
    }
    const L = N - M + 1;
    return { L, mean: c + acc / L, variance: (acc2 - acc * acc / L) / L };
  }
  // The same for the RC filter: y_{-1} = 0, the outputs n < K dropped
  function rcStats(rec, RC) {
    const x = rec.x, N = x.length, c = rec.mean;
    const b = Math.exp(-STEP_MS / RC), g = 1 - b, K = rcStart(RC);
    if (!(K >= 0 && K < N)) throw new RangeError('the RC start must lie inside the record');
    let y = 0;
    for (let n = 0; n < K; n++) y = b * y + g * x[n];
    let acc = 0, acc2 = 0;
    for (let n = K; n < N; n++) {
      y = b * y + g * x[n];
      const d = y - c; acc += d; acc2 += d * d;
    }
    const L = N - K;
    return { L, K, b, mean: c + acc / L, variance: (acc2 - acc * acc / L) / L };
  }
  // The first outputs y_0 .. y_{count-1} of the RC filter, from y_{-1} = 0, dropped samples included
  function rcOutputs(rec, RC, count) {
    const x = rec.x, b = Math.exp(-STEP_MS / RC), g = 1 - b, out = new Float64Array(count);
    let y = 0;
    for (let n = 0; n < count; n++) { y = b * y + g * x[n]; out[n] = y; }
    return out;
  }
  function filterStats(rec, filter, T) {
    checkChoice(filter, FILTERS, 'filter');
    return filter === 'boxcar' ? { ...boxcarStats(rec, boxcarLength(T)), M: boxcarLength(T) } : rcStats(rec, T);
  }

  // ---------------------------------------------------------------------------
  // The continuum theory
  // ---------------------------------------------------------------------------

  // The variance of the filtered noise: the averaging panel's two results for the boxcar, the RC panel's two for
  // the RC filter
  function theoryVariance(noise, filter, T, tauC) {
    checkChoice(noise, NOISES, 'noise'); checkChoice(filter, FILTERS, 'filter');
    if (filter === 'boxcar') {
      if (noise === 'white') return S0 / T;
      const r = tauC / T;
      return 2 * SIGMA2 * r * (1 - r * (1 - Math.exp(-T / tauC)));
    }
    if (noise === 'white') return S0 / (2 * T);
    return SIGMA2 * tauC / (T + tauC);
  }
  // The gains against f in kHz, T in ms
  function boxcarGain(f, T) {
    const u = Math.PI * f * T;
    return u === 0 ? 1 : Math.abs(Math.sin(u) / u);
  }
  const rcGain = (f, RC) => 1 / Math.sqrt(1 + (2 * Math.PI * f * RC) ** 2);
  // The 3 dB frequency in kHz: the root itself for the boxcar, 1/(2 pi RC) for the RC filter
  const f3db = (filter, T) => (checkChoice(filter, FILTERS, 'filter'), filter === 'boxcar' ? F3DB_T / T : 1 / (2 * Math.PI * T));

  // ---------------------------------------------------------------------------
  // Clipping: pure functions of the plotted values and the frame
  // ---------------------------------------------------------------------------

  // True when a value lies outside [lo, hi]
  const outside = (v, [lo, hi]) => v < lo || v > hi;
  // The traces: true when some sample lies outside the vertical frame
  const tracesClipped = (values, frame) => values.some(v => outside(v, frame));
  // The gain: true when some value lies below the floor
  const gainClipped = values => values.some(v => v < GAIN_FLOOR);
  // The variance plot: true when some point lies outside the frame, beyond the relative tolerance FRAME_TOL
  const onLogFrame = (v, [lo, hi]) => v >= lo * (1 - FRAME_TOL) && v <= hi * (1 + FRAME_TOL);
  const varianceClipped = points => points.some(([x, y]) => !onLogFrame(x, VARIANCE_T_FRAME) || !onLogFrame(y, VARIANCE_FRAME));
  const clampTo = (v, [lo, hi]) => Math.min(hi, Math.max(lo, v));

  // ---------------------------------------------------------------------------
  // The three plots
  // ---------------------------------------------------------------------------

  const traceFrame = noise => (noise === 'white' ? TRACE_FRAME_WHITE : TRACE_FRAME_CORRELATED);

  // The stretch from 40 to 60 ms: the record at t_n = n h, and the filtered record at its own times, the boxcar at
  // the centers of its full windows and the RC filter at the retained samples
  function traces(rec, filter, T) {
    const x = rec.x, frame = traceFrame(rec.noise);
    const n0 = Math.round(TRACE_WINDOW_MS[0] / STEP_MS), n1 = Math.round(TRACE_WINDOW_MS[1] / STEP_MS);
    const raw = [], filtered = [];
    for (let n = n0; n <= n1; n++) raw.push([n * STEP_MS, x[n]]);
    if (filter === 'boxcar') {
      const M = boxcarLength(T);
      // centers (j + (M - 1)/2) h inside [40, 60] ms: 2j + M - 1 from 2 n0 to 2 n1
      const j0 = Math.ceil((2 * n0 - M + 1) / 2), j1 = Math.floor((2 * n1 - M + 1) / 2);
      let s = 0;
      for (let n = j0; n < j0 + M; n++) s += x[n];
      for (let j = j0; j <= j1; j++) {
        if (j > j0) s += x[j + M - 1] - x[j - 1];
        filtered.push([(2 * j + M - 1) * STEP_MS / 2, s / M]);
      }
    } else {
      const y = rcOutputs(rec, T, n1 + 1), K = rcStart(T);
      for (let n = Math.max(n0, K); n <= n1; n++) filtered.push([n * STEP_MS, y[n]]);
    }
    const values = raw.map(p => p[1]).concat(filtered.map(p => p[1]));
    const clipped = tracesClipped(values, frame);
    const draw = list => list.map(([t, v]) => [t, clampTo(v, frame)]);
    return { frame: frame.slice(), window: TRACE_WINDOW_MS.slice(), record: draw(raw), filtered: draw(filtered), rawRecord: raw, rawFiltered: filtered, clipped };
  }

  // The gain on a uniform grid of [0, 10] kHz: for the boxcar every zero k/T in (0, 10] kHz is a grid point, P
  // points to a lobe, with P even so that 10 kHz is one too; values below the floor are drawn at the floor
  function gainGrid(filter, T) {
    if (filter === 'rc') return Array.from({ length: RC_GAIN_INTERVALS + 1 }, (_, i) => i * GAIN_MAX_KHZ / RC_GAIN_INTERVALS);
    const lobes = GAIN_MAX_KHZ * T;                     // zeros up to 10 kHz
    const P = 2 * Math.ceil(Math.max(GAIN_LOBE_MIN, GAIN_SAMPLES_MIN / lobes) / 2);
    const count = Math.round(lobes * P);
    return Array.from({ length: count + 1 }, (_, i) => i / (P * T));
  }
  function gain(filter, T) {
    const f = gainGrid(filter, T), g = f.map(v => (filter === 'boxcar' ? boxcarGain(v, T) : rcGain(v, T)));
    const clipped = gainClipped(g);
    return { frame: GAIN_FRAME.slice(), fMax: GAIN_MAX_KHZ, curve: f.map((v, i) => [v, Math.max(GAIN_FLOOR, g[i])]), raw: f.map((v, i) => [v, g[i]]), line3db: Math.SQRT1_2, clipped };
  }

  // The sweep: T_k = 0.1 * 40^(k/24) ms
  function sweepTimes() {
    return Array.from({ length: SWEEP_POINTS }, (_, k) => SWEEP_START_MS * SWEEP_RATIO ** (k / (SWEEP_POINTS - 1)));
  }
  // The sample variance at each sweep point: the boxcar at M_k samples, drawn at M_k h, the RC filter at RC = T_k
  function sweep(rec, filter) {
    checkChoice(filter, FILTERS, 'filter');
    const points = sweepTimes().map((Tk, k) => {
      if (filter === 'boxcar') {
        const M = boxcarLength(Tk), at = M * STEP_MS;
        return { k, T: Tk, M, at, variance: boxcarStats(rec, M).variance, theory: theoryVariance(rec.noise, filter, at, rec.tauC) };
      }
      return { k, T: Tk, at: Tk, variance: rcStats(rec, Tk).variance, theory: theoryVariance(rec.noise, filter, Tk, rec.tauC) };
    });
    return { key: sweepKey(rec.noise, rec.tauC, rec.seed, filter), filter, points };
  }
  // The theory curve on THEORY_POINTS log-spaced times over the frame, and the points drawn at the frame's edge
  function variancePlot(rec, filter, T, sw) {
    const [t0, t1] = VARIANCE_T_FRAME, n = THEORY_POINTS - 1;
    const theory = Array.from({ length: THEORY_POINTS }, (_, i) => {
      const t = i === n ? t1 : t0 * (t1 / t0) ** (i / n);
      return [t, theoryVariance(rec.noise, filter, t, rec.tauC)];
    });
    const raw = sw.points.map(p => [p.at, p.variance]);
    const points = raw.map(([x, y]) => {
      const inside = onLogFrame(x, VARIANCE_T_FRAME) && onLogFrame(y, VARIANCE_FRAME);
      return { x: clampTo(x, VARIANCE_T_FRAME), y: clampTo(y, VARIANCE_FRAME), inside, up: y > VARIANCE_FRAME[1] };
    });
    return { xFrame: VARIANCE_T_FRAME.slice(), frame: VARIANCE_FRAME.slice(), theory, points, raw, current: T, clipped: varianceClipped(raw) };
  }

  // ---------------------------------------------------------------------------
  // Formats: U+2212 for negatives, never a negative zero; a value of exactly one prints "1" in scientific form
  // ---------------------------------------------------------------------------

  // Scientific in TeX, digits significant: 2.42\times10^{-10} with U+2212 for the signs; 0 prints "0". A value
  // whose decimal exponent is zero prints without the factor 10^0, as its digits (-2.51), and a value of exactly one
  // prints "1" (with its sign)
  function formatScientific(value, digits = 3) {
    if (!Number.isFinite(value)) throw new RangeError('formatScientific needs a finite value');
    if (value === 0) return '0';
    if (Math.abs(value) === 1) return value < 0 ? MINUS + '1' : '1';
    const [mantissa, exponent] = Math.abs(value).toExponential(digits - 1).split('e'), p = Number(exponent);
    if (p === 0) return (value < 0 ? MINUS : '') + mantissa;
    return `$${value < 0 ? MINUS : ''}${mantissa}\\times10^{${p < 0 ? MINUS : ''}${Math.abs(p)}}$`;
  }
  // digits significant, trailing zeros kept; scientific where toPrecision switches to it: below 1e-6, and from
  // 10^digits up
  function formatSignificant(value, digits = 4) {
    if (!Number.isFinite(value)) throw new RangeError('formatSignificant needs a finite value');
    const s = Math.abs(value).toPrecision(digits);
    if (/e/.test(s)) return formatScientific(value, digits);
    if (Number(s) === 0) return s;
    return value < 0 ? MINUS + s : s;
  }
  // digits decimals; a value that rounds to zero prints without a sign
  function formatDecimals(value, digits = 4) {
    if (!Number.isFinite(value)) throw new RangeError('formatDecimals needs a finite value');
    const s = Math.abs(value).toFixed(digits);
    return Number(s) === 0 || value >= 0 ? s : MINUS + s;
  }
  // A change: three significant figures, scientific below 1e-3 so that no change rounds to zero; a change below
  // 1e-12 is not resolved and prints as that bound
  const CHANGE_FLOOR = 1e-12;
  function formatChange(value) {
    if (!Number.isFinite(value) || value < 0) throw new RangeError('formatChange needs a finite nonnegative value');
    if (value < CHANGE_FLOOR) return `$<10^{${MINUS}12}$`;
    return value < 1e-3 ? formatScientific(value, 3) : formatSignificant(value, 3);
  }

  function readouts(values) {
    const text = {
      'var-filtered': formatSignificant(values.varFiltered, SIG_DIGITS),
      'var-theory': formatSignificant(values.varTheory, SIG_DIGITS),
      'var-ratio': formatSignificant(values.varRatio, SIG_DIGITS),
      'f-3db': formatSignificant(values.f3db, SIG_DIGITS),
      'time-average': formatSignificant(values.timeAverage, SIG_DIGITS)
    };
    return READOUTS.map(r => ({ ...r, value: text[r.id] }));
  }

  // ---------------------------------------------------------------------------
  // One update
  // ---------------------------------------------------------------------------

  // The update at the controls. `previous` is an earlier result: its record is borrowed when the noise type,
  // tau_c and the seed agree, and its sweep when the filter agrees as well
  function compute(params = {}, previous) {
    const s = parameters(params);
    const rk = recordKey(s.noise, s.tauC, s.seed), sk = sweepKey(s.noise, s.tauC, s.seed, s.filter);
    const reuseRecord = Boolean(previous && previous.record && previous.record.key === rk);
    const rec = reuseRecord ? previous.record : record(s.noise, s.tauC, s.seed);
    const reuseSweep = Boolean(reuseRecord && previous.sweep && previous.sweep.key === sk);
    const sw = reuseSweep ? previous.sweep : sweep(rec, s.filter);
    const stats = filterStats(rec, s.filter, s.T);
    const varTheory = theoryVariance(s.noise, s.filter, s.T, s.tauC);
    const values = {
      varFiltered: stats.variance, varTheory, varRatio: stats.variance / varTheory,
      f3db: f3db(s.filter, s.T), timeAverage: rec.mean, retained: stats.L
    };
    return {
      params: { noise: s.noise, filter: s.filter, 't-avg': s.T, 'tau-c': s.tauC, seed: s.seed }, settings: s,
      record: rec, sweep: sw, stats, values, readouts: readouts(values),
      cache: { record: reuseRecord, sweep: reuseSweep },
      plots: { traces: traces(rec, s.filter, s.T), gain: gain(s.filter, s.T), variance: variancePlot(rec, s.filter, s.T, sw) }
    };
  }

  return {
    MINUS, STEP_MS, RECORD_SAMPLES, RECORD_MS, S0, SIGMA2, SEED_BASE, SEED_STRIDE, UINT32, RC_SETTLE,
    NOISES, FILTERS, IDS, DEFAULTS, T_AVG_RANGE, T_AVG_STEP, TAU_C_RANGE, TAU_C_STEP, SEED_RANGE, SEED_STEP, GRID_TOL,
    TRACE_WINDOW_MS, TRACE_FRAME_WHITE, TRACE_FRAME_CORRELATED, GAIN_MAX_KHZ, GAIN_FLOOR, GAIN_FRAME,
    VARIANCE_T_FRAME, VARIANCE_FRAME, FRAME_TOL, SWEEP_POINTS, SWEEP_RATIO, SWEEP_START_MS, THEORY_POINTS,
    GAIN_SAMPLES_MIN, GAIN_LOBE_MIN, RC_GAIN_INTERVALS, SIG_DIGITS, U_3DB, F3DB_T, READOUTS, READOUT_IDS, CHANGE_FLOOR,
    bisect, seedState, mulberry32, normals, parameters, averagingTime, recordKey, sweepKey, record,
    boxcarLength, rcStart, boxcarStats, rcStats, rcOutputs, filterStats, theoryVariance, boxcarGain, rcGain, f3db,
    outside, tracesClipped, gainClipped, varianceClipped, onLogFrame, clampTo, traceFrame, traces, gainGrid, gain,
    sweepTimes, sweep, variancePlot, formatScientific, formatSignificant, formatDecimals, formatChange, readouts, compute
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // Roles and line styles. The traces: the record plot-input solid 1 px and the filtered record plot-primary solid
  // 2 px, told apart by width, the filtered record drawn over a band of the panel color HALO px wider than it, so
  // that it stays visible over a dense record in every theme and in print. The gain: the gain plot-primary solid
  // 2 px and the 3 dB line plot-reference in round dots (0 4, 2 px), unlike the dashes of the grid. The variance:
  // the sample variances open circles of radius 4 in plot-secondary, 1.5 px, the theory plot-primary solid 2 px,
  // and the current setting a plot-accent dash-dot vertical (8 3 2 3, 1.5 px) with an open caret above the frame,
  // which stays visible where the line lies on a frame edge; a point beyond the frame is an open triangle at the
  // edge, pointing past it. Each series is named, with a sample of its line or marker, in a legend that wraps under
  // its plot, so that color alone never tells two things apart.
  //
  // Each plot is its own SVG, one SVG unit per CSS pixel, drawn at the width of its cell: at most PLOT_MAX px, so
  // that at a container width of 360 px the three stand in one column; two share a row when each can keep
  // TWO_UP_MIN px, three when each can. A 60 px left, 14 px right, 12 px top and 44 px bottom margin around the
  // frame; the frame height 0.62 of its width within 150 to 220 px; every text at 12 px. Fixed frames: the traces
  // from 40 to 60 ms and from -40 to 40 mV for white noise or -4 to 4 mV for correlated noise, the gain from 0 to
  // 10 kHz and from 0.001 to 1 on a logarithmic axis, the variance from 0.1 to 4 ms and from 0.001 to 100 mV^2 on
  // logarithmic axes, with a grid line and a label at every decade. The title of each plot stands on its own line
  // above its frame, the axis titles outside the frame, and a note under the legend says when a value is drawn at
  // an edge.

  const FONT = 12;                                     // px, every text of the plots, legends and clipping notes
  const MARGIN = Object.freeze({ left: 60, right: 14, top: 12, bottom: 44 });
  const FRAME_RATIO = 0.62, FRAME_MIN = 150, FRAME_MAX = 220;
  const PLOT_MAX = 335;                                // px: no plot is drawn wider
  const TWO_UP_MIN = 300;                              // px: plots share a row only when each keeps this width
  const MIN_WIDTH = 240;                               // px: an SVG is never drawn narrower; its figure scrolls
  const GAP = 16;                                      // px between the cells of a row
  const MAX_COLUMNS = 3;
  const SVG_NS = 'http://www.w3.org/2000/svg';
  const MINUS = '−';
  const CIRCLE_R = 4, TRI = 5;                         // px: the circle's radius and the triangle's half-width
  const CARET = 3.5;                                   // px: the half-width of the caret over the current setting
  const HALO = 4;                                      // px the panel-colored band under the filtered record is wider than it

  const STYLES = Object.freeze({
    record: Object.freeze({ role: 'input', dash: null, width: 1, legend: 'record', mark: 'line' }),
    filtered: Object.freeze({ role: 'primary', dash: null, width: 2, legend: 'filtered', mark: 'line' }),
    gain: Object.freeze({ role: 'primary', dash: null, width: 2, legend: 'gain', mark: 'line' }),
    line3db: Object.freeze({ role: 'reference', dash: '0 4', width: 2, cap: 'round', legend: '3 dB', mark: 'line' }),
    samples: Object.freeze({ role: 'secondary', dash: null, width: 1.5, legend: 'sample variance', mark: 'circle' }),
    theory: Object.freeze({ role: 'primary', dash: null, width: 2, legend: 'theory', mark: 'line' }),
    current: Object.freeze({ role: 'accent', dash: '8 3 2 3', width: 1.5, legend: 'current setting', mark: 'line' })
  });
  const NOTES = Object.freeze({
    traces: 'some samples lie outside the frame',
    gain: 'gain below 0.001 drawn at the floor',
    variance: 'points outside the frame drawn at its edge'
  });
  const PLOTS = Object.freeze([
    Object.freeze({ id: 'traces', title: 'A stretch of the record', xTitle: 'time (ms)', yTitle: 'signal (mV)', series: ['record', 'filtered'], xLog: false, yLog: false }),
    Object.freeze({ id: 'gain', title: 'Gain of the filter', xTitle: 'frequency (kHz)', yTitle: 'gain', series: ['gain', 'line3db'], xLog: false, yLog: true }),
    Object.freeze({ id: 'variance', title: 'Variance against averaging time', xTitle: 'averaging time (ms)', yTitle: 'variance (mV²)', series: ['samples', 'theory', 'current'], xLog: true, yLog: true })
  ]);
  // The Defaults button's tooltip: the default setting described, as a preset's shows is
  const DEFAULT_SHOWS = 'White noise through a boxcar of 0.5 ms, seed 31.';

  const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
  const r2 = v => String(Math.round(v * 100) / 100 + 0);

  // The advance of a text at FONT px, an estimate from the widths of a sans-serif face with a 10 percent margin,
  // and its box: ascent 0.8 and descent 0.25 of the size
  const ADVANCE = { ' ': 0.28, '.': 0.28, ',': 0.28, '(': 0.34, ')': 0.34, '−': 0.59, '-': 0.34, '/': 0.28,
    i: 0.23, l: 0.23, f: 0.29, t: 0.29, r: 0.34, j: 0.23, m: 0.84, w: 0.73, I: 0.28, M: 0.84, W: 0.95, '²': 0.37 };
  const advance = c => (Object.hasOwn(ADVANCE, c) ? ADVANCE[c] : /[0-9]/.test(c) ? 0.56 : /[A-Z]/.test(c) ? 0.73 : 0.56);
  function textWidth(s) {
    let w = 0;
    for (const c of String(s)) w += advance(c);
    return w * FONT * 1.1;
  }
  function textBox(s, x, y, anchor, kind) {
    const w = textWidth(s), x0 = anchor === 'end' ? x - w : anchor === 'middle' ? x - w / 2 : x;
    return { kind, text: s, x0, x1: x0 + w, y0: y - 0.8 * FONT, y1: y + 0.25 * FONT };
  }

  // Tick numerals: "0" for zero, U+2212 for negatives, the shortest decimal otherwise (0.001, 0.5, 100)
  function tickText(v) {
    if (v === 0) return '0';
    const s = String(Number(Math.abs(v).toPrecision(12)));
    return v < 0 ? MINUS + s : s;
  }
  const decades = ([lo, hi]) => { const out = []; for (let p = Math.round(Math.log10(lo)); p <= Math.round(Math.log10(hi)); p++) out.push(Number((10 ** p).toPrecision(12))); return out; };

  // The axes of a plot for a result: the domains, the ticks with their labels, and the grid
  function axesSpec(id, r) {
    const ticks = list => list.map(v => [v, tickText(v)]);
    if (id === 'traces') {
      const t = r.plots.traces, [y0, y1] = t.frame;
      return { x: t.window.slice(), y: t.frame.slice(), xTicks: ticks([40, 45, 50, 55, 60]), yTicks: ticks([y0, y0 / 2, 0, y1 / 2, y1]) };
    }
    if (id === 'gain') {
      const g = r.plots.gain;
      return { x: [0, g.fMax], y: g.frame.slice(), xTicks: ticks([0, 2, 4, 6, 8, 10]), yTicks: ticks(decades(g.frame)) };
    }
    const v = r.plots.variance;
    return { x: v.xFrame.slice(), y: v.frame.slice(), xTicks: ticks([0.1, 0.2, 0.5, 1, 2, 4]), yTicks: ticks(decades(v.frame)) };
  }

  // The frame of a plot at the width w, with its data transforms (logarithmic where the plot says so)
  function frameAt(spec, axes, width) {
    const w = Math.max(MIN_WIDTH, Math.floor(width + 1e-6));
    const fw = w - MARGIN.left - MARGIN.right;
    const fh = Math.round(Math.min(FRAME_MAX, Math.max(FRAME_MIN, fw * FRAME_RATIO)));
    const left = MARGIN.left, top = MARGIN.top, right = left + fw, bottom = top + fh;
    const map = (log, [a, b], v) => (log ? (Math.log10(v) - Math.log10(a)) / (Math.log10(b) - Math.log10(a)) : (v - a) / (b - a));
    return { width: w, height: bottom + MARGIN.bottom, left, top, right, bottom, fw, fh,
      X: v => left + fw * map(spec.xLog, axes.x, v), Y: v => bottom - fh * map(spec.yLog, axes.y, v) };
  }

  function pathData(points, f) {
    let d = '';
    points.forEach(([x, y], i) => { d += `${i ? 'L' : 'M'}${r2(f.X(x))} ${r2(f.Y(y))}`; });
    return d;
  }
  function seriesOpen(id, style, fill = 'none') {
    const dash = style.dash ? ` stroke-dasharray="${style.dash}"` : '', cap = style.cap ? ` stroke-linecap="${style.cap}"` : '';
    return `<g class="plot-series" data-series="${id}" data-role="${style.role}" stroke="var(--plot-${style.role})" stroke-width="${style.width}" fill="${fill}"${dash}${cap}>`;
  }
  const seriesPath = (id, d) => `${seriesOpen(id, STYLES[id])}<path d="${d}"/></g>`;

  // The axes, ticks, grid and titles of a frame, with the box of every text
  function axesMarkup(spec, axes, f) {
    const boxes = [];
    let s = '<g class="plot-axis">';
    for (const [v, text] of axes.xTicks) {
      const x = f.X(v), y = f.bottom + 19;
      s += `<path d="M${r2(x)} ${f.top}V${f.bottom}" class="plot-grid" fill="none"/>`;
      s += `<text x="${r2(x)}" y="${y}" text-anchor="middle" font-size="${FONT}" data-tick="x">${esc(text)}</text>`;
      boxes.push(textBox(text, x, y, 'middle', 'tick'));
    }
    for (const [v, text] of axes.yTicks) {
      const y = f.Y(v);
      s += `<path d="M${f.left} ${r2(y)}H${f.right}" class="plot-grid" fill="none"/>`;
      s += `<text x="${f.left - 6}" y="${r2(y + 4.5)}" text-anchor="end" font-size="${FONT}" data-tick="y">${esc(text)}</text>`;
      boxes.push(textBox(text, f.left - 6, y + 4.5, 'end', 'tick'));
    }
    s += `<path d="M${f.left} ${f.top}V${f.bottom}H${f.right}V${f.top}H${f.left}" fill="none"/>`;
    const xt = f.bottom + 36, mid = (f.top + f.bottom) / 2, yx = 13;
    s += `<text x="${r2(f.left + f.fw / 2)}" y="${xt}" text-anchor="middle" font-size="${FONT}" data-axis="x">${esc(spec.xTitle)}</text>`;
    boxes.push(textBox(spec.xTitle, f.left + f.fw / 2, xt, 'middle', 'axis'));
    s += `<text x="0" y="0" text-anchor="middle" font-size="${FONT}" data-axis="y" transform="translate(${yx} ${r2(mid)}) rotate(-90)">${esc(spec.yTitle)}</text>`;
    // rotated by -90 degrees: the text runs upward, its ascent to the left of x = 13 and its descent to the right
    const w = textWidth(spec.yTitle);
    boxes.push({ kind: 'axis', text: spec.yTitle, x0: yx - 0.8 * FONT, x1: yx + 0.25 * FONT, y0: mid - w / 2, y1: mid + w / 2 });
    return { markup: s + '</g>', boxes };
  }

  // An open triangle at (x, y) pointing in the direction dir ('up', 'down', 'left', 'right')
  function triangle(x, y, dir) {
    const h = TRI, pts = dir === 'up' ? [[x, y - h], [x - h, y + h * 0.7], [x + h, y + h * 0.7]]
      : dir === 'down' ? [[x, y + h], [x - h, y - h * 0.7], [x + h, y - h * 0.7]]
      : dir === 'left' ? [[x - h, y], [x + h * 0.7, y - h], [x + h * 0.7, y + h]]
      : [[x + h, y], [x - h * 0.7, y - h], [x - h * 0.7, y + h]];
    return `<path d="M${pts.map(p => `${r2(p[0])} ${r2(p[1])}`).join('L')}Z"/>`;
  }

  // The full SVG of one plot at the width w
  function plotMarkup(spec, width, r) {
    const axes = axesSpec(spec.id, r), f = frameAt(spec, axes, width), ax = axesMarkup(spec, axes, f);
    let body = '';
    if (spec.id === 'traces') {
      const t = r.plots.traces;
      // the filtered record over a band of the panel color, HALO px wider, so that it is not lost in the record
      const d = pathData(t.filtered, f);
      body += seriesPath('record', pathData(t.record, f)) +
        `<g class="plot-halo" stroke="var(--panel)" stroke-width="${STYLES.filtered.width + HALO}" stroke-linejoin="round" stroke-linecap="round" fill="none"><path d="${d}"/></g>` +
        seriesPath('filtered', d);
    } else if (spec.id === 'gain') {
      const g = r.plots.gain;
      body += seriesPath('gain', pathData(g.curve, f));
      body += seriesPath('line3db', `M${f.left} ${r2(f.Y(g.line3db))}H${f.right}`);
    } else {
      const v = r.plots.variance;
      body += seriesPath('theory', pathData(v.theory, f));
      const xc = f.X(v.current);
      // the line, and an open caret above the frame, which stays visible where the line lies on a frame edge
      body += `${seriesOpen('current', STYLES.current)}<path d="M${r2(xc)} ${f.top}V${f.bottom}"/><path d="M${r2(xc - CARET)} ${f.top - 9}H${r2(xc + CARET)}L${r2(xc)} ${f.top - 2}Z" stroke-dasharray="none"/></g>`;
      let marks = '';
      v.points.forEach((p, i) => {
        const x = f.X(p.x), y = f.Y(p.y);
        if (p.inside) marks += `<circle cx="${r2(x)}" cy="${r2(y)}" r="${CIRCLE_R}"/>`;
        else {
          const raw = v.raw[i];
          const dir = raw[1] > v.frame[1] ? 'up' : raw[1] < v.frame[0] ? 'down' : raw[0] < v.xFrame[0] ? 'left' : 'right';
          marks += triangle(x, y, dir);
        }
      });
      body += `${seriesOpen('samples', STYLES.samples)}${marks}</g>`;
    }
    const svg = `<svg xmlns="${SVG_NS}" viewBox="0 0 ${f.width} ${f.height}" width="100%" role="img" aria-label="${esc(spec.title)}" data-output="${spec.id}">` +
      ax.markup + body + '</svg>';
    return { svg, frame: f, axes, boxes: ax.boxes, axisMarkup: ax.markup };
  }

  // The legend under a plot: a sample of each line or marker and its name, wrapping onto further rows
  const legendEntries = spec => spec.series.map(id => ({ id, label: STYLES[id].legend, ...STYLES[id] }));
  function legendMarkup(entries) {
    return entries.map(e => {
      const sample = e.mark === 'circle'
        ? `<circle cx="13" cy="5" r="${CIRCLE_R}" stroke="var(--plot-${e.role})" stroke-width="${e.width}" fill="none"/>`
        : `<path d="M 1 5 H 25" stroke="var(--plot-${e.role})" stroke-width="${e.width}" fill="none"${e.dash ? ` stroke-dasharray="${e.dash}"` : ''}${e.cap ? ` stroke-linecap="${e.cap}"` : ''}/>`;
      return `<span class="legend-item" data-series="${e.id}" style="display:inline-flex;align-items:center;gap:6px;white-space:nowrap"><svg xmlns="${SVG_NS}" width="26" height="10" viewBox="0 0 26 10" style="width:26px;height:10px;flex:0 0 26px;display:inline-block" aria-hidden="true" focusable="false">${sample}</svg><span>${esc(e.label)}</span></span>`;
    }).join('');
  }
  const LEGEND_GAP = 16;
  const legendItemWidth = e => 26 + 6 + textWidth(e.label);

  // The cells of a container of width W: the most columns, up to three, that each keep TWO_UP_MIN px, each cell at
  // most PLOT_MAX px wide
  function layoutFor(W) {
    const width = Math.max(0, Math.floor(W + 1e-6));
    let columns = 1;
    for (let c = MAX_COLUMNS; c > 1; c--) if ((width - (c - 1) * GAP) / c >= TWO_UP_MIN) { columns = c; break; }
    const cell = Math.max(MIN_WIDTH, Math.min(PLOT_MAX, Math.floor((width - (columns - 1) * GAP) / columns)));
    return { columns, cell };
  }

  StudyLab.register('filtered-noise', function mount(root, ctx) {
    const model = ctx.model;
    const doc = root.ownerDocument || document;
    const make = (tag, parent, className) => {
      const e = doc.createElement(tag);
      if (className) e.className = className;
      if (parent) parent.appendChild(e);
      return e;
    };
    // The content width of a node: its box less its padding and border, which the cells cannot use
    const widthOf = node => {
      if (!node || typeof node.getBoundingClientRect !== 'function') return 0;
      let w = node.getBoundingClientRect().width;
      const view = doc.defaultView;
      if (view && typeof view.getComputedStyle === 'function') {
        const cs = view.getComputedStyle(node), px = k => parseFloat(cs[k]) || 0;
        w -= px('paddingLeft') + px('paddingRight') + px('borderLeftWidth') + px('borderRightWidth');
      }
      return w;
    };

    const layout = ctx.layout(root);
    ctx.controls.fromCard(layout.controls);
    // The SDK's Defaults button carries no tooltip; give it the default's description
    if (layout.controls && typeof layout.controls.querySelectorAll === 'function') {
      for (const button of layout.controls.querySelectorAll('.presets button')) {
        if (button.textContent === 'Defaults') button.title = DEFAULT_SHOWS;
      }
    }

    // The plots, each a cell holding a figure with its title, its SVG, its legend and its note
    const grid = make('div', layout.plots, 'lab-plot-row');
    Object.assign(grid.style, { display: 'flex', flexWrap: 'wrap', gap: `0 ${GAP}px`, alignItems: 'flex-start' });
    const outputs = ctx.card.outputs || [];
    const plots = PLOTS.map(spec => {
      const cell = make('div', grid, 'lab-plot-cell');
      Object.assign(cell.style, { flex: '0 0 auto', minWidth: '0', maxWidth: '100%' });
      const figure = make('figure', cell, 'study-plot');
      Object.assign(figure.style, { overflowX: 'auto', margin: '0 0 12px' });
      const caption = make('figcaption', figure, 'plot-title');
      caption.textContent = (outputs.find(o => o.id === spec.id) || {}).title || spec.title;
      Object.assign(caption.style, { display: 'block' });
      const holder = make('div', figure, 'plot-svg');
      const legend = make('div', figure, 'plot-legend');
      const entries = legendEntries(spec);
      Object.assign(legend.style, { display: 'flex', flexDirection: 'row', flexWrap: 'wrap', gap: `4px ${LEGEND_GAP}px`, fontSize: `${FONT}px` });
      legend.innerHTML = legendMarkup(entries);
      const note = make('p', figure, 'plot-note');
      note.textContent = NOTES[spec.id];
      Object.assign(note.style, { display: 'none', fontSize: `${FONT}px`, margin: '4px 0 0', paddingLeft: '14px' });
      return { spec, cell, figure, caption, holder, legend, note, entries, width: 0, markup: null, shownSvg: null };
    });

    // The last result, whose record and sweep the next update borrows when their keys agree
    let last = null, destroyed = false, recordMisses = 0, sweepMisses = 0, cellWidth = 0, columns = 1;
    function render(p) {
      if (!last) return;
      p.width = cellWidth;
      p.markup = plotMarkup(p.spec, p.width, last);
      if (p.markup.svg !== p.shownSvg) { p.holder.innerHTML = p.markup.svg; p.shownSvg = p.markup.svg; }
      p.note.style.display = last.plots[p.spec.id].clipped ? 'block' : 'none';
    }
    function draw() {
      if (destroyed) return;
      const next = model.compute(ctx.state.all(), last);
      if (!next.cache.record) recordMisses++;
      if (!next.cache.sweep) sweepMisses++;
      last = next;
      for (const p of plots) render(p);
      ctx.readouts(layout.readouts, last.readouts);
    }

    // The cells from the width of their container
    function applyLayout() {
      if (destroyed) return;
      const L = layoutFor(widthOf(layout.plots) || PLOT_MAX);
      columns = L.columns;
      if (L.cell !== cellWidth) {
        cellWidth = L.cell;
        for (const p of plots) { p.cell.style.width = `${cellWidth}px`; render(p); }
      }
    }

    const host = typeof window !== 'undefined' ? window : null;
    const observer = typeof ResizeObserver === 'function' ? new ResizeObserver(() => { if (!destroyed) applyLayout(); }) : null;
    if (observer) observer.observe(layout.plots);
    else if (host && typeof host.addEventListener === 'function') host.addEventListener('resize', applyLayout);
    // Redraws on every state change, which the SDK's sliders send on each input event, without debouncing
    const unsubscribe = ctx.state.onChange(draw);
    applyLayout();
    draw();
    return {
      destroy() {
        destroyed = true;
        unsubscribe();
        if (observer) observer.disconnect();
        else if (host && typeof host.removeEventListener === 'function') host.removeEventListener('resize', applyLayout);
        last = null;
      },
      // For the checks: the plots, the drawing helpers, the layout and the last update
      plots, PLOTS, STYLES, NOTES, FONT, MARGIN, PLOT_MAX, TWO_UP_MIN, MIN_WIDTH, GAP, DEFAULT_SHOWS, LEGEND_GAP, HALO, CARET,
      applyLayout, render: () => { for (const p of plots) render(p); },
      textWidth, tickText, axesSpec, frameAt, legendEntries, legendItemWidth, layoutFor, plotMarkup,
      get columns() { return columns; },
      get cellWidth() { return cellWidth; },
      get recordMisses() { return recordMisses; },
      get sweepMisses() { return sweepMisses; },
      get last() { return last; }
    };
  });
})();

}).call(window);
