/* spectrum-estimation: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['spectrum-estimation'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // Module 33's lab: an FFT analyzer applied to records of a noise line whose spectral density is known.
  // Times in microseconds, angular frequencies in rad/us, powers in units of the line's power P_L and densities
  // in units of P_L us, with the two-sided density S_xx(omega), the measure d omega/2 pi and the kernel
  // e^{+i omega t}.
  //
  // The noise: x(t) = Re z(t) with dz/dt = -(gamma + i omega_0) z + xi(t), xi complex white noise of strength
  // 4 gamma P_L, so that <|z|^2> = 2 P_L and R_xx(tau) = P_L e^{-gamma |tau|} cos(omega_0 tau). Sampled at
  // Delta t = 0.025 us, the process obeys exactly
  //   z_{n+1} = a e^{-i omega_0 Delta t} z_n + sqrt(2 P_L (1 - a^2)) zeta_n,   a = e^{-gamma Delta t},
  // with zeta_n = (g + i g')/sqrt 2 from two standard normals, and z_0 from the stationary law (real and
  // imaginary parts independent normals of variance P_L), drawn first in each record; x_n = Re z_n for
  // n = 0..N-1, N = T/Delta t a power of two.
  //
  // The generator: record j = 0..M-1 seeds mulberry32 (the standard 32-bit form) with the integer
  // seed * 1000 + j, so a record depends on the seed, j, N, gamma and omega_0 and never on M. Uniforms are
  // uint32/2^32; a first uniform equal to zero is drawn again; Box-Muller gives sqrt(-2 ln u1) cos(2 pi u2) and
  // then sqrt(-2 ln u1) sin(2 pi u2), used in that order.
  //
  // The periodogram of one record at omega_k = 2 pi k/T, k = 0..N-1 with k >= N/2 read as k - N (so the bin at
  // the Nyquist frequency lies at -pi/Delta t, outside the frames):
  //   P_k = (Delta t/N) |sum_n x_n e^{+i omega_k n Delta t}|^2,
  // by a radix-2 FFT with the kernel e^{+i omega t}; the estimate (the points) is its mean over the M records.
  // Its expectation (the solid curve), by one FFT of the folded lags:
  //   E_k = Delta t sum_{m=0}^{N-1} c_m e^{+i 2 pi k m/N},  c_0 = R_0,  c_m = (1 - m/N) R_m + (m/N) R_{N-m},
  //   R_m = P_L a^m cos(omega_0 m Delta t),
  // the sampled form of the smoothed density, real because c_m = c_{N-m}. The true density (the dashed curve)
  //   S_xx(omega) = P_L gamma [1/(gamma^2 + (omega - omega_0)^2) + 1/(gamma^2 + (omega + omega_0)^2)],
  // and the density of the sampled noise, to which E_k tends as T grows,
  //   S_d(omega) = (P_L Delta t/2) [F(omega - omega_0) + F(omega + omega_0)],
  //   F(nu) = (1 - a^2)/(1 - 2 a cos(nu Delta t) + a^2).
  //
  // The band: the bins with ||omega_k| - omega_0| <= Delta omega/2, inclusive at both edges, one test for the
  // shading, the estimate and the reference: two bands for omega_0 >= Delta omega/2, their union
  // |omega| <= omega_0 + Delta omega/2 below it, each bin once. Band power = (1/T) sum over the band of the
  // estimate, against (1/2 pi) int S_xx d omega over the same set, by arctangents. Total power = (1/T) times
  // the sum over every two-sided bin, the mean square of the records by Parseval, against R_xx(0) = P_L.
  // Single-sided view draws 2S for omega >= 0, the bin at zero frequency included, and doubles Peak density;
  // the powers come from the two-sided bins in both views.
  //
  // The largest S_xx on 0 <= omega <= 50 is at omega = 0 when 3 omega_0^2 <= gamma^2 (where the second
  // derivative at zero is not positive), and otherwise at the one zero of dS/d omega in (0, omega_0), found by
  // bisection on its sign. Caches: the expectation on (N, gamma, omega_0), and the running sum of the
  // periodograms on (N, gamma, omega_0, seed) with its value kept at each record count, so that a change of
  // Filter bandwidth or Single-sided view draws no record and a change of Records averaged draws only the new
  // ones. Pure arithmetic: no DOM, no storage, no clock; the only draws come from the seeded generator.

  const DT = 0.025;
  const PL = 1;
  const SEED_STRIDE = 1000;
  const RECORD_COUNTS = [1, 2, 4, 8, 16, 32, 64, 128, 256];
  const RECORD_LENGTHS = [6.4, 12.8, 25.6, 51.2, 102.4];
  const HALF_WIDTHS = [0.05, 0.1, 0.2, 0.5, 1, 2, 5];
  const OMEGA_FRAME = 50;
  const LOG_FLOOR = -5;
  const LOG_CEILING = 2;
  const PEAK_TOLERANCE = 1e-9;
  Object.freeze(RECORD_COUNTS);
  Object.freeze(RECORD_LENGTHS);
  Object.freeze(HALF_WIDTHS);

  const LAB = 'spectrum-estimation';
  const MINUS = '−';
  const NYQUIST = Math.PI / DT;                     // rad/us
  const SAMPLE_COUNTS = Object.freeze(RECORD_LENGTHS.map(T => Math.round(T / DT)));
  const LINE_CENTER_RANGE = Object.freeze([0, 30]);
  const LINE_CENTER_STEP = 1;
  const BANDWIDTH_RANGE = Object.freeze([0.5, 20]);
  const BANDWIDTH_STEP = 0.5;
  const SEED_RANGE = Object.freeze([1, 999]);
  const IDS = Object.freeze(['M', 'T', 'gamma', 'omega0', 'dOmega', 'EE', 'seed']);
  const DEFAULTS = Object.freeze({ M: 16, T: 25.6, gamma: 1, omega0: 20, dOmega: 4, EE: false, seed: 1 });

  // Fixed frames: omega in rad/us, log10 of the density in units of P_L us
  const TWO_SIDED_FRAME = Object.freeze([-OMEGA_FRAME, OMEGA_FRAME]);
  const SINGLE_SIDED_FRAME = Object.freeze([0, OMEGA_FRAME]);
  const LOG_FRAME = Object.freeze([LOG_FLOOR, LOG_CEILING]);
  // The engine's ticks on [-5, 2] fall at the decades -4, -2, 0 and 2, labeled by their values
  const LOG_TICKS = Object.freeze({ '-4': '0.0001', '-2': '0.01', '0': '1', '2': '100' });

  // The true density's grid: a uniform step over the frame, and a fine step over +-LINE_SPAN half-widths
  // around each line center, the peak and zero frequency
  const CURVE_STEP = 0.05;                          // rad/us
  const LINE_STEPS_PER_WIDTH = 40;
  const LINE_SPAN = 8;

  const EXPECTATION_CACHE = 32;
  const ESTIMATE_CACHE = 8;

  // Readouts in display order: [id, label, units_tex]
  const READOUTS = Object.freeze([
    ['total-power', 'Total power', 'P_L'],
    ['band-power', 'Band power', 'P_L'],
    ['scatter', 'Relative scatter', null],
    ['peak', 'Peak density', 'P_L\\,\\mu\\mathrm{s}'],
    ['resolution', 'Bin spacing', '\\mathrm{rad}/\\mu\\mathrm{s}']
  ].map(Object.freeze));
  const READOUT_IDS = Object.freeze(READOUTS.map(r => r[0]));

  // ---------------------------------------------------------------------------
  // Parameters
  // ---------------------------------------------------------------------------

  const onList = (list, v) => list.find(c => Math.abs(c - v) <= 1e-9 * Math.max(1, Math.abs(c)));
  function finite(id, v) {
    if (typeof v !== 'number' || !Number.isFinite(v)) throw new TypeError(`${id} must be a finite number`);
    return v;
  }
  // Card values (the ids of lab.yaml) with the defaults for any left out: Records averaged, Record length and
  // Line half-width must be one of their choices; Line center and Filter bandwidth lie in their ranges and are
  // replaced by the nearest point of their step grids; Record seed is an integer from 1 to 999.
  const prepared = new WeakSet();
  function parameters(params = {}) {
    if (params === null || typeof params !== 'object') throw new TypeError('parameters must be an object');
    if (prepared.has(params)) return params;
    for (const key of Object.keys(params)) if (!IDS.includes(key)) throw new RangeError(`Unknown parameter ${key}`);
    const p = { ...DEFAULTS, ...params };
    const M = onList(RECORD_COUNTS, finite('M', p.M));
    if (M === undefined) throw new RangeError('M must be one of 1, 2, 4, ..., 256');
    const T = onList(RECORD_LENGTHS, finite('T', p.T));
    if (T === undefined) throw new RangeError('T must be one of 6.4, 12.8, 25.6, 51.2, 102.4');
    const gamma = onList(HALF_WIDTHS, finite('gamma', p.gamma));
    if (gamma === undefined) throw new RangeError('gamma must be one of 0.05, 0.1, 0.2, 0.5, 1, 2, 5');
    const w0 = finite('omega0', p.omega0), dw = finite('dOmega', p.dOmega);
    if (w0 < LINE_CENTER_RANGE[0] || w0 > LINE_CENTER_RANGE[1]) throw new RangeError('omega0 must lie in [0, 30]');
    if (dw < BANDWIDTH_RANGE[0] || dw > BANDWIDTH_RANGE[1]) throw new RangeError('dOmega must lie in [0.5, 20]');
    const omega0 = Math.round(w0 / LINE_CENTER_STEP) * LINE_CENTER_STEP + 0;
    const dOmega = Math.round(dw / BANDWIDTH_STEP) * BANDWIDTH_STEP;
    if (typeof p.EE !== 'boolean') throw new TypeError('EE must be a boolean');
    const seed = finite('seed', p.seed);
    if (!Number.isInteger(seed) || seed < SEED_RANGE[0] || seed > SEED_RANGE[1]) throw new RangeError('seed must be an integer from 1 to 999');
    const N = Math.round(T / DT);
    if (!SAMPLE_COUNTS.includes(N) || (N & (N - 1)) !== 0) throw new RangeError('N must be a power of two from 256 to 4096');
    const out = Object.freeze({ M, T: N * DT, N, gamma, omega0, dOmega, EE: p.EE, seed, a: Math.exp(-gamma * DT) });
    prepared.add(out);
    return out;
  }

  // ---------------------------------------------------------------------------
  // The generator and the records
  // ---------------------------------------------------------------------------

  // mulberry32 in its standard 32-bit form: uniforms uint32/2^32 in [0, 1)
  function mulberry32(seed) {
    let a = seed >>> 0;
    return function () {
      a = (a + 0x6D2B79F5) >>> 0;
      let t = a;
      t = Math.imul(t ^ (t >>> 15), t | 1);
      t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }
  // Standard normals by Box-Muller, the cosine member of each pair first
  function normalStream(uniform) {
    let spare = 0, held = false;
    return function () {
      if (held) { held = false; return spare; }
      let u1 = uniform();
      while (u1 === 0) u1 = uniform();
      const u2 = uniform(), r = Math.sqrt(-2 * Math.log(u1)), t = 2 * Math.PI * u2;
      spare = r * Math.sin(t);
      held = true;
      return r * Math.cos(t);
    };
  }
  const recordSeed = (seed, j) => seed * SEED_STRIDE + j;
  // Record j: x_n = Re z_n for n = 0..N-1 by the exact update
  function record(seed, j, N, gamma, omega0) {
    const normal = normalStream(mulberry32(recordSeed(seed, j)));
    const a = Math.exp(-gamma * DT), c = Math.cos(omega0 * DT), s = Math.sin(omega0 * DT);
    const kick = Math.sqrt(2 * PL * (1 - a * a)) / Math.SQRT2;   // sqrt(2 P_L (1 - a^2)) times 1/sqrt 2 of zeta
    const spread = Math.sqrt(PL);
    let zr = spread * normal(), zi = spread * normal();
    const x = new Float64Array(N);
    x[0] = zr;
    for (let n = 1; n < N; n++) {
      const g = normal(), h = normal();
      const nr = a * (c * zr + s * zi) + kick * g;   // a e^{-i omega_0 Delta t} z + kick (g + i h)
      const ni = a * (c * zi - s * zr) + kick * h;
      zr = nr; zi = ni;
      x[n] = zr;
    }
    return x;
  }

  // ---------------------------------------------------------------------------
  // The FFT, the periodogram and the expectation
  // ---------------------------------------------------------------------------

  const plans = new Map();
  function fftPlan(N) {
    let plan = plans.get(N);
    if (plan) return plan;
    if (!Number.isInteger(N) || N < 2 || (N & (N - 1)) !== 0) throw new RangeError('the FFT length must be a power of two');
    const bits = Math.round(Math.log2(N)), rev = new Uint32Array(N), cos = new Float64Array(N / 2), sin = new Float64Array(N / 2);
    for (let i = 0; i < N; i++) {
      let r = 0;
      for (let b = 0, x = i; b < bits; b++, x >>= 1) r = (r << 1) | (x & 1);
      rev[i] = r;
    }
    for (let k = 0; k < N / 2; k++) { cos[k] = Math.cos(2 * Math.PI * k / N); sin[k] = Math.sin(2 * Math.PI * k / N); }
    plan = Object.freeze({ N, rev, cos, sin });
    plans.set(N, plan);
    return plan;
  }
  // In place, radix 2, decimation in time: X_k = sum_n x_n e^{+2 pi i k n/N}
  function fft(re, im) {
    const N = re.length;
    if (im.length !== N) throw new RangeError('re and im must have one length');
    const { rev, cos, sin } = fftPlan(N);
    for (let i = 0; i < N; i++) {
      const j = rev[i];
      if (j > i) {
        let t = re[i]; re[i] = re[j]; re[j] = t;
        t = im[i]; im[i] = im[j]; im[j] = t;
      }
    }
    for (let size = 2; size <= N; size <<= 1) {
      const half = size >> 1, stride = N / size;
      for (let start = 0; start < N; start += size) {
        for (let k = 0, w = 0; k < half; k++, w += stride) {
          const wr = cos[w], wi = sin[w], a = start + k, b = a + half;
          const tr = wr * re[b] - wi * im[b], ti = wr * im[b] + wi * re[b];
          re[b] = re[a] - tr; im[b] = im[a] - ti;
          re[a] += tr; im[a] += ti;
        }
      }
    }
  }
  // P_k = (Delta t/N) |X_k|^2 for one record; the factor `normalization` (1 here) exists for the checks only
  function periodogram(x, normalization = 1) {
    const N = x.length, re = Float64Array.from(x), im = new Float64Array(N);
    fft(re, im);
    const f = normalization * DT / N, P = new Float64Array(N);
    for (let k = 0; k < N; k++) P[k] = f * (re[k] * re[k] + im[k] * im[k]);
    return P;
  }

  // A small cache with the most recent keys kept
  function keeper(size) {
    const map = new Map();
    return {
      get(key) { const v = map.get(key); if (v !== undefined) { map.delete(key); map.set(key, v); } return v; },
      set(key, value) { map.delete(key); map.set(key, value); while (map.size > size) map.delete(map.keys().next().value); return value; },
      clear() { map.clear(); },
      keys() { return [...map.keys()]; }
    };
  }
  const expectations = keeper(EXPECTATION_CACHE), estimates = keeper(ESTIMATE_CACHE);
  let recordsDrawn = 0, expectationRuns = 0;

  // The lag correlations R_m = P_L a^m cos(omega_0 m Delta t), m = 0..N-1
  function lagCorrelations(N, gamma, omega0) {
    const R = new Float64Array(N);
    for (let m = 0; m < N; m++) R[m] = PL * Math.exp(-gamma * m * DT) * Math.cos(omega0 * m * DT);
    return R;
  }
  // E_k by one FFT of the folded lags
  function expectation(N, gamma, omega0) {
    const key = `${N}|${gamma}|${omega0}`;
    const kept = expectations.get(key);
    if (kept) return kept;
    expectationRuns++;
    const R = lagCorrelations(N, gamma, omega0), re = new Float64Array(N), im = new Float64Array(N);
    re[0] = R[0];
    for (let m = 1; m < N; m++) re[m] = (1 - m / N) * R[m] + (m / N) * R[N - m];
    fft(re, im);
    const E = new Float64Array(N);
    for (let k = 0; k < N; k++) E[k] = DT * re[k];
    return expectations.set(key, E);
  }
  // The mean periodogram of records 0..M-1. With the factor 1 the running sum is kept at each record count;
  // any other factor (the checks only) is computed afresh and kept nowhere.
  function averagedPeriodogram(input, normalization = 1) {
    const p = parameters(input), { N, gamma, omega0, seed, M } = p;
    const mean = sum => { const out = new Float64Array(N); for (let k = 0; k < N; k++) out[k] = sum[k] / M; return out; };
    if (normalization !== 1) {
      const sum = new Float64Array(N);
      for (let j = 0; j < M; j++) {
        const P = periodogram(record(seed, j, N, gamma, omega0), normalization);
        recordsDrawn++;
        for (let k = 0; k < N; k++) sum[k] += P[k];
      }
      return mean(sum);
    }
    const key = `${N}|${gamma}|${omega0}|${seed}`;
    let entry = estimates.get(key);
    if (!entry) entry = estimates.set(key, { drawn: 0, running: new Float64Array(N), sums: new Map(), means: new Map() });
    if (entry.means.has(M)) return entry.means.get(M);
    while (entry.drawn < M) {
      const P = periodogram(record(seed, entry.drawn, N, gamma, omega0), 1);
      recordsDrawn++;
      for (let k = 0; k < N; k++) entry.running[k] += P[k];
      entry.drawn++;
      if (RECORD_COUNTS.includes(entry.drawn)) entry.sums.set(entry.drawn, Float64Array.from(entry.running));
    }
    const result = mean(entry.sums.get(M));
    entry.means.set(M, result);
    return result;
  }

  // ---------------------------------------------------------------------------
  // Densities, bins, the band and the peak
  // ---------------------------------------------------------------------------

  // omega_k = 2 pi k/T with k >= N/2 read as k - N
  const binOmega = (k, N) => 2 * Math.PI * (k < N / 2 ? k : k - N) / (N * DT);
  const binSpacing = N => 2 * Math.PI / (N * DT);
  function trueDensity(omega, gamma, omega0) {
    const g2 = gamma * gamma, d1 = omega - omega0, d2 = omega + omega0;
    return PL * gamma * (1 / (g2 + d1 * d1) + 1 / (g2 + d2 * d2));
  }
  function sampledDensity(omega, gamma, omega0) {
    const a = Math.exp(-gamma * DT), F = nu => (1 - a * a) / (1 - 2 * a * Math.cos(nu * DT) + a * a);
    return PL * DT / 2 * (F(omega - omega0) + F(omega + omega0));
  }
  // The band, the one function behind the shading, Band power and its reference: the omega-intervals of
  // ||omega| - omega_0| <= Delta omega/2, both signs in the two-sided view and the part with omega >= 0 in the
  // single-sided one; for omega_0 < Delta omega/2 the two bands merge into |omega| <= omega_0 + Delta omega/2
  function bandIntervals(omega0, dOmega, singleSided = false) {
    const h = dOmega / 2, outer = omega0 + h;
    if (omega0 >= h) return singleSided ? [[omega0 - h, outer]] : [[-outer, -(omega0 - h) + 0], [omega0 - h, outer]];
    return singleSided ? [[0, outer]] : [[-outer, outer]];
  }
  // The band test, inclusive at both edges, read from the band's two-sided intervals
  const inIntervals = (omega, intervals) => intervals.some(([lo, hi]) => omega >= lo && omega <= hi);
  const inBand = (omega, omega0, dOmega) => inIntervals(omega, bandIntervals(omega0, dOmega, false));
  // (1/2 pi) int S_xx d omega over the two-sided band set, in closed form
  function bandReference(omega0, dOmega, gamma) {
    let total = 0;
    for (const [lo, hi] of bandIntervals(omega0, dOmega, false)) {
      total += Math.atan((hi - omega0) / gamma) - Math.atan((lo - omega0) / gamma) + Math.atan((hi + omega0) / gamma) - Math.atan((lo + omega0) / gamma);
    }
    return PL * total / (2 * Math.PI);
  }
  // The sign of dS_xx/d omega at omega (a positive factor left out)
  function slope(omega, gamma, omega0) {
    const g2 = gamma * gamma, d1 = omega - omega0, d2 = omega + omega0, A = g2 + d1 * d1, B = g2 + d2 * d2;
    return -d1 / (A * A) - d2 / (B * B);
  }
  // The largest S_xx on 0 <= omega <= 50: {omega, value}
  function truePeak(gamma, omega0) {
    if (3 * omega0 * omega0 <= gamma * gamma) return { omega: 0, value: trueDensity(0, gamma, omega0) };
    let lo = 0, hi = omega0;
    while (hi - lo > PEAK_TOLERANCE * gamma) {
      const mid = 0.5 * (lo + hi);
      if (mid <= lo || mid >= hi) break;
      if (slope(mid, gamma, omega0) > 0) lo = mid; else hi = mid;
    }
    const omega = 0.5 * (lo + hi);
    return { omega, value: trueDensity(omega, gamma, omega0) };
  }
  // The bins drawn in a frame, in order of omega: k' from -K to K (two-sided) or 0 to K (single-sided), with
  // K the largest integer with 2 pi K/T <= 50; returns the bin indices k = k' mod N
  function frameBins(N, singleSided) {
    const K = Math.floor(OMEGA_FRAME * N * DT / (2 * Math.PI) + 1e-9), out = [];
    for (let kk = singleSided ? 0 : -K; kk <= K; kk++) out.push(kk < 0 ? kk + N : kk);
    return out;
  }
  // The true density's polyline in a frame: [omega, log10 (factor S_xx)]
  function trueCurve(gamma, omega0, singleSided) {
    const [lo, hi] = singleSided ? SINGLE_SIDED_FRAME : TWO_SIDED_FRAME, f = singleSided ? 2 : 1;
    const peak = truePeak(gamma, omega0), xs = [];
    const count = Math.round((hi - lo) / CURVE_STEP);
    for (let i = 0; i <= count; i++) xs.push(lo + i * (hi - lo) / count);
    const centers = [omega0, -omega0, peak.omega, -peak.omega, 0];
    const fine = gamma / LINE_STEPS_PER_WIDTH, steps = LINE_SPAN * LINE_STEPS_PER_WIDTH;
    for (const c of centers) {
      xs.push(c);
      for (let i = -steps; i <= steps; i++) xs.push(c + i * fine);
    }
    const kept = xs.filter(x => x >= lo && x <= hi).map(x => x + 0).sort((a, b) => a - b);
    const points = [];
    for (const x of kept) if (!points.length || x > points[points.length - 1][0]) points.push([x, Math.log10(f * trueDensity(x, gamma, omega0))]);
    return points;
  }

  // ---------------------------------------------------------------------------
  // Formatting: U+2212 for negatives, never a negative zero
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
  // A readout number: four significant figures, trailing zeros kept, and a value of exactly one printed "1"
  const formatReadout = v => (v === 1 ? '1' : formatSignificant(v, 4));

  // ---------------------------------------------------------------------------
  // One update
  // ---------------------------------------------------------------------------

  // The values behind the readouts at full precision; the peak values carry the view's factor
  function values(p, estimate, expected) {
    const { N, T, M, gamma, omega0, dOmega } = p, f = p.EE ? 2 : 1;
    let total = 0, band = 0, bins = 0, squares = 0, peakEstimate = 0, peakExpected = 0;
    const intervals = bandIntervals(omega0, dOmega, false);
    for (let k = 0; k < N; k++) {
      total += estimate[k];
      const w = binOmega(k, N);
      if (inIntervals(w, intervals)) { band += estimate[k]; bins++; }
      if (w >= 0 && w <= OMEGA_FRAME) { peakEstimate = Math.max(peakEstimate, estimate[k]); peakExpected = Math.max(peakExpected, expected[k]); }
    }
    for (let k = 1; k < N / 2; k++) { const r = estimate[k] / expected[k] - 1; squares += r * r; }
    const peak = truePeak(gamma, omega0);
    return {
      total: total / T, totalReference: PL,
      band: band / T, bandReference: bandReference(omega0, dOmega, gamma), bandBins: bins,
      scatter: Math.sqrt(squares / (N / 2 - 1)), scatterReference: 1 / Math.sqrt(M),
      peakEstimate: f * peakEstimate, peakExpected: f * peakExpected, peakTrue: f * peak.value, peakOmega: peak.omega,
      resolution: binSpacing(N), resolutionReference: 2 * gamma
    };
  }
  function readouts(v) {
    const t = formatReadout;
    const text = {
      'total-power': `${t(v.total)} against ${t(v.totalReference)}`,
      'band-power': `${t(v.band)} against ${t(v.bandReference)}`,
      scatter: `${t(v.scatter)} against about ${t(v.scatterReference)}`,
      peak: `${t(v.peakEstimate)} against expected ${t(v.peakExpected)} and true ${t(v.peakTrue)}`,
      resolution: `${t(v.resolution)} against $2\\gamma=${t(v.resolutionReference)}$`
    };
    return READOUTS.map(([id, label, units]) => (units ? { id, label, value: text[id], units_tex: units } : { id, label, value: text[id] }));
  }
  // The plot of the chosen view: the estimate's points in the frame, the open markers of the estimates outside
  // it (at the floor or the ceiling), the expectation's polyline through the same bins, the true density's
  // polyline and the band's intervals
  function plot(p, estimate, expected) {
    const f = p.EE ? 2 : 1, inside = [], outside = [], curve = [];
    for (const k of frameBins(p.N, p.EE)) {
      const w = binOmega(k, p.N), v = f * estimate[k], y = v > 0 ? Math.log10(v) : -Infinity;
      if (y >= LOG_FLOOR && y <= LOG_CEILING) inside.push([w, y]);
      else outside.push([w, y < LOG_FLOOR ? LOG_FLOOR : LOG_CEILING, v]);
      curve.push([w, Math.log10(f * expected[k])]);
    }
    return {
      frame: (p.EE ? SINGLE_SIDED_FRAME : TWO_SIDED_FRAME).slice(), log: LOG_FRAME.slice(),
      estimate: inside, offFrame: outside, expected: curve, trueDensity: trueCurve(p.gamma, p.omega0, p.EE),
      band: bandIntervals(p.omega0, p.dOmega, p.EE)
    };
  }
  function compute(params = {}) {
    const p = parameters(params);
    const expected = expectation(p.N, p.gamma, p.omega0), estimate = averagedPeriodogram(p);
    const v = values(p, estimate, expected);
    return { params: p, estimate, expected, values: v, readouts: readouts(v), plot: plot(p, estimate, expected) };
  }

  // For the checks: the counters and a way to forget every kept result
  const testHook = Object.freeze({
    recordsDrawn: () => recordsDrawn, expectationRuns: () => expectationRuns,
    keptEstimates: () => estimates.keys(), keptExpectations: () => expectations.keys(),
    clear() { expectations.clear(); estimates.clear(); }
  });

  return {
    LAB, MINUS, DT, PL, SEED_STRIDE, RECORD_COUNTS, RECORD_LENGTHS, HALF_WIDTHS, OMEGA_FRAME, LOG_FLOOR, LOG_CEILING,
    PEAK_TOLERANCE, NYQUIST, SAMPLE_COUNTS, LINE_CENTER_RANGE, LINE_CENTER_STEP, BANDWIDTH_RANGE, BANDWIDTH_STEP, SEED_RANGE,
    IDS, DEFAULTS, TWO_SIDED_FRAME, SINGLE_SIDED_FRAME, LOG_FRAME, LOG_TICKS, CURVE_STEP, LINE_STEPS_PER_WIDTH, LINE_SPAN,
    EXPECTATION_CACHE, ESTIMATE_CACHE, READOUTS, READOUT_IDS,
    parameters, mulberry32, normalStream, recordSeed, record, fftPlan, fft, periodogram, lagCorrelations, expectation,
    averagedPeriodogram, binOmega, binSpacing, trueDensity, sampledDensity, inBand, bandIntervals, bandReference, slope,
    truePeak, frameBins, trueCurve, formatScientific, formatSignificant, formatDecimals, formatReadout, values, readouts,
    plot, compute, testHook
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // One plot per view, each made once with fixed domains and only updated: omega from -50 to 50 rad/us in the
  // two-sided view and from 0 to 50 rad/us in Single-sided view, against log10 of the density in units of
  // P_L us from -5 to 2. The engine's four ticks on that axis fall at the decades -4, -2, 0 and 2 and are labeled
  // by their values; a negative tick value is written with the minus sign. Styles: the estimate as the engine's
  // markers in plot-primary, the expectation solid 2 px in plot-secondary, the true density dashed 6 4, 2 px, in
  // plot-reference, the filter band as rectangles of the frame's height in the muted token at the engine's area
  // opacity, under every series. An estimate below the floor or above the ceiling (or zero) is drawn as an open
  // marker at that edge. The markers are drawn after the clip group, so that a marker at an edge of the frame
  // stands whole, and the two curves after the markers, so that they show through the cloud of points (both curves
  // stay inside the frame at every setting, so they need no clip); between the markers and the curves each curve is
  // drawn once more in the panel's color, solid and wider by CASING, so that a curve and its dash pattern stand
  // clear of the markers in every theme and in print. The legend names the five marks; each swatch is restyled to
  // show its mark (a dot, a solid bar, a dashed bar, a shaded block, an open ring), drawn with borders so that it also prints, and
  // nothing is told apart by color alone. The vertical axis title is set with its subscripts and superscript at the
  // 12 px of the axis text. The title of the output stands in the plot's caption, never inside the frame.
  const SHADE_OPACITY = 0.18;          // the engine's area opacity
  const OPEN_RADIUS = 3.5;             // px, the open marker of an estimate outside the frame
  const CASING = 1;                    // px, how much wider than its curve each curve's casing is
  const DASH = '6 4';
  const MINUS = '−';
  const VIEWS = Object.freeze([
    Object.freeze({ id: 'two-sided', single: false, x: 'ω in rad/μs', y: 'S_xx(ω) in P_L μs', frame: 'TWO_SIDED_FRAME' }),
    Object.freeze({ id: 'single-sided', single: true, x: 'ω in rad/μs', y: 'S^EE_xx(ω) in P_L μs', frame: 'SINGLE_SIDED_FRAME' })
  ]);
  // The vertical axis titles as set: [text, italic, baseline shift in px (positive down)]; the subscripts and the
  // superscript keep the 12 px of the axis text
  const TITLE_RUNS = Object.freeze({
    'S_xx(ω) in P_L μs': [['S', true, 0], ['xx', true, 3], ['(', false, 0], ['ω', true, 0], [') in ', false, 0], ['P', true, 0], ['L', true, 3], [' μs', false, 0]],
    'S^EE_xx(ω) in P_L μs': [['S', true, 0], ['EE', false, -3], ['xx', true, 3], ['(', false, 0], ['ω', true, 0], [') in ', false, 0], ['P', true, 0], ['L', true, 3], [' μs', false, 0]]
  });
  const OUTPUT_ID = 'spectrum';
  // The legend in its order: [series id, legend string, swatch style]
  const LEGEND = Object.freeze([
    ['estimate', 'estimate', { width: '6px', height: '6px', background: 'none', border: '3px solid var(--plot-primary)', borderRadius: '50%' }],
    ['expected', 'expected', { width: '18px', height: '0px', background: 'none', borderTop: '2px solid var(--plot-secondary)' }],
    ['true-density', 'true density', { width: '18px', height: '0px', background: 'none', borderTop: '2px dashed var(--plot-reference)' }],
    ['filter-band', 'filter band', { width: '14px', height: '10px', background: 'none', border: '5px solid var(--muted)', opacity: String(SHADE_OPACITY) }],
    ['off-frame', 'estimate outside the frame', { width: '7px', height: '7px', background: 'none', border: '1.5px solid var(--plot-primary)', borderRadius: '50%' }]
  ].map(Object.freeze));
  const OFF_FRAME_ID = 'off-frame';
  // The Defaults button's tooltip: the default setting described, as a preset's shows is
  const DEFAULT_SHOWS = 'scatter about 0.25';

  // The tick labels of the engine's axis markup with the minus sign U+2212 in place of its hyphen
  const minusTicks = markup => markup.replace(/(<text x="[^"]*" y="[^"]*" style="font-size:\d+px" text-anchor="(?:middle|end)">)-(?=[\d.])/g, `$1${MINUS}`);
  // The vertical axis: the engine's ticks of log10 S labeled by their decade values
  const logTicks = (markup, labels) => markup.replace(/(<text x="[^"]*" y="[^"]*" style="font-size:\d+px" text-anchor="end">)([^<]*)(<\/text>)/g,
    (m, a, value, b) => (Object.hasOwn(labels, value) ? a + labels[value] + b : m));
  // The vertical axis title with its subscripts and superscript set, in place of its plain text
  function setTitle(markup, title) {
    const runs = TITLE_RUNS[title];
    if (!runs) return markup;
    let shift = 0, body = '';
    for (const [text, italic, at] of runs) {
      const dy = at - shift;
      shift = at;
      body += `<tspan${dy ? ` dy="${dy}"` : ''}${italic ? ' font-style="italic"' : ''}>${text}</tspan>`;
    }
    return markup.replace(`>${title}</tspan>`, `>${body}</tspan>`);
  }
  // A casing under each curve: its paths once more in the panel's color, solid and wider, so that each curve and
  // its dash pattern stand clear of the markers in every theme and in print; both casings lie under both curves
  function cased(markup, ids) {
    let casings = '';
    for (const id of ids) {
      const m = markup.match(new RegExp(`<g class="plot-series"[^>]*? data-series="${id}"[^>]*? stroke-width="([^"]*)"[^>]*>(.*?)</g>`));
      if (m) casings += `<g data-casing="${id}" stroke="var(--panel)" stroke-width="${Number(m[1]) + CASING}" stroke-linejoin="round" fill="none">${m[2]}</g>`;
    }
    const at = markup.lastIndexOf('<g', markup.indexOf(`data-series="${ids[0]}"`));
    return at < 0 ? markup : markup.slice(0, at) + casings + markup.slice(at);
  }
  // The groups of the named series moved to the end of the engine's markup, after its clip group
  function unclipped(markup, ids) {
    let moved = '';
    for (const id of ids) markup = markup.replace(new RegExp(`<g class="plot-series"[^>]*? data-series="${id}"[^>]*>.*?</g>`), m => { moved += m; return ''; });
    return markup + moved;
  }
  // The engine's filled markers of a group made open, with a larger radius
  const opened = (markup, id) => markup.replace(new RegExp(`(<g class="plot-series"[^>]*? data-series="${id}"[^>]*>)(.*?)(</g>)`),
    (m, a, body, b) => a + body.replace(/ r="[^"]*" fill="[^"]*"/g, ` r="${OPEN_RADIUS}" fill="none"`) + b);

  // A plot drawn with the engine's own layout and SVG markup at its measured width: ctx.plot supplies the figure,
  // its caption and the legend, and its resize observer is replaced by the one here, which redraws when the
  // width changes, as the engine's does; `decorate` edits the engine's markup.
  function tickedPlot(ctx, cell, options, uid, decorate) {
    const chart = ctx.plot(cell, options), svg = chart.svg, figure = svg.parentNode;
    if (typeof chart.destroy === 'function') chart.destroy();
    const legend = figure && typeof figure.querySelector === 'function' ? figure.querySelector('.plot-legend') : null;
    const widthOf = node => (node && typeof node.getBoundingClientRect === 'function' ? node.getBoundingClientRect().width : 0);
    const measure = () => widthOf(figure) || widthOf(cell) || 600;
    const layoutAt = width => StudyLab.plotLayout(width, options);
    let series = { drawn: [], legend: [] }, size = null, stopped = false, markup = '';
    function render() {
      if (stopped) return;
      const measured = measure();
      size = layoutAt(measured);
      svg.setAttribute('viewBox', `0 0 ${size.width} ${size.height}`);
      markup = StudyLab.plotSVG(series.drawn, options, [], uid, size);
      if (decorate) markup = decorate(markup, size);
      svg.innerHTML = markup;
      const scrolls = measured < size.minWidth;
      if (figure) {
        figure.tabIndex = scrolls ? 0 : -1;
        figure.setAttribute('aria-label', scrolls ? 'Plot; scroll horizontally to see all labels' : options.title);
      }
      if (legend) legend.style.flexDirection = size.narrow ? 'column' : 'row';
    }
    function resize() {
      if (stopped || (size && layoutAt(measure()).width === size.width)) return;
      render();
    }
    const host = typeof window !== 'undefined' ? window : null;
    const observer = typeof ResizeObserver === 'function' && figure ? new ResizeObserver(resize) : null;
    if (observer) observer.observe(figure);
    else if (host && typeof host.addEventListener === 'function') host.addEventListener('resize', resize);
    return {
      svg, figure, legend, layoutAt, resize,
      get size() { return size; },
      get markup() { return markup; },
      update(next) {
        series = next;
        // the engine's legend, in the legend's order; without points, so that the engine draws no plot that
        // render() would replace at once
        chart.update(series.legend.map(s => ({ ...s, points: [] })), []);
        render();
      },
      destroy() {
        stopped = true;
        if (observer) observer.disconnect();
        else if (host && typeof host.removeEventListener === 'function') host.removeEventListener('resize', resize);
      }
    };
  }

  StudyLab.register('spectrum-estimation', function mount(root, ctx) {
    const model = ctx.model;
    const doc = root.ownerDocument || document;
    const make = (tag, parent, className) => {
      const e = doc.createElement(tag);
      if (className) e.className = className;
      if (parent) parent.appendChild(e);
      return e;
    };
    const output = ((ctx.card && ctx.card.outputs) || []).find(o => o.id === OUTPUT_ID) || {};

    const layout = ctx.layout(root);
    ctx.controls.fromCard(layout.controls);
    // The engine's Defaults button carries no tooltip; give it the default's description
    if (layout.controls && typeof layout.controls.querySelectorAll === 'function') {
      for (const button of layout.controls.querySelectorAll('.presets button')) {
        if (button.textContent === 'Defaults') button.title = DEFAULT_SHOWS;
      }
    }

    // The band's rectangles, at the frame's full height, inserted at the start of the clip group
    function shade(markup, size, options, intervals) {
      const [x0, x1] = options.x.domain, X = x => size.left + size.plotWidth * (x - x0) / (x1 - x0), top = size.bottom - size.plotHeight;
      const rects = intervals.map(([lo, hi]) => {
        const a = X(Math.max(lo, x0)), b = X(Math.min(hi, x1));
        return `<rect data-region="filter-band" x="${a}" y="${top}" width="${b - a}" height="${size.plotHeight}" fill="var(--muted)" fill-opacity="${SHADE_OPACITY}" stroke="none"/>`;
      }).join('');
      return markup.replace(/(<g clip-path="url\(#[^)]*\)">)/, `$1${rects}`);
    }

    const charts = {}, options = {}, cells = {};
    let bands = { 'two-sided': [], 'single-sided': [] };
    for (const v of VIEWS) {
      const cell = make('div', layout.plots, 'lab-plot-cell');
      Object.assign(cell.style, { minWidth: '0', display: v.single ? 'none' : '' });
      cells[v.id] = cell;
      options[v.id] = {
        title: output.title || '',
        x: { label: v.x, domain: model[v.frame].slice() },
        y: { label: v.y, domain: model.LOG_FRAME.slice() },
        legend: true
      };
      charts[v.id] = tickedPlot(ctx, cell, options[v.id], `${ctx.id}-${v.id}`,
        (markup, size) => setTitle(opened(cased(unclipped(minusTicks(logTicks(shade(markup, size, options[v.id], bands[v.id]), model.LOG_TICKS)), ['estimate', OFF_FRAME_ID, 'expected', 'true-density']), ['expected', 'true-density']), OFF_FRAME_ID), v.y));
      if (charts[v.id].svg && charts[v.id].svg.setAttribute) {
        charts[v.id].svg.setAttribute('data-output', OUTPUT_ID);
        charts[v.id].svg.setAttribute('data-view', v.id);
      }
    }

    // The series of the plot, in the engine's drawing order (the band, the curves and the markers; the decoration then
    // moves the markers and the curves after the clip group) and in the legend's order
    function series(r) {
      const P = r.plot;
      const s = {
        estimate: { id: 'estimate', label: 'estimate', role: 'primary', kind: 'scatter', width: 1, points: P.estimate },
        expected: { id: 'expected', label: 'expected', role: 'secondary', kind: 'line', width: 2, points: P.expected },
        'true-density': { id: 'true-density', label: 'true density', role: 'reference', kind: 'line', width: 2, dash: DASH, points: P.trueDensity },
        'filter-band': { id: 'filter-band', label: 'filter band', role: 'reference', kind: 'area', width: 1, points: [] },
        [OFF_FRAME_ID]: { id: OFF_FRAME_ID, label: 'estimate outside the frame', role: 'primary', kind: 'scatter', width: 1, points: P.offFrame.map(q => [q[0], q[1]]) }
      };
      return {
        drawn: [s['filter-band'], s['true-density'], s.expected, s.estimate, s[OFF_FRAME_ID]],
        legend: LEGEND.map(([id]) => s[id])
      };
    }
    // Each legend swatch shows its mark
    function swatches(legend) {
      if (!legend || !legend.children) return;
      LEGEND.forEach(([, , style], i) => {
        const item = legend.children[i], swatch = item && item.firstChild;
        if (swatch && swatch.style) Object.assign(swatch.style, { display: 'inline-block', flexShrink: '0', boxSizing: 'border-box' }, style);
      });
    }

    let destroyed = false, last = null, shown = null;
    function draw() {
      if (destroyed) return;
      const r = model.compute(ctx.state.all());
      last = r;
      const view = r.params.EE ? 'single-sided' : 'two-sided';
      bands = { ...bands, [view]: r.plot.band };
      if (shown !== view) {
        for (const v of VIEWS) cells[v.id].style.display = v.id === view ? '' : 'none';
        shown = view;
      }
      charts[view].update(series(r));
      swatches(charts[view].legend);
      ctx.readouts(layout.readouts, r.readouts);
    }

    // Redraws on every state change, which the engine's controls send on each input event, without debouncing
    const unsubscribe = ctx.state.onChange(draw);
    draw();
    return {
      destroy() {
        destroyed = true;
        unsubscribe();
        for (const v of VIEWS) charts[v.id].destroy();
        last = null;
      },
      // For the checks: the plots, their options and cells, the legend and the last update
      charts, options, cells, VIEWS, LEGEND, DEFAULT_SHOWS, OPEN_RADIUS, CASING,
      get shown() { return shown; },
      get last() { return last; }
    };
  });
})();

}).call(window);
