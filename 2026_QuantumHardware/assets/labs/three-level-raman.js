/* three-level-raman: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['three-level-raman'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // Module 12's lab: a Lambda system
  // |a>, |m>, |b> driven by a pump on a <-> m and a signal on m <-> b, in the frame of the two
  // fields under the rotating wave approximation (equation 12.6):
  //   H/hbar = -(Delta + i gamma_m/2)|m><m| - delta|b><b| + (Omega_p/2)(|m><a| + |a><m|)
  //            + (Omega_s/2)(|m><b| + |b><m|),
  // with Delta = omega_p - omega_ma and delta = omega_p - omega_s - omega_ba, drive minus transition.
  // Frequencies are entered as Omega/2pi in MHz and multiplied by 2pi here; times in microseconds,
  // so H/hbar is in rad/us. The fields switch on at t = 0 with the atom in |a>.
  // Exact evolution: c(t_k) = U(dt)^k c(0), U(dt) = exp(-i H dt / hbar) by scaling and squaring of
  // the Taylor series (exact for constant fields; the steps only sample the curve).
  // Effective model: the 2 by 2 matrix of equation 12.7 with Delta~ = Delta + i gamma_m/2, in a
  // bounded eigenvalue form; equation 12.8 (real Delta) for the four frequency readouts.
  // Pure arithmetic: no DOM, no storage, no randomness.

  const PI = Math.PI;
  const TAU = 2 * PI;
  const MINUS = '−';
  const IDS = Object.freeze(['fp', 'fs', 'delta-one', 'delta-two', 't', 'gamma']);
  const RANGES = Object.freeze({
    fp: Object.freeze([0, 20]), fs: Object.freeze([0, 20]),
    'delta-one': Object.freeze([-200, 200]), 'delta-two': Object.freeze([-1.5, 1.5]),
    t: Object.freeze([0.1, 5]), gamma: Object.freeze([0, 10])
  });
  const DEFAULTS = Object.freeze({ fp: 10, fs: 10, 'delta-one': -100, 'delta-two': 0, t: 2.5, gamma: 0 });

  // Fixed frames: nothing rescales while a control moves
  const TIME_AXIS = Object.freeze([0, 5]);
  const POPULATION_AXIS = Object.freeze([0, 1]);
  const INTERMEDIATE_AXIS = Object.freeze([0, 0.05]);
  const SCAN_AXIS = Object.freeze([-1.5, 1.5]);
  const SCAN_VALUE_AXIS = Object.freeze([0, 1]);

  // Sampling rules
  const MIN_STEPS = 4000;          // panels 1 and 2: N = max(4000, ceil(32 T f_max))
  const STEPS_PER_PERIOD = 32;
  const SCAN_POINTS = 151;         // delta/2pi from -1.5 to 1.5 MHz in steps of 0.02
  const SCAN_MIN_INTERVALS = 400;  // scan: n = max(400, ceil(8 T f))
  const SCAN_PER_PERIOD = 8;
  const MAX_BINS = 3000;           // drawn series: at most 3000 bins, each by its extremes
  const DEGENERATE = 1e-14;        // |lambda_1 - lambda_2| below this: the linear form
  const FAR = 0.2;                 // notes (a) and (b): r <= 0.2 far, 0.2 < r < 1 moderate
  const PM_LIMIT = INTERMEDIATE_AXIS[1];
  const ADIABATIC_LIMIT = 1;       // pm-adiabatic above 1 lies outside its validity: "n/a" and note (i)
  const PM_BANDS = 240;            // panel 2: the ringing of P_m drawn as a band of at most 240 bins
  const RESONANCE_TOLERANCE = 0.005;  // MHz, half the step of delta: "on Raman resonance" needs the mismatch below it
  const RESONANCE_FRACTION = 0.1;     // and below a tenth of |Omega_eff|, so the largest transfer exceeds 100/101 (round 2)

  const SCAN_DELTAS = Object.freeze(Array.from({ length: SCAN_POINTS }, (_, j) => (j - 75) / 50));

  const NOTES = Object.freeze({
    a: 'The intermediate level stays nearly empty at this detuning. A small difference in oscillation frequency can still separate the transfer curves over a long pulse.',
    b: 'Moderately detuned: the effective model is approximate; compare the solid and dashed curves.',
    c: 'The one-photon detuning is not large against the fields, the two-photon detuning and the decay: the elimination of the intermediate level does not apply.',
    d: 'The intermediate level is resonant: its elimination does not apply, and only the exact curves are drawn.',
    e: 'A field is off: there is no Raman coupling, and $|b\\rangle$ stays empty.',
    f: 'The population of $m$ leaves the plotted range and is clipped; the readout gives its largest value.',
    g: 'The intermediate level decays: the lost population left through $|m\\rangle$. Away from one-photon resonance, the dashed curves include this decay and the first four readouts use the real $\\Delta$. At one-photon resonance those curves are hidden and the four readouts show n/a.',
    h: 'The lossless effective model gives incomplete transfer here. When the Raman coupling is nonzero, the frequency mismatch is at least half the magnitude of the effective Rabi frequency.',
    i: 'The adiabatic estimate of $P_m$ exceeds 1: it holds only for $|\\Delta|\\gg\\Omega_p,\\Omega_s$, and its readout shows n/a.'
  });

  // Readouts in display order: [id, label, key, decimals, units]
  const READOUTS = Object.freeze([
    ['omega-eff', 'Effective Rabi frequency $\\Omega_{\\mathrm{eff}}/2\\pi$, real $\\Delta$', 'omegaEff', 3, 'MHz'],
    ['shift-a', 'Light shift of $a$, $s_a/2\\pi$, real $\\Delta$', 'shiftA', 3, 'MHz'],
    ['shift-b', 'Light shift of $b$, $s_b/2\\pi$, real $\\Delta$', 'shiftB', 3, 'MHz'],
    ['raman-resonance', 'Raman resonance $(s_b-s_a)/2\\pi$, real $\\Delta$', 'ramanResonance', 3, 'MHz'],
    ['pm-max', 'Largest population of $m$', 'pmMax', 4, null],
    ['pm-adiabatic', 'Largest adiabatic estimate of $P_m$', 'pmAdiabatic', 4, null],
    ['pb-exact', '$P_b$ at $T$, exact', 'pbExact', 3, null],
    ['pb-effective', '$P_b$ at $T$, effective', 'pbEffective', 3, null],
    ['max-difference', 'Largest difference of $P_b$ on $[0,T]$', 'maxDifference', 3, null],
    ['lost', 'Population lost by decay', 'lost', 3, null]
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
  // The model's own names, all divided by 2pi (MHz) and T in microseconds; not clamped
  function internal(p) {
    return { fp: p.fp, fs: p.fs, D: p['delta-one'], d: p['delta-two'], T: p.t, g: p.gamma };
  }

  // ---------------------------------------------------------------------------
  // Complex 3 by 3 matrices: row-major Float64Array(9) pairs {re, im}
  // ---------------------------------------------------------------------------

  // H/hbar of equation 12.6 in rad/us (Omega/2 = pi f, gamma_m/2 = pi g)
  function hamiltonian(q) {
    const re = new Float64Array(9), im = new Float64Array(9);
    const half = PI * q.fp, sig = PI * q.fs;
    re[1] = half; re[3] = half;
    re[5] = sig; re[7] = sig;
    re[4] = -TAU * q.D; im[4] = -PI * q.g;
    re[8] = -TAU * q.d;
    return { re, im };
  }
  function multiply3(A, B) {
    const re = new Float64Array(9), im = new Float64Array(9);
    for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) {
      let sr = 0, si = 0;
      for (let l = 0; l < 3; l++) {
        const ar = A.re[3 * i + l], ai = A.im[3 * i + l], br = B.re[3 * l + j], bi = B.im[3 * l + j];
        sr += ar * br - ai * bi; si += ar * bi + ai * br;
      }
      re[3 * i + j] = sr; im[3 * i + j] = si;
    }
    return { re, im };
  }
  // exp(-i H dt) by scaling and squaring of the Taylor series
  function propagator(H, dt) {
    const Are = new Float64Array(9), Aim = new Float64Array(9);
    for (let k = 0; k < 9; k++) { Are[k] = H.im[k] * dt; Aim[k] = -H.re[k] * dt; }
    let norm = 0;
    for (let j = 0; j < 3; j++) {
      let col = 0;
      for (let i = 0; i < 3; i++) col += Math.hypot(Are[3 * i + j], Aim[3 * i + j]);
      norm = Math.max(norm, col);
    }
    let squarings = 0;
    while (norm > 0.25) { norm /= 2; squarings++; }
    const f = 2 ** -squarings;
    const B = { re: Are.map(x => x * f), im: Aim.map(x => x * f) };
    let term = { re: Float64Array.of(1, 0, 0, 0, 1, 0, 0, 0, 1), im: new Float64Array(9) };
    const sum = { re: Float64Array.from(term.re), im: new Float64Array(9) };
    for (let k = 1; k <= 30; k++) {
      term = multiply3(term, B);
      let size = 0;
      for (let l = 0; l < 9; l++) {
        term.re[l] /= k; term.im[l] /= k;
        sum.re[l] += term.re[l]; sum.im[l] += term.im[l];
        size = Math.max(size, Math.abs(term.re[l]), Math.abs(term.im[l]));
      }
      if (size < 1e-18) break;
    }
    let U = sum;
    for (let s = 0; s < squarings; s++) U = multiply3(U, U);
    return U;
  }

  // ---------------------------------------------------------------------------
  // Exact evolution (panels 1 and 2)
  // ---------------------------------------------------------------------------

  function stepCount(q) {
    const fmax = Math.abs(q.D) + 2 * Math.max(q.fp, q.fs) + Math.abs(q.d) + q.g;
    return Math.max(MIN_STEPS, Math.ceil(STEPS_PER_PERIOD * q.T * fmax));
  }

  // Populations at t_k = k T / N, k = 0..N, and the amplitudes at T (all of them on request)
  function evolve(q, { amplitudes = false } = {}) {
    const N = stepCount(q), dt = q.T / N;
    const U = propagator(hamiltonian(q), dt), u = U.re, v = U.im;
    const u0 = u[0], u1 = u[1], u2 = u[2], u3 = u[3], u4 = u[4], u5 = u[5], u6 = u[6], u7 = u[7], u8 = u[8];
    const v0 = v[0], v1 = v[1], v2 = v[2], v3 = v[3], v4 = v[4], v5 = v[5], v6 = v[6], v7 = v[7], v8 = v[8];
    const Pa = new Float64Array(N + 1), Pm = new Float64Array(N + 1), Pb = new Float64Array(N + 1);
    const amp = amplitudes ? new Float64Array(6 * (N + 1)) : null;
    let ar = 1, ai = 0, mr = 0, mi = 0, br = 0, bi = 0;
    Pa[0] = 1;
    if (amp) amp[0] = 1;
    for (let k = 1; k <= N; k++) {
      const nar = u0 * ar - v0 * ai + u1 * mr - v1 * mi + u2 * br - v2 * bi;
      const nai = u0 * ai + v0 * ar + u1 * mi + v1 * mr + u2 * bi + v2 * br;
      const nmr = u3 * ar - v3 * ai + u4 * mr - v4 * mi + u5 * br - v5 * bi;
      const nmi = u3 * ai + v3 * ar + u4 * mi + v4 * mr + u5 * bi + v5 * br;
      const nbr = u6 * ar - v6 * ai + u7 * mr - v7 * mi + u8 * br - v8 * bi;
      const nbi = u6 * ai + v6 * ar + u7 * mi + v7 * mr + u8 * bi + v8 * br;
      ar = nar; ai = nai; mr = nmr; mi = nmi; br = nbr; bi = nbi;
      Pa[k] = ar * ar + ai * ai; Pm[k] = mr * mr + mi * mi; Pb[k] = br * br + bi * bi;
      if (amp) { const o = 6 * k; amp[o] = ar; amp[o + 1] = ai; amp[o + 2] = mr; amp[o + 3] = mi; amp[o + 4] = br; amp[o + 5] = bi; }
    }
    return { N, dt, U, Pa, Pm, Pb, final: [ar, ai, mr, mi, br, bi], amplitudes: amp };
  }

  // ---------------------------------------------------------------------------
  // Effective two-level model (equation 12.7), bounded eigenvalue form
  // ---------------------------------------------------------------------------

  function csqrt(re, im) {
    const r = Math.hypot(re, im);
    if (r === 0) return [0, 0];
    if (re >= 0) { const a = Math.sqrt(0.5 * (r + re)); return [a, im / (2 * a)]; }
    const b = (im < 0 ? -1 : 1) * Math.sqrt(0.5 * (r - re));
    return [im / (2 * b), b];
  }
  // e^{a + ib} - 1 without cancellation for small arguments
  function cexpm1(a, b) {
    const h = Math.sin(0.5 * b);
    return [Math.expm1(a) * Math.cos(b) - 2 * h * h, Math.exp(a) * Math.sin(b)];
  }
  function cdiv(ar, ai, br, bi) {
    const den = br * br + bi * bi;
    return [(ar * br + ai * bi) / den, (ai * br - ar * bi) / den];
  }

  // M = H_eff/hbar in rad/us, its eigenvalues, ordered so that lambda_2 is the less damped one
  // (Im lambda_1 <= Im lambda_2 <= 0, up to rounding); null when Delta~ = 0.
  function effective(q) {
    const Dr = TAU * q.D, Di = PI * q.g;
    if (Dr === 0 && Di === 0) return null;
    const Op = TAU * q.fp, Os = TAU * q.fs;
    const den = 4 * (Dr * Dr + Di * Di), ir = Dr / den, ii = -Di / den;   // 1/(4 Delta~)
    const A = [Op * Op * ir, Op * Op * ii], B = [Op * Os * ir, Op * Os * ii];
    const Dd = [Os * Os * ir - TAU * q.d, Os * Os * ii];
    const hr = 0.5 * (A[0] - Dd[0]), hi = 0.5 * (A[1] - Dd[1]);
    const [sr, si] = csqrt(hr * hr - hi * hi + B[0] * B[0] - B[1] * B[1], 2 * hr * hi + 2 * B[0] * B[1]);
    const tr = 0.5 * (A[0] + Dd[0]), ti = 0.5 * (A[1] + Dd[1]);
    const plus = [tr + sr, ti + si], minus = [tr - sr, ti - si];
    const [lam1, lam2] = plus[1] <= minus[1] ? [plus, minus] : [minus, plus];
    const dl = [lam1[0] - lam2[0], lam1[1] - lam2[1]];
    return {
      A, B, D: Dd, lam1, lam2, dl, Op, Os, delta: [Dr, Di],
      degenerate: Math.hypot(dl[0], dl[1]) < DEGENERATE,
      frequency: Math.abs(dl[0]) / TAU   // |Re(lambda_1 - lambda_2)|/2pi in MHz
    };
  }
  // E(t) = (e^{-i (lambda_1 - lambda_2) t} - 1)/(lambda_1 - lambda_2), or -i t in the degenerate limit
  function effectiveE(e, t) {
    if (e.degenerate) return [0, -t];
    const [x, y] = cexpm1(e.dl[1] * t, -e.dl[0] * t);
    return cdiv(x, y, e.dl[0], e.dl[1]);
  }
  // From |a>: c_b = M_ba e^{-i lambda_2 t} E(t), c_a = e^{-i lambda_2 t} [1 + (M_aa - lambda_2) E(t)],
  // the same as M_ba (e^{-i lambda_1 t} - e^{-i lambda_2 t})/(lambda_1 - lambda_2) and its partner;
  // every factor is bounded for t >= 0.
  function effectiveAt(e, t) {
    const mag = Math.exp(e.lam2[1] * t), ph = -e.lam2[0] * t;
    const pr = mag * Math.cos(ph), pi = mag * Math.sin(ph);
    const [Er, Ei] = effectiveE(e, t);
    const xr = e.B[0] * Er - e.B[1] * Ei, xi = e.B[0] * Ei + e.B[1] * Er;
    const gr = e.A[0] - e.lam2[0], gi = e.A[1] - e.lam2[1];
    const yr = 1 + gr * Er - gi * Ei, yi = gr * Ei + gi * Er;
    return { ar: pr * yr - pi * yi, ai: pr * yi + pi * yr, br: pr * xr - pi * xi, bi: pr * xi + pi * xr };
  }
  // The same amplitudes at t_k = k dt, k = 0..n, by the recursions P_{k+1} = r P_k with
  // r = e^{-i lambda_2 dt} and E_{k+1} = u E_k + E(dt) with u = e^{-i (lambda_1 - lambda_2) dt}
  // (|r| <= 1, |u| <= 1); visit(k, ar, ai, br, bi) for each sample.
  function effectiveSeries(e, dt, n, visit) {
    const mag = Math.exp(e.lam2[1] * dt), ph = -e.lam2[0] * dt;
    const rr = mag * Math.cos(ph), ri = mag * Math.sin(ph);
    const umag = Math.exp(e.dl[1] * dt), uph = -e.dl[0] * dt;
    const ur = e.degenerate ? 1 : umag * Math.cos(uph), ui = e.degenerate ? 0 : umag * Math.sin(uph);
    const [E1r, E1i] = effectiveE(e, dt);
    const Br = e.B[0], Bi = e.B[1], gr = e.A[0] - e.lam2[0], gi = e.A[1] - e.lam2[1];
    let pr = 1, pi = 0, Er = 0, Ei = 0;
    for (let k = 0; k <= n; k++) {
      const xr = Br * Er - Bi * Ei, xi = Br * Ei + Bi * Er;
      const yr = 1 + gr * Er - gi * Ei, yi = gr * Ei + gi * Er;
      visit(k, pr * yr - pi * yi, pr * yi + pi * yr, pr * xr - pi * xi, pr * xi + pi * xr);
      const npr = pr * rr - pi * ri, npi = pr * ri + pi * rr;
      const nEr = ur * Er - ui * Ei + E1r, nEi = ur * Ei + ui * Er + E1i;
      pr = npr; pi = npi; Er = nEr; Ei = nEi;
    }
  }

  // Equation 12.8 with the real Delta, in MHz (frequencies divided by 2pi); null at Delta = 0
  function ramanRabi(q) {
    if (q.D === 0) return null;
    const omegaEff = q.fp * q.fs / (2 * q.D), shiftA = q.fp * q.fp / (4 * q.D), shiftB = q.fs * q.fs / (4 * q.D);
    return { omegaEff, shiftA, shiftB, ramanResonance: (q.fs * q.fs - q.fp * q.fp) / (4 * q.D) };
  }

  // ---------------------------------------------------------------------------
  // The two-photon scan (panel 3)
  // ---------------------------------------------------------------------------

  // f'_max = |Delta| + Omega_p + Omega_s + |delta| + gamma_m (all /2pi, MHz), Gershgorin's bound on
  // the frequencies of equation 12.6
  function gershgorin(q) { return Math.abs(q.D) + q.fp + q.fs + Math.abs(q.d) + q.g; }
  function scanIntervals(q, e = effective(q)) {
    const f = Math.max(gershgorin(q), e ? e.frequency : 0);
    return Math.max(SCAN_MIN_INTERVALS, Math.ceil(SCAN_PER_PERIOD * q.T * f));
  }
  // The largest exact P_b on n equal intervals of [0, T], both endpoints included
  function exactLargestPb(q, n) {
    const U = propagator(hamiltonian(q), q.T / n), u = U.re, v = U.im;
    const u0 = u[0], u1 = u[1], u2 = u[2], u3 = u[3], u4 = u[4], u5 = u[5], u6 = u[6], u7 = u[7], u8 = u[8];
    const v0 = v[0], v1 = v[1], v2 = v[2], v3 = v[3], v4 = v[4], v5 = v[5], v6 = v[6], v7 = v[7], v8 = v[8];
    let ar = 1, ai = 0, mr = 0, mi = 0, br = 0, bi = 0, best = 0;
    for (let k = 1; k <= n; k++) {
      const nar = u0 * ar - v0 * ai + u1 * mr - v1 * mi + u2 * br - v2 * bi;
      const nai = u0 * ai + v0 * ar + u1 * mi + v1 * mr + u2 * bi + v2 * br;
      const nmr = u3 * ar - v3 * ai + u4 * mr - v4 * mi + u5 * br - v5 * bi;
      const nmi = u3 * ai + v3 * ar + u4 * mi + v4 * mr + u5 * bi + v5 * br;
      const nbr = u6 * ar - v6 * ai + u7 * mr - v7 * mi + u8 * br - v8 * bi;
      const nbi = u6 * ai + v6 * ar + u7 * mi + v7 * mr + u8 * bi + v8 * br;
      ar = nar; ai = nai; mr = nmr; mi = nmi; br = nbr; bi = nbi;
      const pb = br * br + bi * bi;
      if (pb > best) best = pb;
    }
    return best;
  }
  // The lossless effective model's largest P_b on [0, T], analytically: (Omega_eff^2/W^2) when
  // W T >= pi, (Omega_eff^2/W^2) sin^2(W T/2) otherwise, 0 when Omega_eff = 0 (W = 0 included)
  function losslessLargestPb(q) {
    const rr = ramanRabi(q);
    if (!rr || rr.omegaEff === 0) return 0;
    const x = q.d - rr.ramanResonance, o2 = rr.omegaEff * rr.omegaEff, w2 = o2 + x * x;
    const W = TAU * Math.sqrt(w2), ratio = o2 / w2;
    if (W * q.T >= PI) return ratio;
    const s = Math.sin(0.5 * W * q.T);
    return ratio * s * s;
  }
  // The lossy effective model's largest P_b on the same n intervals: effectiveSeries's recursion,
  // written out for speed (c_b = M_ba P_k E_k)
  function lossyLargestPb(e, T, n) {
    const dt = T / n;
    const mag = Math.exp(e.lam2[1] * dt), ph = -e.lam2[0] * dt;
    const rr = mag * Math.cos(ph), ri = mag * Math.sin(ph);
    const umag = Math.exp(e.dl[1] * dt), uph = -e.dl[0] * dt;
    const ur = e.degenerate ? 1 : umag * Math.cos(uph), ui = e.degenerate ? 0 : umag * Math.sin(uph);
    const [E1r, E1i] = effectiveE(e, dt);
    const B2 = e.B[0] * e.B[0] + e.B[1] * e.B[1];
    let pr = 1, pi = 0, Er = 0, Ei = 0, best = 0;
    for (let k = 1; k <= n; k++) {
      const npr = pr * rr - pi * ri, npi = pr * ri + pi * rr;
      const nEr = ur * Er - ui * Ei + E1r, nEi = ur * Ei + ui * Er + E1i;
      pr = npr; pi = npi; Er = nEr; Ei = nEi;
      const pb = B2 * (pr * pr + pi * pi) * (Er * Er + Ei * Ei);
      if (pb > best) best = pb;
    }
    return best;
  }
  // One scan point: exact and effective values and the number of intervals
  function scanPoint(q) {
    const e = effective(q), n = scanIntervals(q, e);
    const exact = exactLargestPb(q, n);
    let eff = null;
    if (q.D !== 0) eff = q.g === 0 ? losslessLargestPb(q) : lossyLargestPb(e, q.T, n);
    return { exact, effective: eff, intervals: n };
  }
  // The scan depends on every control except delta (key below)
  function scanKey(p) { return [p.fp, p.fs, p['delta-one'], p.t, p.gamma].join('|'); }
  function twoPhotonScan(p, { mult = 1 } = {}) {
    const base = internal(p);
    const exact = new Float64Array(SCAN_POINTS), eff = base.D !== 0 ? new Float64Array(SCAN_POINTS) : null;
    const intervals = new Int32Array(SCAN_POINTS);
    for (let j = 0; j < SCAN_POINTS; j++) {
      const q = { ...base, d: SCAN_DELTAS[j] };
      if (mult === 1) {
        const r = scanPoint(q);
        exact[j] = r.exact; if (eff) eff[j] = r.effective; intervals[j] = r.intervals;
      } else {
        // a finer scan for the checks: mult times the intervals of the rule
        const e = effective(q), n = mult * scanIntervals(q, e);
        exact[j] = exactLargestPb(q, n);
        if (eff) eff[j] = q.g === 0 ? losslessLargestPb(q) : lossyLargestPb(e, q.T, n);
        intervals[j] = n;
      }
    }
    let total = 0;
    for (const n of intervals) total += n;
    return { key: scanKey(p), deltas: SCAN_DELTAS, exact, effective: eff, intervals, total };
  }

  // ---------------------------------------------------------------------------
  // Drawing: min-max decimation into at most 3000 bins of consecutive samples
  // ---------------------------------------------------------------------------

  // values[i] at t_i = i T / N, i = 0..N; each bin gives its smallest and largest sample in time
  // order (one point when they coincide); the first and the last samples are always kept.
  function decimate(values, T, N, bins = MAX_BINS) {
    const n = values.length, B = Math.min(bins, n), out = [];
    const time = i => (i === N ? T : i * T / N);
    for (let b = 0; b < B; b++) {
      const i0 = Math.floor(b * n / B), i1 = Math.floor((b + 1) * n / B);
      let lo = i0, hi = i0;
      for (let i = i0 + 1; i < i1; i++) { if (values[i] < values[lo]) lo = i; if (values[i] > values[hi]) hi = i; }
      const first = Math.min(lo, hi), second = Math.max(lo, hi);
      if (b === 0 && first !== 0) out.push([0, values[0]]);
      out.push([time(first), values[first]]);
      if (second !== first) out.push([time(second), values[second]]);
      if (b === B - 1 && second !== n - 1) out.push([T, values[n - 1]]);
    }
    return out;
  }

  // The ringing of P_m as a band (deep review of 2026-12-04): the samples are cut into at most `bins`
  // bins of consecutive samples, bin b holding samples i0..i1 with i0 = floor(b N / B) and
  // i1 = floor((b + 1) N / B); each bin gives its largest and smallest sample at the bin's middle time.
  // The outline runs from (0, values[0]) along the upper edge to (T, values[N]) and back along the
  // lower edge to (0, values[0]), one closed area whose fill shows the range of the ringing.
  function band(values, T, N, bins = PM_BANDS) {
    const B = Math.max(1, Math.min(bins, N)), upper = [], lower = [];
    for (let b = 0; b < B; b++) {
      const i0 = Math.floor(b * N / B), i1 = Math.floor((b + 1) * N / B);
      let lo = values[i0], hi = values[i0];
      for (let i = i0 + 1; i <= i1; i++) { if (values[i] < lo) lo = values[i]; if (values[i] > hi) hi = values[i]; }
      const t = 0.5 * (i0 + i1) * T / N;
      upper.push([t, hi]); lower.push([t, lo]);
    }
    return [[0, values[0]], ...upper, [T, values[N]], ...lower.reverse(), [0, values[0]]];
  }

  // ---------------------------------------------------------------------------
  // The level drawing (deep review of 2026-12-04): pure geometry in MHz, energies divided by h
  // ---------------------------------------------------------------------------

  // A tick step of 1, 2 or 5 times a power of ten, the smallest not below x
  function niceStep(x) {
    const k = Math.floor(Math.log10(x)), base = 10 ** k;
    for (const m of [1, 2, 5, 10]) if (m * base >= x * (1 - 1e-12)) return m * base;
    return 10 * base;
  }
  // The diagonal of equation 12.6 at the controls (a at 0, m at -Delta, b at -delta, m broadened by
  // gamma_m/2) with the two couplings; and the lower pair zoomed: bare levels a at 0 and b at -delta,
  // light-shifted levels a at s_a and b at s_b - delta (equation 12.8, real Delta), their mismatch
  // delta - (s_b - s_a) and the effective Rabi frequency. The zoomed axis spans every drawn level with
  // a margin of a fifth of their spread (at least 0.5 MHz) on each side, in whole tick steps of about a
  // third of the spread. resonance (reviewer rounds 1 and 2 of 2026-12-04): null at Delta = 0; 'uncoupled'
  // when Omega_eff = 0; 'on' when the mismatch is below RESONANCE_TOLERANCE (delta at s_b - s_a to the step
  // of its control) and below RESONANCE_FRACTION of |Omega_eff| (the lossless transfer Omega_eff^2/W^2 above
  // 100/101), so that a weak coupling narrower than the control's step is never called on; 'near' when it
  // is below half of |Omega_eff| (transfer above 0.8); 'off' otherwise. On or near holds exactly when note h
  // is absent, since 'on' implies the bound of 'near'. valid
  // (browser check of 2026-12-04): the elimination applies, max(Omega_p, Omega_s, |delta|, gamma_m) < |Delta|,
  // the complement of notes c and d; where it fails the view mutes the shifted levels.
  // labels: the numbers the drawing prints, at most two decimals, U+2212 for a minus, no negative zero; a
  // value that rounds to zero there but is not zero (beyond 1e-9 of rounding noise; the controls' steps keep
  // every real one above 1e-5) prints with two significant figures, so a weak coupling or mismatch is never
  // shown as 0 (reviewer round 2).
  function levels(q) {
    const rr = ramanRabi(q);
    const full = { a: 0, m: -q.D, b: -q.d, halfWidth: q.g / 2, pump: q.fp, signal: q.fs, gap: -q.D };
    const zoom = {
      bareA: 0, bareB: -q.d,
      shiftedA: rr ? rr.shiftA : null, shiftedB: rr ? rr.shiftB - q.d : null,
      shiftA: rr ? rr.shiftA : null, shiftB: rr ? rr.shiftB : null,
      mismatch: rr ? q.d - rr.ramanResonance : null, omegaEff: rr ? rr.omegaEff : null,
      resonance: !rr ? null : rr.omegaEff === 0 ? 'uncoupled'
        : Math.abs(q.d - rr.ramanResonance) < Math.min(RESONANCE_TOLERANCE, RESONANCE_FRACTION * Math.abs(rr.omegaEff)) ? 'on'
        : Math.abs(q.d - rr.ramanResonance) < Math.abs(rr.omegaEff) / 2 ? 'near' : 'off',
      valid: q.D !== 0 && Math.max(q.fp, q.fs, Math.abs(q.d), q.g) < Math.abs(q.D)
    };
    const drawn = [zoom.bareA, zoom.bareB, ...(rr ? [zoom.shiftedA, zoom.shiftedB] : [])];
    const lo0 = Math.min(...drawn), hi0 = Math.max(...drawn), spread = Math.max(hi0 - lo0, 0.5);
    const step = niceStep(spread / 3);
    const lo = Math.floor((lo0 - spread / 5) / step + 1e-9) * step, hi = Math.ceil((hi0 + spread / 5) / step - 1e-9) * step;
    const ticks = [];
    for (let k = Math.round(lo / step); k <= Math.round(hi / step); k++) ticks.push(Number((k * step).toPrecision(12)));
    zoom.axis = { lo: ticks[0], hi: ticks[ticks.length - 1], step, ticks };
    const label = v => (v === null ? null
      : round2(v) === 0 && Math.abs(v) > 1e-9 ? (v < 0 ? MINUS : '') + String(Number(Math.abs(v).toPrecision(2)))
      : (round2(v) < 0 ? MINUS : '') + mag2(v));
    const labels = {
      gap: label(full.gap), signalDetuning: label(q.D - q.d), pump: label(q.fp), signal: label(q.fs), decay: label(q.g),
      bareB: label(zoom.bareB), shiftA: label(zoom.shiftA), shiftB: label(zoom.shiftB),
      omegaEff: rr ? label(Math.abs(rr.omegaEff)) : null, mismatch: label(zoom.mismatch), ticks: ticks.map(label)
    };
    return { full, zoom, labels };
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
  // The adiabatic estimate above 1 is outside its validity and prints "n/a" (the m11 lab's rule for
  // undefined readouts); note (i) says why
  const shown = (key, value) => (key === 'pmAdiabatic' && value > ADIABATIC_LIMIT ? null : value);
  function readouts(values) {
    return READOUTS.map(([id, label, key, digits, units]) => {
      const item = { id, label, value: formatFixed(shown(key, values[key]), digits) };
      if (units && item.value !== 'n/a') item.units = units;
      return item;
    });
  }

  // Each note is true of the displayed state, with r = max(Omega_p, Omega_s, |delta|, gamma_m)/|Delta|
  function notes(q, values) {
    const out = [];
    if (q.D !== 0) {
      const r = Math.max(q.fp, q.fs, Math.abs(q.d), q.g) / Math.abs(q.D);
      if (r <= FAR) out.push('a');
      else if (r < 1) out.push('b');
      else if (q.fp > 0) out.push('c');
    } else out.push('d');
    if (q.fp === 0 || q.fs === 0) out.push('e');
    if (values.pmMax > PM_LIMIT) out.push('f');
    if (q.g > 0) out.push('g');
    if (q.D !== 0 && Math.abs(q.d - values.ramanResonance) >= Math.abs(values.omegaEff) / 2) out.push('h');
    if (q.D !== 0 && values.pmAdiabatic > ADIABATIC_LIMIT) out.push('i');
    return out;
  }

  // At most two decimals, no trailing zeros, no negative zero
  const round2 = v => Math.round(v * 100) / 100;
  const mag2 = v => String(Math.abs(round2(v)));
  // The terms of H/2pi hbar with the current values in MHz; zero terms omitted, signs at the joins
  function hamiltonianTex(q) {
    const terms = [];
    const R = round2(-q.D), I = round2(-0.5 * q.g);
    const mm = '|m\\rangle\\langle m|';
    if (I === 0 && R !== 0) terms.push([R < 0, `${mag2(R)}\\,${mm}`]);
    else if (R === 0 && I !== 0) terms.push([true, `${mag2(I)}\\,i\\,${mm}`]);
    else if (R !== 0 && I !== 0) terms.push([false, `(${R < 0 ? '-' : ''}${mag2(R)}-${mag2(I)}\\,i)\\,${mm}`]);
    const Bd = round2(-q.d);
    if (Bd !== 0) terms.push([Bd < 0, `${mag2(Bd)}\\,|b\\rangle\\langle b|`]);
    const P = round2(0.5 * q.fp), S = round2(0.5 * q.fs);
    if (P !== 0) terms.push([false, `${mag2(P)}\\,(|m\\rangle\\langle a|+|a\\rangle\\langle m|)`]);
    if (S !== 0) terms.push([false, `${mag2(S)}\\,(|m\\rangle\\langle b|+|b\\rangle\\langle m|)`]);
    if (!terms.length) return '0';
    return terms.map(([negative, body], k) => (negative ? '-' : k ? '+' : '') + body).join('') + '\\ \\mathrm{MHz}';
  }
  function definition(q) {
    return {
      title: 'The Hamiltonian, the start and the duration',
      tex: `\\begin{gathered}\\hat H/2\\pi\\hbar=${hamiltonianTex(q)}\\\\\\mathbf c(0)=|a\\rangle,\\qquad T=${mag2(q.T)}\\ \\mu\\mathrm{s}\\end{gathered}`
    };
  }

  // ---------------------------------------------------------------------------
  // One update
  // ---------------------------------------------------------------------------

  // Everything but the scan, for unclamped internal parameters q
  function simulate(q, { amplitudes = false } = {}) {
    const ev = evolve(q, { amplitudes });
    const { N, Pa, Pm, Pb } = ev;
    const rr = ramanRabi(q);
    const e = q.D !== 0 ? effective(q) : null;
    let pbEff = null, pmAd = null, maxDifference = null, pmAdiabatic = null, effFinal = null;
    if (e) {
      pbEff = new Float64Array(N + 1); pmAd = new Float64Array(N + 1);
      const scale = 4 * (e.delta[0] * e.delta[0] + e.delta[1] * e.delta[1]);
      let worst = 0, adMax = 0;
      effectiveSeries(e, ev.dt, N, (k, ar, ai, br, bi) => {
        const pb = br * br + bi * bi;
        pbEff[k] = pb;
        const cr = e.Op * ar + e.Os * br, ci = e.Op * ai + e.Os * bi, ad = (cr * cr + ci * ci) / scale;
        pmAd[k] = ad;
        if (ad > adMax) adMax = ad;
        const diff = Math.abs(Pb[k] - pb);
        if (diff > worst) worst = diff;
        if (k === N) effFinal = [ar, ai, br, bi];
      });
      maxDifference = worst; pmAdiabatic = adMax;
    }
    let pmMax = 0;
    for (let k = 0; k <= N; k++) if (Pm[k] > pmMax) pmMax = Pm[k];
    const values = {
      omegaEff: rr ? rr.omegaEff : null, shiftA: rr ? rr.shiftA : null, shiftB: rr ? rr.shiftB : null,
      ramanResonance: rr ? rr.ramanResonance : null,
      pmMax, pmAdiabatic, pbExact: Pb[N], pbEffective: pbEff ? pbEff[N] : null, maxDifference,
      lost: 1 - (Pa[N] + Pm[N] + Pb[N]),
      paExact: Pa[N], pmExact: Pm[N],
      lostEffective: effFinal ? 1 - (effFinal[0] ** 2 + effFinal[1] ** 2 + effFinal[2] ** 2 + effFinal[3] ** 2) : null
    };
    return { q, evolution: ev, effective: e, pbEff, pmAd, values, effectiveFinal: effFinal };
  }

  function assemble(p, scan) {
    const q = internal(p), sim = simulate(q), { N, Pa, Pm, Pb } = sim.evolution, T = q.T;
    const values = sim.values;
    const marker = (x, lo, hi) => [[x, lo], [x, hi]];
    const inScan = x => x !== null && x >= SCAN_AXIS[0] && x <= SCAN_AXIS[1];
    const plots = {
      populations: {
        pa: decimate(Pa, T, N), pb: decimate(Pb, T, N), pbEffective: sim.pbEff ? decimate(sim.pbEff, T, N) : null,
        duration: marker(T, POPULATION_AXIS[0], POPULATION_AXIS[1])
      },
      intermediate: { pm: decimate(Pm, T, N), band: band(Pm, T, N), adiabatic: sim.pmAd ? decimate(sim.pmAd, T, N) : null },
      scan: {
        exact: Array.from(scan.deltas, (d, j) => [d, scan.exact[j]]),
        effective: scan.effective ? Array.from(scan.deltas, (d, j) => [d, scan.effective[j]]) : null,
        current: marker(q.d, SCAN_VALUE_AXIS[0], SCAN_VALUE_AXIS[1]),
        resonance: inScan(values.ramanResonance) ? marker(values.ramanResonance, SCAN_VALUE_AXIS[0], SCAN_VALUE_AXIS[1]) : null
      }
    };
    const noteIds = notes(q, values);
    return {
      params: p, steps: N, dt: sim.evolution.dt, values, scan, plots,
      readouts: readouts(values), notes: noteIds, note: noteIds.map(id => NOTES[id]).join(' '),
      definition: definition(q), levels: levels(q),
      axes: { time: TIME_AXIS, population: POPULATION_AXIS, intermediate: INTERMEDIATE_AXIS, scan: SCAN_AXIS, scanValue: SCAN_VALUE_AXIS }
    };
  }

  // A fresh update: the scan is recomputed every time
  function compute(params = {}) {
    const p = parameters(params);
    return assemble(p, twoPhotonScan(p));
  }
  // A view's session: the scan is cached and recomputed only when a control other than delta changes
  function createSession() {
    let key = null, scan = null, scans = 0;
    return {
      compute(params = {}) {
        const p = parameters(params), k = scanKey(p);
        if (k !== key) { scan = twoPhotonScan(p); key = k; scans++; }
        return assemble(p, scan);
      },
      get scans() { return scans; }
    };
  }

  return {
    PI, TAU, MINUS, IDS, RANGES, DEFAULTS, TIME_AXIS, POPULATION_AXIS, INTERMEDIATE_AXIS, SCAN_AXIS, SCAN_VALUE_AXIS,
    MIN_STEPS, STEPS_PER_PERIOD, SCAN_POINTS, SCAN_MIN_INTERVALS, SCAN_PER_PERIOD, MAX_BINS, DEGENERATE, FAR, PM_LIMIT, ADIABATIC_LIMIT, PM_BANDS, RESONANCE_TOLERANCE, RESONANCE_FRACTION,
    SCAN_DELTAS, NOTES, READOUTS, READOUT_LABELS,
    parameters, internal, hamiltonian, multiply3, propagator, stepCount, evolve,
    csqrt, cexpm1, effective, effectiveE, effectiveAt, effectiveSeries, ramanRabi,
    gershgorin, scanIntervals, exactLargestPb, losslessLargestPb, lossyLargestPb, scanPoint, scanKey, twoPhotonScan,
    decimate, band, niceStep, levels, formatFixed, readouts, notes, hamiltonianTex, definition, simulate, assemble, compute, createSession
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // Roles and line styles: panel 1, the exact P_a plot-input dash-dot 8 3 2 3 (a pattern no
  // other series of the panel uses), the exact P_b plot-primary solid 2 px, the effective P_b
  // plot-secondary dashed 6 4 (the second color, drawn over the solid one, as Module 6's lab
  // rwa-two-level draws its approximation), the marker at T plot-reference dotted 2 3; panel 2,
  // the exact P_m plot-accent, the adiabatic estimate plot-secondary, drawn over the P_m trace so
  // that it reads inside the ringing band (since the deep review of 2026-12-04 the exact P_m is an
  // area series, the range of each bin, 1.5 px, and the estimate is dashed 6 4 at 2.5 px on top,
  // because a min-max trace of the fast ringing filled the panel); panel 3, the exact scan plot-primary
  // solid, the effective scan plot-secondary dashed (drawn over it), the current delta
  // plot-accent thin solid, the Raman resonance plot-bound long dashes 12 5. Each
  // legend label names its line style. The three plots are made once with fixed domains and only
  // updated, so nothing rescales while a control is dragged; the SDK clips every series at the
  // plot area. The scan is cached by the model's session and recomputed only when a control other
  // than the two-photon detuning changes.
  const DASH_DOT = '8 3 2 3';
  const DASHED = '6 4';
  const DOTTED = '2 3';
  const LONG_DASHES = '12 5';
  const TIME_LABEL = 't (μs)';
  const SVG_NS = 'http://www.w3.org/2000/svg';
  const FONT = 14;  // 12.5 px at the 0.89 scale of a 302 px cell (browser check of 2026-12-04)

  // ---------------------------------------------------------------------------
  // The level drawing (deep review of 2026-12-04): two schematic SVGs above the plots, drawn from the
  // model's levels(q) in MHz. Left, the diagonal of equation 12.6 in the frame of the fields: a and b
  // side by side, m a gap -Delta above them (below for Delta > 0), the gap growing with |Delta| but not
  // to scale, m widened by its decay, the pump and signal arrows thickening with their Rabi
  // frequencies, a dashed box around the pair that the right panel zooms. Right, the pair to scale:
  // bare levels dotted, light-shifted levels solid, a long-dash guide at the shifted a across to b,
  // and the mismatch delta - (s_b - s_a) as a double arrow on b. Theme tokens only.
  // ---------------------------------------------------------------------------
  const esc = s => String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');
  const r1 = v => Math.round(v * 10) / 10;
  // subscripts at 12.5 units: 11.1 px in a 302 px cell (reviewer round 2 of 2026-12-04)
  const sub = (base, index, rest) => `${esc(base)}<tspan font-size="${FONT - 1.5}" dy="3">${esc(index)}</tspan><tspan dy="-3">${esc(rest || '')}</tspan>`;
  const text = (x, y, body, { anchor = 'middle', role = null, size = FONT, extra = '' } = {}) =>
    `<text x="${r1(x)}" y="${r1(y)}" text-anchor="${anchor}" font-size="${size}" fill="${role ? `var(--plot-${role})` : 'currentColor'}" stroke="var(--panel)" stroke-width="3" stroke-linejoin="round" paint-order="stroke"${extra}>${body}</text>`;
  const line = (x0, y0, x1, y1, { role = 'reference', width = 1.5, dash = null, extra = '' } = {}) =>
    `<path d="M${r1(x0)} ${r1(y0)}L${r1(x1)} ${r1(y1)}" stroke="${role === 'text' ? 'currentColor' : `var(--plot-${role})`}" stroke-width="${width}" fill="none"${dash ? ` stroke-dasharray="${dash}"` : ''}${extra}/>`;
  // A double-headed arrow from (x0, y0) to (x1, y1) with heads of length h
  function arrow(x0, y0, x1, y1, opts = {}) {
    const a = Math.atan2(y1 - y0, x1 - x0), h = opts.head || 7, w = 0.45;
    const head = (x, y, ang) => `M${r1(x - h * Math.cos(ang - w))} ${r1(y - h * Math.sin(ang - w))}L${r1(x)} ${r1(y)}L${r1(x - h * Math.cos(ang + w))} ${r1(y - h * Math.sin(ang + w))}`;
    const color = opts.role === 'text' ? 'currentColor' : `var(--plot-${opts.role || 'reference'})`;
    return `<path d="M${r1(x0)} ${r1(y0)}L${r1(x1)} ${r1(y1)}" stroke="${color}" stroke-width="${opts.width || 1.5}" fill="none"${opts.extra || ''}/>` +
      `<path d="${head(x1, y1, a)}${head(x0, y0, a + Math.PI)}" stroke="${color}" stroke-width="${Math.min(opts.width || 1.5, 2)}" fill="none"/>`;
  }
  const svgOpen = (id, w, h, label) => `<svg xmlns="${SVG_NS}" viewBox="0 0 ${w} ${h}" width="100%" role="img" aria-label="${esc(label)}" data-output="${id}" style="display:block;max-width:${w * 1.25}px">`;

  // The printed numbers come from the model's labels (bound in review/scripts/m12_numbers.py)
  function fullMarkup(L) {
    const f = L.full, n = L.labels, W = 340, H = 250;
    const span = { a: [36, 116], m: [132, 212], b: [228, 308] };
    let s = svgOpen('levels-full', W, H, `Levels in the frame of the fields: m lies ${n.gap} MHz from a, b lies ${n.bareB} MHz from a, pump ${n.pump} MHz, signal ${n.signal} MHz, decay ${n.decay} MHz`);
    const pumpWidth = 1 + 3 * f.pump / 20, signalWidth = 1 + 3 * f.signal / 20;
    // b sits at -delta from a: shown by an exaggerated offset of 3 to 12 units and labeled (review of 2026-12-04)
    const offset = f.b === 0 ? 0 : -Math.sign(f.b) * (3 + 9 * Math.min(Math.abs(f.b), 1.5) / 1.5);
    const decay = yM => {
      if (f.halfWidth <= 0) return '';
      const w = 2 + 1.6 * f.halfWidth;
      return `<rect x="${span.m[0]}" y="${r1(yM - w)}" width="${span.m[1] - span.m[0]}" height="${r1(2 * w)}" fill="var(--plot-warning)" fill-opacity="0.22" stroke="none" data-level="m-width"/>`;
    };
    const decayLabel = (x, y) => (f.halfWidth > 0 ? text(x, y, sub('γ', 'm', `/2π = ${n.decay} MHz`), { size: FONT - 1, role: 'warning' }) : '');
    const off = (x, y, which) => text(x, y, `${which} off`, { size: FONT - 1, role: 'reference' });
    const bOffsetLabel = y => (f.b === 0 ? '' : text(332, y, `b at −δ/2π = ${n.bareB} MHz`, { anchor: 'end', size: FONT - 1, extra: ' data-label="b-offset"' }));
    // a Rabi frequency in two lines whose block spans y0 - 14 to y0 + 18
    const rabi = (x, y0, name, value, role, anchor) =>
      text(x, y0, sub('Ω', name, '/2π ='), { anchor, role }) + text(x, y0 + 16, `${value} MHz`, { anchor, role });
    if (f.gap === 0) {
      // m resonant with the pump: a and m in one row, b offset by -delta, the couplings as arcs over the gaps
      const y = 150, yB = y + offset;
      s += decay(y);
      s += line(span.a[0], y, span.a[1], y, { role: 'text', width: 2, extra: ' data-level="a"' });
      s += line(span.m[0], y, span.m[1], y, { role: 'text', width: 2, extra: ' data-level="m"' });
      s += line(span.b[0], yB, span.b[1], yB, { role: 'text', width: 2, extra: ' data-level="b"' });
      s += text(76, y + 24, '|a⟩') + text(172, y + 24, '|m⟩') + text(268, y + 24, '|b⟩');
      if (f.b === 0) s += text(172, 40, 'Δ = δ = 0: m resonant with both fields');
      else s += text(172, 32, 'Δ = 0: the pump is resonant;') + text(172, 50, `the signal is detuned by (Δ − δ)/2π = ${n.signalDetuning} MHz`, { size: FONT - 1 });
      const arc = (x0, y0, x1, y1, width, role, kind) => `<path d="M${x0} ${r1(y0 - 4)}Q${(x0 + x1) / 2} ${r1(Math.min(y0, y1) - 60)} ${x1} ${r1(y1 - 4)}" stroke="var(--plot-${role})" stroke-width="${width}" fill="none" data-coupling="${kind}"/>`;
      if (f.pump > 0) s += arc(92, y, 156, y, pumpWidth, 'accent', 'pump') + rabi(116, y - 58, 'p', n.pump, 'accent', 'middle');
      else s += off(124, y - 18, 'pump');
      if (f.signal > 0) s += arc(188, y, 252, yB, signalWidth, 'primary', 'signal') + rabi(228, y - 58, 's', n.signal, 'primary', 'middle');
      else s += off(220, y - 18, 'signal');
      s += decayLabel(150, y + 46) + bOffsetLabel(y + 66);
      return s + '</svg>';
    }
    // the gap grows as the square root of |Delta| up to the control's 200 MHz: not to scale
    const h = 34 + 112 * Math.sqrt(Math.min(Math.abs(f.gap), 200) / 200);
    const up = f.gap > 0, yPair = up ? 190 : 56, yM = up ? yPair - h : yPair + h, yB = yPair + offset;
    s += decay(yM);
    s += line(span.a[0], yPair, span.a[1], yPair, { role: 'text', width: 2, extra: ' data-level="a"' });
    s += line(span.b[0], yB, span.b[1], yB, { role: 'text', width: 2, extra: ' data-level="b"' });
    s += line(span.m[0], yM, span.m[1], yM, { role: 'text', width: 2, extra: ' data-level="m"' });
    const ly = up ? Math.max(yPair, yB) + 24 : Math.min(yPair, yB) - 14, oy = up ? Math.min(yPair, yB) - 14 : Math.max(yPair, yB) + 24;
    s += text(76, ly, '|a⟩') + text(268, ly, '|b⟩');
    s += text(span.m[1] + 6, yM + 4, '|m⟩', { anchor: 'start' });
    const top = Math.min(yPair, yB) - 8, bottom = Math.max(yPair, yB) + 8;
    s += `<rect x="28" y="${r1(top)}" width="288" height="${r1(bottom - top)}" fill="none" stroke="var(--plot-reference)" stroke-width="1" stroke-dasharray="5 4" data-zoom-box="1"/>`;
    s += text(172, ly, 'zoomed', { size: FONT - 1, role: 'reference' });
    // the gap is measured from a: a dotted guide at the height of a to the foot of the arrow
    s += line(span.a[1], yPair, 178, yPair, { role: 'reference', width: 1, dash: '2 3', extra: ' data-guide="a-height"' });
    s += arrow(172, yPair, 172, yM + (up ? 3 : -3), { role: 'reference', width: 1.2, head: 6 });
    s += text(172, up ? yM - 10 : yM + 21, `−Δ/2π = ${n.gap} MHz from |a⟩`);
    // the decay label beyond the gap label, clear of the arrows and their labels (browser check of 2026-12-04)
    s += decayLabel(172, up ? yM - 30 : yM + 40);
    const yEnd = yM + (up ? 3 : -3);
    // each Rabi label sits outside its arrow over the whole height of its block, so that a short gap
    // (small |Delta|) does not run the arrow through the text (browser check of 2026-12-04)
    const along = (x0, y0, x1, y1, y) => x0 + (x1 - x0) * (y - y0) / (y1 - y0);
    // and its block stays clear of the dashed box around the pair
    const blockY = y => (up ? Math.min(y, top - 20) : Math.max(y, bottom + 16));
    if (f.pump > 0) {
      s += arrow(76, yPair, 150, yEnd, { role: 'accent', width: pumpWidth, extra: ' data-coupling="pump"' });
      const y0 = blockY((yPair + yM) / 2 - 2);
      const x = Math.max(66, Math.min(along(76, yPair, 150, yEnd, y0 - 14), along(76, yPair, 150, yEnd, y0 + 18)) - 7);
      s += rabi(x, y0, 'p', n.pump, 'accent', 'end');
    } else s += off(76, oy, 'pump');
    if (f.signal > 0) {
      s += arrow(194, yEnd, 268, yB, { role: 'primary', width: signalWidth, extra: ' data-coupling="signal"' });
      const y0 = blockY((yB + yM) / 2 - 2);
      const x = Math.min(274, Math.max(along(194, yEnd, 268, yB, y0 - 14), along(194, yEnd, 268, yB, y0 + 18)) + 7);
      s += rabi(x, y0, 's', n.signal, 'primary', 'start');
    } else s += off(268, oy, 'signal');
    s += bOffsetLabel(up ? ly + 18 : ly - 18);
    return s + '</svg>';
  }

  function zoomMarkup(L) {
    const z = L.zoom, n = L.labels, W = 340, H = 240, top = 52, bottom = 204, left = 62, right = 332;
    const Y = E => bottom - (E - z.axis.lo) / (z.axis.hi - z.axis.lo) * (bottom - top);
    const colA = [86, 176], colB = [214, 304];
    const shifted = z.shiftedA !== null;
    let s = svgOpen('levels-zoom', W, H, shifted
      ? `The lower pair zoomed: light shifts ${n.shiftA} and ${n.shiftB} MHz, delta minus (s_b minus s_a) ${n.mismatch} MHz, effective Rabi frequency magnitude ${n.omegaEff} MHz`
      : `The lower pair zoomed: bare levels at 0 and ${n.bareB} MHz, no light shifts at Delta = 0`);
    // no engine class on the axis group: its stylesheet would force 12 px, 10.7 px in a 302 px cell (round 2)
    s += `<g data-axis="energy">` + line(left, top, left, bottom, { role: 'text', width: 1 });
    z.axis.ticks.forEach((v, k) => { s += line(left - 4, Y(v), left, Y(v), { role: 'text', width: 1 }) + text(left - 7, Y(v) + 4, n.ticks[k], { anchor: 'end', size: FONT - 1 }); });
    s += `<text x="0" y="0" text-anchor="middle" font-size="${FONT - 1}" fill="currentColor" transform="translate(14 ${r1((top + bottom) / 2)}) rotate(-90)">energy/h (MHz)</text></g>`;
    s += line(colA[0], Y(z.bareA), colA[1], Y(z.bareA), { role: 'reference', width: 1.5, dash: '2 3', extra: ' data-level="bare-a"' });
    s += line(colB[0], Y(z.bareB), colB[1], Y(z.bareB), { role: 'reference', width: 1.5, dash: '2 3', extra: ' data-level="bare-b"' });
    s += text(131, bottom + 24, '|a⟩') + text(259, bottom + 24, '|b⟩');
    if (shifted) {
      s += line(colA[1], Y(z.shiftedA), colB[1], Y(z.shiftedA), { role: 'bound', width: 1, dash: '12 5', extra: ' data-guide="resonance"' });
      // where the elimination fails (notes c, and e far from validity) the shifted levels are muted
      const shiftedRole = z.valid ? 'secondary' : 'reference';
      s += line(colA[0], Y(z.shiftedA), colA[1], Y(z.shiftedA), { role: shiftedRole, width: 2.5, extra: ' data-level="shifted-a"' });
      s += line(colB[0], Y(z.shiftedB), colB[1], Y(z.shiftedB), { role: shiftedRole, width: 2.5, extra: ' data-level="shifted-b"' });
      // the shift arrows; a short one carries its label beyond the shifted level
      const shiftArrow = (x, from, to, name) => {
        const y0 = Y(from), y1 = Y(to), gap = Math.abs(y1 - y0);
        if (gap <= 9) return '';
        const ty = gap >= 26 ? (y0 + y1) / 2 + 4 : y1 + (y1 > y0 ? 15 : -6);
        return arrow(x, y0, x, y1, { role: 'reference', width: 1, head: 5 }) + text(x + 6, ty, sub('s', name), { anchor: 'start', size: FONT - 1 });
      };
      s += shiftArrow(colA[0] + 12, z.bareA, z.shiftedA, 'a') + shiftArrow(colB[0] + 12, z.bareB, z.shiftedB, 'b');
      if (Math.abs(Y(z.shiftedB) - Y(z.shiftedA)) > 9) s += arrow(colB[1] - 10, Y(z.shiftedA), colB[1] - 10, Y(z.shiftedB), { role: 'bound', width: 1.2, head: 5, extra: ' data-mismatch="1"' });
      s += text(8, 16, sub('|Ω', 'eff', `|/2π = ${n.omegaEff} MHz`), { anchor: 'start', size: FONT - 1 });
      const shown = z.resonance !== 'uncoupled' && !z.valid ? 'invalid' : z.resonance;
      const flag = { on: ['on Raman resonance', 'primary'], near: ['near Raman resonance', 'secondary'], off: ['off Raman resonance', 'bound'], uncoupled: ['no Raman coupling', 'reference'], invalid: ['elimination not valid', 'reference'] }[shown];
      s += text(right, 16, flag[0], { anchor: 'end', size: FONT - 1, role: flag[1], extra: ` data-resonance="${shown}"` });
      s += text(8, 34, `[δ − (${sub('s', 'b', ` − `)}${sub('s', 'a', ')]/2π = ')}${n.mismatch} MHz`, { anchor: 'start', size: FONT - 1, role: 'bound' });
    } else s += text((left + right) / 2, 16, 'Δ = 0: no effective model', { size: FONT - 1 });
    return s + '</svg>';
  }

  const OPTIONS = Object.freeze({
    populations: { title: 'Populations', y: 'population' },
    intermediate: { title: 'Population of the intermediate level', y: 'Pm' },
    'two-photon-scan': { title: 'Two-photon scan', x: 'δ/2π (MHz)', y: 'largest Pb on [0, T]' }
  });

  StudyLab.register('three-level-raman', function mount(root, ctx) {
    const model = ctx.model;
    const doc = root.ownerDocument || document;
    const make = (tag, parent, className) => {
      const e = doc.createElement(tag);
      if (className) e.className = className;
      if (parent) parent.appendChild(e);
      return e;
    };

    // The equation display stays at the top of the interactive area (the pattern of Modules 9 and 10)
    const definition = make('section', root, 'lab-state-definition');
    Object.assign(definition.style, { padding: '16px 20px', minWidth: '0', fontSize: '14px' });
    definition.setAttribute('aria-label', 'Hamiltonian with the current values');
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
    const session = model.createSession();

    // The level drawing first in the plot area: two cells side by side when the row holds 2 x 280 px,
    // stacked otherwise
    const row = make('div', layout.plots, 'lab-plot-row');
    Object.assign(row.style, { display: 'flex', flexWrap: 'wrap', gap: '0 16px', alignItems: 'flex-start' });
    const drawing = [['full', 'Levels in the frame of the fields (not to scale)'], ['zoom', 'The lower pair to scale: bare (dotted), light-shifted (solid)']].map(([key, title]) => {
      const cell = make('div', row, 'lab-plot-cell');
      Object.assign(cell.style, { flex: '1 1 280px', minWidth: '0' });
      const figure = make('figure', cell, 'study-plot');
      const caption = make('figcaption', figure, 'plot-title');
      caption.textContent = title;
      const holder = make('div', figure, 'plot-svg');
      return { key, holder, shown: null };
    });

    // Fixed frames: each plot is made once with explicit domains and only updated
    const charts = {
      populations: ctx.plot(layout.plots, {
        title: OPTIONS.populations.title,
        x: { label: TIME_LABEL, domain: model.TIME_AXIS.slice() },
        y: { label: OPTIONS.populations.y, domain: model.POPULATION_AXIS.slice() },
        legend: true
      }),
      intermediate: ctx.plot(layout.plots, {
        title: OPTIONS.intermediate.title,
        x: { label: TIME_LABEL, domain: model.TIME_AXIS.slice() },
        y: { label: OPTIONS.intermediate.y, domain: model.INTERMEDIATE_AXIS.slice() },
        legend: true
      }),
      'two-photon-scan': ctx.plot(layout.plots, {
        title: OPTIONS['two-photon-scan'].title,
        x: { label: OPTIONS['two-photon-scan'].x, domain: model.SCAN_AXIS.slice() },
        y: { label: OPTIONS['two-photon-scan'].y, domain: model.SCAN_VALUE_AXIS.slice() },
        legend: true
      })
    };
    for (const [id, chart] of Object.entries(charts)) if (chart.svg && chart.svg.setAttribute) chart.svg.setAttribute('data-output', id);

    // The series of each plot, in drawing order; a curve the model does not draw is left out
    function series(r) {
      const p = r.plots;
      const populations = [
        { id: 'pa', label: 'Pa (dash-dot)', role: 'input', kind: 'line', width: 2, dash: DASH_DOT, points: p.populations.pa },
        { id: 'pb', label: 'Pb (solid)', role: 'primary', kind: 'line', width: 2, points: p.populations.pb }
      ];
      if (p.populations.pbEffective) populations.push({ id: 'pb-effective', label: 'Pb effective (dashed)', role: 'secondary', kind: 'line', width: 2, dash: DASHED, points: p.populations.pbEffective });
      populations.push({ id: 'duration', label: 'duration T (dotted)', role: 'reference', kind: 'line', width: 1.5, dash: DOTTED, points: p.populations.duration });
      const intermediate = [{ id: 'pm-band', label: 'Pm exact (band)', role: 'accent', kind: 'area', width: 1.5, points: p.intermediate.band }];
      if (p.intermediate.adiabatic) intermediate.push({ id: 'pm-adiabatic', label: 'adiabatic estimate (dashed)', role: 'secondary', kind: 'line', width: 2.5, dash: DASHED, points: p.intermediate.adiabatic });
      const scan = [{ id: 'scan-exact', label: 'exact (solid)', role: 'primary', kind: 'line', width: 2, points: p.scan.exact }];
      if (p.scan.effective) scan.push({ id: 'scan-effective', label: 'effective (dashed)', role: 'secondary', kind: 'line', width: 2, dash: DASHED, points: p.scan.effective });
      scan.push({ id: 'current', label: 'current δ (thin solid)', role: 'accent', kind: 'line', width: 1, points: p.scan.current });
      if (p.scan.resonance) scan.push({ id: 'resonance', label: 'Raman resonance (long dashes)', role: 'bound', kind: 'line', width: 1.5, dash: LONG_DASHES, points: p.scan.resonance });
      return { populations, intermediate, 'two-photon-scan': scan };
    }

    let destroyed = false, last = null;
    function draw() {
      if (destroyed) return;
      const r = session.compute(ctx.state.all());
      last = r;
      if (r.definition.tex !== definitionTex) {
        definitionTitle.textContent = r.definition.title;
        definitionEquation.innerHTML = ctx.tex(r.definition.tex, { display: true });
        definitionTex = r.definition.tex;
      }
      for (const d of drawing) {
        const markup = d.key === 'full' ? fullMarkup(r.levels) : zoomMarkup(r.levels);
        if (markup !== d.shown) { d.holder.innerHTML = markup; d.shown = markup; }
      }
      const s = series(r);
      for (const id of Object.keys(charts)) charts[id].update(s[id]);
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
      // For the checks: the plots, the equation display, the session and the last update
      charts, session, drawing, definition: { section: definition, title: definitionTitle, equation: definitionEquation },
      get last() { return last; }
    };
  });
})();

}).call(window);
