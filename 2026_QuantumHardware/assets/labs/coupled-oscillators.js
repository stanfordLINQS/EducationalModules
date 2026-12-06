/* coupled-oscillators: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['coupled-oscillators'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // Module 14's lab: two masses on a line, each tied to its own fixed wall by a spring and joined
  // to each other by a coupling spring (the panel m14-der-lab-model
  // derives every curve on the page before the lab). His notation:
  //   m_1 = 1, m_2 = mu, k_1 = 1, k_2 = mu r^2, coupling k_c, bare frequencies omega_1 = 1, omega_2 = r.
  // Time is in periods T_1 = 2 pi / omega_1 (the model works in units where omega_1 = 1, so a time
  // t in T_1 is 2 pi t here), frequencies in units of omega_1, displacements in units of the largest
  // initial displacement, energies as shares, hbar = 1.
  //
  // Exact motion: m x'' = -k x (equation 14.5 with unequal masses and wall springs), with
  //   m = diag(1, mu), k = [[1 + k_c, -k_c], [-k_c, mu r^2 + k_c]].
  // With y = m^{1/2} x the problem is y'' = -D y, D = m^{-1/2} k m^{-1/2}, whose unit eigenvectors e_-+
  // are the mass-weighted unit vectors of the generalized eigenproblem (k - Omega^2 m) A = 0
  // (equation 14.8), A = m^{-1/2} e, and whose eigenvalues are Omega_-+^2. Released from rest,
  //   x(t) = sum_+- c_+- A_+- cos(Omega_+- t), c = A^T m x(0) / A^T m A = e . m^{1/2} x(0)  (equation 14.10).
  // At k_c = 0 the modes are the bare oscillators, ordered by frequency, oscillator 1 first when the
  // frequencies are equal.
  //
  // Energies: E_j = p_j^2 / 2 m_j + (k_j + k_c) x_j^2 / 2; the share E_2 / (E_1 + E_2). The cross
  // term -k_c x_1 x_2 belongs to neither oscillator.
  //
  // The beam-splitter approximation (equations 14.3 and 14.4 with the frequency shifts):
  //   alpha_j = sqrt(m_j omega_j / 2) (x_j + i p_j / m_j omega_j) at the bare omega_j,
  //   i alpha' = H_BS alpha, H_BS = [[w_1, -g], [-g, w_2]], g = k_c / 2 sqrt(m_1 m_2 omega_1 omega_2),
  //   w_j = omega_j + s_j with s_j = k_c / 2 m_j omega_j kept, or w_j = omega_j with the shifts dropped;
  //   delta = w_2 - w_1; its frequencies (w_1 + w_2)/2 -+ sqrt(delta^2/4 + g^2); its share
  //   w_2 |alpha_2|^2 / sum_j w_j |alpha_j|^2; its peak occupation of oscillator 2 from oscillator 1
  //   alone 4 g^2 / (4 g^2 + delta^2), and its peak energy share w_2 P / (w_1 (1 - P) + w_2 P).
  //   The exponential of the 2 by 2 matrix is taken in closed form.
  //
  // Quantum curves: Heisenberg's equation for the quadratic Hamiltonian gives the classical linear
  // equations for the operators, so the bare ladder operators evolve as
  //   a_j(t) = sum_k (u_jk a_k + v_jk a_k^dagger),
  // with u and v read from the classical propagator; from |1,0> of the bare oscillators,
  //   <n_j> = |u_j1|^2 + 2 |v_j1|^2 + |v_j2|^2; the approximation (shifts kept) gives
  //   <n_2> = |(e^{-i H_BS t})_21|^2.
  //
  // The mode projectors and frequency factors are computed once per control change (prepare), and
  // every sample is a closed form. Pure arithmetic: no DOM, no storage, no randomness.

  const PI = Math.PI;
  const TAU = 2 * PI;
  const MINUS = '−';
  const IDS = Object.freeze(['coupling', 'ratio', 'mass', 'start', 'span']);
  const NUMERIC = Object.freeze(['coupling', 'ratio', 'mass', 'span']);
  const RANGES = Object.freeze({
    coupling: Object.freeze([0, 0.5]), ratio: Object.freeze([0.8, 1.2]),
    mass: Object.freeze([0.5, 2]), span: Object.freeze([5, 200])
  });
  const STEPS = Object.freeze({ coupling: 0.005, ratio: 0.002, mass: 0.05, span: 1 });
  const STARTS = Object.freeze(['one', 'lower', 'upper']);
  const DEFAULTS = Object.freeze({ coupling: 0.05, ratio: 1, mass: 1, start: 'one', span: 40 });

  // Fixed frames: nothing rescales while a control moves (the time axes run from 0 to the window T,
  // which only the control span sets)
  const POSITION_AXIS = Object.freeze([-2, 2]);
  const SHARE_AXIS = Object.freeze([0, 1]);
  const RATIO_AXIS = Object.freeze([0.8, 1.2]);
  const FREQUENCY_AXIS = Object.freeze([0.6, 1.8]);
  const QUANTA_AXIS = Object.freeze([0, 1.5]);

  // Samples: 8001 for the displacements, 2001 at t_k = kT/2000 for the other time series, 401 ratios
  const POSITION_SAMPLES = 8001;
  const TIME_SAMPLES = 2001;
  const RATIO_SAMPLES = 401;

  // Note thresholds
  const STRONG = 0.01;             // (a) bs-error-shifts above 0.01
  const DROPPED_FACTOR = 5;        // (b) bs-error-dropped above five times bs-error-shifts
  const MASS_UNEQUAL = 0.05;       // (f) |mu - 1| >= 0.05
  const RATIO_EQUAL = 0.001;       // (f) |r - 1| < 0.001
  const RELATIVE = 1e-12;          // a threshold met to rounding counts as met
  const TIE = 1e-12;               // the larger component of a shape: the second only if larger by more than this

  const NOTES = Object.freeze({
    a: 'The coupling is strong: even with the shifts kept, the beam splitter\'s frequencies miss the exact normal modes.',
    b: 'Dropping the frequency shifts costs more here than the rotating wave approximation does.',
    c: 'The window ends before half a beat period, where mass 1\'s displacement envelope is first at its smallest.',
    d: 'A single normal mode: the motion keeps its shape and frequency; the share changes only through the coupling spring\'s cross term, which belongs to neither oscillator.',
    e: 'No coupling spring: each oscillator keeps its own energy.',
    f: 'Equal bare frequencies, unequal masses: the coupling spring shifts the two frequencies by different amounts and detunes the pair.'
  });
  const NOTE_ORDER = Object.freeze(['a', 'b', 'c', 'd', 'e', 'f']);

  // Readouts in display order: [id, label, key, decimals, units_tex]
  const READOUTS = Object.freeze([
    ['omega-low', 'Lower normal frequency', 'omegaLow', 4, '\\omega_1'],
    ['omega-high', 'Upper normal frequency', 'omegaHigh', 4, '\\omega_1'],
    ['splitting', 'Splitting', 'splitting', 4, '\\omega_1'],
    ['g', 'Coupling g', 'g', 4, '\\omega_1'],
    ['beat-period', 'Beat period', 'beatPeriod', 2, 'T_1'],
    ['share-max', 'Largest share in oscillator 2', 'shareMax', 3, null],
    ['bs-error-shifts', 'Beam-splitter error, shifts kept', 'bsErrorShifts', 4, '\\omega_1'],
    ['bs-error-dropped', 'Beam-splitter error, shifts dropped', 'bsErrorDropped', 4, '\\omega_1'],
    ['quanta-error', 'Largest ⟨n₂⟩ difference', 'quantaError', 3, null]
  ]);
  const READOUT_IDS = Object.freeze(READOUTS.map(r => r[0]));
  const READOUT_LABELS = Object.freeze(Object.fromEntries(READOUTS.map(([id, label]) => [id, label])));

  // ---------------------------------------------------------------------------
  // Parameters
  // ---------------------------------------------------------------------------

  // Card values (ids of lab.yaml), the numbers clamped to their ranges
  function parameters(params) {
    if (params === null || typeof params !== 'object') throw new TypeError('parameters must be an object');
    for (const key of Object.keys(params)) if (!Object.hasOwn(DEFAULTS, key)) throw new RangeError(`Unknown parameter ${key}`);
    const p = { ...DEFAULTS, ...params };
    for (const key of NUMERIC) {
      const v = p[key], [lo, hi] = RANGES[key];
      if (typeof v !== 'number' || !Number.isFinite(v)) throw new TypeError(`${key} must be a finite number`);
      p[key] = Math.min(hi, Math.max(lo, v));
    }
    if (!STARTS.includes(p.start)) throw new RangeError(`Unknown start ${p.start}`);
    return p;
  }

  // ---------------------------------------------------------------------------
  // Normal modes of the 2 by 2 generalized eigenproblem, in closed form
  // ---------------------------------------------------------------------------

  // D = m^{-1/2} k m^{-1/2} = [[a, b], [b, d]]; eigenvalues Omega^2 and unit eigenvectors e
  // (the mass-weighted unit vectors, A = m^{-1/2} e). Lower mode first.
  function normalModes(kc, r, mu) {
    const a = 1 + kc, d = r * r + kc / mu, b = -kc / Math.sqrt(mu);
    if (kc === 0) {
      // the bare oscillators, ordered by frequency, oscillator 1 first when the frequencies are equal
      const osc1 = { omega: 1, e: [1, 0] }, osc2 = { omega: r, e: [0, 1] };
      const [low, high] = r >= 1 ? [osc1, osc2] : [osc2, osc1];
      return { low, high, D: [a, b, d] };
    }
    const mean = (a + d) / 2, half = (a - d) / 2, radius = Math.hypot(half, b);
    const upper = mean + radius;
    const det = r * r + kc * r * r + kc / mu;           // a d - b^2, expanded without cancellation
    const lower = det / upper;
    const phi = 0.5 * Math.atan2(2 * b, a - d);         // e_+ = (cos phi, sin phi), phi in [-pi/2, 0]
    const c = Math.cos(phi), s = Math.sin(phi);
    return {
      low: { omega: Math.sqrt(lower), e: [-s, c] },
      high: { omega: Math.sqrt(upper), e: [c, s] },
      D: [a, b, d]
    };
  }

  // A mode's shape in the masses' displacements, scaled so that its larger component is 1
  function shape(e, mu) {
    const A = [e[0], e[1] / Math.sqrt(mu)];
    const j = Math.abs(A[1]) > Math.abs(A[0]) * (1 + TIE) ? 1 : 0;
    return [A[0] / A[j], A[1] / A[j]];
  }

  // The beam-splitter approximation's constants, with the shifts kept or dropped
  function beamSplitter(kc, r, mu, shifts) {
    const g = kc / (2 * Math.sqrt(mu * r));
    const w1 = 1 + (shifts ? kc / 2 : 0), w2 = r + (shifts ? kc / (2 * mu * r) : 0);
    const delta = w2 - w1, Lambda = Math.sqrt(delta * delta / 4 + g * g), sigma = (w1 + w2) / 2;
    const P = g === 0 ? 0 : g * g / (Lambda * Lambda);  // 4 g^2 / (4 g^2 + delta^2)
    return {
      shifts, g, w1, w2, delta, Lambda, sigma,
      low: sigma - Lambda, high: sigma + Lambda,
      peakOccupation: P,
      peakEnergyShare: w2 * P / (w1 * (1 - P) + w2 * P)
    };
  }
  const peakOccupation = (g, delta) => (g === 0 ? 0 : 4 * g * g / (4 * g * g + delta * delta));

  // ---------------------------------------------------------------------------
  // Everything computed once per control change
  // ---------------------------------------------------------------------------

  function prepare(params) {
    const p = parameters(params);
    const kc = p.coupling, r = p.ratio, mu = p.mass;
    const modes = normalModes(kc, r, mu);
    const m = [1, mu], k = [1, mu * r * r], omega = [1, r], sqm = [1, Math.sqrt(mu)];
    const eL = modes.low.e, eH = modes.high.e, OL = modes.low.omega, OH = modes.high.omega;
    const shapes = { lower: shape(eL, mu), upper: shape(eH, mu) };
    const x0 = p.start === 'one' ? [1, 0] : shapes[p.start].slice();
    const y0 = [sqm[0] * x0[0], sqm[1] * x0[1]];
    // modal amplitudes c = e . m^{1/2} x(0)
    const cL = eL[0] * y0[0] + eL[1] * y0[1], cH = eH[0] * y0[0] + eH[1] * y0[1];
    // projectors e e^T of the two modes (symmetric: [11, 12, 22])
    const PL = [eL[0] * eL[0], eL[0] * eL[1], eL[1] * eL[1]];
    const PH = [eH[0] * eH[0], eH[0] * eH[1], eH[1] * eH[1]];
    const bs = { kept: beamSplitter(kc, r, mu, true), dropped: beamSplitter(kc, r, mu, false) };
    const alpha0 = [Math.sqrt(m[0] * omega[0] / 2) * x0[0], Math.sqrt(m[1] * omega[1] / 2) * x0[1]];
    // the ladder-operator coefficients: sqrt(omega_j / omega_k) / 2 and sqrt(omega_j omega_k) / 2
    const wr = [[0.5, 0.5 / Math.sqrt(r)], [0.5 * Math.sqrt(r), 0.5]];
    const wp = [[0.5, 0.5 * Math.sqrt(r)], [0.5 * Math.sqrt(r), 0.5 * r]];
    return {
      params: p, kc, r, mu, start: p.start, T: p.span, m, k, omega, sqm,
      modes, OL, OH, eL, eH, PL, PH, shapes, x0, y0, cL, cH, bs, alpha0, wr, wp
    };
  }

  // ---------------------------------------------------------------------------
  // Closed forms per sample (t in units where omega_1 = 1, i.e. 2 pi t_T1)
  // ---------------------------------------------------------------------------

  // The classical motion released from rest: x, p, the energies and the share
  function motion(q, t) {
    const cl = Math.cos(q.OL * t), ch = Math.cos(q.OH * t), sl = Math.sin(q.OL * t), sh = Math.sin(q.OH * t);
    return motionFromTrig(q, cl, ch, sl, sh);
  }
  function motionFromTrig(q, cl, ch, sl, sh) {
    const aL = q.cL * cl, aH = q.cH * ch, bL = -q.cL * q.OL * sl, bH = -q.cH * q.OH * sh;
    const y1 = aL * q.eL[0] + aH * q.eH[0], y2 = aL * q.eL[1] + aH * q.eH[1];
    const v1 = bL * q.eL[0] + bH * q.eH[0], v2 = bL * q.eL[1] + bH * q.eH[1];
    const x1 = y1 / q.sqm[0], x2 = y2 / q.sqm[1], p1 = v1 * q.sqm[0], p2 = v2 * q.sqm[1];
    const E1 = p1 * p1 / (2 * q.m[0]) + 0.5 * (q.k[0] + q.kc) * x1 * x1;
    const E2 = p2 * p2 / (2 * q.m[1]) + 0.5 * (q.k[1] + q.kc) * x2 * x2;
    return { x1, x2, p1, p2, E1, E2, share: E2 / (E1 + E2) };
  }

  // The beam-splitter approximation from the classical start: |alpha_j|^2 and the energy share
  function bsState(b, alpha0, t) {
    const c = Math.cos(b.Lambda * t), S = b.Lambda > 0 ? Math.sin(b.Lambda * t) / b.Lambda : t;
    const a1 = c * alpha0[0], i1 = S * (b.delta / 2 * alpha0[0] + b.g * alpha0[1]);
    const a2 = c * alpha0[1], i2 = S * (b.g * alpha0[0] - b.delta / 2 * alpha0[1]);
    const n1 = a1 * a1 + i1 * i1, n2 = a2 * a2 + i2 * i2;
    return { n1, n2, share: b.w2 * n2 / (b.w1 * n1 + b.w2 * n2) };
  }
  function bsShare(q, t, shifts = true) {
    return bsState(shifts ? q.bs.kept : q.bs.dropped, q.alpha0, t).share;
  }

  // One quantum in oscillator 1: <n_1>, <n_2> exact, and <n_1>, <n_2> of the approximation (shifts kept)
  function quanta(q, t) {
    return quantaFromTrig(q, t, Math.cos(q.OL * t), Math.cos(q.OH * t), Math.sin(q.OL * t), Math.sin(q.OH * t));
  }
  function quantaFromTrig(q, t, cl, ch, sl, sh) {
    const { PL, PH, OL, OH, wr, wp } = q;
    // y(t) = Cy y0 + Sy q0, q(t) = Cq y0 + Sq q0 with Sq = Cy (mass-weighted coordinates)
    const cy = [cl * PL[0] + ch * PH[0], cl * PL[1] + ch * PH[1], cl * PL[2] + ch * PH[2]];
    const fl = sl / OL, fh = sh / OH, gl = -OL * sl, gh = -OH * sh;
    const sy = [fl * PL[0] + fh * PH[0], fl * PL[1] + fh * PH[1], fl * PL[2] + fh * PH[2]];
    const cq = [gl * PL[0] + gh * PH[0], gl * PL[1] + gh * PH[1], gl * PL[2] + gh * PH[2]];
    const el = (M, j, k) => (j === k ? M[2 * j] : M[1]);
    // a_j(t) = sum_k u_jk a_k + v_jk a_k^dagger, with
    // u = P + W + i (R - Q), v = P - W + i (R + Q),
    // P_jk = sqrt(w_j/w_k)/2 Cy_jk, W_jk = sqrt(w_k/w_j)/2 Cy_jk, Q_jk = sqrt(w_j w_k)/2 Sy_jk, R_jk = Cq_jk / (2 sqrt(w_j w_k))
    const n = [0, 0];
    for (let j = 0; j < 2; j++) {
      let total = 0;
      for (let kk = 0; kk < 2; kk++) {
        const c = el(cy, j, kk), P = wr[j][kk] * c, W = wr[kk][j] * c;
        const Q = wp[j][kk] * el(sy, j, kk), R = el(cq, j, kk) / (4 * wp[j][kk]);
        const ur = P + W, ui = R - Q, vr = P - W, vi = R + Q;
        const v2 = vr * vr + vi * vi;
        total += kk === 0 ? ur * ur + ui * ui + 2 * v2 : v2;
      }
      n[j] = total;
    }
    const b = q.bs.kept;
    const c = Math.cos(b.Lambda * t), S = b.Lambda > 0 ? Math.sin(b.Lambda * t) / b.Lambda : t;
    return { n1: n[0], n2: n[1], n2bs: b.g * b.g * S * S, n1bs: c * c + S * S * b.delta * b.delta / 4 };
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
  // Three significant digits without an exponent; zero prints "0"
  function sig3(value) {
    if (value === 0) return '0';
    const r = Number(value.toPrecision(3));
    const decimals = Math.max(0, 2 - Math.floor(Math.log10(Math.abs(r))));
    return formatFixed(r, decimals);
  }
  function readouts(values) {
    return READOUTS.map(([id, label, key, digits, unitsTex]) => {
      const item = { id, label, value: formatFixed(values[key], digits) };
      if (unitsTex && item.value !== 'n/a') item.units_tex = unitsTex;
      return item;
    });
  }
  const above = (x, threshold) => x > threshold * (1 + RELATIVE);
  const atLeast = (x, threshold) => x >= threshold * (1 - RELATIVE);

  // Each note is true of the displayed state
  function notes(q, values) {
    const on = {
      a: above(values.bsErrorShifts, STRONG),
      b: q.kc > 0 && values.bsErrorDropped > DROPPED_FACTOR * values.bsErrorShifts,
      c: q.kc > 0 && q.start === 'one' && q.T < values.beatPeriod / 2,
      d: q.kc > 0 && (q.start === 'lower' || q.start === 'upper'),
      e: q.kc === 0,
      f: q.kc > 0 && atLeast(Math.abs(q.mu - 1), MASS_UNEQUAL) && Math.abs(q.r - 1) < RATIO_EQUAL
    };
    return NOTE_ORDER.filter(id => on[id]);
  }

  function definition(q) {
    return {
      title: 'The Hamiltonian, with the current values',
      tex: '\\hat H=\\sum_{j=1}^{2}\\left(\\frac{\\hat p_j^2}{2m_j}+\\frac{k_j}{2}\\hat x_j^2\\right)+\\frac{k_c}{2}(\\hat x_1-\\hat x_2)^2,' +
        `\\qquad k_c/k_1=${sig3(q.kc)},\\quad \\omega_2/\\omega_1=${sig3(q.r)},\\quad m_2/m_1=${sig3(q.mu)}`
    };
  }

  // ---------------------------------------------------------------------------
  // One update
  // ---------------------------------------------------------------------------

  // The drawn time grid of the window: t_k = kT/(n - 1) in periods T_1, both ends included
  const gridTime = (k, n, T) => (k === n - 1 ? T : k * T / (n - 1));

  // Everything but the displacement and level curves: the 2001-sample series, the readouts and the notes
  function summary(params = {}) {
    const q = prepare(params), T = q.T, n = TIME_SAMPLES;
    const times = new Float64Array(n), share = new Float64Array(n), shareKept = new Float64Array(n), shareDropped = new Float64Array(n);
    const n1 = new Float64Array(n), n2 = new Float64Array(n), n2bs = new Float64Array(n);
    const x1 = new Float64Array(n), x2 = new Float64Array(n), p1 = new Float64Array(n), p2 = new Float64Array(n);
    let shareMax = -Infinity, quantaError = 0;
    for (let i = 0; i < n; i++) {
      const tT = gridTime(i, n, T), t = TAU * tT;
      const cl = Math.cos(q.OL * t), ch = Math.cos(q.OH * t), sl = Math.sin(q.OL * t), sh = Math.sin(q.OH * t);
      const s = motionFromTrig(q, cl, ch, sl, sh), u = quantaFromTrig(q, t, cl, ch, sl, sh);
      times[i] = tT; share[i] = s.share; x1[i] = s.x1; x2[i] = s.x2; p1[i] = s.p1; p2[i] = s.p2;
      shareKept[i] = bsState(q.bs.kept, q.alpha0, t).share;
      shareDropped[i] = bsState(q.bs.dropped, q.alpha0, t).share;
      n1[i] = u.n1; n2[i] = u.n2; n2bs[i] = u.n2bs;
      if (s.share > shareMax) shareMax = s.share;
      const diff = Math.abs(u.n2 - u.n2bs);
      if (diff > quantaError) quantaError = diff;
    }
    const kept = q.bs.kept, dropped = q.bs.dropped;
    const error = b => Math.max(Math.abs(b.low - q.OL), Math.abs(b.high - q.OH));
    const values = {
      omegaLow: q.OL, omegaHigh: q.OH, splitting: q.OH - q.OL, g: kept.g,
      beatPeriod: q.kc > 0 ? 1 / (q.OH - q.OL) : null,
      shareMax, bsErrorShifts: error(kept), bsErrorDropped: error(dropped), quantaError,
      peakOccupation: kept.peakOccupation, peakEnergyShare: kept.peakEnergyShare,
      peakOccupationDropped: dropped.peakOccupation, peakEnergyShareDropped: dropped.peakEnergyShare,
      deltaKept: kept.delta, deltaDropped: dropped.delta
    };
    const noteIds = notes(q, values);
    return {
      params: q.params, q, values,
      series: { times, share, shareKept, shareDropped, n1, n2, n2bs, x1, x2, p1, p2 },
      readouts: readouts(values), notes: noteIds, note: noteIds.map(id => NOTES[id]).join(' '),
      definition: definition(q)
    };
  }

  // The levels plot: both branches over 401 ratios as one series broken by a non-finite point
  function levels(q) {
    const lower = [], upper = [], guide1 = [], guide2 = [], g1 = Math.sqrt(1 + q.kc);
    for (let i = 0; i < RATIO_SAMPLES; i++) {
      const r = i === RATIO_SAMPLES - 1 ? RATIO_AXIS[1] : RATIO_AXIS[0] + (RATIO_AXIS[1] - RATIO_AXIS[0]) * i / (RATIO_SAMPLES - 1);
      const modes = normalModes(q.kc, r, q.mu);
      lower.push([r, modes.low.omega]);
      upper.push([r, modes.high.omega]);
      guide1.push([r, g1]);
      guide2.push([r, Math.sqrt(r * r + q.kc / q.mu)]);
    }
    return { modes: [...lower, [NaN, NaN], ...upper], lower, upper, guide1, guide2 };
  }

  // The full update: the summary and every drawn curve
  function compute(params = {}) {
    const s = summary(params), q = s.q, T = q.T, S = s.series;
    const x1 = new Array(POSITION_SAMPLES), x2 = new Array(POSITION_SAMPLES);
    for (let i = 0; i < POSITION_SAMPLES; i++) {
      const tT = gridTime(i, POSITION_SAMPLES, T), t = TAU * tT;
      const cl = q.cL * Math.cos(q.OL * t), ch = q.cH * Math.cos(q.OH * t);
      x1[i] = [tT, (cl * q.eL[0] + ch * q.eH[0]) / q.sqm[0]];
      x2[i] = [tT, (cl * q.eL[1] + ch * q.eH[1]) / q.sqm[1]];
    }
    const pair = values => Array.from(values, (v, i) => [S.times[i], v]);
    const lv = levels(q);
    return {
      ...s,
      plots: {
        positions: { x1, x2, window: T },
        energy: { exact: pair(S.share), kept: pair(S.shareKept), dropped: pair(S.shareDropped), window: T },
        levels: { modes: lv.modes, guide1: lv.guide1, guide2: lv.guide2, ratio: q.r, low: q.OL, high: q.OH },
        quanta: { n2: pair(S.n2), n2bs: pair(S.n2bs), n1: pair(S.n1), window: T }
      },
      axes: { position: POSITION_AXIS, share: SHARE_AXIS, ratio: RATIO_AXIS, frequency: FREQUENCY_AXIS, quanta: QUANTA_AXIS }
    };
  }

  return {
    PI, TAU, MINUS, IDS, NUMERIC, RANGES, STEPS, STARTS, DEFAULTS,
    POSITION_AXIS, SHARE_AXIS, RATIO_AXIS, FREQUENCY_AXIS, QUANTA_AXIS,
    POSITION_SAMPLES, TIME_SAMPLES, RATIO_SAMPLES,
    STRONG, DROPPED_FACTOR, MASS_UNEQUAL, RATIO_EQUAL,
    NOTES, NOTE_ORDER, READOUTS, READOUT_IDS, READOUT_LABELS,
    parameters, normalModes, shape, beamSplitter, peakOccupation, prepare,
    motion, bsState, bsShare, quanta, formatFixed, sig3, readouts, notes, definition,
    gridTime, summary, levels, compute
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // Roles and line styles (the shared contract of the Module 14 figures): an exact result plot-primary, solid; a second exact curve of the same plot
  // plot-input, dash-dot 8 3 2 3; the beam-splitter approximation with the shifts kept
  // plot-secondary, dashed 6 4; with them dropped plot-tertiary, dotted 2 3; the guides of the levels
  // plot plot-reference, dotted 2 3, 1.5 px. Each legend label names its line style, since the SDK's
  // legend shows a color swatch and the label only. Every plot is made once with fixed vertical
  // domains; the time axes run from 0 to the window T, which only the control span sets, so nothing
  // rescales while another control is dragged. The SDK clips every series at the plot area. The
  // marker at the current ratio is the SDK's vline (dashed 4 4, with its own label); the two current
  // normal frequencies are SDK points.
  const DASH_DOT = '8 3 2 3';
  const DASHED = '6 4';
  const DOTTED = '2 3';
  const TIME_LABEL = 't / T₁';
  const PLOTS = Object.freeze({
    positions: { title: 'Displacements', x: TIME_LABEL, y: 'x' },
    energy: { title: 'Share of energy in oscillator 2', x: TIME_LABEL, y: 'share' },
    levels: { title: 'Normal frequencies', x: 'ω₂/ω₁ (bare)', y: 'frequency / ω₁' },
    quanta: { title: 'One quantum: exact against the beam splitter', x: TIME_LABEL, y: '⟨n⟩' }
  });
  // The Defaults button's tooltip: the default setting described, as a preset's shows is
  const DEFAULT_SHOWS = 'Identical oscillators: the energy passes almost entirely to mass 2 and back.';

  StudyLab.register('coupled-oscillators', function mount(root, ctx) {
    const model = ctx.model;
    const doc = root.ownerDocument || document;
    const make = (tag, parent, className) => {
      const e = doc.createElement(tag);
      if (className) e.className = className;
      if (parent) parent.appendChild(e);
      return e;
    };

    // The equation display stays at the top of the interactive area (the pattern of Modules 9 to 13)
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
    // The SDK's Defaults button carries no tooltip; give it the default's description
    if (layout.controls && typeof layout.controls.querySelectorAll === 'function') {
      for (const button of layout.controls.querySelectorAll('.presets button')) {
        if (button.textContent === 'Defaults') button.title = DEFAULT_SHOWS;
      }
    }

    // Fixed frames: the vertical domains never change; the time axes follow only the window T
    const T0 = ctx.state.get('span');
    const options = {
      positions: { title: PLOTS.positions.title, x: { label: PLOTS.positions.x, domain: [0, T0] }, y: { label: PLOTS.positions.y, domain: model.POSITION_AXIS.slice() }, legend: true },
      energy: { title: PLOTS.energy.title, x: { label: PLOTS.energy.x, domain: [0, T0] }, y: { label: PLOTS.energy.y, domain: model.SHARE_AXIS.slice() }, legend: true },
      levels: { title: PLOTS.levels.title, x: { label: PLOTS.levels.x, domain: model.RATIO_AXIS.slice() }, y: { label: PLOTS.levels.y, domain: model.FREQUENCY_AXIS.slice() }, legend: true },
      quanta: { title: PLOTS.quanta.title, x: { label: PLOTS.quanta.x, domain: [0, T0] }, y: { label: PLOTS.quanta.y, domain: model.QUANTA_AXIS.slice() }, legend: true }
    };
    const charts = {};
    for (const id of Object.keys(PLOTS)) {
      charts[id] = ctx.plot(layout.plots, options[id]);
      if (charts[id].svg && charts[id].svg.setAttribute) charts[id].svg.setAttribute('data-output', id);
    }

    // The series of each plot, in drawing order
    function series(r) {
      const P = r.plots;
      return {
        positions: [
          { id: 'x1', label: 'x₁ (solid)', role: 'primary', kind: 'line', width: 2, points: P.positions.x1 },
          { id: 'x2', label: 'x₂ (dash-dot)', role: 'input', kind: 'line', width: 2, dash: DASH_DOT, points: P.positions.x2 }
        ],
        energy: [
          { id: 'share-exact', label: 'exact (solid)', role: 'primary', kind: 'line', width: 2, points: P.energy.exact },
          { id: 'share-kept', label: 'beam splitter, shifts kept (dashed)', role: 'secondary', kind: 'line', width: 2, dash: DASHED, points: P.energy.kept },
          { id: 'share-dropped', label: 'beam splitter, shifts dropped (dotted)', role: 'tertiary', kind: 'line', width: 2, dash: DOTTED, points: P.energy.dropped }
        ],
        levels: [
          { id: 'normal-modes', label: 'normal modes (solid)', role: 'primary', kind: 'line', width: 2, points: P.levels.modes },
          { id: 'guide-1', label: 'oscillator 1, mass 2 held still (dotted)', role: 'reference', kind: 'line', width: 1.5, dash: DOTTED, points: P.levels.guide1 },
          { id: 'guide-2', label: 'oscillator 2, mass 1 held still (dotted)', role: 'reference', kind: 'line', width: 1.5, dash: DOTTED, points: P.levels.guide2 }
        ],
        quanta: [
          { id: 'n2-exact', label: '⟨n₂⟩ exact (solid)', role: 'primary', kind: 'line', width: 2, points: P.quanta.n2 },
          { id: 'n2-bs', label: '⟨n₂⟩ beam splitter (dashed)', role: 'secondary', kind: 'line', width: 2, dash: DASHED, points: P.quanta.n2bs },
          { id: 'n1-exact', label: '⟨n₁⟩ exact (dash-dot)', role: 'input', kind: 'line', width: 2, dash: DASH_DOT, points: P.quanta.n1 }
        ]
      };
    }
    const annotations = r => ({
      positions: [], energy: [], quanta: [],
      levels: [
        { type: 'vline', x: r.plots.levels.ratio, label: 'current ratio' },
        { type: 'point', x: r.plots.levels.ratio, y: r.plots.levels.low },
        { type: 'point', x: r.plots.levels.ratio, y: r.plots.levels.high }
      ]
    });

    let destroyed = false, last = null;
    function draw() {
      if (destroyed) return;
      const r = model.compute(ctx.state.all());
      last = r;
      if (r.definition.tex !== definitionTex) {
        definitionTitle.textContent = r.definition.title;
        definitionEquation.innerHTML = ctx.tex(r.definition.tex, { display: true });
        definitionTex = r.definition.tex;
      }
      const T = r.q.T;
      for (const id of ['positions', 'energy', 'quanta']) options[id].x.domain = [0, T];
      const s = series(r), a = annotations(r);
      for (const id of Object.keys(charts)) charts[id].update(s[id], a[id]);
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
      // For the checks: the plots, their options, the equation display and the last update
      charts, options, DEFAULT_SHOWS,
      definition: { section: definition, title: definitionTitle, equation: definitionEquation },
      get last() { return last; }
    };
  });
})();

}).call(window);
