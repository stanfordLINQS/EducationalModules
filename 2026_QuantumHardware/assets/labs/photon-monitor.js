/* photon-monitor: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['photon-monitor'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // A qubit monitored through a meter that is read four ways. In each interval of length dt a fresh meter mode in
  // vacuum meets the qubit; hbar = 1, times are in units of T1 and lambda = sqrt(dt/T1). sigma_- = |0><1|, so |0> is
  // the ground state. The density matrix is kept as rho00 = a, rho11 = d and rho01 = br + i bi.
  //
  // The exact step (the page's qubit panel): M0 = |0><0| + cos(lambda)|1><1|, M1 = -i sin(lambda)|0><1|.
  // A beam splitter passes the meter's photon to a perfect detector with probability eps; otherwise it is lost.
  //   counter:    p_click = eps sin^2(lambda) rho11; a click leaves |0><0|; a quiet interval leaves
  //               [M0 rho M0^dag + (1 - eps) M1 rho M1^dag]/(1 - p_click) (eq-m30-add-counter-update).
  //   homodyne:   the reading x of X_vartheta = a e^{-i vartheta} + a^dag e^{i vartheta} (vacuum variance 1) has the
  //               density g(x)^2 [A + B x + C x^2], g(x)^2 = exp(-x^2/2)/sqrt(2 pi), A = 1 - C,
  //               C = eps sin^2(lambda) rho11, B = 2 sqrt(eps) sin(lambda) Re(-i e^{-i vartheta} rho10)
  //               (eq-m30-add-homodyne-update); vartheta = -pi/2 reads m_x, vartheta = 0 reads m_y. With
  //               c = sqrt(eps) x e^{-i vartheta} the state becomes
  //               [(M0 + c M1) rho (M0 + c M1)^dag + (1 - eps) M1 rho M1^dag]/(A + B x + C x^2).
  //               The integrated record is R_N = sqrt(dt) sum_{k<N} x_k (eq-m30-add-integrated-record) and its signal
  //               part S_N = sqrt(dt) sum_{k<N} B_k.
  //   unread:     rho <- M0 rho M0^dag + M1 rho M1^dag, the same for every record.
  // The unread reference (eq-m30-add-unread-decay): rho11 = w1 cos^{2N}(lambda), rho01 = rho01(0) cos^N(lambda).
  //
  // Random numbers: mulberry32, one stream per record k, whose state starts at a 32-bit mix of the record number
  // (the knob `seed`) and k, so record 1 is the same whatever the number of records. Homodyne readings are drawn
  // exactly by rejection from a normal proposal of variance 2 (Box-Muller, both normals of a pair used in turn).
  //
  // Pure arithmetic: no DOM, no storage, no clock and no hidden randomness.

  const MINUS = '−';
  const IDS = Object.freeze(['theta', 'phi', 'meas', 'eps', 'dt', 'nrec', 'seed']);

  // The model's constants: every number the card, a note, a readout or a frame states
  const T1 = 1;                                            // times are in units of T1
  const T_MAX = 5;                                         // the time axis runs from 0 to 5 T1
  const T_READ = 1;                                        // the readouts at T1
  const THETA_STEPS = 12;                                  // theta/pi on the grid k/12
  const PHI_STEPS = 12;                                    // phi/pi on the grid k/12, from 0 to 2
  const EPS_STEPS = 20;                                    // eps on the grid k/20
  const DT_CHOICES = Object.freeze([0.1, 0.05, 0.02, 0.01, 0.005]);
  const NREC_CHOICES = Object.freeze([1, 10, 100, 1000]);
  const MEAS_CHOICES = Object.freeze(['counter', 'homodyne-x', 'homodyne-y', 'unread']);
  const SEED_RANGE = Object.freeze([1, 999]);
  const THIN = 10;                                         // records 1 to 10 are kept whole and drawn
  const FRAMES = Object.freeze({
    t: Object.freeze([0, 5]),
    counts: Object.freeze([-0.05, 1.05]),
    record: Object.freeze([-8, 8]),
    population: Object.freeze([-0.02, 1.02]),
    bloch: Object.freeze([-1.05, 1.05])
  });
  const READOUT_DECIMALS = 4;
  const GRID_TOL = 1e-9;                                   // a knob value within this of its grid is snapped to it
  const SQRT2 = Math.SQRT2;
  const SQRT_2_OVER_E = Math.sqrt(2 / Math.E);             // sup of e^{-x^2/4}|x|
  const FOUR_OVER_E = 4 / Math.E;                          // sup of e^{-x^2/4} x^2
  const MAX_PROPOSALS = 100000;

  const DEFAULTS = Object.freeze({ theta: 0.5, phi: 0, meas: 'counter', eps: 1, dt: 0.01, nrec: 1, seed: 1 });

  // The notes, each shown exactly when its condition holds
  const NOTES = Object.freeze({
    ground: 'From $|0\\rangle$ nothing happens: $\\hat M_1|0\\rangle=0$, so the meter always leaves in vacuum. No click is possible, and homodyne readings have zero mean.',
    lossy: 'With $\\varepsilon<1$ a quiet interval may hide a lost photon, so the quiet state is a mixture and its Bloch length drops below one.',
    blind: 'With $\\varepsilon=0$ nothing reaches the detector: the readings carry no information, and every record\'s state is the unread average.',
    'homodyne-x': 'The record never jumps. Each reading is vacuum noise of unit variance with the small mean $\\sqrt\\varepsilon\\,\\sin\\lambda\\,m_x$, so the signal shows only in the integrated record $R$.',
    'homodyne-y': 'The record never jumps. Each reading is vacuum noise of unit variance with the small mean $\\sqrt\\varepsilon\\,\\sin\\lambda\\,m_y$, so the signal shows only in the integrated record $R$.',
    unread: 'The meter is not read, so there is no record, and every record is the average: the dashed curves.',
    single: 'Press Draw a new record for another record from the same state, or raise Records to average.',
    clamped: 'Some values of $R$ lie outside the frame $[-8,8]$ and are drawn at its edge.'
  });
  const NO_RECORD = Object.freeze(['The meter is not read,', 'so there is no record.']);

  const READOUTS = Object.freeze([
    ['first-click', 'First click of record 1'],
    ['clicked-fraction', 'Records with a click by 5'],
    ['expected-fraction', 'Expected fraction with a click'],
    ['record-population', 'Record 1: excited population at T1'],
    ['mean-population', 'Mean of records at T1'],
    ['unread-population', 'Unread meter at T1'],
    ['record-length', 'Record 1: Bloch length at T1']
  ]);
  const READOUT_IDS = Object.freeze(READOUTS.map(r => r[0]));
  const READOUT_LABELS = Object.freeze(Object.fromEntries(READOUTS));
  const NO_CLICK = 'none by 5';

  // ---------------------------------------------------------------------------
  // Formats: four decimals, U+2212 for negatives, never a negative zero
  // ---------------------------------------------------------------------------

  function formatDecimals(value, digits = READOUT_DECIMALS) {
    if (!Number.isFinite(value)) throw new RangeError('formatDecimals needs a finite value');
    const s = Math.abs(value).toFixed(digits);
    return Number(s) === 0 || value >= 0 ? s : MINUS + s;
  }

  // ---------------------------------------------------------------------------
  // The record number and its streams
  // ---------------------------------------------------------------------------

  // The button Draw a new record: 1, 2, ..., 999, then 1 again
  const nextSeed = seed => (seed % SEED_RANGE[1]) + 1;

  // A 32-bit finalizer (murmur3), so that nearby record numbers start far apart
  function mix32(h) {
    h >>>= 0;
    h ^= h >>> 16; h = Math.imul(h, 0x85EBCA6B);
    h ^= h >>> 13; h = Math.imul(h, 0xC2B2AE35);
    h ^= h >>> 16;
    return h >>> 0;
  }
  // The starting state of the stream of record k under the record number `seed`
  const streamState = (seed, k) => mix32((Math.imul(seed, 0x9E3779B1) ^ Math.imul(k, 0x85EBCA77)) >>> 0);

  // mulberry32 from a given state
  function mulberry32(state) {
    let a = state >>> 0;
    return function next() {
      a = (a + 0x6D2B79F5) | 0;
      let t = Math.imul(a ^ (a >>> 15), 1 | a);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }
  // The stream of record k: uniforms in [0, 1) and standard normals by Box-Muller, the second of each pair kept for
  // the next call
  function stream(seed, k) {
    const uniform = mulberry32(streamState(seed, k));
    let spare = 0, hasSpare = false;
    function normal() {
      if (hasSpare) { hasSpare = false; return spare; }
      const r = Math.sqrt(-2 * Math.log(1 - uniform())), phase = 2 * Math.PI * uniform();
      spare = r * Math.sin(phase); hasSpare = true;
      return r * Math.cos(phase);
    }
    return { uniform, normal };
  }

  // ---------------------------------------------------------------------------
  // Parameters
  // ---------------------------------------------------------------------------

  // cos(pi x) and sin(pi x), exact at multiples of 1/2
  function cospi(x) {
    const m = 2 * x;
    if (Number.isInteger(m)) return [1, 0, -1, 0][((m % 4) + 4) % 4];
    return Math.cos(Math.PI * x);
  }
  function sinpi(x) {
    const m = 2 * x;
    if (Number.isInteger(m)) return [0, 1, 0, -1][((m % 4) + 4) % 4];
    return Math.sin(Math.PI * x);
  }
  function snap(value, steps) {
    const k = Math.round(value * steps);
    return Math.abs(value - k / steps) <= GRID_TOL ? k / steps : value;
  }
  function inRange(value, lo, hi, name) {
    if (value < lo - GRID_TOL || value > hi + GRID_TOL) throw new RangeError(`${name} must lie in [${lo}, ${hi}]`);
    return Math.min(hi, Math.max(lo, value));
  }

  // Card values, checked, and everything that follows from them
  function parameters(params = {}) {
    if (params === null || typeof params !== 'object') throw new TypeError('parameters must be an object');
    for (const key of Object.keys(params)) if (!Object.hasOwn(DEFAULTS, key)) throw new RangeError(`Unknown parameter ${key}`);
    const p = { ...DEFAULTS, ...params };
    for (const key of ['theta', 'phi', 'eps', 'seed']) if (typeof p[key] !== 'number' || !Number.isFinite(p[key])) throw new TypeError(`${key} must be a finite number`);
    if (!MEAS_CHOICES.includes(p.meas)) throw new RangeError('meas must be counter, homodyne-x, homodyne-y or unread');
    if (!DT_CHOICES.includes(p.dt)) throw new RangeError('dt must be one of 0.1, 0.05, 0.02, 0.01, 0.005');
    if (!NREC_CHOICES.includes(p.nrec)) throw new RangeError('nrec must be one of 1, 10, 100, 1000');
    const theta = inRange(snap(p.theta, THETA_STEPS), 0, 1, 'theta');
    const phi = inRange(snap(p.phi, PHI_STEPS), 0, 2, 'phi');
    const eps = inRange(snap(p.eps, EPS_STEPS), 0, 1, 'eps');
    const seed = Math.round(p.seed);
    if (Math.abs(p.seed - seed) > GRID_TOL || seed < SEED_RANGE[0] || seed > SEED_RANGE[1]) throw new RangeError('seed must be an integer from 1 to 999');
    const meas = p.meas, dt = p.dt, lambda = Math.sqrt(dt / T1);
    const c = Math.cos(lambda), sl = Math.sin(lambda);
    const amp0 = cospi(theta / 2), amp1 = sinpi(theta / 2);           // cos(theta/2), sin(theta/2)
    const b0r = amp0 * amp1 * cospi(phi), b0i = -amp0 * amp1 * sinpi(phi);   // rho01(0) = cos sin e^{-i phi}
    // u = -i e^{-i vartheta}: 1 for vartheta = -pi/2 (reads m_x), -i for vartheta = 0 (reads m_y)
    const u = meas === 'homodyne-y' ? [0, -1] : [1, 0];
    return {
      theta, phi, meas, eps, dt, nrec: p.nrec, seed,
      counter: meas === 'counter', homodyne: meas === 'homodyne-x' || meas === 'homodyne-y', unread: meas === 'unread',
      lambda, c, sl, s2: sl * sl, sqrtEps: Math.sqrt(eps), sqrtDt: Math.sqrt(dt),
      nMax: Math.round(T_MAX / dt), nRead: Math.round(T_READ / dt),
      amp0, amp1, w0: amp0 * amp0, w1: amp1 * amp1, b0r, b0i,
      mx0: 2 * b0r, my0: -2 * b0i, mz0: amp0 * amp0 - amp1 * amp1,
      ur: u[0], ui: u[1]
    };
  }

  // ---------------------------------------------------------------------------
  // The exact step and the four updates
  // ---------------------------------------------------------------------------

  // M0 and M1 as 2 x 2 complex matrices on (|0>, |1>): [row][column] = [re, im]
  function operators(dt) {
    if (!DT_CHOICES.includes(dt)) throw new RangeError('dt must be one of the listed steps');
    const lambda = Math.sqrt(dt / T1), c = Math.cos(lambda), s = Math.sin(lambda);
    return {
      lambda,
      M0: [[[1, 0], [0, 0]], [[0, 0], [c, 0]]],
      M1: [[[0, 0], [0, -s]], [[0, 0], [0, 0]]]            // -i sin(lambda) |0><1|
    };
  }

  // The states below are {a, d, br, bi}: rho00, rho11 and rho01 = br + i bi; each update changes its state in place
  // and leaves it normalized.
  // Not read: M0 rho M0^dag + M1 rho M1^dag
  function unreadStep(st, c, s2) {
    st.a += s2 * st.d; st.br *= c; st.bi *= c; st.d *= c * c;
  }
  // Counter, quiet: [M0 rho M0^dag + (1 - eps) M1 rho M1^dag]/trace, the trace being 1 - p_click
  function quietStep(st, eps, c, s2) {
    const a = st.a + (1 - eps) * s2 * st.d, d = c * c * st.d, tr = a + d;
    st.a = a / tr; st.d = d / tr; st.br = c * st.br / tr; st.bi = c * st.bi / tr;
  }
  // Counter, click: |0><0|
  function clickStep(st) {
    st.a = 1; st.d = 0; st.br = 0; st.bi = 0;
  }
  // Homodyne reading x: [(M0 + c M1) rho (M0 + c M1)^dag + (1 - eps) M1 rho M1^dag]/trace, the trace being
  // A + B x + C x^2. With k = -i sin(lambda) c = sqrt(eps) sin(lambda) x u, M0 + c M1 = [[1, k], [0, cos lambda]].
  function homodyneStep(st, x, eps, c, sl, ur, ui) {
    const g = Math.sqrt(eps) * sl * x, kr = g * ur, ki = g * ui;
    const a = st.a + 2 * (kr * st.br + ki * st.bi) + (kr * kr + ki * ki) * st.d + (1 - eps) * sl * sl * st.d;
    const br = c * (st.br + kr * st.d), bi = c * (st.bi + ki * st.d), d = c * c * st.d, tr = a + d;
    st.a = a / tr; st.br = br / tr; st.bi = bi / tr; st.d = d / tr;
  }
  // The coefficients of the homodyne density g(x)^2 [A + B x + C x^2]; B is the mean reading
  function coefficients(st, eps, sl, ur, ui) {
    const C = eps * sl * sl * st.d;
    return { A: st.a + st.d - C, B: 2 * Math.sqrt(eps) * sl * (ur * st.br + ui * st.bi), C };
  }
  const g2 = x => Math.exp(-x * x / 2) / Math.sqrt(2 * Math.PI);
  // The density of one homodyne reading for a state and a setting (meas homodyne-x or homodyne-y)
  function density(x, st, eps, lambda, meas) {
    const u = meas === 'homodyne-y' ? [0, -1] : [1, 0], { A, B, C } = coefficients(st, eps, Math.sin(lambda), u[0], u[1]);
    return g2(x) * (A + B * x + C * x * x);
  }
  // One homodyne reading, exactly, by rejection from the normal proposal of variance 2: accept with probability
  // sqrt(2) e^{-x^2/4} (A + B x + C x^2)/K, with K = sqrt(2)(A + |B| sqrt(2/e) + 4C/e) a bound of that ratio
  function sampleReading(A, B, C, rng) {
    const K = SQRT2 * (A + Math.abs(B) * SQRT_2_OVER_E + FOUR_OVER_E * C);
    for (let tries = 0; tries < MAX_PROPOSALS; tries++) {
      const x = SQRT2 * rng.normal();
      if (rng.uniform() * K < SQRT2 * Math.exp(-x * x / 4) * (A + B * x + C * x * x)) return x;
    }
    throw new Error('the homodyne sampler did not accept a reading');
  }
  // The exported single update: a copy of the state after one interval with the given outcome (counter: true for
  // a click; homodyne: the reading x; unread: ignored)
  function update(state, outcome, eps, lambda, meas) {
    const st = { a: state.a, d: state.d, br: state.br, bi: state.bi }, c = Math.cos(lambda), sl = Math.sin(lambda);
    if (meas === 'counter') { if (outcome) clickStep(st); else quietStep(st, eps, c, sl * sl); }
    else if (meas === 'unread') unreadStep(st, c, sl * sl);
    else homodyneStep(st, outcome, eps, c, sl, meas === 'homodyne-y' ? 0 : 1, meas === 'homodyne-y' ? -1 : 0);
    return st;
  }

  // ---------------------------------------------------------------------------
  // One record
  // ---------------------------------------------------------------------------

  // Record k of a setting. With keep, the series on the grid t_N = N dt, N = 0..nMax: rho00, rho11, rho01 and the
  // record value (the counts so far c_N, or R_N) and, for homodyne, the signal part S_N. With acc, the record's rho11
  // and value are added to acc.r11 and acc.value. firstClick is the interval N of the click (its time is
  // t_{N+1}), or -1 for none.
  function runRecord(s, k, keep = true, acc = null) {
    const n = s.nMax, eps = s.eps, c = s.c, sl = s.sl, s2 = s.s2, ur = s.ur, ui = s.ui;
    const rng = s.unread ? null : stream(s.seed, k);
    const st = { a: s.w0, d: s.w1, br: s.b0r, bi: s.b0i };
    const out = keep ? {
      r00: new Float64Array(n + 1), r11: new Float64Array(n + 1), rr: new Float64Array(n + 1), ri: new Float64Array(n + 1),
      value: new Float64Array(n + 1), signal: s.homodyne ? new Float64Array(n + 1) : null
    } : null;
    let value = 0, signal = 0, click = -1, readings = 0;
    for (let N = 0; ; N++) {
      if (out) {
        out.r00[N] = st.a; out.r11[N] = st.d; out.rr[N] = st.br; out.ri[N] = st.bi; out.value[N] = value;
        if (out.signal) out.signal[N] = signal;
      }
      if (acc) { acc.r11[N] += st.d; acc.value[N] += value; }
      if (N === n) break;
      if (s.counter) {
        if (click < 0) {
          const p = eps * s2 * st.d;
          if (p > 0 && rng.uniform() < p) { click = N; clickStep(st); value = 1; }
          else quietStep(st, eps, c, s2);
        }
      } else if (s.homodyne) {
        const C = eps * s2 * st.d, A = st.a + st.d - C, B = 2 * s.sqrtEps * sl * (ur * st.br + ui * st.bi);
        const x = sampleReading(A, B, C, rng);
        readings++;
        value += s.sqrtDt * x; signal += s.sqrtDt * B;
        homodyneStep(st, x, eps, c, sl, ur, ui);
      } else unreadStep(st, c, s2);
    }
    return { k, firstClick: click, clickTime: click >= 0 ? (click + 1) * s.dt : null, readings, value, signal, final: { ...st }, series: out };
  }
  // Record k of the card's parameters, with its series
  const record = (params, k) => runRecord(parameters(params), k, true);

  // ---------------------------------------------------------------------------
  // The unread reference and the expectations, in closed form
  // ---------------------------------------------------------------------------

  function closedForms(s) {
    const n = s.nMax, out = {
      r11: new Float64Array(n + 1), r01r: new Float64Array(n + 1), r01i: new Float64Array(n + 1),
      mx: new Float64Array(n + 1), my: new Float64Array(n + 1), mz: new Float64Array(n + 1),
      counts: new Float64Array(n + 1), R: new Float64Array(n + 1)
    };
    const mq0 = s.meas === 'homodyne-y' ? s.my0 : s.mx0, gain = s.sqrtDt * s.sqrtEps * s.sl * mq0;
    let geometric = 0;                                    // sum_{k<N} cos^k(lambda)
    for (let N = 0; N <= n; N++) {
      const cN = Math.pow(s.c, N), c2N = cN * cN;
      out.r11[N] = s.w1 * c2N;
      out.r01r[N] = s.b0r * cN; out.r01i[N] = s.b0i * cN;
      out.mx[N] = s.mx0 * cN; out.my[N] = s.my0 * cN; out.mz[N] = 1 - 2 * s.w1 * c2N;
      out.counts[N] = s.eps * s.w1 * (1 - c2N);
      out.R[N] = gain * geometric;
      geometric += cN;
    }
    return out;
  }

  // ---------------------------------------------------------------------------
  // Notes
  // ---------------------------------------------------------------------------

  function notesFor(s, clamped = false) {
    const out = [];
    if (s.theta === 0) out.push('ground');
    if (s.unread) out.push('unread');
    else {
      if (s.eps === 0) out.push('blind');
      else if (s.counter && s.eps < 1 && s.theta > 0) out.push('lossy');
      if (s.homodyne) out.push(s.meas);
      if (s.nrec === 1) out.push('single');
    }
    if (clamped) out.push('clamped');
    return out;
  }

  // ---------------------------------------------------------------------------
  // The curves
  // ---------------------------------------------------------------------------

  // The path of a record's series on the grid; a counter's click in the interval from N to N + 1 is drawn as a
  // vertical step at t_{N+1}: the value before the click is held to t_{N+1}
  function pathOf(times, ys, click = -1, clampTo = null) {
    const out = [];
    let clamped = 0;
    const y = v => {
      if (!clampTo) return v;
      if (v < clampTo[0]) { clamped++; return clampTo[0]; }
      if (v > clampTo[1]) { clamped++; return clampTo[1]; }
      return v;
    };
    for (let N = 0; N < times.length; N++) {
      if (click >= 0 && N === click + 1) out.push([times[N], y(ys[click])]);
      out.push([times[N], y(ys[N])]);
    }
    out.clamped = clamped;
    return out;
  }
  const blochOf = series => {
    const n = series.r11.length, mx = new Float64Array(n), my = new Float64Array(n), mz = new Float64Array(n), len = new Float64Array(n);
    for (let N = 0; N < n; N++) {
      mx[N] = 2 * series.rr[N]; my[N] = -2 * series.ri[N]; mz[N] = series.r00[N] - series.r11[N];
      len[N] = Math.hypot(mx[N], my[N], mz[N]);
    }
    return { mx, my, mz, len };
  };

  // ---------------------------------------------------------------------------
  // One update of the lab
  // ---------------------------------------------------------------------------

  function compute(params = {}) {
    const s = parameters(params), n = s.nMax, NR = s.nRead;
    const times = new Float64Array(n + 1);
    for (let N = 0; N <= n; N++) times[N] = N * s.dt;
    // The records: an unread meter gives every record the same state, so one record stands for all
    const count = s.unread ? 1 : s.nrec;
    const acc = { r11: new Float64Array(n + 1), value: new Float64Array(n + 1) };
    const kept = [];
    let clicked = 0;
    for (let k = 1; k <= count; k++) {
      const r = runRecord(s, k, k <= THIN, acc);
      if (r.firstClick >= 0) clicked++;
      if (k <= THIN) kept.push(r);
    }
    const mean = { r11: acc.r11.map(v => v / count), value: acc.value.map(v => v / count) };
    const ref = closedForms(s), first = kept[0], bloch = blochOf(first.series);
    const thinCount = s.unread ? 0 : Math.min(THIN, s.nrec) - 1;
    const thin = kept.slice(1, 1 + thinCount);

    const values = {
      firstClickTime: s.counter ? first.clickTime : null,
      clickedFraction: s.counter ? clicked / count : null,
      expectedFraction: s.counter ? ref.counts[n] : null,
      recordPopulation: first.series.r11[NR],
      meanPopulation: s.nrec > 1 ? mean.r11[NR] : null,
      unreadPopulation: ref.r11[NR],
      recordLength: bloch.len[NR],
      recordValueEnd: first.series.value[n],
      meanValueEnd: mean.value[n],
      expectedValueEnd: s.counter ? ref.counts[n] : s.homodyne ? ref.R[n] : null,
      signalEnd: s.homodyne ? first.series.signal[n] : null,
      clicked, records: count, tRead: times[NR], nRead: NR, nMax: n
    };

    const readouts = [];
    const push = (id, value, extra = {}) => readouts.push({ id, label: READOUT_LABELS[id], value, ...extra });
    if (s.counter) {
      if (values.firstClickTime === null) push('first-click', NO_CLICK);
      else push('first-click', formatDecimals(values.firstClickTime), { units_tex: 'T_1' });
      push('clicked-fraction', formatDecimals(values.clickedFraction));
      push('expected-fraction', formatDecimals(values.expectedFraction));
    }
    push('record-population', formatDecimals(values.recordPopulation));
    if (values.meanPopulation !== null) push('mean-population', formatDecimals(values.meanPopulation));
    push('unread-population', formatDecimals(values.unreadPopulation));
    push('record-length', formatDecimals(values.recordLength));

    // The curves, as [t, y] points
    const grid = ys => Array.from(times, (t, N) => [t, ys[N]]);
    const clickOf = r => (s.counter ? r.firstClick : -1);
    let record = null, clampedPoints = 0;
    if (s.counter) {
      record = {
        kind: 'counts', frame: FRAMES.counts,
        record1: pathOf(times, first.series.value, clickOf(first)),
        thin: thin.map(r => pathOf(times, r.series.value, clickOf(r))),
        mean: s.nrec > 1 ? grid(mean.value) : null,
        expected: grid(ref.counts), signal: null
      };
    } else if (s.homodyne) {
      const F = FRAMES.record;
      const record1 = pathOf(times, first.series.value, -1, F), thinPaths = thin.map(r => pathOf(times, r.series.value, -1, F));
      clampedPoints = record1.clamped + thinPaths.reduce((sum, p) => sum + p.clamped, 0);
      const meanPath = s.nrec > 1 ? pathOf(times, mean.value, -1, F) : null;
      if (meanPath) clampedPoints += meanPath.clamped;
      record = {
        kind: 'integrated', frame: F,
        record1, thin: thinPaths, mean: meanPath,
        expected: pathOf(times, ref.R, -1, F), signal: pathOf(times, first.series.signal, -1, F)
      };
    }
    const population = {
      record1: pathOf(times, first.series.r11, clickOf(first)),
      thin: thin.map(r => pathOf(times, r.series.r11, clickOf(r))),
      mean: s.nrec > 1 && !s.unread ? grid(mean.r11) : null,
      unread: grid(ref.r11)
    };
    const c1 = clickOf(first);
    const blochPlot = {
      mx: pathOf(times, bloch.mx, c1), my: pathOf(times, bloch.my, c1), mz: pathOf(times, bloch.mz, c1),
      length: pathOf(times, bloch.len, c1),
      unreadMx: grid(ref.mx), unreadMy: grid(ref.my), unreadMz: grid(ref.mz)
    };
    const noteIds = notesFor(s, clampedPoints > 0);

    return {
      params: { theta: s.theta, phi: s.phi, meas: s.meas, eps: s.eps, dt: s.dt, nrec: s.nrec, seed: s.seed },
      settings: s, values, readouts, notes: noteIds,
      note: noteIds.map(id => `<p>${NOTES[id]}</p>`).join(''),
      clampedPoints, thinCount,
      plots: { times, record, population, bloch: blochPlot, noRecord: s.unread ? NO_RECORD : null }
    };
  }

  return {
    MINUS, IDS, DEFAULTS, T1, T_MAX, T_READ, THETA_STEPS, PHI_STEPS, EPS_STEPS, DT_CHOICES, NREC_CHOICES, MEAS_CHOICES,
    SEED_RANGE, THIN, FRAMES, READOUT_DECIMALS, GRID_TOL, NOTES, NO_RECORD, READOUTS, READOUT_IDS, READOUT_LABELS, NO_CLICK,
    formatDecimals, nextSeed, mix32, streamState, mulberry32, stream, parameters, operators,
    unreadStep, quietStep, clickStep, homodyneStep, coefficients, density, sampleReading, update,
    runRecord, record, closedForms, notesFor, pathOf, compute
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // The view of the monitored-qubit lab. Three SDK plots on full rows: the detection record (the counts so far for
  // a photon counter, the integrated record R for homodyne), the excited population, and the Bloch components of
  // record 1. Record 1 is solid and thick, records 2 to 10 thin, the mean of all records thick in the accent color,
  // the unread meter and the expectations dashed (6 4), the signal part S and the Bloch length dotted (2 3). Every
  // legend entry carries a sample of its line, so color never carries meaning alone. The button Draw a new record
  // changes only the record number.

  const MINUS = '−';
  const SVG_NS = 'http://www.w3.org/2000/svg';
  const DASHED = '6 4', DOTTED = '2 3';

  StudyLab.register('photon-monitor', function mount(root, ctx) {
    const model = ctx.model, doc = root.ownerDocument || document;
    const make = (tag, parent, className, text) => {
      const e = doc.createElement(tag);
      if (className) e.className = className;
      if (text !== undefined) e.textContent = text;
      if (parent) parent.appendChild(e);
      return e;
    };
    const layout = ctx.layout(root);
    ctx.controls.fromCard(layout.controls);

    // The button, after the knobs and before the presets
    const drawBox = make('div', null, 'lab-draw');
    Object.assign(drawBox.style, { display: 'flex', flexWrap: 'wrap', gap: '6px', margin: '0 0 22px', gridColumn: '1 / -1' });
    const drawButton = ctx.controls.button(drawBox, {
      label: 'Draw a new record',
      onClick: () => ctx.state.set('seed', model.nextSeed(ctx.state.get('seed')))
    });
    const DRAW_TIP = 'Draw new random readings for the same state and settings: the record number goes up by one.';
    const UNREAD_TIP = 'The meter is not read, so every record is the same and there is nothing new to draw.';
    const presets = layout.controls.querySelector && layout.controls.querySelector(':scope > .presets');
    if (presets) layout.controls.insertBefore(drawBox, presets); else layout.controls.appendChild(drawBox);

    // The plots: the two record frames share the first row, one of them shown
    const cell = () => { const c = make('div', layout.plots, 'lab-plot-cell'); c.style.minWidth = '0'; return c; };
    const recordCell = cell(), [T0, T1] = model.FRAMES.t;
    const time = { label: 't/T₁', domain: [T0, T1] };
    const plots = {
      counts: ctx.plot(recordCell, { title: 'Detection record', x: time, y: { label: 'Counts so far', domain: model.FRAMES.counts.slice() } }),
      integrated: ctx.plot(recordCell, { title: 'Detection record', x: time, y: { label: 'Integrated record R', domain: model.FRAMES.record.slice() } }),
      population: ctx.plot(cell(), { title: 'Excited population', x: time, y: { label: 'ρ₁₁ = ⟨σ₊σ₋⟩', domain: model.FRAMES.population.slice() } }),
      bloch: ctx.plot(cell(), { title: 'Bloch components of record 1', x: time, y: { label: 'Bloch component', domain: model.FRAMES.bloch.slice() } })
    };
    const figureOf = plot => (plot.svg && plot.svg.parentElement) || null;

    // The legend under a plot: one entry per series that has a label, each with a sample of its line
    function legend(plot, series) {
      const figure = figureOf(plot), box = figure && figure.querySelector && figure.querySelector('.plot-legend');
      if (!box) return;
      box.replaceChildren();
      for (const s of series) {
        if (s.legend === false || !s.label) continue;
        const item = make('span', box, 'legend-item'), svg = doc.createElementNS(SVG_NS, 'svg');
        svg.setAttribute('viewBox', '0 0 30 10'); svg.setAttribute('aria-hidden', 'true'); svg.setAttribute('focusable', 'false');
        Object.assign(svg.style, { width: '30px', height: '10px', minWidth: '30px', flex: '0 0 30px' });
        const line = doc.createElementNS(SVG_NS, 'path');
        line.setAttribute('d', 'M 0 5 H 30'); line.setAttribute('fill', 'none'); line.setAttribute('stroke', `var(--plot-${s.role})`);
        line.setAttribute('stroke-width', String(s.width || 2)); if (s.dash) line.setAttribute('stroke-dasharray', s.dash);
        svg.appendChild(line);
        item.appendChild(svg);
        make('span', item, '', s.label);
      }
    }
    // Tick numerals with a true minus sign
    function minus(plot) {
      if (!plot.svg || !plot.svg.querySelectorAll) return;
      for (const t of plot.svg.querySelectorAll('.plot-axis text')) if (/^-\d/.test(t.textContent)) t.textContent = MINUS + t.textContent.slice(1);
    }
    function show(plot, series, annotations = []) { plot.update(series, annotations); legend(plot, series); minus(plot); }
    function setHidden(plot, hidden) { const f = figureOf(plot); if (f) f.hidden = hidden; }

    // Record 1, records 2 to 10 (one legend entry), the mean, then the references
    function recordSeries(paths, base, n, extra) {
      const out = [{ id: base + '-1', label: 'record 1', role: 'primary', kind: 'line', width: 2, points: paths.record1 }];
      paths.thin.forEach((points, j) => out.push({
        id: `${base}-${j + 2}`, label: j === 0 ? (paths.thin.length === 1 ? 'record 2' : `records 2 to ${paths.thin.length + 1}`) : '',
        legend: j === 0 ? undefined : false, role: 'secondary', kind: 'line', width: 1, points
      }));
      if (paths.mean) out.push({ id: base + '-mean', label: `mean of ${n} records`, role: 'accent', kind: 'line', width: 2, points: paths.mean });
      return out.concat(extra);
    }

    let destroyed = false, last = null;
    function draw() {
      if (destroyed) return;
      const r = model.compute(ctx.state.all()), P = r.plots, n = r.params.nrec;
      last = r;
      // The detection record
      const integrated = Boolean(P.record) && P.record.kind === 'integrated';
      setHidden(plots.counts, integrated); setHidden(plots.integrated, !integrated);
      if (!P.record) {
        show(plots.counts, [], P.noRecord.map((text, i) => ({ type: 'label', x: 0.2, y: 0.7 - 0.17 * i, text })));
      } else if (!integrated) {
        show(plots.counts, recordSeries(P.record, 'counts', n, [
          { id: 'counts-expected', label: 'expected count', role: 'reference', kind: 'line', width: 2, dash: DASHED, points: P.record.expected }
        ]));
      } else {
        show(plots.integrated, recordSeries(P.record, 'R', n, [
          { id: 'R-expected', label: 'expected E[R]', role: 'reference', kind: 'line', width: 2, dash: DASHED, points: P.record.expected },
          { id: 'R-signal', label: 'signal part S of record 1', role: 'bound', kind: 'line', width: 2, dash: DOTTED, points: P.record.signal }
        ]));
      }
      // The excited population
      show(plots.population, recordSeries(P.population, 'population', n, [
        { id: 'population-unread', label: 'meter not read', role: 'reference', kind: 'line', width: 2, dash: DASHED, points: P.population.unread }
      ]));
      // The Bloch components of record 1 and of the unread meter
      const B = P.bloch;
      show(plots.bloch, [
        { id: 'mx', label: 'm_x, record 1', role: 'primary', kind: 'line', width: 2, points: B.mx },
        { id: 'my', label: 'm_y, record 1', role: 'secondary', kind: 'line', width: 2, points: B.my },
        { id: 'mz', label: 'm_z, record 1', role: 'tertiary', kind: 'line', width: 2, points: B.mz },
        { id: 'mx-unread', label: 'm_x, not read', role: 'primary', kind: 'line', width: 1.5, dash: DASHED, points: B.unreadMx },
        { id: 'my-unread', label: 'm_y, not read', role: 'secondary', kind: 'line', width: 1.5, dash: DASHED, points: B.unreadMy },
        { id: 'mz-unread', label: 'm_z, not read', role: 'tertiary', kind: 'line', width: 1.5, dash: DASHED, points: B.unreadMz },
        { id: 'length', label: 'Bloch length |m|, record 1', role: 'bound', kind: 'line', width: 2, dash: DOTTED, points: B.length }
      ]);
      ctx.readouts(layout.readouts, r.readouts);
      ctx.notes(layout.notes, r.note);
      drawButton.disabled = r.settings.unread;
      drawButton.title = r.settings.unread ? UNREAD_TIP : DRAW_TIP;
    }
    if (layout.notes.setAttribute) { layout.notes.setAttribute('role', 'status'); layout.notes.setAttribute('aria-live', 'polite'); }
    const unsubscribe = ctx.state.onChange(draw);
    draw();
    return {
      destroy() { destroyed = true; unsubscribe(); last = null; },
      // For the checks
      plots, button: drawButton, get last() { return last; }
    };
  });
})();

}).call(window);
