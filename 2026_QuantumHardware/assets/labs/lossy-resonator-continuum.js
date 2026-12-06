/* lossy-resonator-continuum: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['lossy-resonator-continuum'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // A resistor made of modes. The node of the RC example, or the parallel RLC resonator with the resonator on,
  // whose resistor is replaced by a lossless line of characteristic impedance R and length D, shorted at its far
  // end. Course's sign: a signal varies as e^{-i omega t}, a capacitor has Y_C = -i omega C, an inductor
  // Y_L = i/(omega L), and the shorted line adds i cot(omega tau)/R with the one-way delay tau = D/v:
  //
  //   Y(omega)/i = -omega C + s/(omega L) + cot(omega tau)/R,        s = 1 with the resonator on, 0 with it off
  //
  // The roots. Between consecutive poles of the cotangent, omega tau in (m pi, (m + 1) pi), m = 0, 1, ..., Y has
  // exactly one zero, which solves the phase equation
  //
  //   omega tau - m pi = atan2(1, R (omega C - s/(omega L))),
  //
  // the condition cot(omega tau) = R (omega C - s/(omega L)) written without the poles of the cotangent. Its left
  // side less its right side increases from a negative to a positive value across the interval, with slope
  // tau + R (C + s/(omega^2 L))/(1 + x^2) >= tau. Newton's method on it, kept inside the bracket of the interval (a
  // step that leaves the bracket bisects it instead), converges in a few steps; a bisection then runs from a
  // bracket of a few units in the last place around the Newton root until the midpoint equals an endpoint in
  // binary64, and keeps the endpoint with the smaller residual, the same root that bisection over the whole
  // interval ends on. The modes kept are those with f_k = omega_k/2 pi below 30 GHz; the first root above is kept
  // apart, for the spacing of the highest mode only.
  //
  // The weights. At a simple zero of Y the residue of Z = 1/Y is 1/Y'(omega_k) = i/B_k, with the slope
  // B_k = -[d(Y/i)/d omega] = C + s/(omega_k^2 L) + tau/(R sin^2(omega_k tau)) > 0, and the residue formula gives
  // phi_k^2 = -(i hbar/omega_k) i/B_k = hbar/(omega_k B_k).
  //
  // The kick. After the current impulse q delta(t) at t = 0 the mean voltage at the node is, in units of q/C,
  //
  //   <V(t)>/(q/C) = (2C/hbar) sum_k omega_k phi_k^2 cos(omega_k t) = sum_k (2C/B_k) cos(omega_k t),
  //
  // the real part of the complex sum S(t) = sum_k (2C/B_k) e^{-i omega_k t}. With the resonator off the lower plot
  // shows the real sum against e^{-t/RC}; with it on, |S(t)| against the exponential comparison e^{-gamma t}, gamma = 1/2RC. The
  // drawing samples S on evenly spaced runs: 600 times from 0 to the span, and on the echo windows
  // [m T - RC, m T + (4m + 8) RC] with T = 2D/v, m = 1, 2, ..., that start inside the span, clipped at the span.
  // Windows that overlap are merged into one run, so that no time is summed twice; a run takes 64 samples, or on a
  // run longer than 63 RC/4 steps of exactly RC/4 from its start. A window merged into an earlier one keeps a short
  // run of its own, 64 samples from RC before its return to 8 RC after it, where the corners of the returns and
  // their fine structure lie. For the drawing the span is cut into 1440
  // equal columns, and each column keeps its first and last sample and the samples of its smallest and largest
  // value, in time order: no extremum is lost and the polyline has at most four points per column.
  // On each run every mode turns by a fixed rotation per sample, e^{-i omega (t + dt)} = e^{-i omega t} e^{-i omega dt}:
  // one complex exponential per mode at the start of the run, one for its step, and none inside the loop over
  // the samples. The runs are merged in time order, exact duplicates removed. responseAt(t) sums the cosines and
  // sines directly, for single times.
  //
  // The continuum of the resistor circuit, Z = 1/(1/R - i omega C + i s/(omega L)), from the pairing of the
  // weights with Re Z: the weight per mode spacing (pi omega_k/hbar R) phi_k^2/Delta omega_k, with Delta omega_k
  // the mean of the spacings on either side of mode k and Delta omega_1 = omega_2 - omega_1, against
  // Re Z/R = 1/(1 + R^2 (omega C - s/(omega L))^2). For one band: with the resonator on, the modes within
  // omega_0 +/- 2/RC and their summed flux weight, in units of hbar/(2 omega_0 C), against
  // (hbar/pi) int Re Z/omega d omega over the band, by Gauss-Legendre quadrature; with it off, the modes in
  // 0 < omega < 2/RC and their voltage weight (2C/hbar) sum omega_k phi_k^2 against (2C/pi) int Re Z d omega over
  // the band, which is (2/pi) arctan 2 in closed form.
  //
  // The Foster form. Z = 1/Y has a simple pole at each +omega_k and -omega_k with the residue i/B_k (Y/i is odd in
  // omega), so each pole pair is (i omega/C'_k)/(omega^2 - omega_k^2), a tank of C'_k = B_k/2 in parallel with
  // L'_k = 1/(C'_k omega_k^2), and the node is these tanks in series to the ground. The schematic prints the circuit,
  // up to five of these tanks (the first, the marked mode, nearest omega_0 with the resonator on or nearest 1/RC
  // with it off, with its two neighbors, and the last below 30 GHz) and the resistor circuit, with the values of
  // the knobs.
  //
  // The regime. The linewidth kappa/2 pi = 1/(2 pi RC) against the bare-line spacing v/2D: their ratio
  // N_kappa = kappa D/(pi v) counts the line modes inside one linewidth, and 2 pi N_kappa = kappa 2D/v counts the
  // energy decay times before the first return.
  //
  // The roots and weights are cached per (D, R, s): compute(params, previous) borrows them from a previous result
  // with the same key, so that a change of the span only sums again. Pure arithmetic: no DOM, no storage, no
  // randomness, no clock.

  const MINUS = '\u2212';
  const IDS = Object.freeze(['D', 'R', 'res', 'span']);

  // ---------------------------------------------------------------------------
  // Constants (SI units unless the name says otherwise)
  // ---------------------------------------------------------------------------

  const C_PF = 0.5;                                    // pF, the node capacitor
  const L_NH = 1.4072;                                 // nH, the inductor of the resonator
  const V_M_PER_S = 1.2e8;                             // m/s, the speed on the line
  const F_CEIL_GHZ = 30;                               // GHz, the modes below it are summed
  const HBAR = 1.054571817e-34;                        // J s
  const D_MIN_M = 1.2;                                 // m, the shortest line
  const D_STOPS_PER_DECADE = 10;                       // the stops 1.2 x 10^(m/10) m
  const D_STOP_COUNT = 21;                             // m = 0, ..., 20
  const R_RANGE_KOHM = Object.freeze([0.5, 20]);
  const R_STEP_KOHM = 0.1;
  const SPANS_NS = Object.freeze([20, 50, 100, 250, 500, 1000, 2500]);
  const SAMPLES = 600;                                 // evenly spaced from 0 to the span
  const ECHO_SAMPLES = 64;                             // more on each window
  const ECHO_LEAD_RC = 1;                              // a window opens RC before m T
  const ECHO_BASE_RC = 8;                              // and closes (4m + 8) RC after it
  const ECHO_GROWTH_RC = 4;
  const ECHO_STEP_RC = 0.25;                           // at most RC/4 between the samples of a window
  const ONSET_RC = 8;                                  // each merged return's own samples reach 8 RC past it
  const BAND_HALF_WIDTH_RC = 2;                        // the band omega_0 +/- 2/RC, or 0 < omega < 2/RC
  const WEIGHTS_FRAME_ON_GHZ = Object.freeze([5.5, 6.5]);
  const WEIGHTS_FRAME_OFF_GHZ = Object.freeze([0, 0.5]);
  const WEIGHTS_FRAME_Y = Object.freeze([0, 1.1]);
  const RESPONSE_FRAME_OFF = Object.freeze([-1.1, 1.1]);
  const RESPONSE_FRAME_ON = Object.freeze([0, 1.1]);
  const BUDGET_MS = 100;                               // per update in Node, at every reachable setting
  const COLUMNS = 1440;                                // drawing columns across the span
  const CONTINUUM_SAMPLES = 1201;                      // the continuum curve across the weights frame
  const QUADRATURE_PANELS = 64;                        // Gauss-Legendre panels over the band
  const QUADRATURE_TOL = 1e-10;                        // relative
  const DEFAULTS = Object.freeze({ D: 12, R: 5, res: true, span: 250 });

  const GHZ = 1e9, MHZ = 1e6, NS = 1e-9, KOHM = 1e3;
  const C = C_PF * 1e-12;                              // F
  const L = L_NH * 1e-9;                               // H
  const V = V_M_PER_S;
  const OMEGA_0 = 1 / Math.sqrt(L * C);                // rad/s
  const F0_GHZ = OMEGA_0 / (2 * Math.PI) / GHZ;        // 6.0001 GHz
  const OMEGA_CEIL = 2 * Math.PI * F_CEIL_GHZ * GHZ;   // rad/s
  // The 21 line lengths, 1.2 x 10^(m/10) m; m = 0, 10 and 20 give exactly 1.2, 12 and 120
  const D_STOPS = Object.freeze(Array.from({ length: D_STOP_COUNT }, (_, m) => D_MIN_M * 10 ** (m / D_STOPS_PER_DECADE)));
  if (D_STOPS[0] !== 1.2 || D_STOPS[10] !== 12 || D_STOPS[20] !== 120) throw new Error('the line-length stops 1.2, 12 and 120 m are not exact');
  // Their labels: four significant digits, trailing zeros dropped
  const D_LABELS = Object.freeze(D_STOPS.map(d => String(Number(d.toPrecision(4)))));

  // The defaults, derived
  const TAU_DEFAULT_NS = DEFAULTS.D / V / NS;                      // 100 ns, the one-way delay
  const RC_DEFAULT_NS = DEFAULTS.R * KOHM * C / NS;                // 2.5 ns
  const GAMMA_DEFAULT_PER_NS = 1 / (2 * RC_DEFAULT_NS);            // 0.2 per ns
  const OMEGA_D_DEFAULT = Math.sqrt(OMEGA_0 ** 2 - (GAMMA_DEFAULT_PER_NS / NS) ** 2);   // rad/s
  const Q_DEFAULT = OMEGA_0 * RC_DEFAULT_NS * NS;                  // 94.25
  const KAPPA_DEFAULT_MHZ = 1 / (2 * Math.PI * RC_DEFAULT_NS * NS) / MHZ;            // 63.66 MHz
  const SPACING_DEFAULT_MHZ = V / (2 * DEFAULTS.D) / MHZ;          // 5 MHz
  const RETURN_DEFAULT_NS = 2 * DEFAULTS.D / V / NS;               // 200 ns

  const READOUTS = Object.freeze([
    ['r-linewidth', 'Linewidth $\\kappa/2\\pi$'],
    ['r-spacing', 'Bare-line spacing $v/2D$'],
    ['r-per-linewidth', 'Modes per linewidth $N_\\kappa$'],
    ['r-return', 'Return time $2D/v$'],
    ['r-count', 'Modes below 30 GHz'],
    ['r-band-count', 'Modes in the band'],
    ['r-band-sum', 'Band weight'],
    ['r-weight', 'Band/continuum weight']
  ]);
  const READOUT_IDS = Object.freeze(READOUTS.map(r => r[0]));
  const WEIGHT_LABEL_ON = 'Band/continuum weight';
  const WEIGHT_LABEL_OFF = 'Band/continuum weight';
  const BAND_SUM_UNITS_ON = '\\hbar/2\\omega_0C';

  // ---------------------------------------------------------------------------
  // Parameters
  // ---------------------------------------------------------------------------

  // The stop of a line length: its index m when the length is within 1e-12 of 1.2 x 10^(m/10) m
  function stopIndex(D) {
    if (typeof D !== 'number' || !Number.isFinite(D)) throw new TypeError('D must be a finite number');
    const m = D_STOPS.findIndex(d => Math.abs(D - d) <= 1e-12 * d);
    if (m < 0) throw new RangeError(`D must be one of the 21 line lengths 1.2 x 10^(m/10) m, not ${D}`);
    return m;
  }
  // Card values, checked: D one of the stops, R clamped to its range and snapped to its 0.1 kOhm grid, the toggle
  // a boolean, the span one of its seven values
  function parameters(params) {
    if (params === null || typeof params !== 'object') throw new TypeError('parameters must be an object');
    for (const key of Object.keys(params)) if (!Object.hasOwn(DEFAULTS, key)) throw new RangeError(`Unknown parameter ${key}`);
    const p = { ...DEFAULTS, ...params };
    const m = stopIndex(p.D);
    if (typeof p.R !== 'number' || !Number.isFinite(p.R)) throw new TypeError('R must be a finite number');
    if (typeof p.res !== 'boolean') throw new TypeError('res must be true or false');
    if (typeof p.span !== 'number' || !Number.isFinite(p.span)) throw new TypeError('span must be a finite number');
    if (!SPANS_NS.includes(p.span)) throw new RangeError(`span must be one of ${SPANS_NS.join(', ')} ns`);
    const tenths = Math.min(R_RANGE_KOHM[1] / R_STEP_KOHM, Math.max(R_RANGE_KOHM[0] / R_STEP_KOHM, Math.round(p.R / R_STEP_KOHM)));
    const R = tenths / 10;
    const s = p.res ? 1 : 0, D = D_STOPS[m];
    return { D, stop: m, R, rTenths: tenths, res: p.res, s, span: p.span,
      tau: D / V, Rohm: R * KOHM, RC: R * KOHM * C, ceiling: OMEGA_CEIL };
  }
  const modeKey = p => `${p.stop}|${p.rTenths}|${p.s}`;

  // ---------------------------------------------------------------------------
  // The admittance, the slope and the weights: the term functions
  // ---------------------------------------------------------------------------

  // The far end of the line: its term in Y/i and that term's contribution to the slope -d(Y/i)/d omega
  const SHORTED_LINE = Object.freeze({
    term: (w, tau, Rohm) => Math.cos(w * tau) / (Math.sin(w * tau) * Rohm),
    slope: (w, tau, Rohm) => tau / (Rohm * Math.sin(w * tau) ** 2)
  });
  // Y/i at the angular frequency w, in siemens, for the settings p = {tau, Rohm, s}
  function yOverI(w, p, line = SHORTED_LINE) {
    return -w * C + (p.s ? p.s / (w * L) : 0) + line.term(w, p.tau, p.Rohm);
  }
  // B = -d(Y/i)/d omega, in farads: positive at every frequency
  function slope(w, p, line = SHORTED_LINE) {
    return C + (p.s ? p.s / (w * w * L) : 0) + line.slope(w, p.tau, p.Rohm);
  }
  // The residue of Z = 1/Y at a simple zero: 1/Y'(w) = 1/(i (-B)) = i/B, as [re, im] in ohm s
  function residue(w, p, line = SHORTED_LINE) {
    return [0, 1 / slope(w, p, line)];
  }
  // The residue formula for one node: phi^2 = -(i hbar/w) times the residue, in Wb^2; `sign` is the coefficient
  // of i hbar/w, -1 in the course's sign
  function weightFromResidue(w, res, sign = -1) {
    // sign (i hbar/w)(re + i im) = sign (hbar/w)(i re - im): its real part
    return -sign * HBAR * res[1] / w;
  }
  // The amplitude of mode k in the response, in units of q/C: (2C/hbar) omega_k phi_k^2; `factor` is the 2
  function responseAmplitude(w, phi2, factor = 2) {
    return factor * C * w * phi2 / HBAR;
  }
  // The phase equation in the interval m: its left side less its right side, in rad
  function phaseResidual(w, m, p) {
    return w * p.tau - m * Math.PI - Math.atan2(1, p.Rohm * (w * C - (p.s ? p.s / (w * L) : 0)));
  }
  // The slope of the phase residual, in s: tau + R (C + s/(omega^2 L))/(1 + x^2) with x = R (omega C - s/(omega L))
  function phaseSlope(w, p) {
    const x = p.Rohm * (w * C - (p.s ? p.s / (w * L) : 0));
    return p.tau + p.Rohm * (C + (p.s ? p.s / (w * w * L) : 0)) / (1 + x * x);
  }
  // The zero of Y in (m pi/tau, (m + 1) pi/tau): Newton's method inside the bracket, then bisection from a bracket of
  // a few units in the last place to the floating-point resolution
  function rootInInterval(m, p) {
    let lo = m * Math.PI / p.tau, hi = (m + 1) * Math.PI / p.tau;
    // the start: the phase equation with its right side taken at the middle of the interval
    const mid0 = 0.5 * (lo + hi);
    let w = (m * Math.PI + Math.atan2(1, p.Rohm * (mid0 * C - (p.s ? p.s / (mid0 * L) : 0)))) / p.tau;
    if (!(w > lo && w < hi)) w = mid0;
    for (let k = 0; k < 60; k++) {
      const g = phaseResidual(w, m, p);
      if (g < 0) lo = w; else hi = w;
      let next = w - g / phaseSlope(w, p);
      if (!(next > lo && next < hi)) next = 0.5 * (lo + hi);
      const step = Math.abs(next - w);
      w = next;
      if (step <= 4 * Number.EPSILON * w) break;
    }
    // a bracket of a few units in the last place around the Newton root, widened until it holds the sign change
    for (let e = 4 * Number.EPSILON * w; ; e *= 4) {
      const a = Math.max(lo, w - e), b = Math.min(hi, w + e);
      const ga = a === lo ? -1 : phaseResidual(a, m, p), gb = b === hi ? 1 : phaseResidual(b, m, p);
      if (ga < 0 && gb >= 0) { lo = a; hi = b; break; }
      if (a === lo && b === hi) break;
    }
    for (;;) {
      const mid = 0.5 * (lo + hi);
      if (mid === lo || mid === hi) break;
      if (phaseResidual(mid, m, p) < 0) lo = mid; else hi = mid;
    }
    if (lo === 0) return hi;
    return Math.abs(phaseResidual(lo, m, p)) <= Math.abs(phaseResidual(hi, m, p)) ? lo : hi;
  }

  // ---------------------------------------------------------------------------
  // The modes of a setting: roots, slopes, weights, amplitudes
  // ---------------------------------------------------------------------------

  function modes(p) {
    const list = [];
    let next = NaN;
    for (let m = 0; ; m++) {
      const w = rootInInterval(m, p);
      if (!(w < p.ceiling)) { next = w; break; }
      list.push(w);
    }
    const K = list.length;
    const w = Float64Array.from(list), B = new Float64Array(K), phi2 = new Float64Array(K), amp = new Float64Array(K);
    for (let k = 0; k < K; k++) {
      B[k] = slope(w[k], p);
      phi2[k] = weightFromResidue(w[k], residue(w[k], p));
      amp[k] = responseAmplitude(w[k], phi2[k]);
    }
    return { key: modeKey(p), count: K, w, B, phi2, amp, next };
  }
  // The spacing Delta omega_k: the mean of the spacings on either side, Delta omega_1 = omega_2 - omega_1, the
  // highest mode against the first root above the ceiling
  function spacing(M, k) {
    const w = M.w, K = M.count;
    if (k === 0) return w[1] - w[0];
    const above = k + 1 < K ? w[k + 1] : M.next;
    return 0.5 * (above - w[k - 1]);
  }
  // The weight per mode spacing, (pi omega_k/hbar R) phi_k^2/Delta omega_k, dimensionless
  function weightPerSpacing(M, k, p) {
    return Math.PI * M.w[k] / (HBAR * p.Rohm) * M.phi2[k] / spacing(M, k);
  }
  // Re Z/R of the resistor circuit, dimensionless
  function continuumRatio(w, p) {
    const x = p.Rohm * (w * C - (p.s ? p.s / (w * L) : 0));
    return 1 / (1 + x * x);
  }

  // ---------------------------------------------------------------------------
  // The band and the continuum integrals
  // ---------------------------------------------------------------------------

  // Gauss-Legendre nodes and weights on [-1, 1], ten points
  const GL_X = Object.freeze([0.1488743389816312, 0.4333953941292472, 0.6794095682990244, 0.8650633666889845, 0.9739065285171717]);
  const GL_W = Object.freeze([0.2955242247147529, 0.2692667193099963, 0.2190863625159820, 0.1494513491505806, 0.0666713443086881]);
  function gauss(f, a, b, panels) {
    const h = (b - a) / panels;
    let sum = 0;
    for (let j = 0; j < panels; j++) {
      const c = a + (j + 0.5) * h, r = 0.5 * h;
      for (let i = 0; i < GL_X.length; i++) sum += GL_W[i] * r * (f(c - r * GL_X[i]) + f(c + r * GL_X[i]));
    }
    return sum;
  }
  // The integral to the quadrature tolerance: the panels doubled until two estimates agree
  function integrate(f, a, b) {
    let n = QUADRATURE_PANELS, prev = gauss(f, a, b, n);
    for (let k = 0; k < 8; k++) {
      n *= 2;
      const next = gauss(f, a, b, n);
      if (Math.abs(next - prev) <= QUADRATURE_TOL * Math.abs(next)) return next;
      prev = next;
    }
    return prev;
  }
  // The band of the setting, its modes, their summed weight and the continuum's over the same band
  function band(M, p) {
    let count = 0, sum = 0, first = -1;
    if (p.s) {
      const lo = OMEGA_0 - BAND_HALF_WIDTH_RC / p.RC, hi = OMEGA_0 + BAND_HALF_WIDTH_RC / p.RC;
      for (let k = 0; k < M.count; k++) if (M.w[k] >= lo && M.w[k] <= hi) { if (first < 0) first = k; count++; sum += M.phi2[k]; }
      const unit = HBAR / (2 * OMEGA_0 * C);                       // Wb^2
      const continuum = HBAR / Math.PI * integrate(w => p.Rohm * continuumRatio(w, p) / w, lo, hi);
      return { kind: 'flux', lo, hi, count, first, sum, unit, bandSum: sum / unit, continuum, ratio: sum / continuum };
    }
    const hi = BAND_HALF_WIDTH_RC / p.RC;
    for (let k = 0; k < M.count; k++) if (M.w[k] < hi) { if (first < 0) first = k; count++; sum += M.amp[k]; }
    const continuum = 2 / Math.PI * Math.atan(BAND_HALF_WIDTH_RC);  // (2C/pi) int_0^{2/RC} Re Z d omega
    return { kind: 'voltage', lo: 0, hi, count, first, sum, unit: 1, bandSum: sum, continuum, ratio: sum / continuum };
  }

  // ---------------------------------------------------------------------------
  // The response
  // ---------------------------------------------------------------------------

  // S(t) = sum_k amp_k e^{-i omega_k t} at one time t (s), summed directly: [re, im], in units of q/C
  function responseAt(M, t, amplitude = M.amp) {
    let re = 0, im = 0;
    for (let k = 0; k < M.count; k++) { const x = M.w[k] * t; re += amplitude[k] * Math.cos(x); im -= amplitude[k] * Math.sin(x); }
    return [re, im];
  }
  // The echo windows (s) that start inside the span, [m T - RC, m T + (4m + 8) RC] clipped at the span
  function echoWindows(p) {
    const span = p.span * NS, T = 2 * p.tau, out = [];
    for (let m = 1; ; m++) {
      const start = m * T - ECHO_LEAD_RC * p.RC;
      if (!(start < span)) break;
      out.push({ m, t0: start, t1: Math.min(m * T + (ECHO_GROWTH_RC * m + ECHO_BASE_RC) * p.RC, span) });
    }
    return out;
  }
  // The runs of sample times (s): 600 from 0 to the span; one run on each set of overlapping echo windows, of 64
  // samples on a run shorter than 63 RC/4 and otherwise at steps of exactly RC/4 from its start; and, for each window
  // merged into an earlier one's run, a short run of 64 samples of its own from RC before its return to ONSET_RC RC
  // after it, clipped at the span, so that every return keeps the samples around its corner that a window of its
  // own would have
  function sampleRuns(p) {
    const span = p.span * NS, step = ECHO_STEP_RC * p.RC, runs = [{ kind: 'grid', m: 0, t0: 0, dt: span / (SAMPLES - 1), n: SAMPLES }];
    const merged = [];
    for (const w of echoWindows(p)) {
      const last = merged[merged.length - 1];
      if (last && w.t0 <= last.t1) { last.t1 = Math.max(last.t1, w.t1); last.ms.push(w.m); }
      else merged.push({ m: w.m, ms: [w.m], t0: w.t0, t1: w.t1 });
    }
    const T = 2 * p.tau;
    for (const w of merged) {
      const len = w.t1 - w.t0;
      if (len < (ECHO_SAMPLES - 1) * step) runs.push({ kind: 'echo', m: w.m, ms: w.ms, t0: w.t0, t1: w.t1, dt: len / (ECHO_SAMPLES - 1), n: ECHO_SAMPLES });
      else runs.push({ kind: 'echo', m: w.m, ms: w.ms, t0: w.t0, t1: w.t1, dt: step, n: Math.floor(len / step + 1e-9) + 1 });
      for (const m of w.ms.slice(1)) {
        const t0 = m * T - ECHO_LEAD_RC * p.RC, t1 = Math.min(m * T + ONSET_RC * p.RC, span);
        runs.push({ kind: 'onset', m, t0, t1, dt: (t1 - t0) / (ECHO_SAMPLES - 1), n: ECHO_SAMPLES });
      }
    }
    return runs;
  }
  // S on one evenly spaced run, by a fixed rotation per sample: [re[], im[]]
  function sumRun(M, run) {
    const re = new Float64Array(run.n), im = new Float64Array(run.n), K = M.count, n = run.n, t0 = run.t0, dt = run.dt;
    // four modes at a time, whose rotations are independent, then the remaining modes one at a time
    let k = 0;
    for (; k + 4 <= K; k += 4) {
      const a0 = M.amp[k], a1 = M.amp[k + 1], a2 = M.amp[k + 2], a3 = M.amp[k + 3];
      const w0 = M.w[k], w1 = M.w[k + 1], w2 = M.w[k + 2], w3 = M.w[k + 3];
      let r0 = a0 * Math.cos(w0 * t0), i0 = -a0 * Math.sin(w0 * t0), r1 = a1 * Math.cos(w1 * t0), i1 = -a1 * Math.sin(w1 * t0);
      let r2 = a2 * Math.cos(w2 * t0), i2 = -a2 * Math.sin(w2 * t0), r3 = a3 * Math.cos(w3 * t0), i3 = -a3 * Math.sin(w3 * t0);
      const c0 = Math.cos(w0 * dt), s0 = -Math.sin(w0 * dt), c1 = Math.cos(w1 * dt), s1 = -Math.sin(w1 * dt);
      const c2 = Math.cos(w2 * dt), s2 = -Math.sin(w2 * dt), c3 = Math.cos(w3 * dt), s3 = -Math.sin(w3 * dt);
      for (let i = 0; i < n; i++) {
        re[i] += (r0 + r1) + (r2 + r3); im[i] += (i0 + i1) + (i2 + i3);
        let t = r0 * c0 - i0 * s0; i0 = r0 * s0 + i0 * c0; r0 = t;
        t = r1 * c1 - i1 * s1; i1 = r1 * s1 + i1 * c1; r1 = t;
        t = r2 * c2 - i2 * s2; i2 = r2 * s2 + i2 * c2; r2 = t;
        t = r3 * c3 - i3 * s3; i3 = r3 * s3 + i3 * c3; r3 = t;
      }
    }
    for (; k < K; k++) {
      const a = M.amp[k], w = M.w[k];
      let zr = a * Math.cos(w * t0), zi = -a * Math.sin(w * t0);
      const cr = Math.cos(w * dt), ci = -Math.sin(w * dt);
      for (let i = 0; i < n; i++) {
        re[i] += zr; im[i] += zi;
        const nr = zr * cr - zi * ci;
        zi = zr * ci + zi * cr; zr = nr;
      }
    }
    return { re, im };
  }
  function sampleResponse(M, p) {
    const runs = sampleRuns(p), rows = [];
    for (const run of runs) {
      const S = sumRun(M, run);
      for (let i = 0; i < run.n; i++) rows.push([(run.t0 + i * run.dt) / NS, S.re[i], S.im[i], run.m]);
    }
    rows.sort((a, b) => a[0] - b[0] || a[3] - b[3]);
    const out = [];
    for (const r of rows) if (!out.length || out[out.length - 1][0] !== r[0]) out.push(r);
    return { runs, t: out.map(r => r[0]), re: out.map(r => r[1]), im: out.map(r => r[2]) };
  }
  // The samples drawn: the span cut into COLUMNS equal columns, and in each the first and the last sample and those
  // of the smallest and the largest value, in time order. Returns the indices of the samples kept
  function drawIndices(t, y, span, columns = COLUMNS) {
    const keep = [];
    let i = 0;
    const n = t.length;
    while (i < n) {
      const c = Math.min(columns - 1, Math.floor(t[i] / span * columns));
      let j = i, lo = i, hi = i;
      while (j + 1 < n && Math.min(columns - 1, Math.floor(t[j + 1] / span * columns)) === c) {
        j++;
        if (y[j] < y[lo]) lo = j;
        if (y[j] > y[hi]) hi = j;
      }
      for (const k of [...new Set([i, lo, hi, j])].sort((a, b) => a - b)) keep.push(k);
      i = j + 1;
    }
    return keep;
  }

  // ---------------------------------------------------------------------------
  // Formats: U+2212 for negatives, never a negative zero; a value of exactly one prints "1"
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
  // A change, copied with the other formatters: three significant figures, scientific below 1e-3 so that no change
  // rounds to zero; a change below the 1e-12 to which the values are computed prints as that bound. No readout of
  // this lab prints a change
  const CHANGE_FLOOR = 1e-12;
  function formatChange(value) {
    if (!Number.isFinite(value) || value < 0) throw new RangeError('formatChange needs a finite nonnegative value');
    if (value < CHANGE_FLOOR) return `$<10^{${MINUS}12}$`;
    return value < 1e-3 ? formatScientific(value, 3) : formatSignificant(value, 3);
  }
  // A count: an integer, with a comma between groups of three digits from 10,000
  function formatCount(n) {
    if (!Number.isInteger(n) || n < 0) throw new RangeError('formatCount needs a nonnegative integer');
    return n < 10000 ? String(n) : String(n).replace(/\B(?=(\d{3})+(?!\d))/g, ',');
  }

  function readouts(values, s) {
    return [
      { id: 'r-linewidth', label: s ? 'Linewidth $\\kappa/2\\pi$' : 'Bandwidth $1/2\\pi RC$', value: formatSignificant(values.linewidthMHz, 4), units: 'MHz' },
      { id: 'r-spacing', label: 'Bare-line spacing $v/2D$', value: formatSignificant(values.spacingMHz, 4), units: 'MHz' },
      { id: 'r-per-linewidth', label: s ? 'Modes per linewidth $N_\\kappa$' : 'Modes per bandwidth $N_\\kappa$', value: formatSignificant(values.perLinewidth, 4) },
      { id: 'r-return', label: 'Return time $2D/v$', value: formatSignificant(values.returnNs, 4), units: 'ns' },
      { id: 'r-count', label: 'Modes below 30 GHz', value: formatCount(values.count) },
      { id: 'r-band-count', label: 'Modes in the band', value: formatCount(values.bandCount) },
      s ? { id: 'r-band-sum', label: 'Band weight', value: formatDecimals(values.bandSum, 4), units_tex: BAND_SUM_UNITS_ON }
        : { id: 'r-band-sum', label: 'Band weight', value: formatDecimals(values.bandSum, 4) },
      { id: 'r-weight', label: s ? WEIGHT_LABEL_ON : WEIGHT_LABEL_OFF, value: formatDecimals(values.ratio, 4) }
    ];
  }

  // ---------------------------------------------------------------------------
  // The schematic: the circuit, three tanks of its Foster form and the resistor circuit, with the knobs' values
  // ---------------------------------------------------------------------------

  // A short value: four significant digits, trailing zeros dropped
  const short = v => String(Number(v.toPrecision(4)));
  // A frequency in Hz with its unit: MHz below 1 GHz (four significant digits), GHz from 1 GHz (five)
  function frequencyText(fHz) {
    return fHz < GHZ ? `${short(fHz / MHZ)} MHz` : `${String(Number((fHz / GHZ).toPrecision(5)))} GHz`;
  }
  // A capacitance in F with its unit: pF, nF, μF, mF or F, four significant digits
  // (the first unit in which the value rounds below 1000; F for any larger value)
  const CAPACITANCE_UNITS = Object.freeze([[1e-12, 'pF'], [1e-9, 'nF'], [1e-6, 'μF'], [1e-3, 'mF'], [1, 'F']]);
  function capacitanceText(F) {
    const [scale, unit] = CAPACITANCE_UNITS.find(([x], i) => i === CAPACITANCE_UNITS.length - 1 || Number(short(F / x)) < 1000);
    return `${short(F / scale)} ${unit}`;
  }
  // The mode the schematic and the upper plot single out: the one nearest omega_0 with the resonator on, nearest
  // 1/RC with it off
  function markedMode(M, p) {
    const target = p.s ? OMEGA_0 : 1 / p.RC;
    let k0 = 0;
    for (let k = 1; k < M.count; k++) if (Math.abs(M.w[k] - target) < Math.abs(M.w[k0] - target)) k0 = k;
    return k0;
  }
  function tank(M, k) {
    const Cp = M.B[k] / 2, w = M.w[k];
    return { k: k + 1, index: k, fHz: w / (2 * Math.PI), Cp, Lp: 1 / (Cp * w * w), share: 2 * C / M.B[k],
      fText: frequencyText(w / (2 * Math.PI)), cText: capacitanceText(Cp) };
  }
  // The tanks printed: the first, the marked one and its two neighbors, and the last below 30 GHz (fewer when these
  // coincide)
  function tankIndices(count, k0) {
    return [...new Set([0, k0 - 1, k0, k0 + 1, count - 1].filter(k => k >= 0 && k < count))].sort((a, b) => a - b);
  }
  function schematic(M, p, k0) {
    const tanks = tankIndices(M.count, k0).map(k => ({ ...tank(M, k), marked: k === k0 }));
    return {
      s: p.s, count: M.count, countText: formatCount(M.count), marked: k0 + 1, tanks,
      values: { C: C_PF, L: L_NH, R: p.R, D: p.D, tauNs: p.tau / NS, returnNs: 2 * p.tau / NS },
      text: { C: `${short(C_PF)} pF`, L: `${short(L_NH)} nH`, R: `${short(p.R)} k\u03a9`, D: `${D_LABELS[p.stop]} m`,
        tau: `${short(p.tau / NS)} ns`, ret: `${short(2 * p.tau / NS)} ns` }
    };
  }

  // ---------------------------------------------------------------------------
  // The frames: functions of the toggle and the span only
  // ---------------------------------------------------------------------------

  function frames(s, span) {
    return {
      weights: { x: (s ? WEIGHTS_FRAME_ON_GHZ : WEIGHTS_FRAME_OFF_GHZ).slice(), y: WEIGHTS_FRAME_Y.slice() },
      response: { x: [0, span], y: (s ? RESPONSE_FRAME_ON : RESPONSE_FRAME_OFF).slice() }
    };
  }

  // ---------------------------------------------------------------------------
  // One update
  // ---------------------------------------------------------------------------

  // The update at the controls; the modes are borrowed from `previous` when its key (D, R, s) is this one's
  function compute(params = {}, previous) {
    const p = parameters(params), key = modeKey(p);
    const hit = Boolean(previous && previous.modes && previous.modes.key === key);
    const M = hit ? previous.modes : modes(p);
    const B = hit && previous.band ? previous.band : band(M, p);
    const F = frames(p.s, p.span);
    const k0 = hit && previous.marked !== undefined ? previous.marked : markedMode(M, p);
    const S = hit && previous.schematic ? previous.schematic : schematic(M, p, k0);
    // the upper plot: a stem per mode inside the frame, the continuum curve, the band and the marked mode
    const [f0, f1] = F.weights.x, stems = [];
    for (let k = 0; k < M.count; k++) {
      const f = M.w[k] / (2 * Math.PI) / GHZ;
      if (f >= f0 && f <= f1) stems.push([f, weightPerSpacing(M, k, p)]);
    }
    const bandGHz = [B.lo / (2 * Math.PI) / GHZ, B.hi / (2 * Math.PI) / GHZ];
    const marked = [M.w[k0] / (2 * Math.PI) / GHZ, weightPerSpacing(M, k0, p)];
    const continuum = [];
    for (let i = 0; i < CONTINUUM_SAMPLES; i++) {
      const f = f0 + (f1 - f0) * i / (CONTINUUM_SAMPLES - 1);
      continuum.push([f, f > 0 || !p.s ? continuumRatio(2 * Math.PI * f * GHZ, p) : 0]);
    }
    if (p.s) {
      // the peak of the continuum at f_0, inserted in order
      const at = continuum.findIndex(q => q[0] > F0_GHZ);
      if (at > 0 && continuum[at - 1][0] !== F0_GHZ) continuum.splice(at, 0, [F0_GHZ, continuumRatio(OMEGA_0, p)]);
    }
    // the lower plot: every sample, and the samples drawn
    const R = sampleResponse(M, p), rcNs = p.RC / NS, gammaNs = 1 / (2 * rcNs);
    const y = R.t.map((t, i) => (p.s ? Math.hypot(R.re[i], R.im[i]) : R.re[i]));
    const drawIndex = drawIndices(R.t, y, p.span);
    const sum = drawIndex.map(i => [R.t[i], y[i]]);
    const resistor = drawIndex.map(i => [R.t[i], p.s ? Math.exp(-gammaNs * R.t[i]) : Math.exp(-R.t[i] / rcNs)]);
    const returnNs = 2 * p.tau / NS, returns = [];
    for (let m = 1; m * returnNs <= p.span * (1 + 1e-12); m++) returns.push(m * returnNs);
    const linewidthMHz = 1 / (2 * Math.PI * p.RC) / MHZ, spacingMHz = V / (2 * p.D) / MHZ;
    const values = {
      count: M.count, spacingMHz, returnNs, linewidthMHz, perLinewidth: linewidthMHz / spacingMHz,
      bandCount: B.count, bandSum: B.bandSum, ratio: B.ratio, rcNs, gammaNs
    };
    return {
      params: { D: p.D, R: p.R, res: p.res, span: p.span }, settings: p, key, cache: { modes: hit },
      modes: M, band: B, marked: k0, schematic: S, values, readouts: readouts(values, p.s), frames: F,
      plots: {
        weights: { frame: F.weights, stems, continuum, band: bandGHz, marked },
        response: { frame: F.response, t: R.t, re: R.re, im: R.im, y, runs: R.runs, drawIndex, sum, resistor,
          returnNs, returns, returnShown: returnNs <= p.span * (1 + 1e-12) }
      }
    };
  }

  return {
    MINUS, IDS, DEFAULTS,
    C_PF, L_NH, V_M_PER_S, F_CEIL_GHZ, HBAR, D_MIN_M, D_STOPS_PER_DECADE, D_STOP_COUNT, R_RANGE_KOHM, R_STEP_KOHM,
    SPANS_NS, SAMPLES, ECHO_SAMPLES, ECHO_STEP_RC, ECHO_LEAD_RC, ECHO_BASE_RC, ECHO_GROWTH_RC, BAND_HALF_WIDTH_RC,
    WEIGHTS_FRAME_ON_GHZ, WEIGHTS_FRAME_OFF_GHZ, WEIGHTS_FRAME_Y, RESPONSE_FRAME_OFF, RESPONSE_FRAME_ON, BUDGET_MS,
    CONTINUUM_SAMPLES, QUADRATURE_PANELS, QUADRATURE_TOL, GHZ, MHZ, NS, KOHM,
    C, L, V, OMEGA_0, F0_GHZ, OMEGA_CEIL, D_STOPS, D_LABELS,
    TAU_DEFAULT_NS, RC_DEFAULT_NS, GAMMA_DEFAULT_PER_NS, OMEGA_D_DEFAULT, Q_DEFAULT, KAPPA_DEFAULT_MHZ,
    SPACING_DEFAULT_MHZ, RETURN_DEFAULT_NS, COLUMNS, ONSET_RC,
    READOUTS, READOUT_IDS, WEIGHT_LABEL_ON, WEIGHT_LABEL_OFF, BAND_SUM_UNITS_ON, CHANGE_FLOOR,
    SHORTED_LINE, stopIndex, parameters, modeKey, yOverI, slope, residue, weightFromResidue, responseAmplitude,
    phaseResidual, phaseSlope, rootInInterval, modes, spacing, weightPerSpacing, continuumRatio, gauss, integrate, band,
    responseAt, echoWindows, sampleRuns, sumRun, sampleResponse, drawIndices, frames,
    frequencyText, capacitanceText, markedMode, tank, tankIndices, schematic,
    formatScientific, formatSignificant, formatDecimals, formatChange, formatCount, readouts, compute
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // The view has two rows. The first draws the circuit being solved, in three schematics with the values of the
  // knobs printed on them: (a) the node with its capacitor, its inductor (dashed and marked off when the resonator
  // is off) and the shorted line of impedance R and length D that the model solves; (b) the resistor circuit, the
  // line replaced by a resistor R, whose Re Z is the continuum; (c) what the model sums, the node's impedance in
  // its Foster form, one parallel tank of C'_k = B_k/2 and L'_k = 1/(C'_k omega_k^2) per mode, in series to the
  // ground: the first tank, the marked mode with its neighbors (three tanks below a width of 480 px, five above) and
  // the last tank below 30 GHz. The second row holds the two plots.
  //
  // One color has one meaning in every panel. plot-primary: the line and its modes (the line in (a), the tanks in
  // (c), the stems of the upper plot, the mode sum of the lower plot). plot-secondary: the resistor and its
  // continuum (R in (b), Re Z/R, the resistor's response, dashed). plot-accent: the marked mode (its tank in (c),
  // its stem with a dot on top). plot-reference: the readout band (a light area) and the first return time 2D/v
  // (a line of round dots). Shape tells every pair apart without color, so that print, where every role is black, keeps them
  // distinct: stems against a curve, solid against dashed, a heavier tank and stem for the marked mode.
  //
  // Each plot is its own SVG drawn at the measured width of its figure (whole pixels, at least 240), one SVG unit
  // per CSS pixel: a 40 px left, 8 px right, 4 px top and 36 px bottom margin around a frame 160 px high, with the
  // tick labels and the axis title in the 36 px under the frame. The title of each plot stands on its own line of
  // 20 px above the SVG and the legend wraps under it in rows of 20 px. Every text is 12 px. Below a container
  // width of 640 px the plots stack at full width; from 640 px two share a row. The schematics are drawn at their
  // natural size, one SVG unit per CSS pixel, (a) 350 by 146 px, (b) 260 by 146 px and (c) 300 to 616 by 152 px;
  // (a) and (b) share a row from 626 px, and a figure narrower than its drawing scrolls.

  const FONT = 12;                                     // px, every text of the plots, the schematics and the legends
  const MIN_TEXT = 12;                                 // px, the smallest text
  const MARGIN = Object.freeze({ left: 40, right: 8, top: 4, bottom: 36 });
  const FRAME_HEIGHT = 160;                            // px
  const TITLE_HEIGHT = 20, LEGEND_ROW = 20;            // px, above the SVG and per legend row under it
  const X_TICK_BASELINE = 16, X_TITLE_BASELINE = 33;  // px under the frame
  const Y_TICK_GAP = 5, Y_TICK_DROP = 4, Y_TITLE_X = 12;
  // a text's box: the em box of the font, 1.0 FONT above the baseline and 0.25 FONT below, as Chrome measures it
  const ASCENT = 1.0, DESCENT = 0.25;
  const MIN_WIDTH = 240;                               // px: a plot SVG is never drawn narrower
  const NARROW_BELOW = 640;
  const MAX_PLOT_WIDTH = 720;
  const CELL_FLEX_WIDE = '1 1 max(300px, calc(50% - 8px))';
  const CELL_FLEX_NARROW = '1 1 100%';
  const SVG_NS = 'http://www.w3.org/2000/svg';
  const MINUS = '−';
  const MAX_STEPS = 5;
  // The stems by their spacing on the screen. Closer than DENSE_BELOW px (from about 6 m at 440 px) the comb fills
  // the area under the curve, and is drawn as that area: the polygon through the tops of the stems, filled at a
  // light tone, so that it stays lighter than the continuum drawn on it, in print as well. From DENSE_BELOW px
  // the stems are 1 px lines; from SPARSE_FROM px they are 2 px with a dot on each top, so that a few resolved
  // modes stand out from the curve
  const STEM_OPACITY = 0.75, AREA_OPACITY = 0.3, DENSE_BELOW = 3, SPARSE_FROM = 8, STEM_DOT = 2.5;
  function stemLook(px) {
    if (px < DENSE_BELOW) return { px, area: true, width: 0, opacity: AREA_OPACITY, dots: false };
    if (px >= SPARSE_FROM) return { px, area: false, width: 2, opacity: 1, dots: true };
    return { px, area: false, width: 1, opacity: STEM_OPACITY, dots: false };
  }
  const BAND_OPACITY = 0.14;
  const MARK_RADIUS = 3.5;
  const Y_TICKS = Object.freeze({ weights: Object.freeze([0, 0.5, 1]), on: Object.freeze([0, 0.5, 1]), off: Object.freeze([-1, 0, 1]) });

  const STYLES = Object.freeze({
    band: Object.freeze({ role: 'reference', dash: null, width: 0, fill: BAND_OPACITY, legend: 'readout band', mark: 'box' }),
    stems: Object.freeze({ role: 'primary', dash: null, width: 1, opacity: STEM_OPACITY, legend: 'line modes', mark: 'stems' }),
    continuum: Object.freeze({ role: 'secondary', dash: null, width: 2, legend: 'resistor Re Z/R', mark: 'line' }),
    marked: Object.freeze({ role: 'accent', dash: null, width: 2.5, legend: 'marked mode', mark: 'dot' }),
    modes: Object.freeze({ role: 'primary', dash: null, width: 2, legend: 'mode sum', mark: 'line' }),
    resistor: Object.freeze({ role: 'secondary', dash: '6 4', width: 2, legend: 'resistor circuit', mark: 'line' }),
    returns: Object.freeze({ role: 'reference', dash: '0 4', width: 2.5, cap: 'round', legend: 'first return 2D/v', mark: 'line' })
  });
  const PLOTS = Object.freeze([
    Object.freeze({ id: 'weights', title: 'Mode weights and the continuum', xTitle: 'f (GHz)', yTitle: { on: 'weight per spacing', off: 'weight per spacing' }, series: ['stems', 'continuum', 'marked', 'band'] }),
    Object.freeze({ id: 'response', title: 'Voltage or mode-sum magnitude', xTitle: 't (ns)', yTitle: { on: 'magnitude (q/C)', off: 'mean voltage (q/C)' }, series: ['modes', 'resistor', 'returns'] })
  ]);

  const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
  const r2 = v => String(Math.round(v * 100) / 100 + 0);

  // The advance of a text at FONT px, an estimate from the widths of a sans-serif face with a 10 percent margin
  const ADVANCE = { ' ': 0.28, '.': 0.28, ',': 0.28, '(': 0.34, ')': 0.34, '−': 0.59, '-': 0.34, '/': 0.28, ':': 0.28, '=': 0.59, '′': 0.25,
    i: 0.23, l: 0.23, f: 0.29, t: 0.29, r: 0.34, j: 0.23, m: 0.84, w: 0.73, I: 0.28, M: 0.84, W: 0.95, 'Ω': 0.77, 'μ': 0.58, 'τ': 0.5, 'δ': 0.56, '⋯': 1.0 };
  const advance = c => (Object.hasOwn(ADVANCE, c) ? ADVANCE[c] : /[0-9]/.test(c) ? 0.56 : /[A-Z]/.test(c) ? 0.73 : 0.56);
  function textWidth(s, size = FONT) {
    let w = 0;
    for (const c of String(s)) w += advance(c);
    return w * size * 1.1;
  }
  function textBox(s, x, y, anchor, kind) {
    const w = textWidth(s), x0 = anchor === 'end' ? x - w : anchor === 'middle' ? x - w / 2 : x;
    return { kind, text: s, x0, x1: x0 + w, y0: y - ASCENT * FONT, y1: y + DESCENT * FONT };
  }

  // Tick numerals: "0" for zero, U+2212 for negatives, the shortest decimal otherwise
  function tickText(v) {
    if (v === 0) return '0';
    const s = String(Number(Math.abs(v).toPrecision(12)));
    return v < 0 ? MINUS + s : s;
  }
  // The ticks of a domain [a, b]: the multiples of the smallest step 1, 2 or 5 times a power of ten that leaves at
  // most five steps across it
  function niceTicks(a, b) {
    const span = b - a;
    let step = null;
    for (let p = Math.floor(Math.log10(span)) - 2; step === null; p++) for (const m of [1, 2, 5]) {
      const s = m * 10 ** p;
      if (span / s <= MAX_STEPS + 1e-9) { step = s; break; }
    }
    const out = [];
    for (let k = Math.ceil(a / step - 1e-9); k * step <= b + 1e-9 * step; k++) out.push(Number((k * step).toPrecision(12)) + 0);
    return { step, ticks: out };
  }

  // The axes of a plot at a result: the domains (the model's frames), the tick values and the toggle
  function axesSpec(id, r) {
    const F = r.frames[id], on = Boolean(r.settings.s);
    const yList = id === 'weights' ? Y_TICKS.weights : on ? Y_TICKS.on : Y_TICKS.off;
    return { x: F.x.slice(), y: F.y.slice(), xTicks: niceTicks(F.x[0], F.x[1]).ticks, yTicks: yList.slice(), on };
  }

  // The frame of a plot at the width w
  function frameAt(axes, width) {
    const w = Math.max(MIN_WIDTH, Math.floor(width + 1e-6));     // whole pixels, never wider than the figure
    const fw = w - MARGIN.left - MARGIN.right, fh = FRAME_HEIGHT;
    const left = MARGIN.left, top = MARGIN.top, right = left + fw, bottom = top + fh;
    const [x0, x1] = axes.x, [y0, y1] = axes.y;
    return { width: w, height: bottom + MARGIN.bottom, left, top, right, bottom, fw, fh,
      X: x => left + fw * (x - x0) / (x1 - x0), Y: y => bottom - fh * (y - y0) / (y1 - y0) };
  }

  function linePath(points, f) {
    let d = '';
    points.forEach(([x, y], i) => { d += `${i ? 'L' : 'M'}${r2(f.X(x))} ${r2(f.Y(y))}`; });
    return d;
  }
  function stemPath(stems, f) {
    const base = r2(f.Y(0));
    let d = '';
    for (const [x, y] of stems) d += `M${r2(f.X(x))} ${base}V${r2(f.Y(y))}`;
    return d;
  }
  // The area under the stems' tops, closed on the axis
  function areaPath(stems, f) {
    if (!stems.length) return '';
    const base = r2(f.Y(0));
    let d = `M${r2(f.X(stems[0][0]))} ${base}`;
    for (const [x, y] of stems) d += `L${r2(f.X(x))} ${r2(f.Y(y))}`;
    return d + `L${r2(f.X(stems[stems.length - 1][0]))} ${base}Z`;
  }
  function strokeAttrs(style) {
    return `stroke="var(--plot-${style.role})" stroke-width="${style.width}" fill="none"` + (style.dash ? ` stroke-dasharray="${style.dash}"` : '') +
      (style.cap ? ` stroke-linecap="${style.cap}"` : '') + (style.opacity && style.opacity < 1 ? ` stroke-opacity="${style.opacity}"` : '');
  }
  function seriesMarkup(id, style, inner) {
    return `<g class="plot-series" data-series="${id}" data-role="${style.role}" ${strokeAttrs(style)}>${inner}</g>`;
  }

  // The axes, ticks, grid and titles of a frame, with the box of every text; a tick label that would cross the
  // edge of the SVG is left out
  function axesMarkup(spec, axes, f) {
    const boxes = [], shown = [];
    let s = '<g class="plot-axis">';
    for (const v of axes.xTicks) {
      const x = f.X(v), y = f.bottom + X_TICK_BASELINE, text = tickText(v), box = textBox(text, x, y, 'middle', 'tick');
      if (box.x0 < 0 || box.x1 > f.width) continue;
      s += `<path d="M${r2(x)} ${f.top}V${f.bottom}" class="plot-grid" fill="none"/>`;
      s += `<text x="${r2(x)}" y="${y}" text-anchor="middle" font-size="${FONT}" data-tick="x">${esc(text)}</text>`;
      boxes.push(box); shown.push([v, text]);
    }
    const yShown = [];
    for (const v of axes.yTicks) {
      const y = f.Y(v), text = tickText(v);
      s += `<path d="M${f.left} ${r2(y)}H${f.right}" class="plot-grid" fill="none"/>`;
      s += `<text x="${f.left - Y_TICK_GAP}" y="${r2(y + Y_TICK_DROP)}" text-anchor="end" font-size="${FONT}" data-tick="y">${esc(text)}</text>`;
      boxes.push(textBox(text, f.left - Y_TICK_GAP, y + Y_TICK_DROP, 'end', 'tick')); yShown.push([v, text]);
    }
    s += `<path d="M${f.left} ${f.top}V${f.bottom}H${f.right}V${f.top}H${f.left}" fill="none"/>`;
    const xt = f.bottom + X_TITLE_BASELINE, mid = (f.top + f.bottom) / 2, yTitle = spec.yTitle[axes.on ? 'on' : 'off'];
    s += `<text x="${r2(f.left + f.fw / 2)}" y="${xt}" text-anchor="middle" font-size="${FONT}" data-axis="x">${esc(spec.xTitle)}</text>`;
    boxes.push(textBox(spec.xTitle, f.left + f.fw / 2, xt, 'middle', 'axis'));
    s += `<text x="0" y="0" text-anchor="middle" font-size="${FONT}" data-axis="y" transform="translate(${Y_TITLE_X} ${r2(mid)}) rotate(-90)">${esc(yTitle)}</text>`;
    // rotated by -90 degrees: the text runs upward, its ascent to the left of Y_TITLE_X and its descent to the right
    const w = textWidth(yTitle);
    boxes.push({ kind: 'axis', text: yTitle, x0: Y_TITLE_X - ASCENT * FONT, x1: Y_TITLE_X + DESCENT * FONT, y0: mid - w / 2, y1: mid + w / 2 });
    return { markup: s + '</g>', boxes, xShown: shown, yShown, yTitle };
  }

  // The return drawn: the first, 2D/v, when it falls inside the span (the later ones show in the mode sum itself)
  const returnsDrawn = P => (P.returns || []).slice(0, 1);

  // The full SVG of one plot at the width w
  function plotMarkup(spec, width, r, uid) {
    const axes = axesSpec(spec.id, r), f = frameAt(axes, width), clip = `${uid}-clip`;
    const ax = axesMarkup(spec, axes, f);
    let under = '', body = '', over = '';
    const drawn = {};
    if (spec.id === 'weights') {
      const P = r.plots.weights;
      // the band: a light area from the bottom of the frame to its top, clipped to the frame
      const a = Math.max(axes.x[0], P.band[0]), b = Math.min(axes.x[1], P.band[1]);
      if (b > a) {
        under += `<g class="plot-series" data-series="band" data-role="reference" fill="var(--plot-reference)" fill-opacity="${BAND_OPACITY}" stroke="none">` +
          `<rect x="${r2(f.X(a))}" y="${f.top}" width="${r2(f.X(b) - f.X(a))}" height="${f.fh}"/></g>`;
        drawn.band = [a, b];
      }
      // the stems by their spacing on the screen: a dense comb as a light area, a sparse one as heavier stems with
      // a dot on each top
      const look = stemLook(f.fw * (r.values.spacingMHz / 1000) / (axes.x[1] - axes.x[0]));
      let dots = '';
      if (look.dots) for (const [x, y] of P.stems) if (y <= axes.y[1]) dots += `<circle cx="${r2(f.X(x))}" cy="${r2(f.Y(y))}" r="${STEM_DOT}" fill="var(--plot-primary)" stroke="none"/>`;
      const stems = look.area
        ? `<g class="plot-series" data-series="stems" data-role="primary" data-look="area" fill="var(--plot-primary)" fill-opacity="${AREA_OPACITY}" stroke="none"><path d="${areaPath(P.stems, f)}"/></g>`
        : seriesMarkup('stems', { ...STYLES.stems, width: look.width, opacity: look.opacity }, `<path d="${stemPath(P.stems, f)}"/>${dots}`);
      body += stems + seriesMarkup('continuum', STYLES.continuum, `<path d="${linePath(P.continuum, f)}"/>`);
      drawn.stems = look;
      const [mx, my] = P.marked, yTop = Math.min(my, axes.y[1]);
      body += seriesMarkup('marked', STYLES.marked, `<path d="M${r2(f.X(mx))} ${r2(f.Y(0))}V${r2(f.Y(yTop))}"/>` +
        `<circle cx="${r2(f.X(mx))}" cy="${r2(f.Y(yTop))}" r="${MARK_RADIUS}" fill="var(--plot-accent)"/>`);
      drawn.marked = [mx, yTop];
    } else {
      const P = r.plots.response;
      body += seriesMarkup('modes', STYLES.modes, `<path d="${linePath(P.sum, f)}"/>`) + seriesMarkup('resistor', STYLES.resistor, `<path d="${linePath(P.resistor, f)}"/>`);
      // the returns, outside the clip group so that a line on the right edge shows its whole dots
      const list = returnsDrawn(P);
      if (list.length) {
        let d = '';
        for (const t of list) d += `M${r2(f.X(Math.min(t, axes.x[1])))} ${f.top}V${f.bottom}`;
        over += seriesMarkup('returns', STYLES.returns, `<path d="${d}"/>`);
      }
      drawn.returns = list;
    }
    const svg = `<svg xmlns="${SVG_NS}" viewBox="0 0 ${f.width} ${f.height}" width="100%" role="img" aria-label="${esc(spec.title)}" data-output="${spec.id}">` +
      `<defs><clipPath id="${clip}"><rect x="${f.left}" y="${f.top}" width="${f.fw}" height="${f.fh}"/></clipPath></defs>` +
      `<g clip-path="url(#${clip})">${under}</g>` + ax.markup + `<g clip-path="url(#${clip})">${body}</g>` + over + '</svg>';
    return { svg, frame: f, axes, boxes: ax.boxes, axisMarkup: ax.markup, xShown: ax.xShown, yShown: ax.yShown, yTitle: ax.yTitle, drawn };
  }

  // The legend under a plot: a sample of each series and its short name; the rows wrap
  const legendEntries = spec => spec.series.map(id => ({ id, ...STYLES[id] }));
  function legendSample(e) {
    if (e.mark === 'box') return `<rect x="3" y="0" width="20" height="10" fill="var(--plot-${e.role})" fill-opacity="${e.fill * 2}" stroke="none"/>`;
    const stroke = strokeAttrs(e);
    if (e.mark === 'stems') return `<path d="M 5 10 V 3 M 13 10 V 0 M 21 10 V 4" ${stroke}/>`;
    if (e.mark === 'dot') return `<path d="M 13 10 V 3" ${stroke}/><circle cx="13" cy="3" r="2.5" fill="var(--plot-${e.role})"/>`;
    return `<path d="M 1 5 H 25" ${stroke}/>`;
  }
  function legendMarkup(entries) {
    return entries.map(e => `<span class="legend-item" data-series="${e.id}" style="display:inline-flex;align-items:center;gap:6px;white-space:nowrap">` +
      `<svg xmlns="${SVG_NS}" width="26" height="10" viewBox="0 0 26 10" style="width:26px;height:10px;flex:0 0 26px;display:inline-block;overflow:visible" aria-hidden="true" focusable="false">${legendSample(e)}</svg>` +
      `<span>${esc(e.legend)}</span></span>`).join('');
  }
  const LEGEND_GAP = 16, LEGEND_PADDING = 8;
  const entryWidth = e => 26 + 6 + textWidth(e.legend);
  // The rows a legend takes at a width: entries placed left to right, a new row when the next one does not fit
  function legendRows(entries, width) {
    const room = width - 2 * LEGEND_PADDING;
    let rows = 1, used = 0;
    for (const e of entries) {
      const w = entryWidth(e);
      if (used > 0 && used + LEGEND_GAP + w > room) { rows++; used = w; } else used += (used > 0 ? LEGEND_GAP : 0) + w;
    }
    return rows;
  }

  // ---------------------------------------------------------------------------
  // The schematics
  // ---------------------------------------------------------------------------

  const STROKE = 1.5, PLATE = 2.5, LINE_STROKE = 2, MARKED_STROKE = 2.5, NODE_R = 3;
  const SCHEMATIC = Object.freeze({
    circuit: Object.freeze({ width: 350, height: 146, title: '(a) The circuit solved' }),
    resistor: Object.freeze({ width: 260, height: 146, title: '(b) The resistor it imitates' }),
    tanks: Object.freeze({ width: 300, wide: 616, height: 152, title: '(c) Its modes: tanks in series' })
  });
  // the rows of the schematics (px): titles, labels over the rail, the rail, the ground wire, labels under it
  const ROW = Object.freeze({ title: 14, label: 34, rail: 46, ground: 116, below: 136 });
  const TANKS_WIDE_FROM = 480;                          // px: five tanks from this width, three below

  // A text with its box. parts: [text, {italic, sub}] runs; a subscript run is lowered 4 px at the same size
  function label(out, parts, x, y, anchor, { id = '', color = null, weight = null } = {}) {
    const runs = (typeof parts === 'string' ? [[parts, {}]] : parts);
    const plainText = runs.map(([t]) => t).join('');
    const w = textWidth(plainText), x0 = anchor === 'end' ? x - w : anchor === 'middle' ? x - w / 2 : x;
    out.boxes.push({ kind: 'label', id, text: plainText, x0, x1: x0 + w, y0: y - ASCENT * FONT, y1: y + DESCENT * FONT + (runs.some(r => r[1].sub) ? 4 : 0) });
    let inner = '', lowered = false;
    for (const [t, o] of runs) {
      const dy = o.sub && !lowered ? ' dy="4"' : !o.sub && lowered ? ' dy="-4"' : '';
      lowered = Boolean(o.sub);
      inner += `<tspan${dy}${o.italic ? ' font-style="italic"' : ''}>${esc(t)}</tspan>`;
    }
    const fill = color ? ` fill="var(${color})"` : '';
    return `<text x="${r2(x)}" y="${r2(y)}" text-anchor="${anchor}" font-size="${FONT}"${fill}${weight ? ` font-weight="${weight}"` : ''} data-label="${esc(id)}">${inner}</text>`;
  }
  const it = t => [t, { italic: true }];
  const sub = t => [t, { sub: true }];
  const up = t => [t, {}];

  function groundSymbol(x, y, out, id) {
    out.bodies.push({ id, x0: x - 11, x1: x + 11, y0: y, y1: y + 14 });
    return `<path d="M${r2(x)} ${y}V${y + 4}M${r2(x - 11)} ${y + 4}H${r2(x + 11)}M${r2(x - 7)} ${y + 9}H${r2(x + 7)}M${r2(x - 3)} ${y + 14}H${r2(x + 3)}" stroke-width="${STROKE}"/>`;
  }
  // Elements from the rail (y = a) to the ground wire (y = b) at x
  function capacitorV(x, a, b, out, id, attrs = '') {
    const m = (a + b) / 2, p = m - 4, q = m + 4;
    out.bodies.push({ id, x0: x - 11, x1: x + 11, y0: p - 1, y1: q + 1 });
    return `<g${attrs}><path d="M${r2(x)} ${a}V${p}M${r2(x)} ${q}V${b}" stroke-width="${STROKE}"/>` +
      `<path d="M${r2(x - 11)} ${p}H${r2(x + 11)}M${r2(x - 11)} ${q}H${r2(x + 11)}" stroke-width="${PLATE}"/></g>`;
  }
  function inductorV(x, a, b, out, id, attrs = '') {
    const m = (a + b) / 2, top = m - 20, bottom = m + 20, step = (bottom - top) / 4;
    let d = `M${r2(x)} ${a}V${top}`;
    for (let k = 0; k < 4; k++) d += `A 6 ${r2(step / 2)} 0 0 1 ${r2(x)} ${r2(top + step * (k + 1))}`;
    d += `V${b}`;
    out.bodies.push({ id, x0: x - 1, x1: x + 7, y0: top, y1: bottom });
    return `<path d="${d}" stroke-width="${STROKE}"${attrs}/>`;
  }
  function resistorV(x, a, b, out, id, attrs = '') {
    const m = (a + b) / 2, top = m - 20, bottom = m + 20, step = (bottom - top) / 6;
    let d = `M${r2(x)} ${a}V${top}`;
    for (let k = 0; k < 6; k++) d += `L${r2(x + (k % 2 ? -6 : 6))} ${r2(top + step * (k + 0.5))}`;
    d += `L${r2(x)} ${bottom}V${b}`;
    out.bodies.push({ id, x0: x - 6, x1: x + 6, y0: top, y1: bottom });
    return `<path d="${d}" stroke-width="${LINE_STROKE}" fill="none"${attrs}/>`;
  }
  // The current source of the kick: a circle with an arrow upward, between the rail and the ground wire
  function sourceV(x, a, b, out, id) {
    const m = (a + b) / 2;
    out.bodies.push({ id, x0: x - 11, x1: x + 11, y0: m - 11, y1: m + 11 });
    return `<path d="M${r2(x)} ${a}V${m - 11}M${r2(x)} ${m + 11}V${b}" stroke-width="${STROKE}"/><circle cx="${r2(x)}" cy="${m}" r="11" stroke-width="${STROKE}" fill="none"/>` +
      `<path d="M${r2(x)} ${m + 6}V${m - 6}M${r2(x - 4)} ${m - 2}L${r2(x)} ${m - 6}L${r2(x + 4)} ${m - 2}" stroke-width="${STROKE}"/>`;
  }
  function svgOpen(kind, width, height, extra = '') {
    return `<svg xmlns="${SVG_NS}" viewBox="0 0 ${width} ${height}" width="${width}" height="${height}" role="img" aria-label="${esc(SCHEMATIC[kind].title)}" data-output="schematic" data-panel="${kind}"${extra} style="display:block;width:${width}px;max-width:100%;height:auto">`;
  }
  function svgBody(title, wires, colored, labels, out, width) {
    const t = label(out, title, 4, ROW.title, 'start', { id: 'title', weight: 600 });
    return `<g fill="none" stroke="var(--text)" stroke-linecap="round" stroke-linejoin="round">${wires}</g>${colored}` +
      `<g fill="var(--text)" stroke="none" style="font-family:var(--sans)">${t}${labels}</g></svg>`;
  }

  // (a) The node, its capacitor, its inductor and the shorted line
  function circuitMarkup(S) {
    const K = SCHEMATIC.circuit, out = { boxes: [], bodies: [] }, on = Boolean(S.s);
    const xs = 20, xn = 52, xc = 76, xl = 160, x0 = 222, x1 = 330, yr = ROW.rail, yg = ROW.ground, yb = yr + 14;
    let wires = '', colored = '', labels = '';
    wires += `<path d="M${xs} ${yr}H${x0}M${xs} ${yg}H${x0}" stroke-width="${STROKE}"/>`;
    wires += sourceV(xs, yr, yg, out, 'source') + capacitorV(xc, yr, yg, out, 'C');
    wires += on ? inductorV(xl, yr, yg, out, 'L') : inductorV(xl, yr, yg, out, 'L', ' stroke="var(--muted)" stroke-dasharray="4 3" data-off="true"');
    wires += groundSymbol(xs, yg, out, 'ground');
    // the return conductor of the line joins the ground wire at the near end
    wires += `<path d="M${x0} ${yb}V${yg}" stroke-width="${STROKE}"/>`;
    // the line: two conductors from the node to the far end, and the short across them
    colored += `<g fill="none" stroke="var(--plot-primary)" stroke-linecap="round" data-element="line">` +
      `<path d="M${x0} ${yr}H${x1}M${x0} ${yb}H${x1}" stroke-width="${LINE_STROKE}"/><path d="M${x1} ${yr}V${yb}" stroke-width="${MARKED_STROKE + 0.5}"/></g>`;
    out.bodies.push({ id: 'line', x0, x1, y0: yr - 1, y1: yb + 1 });
    colored += `<circle cx="${xn}" cy="${yr}" r="${NODE_R}" fill="var(--text)" stroke="none"/>`;
    labels += label(out, [it('q'), up('δ('), it('t'), up(')')], xs, ROW.label, 'middle', { id: 'kick' });
    labels += label(out, [it('V')], xn, ROW.label, 'middle', { id: 'node' });
    labels += label(out, [it('C'), up(` = ${S.text.C}`)], xc, ROW.below, 'middle', { id: 'C' });
    labels += label(out, on ? [it('L'), up(` = ${S.text.L}`)] : [it('L'), up(' off')], xl, ROW.below, 'middle', { id: 'L' });
    labels += label(out, [it('Z'), sub('0'), up(' = '), it('R'), up(` = ${S.text.R}`)], x0 + 4, ROW.label, 'start', { id: 'Z0' });
    labels += label(out, [it('D'), up(` = ${S.text.D}`)], x0 + 8, 82, 'start', { id: 'D' });
    labels += label(out, [up('τ = '), it('D'), up('/'), it('v'), up(` = ${S.text.tau}`)], x0 + 8, 98, 'start', { id: 'tau' });
    labels += label(out, 'far end shorted', x0 + 8, 114, 'start', { id: 'short' });
    const svg = svgOpen('circuit', K.width, K.height, ` data-resonator="${on ? 'on' : 'off'}"`) + svgBody(K.title, wires, colored, labels, out, K.width);
    return { svg, width: K.width, height: K.height, boxes: out.boxes, bodies: out.bodies };
  }

  // (b) The resistor circuit
  function resistorMarkup(S) {
    const K = SCHEMATIC.resistor, out = { boxes: [], bodies: [] }, on = Boolean(S.s);
    const xs = 20, xn = 52, xc = 76, xl = 136, xr = 210, yr = ROW.rail, yg = ROW.ground;
    let wires = '', colored = '', labels = '';
    wires += `<path d="M${xs} ${yr}H${xr}M${xs} ${yg}H${xr}" stroke-width="${STROKE}"/>`;
    wires += sourceV(xs, yr, yg, out, 'source') + capacitorV(xc, yr, yg, out, 'C');
    wires += on ? inductorV(xl, yr, yg, out, 'L') : inductorV(xl, yr, yg, out, 'L', ' stroke="var(--muted)" stroke-dasharray="4 3" data-off="true"');
    wires += groundSymbol(xs, yg, out, 'ground');
    colored += `<g fill="none" stroke="var(--plot-secondary)" stroke-linecap="round" data-element="resistor">${resistorV(xr, yr, yg, out, 'R')}</g>`;
    colored += `<circle cx="${xn}" cy="${yr}" r="${NODE_R}" fill="var(--text)" stroke="none"/>`;
    labels += label(out, [it('q'), up('δ('), it('t'), up(')')], xs, ROW.label, 'middle', { id: 'kick' });
    labels += label(out, [it('V')], xn, ROW.label, 'middle', { id: 'node' });
    labels += label(out, [it('C')], xc, ROW.below, 'middle', { id: 'C' });
    labels += label(out, on ? [it('L')] : [it('L'), up(' off')], xl, ROW.below, 'middle', { id: 'L' });
    labels += label(out, [it('R'), up(` = ${S.text.R}`)], xr, ROW.below, 'middle', { id: 'R' });
    const svg = svgOpen('resistor', K.width, K.height, ` data-resonator="${on ? 'on' : 'off'}"`) + svgBody(K.title, wires, colored, labels, out, K.width);
    return { svg, width: K.width, height: K.height, boxes: out.boxes, bodies: out.bodies };
  }

  // The tanks shown at a width: all the model's tanks (up to five) from TANKS_WIDE_FROM, else the first, the marked
  // one (or the second when the marked one is the first or the last) and the last
  function tanksShown(S, width) {
    const list = S.tanks;
    if (width >= TANKS_WIDE_FROM || list.length <= 3) return list.slice();
    const marked = list.find(t => t.marked);
    const middle = marked && marked !== list[0] && marked !== list[list.length - 1] ? marked : list[1];
    return [list[0], middle, list[list.length - 1]];
  }
  // (c) The Foster form: tanks in series from the node to the ground
  function tanksMarkup(S, available) {
    const K = SCHEMATIC.tanks, out = { boxes: [], bodies: [] };
    const width = Math.max(K.width, Math.min(K.wide, Math.floor(available || K.width)));
    const shown = tanksShown(S, width), n = shown.length;
    const xn = 14, xg = width - 16, yr = ROW.rail, half = 15;
    // the tanks evenly spaced between the node and the ground, an ellipsis wherever indices are skipped
    const pitch = (xg - xn) / n, centers = shown.map((_, i) => xn + pitch * (i + 0.5));
    let wires = '', colored = '', labels = '';
    let x = xn;
    shown.forEach((tk, i) => {
      const cx = centers[i], a = cx - half, b = cx + half;
      const gapNext = i + 1 < n && shown[i + 1].k > tk.k + 1;
      wires += `<path d="M${r2(x)} ${yr}H${r2(a)}" stroke-width="${STROKE}"/>`;
      const role = tk.marked ? 'accent' : 'primary', sw = tk.marked ? MARKED_STROKE : LINE_STROKE - 0.5;
      // the tank: the inductor on top, the capacitor below, joined at both ends
      const yt = yr - 12, yb = yr + 12;
      let d = `M${r2(a)} ${yt}V${yb}M${r2(b)} ${yt}V${yb}M${r2(a)} ${yt}H${r2(cx - 10)}`;
      for (let k = 0; k < 4; k++) d += `A 2.5 5 0 0 1 ${r2(cx - 10 + 5 * (k + 1))} ${yt}`;
      d += `H${r2(b)}M${r2(a)} ${yb}H${r2(cx - 3)}M${r2(cx + 3)} ${yb}H${r2(b)}`;
      colored += `<g fill="none" stroke="var(--plot-${role})" stroke-linecap="round" data-tank="${tk.k}"${tk.marked ? ' data-marked="true"' : ''}>` +
        `<path d="${d}" stroke-width="${sw}"/><path d="M${r2(cx - 3)} ${yb - 7}V${yb + 7}M${r2(cx + 3)} ${yb - 7}V${yb + 7}" stroke-width="${sw + 1}"/></g>`;
      out.bodies.push({ id: `tank-${tk.k}`, x0: a, x1: b, y0: yt - 6, y1: yb + 7 });
      x = b;
      if (gapNext) {
        const mid = (b + centers[i + 1] - half) / 2;
        wires += `<path d="M${r2(b)} ${yr}H${r2(mid - 12)}M${r2(mid + 12)} ${yr}H${r2(centers[i + 1] - half)}" stroke-width="${STROKE}"/>`;
        labels += label(out, '⋯', mid, yr + 4, 'middle', { id: `gap-${tk.k}` });
        x = centers[i + 1] - half;
      }
      const color = tk.marked ? '--plot-accent' : null, weight = tk.marked ? 600 : null;
      labels += label(out, [it('k'), up(` = ${tk.k}`)], cx, 78, 'middle', { id: `k-${tk.k}`, color, weight });
      labels += label(out, tk.fText, cx, 94, 'middle', { id: `f-${tk.k}`, color, weight });
      labels += label(out, tk.cText, cx, 110, 'middle', { id: `c-${tk.k}`, color, weight });
    });
    wires += `<path d="M${r2(x)} ${yr}H${xg}V${yr + 22}" stroke-width="${STROKE}"/>` + groundSymbol(xg, yr + 22, out, 'ground');
    colored += `<circle cx="${xn}" cy="${yr}" r="${NODE_R}" fill="var(--text)" stroke="none"/>`;
    labels += label(out, [it('V')], xn, ROW.label, 'middle', { id: 'node' });
    labels += label(out, [up(`${S.countText} tanks, every mode below 30 GHz`)], 4, 128, 'start', { id: 'count' });
    labels += label(out, [it('f'), sub('k'), up(' = '), it('ω'), sub('k'), up('/2π,  '), it('C'), up('′'), sub('k'), up(' = '), it('B'), sub('k'), up('/2')], 4, 144, 'start', { id: 'rule' });
    const svg = svgOpen('tanks', width, K.height, ` data-tanks="${shown.map(t => t.k).join(' ')}"`) + svgBody(K.title, wires, colored, labels, out, width);
    return { svg, width, height: K.height, boxes: out.boxes, bodies: out.bodies, shown };
  }

  StudyLab.register('lossy-resonator-continuum', function mount(root, ctx) {
    const model = ctx.model;
    const doc = root.ownerDocument || document;
    const make = (tag, parent, className) => {
      const e = doc.createElement(tag);
      if (className) e.className = className;
      if (parent) parent.appendChild(e);
      return e;
    };
    const widthOf = node => (node && typeof node.getBoundingClientRect === 'function' ? node.getBoundingClientRect().width : 0);
    // the whole pixels of a figure's width, rounded down, so that the SVG is never wider than its figure
    const figureWidth = p => Math.floor((widthOf(p.figure) || 600) + 1e-6);

    const layout = ctx.layout(root);
    ctx.controls.fromCard(layout.controls);
    const outputs = ctx.card.outputs || [];

    // The schematics: one figure with its title and three cells
    const scheme = make('figure', layout.plots, 'study-plot lab-schematic');
    Object.assign(scheme.style, { overflowX: 'auto', margin: '0 0 12px' });
    const schemeCaption = make('figcaption', scheme, 'plot-title');
    schemeCaption.textContent = (outputs.find(o => o.id === 'schematic') || {}).title || 'The circuit being solved';
    Object.assign(schemeCaption.style, { display: 'block', margin: '0', height: `${TITLE_HEIGHT}px`, lineHeight: `${TITLE_HEIGHT}px`, fontSize: `${FONT}px`, whiteSpace: 'nowrap' });
    const schemeRow = make('div', scheme, 'plot-svg lab-schematic-row');
    Object.assign(schemeRow.style, { display: 'flex', flexWrap: 'wrap', gap: '4px 16px', alignItems: 'flex-start' });
    const cells = ['circuit', 'resistor', 'tanks'].map(kind => {
      const cell = make('div', schemeRow, 'lab-schematic-cell');
      // a panel wider than the figure is scaled down to its width, never cut (phone widths)
      Object.assign(cell.style, { flex: kind === 'tanks' ? '1 1 100%' : '0 1 auto', minWidth: '0', maxWidth: '100%' });
      return { kind, cell, markup: null, shown: null };
    });

    // The plots, each a figure with its title, its SVG and its legend
    const grid = make('div', layout.plots, 'lab-plot-row');
    Object.assign(grid.style, { display: 'flex', flexWrap: 'wrap', gap: '0 16px', alignItems: 'flex-start' });
    const plots = PLOTS.map(spec => {
      const cell = make('div', grid, 'lab-plot-cell');
      Object.assign(cell.style, { flex: CELL_FLEX_NARROW, minWidth: '0', maxWidth: `${MAX_PLOT_WIDTH}px` });
      const figure = make('figure', cell, 'study-plot');
      Object.assign(figure.style, { overflowX: 'auto', margin: '0 0 12px' });
      const caption = make('figcaption', figure, 'plot-title');
      caption.textContent = (outputs.find(o => o.id === spec.id) || {}).title || spec.title;
      Object.assign(caption.style, { display: 'block', margin: '0', height: `${TITLE_HEIGHT}px`, lineHeight: `${TITLE_HEIGHT}px`, fontSize: `${FONT}px`, whiteSpace: 'nowrap' });
      const holder = make('div', figure, 'plot-svg');
      const legend = make('div', figure, 'plot-legend');
      const entries = legendEntries(spec);
      Object.assign(legend.style, { display: 'flex', flexDirection: 'row', flexWrap: 'wrap', alignItems: 'center', gap: `0 ${LEGEND_GAP}px`,
        minHeight: `${LEGEND_ROW}px`, lineHeight: `${LEGEND_ROW}px`, fontSize: `${FONT}px`, padding: `0 ${LEGEND_PADDING}px` });
      legend.innerHTML = legendMarkup(entries);
      return { spec, cell, figure, caption, holder, legend, entries, width: 0, markup: null, shownSvg: null };
    });

    // The last result: its modes are borrowed while the line length, the resistance and the toggle stay
    let last = null, misses = 0, destroyed = false, schemeWidth = 0;
    function render(p) {
      if (!last) return;
      p.width = figureWidth(p);
      p.markup = plotMarkup(p.spec, p.width, last, `${ctx.id}-${p.spec.id}`);
      if (p.markup.svg !== p.shownSvg) { p.holder.innerHTML = p.markup.svg; p.shownSvg = p.markup.svg; }
    }
    function renderSchematic() {
      if (!last) return;
      schemeWidth = Math.floor((widthOf(scheme) || 600) + 1e-6);
      for (const c of cells) {
        const mk = c.kind === 'circuit' ? circuitMarkup(last.schematic) : c.kind === 'resistor' ? resistorMarkup(last.schematic) : tanksMarkup(last.schematic, schemeWidth);
        if (!c.markup || mk.svg !== c.markup.svg) c.cell.innerHTML = mk.svg;
        c.markup = mk;
      }
    }
    function draw() {
      if (destroyed) return;
      const next = model.compute(ctx.state.all(), last);
      if (!next.cache.modes) misses++;
      last = next;
      renderSchematic();
      for (const p of plots) render(p);
      ctx.readouts(layout.readouts, last.readouts);
    }

    // The layout of the plots from the width of their container
    let narrow = null;
    function applyLayout() {
      if (destroyed) return;
      const next = !(widthOf(layout.plots) >= NARROW_BELOW);
      if (next !== narrow) {
        narrow = next;
        for (const p of plots) p.cell.style.flex = narrow ? CELL_FLEX_NARROW : CELL_FLEX_WIDE;
      }
      for (const p of plots) if (figureWidth(p) !== p.width) render(p);
      if (Math.floor((widthOf(scheme) || 600) + 1e-6) !== schemeWidth) renderSchematic();
    }

    const host = typeof window !== 'undefined' ? window : null;
    const observer = typeof ResizeObserver === 'function' ? new ResizeObserver(() => { if (!destroyed) applyLayout(); }) : null;
    if (observer) { observer.observe(root); observer.observe(scheme); for (const p of plots) observer.observe(p.figure); }
    else if (host && typeof host.addEventListener === 'function') host.addEventListener('resize', applyLayout);
    // Redraws on every state change, without debouncing
    const unsubscribe = ctx.state.onChange(draw);
    draw();
    applyLayout();
    return {
      destroy() {
        destroyed = true;
        unsubscribe();
        if (observer) observer.disconnect();
        else if (host && typeof host.removeEventListener === 'function') host.removeEventListener('resize', applyLayout);
        last = null;
      },
      // For the checks: the plots, the schematics, the drawing helpers, the layout and the last update
      plots, cells, scheme, PLOTS, STYLES, SCHEMATIC, FONT, MIN_TEXT, MARGIN, FRAME_HEIGHT, TITLE_HEIGHT, LEGEND_ROW, NARROW_BELOW, MIN_WIDTH,
      LEGEND_GAP, LEGEND_PADDING, X_TICK_BASELINE, X_TITLE_BASELINE, Y_TICKS, STEM_OPACITY, AREA_OPACITY, DENSE_BELOW, SPARSE_FROM, stemLook, areaPath, BAND_OPACITY, TANKS_WIDE_FROM,
      applyLayout, render: () => { renderSchematic(); for (const p of plots) render(p); },
      textWidth, textBox, tickText, niceTicks, axesSpec, frameAt, plotMarkup, legendEntries, legendRows, legendMarkup, returnsDrawn,
      circuitMarkup, resistorMarkup, tanksMarkup, tanksShown,
      get narrow() { return narrow; },
      get misses() { return misses; },
      get last() { return last; }
    };
  });
})();

}).call(window);
