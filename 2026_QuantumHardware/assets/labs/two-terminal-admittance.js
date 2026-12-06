/* two-terminal-admittance: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['two-terminal-admittance'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // Module 24's lab: the admittance of the first worked example, the panel "The example's admittance as a
  // rational function" made interactive, in the course's sign h(omega) = int h(t) e^{i omega t} dt, so a
  // signal varies as e^{-i omega t} and the element admittances are -i omega C, i/(omega L) and 1/R.
  //
  // The network: R_2 in series with L_2, that pair in parallel with C_2, the result in series with R_1, all
  // in parallel with the series pair C_1, L_1 (branch 1). Units: Omega_2 = 1/sqrt(L_2 C_2) and
  // Z_2 = sqrt(L_2/C_2), so L_2 = C_2 = 1; branch 1 has sqrt(L_1/C_1) = Z_2 and Omega_1 = 1/sqrt(L_1 C_1) =
  // rho Omega_2, so L_1 = C_1 = 1/rho. With u = omega/Omega_2 (complex in the plane), the normalized
  // sigma = -i u, which is s = -i omega over Omega_2, r_k = R_k/Z_2 and y = Y Z_2:
  //
  //   nested form (written in the tests only):
  //     y2 = 1/(r2 + sigma) + sigma,  y3 = y2/(1 + r1 y2),  y4 = sigma rho/(rho^2 + sigma^2),  y = y3 + y4
  //   rational form (used here, by Horner's rule in sigma), the lab note's display:
  //     N3 = 1 + r2 sigma + sigma^2,  D3 = r1 + r2 + (1 + r1 r2) sigma + r1 sigma^2,
  //     N = N3 (1 + sigma^2/rho^2) + (sigma/rho) D3,  Den = D3 (1 + sigma^2/rho^2),  y = N/Den,
  //   whose coefficients are the panel's a_k and b_k in these units; the impedance is z = Z/Z_2 = Den/N.
  //
  // Poles of Y in closed form: u = +-rho (branch 1, the loop of C_1 and L_1 when the port is shorted) and
  // the roots of D3 = r1 sigma^2 + (1 + r1 r2) sigma + (r1 + r2) (the loop through R_1 and the inner
  // network). For r1 = 0, D3 is linear with the root sigma = -r2. For r1 > 0, A = r1, B = 1 + r1 r2,
  // C = r1 + r2, Delta = B^2 - 4 A C: a double root sigma = -B/(2A) when |Delta| <= 1e-12 B^2; for Delta > 0,
  // q = -(B + sqrt(Delta))/2, sigma1 = q/A and sigma2 = C/q (no cancellation); for Delta < 0,
  // sigma = (-B +- i sqrt(-Delta))/(2A). Each root sigma is reported as u = i sigma, so that every pole and
  // zero of a passive setting lies in the closed lower half plane.
  // Zeros of Y (the poles of Z, the free oscillations with the port open): the four roots of N, by
  // Durand-Kerner iteration on the monic quartic in sigma, starting points (0.4 + 0.9i)^k, at most 500
  // sweeps, stopping when every correction is below 1e-13, each root then polished by two Newton steps; two
  // roots closer than 1e-6 are one double root, placed at the zero of N' that Newton's method reaches from
  // their mean.
  //
  // The real-axis grid u_k = k/400, k = 0..1200, contains every knob value of rho (step 0.01), so the
  // sample u = rho is always a pole sample of Y, and so is u = 0 without resistance. The response plot shows
  // the imaginary part (solid) and the real part (dashed) of Y Z_2 or of Z/Z_2, chosen by the knob view, in
  // the fixed frame [-5, 5]. A sample where the plotted function has a pole carries no value, and a trace
  // also breaks between two samples that straddle a real pole of the plotted function (a zero of Y on the
  // axis in the impedance view). No NaN or infinite value leaves this file: the traces are lists of finite
  // polylines, and undefined samples are flagged.
  //
  // The circuit drawn by the view comes from circuit(): its elements with their nodes, symbols and values
  // in the module's units, the source at the port for the chosen view (a voltage source for Y = I/V, a
  // current source for Z = V/I), and the free oscillations of the network with that source switched off.
  //
  // Every knob value is replaced by the nearest point of its step grid, n/100 with the integer
  // n = round(100 v), and the displayed coefficients are exact decimals of those integers.
  // Pure arithmetic: no DOM, no storage, no randomness.

  const MINUS = '−';
  const NBSP = '\u00a0';              // keeps "u = value" on one line in a narrow readout
  const IDS = Object.freeze(['r1', 'r2', 'rho', 'view']);
  const NUMERIC_IDS = Object.freeze(['r1', 'r2', 'rho']);
  const VIEWS = Object.freeze(['Y', 'Z']);
  const RANGES = Object.freeze({ r1: Object.freeze([0, 3]), r2: Object.freeze([0, 3]), rho: Object.freeze([0.3, 2.5]) });
  const STEPS = Object.freeze({ r1: 0.01, r2: 0.01, rho: 0.01 });
  const GRID = Object.freeze({ r1: 100, r2: 100, rho: 100 });   // a value is n / GRID[id]
  const DEFAULTS = Object.freeze({ r1: 0, r2: 0, rho: 1.6, view: 'Y' });

  // The real-axis grid: u_k = k / SAMPLE_DIVISOR for k = 0..SAMPLES - 1
  const SAMPLES = 1201, SAMPLE_DIVISOR = 400;

  // Fixed frames: nothing rescales while a control moves
  const FREQUENCY_AXIS = Object.freeze([0, 3]);
  const RESPONSE_AXIS = Object.freeze([-5, 5]);            // Im and Re of Y Z_2, or of Z/Z_2
  const PLANE_X = Object.freeze([-3, 3]);                  // Re u
  const PLANE_Y = Object.freeze([-3, 0.5]);                // Im u

  // Tolerances of the method
  const POLE_SAMPLE_TOL = 1e-9;    // a sample this close to a closed-form real pole is a pole sample
  const REAL_TOL = 1e-9;           // |Im u| at most this is a point on the real axis
  const DOUBLE_TOL = 1e-12;        // |Delta| <= DOUBLE_TOL B^2 is a double pole
  const DK_SWEEPS = 500, DK_TOL = 1e-13, POLISH_STEPS = 2;
  const CLUSTER_TOL = 1e-6;
  const PASSIVE_TOL = 1e-12;       // Re y >= -PASSIVE_TOL max(1, |y|) counts as nonnegative

  const READOUTS = Object.freeze([
    ['poles-1', 'Poles from C1 and L1'],
    ['poles-2', 'Poles through R1'],
    ['zeros', 'Zeros of Y (poles of Z)'],
    ['y-zero', 'Y(0) Z2'],
    ['y-infinity', 'Y(∞) Z2'],
    ['passive', 'Re Y on the axis'],
    ['off-frame', 'Outside the plane']
  ]);
  const READOUT_IDS = Object.freeze(READOUTS.map(r => r[0]));
  const READOUT_LABELS = Object.freeze(Object.fromEntries(READOUTS));
  const INFINITE = 'infinite';
  const NONNEGATIVE = 'nonnegative everywhere';
  const NONE = 'none';
  const DOUBLE = '(double)';
  const DEFINITION_TITLE = 'The admittance in σ = −iu, with the current values';

  // ---------------------------------------------------------------------------
  // Complex arithmetic on [re, im]
  // ---------------------------------------------------------------------------

  const cadd = (a, b) => [a[0] + b[0], a[1] + b[1]];
  const csub = (a, b) => [a[0] - b[0], a[1] - b[1]];
  const cmul = (a, b) => [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]];
  function cdiv(a, b) {
    // Smith's algorithm, which avoids overflow for large |b|
    if (Math.abs(b[0]) >= Math.abs(b[1])) {
      const r = b[1] / b[0], d = b[0] + b[1] * r;
      return [(a[0] + a[1] * r) / d, (a[1] - a[0] * r) / d];
    }
    const r = b[0] / b[1], d = b[0] * r + b[1];
    return [(a[0] * r + a[1]) / d, (a[1] * r - a[0]) / d];
  }
  const cabs = a => Math.hypot(a[0], a[1]);
  // u = i sigma and sigma = -i u
  const uOfSigma = z => [-z[1] + 0, z[0] + 0];
  const sigmaOfU = u => [u[1] + 0, -u[0] + 0];

  // A polynomial with ascending coefficients (real or complex) at the complex point z, by Horner's rule
  function horner(coeffs, z) {
    const c = k => (Array.isArray(coeffs[k]) ? coeffs[k] : [coeffs[k], 0]);
    let p = c(coeffs.length - 1);
    for (let k = coeffs.length - 2; k >= 0; k--) p = cadd(cmul(p, z), c(k));
    return p;
  }
  // The ascending coefficients of the derivative
  const derivative = coeffs => coeffs.slice(1).map((c, k) => (Array.isArray(c) ? [c[0] * (k + 1), c[1] * (k + 1)] : c * (k + 1)));

  // ---------------------------------------------------------------------------
  // Parameters and coefficients
  // ---------------------------------------------------------------------------

  // Card values (ids of lab.yaml), clamped to their ranges and snapped to their step grids. Returns the
  // values, the integers n (value = n / GRID) and the view.
  function parameters(params) {
    if (params === null || typeof params !== 'object') throw new TypeError('parameters must be an object');
    for (const key of Object.keys(params)) if (!Object.hasOwn(DEFAULTS, key)) throw new RangeError(`Unknown parameter ${key}`);
    const p = { ...DEFAULTS, ...params }, values = {}, n = {};
    for (const key of NUMERIC_IDS) {
      const v = p[key], [lo, hi] = RANGES[key], G = GRID[key];
      if (typeof v !== 'number' || !Number.isFinite(v)) throw new TypeError(`${key} must be a finite number`);
      const k = Math.min(Math.round(hi * G), Math.max(Math.round(lo * G), Math.round(v * G))) + 0;
      n[key] = k;
      values[key] = k / G;
    }
    if (!VIEWS.includes(p.view)) throw new RangeError(`view must be Y or Z, not ${p.view}`);
    values.view = p.view;
    return { values, n };
  }

  // Everything that depends only on the controls: N3, D3, and N and Den with ascending coefficients
  function prepare(params) {
    if (params && params.n && params.values && params.N) return params;
    const { values, n } = parameters(params);
    const r1 = values.r1, r2 = values.r2, rho = values.rho, rho2 = rho * rho;
    const N3 = [1, r2, 1];
    const D3 = [r1 + r2, 1 + r1 * r2, r1];
    const N = [1, r2 + (r1 + r2) / rho, 1 + 1 / rho2 + (1 + r1 * r2) / rho, r2 / rho2 + r1 / rho, 1 / rho2];
    const Den = [r1 + r2, 1 + r1 * r2, r1 + (r1 + r2) / rho2, (1 + r1 * r2) / rho2, r1 / rho2];
    return { params: values, values, n, r1, r2, rho, view: values.view, N3, D3, N, Den, lossless: n.r1 === 0 && n.r2 === 0 };
  }

  // y = Y Z_2 at the complex point u by the rational form in sigma = -i u; null where Den(sigma) is exactly zero
  function admittance(input, u) {
    const q = prepare(input), sigma = sigmaOfU(Array.isArray(u) ? u : [u, 0]);
    const den = horner(q.Den, sigma);
    if (den[0] === 0 && den[1] === 0) return null;
    return cdiv(horner(q.N, sigma), den);
  }
  // z = Z/Z_2 = 1/y at the complex point u; null where N(sigma) is exactly zero
  function impedance(input, u) {
    const q = prepare(input), sigma = sigmaOfU(Array.isArray(u) ? u : [u, 0]);
    const num = horner(q.N, sigma);
    if (num[0] === 0 && num[1] === 0) return null;
    return cdiv(horner(q.Den, sigma), num);
  }

  // ---------------------------------------------------------------------------
  // Poles in closed form
  // ---------------------------------------------------------------------------

  // The roots of D3 in sigma, with multiplicities
  function d3Roots(q) {
    const A = q.r1, B = 1 + q.r1 * q.r2, C = q.r1 + q.r2;
    if (q.n.r1 === 0) return [{ sigma: [-q.r2 + 0, 0], multiplicity: 1 }];
    const Delta = B * B - 4 * A * C;
    if (Math.abs(Delta) <= DOUBLE_TOL * B * B) return [{ sigma: [-B / (2 * A), 0], multiplicity: 2 }];
    if (Delta > 0) {
      const qq = -(B + Math.sqrt(Delta)) / 2;
      return [{ sigma: [qq / A, 0], multiplicity: 1 }, { sigma: [C / qq, 0], multiplicity: 1 }];
    }
    const re = -B / (2 * A), im = Math.sqrt(-Delta) / (2 * A);
    return [{ sigma: [re, im], multiplicity: 1 }, { sigma: [re, -im], multiplicity: 1 }];
  }

  // Sorted by real part of u, then by imaginary part; real parts within REAL_TOL are equal, so that the
  // rounding residue of a root on the imaginary axis does not order it
  const byPosition = (a, b) => (Math.abs(a.u[0] - b.u[0]) > REAL_TOL ? a.u[0] - b.u[0] : a.u[1] - b.u[1]);

  // Every pole of Y as {u, sigma, multiplicity, loop}: u = +-rho exactly (loop 1, C_1 and L_1), and the
  // roots of D3 (loop 2, through R_1 and the inner network)
  function poles(input) {
    const q = prepare(input);
    const out = [
      { u: [q.rho, 0], sigma: sigmaOfU([q.rho, 0]), multiplicity: 1, loop: 1 },
      { u: [-q.rho, 0], sigma: sigmaOfU([-q.rho, 0]), multiplicity: 1, loop: 1 }
    ];
    for (const r of d3Roots(q)) out.push({ u: uOfSigma(r.sigma), sigma: r.sigma, multiplicity: r.multiplicity, loop: 2 });
    return out.sort(byPosition);
  }

  // ---------------------------------------------------------------------------
  // Zeros by Durand-Kerner iteration
  // ---------------------------------------------------------------------------

  // The roots of a polynomial with real ascending coefficients (leading coefficient nonzero), with the
  // cluster rule: roots closer than CLUSTER_TOL merge into one root of multiplicity m, placed at the zero
  // of the (m-1)th derivative that Newton's method reaches from their mean. Returns {roots, sweeps}.
  function polynomialRoots(coeffs) {
    const n = coeffs.length - 1, lead = coeffs[n];
    if (!(n >= 1) || lead === 0) throw new RangeError('polynomialRoots needs a nonzero leading coefficient');
    const monic = coeffs.map(c => c / lead);
    const p = z => horner(monic, z), dp = derivative(monic);
    const seed = [0.4, 0.9];
    const z = [];
    for (let k = 0, w = [1, 0]; k < n; k++, w = cmul(w, seed)) z.push(w);
    let sweeps = 0;
    for (; sweeps < DK_SWEEPS; sweeps++) {
      let largest = 0;
      for (let i = 0; i < n; i++) {
        let den = [1, 0];
        for (let j = 0; j < n; j++) if (j !== i) den = cmul(den, csub(z[i], z[j]));
        const step = cdiv(p(z[i]), den);
        if (!Number.isFinite(step[0]) || !Number.isFinite(step[1])) continue;
        z[i] = csub(z[i], step);
        largest = Math.max(largest, cabs(step));
      }
      if (largest < DK_TOL) { sweeps++; break; }
    }
    // Two Newton steps on each root
    for (let i = 0; i < n; i++) {
      for (let k = 0; k < POLISH_STEPS; k++) {
        const d = horner(dp, z[i]);
        if (d[0] === 0 && d[1] === 0) break;
        const step = cdiv(p(z[i]), d);
        if (!Number.isFinite(step[0]) || !Number.isFinite(step[1])) break;
        z[i] = csub(z[i], step);
      }
    }
    // Clusters: connected groups of roots closer than CLUSTER_TOL
    const group = z.map((_, i) => i);
    const find = i => (group[i] === i ? i : (group[i] = find(group[i])));
    for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) if (cabs(csub(z[i], z[j])) < CLUSTER_TOL) group[find(i)] = find(j);
    const members = new Map();
    for (let i = 0; i < n; i++) { const g = find(i); if (!members.has(g)) members.set(g, []); members.get(g).push(z[i]); }
    const roots = [];
    for (const list of members.values()) {
      const m = list.length;
      if (m === 1) { roots.push({ sigma: [list[0][0] + 0, list[0][1] + 0], multiplicity: 1 }); continue; }
      let w = [list.reduce((a, x) => a + x[0], 0) / m, list.reduce((a, x) => a + x[1], 0) / m];
      let f = monic;
      for (let k = 1; k < m; k++) f = derivative(f);
      const df = derivative(f);
      for (let k = 0; k < 100; k++) {
        const d = horner(df, w);
        if (d[0] === 0 && d[1] === 0) break;
        const step = cdiv(horner(f, w), d);
        if (!Number.isFinite(step[0]) || !Number.isFinite(step[1])) break;
        w = csub(w, step);
        if (cabs(step) <= 1e-16 * Math.max(1, cabs(w))) break;
      }
      roots.push({ sigma: [w[0] + 0, w[1] + 0], multiplicity: m });
    }
    return { roots, sweeps };
  }

  // Every zero of Y as {u, sigma, multiplicity}, from the roots of N in sigma
  function zeros(input) {
    const q = prepare(input);
    return polynomialRoots(q.N).roots.map(r => ({ u: uOfSigma(r.sigma), sigma: r.sigma, multiplicity: r.multiplicity })).sort(byPosition);
  }

  // ---------------------------------------------------------------------------
  // Limits and samples on the real axis
  // ---------------------------------------------------------------------------

  // Y(0) Z_2 = 1/(r1 + r2) and Y(infinity) Z_2 = 1/r1, null where infinite
  function limits(input) {
    const q = prepare(input);
    return {
      zero: q.n.r1 + q.n.r2 > 0 ? 1 / (q.r1 + q.r2) : null,
      infinity: q.n.r1 > 0 ? 1 / q.r1 : null
    };
  }

  const isReal = p => Math.abs(p.u[1]) <= REAL_TOL;

  // The samples u_k = k/400. kind 0: Y and Z both defined; 1: a pole sample of Y (Y undefined, Z = 0);
  // 2: a sample where Y = 0 exactly (Z undefined). yRe, yIm are Y Z_2 and zRe, zIm are Z/Z_2, 0 where
  // undefined (flagged by kind).
  function samples(input, polesList) {
    const q = prepare(input), P = polesList || poles(q);
    const realPoles = P.filter(isReal).map(p => p.u[0]);
    const u = new Float64Array(SAMPLES);
    const yRe = new Float64Array(SAMPLES), yIm = new Float64Array(SAMPLES), zRe = new Float64Array(SAMPLES), zIm = new Float64Array(SAMPLES);
    const kind = new Uint8Array(SAMPLES);
    const N = q.N, D = q.Den;
    for (let k = 0; k < SAMPLES; k++) {
      const x = k / SAMPLE_DIVISOR;
      u[k] = x;
      if (realPoles.some(p => Math.abs(x - p) <= POLE_SAMPLE_TOL)) { kind[k] = 1; continue; }
      // Horner's rule at sigma = -i x with real coefficients, inline: p sigma = (x Im p) - i (x Re p)
      let nr = N[4], ni = 0, dr = D[4], di = 0;
      for (let j = 3; j >= 0; j--) {
        const tn = ni * x + N[j]; ni = -nr * x; nr = tn;
        const td = di * x + D[j]; di = -dr * x; dr = td;
      }
      if (dr === 0 && di === 0) { kind[k] = 1; continue; }
      if (nr === 0 && ni === 0) { kind[k] = 2; continue; }
      const y = cdiv([nr, ni + 0], [dr, di + 0]), z = cdiv([dr, di + 0], [nr, ni + 0]);
      yRe[k] = y[0]; yIm[k] = y[1]; zRe[k] = z[0]; zIm[k] = z[1];
    }
    return { u, yRe, yIm, zRe, zIm, kind };
  }

  // ---------------------------------------------------------------------------
  // The traces: finite polylines only
  // ---------------------------------------------------------------------------

  // Polylines of the samples (x_k, v_k) inside the frame [lo, hi]. A line ends where it leaves the frame,
  // at the crossing linear in x and v, and starts again where it comes back; where two neighbors lie on
  // opposite sides outside the frame, the segment through the frame is kept, unless a pole of the plotted
  // function lies between them (cut(k) true for the interval k to k + 1). An undefined sample (defined(k)
  // false) ends the line.
  function clipTrace(xs, vs, defined, lo, hi, cut) {
    const out = [];
    let line = [], prev = null;
    const flush = () => { if (line.length > 1) out.push(line); line = []; };
    const cross = (a, b, edge) => [a[0] + (edge - a[1]) / (b[1] - a[1]) * (b[0] - a[0]), edge];
    for (let k = 0; k < xs.length; k++) {
      if (!defined(k)) { flush(); prev = null; continue; }
      const cur = [xs[k], vs[k]];
      const inside = cur[1] >= lo && cur[1] <= hi;
      if (prev && !(cut && cut(k - 1))) {
        const was = prev[1] >= lo && prev[1] <= hi;
        if (was && !inside) { line.push(cross(prev, cur, cur[1] > hi ? hi : lo)); flush(); }
        else if (!was && inside) line.push(cross(prev, cur, prev[1] > hi ? hi : lo));
        else if (!was && !inside && (prev[1] > hi) !== (cur[1] > hi)) out.push([cross(prev, cur, prev[1] > hi ? hi : lo), cross(prev, cur, cur[1] > hi ? hi : lo)]);
      } else if (prev) flush();      // a pole between the two samples ends the line
      if (inside) line.push(cur);
      prev = cur;
    }
    flush();
    return out;
  }

  // The response traces of the chosen view: imaginary and real parts of Y Z_2 (view Y) or Z/Z_2 (view Z).
  // A sample is undefined where the plotted function has a pole (kind 1 for Y, kind 2 for Z); the lines
  // also break between neighbors that straddle a real pole of the plotted function.
  function responseTraces(S, view, axisPolesY, axisZerosY) {
    const [lo, hi] = RESPONSE_AXIS, xs = S.u;
    const re = view === 'Y' ? S.yRe : S.zRe, im = view === 'Y' ? S.yIm : S.zIm;
    const bad = view === 'Y' ? 1 : 2;
    const defined = k => S.kind[k] !== bad;
    const straddled = view === 'Y' ? axisPolesY : axisZerosY;
    const cut = k => k >= 0 && k + 1 < xs.length && straddled.some(p => xs[k] < p - POLE_SAMPLE_TOL && p + POLE_SAMPLE_TOL < xs[k + 1]);
    return { imag: clipTrace(xs, im, defined, lo, hi, cut), real: clipTrace(xs, re, defined, lo, hi, cut) };
  }

  // ---------------------------------------------------------------------------
  // Readouts and the equation display
  // ---------------------------------------------------------------------------

  // |x| to three decimals, '0' when it rounds to zero
  function abs3(x) {
    const n = Math.round(Math.abs(x) * 1000);
    return n === 0 ? '0' : (n / 1000).toFixed(3);
  }
  const signed3 = x => { const a = abs3(x); return a !== '0' && x < 0 ? MINUS + a : a; };
  // |x| to one significant digit, written as a decimal (never in exponent form)
  function abs1(x) {
    const v = Number(Math.abs(x).toPrecision(1));
    return v.toFixed(Math.max(0, -Math.floor(Math.log10(v) + 1e-9)));
  }
  // A position u = a + bi to three decimals, the imaginary unit the letter i after its number; a zero part
  // omitted. An imaginary part off the axis (above REAL_TOL) that rounds to 0 at three decimals is printed to
  // one significant digit, so that a zero lifted off the real axis never reads as a real one.
  function complexText(u) {
    const re = abs3(u[0]), im = Math.abs(u[1]) > REAL_TOL && abs3(u[1]) === '0' ? abs1(u[1]) : abs3(u[1]);
    if (im === '0') return signed3(u[0]);
    const imag = `${im}i`;
    if (re === '0') return (u[1] < 0 ? MINUS : '') + imag;
    return `${signed3(u[0])}${u[1] < 0 ? MINUS : '+'}${imag}`;
  }
  const SUPERSCRIPT = { '0': '⁰', '1': '¹', '2': '²', '3': '³', '4': '⁴', '5': '⁵', '6': '⁶', '7': '⁷', '8': '⁸', '9': '⁹', '-': '⁻' };
  // Four significant digits, trailing zeros kept; a power of ten written as 10 with a superscript
  function sig4(x) {
    if (!Number.isFinite(x)) throw new RangeError('sig4 needs a finite number');
    const s = Math.abs(x).toPrecision(4), m = /^([\d.]+)e([+-]\d+)$/.exec(s);
    const body = m ? `${m[1]}×10${String(Number(m[2])).split('').map(c => SUPERSCRIPT[c]).join('')}` : s;
    return x < 0 && Number(s) !== 0 ? MINUS + body : body;
  }
  // The exact decimal of the grid position k/400 (at most four decimals, trailing zeros dropped)
  function gridPosition(k) {
    const v = k * 25, whole = Math.floor(v / 10000), frac = String(v % 10000).padStart(4, '0').replace(/0+$/, '');
    return frac ? `${whole}.${frac}` : String(whole);
  }
  // 'a', 'a and b', 'a, b and c'
  function listing(items) {
    if (items.length <= 1) return items.join('');
    return `${items.slice(0, -1).join(', ')} and ${items[items.length - 1]}`;
  }
  const rootText = r => complexText(r.u) + (r.multiplicity === 2 ? ` ${DOUBLE}` : r.multiplicity > 2 ? ` (multiplicity ${r.multiplicity})` : '');

  // The plane's frame, edges excluded: a point on or beyond an edge is listed under the plots
  const inPlane = u => u[0] > PLANE_X[0] && u[0] < PLANE_X[1] && u[1] > PLANE_Y[0] && u[1] < PLANE_Y[1];
  // The real zeros and poles on the drawn axis [0, 3]
  const onAxis = p => isReal(p) && p.u[0] >= FREQUENCY_AXIS[0] - REAL_TOL && p.u[0] <= FREQUENCY_AXIS[1] + REAL_TOL;

  // Re y >= -1e-12 max(1, |y|) on every sample where Y is defined; the first sample where it fails
  function passivity(S) {
    for (let k = 0; k < SAMPLES; k++) {
      if (S.kind[k] === 1) continue;
      if (S.yRe[k] < -PASSIVE_TOL * Math.max(1, Math.hypot(S.yRe[k], S.yIm[k]))) return { ok: false, index: k, u: S.u[k], text: `negative at u${NBSP}=${NBSP}${gridPosition(k)}` };
    }
    return { ok: true, index: null, u: null, text: NONNEGATIVE };
  }

  function offFrame(P, Z) {
    const items = [];
    for (const [list, name] of [[P, 'pole'], [Z, 'zero']]) for (const r of list) {
      if (inPlane(r.u)) continue;
      items.push({ kind: name, u: r.u, multiplicity: r.multiplicity, text: `${r.multiplicity === 2 ? 'double ' : ''}${name} at ${complexText(r.u)}` });
    }
    return items;
  }

  // The equation display: the lab note's three relations in sigma with the current values, each
  // coefficient the exact decimal of the knob integers (r1 = a/100, r2 = b/100, rho = c/100), terms with a
  // zero coefficient omitted and a coefficient 1 not written
  function decimalOf(numerator, places) {
    const scale = 10 ** places, whole = Math.floor(numerator / scale);
    const frac = String(numerator % scale).padStart(places, '0').replace(/0+$/, '');
    return frac ? `${whole}.${frac}` : String(whole);
  }
  function termTex(numerator, places, power) {
    if (numerator === 0) return null;
    const one = numerator === 10 ** places, c = decimalOf(numerator, places);
    if (power === 0) return c;
    const sp = power === 1 ? '\\sigma' : `\\sigma^${power}`;
    return one ? sp : `${c}\\,${sp}`;
  }
  const sumTex = terms => terms.filter(t => t !== null).join('+');
  // Y Z_2 = N_3/(D_3/Z_2) + rho sigma/(rho^2 + sigma^2), N_3 and D_3/Z_2, one relation per string
  function relations(q) {
    const a = q.n.r1, b = q.n.r2, c = q.n.rho;
    const n3 = sumTex([termTex(100, 2, 0), termTex(b, 2, 1), termTex(100, 2, 2)]);
    const d3 = sumTex([termTex(a + b, 2, 0), termTex(10000 + a * b, 4, 1), termTex(a, 2, 2)]);
    const y4 = `\\frac{${termTex(c, 2, 1)}}{${sumTex([termTex(c * c, 4, 0), termTex(10000, 4, 2)])}}`;
    return [`Y\\,Z_2=\\frac{N_3}{D_3/Z_2}+${y4}`, `N_3=${n3}`, `D_3/Z_2=${d3}`];
  }
  function definition(q) {
    const rows = relations(q);
    return {
      title: DEFINITION_TITLE,
      // from a container width of 640 px: the three relations side by side, wrapping where they do not fit
      wide: rows.slice(),
      // below it: one relation per line
      narrow: rows.slice()
    };
  }

  // ---------------------------------------------------------------------------
  // The circuit the lab solves, for the drawing
  // ---------------------------------------------------------------------------

  // The elements with their nodes (p the port's upper terminal, g ground, a between C_1 and L_1, n the
  // node below R_1, b between R_2 and L_2), their symbols, their values in the module's units (L_2 and C_2,
  // Z_2) and the printed value. value is the element in units of L_2, C_2 or Z_2: L_1 = L_2/rho,
  // C_1 = C_2/rho, R_k = r_k Z_2. The printed value of C_1 and L_1 divides by the exact decimal of rho.
  // The source at the port is a voltage source for the admittance view (drive V, read I) and a current
  // source for the impedance view (drive I, read V). Switched off, a voltage source is a short and a current
  // source an open: the free oscillations are then the poles of Y (two separate loops) or of Z (one loop
  // through both branches).
  const ELEMENTS = Object.freeze([
    Object.freeze({ id: 'C1', kind: 'capacitor', symbol: ['C', '1'], nodes: Object.freeze(['p', 'a']), branch: 1 }),
    Object.freeze({ id: 'L1', kind: 'inductor', symbol: ['L', '1'], nodes: Object.freeze(['a', 'g']), branch: 1 }),
    Object.freeze({ id: 'R1', kind: 'resistor', symbol: ['R', '1'], nodes: Object.freeze(['p', 'n']), branch: 2 }),
    Object.freeze({ id: 'C2', kind: 'capacitor', symbol: ['C', '2'], nodes: Object.freeze(['n', 'g']), branch: 2 }),
    Object.freeze({ id: 'R2', kind: 'resistor', symbol: ['R', '2'], nodes: Object.freeze(['n', 'b']), branch: 2 }),
    Object.freeze({ id: 'L2', kind: 'inductor', symbol: ['L', '2'], nodes: Object.freeze(['b', 'g']), branch: 2 })
  ]);
  function circuit(input) {
    const q = prepare(input), rhoText = decimalOf(q.n.rho, 2);
    const valueOf = {
      C1: { value: 1 / q.rho, unit: 'C_2', text: `C₂/${rhoText}` },
      L1: { value: 1 / q.rho, unit: 'L_2', text: `L₂/${rhoText}` },
      R1: { value: q.r1, unit: 'Z_2', text: q.n.r1 === 0 ? '0' : `${decimalOf(q.n.r1, 2)} Z₂` },
      C2: { value: 1, unit: 'C_2', text: 'C₂' },
      R2: { value: q.r2, unit: 'Z_2', text: q.n.r2 === 0 ? '0' : `${decimalOf(q.n.r2, 2)} Z₂` },
      L2: { value: 1, unit: 'L_2', text: 'L₂' }
    };
    const elements = ELEMENTS.map(e => ({ ...e, nodes: e.nodes.slice(), symbol: e.symbol.slice(), ...valueOf[e.id],
      shorted: e.kind === 'resistor' && valueOf[e.id].value === 0, dissipates: e.kind === 'resistor' && valueOf[e.id].value > 0 }));
    const view = q.view;
    return {
      view, rhoText, elements,
      source: view === 'Y' ? 'voltage' : 'current',
      relation: view === 'Y' ? 'Y = I/V' : 'Z = V/I',
      // the free oscillations with the source switched off
      off: view === 'Y' ? 'short' : 'open',
      loops: view === 'Y'
        ? [{ id: 'loop-1', elements: ['C1', 'L1'], roots: 'poles of Y' }, { id: 'loop-2', elements: ['R1', 'C2', 'R2', 'L2'], roots: 'poles of Y' }]
        : [{ id: 'loop-12', elements: ['C1', 'L1', 'R1', 'C2', 'R2', 'L2'], roots: 'zeros of Y' }]
    };
  }

  function readouts(values) {
    return READOUTS.map(([id, label]) => ({ id, label, value: values[id] }));
  }

  // ---------------------------------------------------------------------------
  // One update
  // ---------------------------------------------------------------------------

  function compute(params = {}) {
    const q = prepare(params);
    const P = poles(q), Z = zeros(q), L = limits(q), S = samples(q, P);
    const pass = passivity(S), off = offFrame(P, Z);
    const axisPoles = P.filter(onAxis).map(p => Math.max(0, p.u[0]));
    const axisZeros = Z.filter(onAxis).map(p => Math.max(0, p.u[0]));
    const values = {
      'poles-1': P.filter(p => p.loop === 1).map(rootText).join(', '),
      'poles-2': P.filter(p => p.loop === 2).map(rootText).join(', '),
      zeros: Z.map(rootText).join(', '),
      'y-zero': L.zero === null ? INFINITE : sig4(L.zero),
      'y-infinity': L.infinity === null ? INFINITE : sig4(L.infinity),
      passive: pass.text,
      'off-frame': off.length ? off.map(o => o.text).join('; ') : NONE
    };
    return {
      params: q.values, q, view: q.view, poles: P, zeros: Z, limits: L, samples: S, passivity: pass, offFrame: off,
      values, readouts: readouts(values), definition: definition(q), circuit: circuit(q),
      plots: {
        view: q.view,
        response: responseTraces(S, q.view, axisPoles, axisZeros),
        axisPoles,
        axisZeros,
        planePoles: P.filter(p => inPlane(p.u)).map(p => [p.u[0], p.u[1]]),
        planeZeros: Z.filter(p => inPlane(p.u)).map(p => [p.u[0], p.u[1]])
      }
    };
  }

  return {
    MINUS, NBSP, IDS, NUMERIC_IDS, VIEWS, RANGES, STEPS, GRID, DEFAULTS, SAMPLES, SAMPLE_DIVISOR,
    FREQUENCY_AXIS, RESPONSE_AXIS, PLANE_X, PLANE_Y,
    POLE_SAMPLE_TOL, REAL_TOL, DOUBLE_TOL, DK_SWEEPS, DK_TOL, POLISH_STEPS, CLUSTER_TOL, PASSIVE_TOL,
    READOUTS, READOUT_IDS, READOUT_LABELS, INFINITE, NONNEGATIVE, NONE, DOUBLE, DEFINITION_TITLE, ELEMENTS,
    cadd, csub, cmul, cdiv, cabs, uOfSigma, sigmaOfU, horner, derivative,
    parameters, prepare, admittance, impedance, d3Roots, poles, polynomialRoots, zeros, limits, samples,
    clipTrace, responseTraces, abs3, abs1, complexText, sig4, gridPosition, listing, inPlane, onAxis,
    passivity, offFrame, decimalOf, relations, definition, circuit, readouts, compute
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // Four panels in the plot area, each drawn at the measured width of its container, one SVG unit per CSS
  // pixel, every text at 12 px:
  //   1. The circuit the lab solves, across the full width: the network of the worked example with the
  //      port drawn between its two branches, every element with its symbol and its value at the current
  //      knobs (in units of C_2, L_2 and Z_2), the source of the chosen view at the port, and the free
  //      oscillations of the network with that source switched off (dashed loops).
  //   2. The equation display: the lab note's three relations at the knob values.
  //   3. The response on the real axis: the imaginary part (solid) and the real part (dashed) of Y Z_2 or
  //      of Z/Z_2, with the poles and zeros of Y on the axis marked.
  //   4. The poles and zeros of Y in the complex plane of u, with the upper half plane shaded.
  // Colors keep one meaning in every panel: a pole of Y is plot-secondary (a cross; the loops of the
  // shorted port), a zero of Y plot-tertiary (an open circle; the loop of the open port), the imaginary part
  // plot-primary solid, the real part plot-input dashed, a resistor that dissipates plot-warning, a
  // resistor set to zero muted and dashed, wires and the other elements the text color. Shapes and dashes
  // tell every pair apart without color, so the print theme (black only) stays readable. Two plots share a
  // row from a container width of 640 px; below it they stack. Frames are fixed: nothing rescales while a
  // control moves.

  const FONT = 12;                                     // px, every text of the panels and legends
  const SYMBOL_FONT = 14;                              // px, the italic letter of an element symbol
  const SVG_NS = 'http://www.w3.org/2000/svg';
  const MINUS = '−';
  const MARGIN = Object.freeze({ left: 56, right: 14, top: 14, bottom: 46 });
  const FRAME_RATIO = 0.55, FRAME_MIN = 160, FRAME_MAX = 240;
  const MIN_WIDTH = 300;                               // px: an SVG is never drawn narrower
  const SUB = 3, SUP = 5;                              // px a subscript is lowered and a superscript raised
  const NARROW_BELOW = 640;
  const MAX_PLOT_WIDTH = 720;
  const CELL_FLEX_WIDE = '1 1 max(300px, calc(50% - 8px))';
  const CELL_FLEX_NARROW = '1 1 100%';
  const DOTS = '0 4', DASH = '6 4', DASH_DOT = '8 3 2 3', LOOP_DASH = '5 4', ZERO_R_DASH = '3 3';
  const MARK = 5;                                      // half size of a cross and radius of a circle, px
  const SHADE_OPACITY = 0.18;
  const STROKE = 1.5, PLATE = 2.5;
  const LEGEND_GAP = 16;
  const PANELS = Object.freeze([
    Object.freeze({ id: 'circuit', title: 'The circuit being solved' }),
    Object.freeze({ id: 'response', title: { Y: 'Admittance on the real axis', Z: 'Impedance on the real axis' } }),
    Object.freeze({ id: 'plane', title: 'Poles and zeros of Y' })
  ]);
  // The Defaults button's tooltip: the default setting described, as a preset's shows is
  const DEFAULT_SHOWS = 'Every pole and zero on the real axis';

  const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
  const r2 = v => String(Math.round(v * 100) / 100 + 0);

  // ---------------------------------------------------------------------------
  // Text: "Z_{2}" is Z with the subscript 2, "10^{3}" 10 with the superscript 3, "*C*" an italic C
  // ---------------------------------------------------------------------------

  function runs(s) {
    const out = [], re = /([_^])\{([^}]*)\}|\*([^*]+)\*/g;
    let last = 0, m;
    while ((m = re.exec(s))) {
      if (m.index > last) out.push({ text: s.slice(last, m.index), shift: 0, italic: false });
      if (m[3] !== undefined) out.push({ text: m[3], shift: 0, italic: true });
      else out.push({ text: m[2], shift: m[1] === '_' ? SUB : -SUP, italic: false });
      last = re.lastIndex;
    }
    if (last < s.length) out.push({ text: s.slice(last), shift: 0, italic: false });
    return out;
  }
  function svgText(s) {
    let shift = 0, out = '';
    for (const r of runs(s)) {
      const dy = r.shift - shift;
      shift = r.shift;
      const attrs = (dy ? ` dy="${dy}"` : '') + (r.shift ? ' font-size="0.8em"' : '') + (r.italic ? ' font-style="italic"' : '');
      out += attrs ? `<tspan${attrs}>${esc(r.text)}</tspan>` : esc(r.text);
    }
    return out;
  }
  function htmlText(s) {
    return runs(s).map(r => {
      const style = (r.shift ? `position:relative;top:${r.shift}px;font-size:0.8em;` : '') + (r.italic ? 'font-style:italic;' : '');
      return style ? `<span style="${style}">${esc(r.text)}</span>` : esc(r.text);
    }).join('');
  }
  // The advance of a text at FONT px, an estimate from the widths of a sans-serif face with a 10 percent
  // margin, and its box: ascent 0.8 and descent 0.25 of the size, widened by its scripts
  const ADVANCE = { ' ': 0.28, '.': 0.28, ',': 0.28, '|': 0.26, '(': 0.34, ')': 0.34, '−': 0.59, '-': 0.34, '/': 0.28, '=': 0.58,
    i: 0.23, l: 0.23, f: 0.29, t: 0.29, r: 0.34, j: 0.23, m: 0.84, w: 0.73, I: 0.28, M: 0.84, W: 0.95, 'ω': 0.68, 'Ω': 0.76, '∞': 0.75 };
  const advance = c => (Object.hasOwn(ADVANCE, c) ? ADVANCE[c] : /[0-9]/.test(c) ? 0.56 : /[A-Z]/.test(c) ? 0.73 : 0.56);
  function textWidth(s, px = FONT) {
    let w = 0;
    for (const r of runs(s)) for (const c of r.text) w += advance(c) * (r.shift ? 0.85 : 1);
    return w * px * 1.1;
  }
  function textBox(s, x, y, anchor, kind, px = FONT) {
    const w = textWidth(s, px), shifts = runs(s).map(r => r.shift);
    const x0 = anchor === 'end' ? x - w : anchor === 'middle' ? x - w / 2 : x;
    return { kind, text: s, x0, x1: x0 + w, y0: y - 0.8 * px + Math.min(0, ...shifts), y1: y + 0.25 * px + Math.max(0, ...shifts) };
  }
  const tickText = v => (v === 0 ? '0' : (v < 0 ? MINUS : '') + String(Number(Math.abs(v).toPrecision(12))));

  // ---------------------------------------------------------------------------
  // The two plots
  // ---------------------------------------------------------------------------

  function axesSpec(id, model, view) {
    if (id === 'response') {
      const name = view === 'Y' ? 'Y Z_{2}' : 'Z / Z_{2}';
      return {
        x: model.FREQUENCY_AXIS.slice(), y: model.RESPONSE_AXIS.slice(), xTitle: 'u = ω/Ω_{2}', yTitle: `real and imaginary ${view === 'Y' ? 'Y Z_{2}' : 'Z/Z_{2}'}`,
        xTicks: [0, 0.5, 1, 1.5, 2, 2.5, 3].map(v => [v, Number.isInteger(v) ? tickText(v) : '']), yTicks: [-5, -2.5, 0, 2.5, 5].map(v => [v, tickText(v)]),
        name, ratio: FRAME_RATIO, min: FRAME_MIN, max: FRAME_MAX
      };
    }
    const x = model.PLANE_X, y = model.PLANE_Y;
    return {
      x: x.slice(), y: y.slice(), xTitle: 'Re u', yTitle: 'Im u',
      xTicks: [-3, -2, -1, 0, 1, 2, 3].map(v => [v, tickText(v)]), yTicks: [-3, -2, -1, 0].map(v => [v, tickText(v)]).concat([[0.5, '']]),
      // close to equal scales in the two directions
      ratio: (y[1] - y[0]) / (x[1] - x[0]), min: 160, max: 320
    };
  }

  function frameAt(axes, width) {
    const w = Math.max(MIN_WIDTH, Math.floor(width + 1e-6));
    const fw = w - MARGIN.left - MARGIN.right;
    const fh = Math.round(Math.min(axes.max, Math.max(axes.min, fw * axes.ratio)));
    const left = MARGIN.left, top = MARGIN.top, right = left + fw, bottom = top + fh;
    const [x0, x1] = axes.x, [y0, y1] = axes.y;
    return { width: w, height: bottom + MARGIN.bottom, left, top, right, bottom, fw, fh,
      X: x => left + fw * (x - x0) / (x1 - x0), Y: y => bottom - fh * (y - y0) / (y1 - y0) };
  }

  function pathData(lines, f) {
    let d = '';
    for (const line of lines) line.forEach(([x, y], i) => { d += `${i ? 'L' : 'M'}${r2(f.X(x))} ${r2(f.Y(y))}`; });
    return d;
  }
  function seriesMarkup(id, role, d, { width = 2, dash = null, cap = null, kind = 'line' } = {}) {
    const extra = (dash ? ` stroke-dasharray="${dash}"` : '') + (cap ? ` stroke-linecap="${cap}"` : '');
    return `<g class="plot-series" data-series="${id}" data-series-kind="${kind}" data-role="${role}" stroke="var(--plot-${role})" stroke-width="${width}" fill="none"${extra}><path d="${d}" fill="none"/></g>`;
  }
  const crossPath = (x, y) => `M${r2(x - MARK)} ${r2(y - MARK)}L${r2(x + MARK)} ${r2(y + MARK)}M${r2(x - MARK)} ${r2(y + MARK)}L${r2(x + MARK)} ${r2(y - MARK)}`;
  const circlePath = (x, y) => `M${r2(x - MARK)} ${r2(y)}A${MARK} ${MARK} 0 1 0 ${r2(x + MARK)} ${r2(y)}A${MARK} ${MARK} 0 1 0 ${r2(x - MARK)} ${r2(y)}`;

  function axesMarkup(spec, axes, f) {
    const boxes = [];
    let s = '<g class="plot-axis">';
    for (const [v, text] of axes.xTicks) {
      const x = f.X(v), y = f.bottom + 18;
      s += `<path d="M${r2(x)} ${f.top}V${f.bottom}" class="plot-grid" fill="none"/>`;
      if (text) { s += `<text x="${r2(x)}" y="${y}" text-anchor="middle" font-size="${FONT}" data-tick="x">${svgText(text)}</text>`; boxes.push(textBox(text, x, y, 'middle', 'tick')); }
    }
    for (const [v, text] of axes.yTicks) {
      const y = f.Y(v);
      s += `<path d="M${f.left} ${r2(y)}H${f.right}" class="plot-grid" fill="none"/>`;
      if (text) { s += `<text x="${f.left - 6}" y="${r2(y + 4.5)}" text-anchor="end" font-size="${FONT}" data-tick="y">${svgText(text)}</text>`; boxes.push(textBox(text, f.left - 6, y + 4.5, 'end', 'tick')); }
    }
    s += `<path d="M${f.left} ${f.top}V${f.bottom}H${f.right}V${f.top}H${f.left}" fill="none"/>`;
    const xt = f.bottom + 38, mid = (f.top + f.bottom) / 2, yx = 14;
    s += `<text x="${r2(f.left + f.fw / 2)}" y="${xt}" text-anchor="middle" font-size="${FONT}" data-axis="x">${svgText(axes.xTitle)}</text>`;
    boxes.push(textBox(axes.xTitle, f.left + f.fw / 2, xt, 'middle', 'axis'));
    s += `<text x="0" y="0" text-anchor="middle" font-size="${FONT}" data-axis="y" transform="translate(${yx} ${r2(mid)}) rotate(-90)">${svgText(axes.yTitle)}</text>`;
    const w = textWidth(axes.yTitle);
    boxes.push({ kind: 'axis', text: axes.yTitle, x0: yx - 0.8 * FONT - SUP, x1: yx + 0.25 * FONT + SUB, y0: mid - w / 2, y1: mid + w / 2 });
    return { markup: s + '</g>', boxes };
  }

  // The response plot: the two parts of the plotted function, the poles and zeros of Y on the axis
  function responseMarkup(model, width, r, uid) {
    const view = r.plots.view, axes = axesSpec('response', model, view), f = frameAt(axes, width), clip = `${uid}-clip`;
    const ax = axesMarkup(PANELS[1], axes, f);
    const R = r.plots.response;
    let body = `<path d="M${f.left} ${r2(f.Y(0))}H${f.right}" stroke="var(--plot-reference)" stroke-width="1" fill="none" data-zero-line="true"/>`;
    body += seriesMarkup('imag', 'primary', pathData(R.imag, f), { width: 2 });
    body += seriesMarkup('real', 'input', pathData(R.real, f), { width: 2, dash: DASH });
    // A pole of the plotted function: a dotted vertical with its marker at the top of the frame; a zero of
    // it: its marker on the line Im = Re = 0. Poles of Y are crosses, zeros of Y circles, in either view.
    const top = f.top + MARK + 3, zero = f.Y(0);
    const P = r.plots.axisPoles, Z = r.plots.axisZeros;
    const polesY = view === 'Y'
      ? P.map(u => `M${r2(f.X(u))} ${f.top}V${f.bottom}`).join('') : '';
    const polesZ = view === 'Z'
      ? Z.map(u => `M${r2(f.X(u))} ${f.top}V${f.bottom}`).join('') : '';
    let markers = '';
    if (polesY) markers += seriesMarkup('pole-lines', 'secondary', polesY, { width: 2.5, dash: DOTS, cap: 'round' });
    if (polesZ) markers += seriesMarkup('zero-lines', 'tertiary', polesZ, { width: 2.5, dash: DOTS, cap: 'round' });
    const crosses = P.map(u => crossPath(f.X(u), view === 'Y' ? top : zero)).join('');
    const circles = Z.map(u => circlePath(f.X(u), view === 'Z' ? top : zero)).join('');
    markers += seriesMarkup('pole-marks', 'secondary', crosses, { width: 2, kind: 'marker' });
    markers += seriesMarkup('zero-marks', 'tertiary', circles, { width: 2, kind: 'marker' });
    const svg = `<svg xmlns="${SVG_NS}" viewBox="0 0 ${f.width} ${f.height}" width="100%" role="img" aria-label="${esc(PANELS[1].title[view])}" data-output="response" data-view="${view}">` +
      `<defs><clipPath id="${clip}"><rect x="${f.left}" y="${f.top}" width="${f.fw}" height="${f.fh}"/></clipPath></defs>` +
      ax.markup + `<g clip-path="url(#${clip})">${body}</g>${markers}</svg>`;
    return { svg, frame: f, axes, boxes: ax.boxes };
  }

  // The plane: the upper half plane shaded, the real axis dash-dot, poles as crosses and zeros as circles
  function planeMarkup(model, width, r, uid) {
    const axes = axesSpec('plane', model), f = frameAt(axes, width), clip = `${uid}-clip`;
    const ax = axesMarkup(PANELS[2], axes, f);
    const axisY = f.Y(0);
    let body = `<rect data-region="upper-half-plane" x="${f.left}" y="${f.top}" width="${f.fw}" height="${r2(axisY - f.top)}" fill="var(--muted)" fill-opacity="${SHADE_OPACITY}" stroke="none"/>`;
    body += seriesMarkup('real-axis', 'reference', `M${f.left} ${r2(axisY)}H${f.right}`, { width: 1.5, dash: DASH_DOT });
    const crosses = r.plots.planePoles.map(([x, y]) => crossPath(f.X(x), f.Y(y))).join('');
    const circles = r.plots.planeZeros.map(([x, y]) => circlePath(f.X(x), f.Y(y))).join('');
    const markers = seriesMarkup('poles', 'secondary', crosses, { width: 2, kind: 'marker' }) + seriesMarkup('zeros', 'tertiary', circles, { width: 2, kind: 'marker' });
    const svg = `<svg xmlns="${SVG_NS}" viewBox="0 0 ${f.width} ${f.height}" width="100%" role="img" aria-label="${esc(PANELS[2].title)}" data-output="plane">` +
      `<defs><clipPath id="${clip}"><rect x="${f.left}" y="${f.top}" width="${f.fw}" height="${f.fh}"/></clipPath></defs>` +
      ax.markup + `<g clip-path="url(#${clip})">${body}</g>${markers}</svg>`;
    return { svg, frame: f, axes, boxes: ax.boxes };
  }

  // ---------------------------------------------------------------------------
  // The circuit
  // ---------------------------------------------------------------------------

  // Rows (px) of the drawing; columns interpolate between the narrowest layout (318 px) and the widest
  // (600 px)
  const ROW = Object.freeze({ title: 16, rail: 34, ground: 226, height: 252,
    c1: 84, l1a: 140, l1b: 188, r1a: 52, r1b: 92, node: 110, c2: 168, r2a: 128, r2b: 160, l2a: 176, l2b: 214,
    termTop: 58, termBottom: 202, source: 130, loopLabel: 200 });
  const NARROW_COLUMNS = Object.freeze({ width: 318, xA: 68, xP: 128, xB: 190, xRL: 250 });
  const WIDE_COLUMNS = Object.freeze({ width: 600, xA: 120, xP: 250, xB: 370, xRL: 480 });
  const PLATE_HALF = 11, PLATE_GAP = 4, BUMP = 6, ZIG = 6, SOURCE_R = 13, TERMINAL_R = 3.5, NODE_R = 3;

  function circuitLayout(width) {
    const w = Math.max(MIN_WIDTH, Math.floor(width + 1e-6));
    const t = Math.min(1, Math.max(0, (w - NARROW_COLUMNS.width) / (WIDE_COLUMNS.width - NARROW_COLUMNS.width)));
    const span = NARROW_COLUMNS.width + t * (WIDE_COLUMNS.width - NARROW_COLUMNS.width);
    // below the narrowest layout the columns shrink in proportion; above the widest the drawing is centered
    const x0 = Math.max(0, (w - span) / 2), shrink = Math.min(1, w / NARROW_COLUMNS.width);
    const col = k => x0 + shrink * (NARROW_COLUMNS[k] + t * (WIDE_COLUMNS[k] - NARROW_COLUMNS[k]));
    return { width: w, height: ROW.height, xA: col('xA'), xP: col('xP'), xB: col('xB'), xRL: col('xRL'), t };
  }

  // Element bodies between y = a and y = b on the column x (wires to them are drawn separately)
  function capacitorV(x, cy, out, id, stroke) {
    const a = cy - PLATE_GAP, b = cy + PLATE_GAP;
    out.bodies.push({ id, x0: x - PLATE_HALF, x1: x + PLATE_HALF, y0: a - 1, y1: b + 1 });
    return `<path d="M${r2(x - PLATE_HALF)} ${a}H${r2(x + PLATE_HALF)}M${r2(x - PLATE_HALF)} ${b}H${r2(x + PLATE_HALF)}" stroke="${stroke}" stroke-width="${PLATE}" fill="none" data-element="${id}"/>`;
  }
  function inductorV(x, a, b, out, id, stroke) {
    const step = (b - a) / 4;
    let d = `M${r2(x)} ${a}`;
    for (let k = 0; k < 4; k++) d += `A${BUMP} ${r2(step / 2)} 0 0 1 ${r2(x)} ${r2(a + step * (k + 1))}`;
    out.bodies.push({ id, x0: x - 1, x1: x + BUMP + 1, y0: a, y1: b });
    return `<path d="${d}" stroke="${stroke}" stroke-width="${STROKE}" fill="none" data-element="${id}"/>`;
  }
  function resistorV(x, a, b, out, id, e) {
    const n = 6, step = (b - a) / n;
    let d = `M${r2(x)} ${a}`;
    for (let k = 0; k < n; k++) d += `L${r2(x + (k % 2 ? -ZIG : ZIG))} ${r2(a + step * (k + 0.5))}`;
    d += `L${r2(x)} ${b}`;
    out.bodies.push({ id, x0: x - ZIG - 1, x1: x + ZIG + 1, y0: a, y1: b });
    const stroke = e.dissipates ? 'var(--plot-warning)' : 'var(--muted)';
    const extra = e.shorted ? ` stroke-dasharray="${ZERO_R_DASH}"` : '';
    return `<path d="${d}" stroke="${stroke}" stroke-width="${e.dissipates ? 2 : STROKE}" fill="none" stroke-linejoin="round" data-element="${id}" data-state="${e.shorted ? 'zero' : 'dissipates'}"${extra}/>`;
  }
  // A two-line label: the symbol (italic letter, upright subscript) over its value, anchored at x
  function elementLabel(e, x, y, anchor, out) {
    const symbol = `*${e.symbol[0]}*_{${e.symbol[1]}}`;
    const single = e.text === `${e.symbol[0]}₂` && e.symbol[1] === '2';   // C_2 and L_2 are the units
    // the symbol in the serif face of the module's mathematics
    let s = `<text x="${r2(x)}" y="${y}" text-anchor="${anchor}" font-size="${SYMBOL_FONT}" style="font-family:var(--serif)" data-label="${e.id}">${svgText(symbol)}</text>`;
    out.boxes.push({ ...textBox(symbol, x, y, anchor, 'symbol', SYMBOL_FONT), id: e.id });
    if (!single) {
      s += `<text x="${r2(x)}" y="${y + 17}" text-anchor="${anchor}" font-size="${FONT}" data-value="${e.id}">${esc(e.text)}</text>`;
      out.boxes.push({ ...textBox(e.text, x, y + 17, anchor, 'value'), id: e.id });
    }
    return s;
  }
  function plainText(text, x, y, anchor, out, id, fill = 'var(--text)') {
    out.boxes.push({ ...textBox(text, x, y, anchor, 'text'), id });
    return `<text x="${r2(x)}" y="${y}" text-anchor="${anchor}" font-size="${FONT}" fill="${fill}" data-text="${id}">${svgText(text)}</text>`;
  }
  // A dashed loop around a window, clockwise, with arrowheads on its top and bottom edges
  function loopMarkup(x0, x1, y0, y1, role, id, label, out, at = null) {
    const r = 8, mid = at === null ? (x0 + x1) / 2 : at, h = 4;
    const d = `M${r2(x0 + r)} ${y0}H${r2(x1 - r)}A${r} ${r} 0 0 1 ${r2(x1)} ${y0 + r}V${y1 - r}A${r} ${r} 0 0 1 ${r2(x1 - r)} ${y1}H${r2(x0 + r)}A${r} ${r} 0 0 1 ${r2(x0)} ${y1 - r}V${y0 + r}A${r} ${r} 0 0 1 ${r2(x0 + r)} ${y0}Z`;
    const heads = `M${r2(mid - h)} ${y0 - h}L${r2(mid + h)} ${y0}L${r2(mid - h)} ${y0 + h}M${r2(mid + h)} ${y1 - h}L${r2(mid - h)} ${y1}L${r2(mid + h)} ${y1 + h}`;
    out.loops.push({ id, x0, x1, y0, y1, role });
    const text = label ? `<text x="${r2(mid)}" y="${ROW.loopLabel}" text-anchor="middle" font-size="${FONT}" fill="var(--plot-${role})" data-loop-label="${id}">${esc(label)}</text>` : '';
    return `<g data-loop="${id}" stroke="var(--plot-${role})" fill="none" stroke-width="2"><path d="${d}" stroke-dasharray="${LOOP_DASH}"/><path d="${heads}" stroke-linejoin="round"/></g>` + text;
  }

  function circuitMarkup(width, c) {
    const L = circuitLayout(width), out = { boxes: [], bodies: [], loops: [] };
    const { xA, xP, xB, xRL } = L, T = 'var(--text)';
    const E = Object.fromEntries(c.elements.map(e => [e.id, e]));
    let wires = '', parts = '', labels = '', dots = '', loops = '';
    // rails, from branch 1 to the last column
    wires += `M${r2(xA)} ${ROW.rail}H${r2(xB)}M${r2(xA)} ${ROW.ground}H${r2(xRL)}`;
    // branch 1: C_1 over L_1
    wires += `M${r2(xA)} ${ROW.rail}V${ROW.c1 - PLATE_GAP}M${r2(xA)} ${ROW.c1 + PLATE_GAP}V${ROW.l1a}M${r2(xA)} ${ROW.l1b}V${ROW.ground}`;
    parts += capacitorV(xA, ROW.c1, out, 'C1', T) + inductorV(xA, ROW.l1a, ROW.l1b, out, 'L1', T);
    labels += elementLabel(E.C1, xA - PLATE_HALF - 6, ROW.c1 - 2, 'end', out) + elementLabel(E.L1, xA - 8, (ROW.l1a + ROW.l1b) / 2 - 4, 'end', out);
    // branch 2: R_1 down to the node n, then C_2 beside R_2 over L_2
    wires += `M${r2(xB)} ${ROW.rail}V${ROW.r1a}M${r2(xB)} ${ROW.r1b}V${ROW.c2 - PLATE_GAP}M${r2(xB)} ${ROW.c2 + PLATE_GAP}V${ROW.ground}`;
    wires += `M${r2(xB)} ${ROW.node}H${r2(xRL)}V${ROW.r2a}M${r2(xRL)} ${ROW.r2b}V${ROW.l2a}M${r2(xRL)} ${ROW.l2b}V${ROW.ground}`;
    parts += resistorV(xB, ROW.r1a, ROW.r1b, out, 'R1', E.R1) + capacitorV(xB, ROW.c2, out, 'C2', T);
    parts += resistorV(xRL, ROW.r2a, ROW.r2b, out, 'R2', E.R2) + inductorV(xRL, ROW.l2a, ROW.l2b, out, 'L2', T);
    labels += elementLabel(E.R1, xB + ZIG + 8, (ROW.r1a + ROW.r1b) / 2 - 4, 'start', out);
    labels += elementLabel(E.C2, xB + PLATE_HALF + 5, ROW.c2 + 5, 'start', out);
    labels += elementLabel(E.R2, xRL + ZIG + 8, (ROW.r2a + ROW.r2b) / 2 - 4, 'start', out);
    labels += elementLabel(E.L2, xRL + BUMP + 6, (ROW.l2a + ROW.l2b) / 2 + 5, 'start', out);
    for (const [x, y, id] of [[xP, ROW.rail, 'p'], [xB, ROW.node, 'n'], [xP, ROW.ground, 'g'], [xB, ROW.ground, 'g-b']]) {
      dots += `<circle cx="${r2(x)}" cy="${y}" r="${NODE_R}" data-node="${id}"/>`;
    }
    // the port: its two terminals, the source of the view between them, the ground below
    wires += `M${r2(xP)} ${ROW.rail}V${ROW.termTop - TERMINAL_R}M${r2(xP)} ${ROW.termBottom + TERMINAL_R}V${ROW.ground}`;
    wires += `M${r2(xP)} ${ROW.termTop + TERMINAL_R}V${ROW.source - SOURCE_R}M${r2(xP)} ${ROW.source + SOURCE_R}V${ROW.termBottom - TERMINAL_R}`;
    const g = ROW.ground;
    wires += `M${r2(xP)} ${g}V${g + 8}M${r2(xP - 10)} ${g + 8}H${r2(xP + 10)}M${r2(xP - 6)} ${g + 13}H${r2(xP + 6)}M${r2(xP - 2.5)} ${g + 18}H${r2(xP + 2.5)}`;
    out.bodies.push({ id: 'ground', x0: xP - 10, x1: xP + 10, y0: g, y1: g + 19 });
    let port = `<circle cx="${r2(xP)}" cy="${ROW.termTop}" r="${TERMINAL_R}" fill="var(--bg)" stroke="${T}" stroke-width="${STROKE}" data-terminal="upper"/>` +
      `<circle cx="${r2(xP)}" cy="${ROW.termBottom}" r="${TERMINAL_R}" fill="var(--bg)" stroke="${T}" stroke-width="${STROKE}" data-terminal="lower"/>` +
      `<circle cx="${r2(xP)}" cy="${ROW.source}" r="${SOURCE_R}" fill="var(--bg)" stroke="${T}" stroke-width="${STROKE}" data-source="${c.source}"/>`;
    out.bodies.push({ id: 'source', x0: xP - SOURCE_R, x1: xP + SOURCE_R, y0: ROW.source - SOURCE_R, y1: ROW.source + SOURCE_R });
    // the voltage V across the port, named beside the wire below the source; a voltage source carries its
    // signs inside, a current source its arrow, with the signs of V beside the terminals
    const sy = ROW.source;
    labels += plainText('*V*', xP + 6, sy + SOURCE_R + 16, 'start', out, 'V');
    if (c.source === 'voltage') {
      port += `<path d="M${r2(xP - 4)} ${sy - 6}H${r2(xP + 4)}M${r2(xP)} ${sy - 10}V${sy - 2}M${r2(xP - 4)} ${sy + 6}H${r2(xP + 4)}" stroke="${T}" stroke-width="${STROKE}" fill="none"/>`;
    } else {
      port += `<path d="M${r2(xP)} ${sy + 7}V${sy - 7}M${r2(xP - 4)} ${sy - 3}L${r2(xP)} ${sy - 7}L${r2(xP + 4)} ${sy - 3}" stroke="${T}" stroke-width="${STROKE}" fill="none" stroke-linejoin="round"/>`;
      labels += plainText('+', xP + 7, ROW.termTop + 4, 'start', out, 'plus') + plainText(MINUS, xP + 7, ROW.termBottom + 4, 'start', out, 'minus');
    }
    // the current into the upper terminal: an arrow on the wire above the source
    const ay = (ROW.termTop + ROW.source - SOURCE_R) / 2;
    port += `<path d="M${r2(xP - 4)} ${ay + 3}L${r2(xP)} ${ay - 3}L${r2(xP + 4)} ${ay + 3}" stroke="${T}" stroke-width="${STROKE}" fill="none" stroke-linejoin="round" data-arrow="I"/>`;
    labels += plainText('*I*', xP + 7, ay + 4, 'start', out, 'I');
    // the titles over the columns
    labels += plainText('branch 1', xA, ROW.title, 'middle', out, 'title-1', 'var(--muted)');
    labels += plainText(c.relation.replace(/([YZVI])/g, '*$1*'), xP, ROW.title, 'middle', out, 'title-port');
    labels += plainText('branch 2', (xB + xRL) / 2, ROW.title, 'middle', out, 'title-2', 'var(--muted)');
    // the free oscillations with the source switched off
    const y0 = ROW.rail + 8, y1 = ROW.ground - 8;
    if (c.off === 'short') {
      loops += loopMarkup(xA + 10, xP - SOURCE_R - 4, y0, y1, 'secondary', 'loop-1', '1', out);
      loops += loopMarkup(xP + SOURCE_R + 9, xB - 10, y0, y1, 'secondary', 'loop-2', '2', out);
    } else {
      // one loop through both branches; its arrows sit in the window of branch 1, clear of the port
      loops += loopMarkup(xA + 10, xB - 10, y0, y1, 'tertiary', 'loop-12', '', out, (xA + xP) / 2);
    }
    const svg = `<svg xmlns="${SVG_NS}" viewBox="0 0 ${L.width} ${L.height}" width="100%" role="img" aria-label="${esc(circuitAlt(c))}" data-output="circuit" data-view="${c.view}">` +
      `<g fill="none" stroke="${T}" stroke-width="${STROKE}" stroke-linecap="round" data-wires="true"><path d="${wires}" fill="none"/></g>` +
      parts + `<g fill="${T}" stroke="none">${dots}</g>` + port + loops +
      `<g fill="${T}" stroke="none" style="font-family:var(--sans)">${labels}</g></svg>`;
    return { svg, layout: L, boxes: out.boxes, bodies: out.bodies, loops: out.loops };
  }

  // The drawing in words, for a reader who cannot see it
  function circuitAlt(c) {
    const v = Object.fromEntries(c.elements.map(e => [e.id, e.text]));
    const source = c.source === 'voltage' ? 'a voltage source, so the lab plots Y = I/V' : 'a current source, so the lab plots Z = V/I';
    const loops = c.off === 'short'
      ? 'Dashed loops 1 and 2 mark the two free currents with the source off, which then acts as a short.'
      : 'One dashed loop through both branches marks the free current with the source off, which then acts as an open.';
    return `Branch 1: C1 = ${v.C1} in series with L1 = ${v.L1}. Branch 2: R1 = ${v.R1}, then C2 in parallel with R2 = ${v.R2} in series with L2. ` +
      `The port between the branches holds ${source}. ${loops}`;
  }

  // ---------------------------------------------------------------------------
  // Legends: a sample of each mark and its name
  // ---------------------------------------------------------------------------

  function legendEntries(view) {
    const name = view === 'Y' ? 'Y Z_{2}' : 'Z/Z_{2}';
    return {
      circuit: view === 'Y'
        ? [['loop', 'secondary', 'free current, source off'], ['zig', 'warning', 'resistor that dissipates'], ['zigzero', 'muted', 'zero resistance, a wire']]
        : [['loop', 'tertiary', 'free current, source off'], ['zig', 'warning', 'resistor that dissipates'], ['zigzero', 'muted', 'zero resistance, a wire']],
      response: [['solid', 'primary', `imaginary part of ${name}`], ['dashed', 'input', `real part of ${name}`], ['cross', 'secondary', 'pole of Y'], ['circle', 'tertiary', 'zero of Y']],
      plane: [['cross', 'secondary', 'pole of Y'], ['circle', 'tertiary', 'zero of Y'], ['shade', 'muted', 'upper half plane'], ['dashdot', 'reference', 'real axis']]
    };
  }
  function legendMarkup(entries) {
    return entries.map(([kind, role, label]) => {
      const color = role === 'muted' ? 'var(--muted)' : `var(--plot-${role})`;
      const sample = kind === 'solid' ? `<path d="M1 6H25" stroke="${color}" stroke-width="2" fill="none"/>`
        : kind === 'dashed' ? `<path d="M1 6H25" stroke="${color}" stroke-width="2" stroke-dasharray="${DASH}" fill="none"/>`
          : kind === 'dashdot' ? `<path d="M1 6H25" stroke="${color}" stroke-width="1.5" stroke-dasharray="${DASH_DOT}" fill="none"/>`
            : kind === 'cross' ? `<path d="M8 1L18 11M8 11L18 1" stroke="${color}" stroke-width="2" fill="none"/>`
              : kind === 'circle' ? `<circle cx="13" cy="6" r="5" stroke="${color}" stroke-width="2" fill="none"/>`
                : kind === 'shade' ? `<rect x="1" y="1" width="24" height="10" fill="${color}" fill-opacity="${SHADE_OPACITY}" stroke="none"/>`
                  : kind === 'loop' ? `<rect x="2" y="1" width="22" height="10" rx="4" stroke="${color}" stroke-width="2" stroke-dasharray="${LOOP_DASH}" fill="none"/>`
                    : `<path d="M1 6H5L7 1L10 11L13 1L16 11L19 1L21 6H25" stroke="${color}" stroke-width="${kind === 'zig' ? 2 : STROKE}" fill="none" stroke-linejoin="round"${kind === 'zigzero' ? ` stroke-dasharray="${ZERO_R_DASH}"` : ''}/>`;
      return `<span class="legend-item" style="display:inline-flex;align-items:center;gap:6px;white-space:nowrap"><svg xmlns="${SVG_NS}" width="26" height="12" viewBox="0 0 26 12" style="width:26px;height:12px;flex:0 0 26px;display:inline-block" aria-hidden="true" focusable="false">${sample}</svg><span>${htmlText(label)}</span></span>`;
    }).join('');
  }

  StudyLab.register('two-terminal-admittance', function mount(root, ctx) {
    const model = ctx.model;
    const doc = root.ownerDocument || document;
    const make = (tag, parent, className) => {
      const e = doc.createElement(tag);
      if (className) e.className = className;
      if (parent) parent.appendChild(e);
      return e;
    };
    const widthOf = node => (node && typeof node.getBoundingClientRect === 'function' ? node.getBoundingClientRect().width : 0);
    const figureWidth = p => Math.floor((widthOf(p.figure) || widthOf(p.cell) || 600) + 1e-6);

    const layout = ctx.layout(root);
    ctx.controls.fromCard(layout.controls);
    // The SDK's Defaults button carries no tooltip; give it the default's description
    if (layout.controls && typeof layout.controls.querySelectorAll === 'function') {
      for (const button of layout.controls.querySelectorAll('.presets button')) {
        if (button.textContent === 'Defaults') button.title = DEFAULT_SHOWS;
      }
    }

    const grid = make('div', layout.plots, 'lab-plot-row');
    Object.assign(grid.style, { display: 'flex', flexWrap: 'wrap', gap: '0 16px', alignItems: 'flex-start' });
    function panel(spec, full) {
      const cell = make('div', grid, 'lab-plot-cell');
      Object.assign(cell.style, { flex: CELL_FLEX_NARROW, minWidth: '0', maxWidth: full ? 'none' : `${MAX_PLOT_WIDTH}px` });
      const figure = make('figure', cell, 'study-plot');
      Object.assign(figure.style, { overflowX: 'auto', margin: '0' });
      const caption = make('figcaption', figure, 'plot-title');
      Object.assign(caption.style, { display: 'block' });
      const holder = make('div', figure, 'plot-svg');
      const legend = make('div', figure, 'plot-legend');
      Object.assign(legend.style, { display: 'flex', flexDirection: 'row', flexWrap: 'wrap', gap: `4px ${LEGEND_GAP}px`, fontSize: `${FONT}px` });
      return { id: spec.id, spec, cell, figure, caption, holder, legend, width: 0, markup: null, shownSvg: null, shownLegend: null, shownCaption: null };
    }
    const circuitPanel = panel(PANELS[0], true);
    // outside the figure: the engine sizes every svg in a plot figure to its width, which would stretch
    // the radical signs KaTeX draws as svg
    const units = make('p', circuitPanel.cell, 'plot-note');
    Object.assign(units.style, { margin: '2px 0 10px', padding: '0 14px', fontSize: '13px' });
    let shownUnits = null;

    // The equation display: the lab note's three relations side by side where the display has room, one
    // per line below a width of 640 px
    const defCell = make('div', grid, 'lab-plot-cell');
    Object.assign(defCell.style, { flex: CELL_FLEX_NARROW, minWidth: '0' });
    const definition = make('section', defCell, 'lab-state-definition');
    Object.assign(definition.style, { minWidth: '0', margin: '4px 0 12px' });
    definition.setAttribute('aria-label', 'The admittance in sigma = −iu with the current values');
    definition.setAttribute('aria-live', 'polite');
    const definitionTitle = make('strong', definition);
    const definitionRows = make('div', definition);
    Object.assign(definitionRows.style, { display: 'flex', maxWidth: '100%' });
    const rows = ['First line', 'Second line', 'Third line'].map(name => {
      const row = make('div', definitionRows);
      // the right padding holds the 2 px that KaTeX's struts reach past its box, so no row scrolls
      Object.assign(row.style, { flex: '0 1 auto', minWidth: '0', maxWidth: '100%', overflowX: 'auto', paddingRight: '4px' });
      row.setAttribute('tabindex', '0');
      row.setAttribute('role', 'group');
      row.setAttribute('aria-label', name);
      return row;
    });
    const shownTex = [null, null, null];
    const plots = [panel(PANELS[1], false), panel(PANELS[2], false)];
    const panels = [circuitPanel, ...plots];

    let destroyed = false, last = null, legends = null, mode = { plots: null, definition: null };
    function render(p) {
      if (!last) return;
      p.width = figureWidth(p);
      const uid = `${ctx.id}-${p.id}`;
      p.markup = p.id === 'circuit' ? circuitMarkup(p.width, last.circuit)
        : p.id === 'response' ? responseMarkup(model, p.width, last, uid) : planeMarkup(model, p.width, last, uid);
      if (p.markup.svg !== p.shownSvg) { p.holder.innerHTML = p.markup.svg; p.shownSvg = p.markup.svg; }
      const title = typeof p.spec.title === 'string' ? p.spec.title : p.spec.title[last.view];
      if (title !== p.shownCaption) { p.caption.textContent = title; p.shownCaption = title; }
      const legend = legendMarkup(legends[p.id]);
      if (legend !== p.shownLegend) { p.legend.innerHTML = legend; p.shownLegend = legend; }
      p.legend.style.flexDirection = p.width < 420 ? 'column' : 'row';
    }
    function drawDefinition(r) {
      const lines = mode.definition ? r.definition.narrow : r.definition.wide;
      definitionTitle.textContent = r.definition.title;
      rows.forEach((row, i) => {
        const tex = i < lines.length ? lines[i] : '';
        row.style.display = tex ? '' : 'none';
        if (tex === shownTex[i]) return;
        row.innerHTML = tex ? ctx.tex(tex, { display: true }) : '';
        shownTex[i] = tex;
      });
    }
    function drawUnits(r) {
      const text = `Values in units of $C_2$, $L_2$ and $Z_2=\\sqrt{L_2/C_2}$. Branch 1 resonates at $\\Omega_1=${r.circuit.rhoText}\\,\\Omega_2$, where $\\Omega_2=1/\\sqrt{L_2C_2}$.`;
      if (text === shownUnits) return;
      units.innerHTML = text.split(/(\$[^$]*\$)/).map(part => (part.startsWith('$') ? ctx.tex(part.slice(1, -1)) : esc(part))).join('');
      shownUnits = text;
    }
    function applyLayout() {
      const narrowPlots = !(widthOf(layout.plots) >= NARROW_BELOW);
      const narrowDefinition = !(widthOf(definition) >= NARROW_BELOW);
      if (mode.plots !== narrowPlots) for (const p of plots) p.cell.style.flex = narrowPlots ? CELL_FLEX_NARROW : CELL_FLEX_WIDE;
      if (mode.definition !== narrowDefinition) {
        Object.assign(definition.style, narrowDefinition ? { padding: '12px', fontSize: '13px' } : { padding: '16px 20px', fontSize: '14px' });
        Object.assign(definitionRows.style, narrowDefinition
          ? { flexDirection: 'column', flexWrap: 'nowrap', alignItems: 'flex-start', rowGap: '4px', columnGap: '0' }
          : { flexDirection: 'row', flexWrap: 'wrap', alignItems: 'center', rowGap: '4px', columnGap: '28px' });
      }
      const changed = mode.definition !== narrowDefinition;
      mode = { plots: narrowPlots, definition: narrowDefinition };
      if (last && changed) drawDefinition(last);
      for (const p of panels) if (figureWidth(p) !== p.width) render(p);
    }
    function draw() {
      if (destroyed) return;
      last = model.compute(ctx.state.all());
      legends = legendEntries(last.view);
      drawDefinition(last);
      drawUnits(last);
      for (const p of panels) render(p);
      ctx.readouts(layout.readouts, last.readouts);
    }

    const host = typeof window !== 'undefined' ? window : null;
    const observer = typeof ResizeObserver === 'function' ? new ResizeObserver(() => { if (!destroyed) applyLayout(); }) : null;
    if (observer) { observer.observe(root); for (const p of panels) observer.observe(p.figure); }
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
      // For the checks: the panels, the drawing helpers, the layout and the last update
      panels, PANELS, FONT, SYMBOL_FONT, MARGIN, NARROW_BELOW, MIN_WIDTH, DEFAULT_SHOWS, ROW, NARROW_COLUMNS, WIDE_COLUMNS,
      applyLayout, runs, svgText, textWidth, textBox, tickText, axesSpec, frameAt, circuitLayout, circuitMarkup, circuitAlt,
      responseMarkup, planeMarkup, legendEntries, legendMarkup,
      definition: { section: definition, title: definitionTitle, rows }, units,
      get mode() { return { ...mode }; },
      get last() { return last; }
    };
  });
})();

}).call(window);
