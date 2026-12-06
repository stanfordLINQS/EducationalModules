/* phase-space-gallery: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['phase-space-gallery'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // Phase-space gallery (m9, plan section 7 as amended by section 13 items 7, 9, 10 and section 14
  // items 1, 2, 11 and 12). Quadratures X = (a + a^dagger)/2, Y = (a - a^dagger)/2i, vacuum
  // variance 1/4, alpha = x + iy (conventions.md, conv-quadratures).
  //
  // State: a density matrix rho_jk = <j|rho|k> on n = 0..N, N = 30, built for one of seven families
  // and renormalized after truncation (each coherent state of the mixture is normalized first).
  //
  // W, equation 9.14 with the displacement elements of equation 9.13 at gamma = 2 alpha, exact for
  // each pair (k, j) by the closed Laguerre form (section 13 item 7; never a truncated matrix
  // exponential and never a truncated parity operator inside a product):
  //   <j+m|D(gamma)|j> = R_mj(s) e^{i m phi},  <j|D(gamma)|j+m> = (-1)^m R_mj(s) e^{-i m phi},
  //   R_mj(s) = sqrt(j!/(j+m)!) s^{m/2} e^{-s/2} L_j^{(m)}(s),  s = |gamma|^2,  phi = arg gamma,
  // with L_j^{(m)} by its recurrence in the degree, (j+1) L_{j+1} = (2j+1+m-s) L_j - (j+m) L_{j-1},
  // and the prefactor through logarithms. Then
  //   W(alpha) = (2/pi) sum_{j,k} (-1)^j <k|D(2 alpha)|j> rho_jk
  //            = (2/pi) [ C_0 + 2 Re sum_{m>=1} e^{i m phi} C_m ],  C_m = sum_j (-1)^j R_mj rho_{j,j+m}.
  // Q, equation 9.15: Q(alpha) = (1/pi) sum_{j,k} e^{-|alpha|^2} conj(alpha)^j alpha^k rho_jk / sqrt(j! k!)
  //            = (1/pi) [ E_0 + 2 Re sum_{m>=1} e^{i m phi} E_m ],
  //   E_m = sum_j B_mj rho_{j,j+m},  B_mj = r^{2j+m} e^{-r^2} / sqrt(j! (j+m)!),  r = |alpha|.
  // The radial tables R and B depend only on s (or r^2) and are shared by every state; the sums
  // C_m and E_m are formed once per distinct radius of each grid, and the angle enters by Horner's
  // rule in e^{i phi}.
  // Marginal, equation 9.16: p_theta(x) = sum_{j,k} psi_j(x) psi_k(x) rho_jk e^{-i(j-k) theta}, with
  // psi_0 = (2/pi)^{1/4} e^{-x^2} and psi_{n+1} = (2x psi_n - sqrt(n) psi_{n-1})/sqrt(n+1) (Module 8).
  // Origin two ways: w-origin = (1/2pi) int dw sum_{j,k} psi_j(w/4) rho_jk psi_k(-w/4) by the
  // trapezoid rule on -28 <= w <= 28, step 0.2 (equation 9.6 through the x-representation formula);
  // parity = (2/pi) sum_n (-1)^n rho_nn (equation 9.10).
  // Pure functions only: no DOM, no storage, no randomness. Tables are built once, on first use.

  const N = 30, DIM = N + 1, SIZE = DIM * DIM;
  const TWO_OVER_PI = 2 / Math.PI, ONE_OVER_PI = 1 / Math.PI;
  const MINUS = '−';

  // Grids. Each coordinate is an integer over a denominator, so every grid is exactly symmetric.
  const MAP = Object.freeze({ half: 2.5, points: 61, center: 30, denominator: 12 });     // step 1/12
  const INTEGRATION = Object.freeze({ half: 6, points: 49, center: 24, denominator: 4 }); // step 0.25
  const LINE = Object.freeze({ half: 7, points: 281, center: 140, denominator: 20 });     // step 0.05 (w = 4x, step 0.2)
  const PLOT = Object.freeze({ half: 4, points: 401, center: 200, denominator: 50 });     // step 0.02
  const BARS = 21;                                   // rho_nn drawn for n = 0..20
  const LEVELS = 8;
  const W_SCALE = TWO_OVER_PI, Q_SCALE = ONE_OVER_PI;
  const W_LEVELS = Object.freeze(Array.from({ length: LEVELS }, (_, k) => (k + 0.5) * W_SCALE / LEVELS));
  const Q_LEVELS = Object.freeze(Array.from({ length: LEVELS }, (_, k) => (k + 0.5) * Q_SCALE / LEVELS));
  const NEGATIVE_BELOW = -0.001;    // note (a), and the zero contour's region rule
  const PAD = -1e6;                 // value of the padding ring: outside every set
  const VACUUM_RADIUS = 0.5;

  // Fixed frames (Amir, 2026-11-14): nothing rescales while a control is dragged.
  const MAP_AXIS = Object.freeze([-2.5, 2.5]);
  const NUMBERS_X = Object.freeze([-0.5, 20.5]);
  const NUMBERS_Y = Object.freeze([0, 1.02]);
  const MARGINAL_X = Object.freeze([-4, 4]);
  const MARGINAL_Y = Object.freeze([0, 1.9]);
  const BAR_HALF_WIDTH = 0.35;

  const STATES = Object.freeze(['vacuum', 'coherent', 'squeezed', 'fock', 'thermal', 'cat']);
  const CAT_MIX = Object.freeze(['superposition', 'mixture']);
  const RANGES = Object.freeze({
    'alpha-re': Object.freeze([-2, 2]),
    'alpha-im': Object.freeze([-2, 2]),
    gt: Object.freeze([0, 0.8]),
    'fock-n': Object.freeze([0, 6]),
    nbar: Object.freeze([0, 2]),
    theta: Object.freeze([0, Math.PI])
  });
  const DEFAULTS = Object.freeze({
    state: 'coherent', 'alpha-re': 1.5, 'alpha-im': 0, gt: 0.7, 'fock-n': 2, nbar: 1,
    'cat-mix': 'superposition', theta: 0
  });
  const NOTES = Object.freeze({
    negative: '$W$ is negative somewhere, so this state has no non-negative $P$ function: it is not classical.',
    hidden: 'No value of $W$ on the grid is below $-0.001$, yet the state is not classical: its $P$ function is not a probability distribution.'
  });

  // ---------------------------------------------------------------------------
  // Parameters
  // ---------------------------------------------------------------------------

  function parameters(params = {}) {
    if (params === null || typeof params !== 'object' || Array.isArray(params)) throw new TypeError('Parameters must be an object.');
    for (const id of Object.keys(params))
      if (!Object.prototype.hasOwnProperty.call(DEFAULTS, id)) throw new RangeError('Unknown parameter: ' + id);
    const p = Object.assign({}, DEFAULTS, params);
    if (!STATES.includes(p.state)) throw new RangeError('Unknown state: ' + p.state);
    if (!CAT_MIX.includes(p['cat-mix'])) throw new RangeError('Unknown cat-mix choice: ' + p['cat-mix']);
    const out = { state: p.state, 'cat-mix': p['cat-mix'] };
    for (const id of Object.keys(RANGES)) {
      const v = p[id];
      if (typeof v !== 'number' || !Number.isFinite(v)) throw new TypeError(id + ' must be a finite number.');
      out[id] = Math.min(RANGES[id][1], Math.max(RANGES[id][0], v));
    }
    out['fock-n'] = Math.round(out['fock-n']);
    return out;
  }

  // Only the parameters of the chosen family enter the state, so a hidden control changes nothing.
  function stateKey(p) {
    switch (p.state) {
      case 'vacuum': return 'vacuum';
      case 'coherent': return `coherent|${p['alpha-re']}|${p['alpha-im']}`;
      case 'squeezed': return `squeezed|${p.gt}`;
      case 'fock': return `fock|${p['fock-n']}`;
      case 'thermal': return `thermal|${p.nbar}`;
      default: return `cat|${p['cat-mix']}|${p['alpha-re']}|${p['alpha-im']}`;
    }
  }

  // ---------------------------------------------------------------------------
  // Tables shared by every state
  // ---------------------------------------------------------------------------

  // ln n! for n = 0..2N + 1.
  const LN_FACTORIAL = (() => {
    const t = new Float64Array(2 * DIM + 1);
    for (let n = 1; n < t.length; n++) t[n] = t[n - 1] + Math.log(n);
    return t;
  })();
  // OFFSET[m] is where the diagonal m (j = 0..N-m) starts in a radial table of TABLE_SIZE entries.
  const OFFSET = (() => {
    const o = new Int32Array(DIM + 1);
    for (let m = 0; m < DIM; m++) o[m + 1] = o[m] + (DIM - m);
    return o;
  })();
  const TABLE_SIZE = OFFSET[DIM];      // 496

  // R_mj(s) = sqrt(j!/(j+m)!) s^{m/2} e^{-s/2} L_j^{(m)}(s), the modulus factor of equation 9.13.
  function radialDisplacement(s, out = new Float64Array(TABLE_SIZE)) {
    if (!(s >= 0) || !Number.isFinite(s)) throw new RangeError('s must be a finite non-negative number.');
    if (s === 0) {
      out.fill(0);
      for (let j = 0; j < DIM; j++) out[j] = 1;           // D(0) = identity
      return out;
    }
    const logS = Math.log(s), halfS = 0.5 * s;
    for (let m = 0; m < DIM; m++) {
      const base = OFFSET[m], top = N - m, mHalfLogS = 0.5 * m * logS;
      const factor = j => Math.exp(0.5 * (LN_FACTORIAL[j] - LN_FACTORIAL[j + m]) + mHalfLogS - halfS);
      let previous = 1, current = 1 + m - s;           // L_0^{(m)}, L_1^{(m)}
      out[base] = factor(0);
      if (top >= 1) out[base + 1] = factor(1) * current;
      for (let j = 1; j < top; j++) {
        const next = ((2 * j + 1 + m - s) * current - (j + m) * previous) / (j + 1);
        previous = current; current = next;
        out[base + j + 1] = factor(j + 1) * current;
      }
    }
    return out;
  }

  // B_mj(r^2) = r^{2j+m} e^{-r^2} / sqrt(j! (j+m)!), the modulus factor of the overlaps in equation 9.15.
  function radialOverlap(r2, out = new Float64Array(TABLE_SIZE)) {
    if (!(r2 >= 0) || !Number.isFinite(r2)) throw new RangeError('r^2 must be a finite non-negative number.');
    if (r2 === 0) { out.fill(0); out[0] = 1; return out; }
    const logR2 = Math.log(r2);
    for (let m = 0; m < DIM; m++) {
      const base = OFFSET[m];
      for (let j = 0; j + m <= N; j++)
        out[base + j] = Math.exp((j + 0.5 * m) * logR2 - r2 - 0.5 * (LN_FACTORIAL[j] + LN_FACTORIAL[j + m]));
    }
    return out;
  }

  // One element of equation 9.13, <k|D(gamma)|j>, as [re, im] (for the checks and the panel).
  function displacementElement(k, j, gammaRe, gammaIm) {
    if (!Number.isInteger(k) || !Number.isInteger(j) || k < 0 || j < 0 || k > N || j > N) throw new RangeError('k and j must be whole numbers from 0 to ' + N + '.');
    const s = gammaRe * gammaRe + gammaIm * gammaIm, table = radialDisplacement(s);
    const m = Math.abs(k - j), low = Math.min(j, k), phi = s === 0 ? 0 : Math.atan2(gammaIm, gammaRe);
    const modulus = table[OFFSET[m] + low];
    if (k >= j) return [modulus * Math.cos(m * phi), modulus * Math.sin(m * phi)];
    const sign = m % 2 ? -1 : 1;
    return [sign * modulus * Math.cos(m * phi), -sign * modulus * Math.sin(m * phi)];
  }

  // A square grid: node (i, j) at ((i - c)/d, (j - c)/d), row-major index i + points * j.
  // Points sharing a radius share one radial table; ring[i] is the index of that radius.
  function makeGrid(spec) {
    const n = spec.points, c = spec.center, d = spec.denominator;
    const coords = Float64Array.from({ length: n }, (_, i) => (i - c) / d);
    const ring = new Int32Array(n * n), zr = new Float64Array(n * n), zi = new Float64Array(n * n);
    const keys = new Map(), sums = [];
    for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) {
      const a = i - c, b = j - c, key = a * a + b * b, idx = i + n * j;
      if (!keys.has(key)) { keys.set(key, sums.length); sums.push(key); }
      ring[idx] = keys.get(key);
      const r = Math.sqrt(key);
      zr[idx] = key ? a / r : 1; zi[idx] = key ? b / r : 0;       // e^{i phi}, phi = arg(x + iy)
    }
    return { spec, n, coords, step: 1 / d, ring, zr, zi, sums: Int32Array.from(sums), d2: d * d, displacement: null, overlap: null };
  }
  // Radial tables of a grid, built on first use: W at s = 4 r^2 and Q at r^2, r^2 = (a^2 + b^2)/d^2.
  function gridTables(grid) {
    if (!grid.displacement) {
      const count = grid.sums.length;
      grid.displacement = new Float64Array(count * TABLE_SIZE);
      grid.overlap = new Float64Array(count * TABLE_SIZE);
      for (let q = 0; q < count; q++) {
        const r2 = grid.sums[q] / grid.d2;
        radialDisplacement(4 * r2, grid.displacement.subarray(q * TABLE_SIZE, (q + 1) * TABLE_SIZE));
        radialOverlap(r2, grid.overlap.subarray(q * TABLE_SIZE, (q + 1) * TABLE_SIZE));
      }
    }
    return grid;
  }
  let mapGrid = null, integrationGrid = null;
  const getMapGrid = () => gridTables(mapGrid || (mapGrid = makeGrid(MAP)));
  const getIntegrationGrid = () => gridTables(integrationGrid || (integrationGrid = makeGrid(INTEGRATION)));

  // Number-state wavefunctions psi_0..psi_N at x, by Module 8's recurrence.
  function wavefunctions(x, out = new Float64Array(DIM)) {
    out[0] = Math.pow(2 / Math.PI, 0.25) * Math.exp(-x * x);
    out[1] = 2 * x * out[0];
    for (let n = 1; n < N; n++) out[n + 1] = (2 * x * out[n] - Math.sqrt(n) * out[n - 1]) / Math.sqrt(n + 1);
    return out;
  }
  // Wavefunction tables on a line grid: psi[n * points + i] = psi_n(x_i).
  function makeLine(spec) {
    const n = spec.points, xs = Float64Array.from({ length: n }, (_, i) => (i - spec.center) / spec.denominator);
    const psi = new Float64Array(DIM * n), tmp = new Float64Array(DIM);
    for (let i = 0; i < n; i++) {
      wavefunctions(xs[i], tmp);
      for (let k = 0; k < DIM; k++) psi[k * n + i] = tmp[k];
    }
    return { spec, n, xs, step: 1 / spec.denominator, psi };
  }
  let lineGrid = null, plotGrid = null;
  const getLine = () => lineGrid || (lineGrid = makeLine(LINE));
  const getPlotLine = () => plotGrid || (plotGrid = makeLine(PLOT));

  // ---------------------------------------------------------------------------
  // States: number-basis amplitudes and density matrices (plan section 7)
  // ---------------------------------------------------------------------------

  // c_n = e^{-|alpha|^2/2} alpha^n / sqrt(n!) for n = 0..last, by c_{n+1} = c_n alpha / sqrt(n+1).
  function coherentAmplitudes(re, im, last = N) {
    const cr = new Float64Array(last + 1), ci = new Float64Array(last + 1);
    cr[0] = Math.exp(-0.5 * (re * re + im * im));
    for (let n = 0; n < last; n++) {
      const f = 1 / Math.sqrt(n + 1);
      cr[n + 1] = (cr[n] * re - ci[n] * im) * f;
      ci[n + 1] = (cr[n] * im + ci[n] * re) * f;
    }
    return { re: cr, im: ci };
  }
  // c_{2m} = (-tanh gt)^m sqrt((2m)!)/(2^m m! sqrt(cosh gt)), c_{2m+1} = 0, by
  // c_{2m+2} = c_{2m} (-tanh gt) sqrt((2m+1)/(2m+2)).
  function squeezedAmplitudes(gt, last = N) {
    const c = new Float64Array(last + 1), t = -Math.tanh(gt);
    c[0] = 1 / Math.sqrt(Math.cosh(gt));
    for (let n = 0; n + 2 <= last; n += 2) c[n + 2] = c[n] * t * Math.sqrt((n + 1) / (n + 2));
    return { re: c, im: new Float64Array(last + 1) };
  }
  const TAIL = 200;    // terms past the cutoff summed for the discarded weight
  function tailWeight(amps, from) {
    let w = 0;
    for (let n = from; n < amps.re.length; n++) w += amps.re[n] * amps.re[n] + amps.im[n] * amps.im[n];
    return w;
  }
  function normalized(re, im) {
    let w = 0;
    for (let n = 0; n < DIM; n++) w += re[n] * re[n] + im[n] * im[n];
    const f = 1 / Math.sqrt(w);
    return { re: re.map(v => v * f), im: im.map(v => v * f) };
  }
  function emptyMatrix() { return { re: new Float64Array(SIZE), im: new Float64Array(SIZE) }; }
  // rho += weight |c><c|, rho_jk = c_j conj(c_k).
  function addProjector(rho, c, weight) {
    for (let j = 0; j < DIM; j++) {
      const ar = c.re[j], ai = c.im[j];
      if (ar === 0 && ai === 0) continue;
      for (let k = 0; k < DIM; k++) {
        const br = c.re[k], bi = c.im[k];
        rho.re[j * DIM + k] += weight * (ar * br + ai * bi);
        rho.im[j * DIM + k] += weight * (ai * br - ar * bi);
      }
    }
    return rho;
  }

  // The density matrix of the chosen state, renormalized after truncation, with the weight the
  // truncation discards from the untruncated state and whether the state is pure.
  function densityMatrix(p) {
    const rho = emptyMatrix();
    const re = p['alpha-re'], im = p['alpha-im'];
    switch (p.state) {
      case 'vacuum':
        rho.re[0] = 1;
        return { rho, discarded: 0, pure: true };
      case 'fock': {
        const n = p['fock-n'];
        rho.re[n * DIM + n] = 1;
        return { rho, discarded: 0, pure: true };
      }
      case 'coherent': {
        const full = coherentAmplitudes(re, im, N + TAIL);
        const c = normalized(full.re.slice(0, DIM), full.im.slice(0, DIM));
        return { rho: addProjector(rho, c, 1), discarded: tailWeight(full, DIM), pure: true };
      }
      case 'squeezed': {
        const full = squeezedAmplitudes(p.gt, N + TAIL);
        const c = normalized(full.re.slice(0, DIM), full.im.slice(0, DIM));
        return { rho: addProjector(rho, c, 1), discarded: tailWeight(full, DIM), pure: true };
      }
      case 'thermal': {
        // p_n = (1 - t) t^n, t = nbar/(nbar + 1); discarded weight t^{N+1}.
        const nbar = p.nbar, t = nbar / (nbar + 1);
        let pn = 1 - t, total = 0;
        const pop = new Float64Array(DIM);
        for (let n = 0; n < DIM; n++) { pop[n] = pn; total += pn; pn *= t; }
        for (let n = 0; n < DIM; n++) rho.re[n * DIM + n] = pop[n] / total;
        return { rho, discarded: Math.pow(t, DIM), pure: nbar === 0 };
      }
      default: {
        const full = coherentAmplitudes(re, im, N + TAIL);
        if (p['cat-mix'] === 'mixture') {
          // (1/2)(|alpha><alpha| + |-alpha><-alpha|), each truncated coherent state normalized first.
          const c = normalized(full.re.slice(0, DIM), full.im.slice(0, DIM));
          const sign = (v, n) => (n % 2 ? -v : v);
          const minus = { re: c.re.map(sign), im: c.im.map(sign) };
          addProjector(rho, c, 0.5); addProjector(rho, minus, 0.5);
          return { rho, discarded: tailWeight(full, DIM), pure: re === 0 && im === 0 };
        }
        // N(|alpha> + |-alpha>): amplitudes 2 c_n at even n, 0 at odd n, normalized after truncation.
        const cat = { re: full.re.map((v, n) => (n % 2 ? 0 : 2 * v)), im: full.im.map((v, n) => (n % 2 ? 0 : 2 * v)) };
        const total = 2 * (1 + Math.exp(-2 * (re * re + im * im)));
        const c = normalized(cat.re.slice(0, DIM), cat.im.slice(0, DIM));
        return { rho: addProjector(rho, c, 1), discarded: tailWeight(cat, DIM) / total, pure: true };
      }
    }
  }

  // Classical in the P sense, for the ideal state of the family (plan section 7; section 14 item 11):
  // coherent states, thermal states and the mixture; the other families only where they are the vacuum.
  function isClassical(p) {
    switch (p.state) {
      case 'vacuum': case 'coherent': case 'thermal': return true;
      case 'squeezed': return p.gt === 0;
      case 'fock': return p['fock-n'] === 0;
      default: return p['cat-mix'] === 'mixture' || (p['alpha-re'] === 0 && p['alpha-im'] === 0);
    }
  }

  // ---------------------------------------------------------------------------
  // W and Q
  // ---------------------------------------------------------------------------

  // C_m = sum_j (-1)^j R_mj rho_{j,j+m} (W), or E_m = sum_j B_mj rho_{j,j+m} (Q), for one radial table.
  function diagonalSums(rho, table, base, alternating, outRe, outIm) {
    for (let m = 0; m < DIM; m++) {
      const off = base + OFFSET[m];
      let sr = 0, si = 0;
      for (let j = 0; j + m <= N; j++) {
        const f = alternating && (j & 1) ? -table[off + j] : table[off + j];
        if (f === 0) continue;
        const idx = j * DIM + j + m;
        sr += f * rho.re[idx]; si += f * rho.im[idx];
      }
      outRe[m] = sr; outIm[m] = si;
    }
  }
  // C_0 + 2 Re sum_{m>=1} z^m C_m, by Horner's rule in z = e^{i phi}.
  function angularSum(cr, ci, zr, zi) {
    let ar = cr[N], ai = ci[N];
    for (let m = N - 1; m >= 1; m--) {
      const tr = ar * zr - ai * zi + cr[m];
      ai = ar * zi + ai * zr + ci[m]; ar = tr;
    }
    return cr[0] + 2 * (ar * zr - ai * zi);
  }

  // W and Q on every node of a grid.
  function gridFunctions(rho, grid) {
    gridTables(grid);
    const count = grid.sums.length, size = grid.n * grid.n;
    const cw = new Float64Array(count * DIM * 2), cq = new Float64Array(count * DIM * 2);
    const tr = new Float64Array(DIM), ti = new Float64Array(DIM);
    for (let q = 0; q < count; q++) {
      diagonalSums(rho, grid.displacement, q * TABLE_SIZE, true, tr, ti);
      cw.set(tr, 2 * q * DIM); cw.set(ti, (2 * q + 1) * DIM);
      diagonalSums(rho, grid.overlap, q * TABLE_SIZE, false, tr, ti);
      cq.set(tr, 2 * q * DIM); cq.set(ti, (2 * q + 1) * DIM);
    }
    const w = new Float64Array(size), qv = new Float64Array(size);
    for (let idx = 0; idx < size; idx++) {
      const q = grid.ring[idx], zr = grid.zr[idx], zi = grid.zi[idx];
      w[idx] = TWO_OVER_PI * angularSum(cw.subarray(2 * q * DIM, (2 * q + 1) * DIM), cw.subarray((2 * q + 1) * DIM, (2 * q + 2) * DIM), zr, zi);
      qv[idx] = ONE_OVER_PI * angularSum(cq.subarray(2 * q * DIM, (2 * q + 1) * DIM), cq.subarray((2 * q + 1) * DIM, (2 * q + 2) * DIM), zr, zi);
    }
    return { w, q: qv };
  }

  // W and Q at one point (alpha = x + iy), by the same formulas.
  function pointSums(rho, x, y, displacement) {
    const r2 = x * x + y * y, r = Math.sqrt(r2);
    const table = displacement ? radialDisplacement(4 * r2) : radialOverlap(r2);
    const cr = new Float64Array(DIM), ci = new Float64Array(DIM);
    diagonalSums(rho, table, 0, displacement, cr, ci);
    return angularSum(cr, ci, r ? x / r : 1, r ? y / r : 0);
  }
  const wignerAt = (rho, x, y) => TWO_OVER_PI * pointSums(rho, x, y, true);
  const qAt = (rho, x, y) => ONE_OVER_PI * pointSums(rho, x, y, false);

  // Trapezoid rule over a whole grid (endpoint weights 1/2 along each axis).
  function trapezoid2(values, grid) {
    const n = grid.n;
    let sum = 0;
    for (let j = 0; j < n; j++) {
      const wy = j === 0 || j === n - 1 ? 0.5 : 1;
      for (let i = 0; i < n; i++) sum += (i === 0 || i === n - 1 ? 0.5 : 1) * wy * values[i + n * j];
    }
    return sum * grid.step * grid.step;
  }

  // ---------------------------------------------------------------------------
  // The marginal, the origin and the other readouts
  // ---------------------------------------------------------------------------

  // S_m(x_i) = sum_j psi_j psi_{j+m} rho_{j,j+m}, so that p_theta = S_0 + 2 Re sum_m e^{i m theta} S_m.
  function marginalTerms(rho, line) {
    const n = line.n, sr = new Float64Array(DIM * n), si = new Float64Array(DIM * n), psi = line.psi;
    for (let m = 0; m < DIM; m++) for (let j = 0; j + m <= N; j++) {
      const idx = j * DIM + j + m, a = rho.re[idx], b = rho.im[idx];
      if (a === 0 && b === 0) continue;
      const pj = j * n, pk = (j + m) * n, out = m * n;
      for (let i = 0; i < n; i++) {
        const f = psi[pj + i] * psi[pk + i];
        sr[out + i] += f * a; si[out + i] += f * b;
      }
    }
    return { re: sr, im: si, n };
  }
  function marginalValues(terms, theta) {
    const n = terms.n, out = new Float64Array(n), zr = Math.cos(theta), zi = Math.sin(theta);
    const cr = new Float64Array(DIM), ci = new Float64Array(DIM);
    for (let i = 0; i < n; i++) {
      for (let m = 0; m < DIM; m++) { cr[m] = terms.re[m * n + i]; ci[m] = terms.im[m * n + i]; }
      out[i] = angularSum(cr, ci, zr, zi);
    }
    return out;
  }
  // Mean and variance of X_theta from its distribution, by the trapezoid rule on the line grid.
  function moments(values, line) {
    let m0 = 0, m1 = 0, m2 = 0;
    for (let i = 0; i < line.n; i++) {
      const wgt = i === 0 || i === line.n - 1 ? 0.5 : 1, x = line.xs[i], v = wgt * values[i];
      m0 += v; m1 += v * x; m2 += v * x * x;
    }
    const h = line.step;
    m0 *= h; m1 *= h; m2 *= h;
    return { norm: m0, mean: m1, variance: m2 - m1 * m1 };
  }

  // w-origin: (1/2pi) int dw sum_{j,k} psi_j(w/4) rho_jk psi_k(-w/4), trapezoid in w (step 0.2 on
  // [-28, 28], i.e. x = w/4 on the line grid), psi_k(-w/4) read at the mirrored node.
  function originIntegral(rho) {
    const line = getLine(), n = line.n, psi = line.psi;
    const ur = new Float64Array(DIM), ui = new Float64Array(DIM);
    let sr = 0, si = 0;
    for (let i = 0; i < n; i++) {
      const wgt = i === 0 || i === n - 1 ? 0.5 : 1, mirror = n - 1 - i;
      ur.fill(0); ui.fill(0);
      for (let j = 0; j < DIM; j++) {
        const pj = psi[j * n + i];
        if (pj === 0) continue;
        for (let k = 0; k < DIM; k++) { ur[k] += pj * rho.re[j * DIM + k]; ui[k] += pj * rho.im[j * DIM + k]; }
      }
      let tr = 0, ti = 0;
      for (let k = 0; k < DIM; k++) { const pk = psi[k * n + mirror]; tr += ur[k] * pk; ti += ui[k] * pk; }
      sr += wgt * tr; si += wgt * ti;
    }
    const dw = 4 * line.step;
    return { value: sr * dw / (2 * Math.PI), imaginary: si * dw / (2 * Math.PI) };
  }
  function parityValue(rho) {
    let s = 0;
    for (let n = 0; n < DIM; n++) s += (n % 2 ? -1 : 1) * rho.re[n * DIM + n];
    return TWO_OVER_PI * s;
  }
  function purityValue(rho) {
    let s = 0;
    for (let i = 0; i < SIZE; i++) s += rho.re[i] * rho.re[i] + rho.im[i] * rho.im[i];
    return s;
  }
  function trace(rho) {
    let s = 0;
    for (let n = 0; n < DIM; n++) s += rho.re[n * DIM + n];
    return s;
  }

  // ---------------------------------------------------------------------------
  // Level sets: marching squares with a padding ring, linear interpolation and the asymptotic
  // decider; segments joined into closed loops (fill rule even-odd)
  // ---------------------------------------------------------------------------

  // Loops bounding {F > c} for F on an n-by-n grid with coordinates coords; the padding ring has
  // the value PAD (outside), and a crossing next to it lies on the grid's edge.
  function levelLoops(values, n, coords, c) {
    const m = n + 2;
    const at = (i, j) => (i < 1 || j < 1 || i > n || j > n ? PAD : values[(i - 1) + n * (j - 1)]);
    const X = i => coords[Math.min(n - 1, Math.max(0, i - 1))];
    const points = new Map(), links = new Map();
    function crossing(i0, j0, i1, j1, id) {
      if (!points.has(id)) {
        const f0 = at(i0, j0), f1 = at(i1, j1);
        let t = f1 === PAD ? 0 : f0 === PAD ? 1 : (c - f0) / (f1 - f0);
        t = Math.min(1, Math.max(0, t));
        points.set(id, [X(i0) + t * (X(i1) - X(i0)), X(j0) + t * (X(j1) - X(j0))]);
      }
      return id;
    }
    const link = (a, b) => {
      if (!links.has(a)) links.set(a, []);
      if (!links.has(b)) links.set(b, []);
      links.get(a).push(b); links.get(b).push(a);
    };
    for (let j = 0; j < m - 1; j++) for (let i = 0; i < m - 1; i++) {
      const fa = at(i, j), fb = at(i + 1, j), fc = at(i + 1, j + 1), fd = at(i, j + 1);
      const code = (fa > c ? 1 : 0) | (fb > c ? 2 : 0) | (fc > c ? 4 : 0) | (fd > c ? 8 : 0);
      if (code === 0 || code === 15) continue;
      const e0 = () => crossing(i, j, i + 1, j, 2 * (j * m + i));               // bottom
      const e1 = () => crossing(i + 1, j, i + 1, j + 1, 2 * (j * m + i + 1) + 1); // right
      const e2 = () => crossing(i, j + 1, i + 1, j + 1, 2 * ((j + 1) * m + i));   // top
      const e3 = () => crossing(i, j, i, j + 1, 2 * (j * m + i) + 1);           // left
      let centerInside = false;
      if (code === 5 || code === 10) {
        const den = fa + fc - fb - fd;
        const center = den !== 0 ? (fa * fc - fb * fd) / den : 0.25 * (fa + fb + fc + fd);
        centerInside = center > c;
      }
      switch (code) {
        case 1: case 14: link(e3(), e0()); break;
        case 2: case 13: link(e0(), e1()); break;
        case 3: case 12: link(e3(), e1()); break;
        case 4: case 11: link(e1(), e2()); break;
        case 6: case 9: link(e0(), e2()); break;
        case 7: case 8: link(e3(), e2()); break;
        case 5:
          if (centerInside) { link(e0(), e1()); link(e2(), e3()); } else { link(e3(), e0()); link(e1(), e2()); }
          break;
        case 10:
          if (centerInside) { link(e3(), e0()); link(e1(), e2()); } else { link(e0(), e1()); link(e2(), e3()); }
          break;
      }
    }
    const loops = [], seen = new Set();
    for (const start of links.keys()) {
      if (seen.has(start)) continue;
      const loop = [];
      let prev = -1, cur = start, closed = false;
      while (true) {
        seen.add(cur); loop.push(points.get(cur));
        const next = links.get(cur).find(v => v !== prev && !seen.has(v));
        if (next === undefined) { closed = links.get(cur).includes(start) && loop.length > 2; break; }
        prev = cur; cur = next;
      }
      loop.closed = closed;
      loops.push(loop);
    }
    return loops;
  }

  // Negative regions of W: 8-connected components of nodes with W < 0, with their minima.
  function negativeRegions(values, n) {
    const label = new Int32Array(n * n).fill(-1), regions = [];
    for (let s = 0; s < n * n; s++) {
      if (!(values[s] < 0) || label[s] >= 0) continue;
      const id = regions.length, stack = [s], nodes = [];
      let min = values[s];
      label[s] = id;
      while (stack.length) {
        const v = stack.pop(), i = v % n, j = (v - i) / n;
        nodes.push(v); if (values[v] < min) min = values[v];
        for (let dj = -1; dj <= 1; dj++) for (let di = -1; di <= 1; di++) {
          const a = i + di, b = j + dj;
          if (a < 0 || b < 0 || a >= n || b >= n) continue;
          const u = a + n * b;
          if (values[u] < 0 && label[u] < 0) { label[u] = id; stack.push(u); }
        }
      }
      regions.push({ min, nodes, size: nodes.length });
    }
    return { regions, label };
  }

  // The level sets of both maps, in data coordinates. The zero contour of W is drawn only around
  // negative regions whose minimum is below -0.001, so that truncation ripples draw nothing.
  function mapContours(w, q, grid) {
    const n = grid.n, coords = grid.coords, minusW = w.map(v => -v);
    const { regions, label } = negativeRegions(w, n);
    const kept = regions.map(r => r.min < NEGATIVE_BELOW);
    const zeroField = new Float64Array(n * n);
    for (let s = 0; s < n * n; s++) zeroField[s] = label[s] >= 0 && kept[label[s]] ? -w[s] : -Math.abs(w[s]) - 1e-300;
    return {
      wPositive: W_LEVELS.map(c => levelLoops(w, n, coords, c)),
      wNegative: W_LEVELS.map(c => levelLoops(minusW, n, coords, c)),
      wZero: levelLoops(zeroField, n, coords, 0),
      qPositive: Q_LEVELS.map(c => levelLoops(q, n, coords, c)),
      negativeRegions: regions.map(r => ({ min: r.min, size: r.size, drawn: r.min < NEGATIVE_BELOW }))
    };
  }

  // ---------------------------------------------------------------------------
  // Formatting (lab readouts to three decimals; negatives with U+2212, never "−0.000")
  // ---------------------------------------------------------------------------

  function formatFixed(value, digits) {
    if (!Number.isFinite(value)) return '—';
    const s = Math.abs(value).toFixed(digits);
    if (Number(s) === 0) return s;
    return value < 0 ? MINUS + s : s;
  }

  // Definitions before the cutoff, in the module's notation. The view renders these with
  // ctx.tex, the same strict KaTeX path used by card strings. State construction is unchanged.
  const STATE_DEFINITIONS = Object.freeze({
    vacuum: Object.freeze({ title: 'Vacuum', tex: String.raw`|\psi\rangle=|0\rangle,\qquad\hat a|0\rangle=0` }),
    coherent: Object.freeze({ title: 'Coherent state', tex: String.raw`|\alpha\rangle=e^{-|\alpha|^2/2}\sum_{n=0}^{\infty}\frac{\alpha^n}{\sqrt{n!}}|n\rangle` }),
    squeezed: Object.freeze({ title: 'Squeezed vacuum', tex: String.raw`|\psi\rangle=\frac{1}{\sqrt{\cosh gt}}\sum_{m=0}^{\infty}\frac{(-\tanh gt)^m\sqrt{(2m)!}}{2^m m!}|2m\rangle` }),
    fock: Object.freeze({ title: 'Number state', tex: String.raw`|\psi\rangle=|n\rangle,\qquad\hat a^\dagger\hat a|n\rangle=n|n\rangle` }),
    thermal: Object.freeze({ title: 'Thermal state', tex: String.raw`\hat\rho=\sum_{n=0}^{\infty}\frac{\bar n^n}{(1+\bar n)^{n+1}}|n\rangle\langle n|` }),
    cat: Object.freeze({ title: 'Even cat', tex: String.raw`\begin{gathered}|\psi\rangle=\mathcal N(|\alpha\rangle+|{-\alpha}\rangle),\\ \mathcal N=[2(1+e^{-2|\alpha|^2})]^{-1/2}\end{gathered}` }),
    mixture: Object.freeze({ title: 'Mixture of coherent states', tex: String.raw`\hat\rho=\frac12\bigl(|\alpha\rangle\langle\alpha|+|{-\alpha}\rangle\langle{-\alpha}|\bigr)` })
  });

  // Match the SDK's four-significant-digit control labels, with U+2212 for negative values.
  function parameterText(value) {
    if (value === 0) return '0';
    const rounded = Number(value.toPrecision(4)), magnitude = Math.abs(rounded);
    const text = magnitude < 1e-3 || magnitude >= 1e5 ? rounded.toExponential().replace('e+', 'e') : String(rounded);
    return text.replace(/-/g, MINUS);
  }

  function stateDefinition(params = {}) {
    const p = parameters(params);
    const family = p.state === 'cat' && p['cat-mix'] === 'mixture' ? 'mixture' : p.state;
    let values = 'No adjustable state parameter.';
    let cutoff = 'The maps keep number states through n = 30 and renormalize.';
    if (['coherent', 'cat', 'mixture'].includes(family)) {
      values = `α = ${parameterText(p['alpha-re'])} ${p['alpha-im'] < 0 ? MINUS : '+'} ${parameterText(Math.abs(p['alpha-im']))}i`;
      if (family === 'cat') {
        const normalization = 1 / Math.sqrt(2 * (1 + Math.exp(-2 * (p['alpha-re'] ** 2 + p['alpha-im'] ** 2))));
        values += `; 𝒩 ≈ ${normalization.toFixed(6)}`;
        cutoff += ' 𝒩 normalizes the cat before the cutoff.';
      } else if (family === 'mixture') {
        cutoff = 'The maps keep number states through n = 30 and normalize each coherent state before mixing.';
      }
    } else if (family === 'squeezed') values = `gt = ${parameterText(p.gt)}`;
    else if (family === 'fock') values = `n = ${parameterText(p['fock-n'])}`;
    else if (family === 'thermal') values = `n̄ = ${parameterText(p.nbar)}`;
    return { family, ...STATE_DEFINITIONS[family], values, cutoff };
  }

  function readouts(r) {
    return [
      { id: 'w-origin', label: '$W$ at the origin, from the $x$-representation formula', value: formatFixed(r.wOrigin, 3) },
      { id: 'parity', label: '$2/\\pi$ times the parity, from $\\rho_{nn}$', value: formatFixed(r.parity, 3) },
      { id: 'w-min', label: 'Smallest $W$ on the map\'s grid', value: formatFixed(r.wMin, 3) },
      { id: 'w-integral', label: 'Integral of $W$ over the plane', value: formatFixed(r.wIntegral, 3) },
      { id: 'q-integral', label: 'Integral of $Q$ over the plane', value: formatFixed(r.qIntegral, 3) },
      { id: 'purity', label: 'Purity $\\mathrm{Tr}\\,\\hat\\rho^2$', value: formatFixed(r.purity, 3) },
      { id: 'var-x-theta', label: 'Variance of $\\hat X_\\theta$', value: formatFixed(r.variance, 3) },
      { id: 'classical', label: 'Classical ($P\\ge0$)?', value: r.classical ? 'yes' : 'no' }
    ];
  }

  // Each sentence is true of the displayed state.
  function notes(r) {
    const parts = [];
    if (r.wMin < NEGATIVE_BELOW) parts.push(NOTES.negative);
    else if (!r.classical) parts.push(NOTES.hidden);
    return parts;
  }

  // ---------------------------------------------------------------------------
  // Plot data
  // ---------------------------------------------------------------------------

  // Bars of rho_nn for n = 0..20 as closed outlines separated by breaks (an area series).
  function bars(rho) {
    const out = [];
    for (let n = 0; n < BARS; n++) {
      if (n) out.push([NaN, NaN]);
      const v = Math.max(0, rho.re[n * DIM + n]);
      out.push([n - BAR_HALF_WIDTH, 0], [n - BAR_HALF_WIDTH, v], [n + BAR_HALF_WIDTH, v], [n + BAR_HALF_WIDTH, 0]);
    }
    return out;
  }
  // The axis of X_theta through the origin, to the edges of the frame.
  function quadratureAxis(theta) {
    const c = Math.cos(theta), s = Math.sin(theta), L = MAP.half / Math.max(Math.abs(c), Math.abs(s));
    return { from: [-L * c, -L * s], to: [L * c, L * s], direction: [c, s] };
  }

  // ---------------------------------------------------------------------------
  // One update. Everything that depends on the state is computed once per state and cached in
  // `stateData`; moving theta recomputes only the marginal and the axis.
  // ---------------------------------------------------------------------------

  function stateData(p) {
    const { rho, discarded, pure } = densityMatrix(p);
    const map = getMapGrid(), integration = getIntegrationGrid();
    const onMap = gridFunctions(rho, map), onIntegration = gridFunctions(rho, integration);
    let wMin = Infinity;
    for (const v of onMap.w) if (v < wMin) wMin = v;
    const origin = originIntegral(rho);
    const plotTerms = marginalTerms(rho, getPlotLine()), lineTerms = marginalTerms(rho, getLine());
    const numbers = new Float64Array(BARS);
    for (let n = 0; n < BARS; n++) numbers[n] = rho.re[n * DIM + n];
    return {
      key: stateKey(p), rho, discarded, pure, trace: trace(rho),
      map: { w: onMap.w, q: onMap.q },
      wMin, wIntegral: trapezoid2(onIntegration.w, integration), qIntegral: trapezoid2(onIntegration.q, integration),
      wOrigin: origin.value, wOriginImaginary: origin.imaginary, parity: parityValue(rho), purity: purityValue(rho),
      classical: isClassical(p), contours: mapContours(onMap.w, onMap.q, map),
      numbers, bars: bars(rho), plotTerms, lineTerms
    };
  }

  const VACUUM_MARGINAL = (() => {
    const line = makeLine(PLOT);
    return Object.freeze(Array.from(line.xs, (x, i) => Object.freeze([x, line.psi[i] * line.psi[i]])));
  })();

  function compute(params = {}, previous = null) {
    const p = parameters(params);
    const key = stateKey(p);
    const st = previous && previous.stateData && previous.stateData.key === key ? previous.stateData : stateData(p);
    const plotLine = getPlotLine(), line = getLine();
    const curve = marginalValues(st.plotTerms, p.theta);
    const onLine = marginalValues(st.lineTerms, p.theta);
    const mom = moments(onLine, line);
    const result = {
      params: p, stateData: st,
      wOrigin: st.wOrigin, parity: st.parity, wMin: st.wMin, wIntegral: st.wIntegral, qIntegral: st.qIntegral,
      purity: st.purity, classical: st.classical, discarded: st.discarded,
      mean: mom.mean, variance: mom.variance, marginalNorm: mom.norm,
      marginalLine: onLine,
      plots: {
        numbers: st.bars,
        marginal: Array.from(plotLine.xs, (x, i) => [x, curve[i]]),
        vacuumMarginal: VACUUM_MARGINAL,
        maps: {
          grid: getMapGrid().coords, w: st.map.w, q: st.map.q, contours: st.contours,
          axis: quadratureAxis(p.theta), vacuumRadius: VACUUM_RADIUS
        },
        mapDomain: MAP_AXIS, numbersDomain: { x: NUMBERS_X, y: NUMBERS_Y }, marginalDomain: { x: MARGINAL_X, y: MARGINAL_Y }
      }
    };
    result.readouts = readouts(result);
    result.notes = notes(result);
    result.note = result.notes.join(' ');
    result.definition = stateDefinition(p);
    return result;
  }

  return {
    N, DIM, SIZE, MAP, INTEGRATION, LINE, PLOT, BARS, LEVELS, W_SCALE, Q_SCALE, W_LEVELS, Q_LEVELS,
    NEGATIVE_BELOW, PAD, VACUUM_RADIUS, MAP_AXIS, NUMBERS_X, NUMBERS_Y, MARGINAL_X, MARGINAL_Y, BAR_HALF_WIDTH,
    STATES, CAT_MIX, RANGES, DEFAULTS, NOTES, OFFSET, TABLE_SIZE, TAIL,
    parameters, stateKey, radialDisplacement, radialOverlap, displacementElement, wavefunctions,
    coherentAmplitudes, squeezedAmplitudes, densityMatrix, isClassical,
    gridFunctions, wignerAt, qAt, trapezoid2, marginalTerms, marginalValues, moments,
    originIntegral, parityValue, purityValue, trace, levelLoops, negativeRegions, mapContours,
    makeGrid, getMapGrid, getIntegrationGrid, getLine, getPlotLine,
    formatFixed, readouts, notes, bars, quadratureAxis, stateData, compute,
    stateDefinition
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // Roles (plan section 7 and the shared contract of plan/figures-m9.md): positive map values
  // plot-input with solid outlines, negative values plot-warning with dashed outlines (3 2), each
  // of the eight levels filled at opacity 0.2 so that the fills accumulate; the zero contour of W
  // in the text color, dashed (4 3); the vacuum's disk of radius 1/2 plot-reference, thin solid;
  // the axis of X_theta plot-accent, long dashes (12 5), 1.5 px; the state's number distribution
  // and quadrature distribution primary and solid; the vacuum's distribution reference, dotted.
  // The engine has no filled contour plot, so the two maps are this view's own SVG, drawn in CSS
  // pixels at the measured width (text stays 12 px), with the level sets from the model.
  const SVG_NS = 'http://www.w3.org/2000/svg';
  const MINUS = '−';
  const DOTTED = '2 3';
  const LONG_DASHES = '12 5';
  const NEGATIVE_DASHES = '3 2';
  const ZERO_DASHES = '4 3';
  const PAINT = Object.freeze({
    input: 'var(--plot-input)', warning: 'var(--plot-warning)', text: 'var(--text)',
    reference: 'var(--plot-reference)', accent: 'var(--plot-accent)', muted: 'var(--muted)'
  });
  const FILL_OPACITY = 0.2;
  const TICKS = [-2, -1, 0, 1, 2];
  const DEFAULT_WIDTH = 320, MIN_WIDTH = 240, MAX_WIDTH = 460;
  const MAP_TITLES = { w: 'Wigner function W(x, y)', q: 'Q function Q(x, y)' };
  // The keys below the frames (plan section 7, outputs 1 and 2), each entry with its swatches.
  const KEYS = {
    w: [
      ['scale', ['negative', 'positive'], 'W: −2/π (dashed outlines) … 0 … 2/π (solid outlines)'],
      ['zero', ['zero'], 'W = 0 around each region below −0.001 (dashed line)'],
      ['axis', ['axis'], 'axis of the quadrature at angle θ (long dashes)'],
      ['vacuum', ['vacuum'], 'vacuum disk, radius ½ (thin circle)']
    ],
    q: [
      ['scale', ['positive'], 'Q: 0 … 1/π (solid outlines)'],
      ['vacuum', ['vacuum'], 'vacuum disk, radius ½ (thin circle)']
    ]
  };
  const SWATCH = {
    positive: `<rect x="1" y="2" width="16" height="8" fill="${PAINT.input}" fill-opacity="0.45" stroke="${PAINT.input}" stroke-width="1"/>`,
    negative: `<rect x="1" y="2" width="16" height="8" fill="${PAINT.warning}" fill-opacity="0.45" stroke="${PAINT.warning}" stroke-width="1" stroke-dasharray="${NEGATIVE_DASHES}"/>`,
    zero: `<path d="M1 6H17" fill="none" stroke="${PAINT.text}" stroke-width="1" stroke-dasharray="${ZERO_DASHES}"/>`,
    axis: `<path d="M1 6H17" fill="none" stroke="${PAINT.accent}" stroke-width="1.5" stroke-dasharray="8 3"/>`,
    vacuum: `<circle cx="9" cy="6" r="4.5" fill="none" stroke="${PAINT.reference}" stroke-width="1.2"/>`
  };
  // Two cells per row when the plots area is at least about 620 px wide, one otherwise.
  const CELL_FLEX = '1 1 max(300px, calc(50% - 9px))';

  const fmt = v => String(Math.round(v * 10) / 10);
  const tick = v => (v < 0 ? MINUS + String(-v) : String(v));

  // The map's frame in CSS pixels for a measured width: a square plot area with room for ticks.
  function mapLayout(width) {
    const w = Math.max(MIN_WIDTH, Math.min(MAX_WIDTH, Math.round(Number(width) || DEFAULT_WIDTH)));
    const left = 44, right = 14, top = 10, side = w - left - right;
    return { width: w, height: top + side + 46, left, right, top, side, bottom: top + side };
  }

  // The static part of a map: frame, grid, filled levels, zero contour and vacuum disk.
  function mapLevels(kind, maps, L, uid) {
    const [lo, hi] = maps.domain, span = hi - lo;
    const X = x => L.left + (x - lo) / span * L.side, Y = y => L.top + (hi - y) / span * L.side;
    const path = loops => loops.map(loop => 'M' + loop.map(p => fmt(X(p[0])) + ' ' + fmt(Y(p[1]))).join('L') + 'Z').join('');
    const c = maps.contours;
    let s = `<defs><clipPath id="${uid}-clip"><rect x="${L.left}" y="${L.top}" width="${L.side}" height="${L.side}"/></clipPath></defs>`;
    s += '<g class="plot-axis">';
    for (const t of TICKS) {
      const x = fmt(X(t)), y = fmt(Y(t));
      s += `<path d="M${x} ${L.top}V${L.bottom}" class="plot-grid" fill="none"/><path d="M${L.left} ${y}H${L.left + L.side}" class="plot-grid" fill="none"/>`;
      s += `<text x="${x}" y="${L.bottom + 18}" text-anchor="middle" style="font-size:12px">${tick(t)}</text>`;
      s += `<text x="${L.left - 8}" y="${fmt(Y(t) + 4)}" text-anchor="end" style="font-size:12px">${tick(t)}</text>`;
    }
    s += `<text x="${fmt(L.left + L.side / 2)}" y="${L.bottom + 38}" text-anchor="middle" font-style="italic" style="font-size:13px">x</text>`;
    s += `<text x="12" y="${fmt(L.top + L.side / 2 + 4)}" text-anchor="middle" font-style="italic" style="font-size:13px">y</text>`;
    s += '</g>';
    s += `<g clip-path="url(#${uid}-clip)" data-layer="levels">`;
    const positive = kind === 'w' ? c.wPositive : c.qPositive;
    positive.forEach((loops, k) => {
      if (loops.length) s += `<path data-level="${k + 1}" data-sign="positive" d="${path(loops)}" fill="${PAINT.input}" fill-opacity="${FILL_OPACITY}" fill-rule="evenodd" stroke="${PAINT.input}" stroke-width="0.8"/>`;
    });
    if (kind === 'w') {
      c.wNegative.forEach((loops, k) => {
        if (loops.length) s += `<path data-level="${k + 1}" data-sign="negative" d="${path(loops)}" fill="${PAINT.warning}" fill-opacity="${FILL_OPACITY}" fill-rule="evenodd" stroke="${PAINT.warning}" stroke-width="0.8" stroke-dasharray="${NEGATIVE_DASHES}"/>`;
      });
      if (c.wZero.length) s += `<path data-layer="zero" d="${path(c.wZero)}" fill="none" stroke="${PAINT.text}" stroke-width="1" stroke-dasharray="${ZERO_DASHES}"/>`;
    }
    s += '</g>';
    s += `<circle data-layer="vacuum" cx="${fmt(X(0))}" cy="${fmt(Y(0))}" r="${fmt(maps.vacuumRadius / span * L.side)}" fill="none" stroke="${PAINT.reference}" stroke-width="1.2"/>`;
    s += `<rect x="${L.left}" y="${L.top}" width="${L.side}" height="${L.side}" fill="none" stroke="${PAINT.muted}" stroke-width="1"/>`;
    return s;
  }

  // The axis of X_theta on the W map, labeled near its positive end, inside the frame.
  function axisMarkup(maps, L) {
    const [lo, hi] = maps.domain, span = hi - lo;
    const X = x => L.left + (x - lo) / span * L.side, Y = y => L.top + (hi - y) / span * L.side;
    const a = maps.axis, [cx, cy] = a.direction;
    let s = `<path data-layer="axis" d="M${fmt(X(a.from[0]))} ${fmt(Y(a.from[1]))}L${fmt(X(a.to[0]))} ${fmt(Y(a.to[1]))}" fill="none" stroke="${PAINT.accent}" stroke-width="1.5" stroke-dasharray="${LONG_DASHES}"/>`;
    // 70 percent of the way to the frame, 14 px to the left of the direction of the axis.
    const t = 0.7, px = X(t * a.to[0]) - 14 * cy, py = Y(t * a.to[1]) - 14 * cx;
    const x = Math.min(L.left + L.side - 40, Math.max(L.left + 40, px)), y = Math.min(L.bottom - 8, Math.max(L.top + 16, py));
    s += `<text data-layer="axis-label" x="${fmt(x)}" y="${fmt(y)}" text-anchor="middle" fill="${PAINT.accent}" style="font-size:13px"><tspan font-style="italic">X</tspan><tspan dy="4" style="font-size:12px">θ</tspan><tspan dy="-4"> axis</tspan></text>`;
    return s;
  }

  StudyLab.register('phase-space-gallery', function mount(root, ctx) {
    const model = ctx.model;
    const doc = root.ownerDocument || document;
    const make = (tag, parent, className) => {
      const e = doc.createElement(tag);
      if (className) e.className = className;
      if (parent) parent.appendChild(e);
      return e;
    };

    // This stays above the maps even when the model card is collapsed or the plots stack.
    // Card notes have no conditional/value-substitution mechanism; use the SDK's math renderer.
    const definition = make('section', root, 'lab-state-definition');
    Object.assign(definition.style, { padding: '16px 20px', minWidth: '0', fontSize: '14px' });
    definition.setAttribute('aria-label', 'Selected state definition');
    definition.setAttribute('aria-live', 'polite');
    const stateTitle = make('strong', definition);
    const stateEquation = make('div', definition);
    Object.assign(stateEquation.style, { maxWidth: '100%', overflowX: 'auto' });
    stateEquation.setAttribute('tabindex', '0');
    stateEquation.setAttribute('role', 'group');
    stateEquation.setAttribute('aria-label', 'Defining equation');
    const stateValues = make('p', definition);
    const stateCutoff = make('p', definition);
    stateCutoff.style.color = PAINT.muted;
    let definitionKey = null;
    const layout = ctx.layout(root);
    ctx.controls.fromCard(layout.controls);

    // Four frames in this DOM order: the W map, the Q map, the distribution of X_theta and the
    // number distribution (plan section 7, layout). On a wide screen they form two columns of
    // equal width, the maps side by side in the first row and the two plots under them; on a
    // narrow screen each frame takes the whole width, in DOM order.
    const grid = make('div', layout.plots);
    Object.assign(grid.style, { display: 'flex', flexWrap: 'wrap', gap: '0 16px', alignItems: 'flex-start' });
    const cell = () => {
      const c = make('div', grid);
      Object.assign(c.style, { flex: CELL_FLEX, minWidth: '0' });
      return c;
    };
    const cells = [cell(), cell(), cell(), cell()];

    let serial = 0;
    function mapFigure(parent, kind) {
      const figure = make('figure', parent, 'study-plot');
      const caption = make('figcaption', figure, 'plot-title');
      caption.textContent = MAP_TITLES[kind];
      const svg = doc.createElementNS(SVG_NS, 'svg');
      figure.appendChild(svg);
      svg.setAttribute('role', 'img');
      svg.setAttribute('aria-label', MAP_TITLES[kind] + ' on a fixed square from −2.5 to 2.5');
      svg.setAttribute('data-output', kind + '-map');
      if (svg.style) { svg.style.width = '100%'; svg.style.height = 'auto'; svg.style.display = 'block'; }
      const key = make('div', figure, 'plot-legend');
      key.innerHTML = KEYS[kind].map(([id, swatches, text]) =>
        `<span class="legend-item" data-key="${id}">${swatches.map(sw => `<svg width="18" height="12" viewBox="0 0 18 12" aria-hidden="true">${SWATCH[sw]}</svg>`).join('')}<span>${text}</span></span>`).join('');
      const uid = `${ctx.id}-${kind}-map-${++serial}`;
      const map = { kind, figure, svg, key, uid, layout: null, staticKey: '', staticMarkup: '', draws: 0, markup: '' };
      map.measure = () => {
        const box = figure.getBoundingClientRect ? figure.getBoundingClientRect() : null;
        return box && box.width ? box.width : DEFAULT_WIDTH;
      };
      return map;
    }
    const wMap = mapFigure(cells[0], 'w');
    const qMap = mapFigure(cells[1], 'q');
    const marginal = ctx.plot(cells[2], {
      title: 'Distribution of the quadrature at angle θ',
      x: { label: 'x, eigenvalue of the quadrature', domain: model.MARGINAL_X.slice() },
      y: { label: 'probability density', domain: model.MARGINAL_Y.slice() },
      legend: true
    });
    const numbers = ctx.plot(cells[3], {
      title: 'Number distribution',
      x: { label: 'number of quanta n', domain: model.NUMBERS_X.slice() },
      y: { label: 'ρₙₙ', domain: model.NUMBERS_Y.slice() },
      legend: true
    });
    for (const [chart, id] of [[marginal, 'marginal'], [numbers, 'numbers']])
      if (chart.svg && chart.svg.setAttribute) chart.svg.setAttribute('data-output', id);

    // A map redraws its levels only when the state or its width changes; the W map's axis follows theta.
    function drawMap(map, r) {
      const L = mapLayout(map.measure()), maps = { ...r.plots.maps, domain: r.plots.mapDomain };
      const staticKey = r.stateData.key + '|' + L.width;
      if (staticKey !== map.staticKey) {
        map.staticMarkup = mapLevels(map.kind, maps, L, map.uid);
        map.staticKey = staticKey;
      }
      const markup = map.staticMarkup + (map.kind === 'w' ? axisMarkup(maps, L) : '');
      if (markup === map.markup) return;
      map.layout = L;
      map.svg.setAttribute('viewBox', `0 0 ${L.width} ${L.height}`);
      map.svg.setAttribute('width', String(L.width));
      map.svg.setAttribute('height', String(L.height));
      map.svg.innerHTML = markup;
      map.markup = markup;
      map.draws++;
    }

    let destroyed = false, last = null, drawnState = null;
    function draw() {
      if (destroyed) return;
      const r = model.compute(ctx.state.all(), last);
      last = r;
      const nextDefinitionKey = model.stateKey(r.params);
      if (nextDefinitionKey !== definitionKey) {
        stateTitle.textContent = 'Selected state: ' + r.definition.title;
        stateEquation.innerHTML = ctx.tex(r.definition.tex, { display: true });
        stateValues.textContent = r.definition.values;
        stateCutoff.textContent = r.definition.cutoff;
        definition.setAttribute('data-state-family', r.definition.family);
        definitionKey = nextDefinitionKey;
      }
      drawMap(wMap, r);
      drawMap(qMap, r);
      marginal.update([
        { id: 'vacuum', label: 'vacuum (dotted)', role: 'reference', kind: 'line', width: 1.5, dash: DOTTED, points: r.plots.vacuumMarginal },
        { id: 'distribution', label: 'distribution at angle θ (solid)', role: 'primary', kind: 'line', width: 2, points: r.plots.marginal }
      ]);
      if (r.stateData !== drawnState) {
        numbers.update([
          { id: 'populations', label: 'probability of n quanta (bars)', role: 'primary', kind: 'area', width: 1, points: r.plots.numbers }
        ]);
        drawnState = r.stateData;
      }
      ctx.readouts(layout.readouts, r.readouts);
      ctx.notes(layout.notes, r.note);
    }

    // The maps follow their measured width (CSS pixels), as the engine's plots do.
    const observers = [];
    if (typeof ResizeObserver === 'function') {
      for (const map of [wMap, qMap]) {
        const observer = new ResizeObserver(() => { if (!destroyed && last) drawMap(map, last); });
        observer.observe(map.figure);
        observers.push(observer);
      }
    }

    // Every change redraws at once (the browser delivers slider input at most once per frame).
    const unsubscribe = ctx.state.onChange(draw);
    draw();
    return {
      destroy() {
        destroyed = true;
        unsubscribe();
        for (const o of observers) o.disconnect();
        last = null; drawnState = null;
      },
      // For the checks: the two maps' records.
      maps: { w: wMap, q: qMap }
    };
  });
})();

}).call(window);
