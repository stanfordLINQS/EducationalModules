/* bandpass-filter: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['bandpass-filter'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // The band-pass filter of coupled resonators: N nodes in a row between two lines, each node joined to the
  // ground by a parallel resonator Lp Cp and each pair of neighbors by a series resonator Ls Cs, in the course's
  // sign: a signal varies as e^{-i omega t}, so a capacitor has Y_C = -i omega C (impedance i/(omega C)) and an
  // inductor Y_L = i/(omega L) (impedance -i omega L).
  //
  //   Y_s = (-i omega Ls + i/(omega Cs))^{-1},   Y_p = -i omega Cp + i/(omega Lp)
  //   Y: Y_p on every diagonal entry; for n = 1..N-1, +Y_s on entries (n, n) and (n+1, n+1), -Y_s on (n, n+1)
  //      and (n+1, n), as the example stamps it
  //   Y_0 = diag(1/Z0, 0, ..., 0, 1/Z0): the two lines at the ports, nodes 1 and N
  //   Z_tot = (Y + Y_0)^{-1}, column by column by Gaussian elimination with partial pivoting
  //   S_11 = (2/Z0) (Z_tot)[1, 1] - 1,   S_21 = (2/Z0) (Z_tot)[N, 1], the entries in row N and column 1
  //   V = (2/Z0) Z_tot e_j for a wave of unit amplitude sent in at port j, node 1 (left) or node N (right)
  //
  // The chain: X_s = omega Ls - 1/(omega Cs), B_p = omega Cp - 1/(omega Lp), cos k = 1 - X_s B_p/2. The pass
  // bands are the intervals with 0 <= X_s B_p <= 4. Their edges are found in closed form: X_s = 0 at
  // omega_s = 1/sqrt(Ls Cs), B_p = 0 at omega_p = 1/sqrt(Lp Cp), and X_s B_p = 4 at the two positive roots of
  // the quadratic in omega^2, Ls Cp omega^4 - (4 + Ls/Lp + Cp/Cs) omega^2 + 1/(Lp Cs) = 0. The product tends
  // to +infinity at 0 and at infinity and is negative only between omega_s and omega_p, so the bands are
  // [lower root, min(omega_s, omega_p)] and [max(omega_s, omega_p), upper root]; where omega_s = omega_p (to
  // 1e-9 relative) the product touches zero without changing sign and the two bands are one. Outside a band
  // cosh(alpha) = |cos k| and the wave shrinks by e^{-alpha} per cell.
  //
  // At the series short, omega within 1e-9 relative of omega_s, Y_s is infinite and every node carries one
  // voltage: the model uses the limit V_n = 2/(2 + N Z0 Y_p) for every n, S_21 = V_N and S_11 = V_1 - 1.
  //
  // Pure arithmetic: no DOM, no storage, no randomness. No NaN or infinite value reaches a readout.

  // ---------------------------------------------------------------------------
  // Constants: the fixed elements, the frames, the samples and the controls
  // ---------------------------------------------------------------------------

  const CS_FF = 80;                                    // fF, the series capacitor
  const LP_NH = 1;                                     // nH, the parallel inductor
  const Z0_OHM = 50;                                   // ohm, the two lines
  const F_FRAME_GHZ = [3, 9];                          // the frequency axis of the first plot
  const S21_FRAME_DB = [-100, 0];                      // the transmission axis
  const UNIFORM_SAMPLES = 3001;                        // evenly spaced frequencies over the frame
  const EDGE_WINDOW_MHZ = 50;                          // the adaptive samples lie within this of each edge
  const EDGE_SAMPLES = 160;                            // adaptive samples on each side of an edge
  const EDGE_POWER = 2;                                // offsets EDGE_WINDOW (m/EDGE_SAMPLES)^EDGE_POWER
  const PEAK_ITERATIONS = 40;                          // golden-section steps that refine each sampled maximum
  const VMAG_FRAME = [1e-6, 1e2];                      // |V_n|, a logarithmic axis
  const VPHASE_FRAME = [-1, 1];                        // arg V_n / pi
  const S11_FLOOR = 1e-20;                             // |S_11|^2 below this prints as below the floor in dB
  const SHORT_TOL = 1e-9;                              // relative distance from omega_s treated as the series short
  const DOUBLE_ROOT_TOL = 1e-9;                        // relative difference of omega_s and omega_p treated as equal
  const GRID_TOL = 1e-9;                               // a knob value off its step grid by more than this times the step is refused
  const FRAME_TOL_DB = 1e-9;                           // rounding above 0 dB is not an excursion
  const F_RANGE_GHZ = [3, 9];
  const F_STEP_GHZ = 0.001;
  const F_DEFAULT_GHZ = 5.6;
  const N_RANGE = [3, 16];
  const N_STEP = 1;
  const N_DEFAULT = 6;
  const LS_RANGE_NH = [5, 15];
  const LS_STEP_NH = 0.05;
  const LS_DEFAULT_NH = 10;
  const CP_RANGE_FF = [400, 1600];
  const CP_STEP_FF = 5;
  const CP_DEFAULT_FF = 800;
  const INPUTS = ['left', 'right'];
  const INPUT_DEFAULT = 'left';
  const S_DECIMALS = 3;                                // transmission and reflection in dB
  const COSK_DECIMALS = 4;
  const CELL_DECIMALS = 4;                             // e^{-alpha} and k/pi
  const BAND_DECIMALS = 4;                             // the pass bands in GHz
  const EDGE_LABEL_DECIMALS = 3;                       // the edge labels of the first plot, GHz
  for (const list of [F_FRAME_GHZ, S21_FRAME_DB, VMAG_FRAME, VPHASE_FRAME, F_RANGE_GHZ, N_RANGE, LS_RANGE_NH, CP_RANGE_FF, INPUTS]) Object.freeze(list);

  const MINUS = '−';
  const NBSP = '\u00a0';                               // keeps a number and its unit on one line
  const GHZ = 1e9, NH = 1e-9, FF = 1e-15, MHZ = 1e6;
  const CS = CS_FF * FF, LP = LP_NH * NH, Z0 = Z0_OHM;
  const IDS = Object.freeze(['f', 'input', 'N', 'Ls', 'Cp']);
  const DEFAULTS = Object.freeze({ f: F_DEFAULT_GHZ, input: INPUT_DEFAULT, N: N_DEFAULT, Ls: LS_DEFAULT_NH, Cp: CP_DEFAULT_FF });
  // Each knob's grid: the index k of a value and the value of an index, k/1000 GHz, k, k/20 nH and 5 k fF, so
  // that a value on the grid is the double nearest its decimal
  const KNOBS = Object.freeze({
    f: Object.freeze({ range: F_RANGE_GHZ, step: F_STEP_GHZ, index: v => Math.round(v * 1000), value: k => k / 1000 }),
    N: Object.freeze({ range: N_RANGE, step: N_STEP, index: v => Math.round(v), value: k => k }),
    Ls: Object.freeze({ range: LS_RANGE_NH, step: LS_STEP_NH, index: v => Math.round(v * 20), value: k => k / 20 }),
    Cp: Object.freeze({ range: CP_RANGE_FF, step: CP_STEP_FF, index: v => Math.round(v / 5), value: k => 5 * k })
  });

  const READOUTS = Object.freeze([
    ['r-s21', 'Transmission'],
    ['r-s11', 'Reflection'],
    ['r-cosk', "Chain's cos k"],
    ['r-cell', 'Per-cell factor'],
    ['r-bands', 'Pass bands']
  ]);
  const READOUT_IDS = Object.freeze(READOUTS.map(r => r[0]));
  const READOUT_LABELS = Object.freeze(Object.fromEntries(READOUTS));

  // ---------------------------------------------------------------------------
  // Complex arithmetic on [re, im]
  // ---------------------------------------------------------------------------

  const cadd = (a, b) => [a[0] + b[0], a[1] + b[1]];
  const csub = (a, b) => [a[0] - b[0], a[1] - b[1]];
  const cmul = (a, b) => [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]];
  const cscale = (a, s) => [a[0] * s, a[1] * s];
  const cabs = a => Math.hypot(a[0], a[1]);
  function cinv(b) {
    // Smith's algorithm for 1/b
    if (Math.abs(b[0]) >= Math.abs(b[1])) {
      const r = b[1] / b[0], d = b[0] + b[1] * r;
      return [1 / d, -r / d];
    }
    const r = b[0] / b[1], d = b[0] * r + b[1];
    return [r / d, -1 / d];
  }
  const cdiv = (a, b) => cmul(a, cinv(b));

  // ---------------------------------------------------------------------------
  // The elements, the branches and the matrix
  // ---------------------------------------------------------------------------

  // Element laws at the angular frequency w (rad/s), in siemens and ohms
  const capacitorAdmittance = (w, C) => [0, -w * C];   // Y_C = -i w C
  const inductorAdmittance = (w, L) => [0, 1 / (w * L)];  // Y_L = i/(w L)
  const capacitorImpedance = (w, C) => [0, 1 / (w * C)];  // Z_C = i/(w C)
  const inductorImpedance = (w, L) => [0, -w * L];     // Z_L = -i w L
  // The diagonal of Y_0: 1/Z0 at the two ports, nodes 1 and N, zero elsewhere
  function lineAdmittances(N) {
    const y = new Float64Array(N);
    y[0] = 1 / Z0; y[N - 1] = 1 / Z0;
    return y;
  }
  // The per-cell factor outside a band, e^{-alpha} with cosh(alpha) = |cos k|
  function perCellFactor(cosk) {
    const c = Math.abs(cosk);
    if (!(c >= 1)) throw new RangeError('the per-cell factor needs |cos k| >= 1');
    return 1 / (c + Math.sqrt((c - 1) * (c + 1)));
  }
  // The parts the assembly is built from; a check may replace any of them to build a mutant
  const PARTS = Object.freeze({ capacitorAdmittance, inductorAdmittance, capacitorImpedance, inductorImpedance, lineAdmittances, perCellFactor });

  // The series and parallel branches: the series pair from the impedances of its two elements, which add, and
  // the parallel pair from their admittances, which add
  function branches(w, s, parts = PARTS) {
    const Zs = cadd(parts.inductorImpedance(w, s.LsH), parts.capacitorImpedance(w, CS));
    const Yp = cadd(parts.capacitorAdmittance(w, s.CpF), parts.inductorAdmittance(w, LP));
    return { Zs, Ys: cinv(Zs), Yp };
  }
  // The N x N admittance matrix of the filter alone, stamped as the example does, as real and imaginary parts
  // in row-major order
  function stampMatrix(N, Ys, Yp) {
    const re = new Float64Array(N * N), im = new Float64Array(N * N);
    for (let n = 0; n < N; n++) {
      re[n * N + n] += Yp[0]; im[n * N + n] += Yp[1];
      if (n > 0) {
        const a = n - 1;
        re[a * N + a] += Ys[0]; im[a * N + a] += Ys[1];
        re[n * N + n] += Ys[0]; im[n * N + n] += Ys[1];
        re[a * N + n] -= Ys[0]; im[a * N + n] -= Ys[1];
        re[n * N + a] -= Ys[0]; im[n * N + a] -= Ys[1];
      }
    }
    return { N, re, im };
  }
  // Y + Y_0
  function totalMatrix(Y, y0) {
    const re = Float64Array.from(Y.re), im = Float64Array.from(Y.im);
    for (let n = 0; n < Y.N; n++) re[n * Y.N + n] += y0[n];
    return { N: Y.N, re, im };
  }

  // ---------------------------------------------------------------------------
  // Gaussian elimination with partial pivoting
  // ---------------------------------------------------------------------------

  // The factors of A: at step k the row with the largest |entry| in column k (at or below k) is swapped up and
  // the rows below are reduced; the multipliers are kept below the diagonal and the swaps in perm
  function factor(A) {
    const N = A.N, re = Float64Array.from(A.re), im = Float64Array.from(A.im), perm = new Int32Array(N);
    for (let k = 0; k < N; k++) {
      let p = k, best = Math.hypot(re[k * N + k], im[k * N + k]);
      for (let r = k + 1; r < N; r++) { const v = Math.hypot(re[r * N + k], im[r * N + k]); if (v > best) { best = v; p = r; } }
      perm[k] = p;
      if (best === 0) throw new RangeError('singular matrix');
      if (p !== k) for (let c = 0; c < N; c++) {
        const a = k * N + c, b = p * N + c;
        let t = re[a]; re[a] = re[b]; re[b] = t; t = im[a]; im[a] = im[b]; im[b] = t;
      }
      const piv = cinv([re[k * N + k], im[k * N + k]]);
      for (let r = k + 1; r < N; r++) {
        const er = re[r * N + k], ei = im[r * N + k];
        if (er === 0 && ei === 0) continue;
        const mr = er * piv[0] - ei * piv[1], mi = er * piv[1] + ei * piv[0];
        re[r * N + k] = mr; im[r * N + k] = mi;
        for (let c = k + 1; c < N; c++) {
          const ar = re[k * N + c], ai = im[k * N + c];
          if (ar === 0 && ai === 0) continue;
          re[r * N + c] -= mr * ar - mi * ai; im[r * N + c] -= mr * ai + mi * ar;
        }
      }
    }
    return { N, re, im, perm };
  }
  // The solution of A x = e_j from the factors, as [re, im] pairs: the row swaps of the elimination applied in
  // order (the stored multipliers were swapped with their rows), then the two triangular solves
  function solveUnit(F, j) {
    const N = F.N, xr = new Float64Array(N), xi = new Float64Array(N);
    xr[j] = 1;
    for (let k = 0; k < N; k++) {
      const p = F.perm[k];
      if (p !== k) { let t = xr[k]; xr[k] = xr[p]; xr[p] = t; t = xi[k]; xi[k] = xi[p]; xi[p] = t; }
    }
    for (let k = 0; k < N; k++) {
      for (let r = k + 1; r < N; r++) {
        const mr = F.re[r * N + k], mi = F.im[r * N + k];
        if (mr === 0 && mi === 0) continue;
        xr[r] -= mr * xr[k] - mi * xi[k]; xi[r] -= mr * xi[k] + mi * xr[k];
      }
    }
    for (let k = N - 1; k >= 0; k--) {
      let sr = xr[k], si = xi[k];
      for (let c = k + 1; c < N; c++) {
        const ar = F.re[k * N + c], ai = F.im[k * N + c];
        sr -= ar * xr[c] - ai * xi[c]; si -= ar * xi[c] + ai * xr[c];
      }
      const q = cdiv([sr, si], [F.re[k * N + k], F.im[k * N + k]]);
      xr[k] = q[0]; xi[k] = q[1];
    }
    const out = new Array(N);
    for (let n = 0; n < N; n++) out[n] = [xr[n], xi[n]];
    return out;
  }
  // Z_tot = (Y + Y_0)^{-1} in full, column by column, for the checks
  function totalImpedance(w, s, parts = PARTS) {
    const b = branches(w, s, parts), A = totalMatrix(stampMatrix(s.N, b.Ys, b.Yp), parts.lineAdmittances(s.N));
    const F = factor(A), cols = [];
    for (let j = 0; j < s.N; j++) cols.push(solveUnit(F, j));
    return Array.from({ length: s.N }, (_, r) => cols.map(col => col[r]));
  }

  // ---------------------------------------------------------------------------
  // The response at one frequency
  // ---------------------------------------------------------------------------

  const omegaOf = fGHz => 2 * Math.PI * fGHz * GHZ;
  const seriesResonance = s => 1 / Math.sqrt(s.LsH * CS);
  const parallelResonance = s => 1 / Math.sqrt(LP * s.CpF);
  const isSeriesShort = (w, s) => Math.abs(w - seriesResonance(s)) <= SHORT_TOL * seriesResonance(s);

  // S_11, S_21 and the node voltages for a wave of unit amplitude at port j (0 for node 1, N - 1 for node N);
  // voltages are computed only when asked for
  function response(w, s, { port = null, parts = PARTS } = {}) {
    return isSeriesShort(w, s) ? shortResponse(w, s, { port, parts }) : denseResponse(w, s, { port, parts });
  }
  // The series short: every node at V = 2/(2 + N Z0 Y_p), the N parallel branches in parallel with the two lines
  function shortResponse(w, s, { port = null, parts = PARTS } = {}) {
    const N = s.N, Yp = branches(w, s, parts).Yp;
    const v = cdiv([2, 0], cadd([2, 0], cscale(Yp, N * Z0)));
    return { short: true, S11: csub(v, [1, 0]), S21: v.slice(), V: port === null ? null : Array.from({ length: N }, () => v.slice()) };
  }
  // The dense solve of the note before the lab
  function denseResponse(w, s, { port = null, parts = PARTS } = {}) {
    const N = s.N;
    const b = branches(w, s, parts), A = totalMatrix(stampMatrix(N, b.Ys, b.Yp), parts.lineAdmittances(N)), F = factor(A);
    const z1 = solveUnit(F, 0);
    const S11 = csub(cscale(z1[0], 2 / Z0), [1, 0]), S21 = cscale(z1[N - 1], 2 / Z0);
    let V = null;
    if (port !== null) V = (port === 0 ? z1 : solveUnit(F, port)).map(z => cscale(z, 2 / Z0));
    return { short: false, S11, S21, V };
  }

  // ---------------------------------------------------------------------------
  // The chain and its band edges
  // ---------------------------------------------------------------------------

  function chain(w, s, parts = PARTS) {
    const Xs = w * s.LsH - 1 / (w * CS), Bp = w * s.CpF - 1 / (w * LP), cosk = 1 - 0.5 * Xs * Bp;
    const inBand = Math.abs(cosk) <= 1;
    return {
      Xs, Bp, product: Xs * Bp, cosk, inBand,
      kOverPi: inBand ? Math.acos(cosk) / Math.PI : null,
      factor: inBand ? null : parts.perCellFactor(cosk),
      alpha: inBand ? 0 : Math.acosh(Math.abs(cosk))
    };
  }

  // The edges of the infinite chain's pass bands, in rad/s and GHz, and the bands they bound
  function bandEdges(s) {
    const Ls = s.LsH, Cp = s.CpF, ws = seriesResonance(s), wp = parallelResonance(s);
    const a = Ls * Cp, b = 4 + Ls / LP + Cp / CS, c = 1 / (LP * CS);
    const root = Math.sqrt(b * b - 4 * a * c);
    const uHigh = (b + root) / (2 * a), uLow = 2 * c / (b + root);          // the stable pair of roots in omega^2
    const wLow = Math.sqrt(uLow), wHigh = Math.sqrt(uHigh);
    const double = Math.abs(ws - wp) <= DOUBLE_ROOT_TOL * Math.max(ws, wp);
    const wIn = Math.min(ws, wp), wOut = Math.max(ws, wp);
    const mk = (w, kind, side) => ({ w, f: w / (2 * Math.PI) / GHZ, kind, side });
    const all = double
      ? [mk(wLow, 'four', 'lower'), mk(wHigh, 'four', 'upper')]
      : [mk(wLow, 'four', 'lower'), mk(wIn, wIn === ws ? 'series' : 'parallel', 'upper'), mk(wOut, wOut === ws ? 'series' : 'parallel', 'lower'), mk(wHigh, 'four', 'upper')];
    const inRange = f => f >= F_FRAME_GHZ[0] && f <= F_FRAME_GHZ[1];
    const bands = [];
    for (let k = 0; k < all.length; k += 2) bands.push({ lo: all[k].f, hi: all[k + 1].f });
    const shown = bands.filter(B => B.hi >= F_FRAME_GHZ[0] && B.lo <= F_FRAME_GHZ[1])
      .map(B => ({ lo: B.lo, hi: B.hi, below: B.lo < F_FRAME_GHZ[0], above: B.hi > F_FRAME_GHZ[1] }));
    return { ws, wp, wLow, wHigh, double, all, edges: all.filter(e => inRange(e.f)), bands, shown };
  }

  // ---------------------------------------------------------------------------
  // Parameters
  // ---------------------------------------------------------------------------

  // Card values, checked: a value of the wrong type is a TypeError; a value outside its range or off its step
  // grid by more than GRID_TOL of the step, N not an integer and an input other than left or right are
  // RangeErrors. Values on the grid are returned as the decimal k/per of their grid index k.
  function parameters(params) {
    if (params === null || typeof params !== 'object' || Array.isArray(params)) throw new TypeError('parameters must be an object');
    for (const key of Object.keys(params)) if (!Object.hasOwn(DEFAULTS, key)) throw new RangeError(`Unknown parameter ${key}`);
    const p = { ...DEFAULTS, ...params };
    if (typeof p.input !== 'string') throw new TypeError('input must be left or right');
    if (!INPUTS.includes(p.input)) throw new RangeError(`input must be left or right, not ${p.input}`);
    const out = { input: p.input };
    for (const key of ['f', 'N', 'Ls', 'Cp']) {
      const v = p[key], K = KNOBS[key];
      if (typeof v !== 'number' || !Number.isFinite(v)) throw new TypeError(`${key} must be a finite number`);
      if (key === 'N' && !Number.isInteger(v)) throw new RangeError('N must be an integer');
      const tol = GRID_TOL * K.step;
      if (v < K.range[0] - tol || v > K.range[1] + tol) throw new RangeError(`${key} must lie in [${K.range[0]}, ${K.range[1]}]`);
      const k = K.index(v);
      if (Math.abs(v - K.value(k)) > tol) throw new RangeError(`${key} must lie on its grid of steps ${K.step}`);
      out[key] = K.value(k) + 0;
      out[`${key}Index`] = k;
    }
    out.port = out.input === 'left' ? 0 : out.N - 1;
    out.LsH = out.Ls * NH; out.CpF = out.Cp * FF; out.w = omegaOf(out.f);
    return out;
  }
  const curveKey = s => `${s.N}|${s.LsIndex}|${s.CpIndex}`;

  // ---------------------------------------------------------------------------
  // The first plot: samples, the frequency curve and its clipping
  // ---------------------------------------------------------------------------

  // The 3001 evenly spaced frequencies of the frame, f_k = 3 + 6 k/3000 GHz, and around each drawn edge e the
  // frequencies e +- 50 MHz (m/160)^2, m = 0..160, inside the frame, closest at the edge, where the peaks of
  // a long filter are narrowest; sorted, without repeats
  function sampleFrequencies(edges) {
    const [f0, f1] = F_FRAME_GHZ, out = [];
    for (let k = 0; k < UNIFORM_SAMPLES; k++) out.push(f0 + (f1 - f0) * k / (UNIFORM_SAMPLES - 1));
    for (const e of edges) for (let m = 0; m <= EDGE_SAMPLES; m++) {
      const d = EDGE_WINDOW_MHZ * MHZ / GHZ * (m / EDGE_SAMPLES) ** EDGE_POWER;
      for (const f of m === 0 ? [e.f] : [e.f - d, e.f + d]) if (f >= f0 && f <= f1) out.push(f);
    }
    out.sort((a, b) => a - b);
    return out.filter((f, k) => k === 0 || f !== out[k - 1]);
  }
  const dB = z => 10 * Math.log10(z[0] * z[0] + z[1] * z[1]);

  // Polylines of the samples (x_k, y_k) inside [lo, hi]: a line ends where it leaves the frame, at the crossing
  // linear in x and y, and starts again where it comes back
  function clipTrace(xs, ys, lo, hi, tol = 0) {
    const out = [];
    let line = [], prev = null;
    const flush = () => { if (line.length > 1) out.push(line); line = []; };
    const cross = (a, b, edge) => [a[0] + (edge - a[1]) / (b[1] - a[1]) * (b[0] - a[0]), edge];
    const inside = y => y >= lo - tol && y <= hi + tol;
    for (let k = 0; k < xs.length; k++) {
      const cur = [xs[k], Math.max(-1e300, Math.min(1e300, ys[k]))];
      const now = inside(cur[1]);
      if (now) cur[1] = Math.max(lo, Math.min(hi, cur[1]));
      if (prev) {
        const was = inside(prev[1]);
        if (was && !now) { line.push(cross(prev, cur, cur[1] > hi ? hi : lo)); flush(); }
        else if (!was && now) line.push(cross(prev, cur, prev[1] > hi ? hi : lo));
        else if (!was && !now && (prev[1] > hi) !== (cur[1] > hi)) out.push([cross(prev, cur, prev[1] > hi ? hi : lo), cross(prev, cur, cur[1] > hi ? hi : lo)]);
      }
      if (now) line.push(cur);
      prev = cur;
    }
    flush();
    return out;
  }
  // Whether any plotted value lies beyond the bottom or the top of a frame [lo, hi]
  function excursions(values, [lo, hi], tol = 0) {
    let below = false, above = false;
    for (const v of values) { if (v < lo - tol) below = true; if (v > hi + tol) above = true; }
    return Object.freeze({ below, above });
  }
  // The transmission against frequency for N, Ls and Cp; it does not depend on the probe or the input port
  // The largest value of g on [a, b] by golden-section search from the bracket of a sampled maximum
  function refineMaximum(g, a, b, iterations = PEAK_ITERATIONS) {
    const r = (Math.sqrt(5) - 1) / 2;
    let x1 = b - r * (b - a), x2 = a + r * (b - a), g1 = g(x1), g2 = g(x2);
    for (let k = 0; k < iterations; k++) {
      if (g1 >= g2) { b = x2; x2 = x1; g2 = g1; x1 = b - r * (b - a); g1 = g(x1); }
      else { a = x1; x1 = x2; g1 = g2; x2 = a + r * (b - a); g2 = g(x2); }
    }
    return g1 >= g2 ? [x1, g1] : [x2, g2];
  }
  // The transmission against frequency for N, Ls and Cp; it does not depend on the probe or the input port.
  // Every strict local maximum of the samples is refined in its bracket and the refined point added, so a
  // transmission peak narrower than the spacing keeps its height
  function frequencyCurve(s) {
    const B = bandEdges(s), base = sampleFrequencies(B.edges), at = f => dB(response(omegaOf(f), s).S21);
    const db0 = base.map(at), refined = [];
    for (let k = 1; k + 1 < base.length; k++) {
      if (db0[k] > db0[k - 1] && db0[k] >= db0[k + 1]) {
        const [fx, gx] = refineMaximum(at, base[k - 1], base[k + 1]);
        if (gx > db0[k]) refined.push([fx, gx]);
      }
    }
    const pairs = base.map((f, k) => [f, db0[k]]).concat(refined).sort((a, b) => a[0] - b[0]);
    const f = [], values = [];
    for (const [x, y] of pairs) if (!f.length || x !== f[f.length - 1]) { f.push(x); values.push(y); }
    return {
      key: curveKey(s), f, db: values, edges: B, uniform: UNIFORM_SAMPLES, adaptive: base.length - UNIFORM_SAMPLES, refined: refined.map(p => p[0]),
      lines: clipTrace(f, values, S21_FRAME_DB[0], S21_FRAME_DB[1], FRAME_TOL_DB),
      flags: excursions(values, S21_FRAME_DB, FRAME_TOL_DB)
    };
  }

  // ---------------------------------------------------------------------------
  // The second and third plots
  // ---------------------------------------------------------------------------

  // arg V / pi in (-1, 1], never a negative zero
  function phaseOverPi(z) {
    const a = Math.atan2(z[1], z[0]) / Math.PI;
    return a === -1 ? 1 : a + 0;
  }
  // |V_n| on its logarithmic frame: the joined points cut at the frame, and each node a marker, filled inside
  // the frame and open on the edge it passes outside it
  function magnitudePlot(V) {
    const mags = V.map(cabs), lo = Math.log10(VMAG_FRAME[0]), hi = Math.log10(VMAG_FRAME[1]);
    const logs = mags.map(m => (m > 0 ? Math.log10(m) : -Infinity)), nodes = V.map((_, n) => n + 1);
    const markers = mags.map((m, n) => {
      const flag = logs[n] < lo ? 'below' : logs[n] > hi ? 'above' : 'inside';
      return { n: n + 1, value: m, flag, y: flag === 'below' ? VMAG_FRAME[0] : flag === 'above' ? VMAG_FRAME[1] : m };
    });
    return {
      values: mags, markers, flags: excursions(logs, [lo, hi]),
      lines: clipTrace(nodes, logs, lo, hi).map(line => line.map(([x, y]) => [x, 10 ** y]))
    };
  }
  function phasePlot(V) {
    return { values: V.map(phaseOverPi), points: V.map((z, n) => [n + 1, phaseOverPi(z)]) };
  }

  // ---------------------------------------------------------------------------
  // Formats: U+2212 for negatives, never a negative zero; a value of exactly one prints "1"
  // ---------------------------------------------------------------------------

  function formatScientific(value, digits = 3) {
    if (!Number.isFinite(value)) throw new RangeError('formatScientific needs a finite value');
    if (value === 0) return '0';
    if (Math.abs(value) === 1) return value < 0 ? MINUS + '1' : '1';
    const [mantissa, exponent] = Math.abs(value).toExponential(digits - 1).split('e'), p = Number(exponent);
    if (p === 0) return (value < 0 ? MINUS : '') + mantissa;
    return `$${value < 0 ? MINUS : ''}${mantissa}\\times10^{${p < 0 ? MINUS : ''}${Math.abs(p)}}$`;
  }
  function formatSignificant(value, digits = 4) {
    if (!Number.isFinite(value)) throw new RangeError('formatSignificant needs a finite value');
    const s = Math.abs(value).toPrecision(digits);
    if (/e/.test(s)) return formatScientific(value, digits);
    if (Number(s) === 0) return s;
    return value < 0 ? MINUS + s : s;
  }
  function formatDecimals(value, digits = 4) {
    if (!Number.isFinite(value)) throw new RangeError('formatDecimals needs a finite value');
    const s = Math.abs(value).toFixed(digits);
    return Number(s) === 0 || value >= 0 ? s : MINUS + s;
  }
  const CHANGE_FLOOR = 1e-12;
  function formatChange(value) {
    if (!Number.isFinite(value) || value < 0) throw new RangeError('formatChange needs a finite nonnegative value');
    if (value < CHANGE_FLOOR) return `$<10^{${MINUS}12}$`;
    return value < 1e-3 ? formatScientific(value, 3) : formatSignificant(value, 3);
  }

  // The floor of the reflection readout in dB, from S11_FLOOR: "below -200"
  const S11_FLOOR_TEXT = `below ${formatDecimals(10 * Math.log10(S11_FLOOR), 0)}`;
  const edgeText = f => formatDecimals(f, EDGE_LABEL_DECIMALS);
  // The bands between 3 and 9 GHz in increasing order, each "a to b"; an end beyond the frame reads
  // "below 3" or "above 9"
  function bandsText(shown) {
    if (!shown.length) return `none from ${F_FRAME_GHZ[0]} to ${F_FRAME_GHZ[1]}`;
    const end = (f, beyond, word, limit) => (beyond ? `${word} ${limit}` : formatDecimals(f, BAND_DECIMALS));
    return shown.map(B => `${end(B.lo, B.below, 'below', F_FRAME_GHZ[0])} to ${end(B.hi, B.above, 'above', F_FRAME_GHZ[1])}`).join(', ');
  }
  function cellText(c) {
    return c.inBand ? `in band, $k/\\pi=${formatDecimals(c.kOverPi, CELL_DECIMALS)}$` : formatDecimals(c.factor, CELL_DECIMALS);
  }

  function readouts(values) {
    return [
      { id: 'r-s21', label: READOUT_LABELS['r-s21'], value: values.s21Text, units: 'dB' },
      { id: 'r-s11', label: READOUT_LABELS['r-s11'], value: values.s11Text, units: 'dB' },
      { id: 'r-cosk', label: READOUT_LABELS['r-cosk'], value: values.coskText },
      { id: 'r-cell', label: READOUT_LABELS['r-cell'], value: values.cellText },
      { id: 'r-bands', label: READOUT_LABELS['r-bands'], value: values.bandsText, units: 'GHz' }
    ];
  }

  // The values and readouts at one probe frequency: a lower-level entry for the checks, which may probe off
  // the knob grid (the shared resonance of the example, 5.626976976 GHz)
  function probe(w, s, curveEdges, parts = PARTS) {
    const r = response(w, s, { port: s.port, parts }), c = chain(w, s, parts);
    const s21sq = r.S21[0] ** 2 + r.S21[1] ** 2, s11sq = r.S11[0] ** 2 + r.S11[1] ** 2;
    const B = curveEdges || bandEdges(s);
    const values = {
      S11: r.S11, S21: r.S21, V: r.V, short: r.short, s21sq, s11sq, s21dB: 10 * Math.log10(s21sq), s11dB: s11sq > 0 ? 10 * Math.log10(s11sq) : -Infinity,
      chain: c,
      s21Text: formatDecimals(10 * Math.log10(s21sq), S_DECIMALS),
      s11Text: s11sq < S11_FLOOR ? S11_FLOOR_TEXT : formatDecimals(10 * Math.log10(s11sq), S_DECIMALS),
      coskText: formatDecimals(c.cosk, COSK_DECIMALS),
      cellText: cellText(c),
      bandsText: bandsText(B.shown)
    };
    return { values, readouts: readouts(values) };
  }

  // ---------------------------------------------------------------------------
  // One update
  // ---------------------------------------------------------------------------

  // The update at the controls; `curve` is the frequency curve at this N, Ls and Cp when the caller kept it,
  // and is computed here otherwise
  function compute(params = {}, curve) {
    const s = parameters(params), key = curveKey(s);
    const C = curve && curve.key === key ? curve : frequencyCurve(s);
    const P = probe(s.w, s, C.edges);
    const mag = magnitudePlot(P.values.V), phase = phasePlot(P.values.V);
    return {
      params: { f: s.f, input: s.input, N: s.N, Ls: s.Ls, Cp: s.Cp }, settings: s, key, curve: C,
      values: P.values, readouts: P.readouts,
      plots: {
        N: s.N,
        s21: { lines: C.lines, flags: C.flags, edges: C.edges.edges.map(e => ({ f: e.f, kind: e.kind, side: e.side, text: edgeText(e.f) })), probe: s.f },
        vmag: mag,
        vphase: phase
      }
    };
  }

  // The lines of text under a plot, one for each flag that is set
  const CLIP_TEXT = Object.freeze({
    s21: Object.freeze({ below: `The curve leaves the frame below ${MINUS}100${NBSP}dB.`, above: `The curve leaves the frame above 0${NBSP}dB.` }),
    vmag: Object.freeze({ below: `Open markers on the lower edge: |V| below 10${'⁻⁶'}.`, above: `Open markers on the upper edge: |V| above 10${'²'}.` })
  });
  const clipLines = (id, flags) => ['above', 'below'].filter(side => flags[side]).map(side => CLIP_TEXT[id][side]);

  return {
    CS_FF, LP_NH, Z0_OHM, F_FRAME_GHZ, S21_FRAME_DB, UNIFORM_SAMPLES, EDGE_WINDOW_MHZ, EDGE_SAMPLES, EDGE_POWER, PEAK_ITERATIONS, VMAG_FRAME, VPHASE_FRAME,
    S11_FLOOR, SHORT_TOL, DOUBLE_ROOT_TOL, GRID_TOL, FRAME_TOL_DB, F_RANGE_GHZ, F_STEP_GHZ, F_DEFAULT_GHZ, N_RANGE, N_STEP, N_DEFAULT,
    LS_RANGE_NH, LS_STEP_NH, LS_DEFAULT_NH, CP_RANGE_FF, CP_STEP_FF, CP_DEFAULT_FF, INPUTS, INPUT_DEFAULT,
    S_DECIMALS, COSK_DECIMALS, CELL_DECIMALS, BAND_DECIMALS, EDGE_LABEL_DECIMALS, CHANGE_FLOOR,
    MINUS, GHZ, NH, FF, MHZ, CS, LP, Z0, IDS, DEFAULTS, KNOBS, READOUTS, READOUT_IDS, READOUT_LABELS, PARTS, CLIP_TEXT, S11_FLOOR_TEXT,
    cadd, csub, cmul, cscale, cabs, cinv, cdiv,
    capacitorAdmittance, inductorAdmittance, capacitorImpedance, inductorImpedance, lineAdmittances, perCellFactor,
    branches, stampMatrix, totalMatrix, factor, solveUnit, totalImpedance, omegaOf, seriesResonance, parallelResonance, isSeriesShort,
    response, shortResponse, denseResponse, chain, bandEdges, parameters, curveKey, sampleFrequencies, dB, clipTrace, excursions, refineMaximum, frequencyCurve,
    phaseOverPi, magnitudePlot, phasePlot, formatScientific, formatSignificant, formatDecimals, formatChange,
    edgeText, bandsText, cellText, readouts, probe, compute, clipLines
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // Roles and line styles. The transmission plot: the curve plot-primary solid 2 px; each band edge of the
  // infinite chain a plot-reference vertical dashed 6 4, 1.5 px, labeled with its value in GHz; the probe
  // frequency a plot-accent vertical of round dots (0 4 with round caps, 2.5 px). The voltage plots: the
  // magnitude plot-primary solid 2 px through filled markers, a value outside the frame an open marker on the
  // edge it passes; the phase filled plot-primary markers, not joined, since the phase wraps at 1 and -1. The
  // edges and the probe are named, with a sample of their line, in a legend under the transmission plot, so
  // that color alone never tells two things apart.
  //
  // Each plot is its own SVG drawn at the measured width of its figure (at least 240 px, at the whole pixels
  // below a fractional width, so the SVG never scales its text down), one SVG unit per CSS pixel: a 64 px left,
  // 14 px right, 16 px top and 48 px bottom margin around the frame, the frame height 0.55 of its width within
  // 160 to 240 px, and every text at 12 px, the size the page's plot styles set, the scripts at the same size,
  // lowered or raised. The frequency axis runs from 3 to 9 GHz with a tick every 1 GHz and the transmission
  // from -100 to 0 dB with a tick every 20 dB; the magnitude on a logarithmic axis from 10^-6 to 10^2 with a
  // grid line at every decade and a label at every second one; the phase from -1 to 1, set INSET px inside the
  // top and bottom of its frame, so that a marker at 1 or -1 stands clear of the frame line. The node axis runs
  // from 1 to N, half a node beyond each end, so the two voltage frames change only with the number of nodes.
  //
  // The edge labels stand inside the transmission frame along its bottom, each on the side of its edge where
  // the band lies (where the curve runs near the top), on the other side where that side leaves the frame,
  // and in a second or third row above when it would touch another label or another edge's line. A label that
  // can stand beside its own line only by crossing another edge's line stands right of its own line where it
  // fits, so that the labels keep the left-to-right order of their edges. Each label has a halo in the panel
  // color, so that the probe line, an edge line or the curve under it gives way.
  //
  // The title of each plot stands on its own line above its frame, the axis titles lie outside the frame and
  // the legend is one row of short entries under it; a note under a plot says when the curve or a marker
  // leaves its frame. The note line of the first two plots keeps its place when no note is shown (it holds the
  // line a setting on the knob grid can show, invisible), so that nothing below it moves when a note comes or
  // goes. Below a container width of 640 px the three plots stack at full width; from 640 px the
  // transmission plot keeps the full width and the two voltage plots share a row.
  //
  // The frequency curve depends only on N, Ls and Cp and is kept while the probe frequency or the input port
  // moves: then only the voltage plots, the probe line and the readouts are drawn again.

  const FONT = 12;                                     // px, every text of the plots and the legends
  const MARGIN = Object.freeze({ left: 64, right: 14, top: 16, bottom: 48 });
  const FRAME_RATIO = 0.55, FRAME_MIN = 160, FRAME_MAX = 240;
  const MIN_WIDTH = 240;                               // px: an SVG is never drawn narrower
  const SUB = 3, SUP = 5;                              // px a subscript is lowered and a superscript raised
  const NARROW_BELOW = 640;
  const MAX_PLOT_WIDTH = 720;
  const CELL_FLEX_FULL = '1 1 100%';
  const CELL_FLEX_HALF = '1 1 max(300px, calc(50% - 8px))';
  const SVG_NS = 'http://www.w3.org/2000/svg';
  const MINUS = '−';
  const INSET = 6;                                     // px between the phase frame's top or bottom and 1 or -1
  const MARKER_R = 3.5;                                // px, the node markers
  const LABEL = Object.freeze({ gap: 3, bottom: 5, row: 16, rows: 3, clear: 3, line: 2 });  // edge-label layout, px
  const TICK_GAP = 4;                                  // px between two node tick labels
  const NODE_STEPS = Object.freeze([1, 2, 4, 5, 10]);
  const LEGEND_GAP = 16;

  const STYLES = Object.freeze({
    s21: Object.freeze({ role: 'primary', dash: null, width: 2, legend: null }),
    edge: Object.freeze({ role: 'reference', dash: '6 4', width: 1.5, legend: 'band edge' }),
    probe: Object.freeze({ role: 'accent', dash: '0 4', width: 2.5, cap: 'round', legend: 'probe' }),
    vmag: Object.freeze({ role: 'primary', dash: null, width: 2, legend: null }),
    vphase: Object.freeze({ role: 'primary', dash: null, width: 0, legend: null })
  });
  const PLOTS = Object.freeze([
    Object.freeze({ id: 's21', title: 'Transmission and band edges', xTitle: 'f (GHz)', yTitle: '10 log_{10}|S_{21}|^{2} (dB)', series: ['edge', 'probe'], flex: 'full' }),
    Object.freeze({ id: 'v-mag', title: 'Voltage magnitude at each node', xTitle: 'node n', yTitle: '|V_{n}|', series: [], flex: 'half' }),
    Object.freeze({ id: 'v-phase', title: 'Voltage phase at each node', xTitle: 'node n', yTitle: 'arg V_{n}/π', series: [], flex: 'half' })
  ]);
  // The Defaults button's tooltip: the default setting described, as a preset's shows is
  const DEFAULT_SHOWS = 'Six nodes with the elements of the example, probed at 5.6 GHz from the left';

  const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
  const r2 = v => String(Math.round(v * 100) / 100 + 0);

  // Text with scripts: "S_{21}" is S with the subscript 21 and "10^{-6}" is 10 with the superscript -6
  function runs(s) {
    const out = [], re = /([_^])\{([^}]*)\}/g;
    let last = 0, m;
    while ((m = re.exec(s))) {
      if (m.index > last) out.push({ text: s.slice(last, m.index), shift: 0 });
      out.push({ text: m[2], shift: m[1] === '_' ? SUB : -SUP });
      last = re.lastIndex;
    }
    if (last < s.length) out.push({ text: s.slice(last), shift: 0 });
    return out;
  }
  function svgText(s) {
    let shift = 0, out = '';
    for (const r of runs(s)) {
      const dy = r.shift - shift;
      shift = r.shift;
      out += dy ? `<tspan dy="${dy}">${esc(r.text)}</tspan>` : esc(r.text);
    }
    return out;
  }
  function htmlText(s) {
    return runs(s).map(r => (r.shift ? `<span style="position:relative;top:${r.shift}px">${esc(r.text)}</span>` : esc(r.text))).join('');
  }
  // The advance of a text at FONT px, an estimate from the widths of a sans-serif face with a 10 percent
  // margin, and its box: ascent 0.8 and descent 0.25 of the size, widened by its scripts. A digit counts 0.586
  // of the size, with the margin 7.74 px at 12 px, at least the advance of the widest digit of the page's sans
  // (7.72 px)
  const DIGIT = 0.586;
  const ADVANCE = { ' ': 0.28, '.': 0.28, ',': 0.28, '|': 0.26, '(': 0.34, ')': 0.34, '−': 0.59, '-': 0.34, '/': 0.28,
    i: 0.23, l: 0.23, f: 0.29, t: 0.29, r: 0.34, j: 0.23, m: 0.84, w: 0.73, I: 0.28, M: 0.84, W: 0.95 };
  const advance = c => (Object.hasOwn(ADVANCE, c) ? ADVANCE[c] : /[0-9]/.test(c) ? DIGIT : /[A-Z]/.test(c) ? 0.73 : 0.56);
  function textWidth(s) {
    let w = 0;
    for (const r of runs(s)) for (const c of r.text) w += advance(c);
    return w * FONT * 1.1;
  }
  function textBox(s, x, y, anchor, kind) {
    const w = textWidth(s), shifts = runs(s).map(r => r.shift);
    const x0 = anchor === 'end' ? x - w : anchor === 'middle' ? x - w / 2 : x;
    return { kind, text: s, x0, x1: x0 + w, y0: y - 0.8 * FONT + Math.min(0, ...shifts), y1: y + 0.25 * FONT + Math.max(0, ...shifts) };
  }
  const overlap = (a, b, gap) => !(a.x1 + gap <= b.x0 || b.x1 + gap <= a.x0 || a.y1 + gap <= b.y0 || b.y1 + gap <= a.y0);

  // Tick numerals: "0" for zero, U+2212 for negatives
  function tickText(v) {
    if (v === 0) return '0';
    const s = String(Number(Math.abs(v).toPrecision(12)));
    return v < 0 ? MINUS + s : s;
  }
  // A decade 10^p: "1" for p = 0, "10" for p = 1, otherwise 10 with the exponent raised
  const decadeText = p => (p === 0 ? '1' : p === 1 ? '10' : `10^{${p < 0 ? MINUS : ''}${Math.abs(p)}}`);

  // The frame of a plot at the width w: whole pixels, never wider than the figure; X and Y map data to pixels
  function frameAt(axes, width) {
    const w = Math.max(MIN_WIDTH, Math.floor(width + 1e-6));
    const fw = w - MARGIN.left - MARGIN.right;
    const fh = Math.round(Math.min(FRAME_MAX, Math.max(FRAME_MIN, fw * FRAME_RATIO)));
    const left = MARGIN.left, top = MARGIN.top, right = left + fw, bottom = top + fh;
    const [x0, x1] = axes.x, [y0, y1] = axes.y, inset = axes.inset || 0;
    return { width: w, height: bottom + MARGIN.bottom, left, top, right, bottom, fw, fh,
      X: x => left + fw * (x - x0) / (x1 - x0), Y: y => bottom - inset - (fh - 2 * inset) * (y - y0) / (y1 - y0) };
  }

  // The node ticks: every node when the labels stand TICK_GAP apart; otherwise 1, N and the multiples of the
  // smallest step of NODE_STEPS whose labels stand apart, a multiple too close to 1 or N giving way
  function nodeTicks(N, fw) {
    const X = n => fw * (n - 0.5) / N, half = n => textWidth(String(n)) / 2;
    const apart = (a, b) => X(a) + half(a) + TICK_GAP <= X(b) - half(b);
    const all = Array.from({ length: N }, (_, k) => k + 1);
    if (all.every((n, k) => k === 0 || apart(n - 1, n))) return all;
    for (const step of NODE_STEPS.slice(1)) {
      const mult = [];
      for (let n = step; n < N; n += step) mult.push(n);
      if (!mult.every((n, k) => k === 0 || apart(mult[k - 1], n))) continue;
      return [1, ...mult.filter(n => n > 1 && apart(1, n) && apart(n, N)), N];
    }
    return [1, N];
  }

  // The axes of a plot: domains, ticks with their labels, and the grid
  function axesSpec(id, model, N, fw) {
    if (id === 's21') {
      const xs = [], ys = [];
      for (let f = model.F_FRAME_GHZ[0]; f <= model.F_FRAME_GHZ[1]; f++) xs.push([f, tickText(f)]);
      for (let d = model.S21_FRAME_DB[0]; d <= model.S21_FRAME_DB[1]; d += 20) ys.push([d, tickText(d)]);
      return { x: model.F_FRAME_GHZ.slice(), y: model.S21_FRAME_DB.slice(), xTicks: xs, yTicks: ys, xGrid: xs.map(t => t[0]), yGrid: ys.map(t => t[0]) };
    }
    const nodes = nodeTicks(N, fw).map(n => [n, String(n)]), x = [0.5, N + 0.5], xGrid = Array.from({ length: N }, (_, k) => k + 1);
    if (id === 'v-mag') {
      const lo = Math.round(Math.log10(model.VMAG_FRAME[0])), hi = Math.round(Math.log10(model.VMAG_FRAME[1])), grid = [], ticks = [];
      for (let p = lo; p <= hi; p++) { grid.push(p); if (p % 2 === 0) ticks.push([p, decadeText(p)]); }
      return { x, y: [lo, hi], xTicks: nodes, yTicks: ticks, xGrid, yGrid: grid, log: true };
    }
    const ys = [-1, -0.5, 0, 0.5, 1].map(v => [v, tickText(v)]);
    return { x, y: model.VPHASE_FRAME.slice(), xTicks: nodes, yTicks: ys, xGrid, yGrid: ys.map(t => t[0]), inset: INSET };
  }

  function pathData(lines, f, ylog) {
    let d = '';
    for (const line of lines) line.forEach(([x, y], k) => { d += `${k ? 'L' : 'M'}${r2(f.X(x))} ${r2(f.Y(ylog ? Math.log10(y) : y))}`; });
    return d;
  }
  function seriesMarkup(id, style, d) {
    const dash = (style.dash ? ` stroke-dasharray="${style.dash}"` : '') + (style.cap ? ` stroke-linecap="${style.cap}"` : '');
    return `<g class="plot-series" data-series="${id}" data-role="${style.role}" stroke="var(--plot-${style.role})" stroke-width="${style.width}" fill="none"${dash}><path d="${d}"/></g>`;
  }

  // The axes, ticks, grid and titles of a frame, with the box of every text
  function axesMarkup(spec, axes, f) {
    const boxes = [];
    let s = '<g class="plot-axis">';
    for (const v of axes.xGrid) s += `<path d="M${r2(f.X(v))} ${f.top}V${f.bottom}" class="plot-grid" fill="none"/>`;
    for (const [v, text] of axes.xTicks) {
      const x = f.X(v), y = f.bottom + 20;
      s += `<text x="${r2(x)}" y="${y}" text-anchor="middle" font-size="${FONT}" data-tick="x">${svgText(text)}</text>`;
      boxes.push(textBox(text, x, y, 'middle', 'tick'));
    }
    for (const v of axes.yGrid) s += `<path d="M${f.left} ${r2(f.Y(v))}H${f.right}" class="plot-grid" fill="none"/>`;
    for (const [v, text] of axes.yTicks) {
      const y = f.Y(v) + 4.5;
      s += `<text x="${f.left - 6}" y="${r2(y)}" text-anchor="end" font-size="${FONT}" data-tick="y">${svgText(text)}</text>`;
      boxes.push(textBox(text, f.left - 6, y, 'end', 'tick'));
    }
    s += `<path d="M${f.left} ${f.top}V${f.bottom}H${f.right}V${f.top}H${f.left}" fill="none"/>`;
    const xt = f.bottom + 40, mid = (f.top + f.bottom) / 2, yx = 18;
    s += `<text x="${r2(f.left + f.fw / 2)}" y="${xt}" text-anchor="middle" font-size="${FONT}" data-axis="x">${svgText(spec.xTitle)}</text>`;
    boxes.push(textBox(spec.xTitle, f.left + f.fw / 2, xt, 'middle', 'axis'));
    s += `<text x="0" y="0" text-anchor="middle" font-size="${FONT}" data-axis="y" transform="translate(${yx} ${r2(mid)}) rotate(-90)">${svgText(spec.yTitle)}</text>`;
    // rotated by -90 degrees: the text runs upward, its ascent and any superscript to the left of x = 18 and its descent to the right
    const w = textWidth(spec.yTitle), shifts = runs(spec.yTitle).map(r => r.shift);
    boxes.push({ kind: 'axis', text: spec.yTitle, x0: yx - 0.8 * FONT + Math.min(0, ...shifts), x1: yx + 0.25 * FONT + Math.max(0, ...shifts), y0: mid - w / 2, y1: mid + w / 2 });
    return { markup: s + '</g>', boxes };
  }

  // The edge labels of the transmission frame: for each edge in increasing order the first place that stays
  // inside the frame and keeps LABEL.clear px from every label placed, beside its own line on its band side in
  // the bottom row, then on the other side, then the same in the rows above. A place that also keeps LABEL.line
  // px from every other edge's line comes first; where edges lie closer than a label is wide (a narrow frame),
  // a label may cross another dashed line, its halo keeping it legible, and then it tries the right side of its
  // line first, so that in a narrow frame the labels keep the left-to-right order of their edges; only then does
  // it stand beside the next line out
  function placeEdgeLabels(edges, f) {
    const placed = [], xs = edges.map(e => f.X(e.f));
    edges.forEach((e, k) => {
      const x = xs[k], w = textWidth(e.text), pref = e.side === 'lower' ? 'right' : 'left';
      const sides = [pref, pref === 'right' ? 'left' : 'right'], crossSides = ['right', 'left'];
      const starts = (side, own) => (own ? [x] : xs.filter(xo => (side === 'right' ? xo > x : xo < x)).sort((a, b) => (side === 'right' ? a - b : b - a)))
        .map(xo => (side === 'right' ? xo + LABEL.gap : xo - LABEL.gap - w));
      let chosen = null;
      for (const [own, cross] of [[true, false], [true, true], [false, false], [false, true]]) for (let row = 0; row < LABEL.rows && !chosen; row++) for (const side of (cross ? crossSides : sides)) {
        const y = f.bottom - LABEL.bottom - row * LABEL.row;
        for (const x0 of starts(side, own)) {
          const box = { kind: 'edge', text: e.text, x0, x1: x0 + w, y0: y - 0.8 * FONT, y1: y + 0.25 * FONT };
          if (box.x0 < f.left + 1 || box.x1 > f.right - 1 || box.y0 < f.top + 1) continue;
          if (placed.some(p => overlap(p.box, box, LABEL.clear))) continue;
          if (!cross && xs.some(xo => xo > box.x0 - LABEL.line && xo < box.x1 + LABEL.line)) continue;  // its own line lies outside the box
          const crosses = xs.some(xo => xo > box.x0 - LABEL.line && xo < box.x1 + LABEL.line);
          chosen = { edge: k, text: e.text, side, row, own, crosses, x: side === 'right' ? x0 : x0 + w, y, anchor: side === 'right' ? 'start' : 'end', box };
          break;
        }
        if (chosen) break;
      }
      // the checks place every set of edges on the controls' grid at 240, 318 and 600 px; a label that found no
      // place would stand in the bottom row on its band side
      if (!chosen) {
        const y = f.bottom - LABEL.bottom, x0 = pref === 'right' ? x + LABEL.gap : x - LABEL.gap - w;
        chosen = { edge: k, text: e.text, side: pref, row: 0, x: pref === 'right' ? x0 : x0 + w, y, anchor: pref === 'right' ? 'start' : 'end', box: { kind: 'edge', text: e.text, x0, x1: x0 + w, y0: y - 0.8 * FONT, y1: y + 0.25 * FONT }, unplaced: true };
      }
      placed.push(chosen);
    });
    return placed;
  }
  function edgeLabelsMarkup(labels) {
    return `<g class="plot-annotation" data-series="edge-labels" fill="var(--text)">` + labels.map(l =>
      `<text x="${r2(l.x)}" y="${r2(l.y)}" text-anchor="${l.anchor}" font-size="${FONT}" stroke="var(--panel)" stroke-width="4" stroke-linejoin="round" paint-order="stroke" data-edge="${l.edge}" data-row="${l.row}">${esc(l.text)}</text>`).join('') + '</g>';
  }
  const probePath = (f, x) => `M${r2(f.X(x))} ${f.top}V${f.bottom}`;

  // The SVG of one plot at the width w. The transmission plot is split into its base (axes, curve, edges and
  // labels), which depends on the curve and the width, and the probe line, which depends on the probe alone.
  function plotMarkup(spec, model, width, r, uid) {
    const N = r.plots.N, fw0 = Math.max(MIN_WIDTH, Math.floor(width + 1e-6)) - MARGIN.left - MARGIN.right;
    const axes = axesSpec(spec.id, model, N, fw0), f = frameAt(axes, width), clip = `${uid}-clip`;
    const ax = axesMarkup(spec, axes, f);
    let body = '', over = '', labels = [], probe = '';
    if (spec.id === 's21') {
      const P = r.plots.s21;
      body += seriesMarkup('s21', STYLES.s21, pathData(P.lines, f, false));
      over += seriesMarkup('edge', STYLES.edge, P.edges.map(e => `M${r2(f.X(e.f))} ${f.top}V${f.bottom}`).join(''));
      probe = seriesMarkup('probe', STYLES.probe, probePath(f, P.probe));
      labels = placeEdgeLabels(P.edges, f);
    } else if (spec.id === 'v-mag') {
      const P = r.plots.vmag;
      body += seriesMarkup('vmag', STYLES.vmag, pathData(P.lines, f, true));
      over += '<g class="plot-series" data-series="vmag-markers" data-role="primary">' + P.markers.map(m => {
        const cx = r2(f.X(m.n)), cy = r2(f.Y(Math.log10(m.y)));
        return m.flag === 'inside'
          ? `<circle cx="${cx}" cy="${cy}" r="${MARKER_R}" fill="var(--plot-primary)" stroke="none" data-node="${m.n}" data-flag="inside"/>`
          : `<circle cx="${cx}" cy="${cy}" r="${MARKER_R}" fill="var(--panel)" stroke="var(--plot-primary)" stroke-width="1.5" data-node="${m.n}" data-flag="${m.flag}"/>`;
      }).join('') + '</g>';
    } else {
      const P = r.plots.vphase;
      over += '<g class="plot-series" data-series="vphase-markers" data-role="primary">' + P.points.map(([n, y]) =>
        `<circle cx="${r2(f.X(n))}" cy="${r2(f.Y(y))}" r="${MARKER_R}" fill="var(--plot-primary)" stroke="none" data-node="${n}"/>`).join('') + '</g>';
    }
    const head = `<svg xmlns="${SVG_NS}" viewBox="0 0 ${f.width} ${f.height}" width="100%" role="img" aria-label="${esc(spec.title)}" data-output="${spec.id}">` +
      `<defs><clipPath id="${clip}"><rect x="${f.left}" y="${f.top}" width="${f.fw}" height="${f.fh}"/></clipPath></defs>`;
    const base = head + ax.markup + `<g clip-path="url(#${clip})">${body}</g>` + over;
    const tail = (labels.length ? edgeLabelsMarkup(labels) : '') + '</svg>';
    return { svg: base + probe + tail, base, tail, probe, frame: f, axes, boxes: ax.boxes, labels, axisMarkup: ax.markup };
  }

  // The legend under a plot: a sample of each line and its short name, in one row
  function legendEntries(spec) {
    return spec.series.map(id => [STYLES[id].legend, STYLES[id].role, STYLES[id].dash, STYLES[id].width, STYLES[id].cap || null]);
  }
  function legendMarkup(entries) {
    return entries.map(([label, role, dash, width, cap]) => {
      const sample = `<path d="M 3 5 H 23" stroke="var(--plot-${role})" stroke-width="${width}" fill="none"${dash ? ` stroke-dasharray="${dash}"` : ''}${cap ? ` stroke-linecap="${cap}"` : ''}/>`;
      return `<span class="legend-item" style="display:inline-flex;align-items:center;gap:6px;white-space:nowrap"><svg xmlns="${SVG_NS}" width="26" height="10" viewBox="0 0 26 10" style="width:26px;height:10px;flex:0 0 26px;display:inline-block" aria-hidden="true" focusable="false">${sample}</svg><span>${htmlText(label)}</span></span>`;
    }).join('');
  }
  const legendWidth = entries => entries.reduce((a, [label]) => a + 26 + 6 + textWidth(label), 0) + LEGEND_GAP * Math.max(0, entries.length - 1);

  StudyLab.register('bandpass-filter', function mount(root, ctx) {
    const model = ctx.model;
    const doc = root.ownerDocument || document;
    const make = (tag, parent, className) => {
      const e = doc.createElement(tag);
      if (className) e.className = className;
      if (parent) parent.appendChild(e);
      return e;
    };
    const noteMarkup = lines => lines.map(t => `<div>${esc(t)}</div>`).join('');
    const setNoteShown = (note, shown) => {
      note.style.visibility = shown ? 'visible' : 'hidden';
      if (typeof note.setAttribute === 'function') note.setAttribute('aria-hidden', shown ? 'false' : 'true');
    };
    const widthOf = node => (node && typeof node.getBoundingClientRect === 'function' ? node.getBoundingClientRect().width : 0);
    const figureWidth = p => Math.floor((widthOf(p.figure) || 600) + 1e-6);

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
    const outputs = ctx.card.outputs || [];
    const plots = PLOTS.map(spec => {
      const cell = make('div', grid, 'lab-plot-cell');
      Object.assign(cell.style, { flex: CELL_FLEX_FULL, minWidth: '0', maxWidth: `${MAX_PLOT_WIDTH}px` });
      const figure = make('figure', cell, 'study-plot');
      Object.assign(figure.style, { overflowX: 'auto', margin: '0' });
      const caption = make('figcaption', figure, 'plot-title');
      caption.textContent = (outputs.find(o => o.id === spec.id) || {}).title || spec.title;
      Object.assign(caption.style, { display: 'block' });
      const holder = make('div', figure, 'plot-svg');
      const legend = make('div', figure, 'plot-legend');
      const entries = legendEntries(spec);
      Object.assign(legend.style, { display: entries.length ? 'flex' : 'none', flexDirection: 'row', flexWrap: 'nowrap', gap: `4px ${LEGEND_GAP}px`, fontSize: `${FONT}px` });
      legend.innerHTML = legendMarkup(entries);
      const note = make('div', figure, 'plot-clip-note');
      Object.assign(note.style, { fontSize: `${FONT}px`, lineHeight: '1.5', padding: '2px 14px 0', color: 'var(--muted)' });
      // the line held in place while no note is shown: the one a setting on the knob grid reaches (the curve
      // below -100 dB, a value of |V_n| below 10^-6); the phase plot has no note
      const reserve = spec.id === 'v-phase' ? [] : model.clipLines(spec.id === 'v-mag' ? 'vmag' : spec.id, { below: true, above: false });
      note.hidden = reserve.length === 0;
      note.innerHTML = noteMarkup(reserve);
      setNoteShown(note, false);
      return { spec, cell, figure, caption, holder, legend, note, reserve, entries, width: 0, markup: null, shownSvg: null, shownBase: null, probeNode: null, lines: [] };
    });

    // The frequency curve, kept while N, Ls and Cp stay
    let curve = null, misses = 0, baseDraws = 0, probeMoves = 0;
    let destroyed = false, last = null;
    const flagsOf = id => (id === 's21' ? last.plots.s21.flags : id === 'v-mag' ? last.plots.vmag.flags : { below: false, above: false });
    function render(p) {
      if (!last) return;
      p.width = figureWidth(p);
      p.markup = plotMarkup(p.spec, model, p.width, last, `${ctx.id}-${p.spec.id}`);
      if (p.spec.id === 's21' && p.shownBase === p.markup.base + p.markup.tail && p.probeNode) {
        // the curve and the width are unchanged: only the probe line moves
        const d = probePath(p.markup.frame, last.plots.s21.probe);
        if (p.probeNode.getAttribute('d') !== d) { p.probeNode.setAttribute('d', d); probeMoves++; }
        p.shownSvg = p.markup.svg;
      } else if (p.markup.svg !== p.shownSvg) {
        p.holder.innerHTML = p.markup.svg; p.shownSvg = p.markup.svg;
        if (p.spec.id === 's21') {
          baseDraws++; p.shownBase = p.markup.base + p.markup.tail;
          p.probeNode = typeof p.holder.querySelector === 'function' ? p.holder.querySelector('[data-series="probe"] path') : null;
        }
      }
      const lines = model.clipLines(p.spec.id === 'v-mag' ? 'vmag' : p.spec.id, flagsOf(p.spec.id));
      if (lines.join('\n') !== p.lines.join('\n')) {
        p.lines = lines;
        if (p.reserve.length || lines.length) {
          p.note.hidden = false;
          p.note.innerHTML = noteMarkup(lines.length ? lines : p.reserve);
        }
        setNoteShown(p.note, lines.length > 0);
      }
    }
    function draw() {
      if (destroyed) return;
      const values = ctx.state.all(), s = model.parameters(values);
      if (!curve || curve.key !== model.curveKey(s)) { curve = model.frequencyCurve(s); misses++; }
      last = model.compute(values, curve);
      for (const p of plots) render(p);
      ctx.readouts(layout.readouts, last.readouts);
    }

    // The layout of the plots from the width of their container
    let narrow = null;
    function applyLayout() {
      const next = !(widthOf(layout.plots) >= NARROW_BELOW);
      if (next !== narrow) {
        narrow = next;
        for (const p of plots) p.cell.style.flex = narrow || p.spec.flex === 'full' ? CELL_FLEX_FULL : CELL_FLEX_HALF;
      }
      for (const p of plots) if (figureWidth(p) !== p.width) render(p);
    }

    const host = typeof window !== 'undefined' ? window : null;
    const observer = typeof ResizeObserver === 'function' ? new ResizeObserver(() => { if (!destroyed) applyLayout(); }) : null;
    if (observer) { observer.observe(root); for (const p of plots) observer.observe(p.figure); }
    else if (host && typeof host.addEventListener === 'function') host.addEventListener('resize', applyLayout);
    // Redraws on every state change, which the SDK's sliders send on each input event, without debouncing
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
      // For the checks: the plots, the drawing helpers, the layout and the last update
      plots, PLOTS, STYLES, FONT, MARGIN, NARROW_BELOW, MIN_WIDTH, DEFAULT_SHOWS, LEGEND_GAP, LABEL, INSET, MARKER_R,
      applyLayout, render: () => { for (const p of plots) render(p); },
      runs, svgText, textWidth, textBox, tickText, decadeText, nodeTicks, axesSpec, frameAt, placeEdgeLabels, plotMarkup, legendEntries, legendWidth,
      get narrow() { return narrow; },
      get misses() { return misses; },
      get baseDraws() { return baseDraws; },
      get probeMoves() { return probeMoves; },
      get curve() { return curve; },
      get last() { return last; }
    };
  });
})();

}).call(window);
