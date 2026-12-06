/* circuit-normal-modes: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['circuit-normal-modes'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // Module 19's lab: the stamp rule, the normal modes of equation 19.11 with the zero-point flux vectors, and the
  // normal coordinates of a circuit whose inverse-inductance matrix is singular, on one circuit of three nodes and
  // the ground (node 0, whose flux is zero).
  //   Fixed: c10 = 80 fF, c20 = 60 fF, c30 = 80 fF from nodes 1, 2, 3 to the ground; l10 = 10 nH from node 1 to the ground.
  //   Knobs: the coupling capacitor Cc = c12 between nodes 1 and 2, the coupling inductor lc = l23 between nodes 2
  //   and 3, the inductor L3 from node 3 to the ground, and a switch that removes L3.
  // The stamp, each branch counted once: C_jj = c_j0 + sum_k c_jk, C_jk = -c_jk (j != k), and the same for L* with
  // 1/l in place of c. Then C^(-1/2) from the eigendecomposition of C, and
  //   C^(-1/2) L* C^(-1/2) = U Omega^2 U^T
  // by cyclic Jacobi rotations; f_m = omega_m/2pi from low to high. For omega_m > 0 the zero-point flux vector is
  //   phi_zpf,m = sqrt(hbar/2 omega_m) C^(-1/2) u_m,
  // the zero-point voltages omega_m |phi_zpf,m| and the impedance Z_m,j = 2 phi_zpf,m,j^2/hbar = (C^(-1/2) u_m)_j^2/omega_m
  // at the node j of largest |phi_zpf,m,j|. An eigenvalue below 1e-9 of the largest is a free coordinate: frequency
  // 0, no ladder operators, and its node charges per volt C p. Every mode, free or not, has the node pattern
  //   p_m = C^(-1/2) u_m divided by its entry of largest magnitude,
  // the vector that the picture of the lab draws at the nodes: dimensionless, largest entry +1, and orthogonal to
  // the other patterns with C as the weight (p_m^T C p_n = 0 for m != n, since u_m^T u_n = 0). Each mode keeps the
  // color, marker and line of MODE_STYLES[m - 1] in every panel, with m counted from the lowest frequency. The second
  // plot follows f_1, f_2, f_3 over the steps of Inductor to ground and on to its removal (sweep).
  // The canonical residual is max |S R^T - 1| for R = U^T C^(1/2), S = U^T C^(-1/2).
  // SI units inside (F, 1/H, rad/s, Wb, V, ohm); display units only in the readouts and the plotted values.
  // Pure arithmetic: no DOM, no storage, no randomness. The functions stamp, sqrtm, jacobi and modes take any
  // number of nodes, so that a later shared package can lift them.
  //
  // Every knob value is replaced by the nearest point of its step grid before it is used: Cc by k/2 fF with the
  // integer k = round(2 Cc), lc by round(lc) nH and L3 by k/2 nH with k = round(2 L3), each clamped to its range.
  // The model compares no knob value with another; the rule keeps slider arithmetic from moving a setting off the
  // grid (for example 6.000000000000001 fF is 6 fF).

  const MINUS = '−';
  const NONE = 'none';
  const H_PLANCK = 6.62607015e-34;                 // J s, exact in the SI (CODATA)
  const HBAR = H_PLANCK / (2 * Math.PI);           // J s
  const FEMTO = 1e-15, NANO = 1e-9;
  const FLUX_UNIT = 1e-16;                          // Wb, the unit of the zero-point flux readout
  const MICRO = 1e-6;

  const IDS = Object.freeze(['cc', 'lc', 'l3', 'removed', 'mode']);
  const RANGES = Object.freeze({ cc: Object.freeze([0, 30]), lc: Object.freeze([5, 200]), l3: Object.freeze([5, 30]) });
  const STEPS = Object.freeze({ cc: 0.5, lc: 1, l3: 0.5 });
  const GRID = Object.freeze({ cc: 2, lc: 1, l3: 2 });      // a value is k / GRID[id] with an integer k
  const DEFAULTS = Object.freeze({ cc: 6, lc: 40, l3: 12, removed: 'off', mode: 1 });
  const SWITCH = Object.freeze(['off', 'on']);
  const MODE_CHOICES = Object.freeze([1, 2, 3]);
  const FIXED = Object.freeze({ c10: 80, c20: 60, c30: 80, l10: 10 });   // fF, fF, fF, nH

  const FREE_FRACTION = 1e-9;     // an eigenvalue below this fraction of the largest is a free coordinate
  const TIE_FRACTION = 1e-9;      // entries within this relative distance of the largest magnitude are tied
  const JACOBI_TOLERANCE = 1e-14; // off-diagonal Frobenius norm against the whole matrix's
  const JACOBI_SWEEPS = 50;

  // Fixed axes of the two plots (display units)
  const FREQUENCY_AXIS = Object.freeze([0, 14]);    // GHz
  const PATTERN_AXIS = Object.freeze([-1, 1]);      // dimensionless

  // The second plot draws f_1, f_2 and f_3 against Inductor to ground at the present Cc and lc, on an axis uniform in
  // 1/L3 (L* is linear in 1/L3): s = 1 - (5 nH)/L3, so that 5 nH is s = 0, 30 nH is s = 5/6 and the removed inductor,
  // 1/L3 = 0, is s = 1. Its points are the 51 steps of the knob, then SWEEP_TAIL more beyond 30 nH at
  // s = 1 - (1/6)(1 - k/SWEEP_TAIL)^2, k = 1 to SWEEP_TAIL, crowding toward s = 1, where f_1 falls to zero as the
  // square root of 1 - s; the last of them is the removed inductor itself.
  const SWEEP_AXIS = Object.freeze([0, 1]);
  const SWEEP_TICKS = Object.freeze([5, 6, 7.5, 10, 15, 30, Infinity]);   // nH; Infinity is the removed inductor
  const SWEEP_TAIL = 12;

  // The style of mode m, the same in every panel and legend: the theme color of its role (the kit's plot tokens),
  // a marker shape and a line dash, so that the three modes differ in shape as well as in color (the print theme
  // is black only). The assignment depends on m alone, counted from the lowest frequency, never on the setting.
  const MODE_STYLES = Object.freeze([
    Object.freeze({ mode: 1, role: 'primary', marker: 'circle', dash: null }),
    Object.freeze({ mode: 2, role: 'secondary', marker: 'square', dash: '6 4' }),
    Object.freeze({ mode: 3, role: 'tertiary', marker: 'triangle', dash: '2 3' })
  ]);

  // Readouts in display order: [id, label, tex, units_tex]; the label is the words, the tex its symbol
  const READOUTS = Object.freeze([
    ['r-f1', 'Frequency of mode 1', 'f_1', '\\mathrm{GHz}'],
    ['r-f2', 'Frequency of mode 2', 'f_2', '\\mathrm{GHz}'],
    ['r-f3', 'Frequency of mode 3', 'f_3', '\\mathrm{GHz}'],
    ['r-free', 'Number of free coordinates', null, null],
    ['r-residual', 'Largest entry', '\\lvert\\mathsf S\\mathsf R^T-\\mathsf 1\\rvert', null],
    ['r-pattern', 'Node pattern', '\\boldsymbol p_m', null],
    ['r-zpf', 'Zero-point flux vector', '\\boldsymbol\\phi_{\\mathrm{zpf},m}', '10^{-16}\\,\\mathrm{Wb}'],
    ['r-vzpf', 'Zero-point voltages', '\\omega_m\\lvert\\boldsymbol\\phi_{\\mathrm{zpf},m}\\rvert', '\\mu\\mathrm{V}'],
    ['r-impedance', 'Impedance', 'Z_{m,j}', '\\Omega'],
    ['r-impedance-node', 'Node of largest flux', 'j', null],
    ['r-charges', 'Node charges per volt', '\\mathsf C\\boldsymbol p', '\\mathrm{fF}']
  ].map(Object.freeze));
  const READOUT_IDS = Object.freeze(READOUTS.map(r => r[0]));
  const DIGITS = Object.freeze({ frequency: 4, flux: 4, voltage: 3, impedance: 1, pattern: 4, charge: 2 });
  const RESIDUAL_FORMAT = Object.freeze({ format: 'exp', digits: 1 });

  // ---------------------------------------------------------------------------
  // Parameters
  // ---------------------------------------------------------------------------

  function snap(id, value) {
    const [lo, hi] = RANGES[id], g = GRID[id];
    const k = Math.min(Math.round(hi * g), Math.max(Math.round(lo * g), Math.round(value * g)));
    return k / g + 0;
  }

  function parameters(params) {
    if (params === null || typeof params !== 'object') throw new TypeError('parameters must be an object');
    for (const key of Object.keys(params)) if (!IDS.includes(key)) throw new RangeError(`Unknown parameter ${key}`);
    const p = { ...DEFAULTS, ...params };
    for (const key of ['cc', 'lc', 'l3']) if (typeof p[key] !== 'number' || !Number.isFinite(p[key])) throw new TypeError(`${key} must be a finite number`);
    if (!SWITCH.includes(p.removed)) throw new RangeError('removed must be off or on');
    if (!MODE_CHOICES.includes(p.mode)) throw new RangeError('mode must be 1, 2 or 3');
    return { cc: snap('cc', p.cc), lc: snap('lc', p.lc), l3: snap('l3', p.l3), removed: p.removed, mode: p.mode };
  }

  // The netlist in SI units: kind 'C' or 'L', end nodes a and b (0 is the ground), value in F or H
  function netlist({ cc, lc, l3, removed }) {
    const list = [
      { name: 'c10', kind: 'C', a: 1, b: 0, value: FIXED.c10 * FEMTO },
      { name: 'c20', kind: 'C', a: 2, b: 0, value: FIXED.c20 * FEMTO },
      { name: 'c30', kind: 'C', a: 3, b: 0, value: FIXED.c30 * FEMTO },
      { name: 'l10', kind: 'L', a: 1, b: 0, value: FIXED.l10 * NANO },
      { name: 'Cc', kind: 'C', a: 1, b: 2, value: cc * FEMTO },
      { name: 'lc', kind: 'L', a: 2, b: 3, value: lc * NANO }
    ];
    if (removed !== 'on') list.push({ name: 'l30', kind: 'L', a: 3, b: 0, value: l3 * NANO });
    return list;
  }

  // ---------------------------------------------------------------------------
  // Matrices
  // ---------------------------------------------------------------------------

  const zeros = n => Array.from({ length: n }, () => new Array(n).fill(0));
  const identity = n => Array.from({ length: n }, (_, i) => Array.from({ length: n }, (_, j) => (i === j ? 1 : 0)));
  const transpose = A => A[0].map((_, j) => A.map(row => row[j]));
  const multiply = (A, B) => A.map(row => B[0].map((_, j) => row.reduce((s, x, k) => s + x * B[k][j], 0)));
  const apply = (A, v) => A.map(row => row.reduce((s, x, k) => s + x * v[k], 0));
  const frobenius = A => Math.sqrt(A.reduce((s, row) => s + row.reduce((t, x) => t + x * x, 0), 0));
  const column = (A, m) => A.map(row => row[m]);

  // The stamp: a branch between nodes a and b adds its value (a capacitance, or the inverse of an inductance) to
  // both diagonal entries and subtracts it from both off-diagonal ones; a branch to the ground adds to one diagonal
  // entry. Each branch is counted once.
  function stamp(nodes, branches) {
    const C = zeros(nodes), Lstar = zeros(nodes);
    for (const branch of branches) {
      const M = branch.kind === 'C' ? C : Lstar;
      const g = branch.kind === 'C' ? branch.value : 1 / branch.value;
      const a = branch.a - 1, b = branch.b - 1;
      if (a >= 0) M[a][a] += g;
      if (b >= 0) M[b][b] += g;
      if (a >= 0 && b >= 0) { M[a][b] -= g; M[b][a] -= g; }
    }
    return { C, Lstar };
  }

  // Cyclic Jacobi rotations of a real symmetric matrix: sweep over the pairs (p, q), p < q, until the off-diagonal
  // part is below JACOBI_TOLERANCE of the whole matrix in the Frobenius norm, at most JACOBI_SWEEPS sweeps. Returns
  // the eigenvalues (the final diagonal), the eigenvectors as the columns of V, and the number of sweeps.
  function jacobi(A0) {
    const n = A0.length, A = A0.map(row => row.slice()), V = identity(n);
    const norm = frobenius(A);
    let sweeps = 0, off = 0;
    for (;;) {
      off = 0;
      for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) off += 2 * A[p][q] * A[p][q];
      off = Math.sqrt(off);
      if (norm === 0 || off <= JACOBI_TOLERANCE * norm || sweeps >= JACOBI_SWEEPS) break;
      sweeps++;
      for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) {
        const apq = A[p][q];
        if (apq === 0) continue;
        const theta = (A[q][q] - A[p][p]) / (2 * apq);
        const t = Math.abs(theta) > 1e150 ? 1 / (2 * theta)
          : (theta >= 0 ? 1 : -1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1));
        const c = 1 / Math.sqrt(t * t + 1), s = t * c;
        A[p][p] -= t * apq; A[q][q] += t * apq; A[p][q] = 0; A[q][p] = 0;
        for (let r = 0; r < n; r++) {
          if (r !== p && r !== q) {
            const arp = A[r][p], arq = A[r][q];
            A[r][p] = A[p][r] = c * arp - s * arq;
            A[r][q] = A[q][r] = s * arp + c * arq;
          }
          const vrp = V[r][p], vrq = V[r][q];
          V[r][p] = c * vrp - s * vrq;
          V[r][q] = s * vrp + c * vrq;
        }
      }
    }
    return { values: A.map((row, i) => row[i]), vectors: V, sweeps, off, norm, converged: norm === 0 || off <= JACOBI_TOLERANCE * norm };
  }

  // C^(1/2) and C^(-1/2) of a symmetric positive definite C from its eigendecomposition
  function sqrtm(C) {
    const e = jacobi(C), V = e.vectors, n = C.length;
    const build = f => V.map((_, i) => V.map((__, j) => {
      let s = 0;
      for (let k = 0; k < n; k++) s += V[i][k] * f(e.values[k]) * V[j][k];
      return s;
    }));
    return { half: build(Math.sqrt), inverseHalf: build(d => 1 / Math.sqrt(d)), sweeps: e.sweeps };
  }

  // The entry of largest magnitude, with entries within TIE_FRACTION of the largest tied and the lowest index first
  function largestIndex(v) {
    const top = Math.max(...v.map(Math.abs));
    return v.findIndex(x => Math.abs(x) >= top * (1 - TIE_FRACTION));
  }

  // The normal modes of the pair (C, L*), with C invertible and L* positive semidefinite
  function modes(C, Lstar) {
    const n = C.length, roots = sqrtm(C), X = roots.inverseHalf;
    const XLX = multiply(multiply(X, Lstar), X);
    const A = XLX.map((row, i) => row.map((x, j) => 0.5 * (x + XLX[j][i])));
    const eig = jacobi(A);
    const order = eig.values.map((_, i) => i).sort((a, b) => eig.values[a] - eig.values[b]);
    const sorted = { values: order.map(i => eig.values[i]), vectors: eig.vectors.map(row => order.map(i => row[i])) };
    const U = sorted.vectors;
    const largest = Math.max(...sorted.values.map(Math.abs));
    const list = [];
    for (let m = 0; m < n; m++) {
      const lambda = sorted.values[m], free = lambda < FREE_FRACTION * largest;
      let u = column(U, m), v = apply(X, u);
      const j = largestIndex(v);
      if (v[j] < 0) { u = u.map(x => -x); v = v.map(x => -x); for (let r = 0; r < n; r++) U[r][m] = u[r]; }
      const mode = { index: m + 1, lambda, free, omega: free ? 0 : Math.sqrt(lambda), u, v, node: j + 1 };
      mode.pattern = v.map(x => x / v[j]);                     // dimensionless, entry j exactly 1
      if (free) {
        mode.charges = apply(C, mode.pattern);                 // C/V: the node charges per volt, Q = C dPhi/dt
      } else {
        const scale = Math.sqrt(HBAR / (2 * mode.omega));
        mode.zpf = v.map(x => scale * x);                      // Wb
        mode.vzpf = mode.zpf.map(x => mode.omega * Math.abs(x)); // V
        mode.impedance = 2 * mode.zpf[j] * mode.zpf[j] / HBAR;  // ohm
      }
      list.push(mode);
    }
    // The first transformation with D_c = 1: R = U^T C^(1/2), S = U^T C^(-1/2); S R^T = 1 when the map is canonical
    const Ut = transpose(U), R = multiply(Ut, roots.half), S = multiply(Ut, X);
    const SRt = multiply(S, transpose(R));
    let residual = 0;
    for (let i = 0; i < n; i++) for (let k = 0; k < n; k++) residual = Math.max(residual, Math.abs(SRt[i][k] - (i === k ? 1 : 0)));
    return {
      C, Lstar, half: roots.half, inverseHalf: X, U, R, S, residual, modes: list,
      free: list.filter(x => x.free).length, sweeps: { C: roots.sweeps, modes: eig.sweeps }, converged: eig.converged
    };
  }

  // Any netlist: stamp, then modes (the path of the lab and of a single resonator alike)
  function analyzeNetlist(nodes, branches) {
    const { C, Lstar } = stamp(nodes, branches);
    return modes(C, Lstar);
  }

  // The lab's circuit at knob values in fF and nH (taken as given; parameters() snaps them first)
  function analyze(values) {
    return analyzeNetlist(3, netlist(values));
  }

  // ---------------------------------------------------------------------------
  // Formatting
  // ---------------------------------------------------------------------------

  // A fixed number of decimals from the exact value of the double; U+2212 for a negative value, no sign on a value
  // that rounds to zero
  function formatFixed(value, digits) {
    if (!Number.isFinite(value)) throw new RangeError('formatFixed needs a finite value');
    const s = Math.abs(value).toFixed(digits);
    return value < 0 && /[1-9]/.test(s) ? MINUS + s : s;
  }
  const formatVector = (v, digits) => v.map(x => formatFixed(x, digits)).join(', ');
  // The SDK's exp format (toExponential with the given digits), written here so that the minus of a negative
  // exponent is U+2212, as in every other readout
  const formatExponent = (value, digits) => value.toExponential(digits).replace('-', MINUS);
  const frequencyGHz = omega => omega / (2 * Math.PI) / 1e9;

  function readouts(a, shown) {
    const m = a.modes[shown - 1];
    const value = {
      'r-f1': a.modes[0].free ? '0' : formatFixed(frequencyGHz(a.modes[0].omega), DIGITS.frequency),
      'r-f2': a.modes[1].free ? '0' : formatFixed(frequencyGHz(a.modes[1].omega), DIGITS.frequency),
      'r-f3': a.modes[2].free ? '0' : formatFixed(frequencyGHz(a.modes[2].omega), DIGITS.frequency),
      'r-free': String(a.free),
      'r-residual': a.residual === 0 ? '0' : formatExponent(a.residual, RESIDUAL_FORMAT.digits),   // an exact zero prints 0
      'r-pattern': formatVector(m.pattern, DIGITS.pattern),
      'r-zpf': m.free ? NONE : formatVector(m.zpf.map(x => x / FLUX_UNIT), DIGITS.flux),
      'r-vzpf': m.free ? NONE : formatVector(m.vzpf.map(x => x / MICRO), DIGITS.voltage),
      'r-impedance': m.free ? NONE : formatFixed(m.impedance, DIGITS.impedance),
      'r-impedance-node': m.free ? NONE : String(m.node),
      'r-charges': m.free ? formatVector(m.charges.map(x => x / FEMTO), DIGITS.charge) : NONE
    };
    return READOUTS.map(([id, words, tex, unitsTex]) => {
      const item = { id, label: tex ? `${words} $${tex}$` : words, value: value[id] };
      if (id === 'r-residual') Object.assign(item, RESIDUAL_FORMAT);
      if (unitsTex && item.value !== NONE) item.units_tex = unitsTex;
      return item;
    });
  }

  // ---------------------------------------------------------------------------
  // One update
  // ---------------------------------------------------------------------------

  // The position of a setting on the axis of the second plot
  const sweepPosition = (l3, removed) => (removed === 'on' ? 1 : 1 - RANGES.l3[0] / l3);

  // The curves of the second plot at the Cc and lc of params: per point its L3 in nH (Infinity when removed), its
  // position s and the three frequencies in GHz from low to high (0 for a free coordinate). Mode shown, L3 and the
  // switch do not enter, so the view keeps one sweep while only they change.
  function sweep(params = {}) {
    const v = parameters(params), settings = [];
    const steps = Math.round((RANGES.l3[1] - RANGES.l3[0]) * GRID.l3), end = sweepPosition(RANGES.l3[1], 'off');
    for (let k = 0; k <= steps; k++) settings.push({ l3: RANGES.l3[0] + k / GRID.l3, removed: 'off' });
    for (let k = 1; k < SWEEP_TAIL; k++) settings.push({ l3: RANGES.l3[0] / ((1 - end) * (1 - k / SWEEP_TAIL) ** 2), removed: 'off' });
    settings.push({ l3: Infinity, removed: 'on' });
    const points = settings.map(p => {
      const a = analyze({ cc: v.cc, lc: v.lc, l3: p.l3, removed: p.removed });
      return { l3: p.l3, s: sweepPosition(p.l3, p.removed), f: a.modes.map(x => (x.free ? 0 : frequencyGHz(x.omega))), free: a.modes.map(x => x.free) };
    });
    return { cc: v.cc, lc: v.lc, points };
  }

  // The plotted values in display units: the frequency of each mode at the position s of the present setting, and
  // the node pattern of every mode at the three nodes, each with its style and a flag for the mode shown (which
  // changes only the emphasis)
  function plots(a, shown, s = 0) {
    return {
      frequencies: a.modes.map(x => ({ mode: x.index, f: x.free ? 0 : frequencyGHz(x.omega), s, free: x.free, shown: x.index === shown, style: MODE_STYLES[x.index - 1] })),
      modes: a.modes.map(x => ({
        mode: x.index, f: x.free ? 0 : frequencyGHz(x.omega), free: x.free, shown: x.index === shown, node: x.node,
        style: MODE_STYLES[x.index - 1], points: x.pattern.map((y, j) => [j + 1, y])
      }))
    };
  }

  function compute(params = {}) {
    const values = parameters(params), a = analyze(values);
    return {
      params: values, analysis: a, removed: values.removed === 'on', mode: values.mode,
      readouts: readouts(a, values.mode), plots: plots(a, values.mode, sweepPosition(values.l3, values.removed))
    };
  }

  return {
    MINUS, NONE, H_PLANCK, HBAR, FEMTO, NANO, FLUX_UNIT, MICRO,
    IDS, RANGES, STEPS, GRID, DEFAULTS, SWITCH, MODE_CHOICES, FIXED,
    FREE_FRACTION, TIE_FRACTION, JACOBI_TOLERANCE, JACOBI_SWEEPS,
    FREQUENCY_AXIS, PATTERN_AXIS, SWEEP_AXIS, SWEEP_TICKS, SWEEP_TAIL, MODE_STYLES, READOUTS, READOUT_IDS, DIGITS, RESIDUAL_FORMAT,
    snap, parameters, netlist, stamp, jacobi, sqrtm, largestIndex, modes, analyzeNetlist, analyze,
    transpose, multiply, apply, formatFixed, formatVector, formatExponent, frequencyGHz, readouts, plots, sweepPosition, sweep, compute
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // Three figures, each drawn at the measured width of its figure, one SVG unit per CSS pixel.
  //
  // "The circuit and its modes" is one SVG: the circuit on top, with the current values of the three knob
  // elements written beside them, and under it the node patterns of all three modes, the column of node j standing
  // exactly under node j of the circuit. In the column of node j each mode has a stem from 0 to p_m,j with its
  // marker at the tip, the three stems offset sideways so that they never overlap, and the line of each mode joins
  // its three markers. Mode m keeps the style of the model's MODE_STYLES in every panel and legend: the theme color
  // of its role, a marker shape and a line dash (m = 1 solid with circles, m = 2 dashed with squares, m = 3 dotted
  // with triangles), so that the modes differ in shape as well as in color, also in the black-only print theme. A
  // free coordinate has open markers. The mode chosen by Mode shown is drawn last and heavier; the other two stay
  // in view at a lighter weight.
  //
  // "Frequencies against the ground inductor" draws f_1, f_2 and f_3 at the present Coupling capacitance and
  // Coupling inductance over every step of Inductor to ground and on to its removal, on the model's axis uniform in
  // 1/L3 (the removed inductor, 1/L3 = 0, at the right end, labeled with the infinity sign). Each curve is in its
  // mode's style, the mode shown heavier; a dashed guide and a marker per mode stand at the present setting, with a
  // wide ring around the mode shown and an open marker at 0 for a free coordinate. The sweep depends on Cc and lc
  // only, so the view keeps it while L3, the switch or Mode shown changes. A dotted box marks the window of the
  // third figure.
  //
  // "Close-up of the crossing" draws the same curves on the same axis, uniform in 1/L3, over 12 to 30 nH and
  // 4.8 to 6.2 GHz, where f_2 and f_3 come within 0.173 GHz of each other at the defaults and meet at 16 nH without
  // the coupling capacitor: on the full axis that gap is a few pixels. Each curve keeps its points in the window and
  // one beyond each end, so that it runs on to the frame; the guide, the markers and the ring appear only while the
  // present setting lies in the window (the inductor kept, 12 to 30 nH).
  //
  // Plot text is 12 px, frames and ticks are fixed (nothing rescales while a control moves), every series is
  // clipped at its frame, and a value axis keeps 12 px between the ends of its range and the frame line, so that a
  // marker at 0 GHz or at a pattern entry of 1 is not cut. Each legend entry names its style and carries a sample
  // of it. Nothing relies on horizontal scrolling: the drawings take the width of their figure.

  const MINUS = '−';
  const FONT = 12;                                    // px
  const SYMBOL_FONT = 14;                             // px, the italic letter of an element symbol
  const ASCENT = 0.78 * FONT, DESCENT = 0.24 * FONT;  // the text box around a baseline
  const MARGIN = Object.freeze({ left: 46, right: 14, top: 10, bottom: 44 });   // the frequencies plot
  const PAD = 12;                                     // px between a value axis's range and the frame line
  const CELL_GAP = 16;
  const WIDE = '(min-width: 720px)';                  // the readouts in two columns from this viewport, one below
  const NARROW = 420;                                 // below this width a legend stacks
  const SVG_NS = 'http://www.w3.org/2000/svg';
  const STROKE = 1.5, PLATE = 2;
  const RING_R = 9, NODE_R = 3.5;
  const REMOVED_DASH = '4 3';
  const GUIDE_DASH = '3 3';                           // the present setting in the frequencies plot
  const REGION_DASH = '1 2';                          // the box of the magnified window in the frequencies plot
  const LIGHT = 0.65;                                 // the opacity of the modes not shown
  // Line, stem and marker sizes of a mode: [not shown, shown]
  const WEIGHT = Object.freeze({ line: [1.5, 2.5], stem: [1.25, 2], marker: [3.8, 5] });
  const FREQ_MARKER = 5;                              // marker size in the frequencies plot
  // The magnified window: Inductor to ground from 12 to 30 nH (on the axis uniform in 1/L3) and 4.8 to 6.2 GHz
  const ZOOM = Object.freeze({
    l3: Object.freeze([12, 30]), ticks: Object.freeze([12, 15, 17.5, 20, 25, 30]),
    f: Object.freeze([4.8, 6.2]), fTicks: Object.freeze([4.8, 5, 5.2, 5.4, 5.6, 5.8, 6, 6.2])
  });
  const TITLES = Object.freeze({ modes: 'The circuit and its modes', frequencies: 'Frequencies against the ground inductor', zoom: 'Close-up of the crossing' });

  // The node-pattern plot under the circuit
  const PATTERN = Object.freeze({ gap: 12, side: 40, inset: 34, ratio: 0.62, minH: 150, maxH: 210, bottom: 26, title: 28 });

  // Conservative advances in em for the sans text at 12 px (each at least the advance the browser draws)
  const ADVANCE = (() => {
    const a = { ' ': 0.3, '.': 0.32, ',': 0.32, '(': 0.4, ')': 0.4, '-': 0.42, '−': 0.68, '=': 0.62, '⁻': 0.45, '∞': 0.9,
      '¹': 0.45, '⁶': 0.45, i: 0.28, j: 0.28, l: 0.28, f: 0.4, r: 0.42, t: 0.42, m: 0.92, w: 0.86, I: 0.36, W: 1.0 };
    for (const c of '0123456789') a[c] = 0.66;
    return a;
  })();
  const advance = c => (ADVANCE[c] !== undefined ? ADVANCE[c] : c >= 'A' && c <= 'Z' ? 0.74 : 0.62);
  const textWidth = (s, px = FONT) => [...String(s)].reduce((w, c) => w + advance(c) * px, 0);

  const tickText = v => (v === 0 ? '0' : (v < 0 ? MINUS : '') + String(Number(Math.abs(v).toPrecision(12))));
  const r2 = v => String(Math.round(v * 100) / 100 + 0);
  const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
  const clamp = (x, lo, hi) => Math.min(hi, Math.max(lo, x));
  const paint = style => `var(--plot-${style.role})`;

  // A marker centered at (x, y) of size r: a circle of radius r, a square of half side 0.88 r, or an equilateral
  // triangle pointing up with circumradius 1.25 r (the three have about the same area)
  function marker(shape, x, y, r, attrs) {
    const at = `data-cx="${r2(x)}" data-cy="${r2(y)}" data-shape="${shape}"${attrs ? ' ' + attrs : ''}`;
    if (shape === 'circle') return `<circle cx="${r2(x)}" cy="${r2(y)}" r="${r2(r)}" ${at}/>`;
    if (shape === 'square') {
      const h = 0.88 * r;
      return `<rect x="${r2(x - h)}" y="${r2(y - h)}" width="${r2(2 * h)}" height="${r2(2 * h)}" ${at}/>`;
    }
    const R = 1.25 * r, s = R * Math.sqrt(3) / 2;
    return `<path d="M${r2(x)} ${r2(y - R)}L${r2(x + s)} ${r2(y + R / 2)}L${r2(x - s)} ${r2(y + R / 2)}Z" ${at}/>`;
  }

  // ---------------------------------------------------------------------------
  // The circuit (the top of the first figure)
  // ---------------------------------------------------------------------------

  // Rows (px) and the smallest horizontal distances of the drawing; the extra width goes to the two couplings
  const ROW = Object.freeze({ knob1: 14, knob2: 30, node: 38, rail: 48, mid: 100, ground: 152, height: 180 });
  const SPAN = Object.freeze({ left: 31, d1: 24, s12: 86, s23: 86, d3: 24, right: 31, side: 8, max: 560 });
  const PLATE_HALF = 11, PLATE_GAP = 4, COIL_HALF = 24, BUMP = 6;

  function schematicLayout(width) {
    const w = Math.max(1, Math.round(width));
    const need = SPAN.left + SPAN.d1 + SPAN.s12 + SPAN.s23 + SPAN.d3 + SPAN.right;
    const span = Math.min(SPAN.max, Math.max(1, w - 2 * SPAN.side));
    const scale = Math.min(1, span / need), extra = Math.max(0, span - need);
    const x0 = (w - span) / 2;
    const xC1 = x0 + SPAN.left * scale;
    const xN1 = xC1 + SPAN.d1 * scale + 0.1 * extra;
    const xN2 = xN1 + SPAN.s12 * scale + 0.4 * extra;
    const xN3 = xN2 + SPAN.s23 * scale + 0.4 * extra;
    const xC3 = xN3 + SPAN.d3 * scale + 0.1 * extra;
    return { width: w, height: ROW.height, xC1, xN1, xN2, xN3, xC3, scale };
  }

  // A symbol label: an italic letter and an upright subscript, anchored at x (start, middle or end)
  function symbolLabel(letter, sub, x, baseline, anchor, out, id) {
    const w = textWidth(letter, SYMBOL_FONT) * 0.95 + textWidth(sub);
    const xs = anchor === 'end' ? x - w : anchor === 'middle' ? x - w / 2 : x;
    out.boxes.push({ kind: 'symbol', id, text: letter + sub, x0: xs, x1: xs + w, y0: baseline - 0.78 * SYMBOL_FONT, y1: baseline + 4 + DESCENT });
    return `<text x="${r2(xs)}" y="${baseline}" data-label="${id}"><tspan font-style="italic" font-size="${SYMBOL_FONT}">${esc(letter)}</tspan><tspan font-size="${FONT}" dy="4">${esc(sub)}</tspan></text>`;
  }
  function plainLabel(text, x, baseline, anchor, out, id, kind = 'value') {
    const w = textWidth(text);
    const xs = anchor === 'middle' ? x - w / 2 : anchor === 'end' ? x - w : x;
    out.boxes.push({ kind, id, text, x0: xs, x1: xs + w, y0: baseline - ASCENT, y1: baseline + DESCENT });
    return `<text x="${r2(x)}" y="${baseline}" text-anchor="${anchor}" data-label="${id}">${esc(text)}</text>`;
  }
  // The value of a knob element as drawn: the snapped knob value and its unit
  const valueText = (v, unit) => `${String(Number(v.toPrecision(12)))} ${unit}`;

  // Vertical elements between the rail and the ground wire at x; horizontal ones on the rail centered at cx
  function capacitorV(x, out, id) {
    const a = ROW.mid - PLATE_GAP, b = ROW.mid + PLATE_GAP;
    out.bodies.push({ id, x0: x - PLATE_HALF, x1: x + PLATE_HALF, y0: a - 1, y1: b + 1 });
    return `<path d="M${r2(x)} ${ROW.rail}V${a}M${r2(x)} ${b}V${ROW.ground}" stroke-width="${STROKE}"/>` +
      `<path d="M${r2(x - PLATE_HALF)} ${a}H${r2(x + PLATE_HALF)}M${r2(x - PLATE_HALF)} ${b}H${r2(x + PLATE_HALF)}" stroke-width="${PLATE}"/>`;
  }
  function inductorV(x, out, id, dash) {
    const a = ROW.mid - COIL_HALF, b = ROW.mid + COIL_HALF, step = (b - a) / 4;
    let d = `M${r2(x)} ${ROW.rail}V${a}`;
    for (let k = 0; k < 4; k++) d += `A${BUMP} ${step / 2} 0 0 1 ${r2(x)} ${r2(a + step * (k + 1))}`;
    d += `V${ROW.ground}`;
    out.bodies.push({ id, x0: x - 1, x1: x + BUMP + 1, y0: a, y1: b });
    return `<path d="${d}" stroke-width="${STROKE}"${dash ? ` stroke-dasharray="${dash}" data-removed="true"` : ''}/>`;
  }
  function capacitorH(xa, cx, xb, out, id) {
    const a = cx - PLATE_GAP, b = cx + PLATE_GAP;
    out.bodies.push({ id, x0: a - 1, x1: b + 1, y0: ROW.rail - PLATE_HALF, y1: ROW.rail + PLATE_HALF });
    return `<path d="M${r2(xa)} ${ROW.rail}H${r2(a)}M${r2(b)} ${ROW.rail}H${r2(xb)}" stroke-width="${STROKE}"/>` +
      `<path d="M${r2(a)} ${ROW.rail - PLATE_HALF}V${ROW.rail + PLATE_HALF}M${r2(b)} ${ROW.rail - PLATE_HALF}V${ROW.rail + PLATE_HALF}" stroke-width="${PLATE}"/>`;
  }
  function inductorH(xa, cx, xb, out, id) {
    const a = cx - COIL_HALF, b = cx + COIL_HALF, step = (b - a) / 4;
    let d = `M${r2(xa)} ${ROW.rail}H${r2(a)}`;
    for (let k = 0; k < 4; k++) d += `A${step / 2} ${BUMP} 0 0 1 ${r2(a + step * (k + 1))} ${ROW.rail}`;
    d += `H${r2(xb)}`;
    out.bodies.push({ id, x0: a, x1: b, y0: ROW.rail - BUMP - 1, y1: ROW.rail + 1 });
    return `<path d="${d}" stroke-width="${STROKE}"/>`;
  }

  // The circuit as SVG content (no svg element), with the knob elements labeled by symbol and current value
  function schematicContent(L, params) {
    const out = { boxes: [], bodies: [] }, removed = params.removed === 'on';
    const { xC1, xN1, xN2, xN3, xC3 } = L;
    let wires = '', labels = '';
    // the rail pieces that are bare wire: node 1 to its capacitor c10, node 3 to c30
    wires += `<path d="M${r2(xC1)} ${ROW.rail}H${r2(xN1)}M${r2(xN3)} ${ROW.rail}H${r2(xC3)}" stroke-width="${STROKE}"/>`;
    wires += capacitorH(xN1, (xN1 + xN2) / 2, xN2, out, 'cc');
    wires += inductorH(xN2, (xN2 + xN3) / 2, xN3, out, 'lc');
    wires += capacitorV(xC1, out, 'c10') + inductorV(xN1, out, 'l10') + capacitorV(xN2, out, 'c20') +
      inductorV(xN3, out, 'l3', removed ? REMOVED_DASH : null) + capacitorV(xC3, out, 'c30');
    // the ground wire and one ground symbol below node 2, labeled 0
    const g = ROW.ground;
    wires += `<path d="M${r2(xC1)} ${g}H${r2(xC3)}M${r2(xN2)} ${g}V${g + 8}" stroke-width="${STROKE}"/>`;
    wires += `<path d="M${r2(xN2 - 11)} ${g + 8}H${r2(xN2 + 11)}M${r2(xN2 - 7)} ${g + 13}H${r2(xN2 + 7)}M${r2(xN2 - 3)} ${g + 18}H${r2(xN2 + 3)}" stroke-width="${STROKE}"/>`;
    out.bodies.push({ id: 'ground', x0: xN2 - 11, x1: xN2 + 11, y0: g, y1: g + 19 });
    let dots = '';
    for (const [n, x] of [[1, xN1], [2, xN2], [3, xN3]]) {
      dots += `<circle cx="${r2(x)}" cy="${ROW.rail}" r="${NODE_R}" data-node="${n}"/>`;
      out.bodies.push({ id: `node-${n}`, x0: x - NODE_R, x1: x + NODE_R, y0: ROW.rail - NODE_R, y1: ROW.rail + NODE_R });
      labels += plainLabel(String(n), x, ROW.node, 'middle', out, `node-${n}`, 'node');
    }
    labels += plainLabel('0', xN2 + 15, g + 17, 'start', out, 'node-0', 'node');
    // the knob elements: symbol, then the current value below it
    const m12 = (xN1 + xN2) / 2, m23 = (xN2 + xN3) / 2;
    labels += symbolLabel('C', 'c', m12, ROW.knob1, 'middle', out, 'cc') + plainLabel(valueText(params.cc, 'fF'), m12, ROW.knob2, 'middle', out, 'cc');
    labels += symbolLabel('l', 'c', m23, ROW.knob1, 'middle', out, 'lc') + plainLabel(valueText(params.lc, 'nH'), m23, ROW.knob2, 'middle', out, 'lc');
    labels += symbolLabel('L', '3', xN3 - 9, ROW.mid + 14, 'end', out, 'l3') +
      plainLabel(removed ? 'removed' : valueText(params.l3, 'nH'), xN3 - 9, ROW.mid + 29, 'end', out, 'l3');
    // the fixed elements by their symbols (their values are in the card and the note)
    labels += symbolLabel('C', '1', xC1 - PLATE_HALF - 4, ROW.mid + 4, 'end', out, 'c10');
    labels += symbolLabel('L', '1', xN1 + BUMP + 6, ROW.mid + 4, 'start', out, 'l10');
    labels += symbolLabel('C', '2', xN2 + PLATE_HALF + 4, ROW.mid + 4, 'start', out, 'c20');
    labels += symbolLabel('C', '3', xC3 + PLATE_HALF + 4, ROW.mid + 4, 'start', out, 'c30');
    const content = `<g fill="none" stroke="var(--text)" stroke-linecap="round" class="lab-schematic-wires">${wires}</g>` +
      `<g fill="var(--text)" stroke="none" class="lab-schematic-nodes">${dots}</g>` +
      `<g fill="var(--text)" stroke="none" style="font:${FONT}px var(--sans)" class="lab-schematic-labels">${labels}</g>`;
    return { content, boxes: out.boxes, bodies: out.bodies };
  }

  // ---------------------------------------------------------------------------
  // The node patterns (the bottom of the first figure)
  // ---------------------------------------------------------------------------

  // The frame under the circuit: its columns at the node positions of the circuit, its sides the same distance
  // from nodes 1 and 3, the values -1 to 1 with 12 px inside the frame at both ends
  function patternFrame(L) {
    const g = Math.min(PATTERN.inset, L.xN1 - PATTERN.side);
    const left = L.xN1 - g, right = L.xN3 + g, fw = right - left;
    const top = ROW.height + PATTERN.gap;
    const fh = Math.round(clamp(fw * PATTERN.ratio, PATTERN.minH, PATTERN.maxH)), bottom = top + fh;
    const nodeX = [L.xN1, L.xN2, L.xN3], spacing = L.xN2 - L.xN1;
    const ay = bottom - PAD, by = top + PAD;
    return {
      left, right, top, bottom, fw, fh, height: bottom + PATTERN.bottom, nodeX,
      offset: clamp(0.11 * spacing, 7, 12),
      X: j => nodeX[j - 1], Y: p => ay + (by - ay) * (p + 1) / 2
    };
  }

  function patternAxes(f, boxes) {
    let s = '<g class="plot-axis">';
    for (const t of [-1, -0.5, 0, 0.5, 1]) {
      const y = f.Y(t);
      s += `<path d="M${r2(f.left)} ${r2(y)}H${r2(f.right)}" class="plot-grid" fill="none"/>`;
      if (Math.abs(t) === 0.5) continue;
      const label = tickText(t), w = textWidth(label);
      s += `<text x="${r2(f.left - 6)}" y="${r2(y + 4)}" text-anchor="end" font-size="${FONT}" data-tick="y">${esc(label)}</text>`;
      boxes.push({ kind: 'tick', text: label, x0: f.left - 6 - w, x1: f.left - 6, y0: y + 4 - ASCENT, y1: y + 4 + DESCENT });
    }
    for (let j = 1; j <= 3; j++) {
      const x = f.X(j), label = `node ${j}`, w = textWidth(label);
      s += `<path d="M${r2(x)} ${r2(f.top)}V${r2(f.bottom)}" class="plot-grid" fill="none" data-column="${j}"/>`;
      s += `<text x="${r2(x)}" y="${r2(f.bottom + 17)}" text-anchor="middle" font-size="${FONT}" data-tick="x">${esc(label)}</text>`;
      boxes.push({ kind: 'tick', text: label, x0: x - w / 2, x1: x + w / 2, y0: f.bottom + 17 - ASCENT, y1: f.bottom + 17 + DESCENT });
    }
    s += `<path d="M${r2(f.left)} ${r2(f.top)}V${r2(f.bottom)}H${r2(f.right)}V${r2(f.top)}H${r2(f.left)}" fill="none"/>`;
    // the zero line of the stems, solid in the frame's paint, so that a sign or a zero entry reads against it
    s += `<path d="M${r2(f.left)} ${r2(f.Y(0))}H${r2(f.right)}" fill="none" data-zero="y"/>`;
    const title = 'node pattern', wy = textWidth(title), cy = f.top + f.fh / 2, tx = f.left - PATTERN.title;
    s += `<text x="0" y="0" text-anchor="middle" font-size="${FONT}" data-axis="y" transform="translate(${r2(tx)} ${r2(cy)}) rotate(-90)">${esc(title)}</text>`;
    boxes.push({ kind: 'axis', text: title, x0: tx - ASCENT, x1: tx + DESCENT, y0: cy - wy / 2, y1: cy + wy / 2 });
    return s + '</g>';
  }

  // One mode: the line through its three markers, a stem from 0 to each entry, and the markers on top; a free
  // coordinate has open markers. The mode shown is heavier and fully opaque.
  function modeSeries(mode, f) {
    const st = mode.style, k = mode.shown ? 1 : 0, color = paint(st), off = (mode.mode - 2) * f.offset, y0 = f.Y(0);
    const pts = mode.points.map(([j, p]) => [f.X(j) + off, f.Y(p), j, p]);
    const dash = st.dash ? ` stroke-dasharray="${st.dash}"` : '';
    const common = `data-role="${st.role}" data-mode="${mode.mode}" data-shown="${mode.shown}"${mode.shown ? '' : ` opacity="${LIGHT}"`}`;
    const line = `<path d="M${pts.map(([x, y]) => `${r2(x)} ${r2(y)}`).join('L')}" fill="none"/>`;
    const stems = pts.map(([x, y, j]) => `<path d="M${r2(x)} ${r2(y0)}V${r2(y)}" fill="none" data-node="${j}"/>`).join('');
    const marks = pts.map(([x, y, j]) => marker(st.marker, x, y, WEIGHT.marker[k], `data-node="${j}"`)).join('');
    const fill = mode.free ? 'var(--panel)' : color;
    return `<g class="plot-series" data-series="line-${mode.mode}" data-series-kind="line" ${common} stroke="${color}" stroke-width="${WEIGHT.line[k]}" stroke-linejoin="round"${dash} fill="none">${line}</g>` +
      `<g class="plot-series" data-series="stems-${mode.mode}" data-series-kind="stem" ${common} stroke="${color}" stroke-width="${WEIGHT.stem[k]}" fill="none">${stems}</g>` +
      `<g class="plot-series" data-series="markers-${mode.mode}" data-series-kind="marker" ${common} fill="${fill}" stroke="${color}" stroke-width="${mode.free ? 1.75 : 1}" data-free="${mode.free}">${marks}</g>`;
  }

  // The whole first figure: the circuit, then the node patterns under its nodes
  function modesMarkup(width, last, uid) {
    const L = schematicLayout(width), sch = schematicContent(L, last.params), f = patternFrame(L), boxes = [];
    const axes = patternAxes(f, boxes);
    // the mode shown is drawn last, on top of the other two
    const order = [...last.plots.modes].sort((a, b) => (a.shown === b.shown ? a.mode - b.mode : a.shown ? 1 : -1));
    const clip = `${uid}-clip`;
    const aria = 'The circuit, and under its nodes the node pattern of every mode';
    const svg = `<svg xmlns="${SVG_NS}" viewBox="0 0 ${L.width} ${f.height}" width="100%" role="img" aria-label="${aria}" data-output="modes" data-ground-inductor="${last.removed ? 'removed' : 'kept'}">` +
      `<defs><clipPath id="${clip}"><rect x="${r2(f.left)}" y="${r2(f.top)}" width="${r2(f.fw)}" height="${r2(f.fh)}"/></clipPath></defs>` +
      `<g class="lab-schematic" data-part="schematic">${sch.content}</g>` +
      axes + `<g clip-path="url(#${clip})">${order.map(m => modeSeries(m, f)).join('')}</g></svg>`;
    return { svg, layout: L, frame: f, width: L.width, height: f.height, boxes: [...sch.boxes, ...boxes], labelBoxes: sch.boxes, plotBoxes: boxes, bodies: sch.bodies };
  }

  // ---------------------------------------------------------------------------
  // The frequencies plot
  // ---------------------------------------------------------------------------

  function frequencySpec(model) {
    const labels = model.SWEEP_TICKS.map(l3 => (l3 === Infinity ? '∞' : String(l3)));
    return Object.freeze({
      id: 'frequencies', title: TITLES.frequencies, x: model.SWEEP_AXIS, xPad: PAD, y: model.FREQUENCY_AXIS, yPad: PAD,
      xTicks: model.SWEEP_TICKS.map(l3 => model.sweepPosition(l3, l3 === Infinity ? 'on' : 'off')), xLabels: labels,
      yTicks: [0, 2, 4, 6, 8, 10, 12, 14], yLabeled: [0, 2, 4, 6, 8, 10, 12, 14], xTitle: 'inductor to ground (nH)', yTitle: 'frequency (GHz)',
      ratio: 0.6, minH: 170, maxH: 250
    });
  }
  function zoomSpec(model) {
    const at = l3 => model.sweepPosition(l3, 'off');
    return Object.freeze({
      id: 'zoom', title: TITLES.zoom, x: Object.freeze(ZOOM.l3.map(at)), xPad: PAD, y: ZOOM.f, yPad: PAD,
      xTicks: ZOOM.ticks.map(at), xLabels: ZOOM.ticks.map(String), yTicks: ZOOM.fTicks, yLabeled: ZOOM.fTicks, yLabels: ZOOM.fTicks.map(v => v.toFixed(1)),
      xTitle: 'inductor to ground (nH)', yTitle: 'frequency (GHz)', ratio: 0.6, minH: 170, maxH: 250
    });
  }

  // The frame of the frequencies plot at the width w: margins, frame size and the data transforms
  function frameAt(spec, width) {
    const w = Math.max(1, Math.round(width));
    const fw = Math.max(40, w - MARGIN.left - MARGIN.right);
    const fh = Math.round(Math.min(spec.maxH, Math.max(spec.minH, fw * spec.ratio)));
    const left = MARGIN.left, top = MARGIN.top, right = left + fw, bottom = top + fh;
    const [x0, x1] = spec.x, [y0, y1] = spec.y;
    const ax = left + spec.xPad, bx = right - spec.xPad, ay = bottom - spec.yPad, by = top + spec.yPad;
    return {
      width: w, height: bottom + MARGIN.bottom, left, top, right, bottom, fw, fh,
      X: x => ax + (bx - ax) * (x - x0) / (x1 - x0), Y: y => ay + (by - ay) * (y - y0) / (y1 - y0)
    };
  }

  // The axes, ticks, grid and titles of a frame, with the text boxes (estimated) for the checks
  function axesMarkup(spec, f, boxes) {
    let s = '<g class="plot-axis">';
    spec.xTicks.forEach((t, k) => {
      const x = f.X(t), label = spec.xLabels ? spec.xLabels[k] : tickText(t), w = textWidth(label);
      s += `<path d="M${r2(x)} ${f.top}V${f.bottom}" class="plot-grid" fill="none"/>`;
      s += `<text x="${r2(x)}" y="${f.bottom + 17}" text-anchor="middle" font-size="${FONT}" data-tick="x">${esc(label)}</text>`;
      boxes.push({ kind: 'tick', text: label, x0: x - w / 2, x1: x + w / 2, y0: f.bottom + 17 - ASCENT, y1: f.bottom + 17 + DESCENT });
    });
    spec.yTicks.forEach((t, k) => {
      const y = f.Y(t), label = spec.yLabels ? spec.yLabels[k] : tickText(t), w = textWidth(label);
      s += `<path d="M${f.left} ${r2(y)}H${f.right}" class="plot-grid" fill="none"/>`;
      if (!spec.yLabeled.includes(t)) return;
      s += `<text x="${f.left - 6}" y="${r2(y + 4)}" text-anchor="end" font-size="${FONT}" data-tick="y">${esc(label)}</text>`;
      boxes.push({ kind: 'tick', text: label, x0: f.left - 6 - w, x1: f.left - 6, y0: y + 4 - ASCENT, y1: y + 4 + DESCENT });
    });
    s += `<path d="M${f.left} ${f.top}V${f.bottom}H${f.right}V${f.top}H${f.left}" fill="none"/>`;
    const wx = textWidth(spec.xTitle), cx = f.left + f.fw / 2;
    s += `<text x="${r2(cx)}" y="${f.bottom + 36}" text-anchor="middle" font-size="${FONT}" data-axis="x">${esc(spec.xTitle)}</text>`;
    boxes.push({ kind: 'axis', text: spec.xTitle, x0: cx - wx / 2, x1: cx + wx / 2, y0: f.bottom + 36 - ASCENT, y1: f.bottom + 36 + DESCENT });
    // the y title, rotated about (13, middle of the frame): its box runs along y
    const wy = textWidth(spec.yTitle), cy = f.top + f.fh / 2;
    s += `<text x="0" y="0" text-anchor="middle" font-size="${FONT}" data-axis="y" transform="translate(13 ${r2(cy)}) rotate(-90)">${esc(spec.yTitle)}</text>`;
    boxes.push({ kind: 'axis', text: spec.yTitle, x0: 13 - ASCENT, x1: 13 + DESCENT, y0: cy - wy / 2, y1: cy + wy / 2 });
    return s + '</g>';
  }

  // The curves of the three modes over the sweep, the mode shown last and heavier; then the guide at the present
  // setting, a marker per mode on it (open at 0 for a free coordinate) and the ring around the mode shown. With a
  // region, the dotted box of that window first; with a window [s0, s1], only the points inside it and one beyond
  // each end, and the guide, markers and ring only while the present setting lies inside (their groups stay, empty).
  function frequencyMarkup(points, curves, f, { region = null, window = null } = {}) {
    const at = points[0].s, xs = f.X(at);
    const inside = !window || (at >= window[0] - 1e-12 && at <= window[1] + 1e-12);
    let body = '';
    if (region) {
      const [x0, x1, y0, y1] = [f.X(region[0]), f.X(region[1]), f.Y(region[2]), f.Y(region[3])];
      body += `<g class="plot-series" data-series="region" data-series-kind="region" data-role="bound" stroke="var(--plot-bound)" stroke-width="1.25" stroke-dasharray="${REGION_DASH}" fill="none"><path d="M${r2(x0)} ${r2(y0)}H${r2(x1)}V${r2(y1)}H${r2(x0)}Z" fill="none"/></g>`;
    }
    body += `<g class="plot-series" data-series="setting" data-series-kind="guide" data-role="bound" stroke="var(--plot-bound)" stroke-width="1" stroke-dasharray="${GUIDE_DASH}" fill="none">${inside ? `<path d="M${r2(xs)} ${r2(f.top)}V${r2(f.bottom)}" fill="none"/>` : ''}</g>`;
    let pts = curves.points;
    if (window) {
      const first = pts.findIndex(q => q.s >= window[0] - 1e-12);
      let last = pts.length - 1;
      while (last > 0 && pts[last].s > window[1] + 1e-12) last--;
      pts = pts.slice(Math.max(0, first - 1), Math.min(pts.length, last + 2));
    }
    const order = [...points].sort((a, b) => (a.shown === b.shown ? a.mode - b.mode : a.shown ? 1 : -1));
    for (const p of order) {
      const st = p.style, k = p.shown ? 1 : 0, color = paint(st), dash = st.dash ? ` stroke-dasharray="${st.dash}"` : '';
      const d = pts.map(q => `${r2(f.X(q.s))} ${r2(f.Y(q.f[p.mode - 1]))}`).join('L');
      body += `<g class="plot-series" data-series="curve-${p.mode}" data-series-kind="line" data-role="${st.role}" data-mode="${p.mode}" data-shown="${p.shown}"${p.shown ? '' : ` opacity="${LIGHT}"`} stroke="${color}" stroke-width="${WEIGHT.line[k]}" stroke-linejoin="round"${dash} fill="none"><path d="M${d}" fill="none"/></g>`;
    }
    let ring = '';
    for (const p of points) {
      const st = p.style, color = paint(st), y = f.Y(p.f);
      body += `<g class="plot-series" data-series="marker-${p.mode}" data-series-kind="marker" data-role="${st.role}" data-mode="${p.mode}" fill="${p.free ? 'var(--panel)' : color}" stroke="${color}" stroke-width="${p.free ? 1.75 : 1}" data-free="${p.free}">${inside ? marker(st.marker, xs, y, FREQ_MARKER, `data-mode="${p.mode}"`) : ''}</g>`;
      if (p.shown && inside) ring = `<circle cx="${r2(xs)}" cy="${r2(y)}" r="${RING_R}" data-mode="${p.mode}"/>`;
    }
    return body + `<g class="plot-series" data-series="shown" data-series-kind="ring" data-role="bound" stroke="var(--plot-bound)" stroke-width="${STROKE}" fill="none">${ring}</g>`;
  }

  function plotMarkup(spec, width, body, uid) {
    const f = frameAt(spec, width), boxes = [];
    const clip = `${uid}-clip`;
    const svg = `<svg xmlns="${SVG_NS}" viewBox="0 0 ${f.width} ${f.height}" width="100%" role="img" aria-label="${esc(spec.title)}" data-output="${spec.id}">` +
      `<defs><clipPath id="${clip}"><rect x="${f.left}" y="${f.top}" width="${f.fw}" height="${f.fh}"/></clipPath></defs>` +
      axesMarkup(spec, f, boxes) + `<g clip-path="url(#${clip})">${body(f)}</g></svg>`;
    return { svg, frame: f, width: f.width, height: f.height, boxes };
  }

  // ---------------------------------------------------------------------------
  // Legends
  // ---------------------------------------------------------------------------

  const frequencyLabel = p => (p.free ? `m = ${p.mode}, free, 0 GHz` : `m = ${p.mode}, ${p.f.toFixed(3)} GHz`);

  function legendEntries(r) {
    return {
      modes: [
        ...r.plots.modes.map(p => ({ kind: 'mode', style: p.style, free: p.free, shown: p.shown, label: frequencyLabel(p) + (p.shown ? ' (shown)' : '') })),
        { kind: 'dashed', label: 'removed inductor (dashed)' }
      ],
      frequencies: [
        { kind: 'guide', label: 'present setting (dashed line)' },
        { kind: 'ring', label: 'mode shown (wide ring)' },
        { kind: 'open', label: 'free coordinate (open marker)' },
        { kind: 'region', label: 'close-up (dotted box)' }
      ],
      zoom: [
        { kind: 'guide', label: 'present setting (dashed line)' },
        { kind: 'ring', label: 'mode shown (wide ring)' }
      ]
    };
  }

  function legendMarkup(entries) {
    return entries.map(e => {
      let sample;
      if (e.kind === 'mode') {
        const k = e.shown ? 1 : 0, color = paint(e.style), dash = e.style.dash ? ` stroke-dasharray="${e.style.dash}"` : '';
        sample = `<path d="M1 6H29" stroke="${color}" stroke-width="${WEIGHT.line[k]}"${dash} fill="none"/>` +
          `<g fill="${e.free ? 'var(--panel)' : color}" stroke="${color}" stroke-width="${e.free ? 1.75 : 1}">${marker(e.style.marker, 15, 6, WEIGHT.marker[k])}</g>`;
      } else if (e.kind === 'dashed') {
        sample = `<path d="M1 6H29" stroke="var(--text)" stroke-width="${STROKE}" stroke-dasharray="${REMOVED_DASH}" fill="none"/>`;
      } else if (e.kind === 'guide') {
        sample = `<path d="M15 0V12" stroke="var(--plot-bound)" stroke-width="1" stroke-dasharray="${GUIDE_DASH}" fill="none"/>`;
      } else if (e.kind === 'region') {
        sample = `<path d="M3 1H27V11H3Z" stroke="var(--plot-bound)" stroke-width="1.25" stroke-dasharray="${REGION_DASH}" fill="none"/>`;
      } else if (e.kind === 'ring') {
        sample = `<circle cx="15" cy="6" r="5.5" fill="none" stroke="var(--plot-bound)" stroke-width="${STROKE}"/><circle cx="15" cy="6" r="2.75" fill="var(--text)"/>`;
      } else {
        sample = `<circle cx="15" cy="6" r="3.5" fill="none" stroke="var(--text)" stroke-width="1.75"/>`;
      }
      return `<span class="legend-item"><svg xmlns="${SVG_NS}" width="30" height="14" viewBox="0 -1 30 14" style="width:30px;height:14px;flex:0 0 30px;display:inline-block" aria-hidden="true" focusable="false">${sample}</svg><span>${esc(e.label)}</span></span>`;
    }).join('');
  }

  // ---------------------------------------------------------------------------
  // Mount
  // ---------------------------------------------------------------------------

  StudyLab.register('circuit-normal-modes', function mount(root, ctx) {
    const model = ctx.model;
    const doc = root.ownerDocument || document;
    const make = (tag, parent, className) => {
      const e = doc.createElement(tag);
      if (className) e.className = className;
      if (parent) parent.appendChild(e);
      return e;
    };
    const SPEC = frequencySpec(model), ZSPEC = zoomSpec(model), REGION = Object.freeze([...ZSPEC.x, ...ZSPEC.y]);
    const layout = ctx.layout(root);
    ctx.controls.fromCard(layout.controls);

    // The circuit with its modes across the full width; under it the frequencies and the magnified window, side by
    // side where both get 300 px, else one under the other
    const grid = make('div', layout.plots, 'lab-plot-row');
    Object.assign(grid.style, { display: 'flex', flexWrap: 'wrap', gap: `0 ${CELL_GAP}px`, alignItems: 'flex-start' });
    const host = typeof window !== 'undefined' ? window : null;
    const wide = host && typeof host.matchMedia === 'function' ? host.matchMedia(WIDE) : null;
    const panels = ['modes', 'frequencies', 'zoom'].map(id => {
      const title = TITLES[id], cell = make('div', grid, 'lab-plot-cell');
      Object.assign(cell.style, { flex: id === 'modes' ? '1 1 100%' : '1 1 300px', minWidth: '0' });
      const figure = make('figure', cell, 'study-plot');
      Object.assign(figure.style, { overflowX: 'hidden' });
      const caption = make('figcaption', figure, 'plot-title');
      caption.textContent = title;
      const holder = make('div', figure, 'plot-svg');
      const legend = make('div', figure, 'plot-legend');
      legend.style.fontSize = '12px';
      return { id, title, cell, figure, holder, legend, width: 0, markup: null, shownSvg: null, shownLegend: null };
    });
    const widthOf = node => (node && typeof node.getBoundingClientRect === 'function' ? node.getBoundingClientRect().width : 0);

    let destroyed = false, last = null, legends = null, curves = null;
    function render(p) {
      if (!last) return;
      p.width = Math.round(widthOf(p.figure) || widthOf(p.cell) || 600);
      const uid = `${ctx.id}-${p.id}`;
      const points = last.plots.frequencies;
      p.markup = p.id === 'modes' ? modesMarkup(p.width, last, uid)
        : p.id === 'frequencies' ? plotMarkup(SPEC, p.width, f => frequencyMarkup(points, curves, f, { region: REGION }), uid)
          : plotMarkup(ZSPEC, p.width, f => frequencyMarkup(points, curves, f, { window: ZSPEC.x }), uid);
      if (p.markup.svg !== p.shownSvg) { p.holder.innerHTML = p.markup.svg; p.shownSvg = p.markup.svg; }
      const legend = legendMarkup(legends[p.id]);
      if (legend !== p.shownLegend) { p.legend.innerHTML = legend; p.shownLegend = legend; }
      p.legend.style.flexDirection = p.width < NARROW ? 'column' : 'row';
    }
    const observers = panels.map(p => {
      if (typeof ResizeObserver !== 'function') return null;
      const o = new ResizeObserver(() => { if (!destroyed && Math.round(widthOf(p.figure)) !== p.width) render(p); });
      o.observe(p.figure);
      return o;
    });
    const onResize = () => { for (const p of panels) if (Math.round(widthOf(p.figure)) !== p.width) render(p); };
    if (!observers.some(Boolean) && host && typeof host.addEventListener === 'function') host.addEventListener('resize', onResize);

    function draw() {
      if (destroyed) return;
      last = model.compute(ctx.state.all());
      // the sweep depends on Coupling capacitance and Coupling inductance alone
      if (!curves || curves.cc !== last.params.cc || curves.lc !== last.params.lc) curves = model.sweep(last.params);
      legends = legendEntries(last);
      for (const p of panels) render(p);
      ctx.readouts(layout.readouts, last.readouts);
      // The readouts in two columns from a 720 px viewport, one below it
      const group = layout.readouts && typeof layout.readouts.querySelector === 'function' ? layout.readouts.querySelector(':scope > .readout-items') : null;
      if (group) Object.assign(group.style, { display: 'grid', gridTemplateColumns: wide && wide.matches ? 'repeat(2, minmax(0, 1fr))' : 'minmax(0, 1fr)', gap: '14px 20px' });
    }

    const unsubscribe = ctx.state.onChange(draw);
    if (wide && typeof wide.addEventListener === 'function') wide.addEventListener('change', draw);
    draw();
    return {
      destroy() {
        destroyed = true;
        unsubscribe();
        for (const o of observers) if (o) o.disconnect();
        if (host && typeof host.removeEventListener === 'function') host.removeEventListener('resize', onResize);
        if (wide && typeof wide.removeEventListener === 'function') wide.removeEventListener('change', draw);
        last = null;
      },
      // For the checks: the panels, the spec, the last update and the text estimate
      resize: onResize,
      panels, SPEC, ZSPEC, ZOOM, MARGIN, FONT, SYMBOL_FONT, PAD, ASCENT, DESCENT, WIDE, NARROW, ROW, SPAN, PATTERN, WEIGHT, LIGHT,
      textWidth, tickText, frameAt, schematicLayout, patternFrame, modesMarkup, legendEntries,
      get last() { return last; },
      get curves() { return curves; }
    };
  });
})();

}).call(window);
