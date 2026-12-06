/* cooper-pair-box-spectrum: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['cooper-pair-box-spectrum'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // The Cooper pair box in the charge basis (the result box of section 20.3), made interactive. One junction on
  // an island with only capacitance around it and no external flux. In units of E_C = e^2/2C_Sigma, with the
  // ratio r = E_J/E_C and the gate charge n_g = C_g V_g/2e in Cooper pairs, on the charge states |n>, |n| <= N
  // (n the number of Cooper pairs on the island):
  //   H/E_C = 4 (n - n_g)^2 on the diagonal, -r/2 on the two off-diagonals,
  // a real symmetric tridiagonal matrix of size 2N + 1 (the hopping -E_J cos(phi) = -(E_J/2) sum_n (|n+1><n| + h.c.)).
  // Levels by Sturm bisection, run until the bracket no longer shrinks in double precision (the last bit), so
  // that the small dispersions of a transmon are formed from levels exact to rounding; states by inverse
  // iteration, normalized to sum_n c_n^2 = 1, with the sign rule: the component of largest magnitude is positive
  // (between components equal to within a relative 1e-12, the one with the lowest n).
  //   E_01 = E_1 - E_0,  alpha = E_12 - E_01 = (E_2 - E_1) - (E_1 - E_0),  epsilon_k = E_k(1/2) - E_k(0) (signed),
  //   the asymptotic form of the charge dispersion
  //     epsilon_k ~ (-1)^k E_C 2^(4k+5)/k! sqrt(2/pi) (E_J/2E_C)^(k/2+3/4) exp(-sqrt(8 E_J/E_C)),
  //   the harmonic phase spread phi_zpf = (2E_C/E_J)^(1/4), the transmon forms sqrt(8 E_J/E_C) - 1 and -1,
  //   psi_k(phi) = sum_n c_n^(k) exp(i n phi)/sqrt(2 pi), periodic, psi_k(phi + 2 pi) = psi_k(phi), drawn on
  //   (-pi, pi]; the gate charge enters only through 4 (n - n_g)^2; the density |psi_k|^2 in 1/rad,
  //   the mean pair number <n>_0 = sum_n n |c_n^(0)|^2, and the potential U/E_C = -r cos(phi).
  // The potential plot draws U, the levels E_k and the densities on one energy axis in units of E_C: each level as
  // a line over the phases where U < E_k, each density about its level as E_k + A |psi_k(phi)|^2, with A a fixed
  // fraction AMPLITUDE of the frame's energy range (in E_C rad). The levels plot adds the charging energies
  // 4 (n - n_g)^2 of the kept charge states without the junction, in its own normalization.
  // The number of levels shown and compared is K = min(levels, 2N + 1); at least three are always computed, so
  // that alpha exists for every setting (2N + 1 >= 3).
  // Pure arithmetic: no DOM, no storage, no randomness.
  //
  // Step grids and ties. The gate charge is replaced by n_g = k/100 with the integer k = round(100 n_g), so that
  // n_g = 0 and the sweet spot n_g = 1/2 are k = 0 and k = 50 exactly and slider arithmetic never flips a tie;
  // levels and N are rounded to integers. The ratio is kept exactly as set: the slider sets 10^((j - 50)/50) for
  // the integer position j = 0..150, and a preset sets its own exact ratio, which may lie between positions.

  const MINUS = '−';
  const LAB = 'cooper-pair-box-spectrum';
  const IDS = Object.freeze(['ratio', 'ng', 'levels', 'nmax']);
  const RANGES = Object.freeze({
    ratio: Object.freeze([0.1, 100]), ng: Object.freeze([-1, 1]), levels: Object.freeze([2, 6]), nmax: Object.freeze([1, 30])
  });
  const DEFAULTS = Object.freeze({ ratio: 1, ng: 0.25, levels: 4, nmax: 10 });
  const NG_GRID = 100;                         // n_g = k/NG_GRID with an integer k
  const RATIO_PER_DECADE = 50;                 // slider positions per decade
  const RATIO_POSITIONS = 151;                 // j = 0..150
  const MIN_COMPUTED = 3;                      // levels always computed, so that alpha exists
  const REFERENCE_EXTRA = 5;                   // the truncation readout compares N with N + 5 (up to 35)
  const GATE_SAMPLES = 201;                    // levels plot: n_g' = (i - 100)/100, i = 0..200
  const GATE_CENTER = 100;
  const SWEET_INDEX = 150;                     // n_g' = 1/2
  const DISPERSION_SAMPLES = 121;              // dispersion and transition plots: r_j = 10^((j - 40)/40), j = 0..120
  const DISPERSION_PER_DECADE = 40;
  const ASYMPTOTIC_MIN_RATIO = 5;              // the asymptotic form is drawn on the grid ratios r_j >= 5
  const PHASE_SAMPLES = 361;                   // phi_j = -pi + 2 pi j/360, j = 0..360
  const AMPLITUDE = 0.15;                      // potential plot: A = AMPLITUDE (y1 - y0), in E_C rad
  const BOTTOM_ROOM = 0.04;                    // its frame starts this fraction of the span below -E_J/E_C
  const TOP_ROOM = 0.03;                       // and ends this fraction of its range above the highest density
  const MAX_TICKS = 9;                         // its energy ticks: at most 9 steps of 1, 2 or 5 times a power of ten

  // Fixed frames: nothing rescales while a control moves. The potential plot's energy range comes from
  // potentialFrame, which depends on the ratio, N and K only, never on the gate charge.
  const FRAMES = Object.freeze({
    potential: Object.freeze({ x: Object.freeze([-Math.PI, Math.PI]) }),
    levels: Object.freeze({ x: Object.freeze([-1, 1]), y: Object.freeze([0, 4]) }),
    dispersion: Object.freeze({ x: Object.freeze([0.1, 100]), y: Object.freeze([1e-12, 10]), logX: true, logY: true }),
    transitions: Object.freeze({ x: Object.freeze([0.1, 100]), y: Object.freeze([-5, 30]), logX: true })
  });

  // Readouts in display order: [id, label, units field, units value]
  const READOUTS = Object.freeze([
    ['r-e01', 'First transition $E_{01}$', 'units_tex', 'E_C'],
    ['r-alpha', 'Anharmonicity $\\alpha=E_{12}-E_{01}$', 'units_tex', 'E_C'],
    ['r-e01-transmon', 'Transmon form $\\sqrt{8E_J/E_C}-1$', 'units_tex', 'E_C'],
    ['r-disp0', 'Dispersion $\\epsilon_0$ in the window $|n|\\le N$', 'units_tex', 'E_C'],
    ['r-disp1', 'Dispersion $\\epsilon_1$ in the window $|n|\\le N$', 'units_tex', 'E_C'],
    ['r-truncation', 'Largest level change, $N$ to $N+5$', 'units_tex', 'E_C'],
    ['r-states', 'Charge states kept, $2N+1$', null, null],
    ['r-phizpf', 'Harmonic phase spread $\\varphi_{\\mathrm{zpf}}$', 'units', 'rad'],
    ['r-nbar', 'Mean pair number $\\langle\\hat n\\rangle_0$ of the ground state', 'units', 'Cooper pairs']
  ].map(Object.freeze));
  const READOUT_IDS = Object.freeze(READOUTS.map(r => r[0]));

  // ---------------------------------------------------------------------------
  // Parameters
  // ---------------------------------------------------------------------------

  const clamp = (v, [lo, hi]) => Math.min(hi, Math.max(lo, v));
  function parameters(params) {
    if (params === null || typeof params !== 'object') throw new TypeError('parameters must be an object');
    for (const key of Object.keys(params)) if (!Object.hasOwn(DEFAULTS, key)) throw new RangeError(`Unknown parameter ${key}`);
    const p = { ...DEFAULTS, ...params };
    for (const key of IDS) if (typeof p[key] !== 'number' || !Number.isFinite(p[key])) throw new TypeError(`${key} must be a finite number`);
    const ratio = clamp(p.ratio, RANGES.ratio);
    const kng = Math.round(clamp(p.ng, RANGES.ng) * NG_GRID) + 0;
    const levels = Math.round(clamp(p.levels, RANGES.levels));
    const N = Math.round(clamp(p.nmax, RANGES.nmax));
    const ng = kng / NG_GRID;
    return { values: { ratio, ng, levels, nmax: N }, ratio, ng, kng, levels, N, K: Math.min(levels, 2 * N + 1) };
  }

  // The ratio slider: position j = 0..150 sets 10^((j - 50)/50); a ratio is shown at the nearest position
  const ratioAt = j => 10 ** ((j - RATIO_PER_DECADE) / RATIO_PER_DECADE);
  const ratioPosition = r => Math.min(RATIO_POSITIONS - 1, Math.max(0, Math.round(RATIO_PER_DECADE * (Math.log10(r) + 1))));

  // The sampling grids of the plots
  const gateChargeAt = i => (i - GATE_CENTER) / NG_GRID;
  const dispersionRatioAt = j => 10 ** ((j - DISPERSION_PER_DECADE) / DISPERSION_PER_DECADE);
  // the first grid index with r_j >= 5: the smallest integer j with j >= 40 (log10 5 + 1)
  const ASYMPTOTIC_FROM = (() => {
    let j = 0;
    while (dispersionRatioAt(j) < ASYMPTOTIC_MIN_RATIO) j++;
    return j;
  })();
  const phaseAt = j => -Math.PI + 2 * Math.PI * j / (PHASE_SAMPLES - 1);

  // ---------------------------------------------------------------------------
  // The shared circuit functions
  // ---------------------------------------------------------------------------

  // The matrix H/E_C on |n| <= N: the diagonal d (n = -N..N) and the off-diagonal e (2N entries)
  function cpbHamiltonian(r, ng, N) {
    const size = 2 * N + 1, d = new Float64Array(size), e = new Float64Array(size - 1);
    for (let i = 0; i < size; i++) {
      const n = i - N;
      d[i] = 4 * (n - ng) ** 2;
    }
    e.fill(-r / 2);
    return { d, e };
  }

  // The number of eigenvalues below x of the symmetric tridiagonal matrix (d, e), e2 the squared off-diagonal
  function sturmCount(d, e2, x) {
    let count = 0, q = d[0] - x;
    if (q < 0) count++;
    for (let i = 1; i < d.length; i++) {
      if (q === 0) q = 1e-300;
      q = d[i] - x - e2[i - 1] / q;
      if (q < 0) count++;
    }
    return count;
  }

  // The lowest k eigenvalues, ascending, by Sturm bisection to the last bit. Each level starts from the bracket
  // of Weyl's inequality, |E_j - s_j| <= the norm of the off-diagonal part <= 2 max|e|, with s_j the j-th
  // smallest diagonal entry, widened by a margin for rounding.
  function tridiagEigenvalues(d, e, k) {
    const n = d.length, count = Math.min(k, n), e2 = new Float64Array(Math.max(0, n - 1));
    let emax = 0;
    for (let i = 0; i < n - 1; i++) { e2[i] = e[i] * e[i]; emax = Math.max(emax, Math.abs(e[i])); }
    const s = Float64Array.from(d).sort();
    const pad = 2 * emax * (1 + 1e-9) + 1e-9 * (1 + Math.abs(s[0]) + Math.abs(s[n - 1]));
    const out = new Array(count);
    for (let j = 0; j < count; j++) {
      let lo = s[j] - pad, hi = s[j] + pad;
      for (;;) {
        const mid = 0.5 * (lo + hi);
        if (mid <= lo || mid >= hi) break;
        if (sturmCount(d, e2, mid) > j) hi = mid; else lo = mid;
      }
      out[j] = 0.5 * (lo + hi);
    }
    return out;
  }

  // The eigenvector at the eigenvalue lambda by inverse iteration: (T - lambda) is factored once by Gaussian
  // elimination with partial pivoting (a zero pivot replaced by the rounding unit times the norm), then three to
  // eight solves from a fixed start vector, until the residual is below 1e-13 of the norm. Normalized, with the sign
  // rule above.
  function tridiagEigenvector(d, e, lambda) {
    const n = d.length;
    if (n === 1) return Float64Array.of(1);
    let norm = 0;
    for (let i = 0; i < n; i++) norm = Math.max(norm, Math.abs(d[i]) + (i > 0 ? Math.abs(e[i - 1]) : 0) + (i < n - 1 ? Math.abs(e[i]) : 0));
    const tiny = 2.220446049250313e-16 * Math.max(norm, 1e-300);
    const u0 = new Float64Array(n), u1 = new Float64Array(n), u2 = new Float64Array(n), m = new Float64Array(n), swap = new Uint8Array(n);
    for (let i = 0; i < n; i++) u0[i] = d[i] - lambda;
    for (let i = 0; i < n - 1; i++) u1[i] = e[i];
    for (let i = 0; i < n - 1; i++) {
      const sub = e[i];
      if (Math.abs(u0[i]) >= Math.abs(sub)) {
        if (u0[i] === 0) u0[i] = tiny;
        m[i] = sub / u0[i];
        u0[i + 1] -= m[i] * u1[i];
      } else {
        swap[i] = 1;
        m[i] = u0[i] / sub;
        const below0 = u0[i + 1], below1 = i + 1 < n - 1 ? u1[i + 1] : 0;
        const above1 = u1[i];
        u0[i] = sub; u1[i] = below0; u2[i] = below1;
        u0[i + 1] = above1 - m[i] * below0;
        if (i + 1 < n - 1) u1[i + 1] = -m[i] * below1;
      }
    }
    if (u0[n - 1] === 0) u0[n - 1] = tiny;
    const solve = y => {
      for (let i = 0; i < n - 1; i++) {
        if (swap[i]) { const t = y[i]; y[i] = y[i + 1]; y[i + 1] = t; }
        y[i + 1] -= m[i] * y[i];
      }
      for (let i = n - 1; i >= 0; i--) {
        let v = y[i];
        if (i + 1 < n) v -= u1[i] * y[i + 1];
        if (i + 2 < n) v -= u2[i] * y[i + 2];
        y[i] = v / u0[i];
      }
      let big = 0;
      for (let i = 0; i < n; i++) big = Math.max(big, Math.abs(y[i]));
      for (let i = 0; i < n; i++) y[i] /= big;
      return y;
    };
    let x = new Float64Array(n);
    for (let i = 0; i < n; i++) x[i] = 1 + 0.01 * i;
    for (let it = 0; it < 8; it++) {
      x = solve(x);
      if (it >= 2 && residual(d, e, lambda, normalized(x)) < 1e-13 * Math.max(norm, 1)) break;
    }
    return signed(normalized(x));
  }
  function normalized(x) {
    let s = 0;
    for (let i = 0; i < x.length; i++) s += x[i] * x[i];
    const out = new Float64Array(x.length), f = 1 / Math.sqrt(s);
    for (let i = 0; i < x.length; i++) out[i] = x[i] * f;
    return out;
  }
  function signed(x) {
    let big = 0;
    for (let i = 0; i < x.length; i++) big = Math.max(big, Math.abs(x[i]));
    let at = 0;
    while (Math.abs(x[at]) < big * (1 - 1e-12)) at++;
    if (x[at] < 0) for (let i = 0; i < x.length; i++) x[i] = -x[i] + 0;
    return x;
  }
  // max_n |((T - lambda) c)_n|, dimensionless for T = H/E_C
  function residual(d, e, lambda, c) {
    let worst = 0;
    for (let i = 0; i < d.length; i++) {
      let v = (d[i] - lambda) * c[i];
      if (i > 0) v += e[i - 1] * c[i - 1];
      if (i < d.length - 1) v += e[i] * c[i + 1];
      worst = Math.max(worst, Math.abs(v));
    }
    return worst;
  }

  // The lowest count levels of the box at (r, n_g) in the window |n| <= N, in units of E_C
  function spectrum(r, ng, N, count) {
    const H = cpbHamiltonian(r, ng, N);
    return tridiagEigenvalues(H.d, H.e, count);
  }

  // The charge dispersion of level k in the window |n| <= N: epsilon_k = E_k(1/2) - E_k(0), signed, in E_C
  function chargeDispersion(r, k, N) {
    return spectrum(r, 0.5, N, k + 1)[k] - spectrum(r, 0, N, k + 1)[k];
  }
  // The dispersions of the lowest K levels from two diagonalizations
  function dispersions(r, K, N) {
    const half = spectrum(r, 0.5, N, K), zero = spectrum(r, 0, N, K);
    return half.map((v, k) => v - zero[k]);
  }

  const factorial = k => { let f = 1; for (let i = 2; i <= k; i++) f *= i; return f; };
  // The asymptotic form of the charge dispersion, signed, in units of E_C
  function asymptoticDispersion(r, k) {
    return (k % 2 ? -1 : 1) * 2 ** (4 * k + 5) / factorial(k) * Math.sqrt(2 / Math.PI) * (r / 2) ** (k / 2 + 0.75) * Math.exp(-Math.sqrt(8 * r));
  }

  // psi(phi) = sum_n c_n exp(i n phi)/sqrt(2 pi) for the coefficients c of n = -N..N: {re, im} in rad^(-1/2),
  // periodic with period 2 pi. The factors exp(i n phi) by the recurrence exp(i (n+1) phi) = exp(i n phi) exp(i phi)
  // from exp(-i N phi).
  function phaseWavefunction(c, phi) {
    const N = (c.length - 1) / 2, cs = Math.cos(phi), sn = Math.sin(phi);
    let pr = Math.cos(N * phi), pi = -Math.sin(N * phi), re = 0, im = 0;
    for (let i = 0; i < c.length; i++) {
      re += c[i] * pr; im += c[i] * pi;
      const t = pr * cs - pi * sn;
      pi = pr * sn + pi * cs; pr = t;
    }
    const f = 1 / Math.sqrt(2 * Math.PI);
    return { re: re * f, im: im * f };
  }
  const density = (c, phi) => { const w = phaseWavefunction(c, phi); return w.re * w.re + w.im * w.im; };

  // The mean pair number of a state, in Cooper pairs
  function meanCharge(c) {
    const N = (c.length - 1) / 2;
    let s = 0;
    for (let i = 0; i < c.length; i++) s += (i - N) * c[i] * c[i];
    return s;
  }

  // The potential -r cos(phi) in units of E_C, and the phases of one period where it lies below an energy E (the
  // classically allowed phases): all of them for E >= r, none for E <= -r, else |phi| < arccos(-E/r)
  const potential = (r, phi) => -r * Math.cos(phi);
  function allowedInterval(r, E) {
    if (E >= r) return [-Math.PI, Math.PI];
    if (E <= -r) return null;
    const a = Math.acos(-E / r);
    return [-a, a];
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
  // The level change: three significant figures, scientific below 1e-3 so that no change rounds to zero; a change
  // below the 1e-12 E_C to which the levels are computed is not resolved and prints as that bound
  const CHANGE_FLOOR = 1e-12;
  function formatChange(value) {
    if (!Number.isFinite(value) || value < 0) throw new RangeError('formatChange needs a finite nonnegative value');
    if (value < CHANGE_FLOOR) return `$<10^{${MINUS}12}$`;
    return value < 1e-3 ? formatScientific(value, 3) : formatSignificant(value, 3);
  }
  // The ratio on the slider: four significant figures, trailing zeros dropped (5.012, 0.5, 2.833, 50)
  const formatRatio = r => String(Number(r.toPrecision(4)));

  // ---------------------------------------------------------------------------
  // Readouts
  // ---------------------------------------------------------------------------

  // The values behind the readouts at one setting, at full precision
  function values(p) {
    const { ratio: r, ng, N, K } = p;
    const H = cpbHamiltonian(r, ng, N);
    const E = tridiagEigenvalues(H.d, H.e, Math.max(K, MIN_COMPUTED));
    const reference = spectrum(r, ng, N + REFERENCE_EXTRA, K);
    let truncation = 0;
    for (let k = 0; k < K; k++) truncation = Math.max(truncation, Math.abs(E[k] - reference[k]));
    const ground = tridiagEigenvector(H.d, H.e, E[0]);
    return {
      levels: E.slice(0, K), computed: E, K,
      e01: E[1] - E[0], alpha: (E[2] - E[1]) - (E[1] - E[0]),
      transmon: Math.sqrt(8 * r) - 1,
      disp0: chargeDispersion(r, 0, N), disp1: chargeDispersion(r, 1, N),
      truncation, states: 2 * N + 1,
      phizpf: (2 / r) ** 0.25,
      nbar: meanCharge(ground)
    };
  }
  function readouts(v) {
    const text = {
      'r-e01': formatSignificant(v.e01, 4), 'r-alpha': formatSignificant(v.alpha, 4), 'r-e01-transmon': formatSignificant(v.transmon, 4),
      'r-disp0': formatScientific(v.disp0, 3), 'r-disp1': formatScientific(v.disp1, 3), 'r-truncation': formatChange(v.truncation),
      'r-states': String(v.states), 'r-phizpf': formatSignificant(v.phizpf, 4), 'r-nbar': formatDecimals(v.nbar, 4)
    };
    return READOUTS.map(([id, label, field, unit]) => {
      const item = { id, label, value: text[id] };
      if (field) item[field] = unit;
      return item;
    });
  }
  function summary(params = {}) {
    const p = parameters(params), v = values(p);
    return { params: p.values, ratio: p.ratio, ng: p.ng, kng: p.kng, levels: p.levels, N: p.N, K: p.K, values: v, readouts: readouts(v), position: ratioPosition(p.ratio) };
  }

  // ---------------------------------------------------------------------------
  // The four plots
  // ---------------------------------------------------------------------------

  // Levels against the gate charge at the 201 gate charges: (E_k - E_0^min)/E_01(1/2) for k < K, with the
  // charging parabolas of the kept charge states in the same normalization
  function levelsPlot(r, N, K) {
    const count = Math.max(K, 2), rows = [];
    for (let i = 0; i < GATE_SAMPLES; i++) rows.push(spectrum(r, gateChargeAt(i), N, count));
    let e0min = Infinity;
    for (const row of rows) e0min = Math.min(e0min, row[0]);
    const scale = rows[SWEET_INDEX][1] - rows[SWEET_INDEX][0];
    const curves = Array.from({ length: K }, (_, k) => rows.map((row, i) => [gateChargeAt(i), (row[k] - e0min) / scale]));
    return { curves, e0min, e01half: scale, parabolas: chargeParabolas(N, e0min, scale) };
  }
  // The charging energy 4 (n - n_g)^2 of each kept charge state |n|, |n| <= N, without the junction, as
  // (4 (n - n_g)^2 - E_0^min)/E_01(1/2) at the 201 gate charges; only the states that enter the frame, each sample
  // kept where it or a neighbor lies at or below the frame's top (null elsewhere, a break)
  function chargeParabolas(N, e0min, scale) {
    const top = FRAMES.levels.y[1], out = [];
    for (let n = -N; n <= N; n++) {
      const ys = Array.from({ length: GATE_SAMPLES }, (_, i) => (4 * (n - gateChargeAt(i)) ** 2 - e0min) / scale);
      if (!ys.some(y => y <= top)) continue;
      const keep = i => ys[i] <= top || (i > 0 && ys[i - 1] <= top) || (i + 1 < GATE_SAMPLES && ys[i + 1] <= top);
      out.push({ n, points: ys.map((y, i) => (keep(i) ? [gateChargeAt(i), y] : null)) });
    }
    return out;
  }

  // Charge dispersion at the 121 ratios, |epsilon_k| in the window |n| <= N for k < K, and the asymptotic form
  // on the grid ratios r_j >= 5
  function dispersionPlot(N, K) {
    const exact = Array.from({ length: K }, () => []), asymptotic = Array.from({ length: K }, () => []);
    for (let j = 0; j < DISPERSION_SAMPLES; j++) {
      const r = dispersionRatioAt(j), eps = dispersions(r, K, N);
      for (let k = 0; k < K; k++) {
        exact[k].push([r, Math.abs(eps[k])]);
        if (j >= ASYMPTOTIC_FROM) asymptotic[k].push([r, Math.abs(asymptoticDispersion(r, k))]);
      }
    }
    return { exact, asymptotic };
  }

  // E_01 and alpha at the gate charge n_g against the 121 ratios, with the transmon forms
  function transitionPlot(ng, N) {
    const e01 = [], alpha = [], transmonE01 = [], transmonAlpha = [];
    for (let j = 0; j < DISPERSION_SAMPLES; j++) {
      const r = dispersionRatioAt(j), E = spectrum(r, ng, N, MIN_COMPUTED);
      e01.push([r, E[1] - E[0]]);
      alpha.push([r, (E[2] - E[1]) - (E[1] - E[0])]);
      transmonE01.push([r, Math.sqrt(8 * r) - 1]);
      transmonAlpha.push([r, -1]);
    }
    return { e01, alpha, transmonE01, transmonAlpha };
  }

  // Two levels closer than UNRESOLVED_GAP (in E_C) are not told apart in double precision: bisection places each
  // to a few units of 1e-15, and inverse iteration in double precision returns some combination of the two states
  // (at small ratios and integer or half-integer gate charges, where the charge states n - n_g and -(n - n_g) are nearly
  // degenerate). For a shown level with a neighbor that close, the state is computed again on the same matrix in
  // integer arithmetic with 40 decimals (BigInt): the level by Sturm bisection to 1e-32, then three solves of
  // inverse iteration from the start vector of the double route. Which combination is the eigenstate depends on
  // the window: at n_g = 0 the window is symmetric about n_g and the state has the parity (-1)^k; at n_g = 1 or
  // 1/2 the window has one more charge state on one side, and at small N that difference can exceed the splitting
  // of the pair, so that the state lies on one charge state of the pair.
  const UNRESOLVED_GAP = 1e-9;
  const FIXED = 10n ** 40n;
  // A double as a BigInt count of 1e-40: x times a power of two is an integer, then divided back (exact to the unit)
  function toFixed(x) {
    let shift = 0n;
    while (!Number.isInteger(x)) { x *= 2; shift++; }
    return BigInt(x) * FIXED / (1n << shift);
  }
  function fixedState(d, e, k, guess) {
    const n = d.length, D = Array.from(d, toFixed), U = Array.from(e, toFixed), U2 = U.map(v => v * v / FIXED);
    const below = x => {
      let count = 0, q = D[0] - x;
      if (q < 0n) count++;
      for (let i = 1; i < n; i++) {
        if (q === 0n) q = 1n;
        q = D[i] - x - U2[i - 1] * FIXED / q;
        if (q < 0n) count++;
      }
      return count;
    };
    // the bracket: 1e-9 either side of the double level, widened until it holds level k
    let width = toFixed(1e-9), lo = toFixed(guess) - width, hi = toFixed(guess) + width;
    while (below(lo) > k) { width *= 2n; lo -= width; }
    while (below(hi) <= k) { width *= 2n; hi += width; }
    while (hi - lo > 100000000n) { const mid = (lo + hi) / 2n; if (below(mid) > k) hi = mid; else lo = mid; }
    const shift = (lo + hi) / 2n;
    // T - shift = L U without pivoting (a zero pivot replaced by one unit); the pivots p_i
    const p = new Array(n);
    for (let i = 0; i < n; i++) {
      const v = i === 0 ? D[0] - shift : D[i] - shift - U2[i - 1] * FIXED / p[i - 1];
      p[i] = v === 0n ? 1n : v;
    }
    let y = Array.from({ length: n }, (_, i) => FIXED + BigInt(i) * FIXED / 100n);
    for (let it = 0; it < 3; it++) {
      for (let i = 1; i < n; i++) y[i] -= U[i - 1] * y[i - 1] / p[i - 1];
      y[n - 1] = y[n - 1] * FIXED / p[n - 1];
      for (let i = n - 2; i >= 0; i--) y[i] = (y[i] - U[i] * y[i + 1] / FIXED) * FIXED / p[i];
      let big = 1n;
      for (const v of y) { const a = v < 0n ? -v : v; if (a > big) big = a; }
      y = y.map(v => v * FIXED / big);
    }
    return signed(normalized(Float64Array.from(y, v => Number(v) / 1e40)));
  }

  // The lowest K levels and states at one setting, with each state's residual
  function statesAt(r, ng, N, K) {
    const H = cpbHamiltonian(r, ng, N), all = tridiagEigenvalues(H.d, H.e, Math.min(K + 1, 2 * N + 1)), E = all.slice(0, K);
    const states = [], residuals = [];
    for (let k = 0; k < K; k++) {
      const gap = Math.min(k > 0 ? all[k] - all[k - 1] : Infinity, k + 1 < all.length ? all[k + 1] - all[k] : Infinity);
      const c = gap < UNRESOLVED_GAP ? fixedState(H.d, H.e, k, E[k]) : tridiagEigenvector(H.d, H.e, E[k]);
      states.push(c);
      residuals.push(residual(H.d, H.e, E[k], c));
    }
    return { levels: E, states, residuals };
  }
  // The densities |psi_k|^2 of the lowest K states at the 361 phases
  function wavefunctionPlot(r, ng, N, K) {
    const st = statesAt(r, ng, N, K);
    const densities = st.states.map(c => Array.from({ length: PHASE_SAMPLES }, (_, j) => { const phi = phaseAt(j); return [phi, density(c, phi)]; }));
    return { densities, ...st };
  }

  // The largest density of a state over the 361 phases, in 1/rad. The coefficients are real, so the density is the
  // cosine series (a_0 + 2 sum_q a_q cos(q phi))/(2 pi) with a_q = sum_n c_n c_(n+q), even in phi: summed by
  // Clenshaw's recurrence at the 181 phases from 0 to pi, which give all 361 to rounding.
  function densityPeak(c) {
    const M = c.length, a = new Float64Array(M);
    for (let q = 0; q < M; q++) {
      let s = 0;
      for (let i = 0; i + q < M; i++) s += c[i] * c[i + q];
      a[q] = q ? 2 * s : s;
    }
    let peak = 0;
    for (let j = (PHASE_SAMPLES - 1) / 2; j < PHASE_SAMPLES; j++) {
      const x = Math.cos(phaseAt(j));
      let b1 = 0, b2 = 0;
      for (let q = M - 1; q >= 1; q--) { const b0 = a[q] + 2 * x * b1 - b2; b2 = b1; b1 = b0; }
      peak = Math.max(peak, a[0] + x * b1 - b2);
    }
    return peak / (2 * Math.PI);
  }
  // The tick step of the potential plot's energy axis: the smallest of 1, 2 and 5 times a power of ten with at most
  // MAX_TICKS steps across the range
  function tickStep(range) {
    let p = 10 ** Math.floor(Math.log10(range / MAX_TICKS));
    for (;;) {
      for (const m of [1, 2, 5]) if (range / (m * p) <= MAX_TICKS * (1 + 1e-12)) return m * p;
      p *= 10;
    }
  }
  // The frame of the potential plot, from the ratio, N and K alone, so that it stays fixed while the gate charge
  // moves. Phase: one period, -pi to pi. Energy, in E_C: from BOTTOM_ROOM of the span below the potential's bottom
  // -r, the span running from -r to the highest shown level at any gate charge, up to TOP_ROOM of the range above
  // the highest point a shown density reaches at any gate charge, each density drawn about its level at
  // A = AMPLITUDE (y1 - y0). The scan covers the gate charges k/100, k = 0..100: the window |n| <= N is symmetric,
  // so the box at -n_g is the box at n_g with n -> -n, the same levels and the densities mirrored, phi -> -phi.
  // The top solves y1 >= E + A d + TOP_ROOM (y1 - y0) for every level E and peak density d of the scan, that is
  // (y1 - y0)(1 - AMPLITUDE d - TOP_ROOM) >= E - y0. The largest density over the controls is near 1.05 per rad,
  // far below the 6.4 at which this would fail.
  function potentialFrame(r, N, K) {
    const peaks = [];
    let high = -Infinity, densest = 0;
    for (let i = 0; i <= NG_GRID; i++) {
      const st = statesAt(r, i / NG_GRID, N, K);
      for (let k = 0; k < K; k++) {
        const d = densityPeak(st.states[k]);
        peaks.push([st.levels[k], d]);
        high = Math.max(high, st.levels[k]); densest = Math.max(densest, d);
      }
    }
    const y0 = -r - BOTTOM_ROOM * (high + r);
    let range = 0;
    for (const [E, d] of peaks) {
      const room = 1 - AMPLITUDE * d - TOP_ROOM;
      if (!(room > 0)) throw new RangeError('a density too large for the potential frame');
      range = Math.max(range, (E - y0) / room);
    }
    return { x: FRAMES.potential.x, y: [y0, y0 + range], yStep: tickStep(range), amplitude: AMPLITUDE * range, high, densest };
  }
  // The potential plot at one setting: U at the 361 phases; each level over its allowed phases (empty where
  // U >= E_k everywhere); each density about its level, E_k + A |psi_k|^2, at the 361 phases
  function potentialPlot(r, ng, N, K, frame = potentialFrame(r, N, K)) {
    const w = wavefunctionPlot(r, ng, N, K), A = frame.amplitude;
    const curve = Array.from({ length: PHASE_SAMPLES }, (_, j) => { const phi = phaseAt(j); return [phi, potential(r, phi)]; });
    const levels = w.levels.map(E => { const s = allowedInterval(r, E); return s ? [[s[0], E], [s[1], E]] : []; });
    const curves = w.densities.map((points, k) => points.map(([phi, d]) => [phi, w.levels[k] + A * d]));
    return { frame, amplitude: A, potential: curve, levels, curves, energies: w.levels, densities: w.densities, states: w.states, residuals: w.residuals };
  }

  // Everything at one setting (the view computes the plots one by one and keeps those that did not change)
  function compute(params = {}) {
    const s = summary(params), frame = potentialFrame(s.ratio, s.N, s.K);
    return {
      ...s,
      plots: {
        potential: potentialPlot(s.ratio, s.ng, s.N, s.K, frame),
        levels: levelsPlot(s.ratio, s.N, s.K),
        dispersion: dispersionPlot(s.N, s.K),
        transitions: transitionPlot(s.ng, s.N)
      }
    };
  }

  return {
    LAB, MINUS, IDS, RANGES, DEFAULTS, NG_GRID, RATIO_PER_DECADE, RATIO_POSITIONS, MIN_COMPUTED, REFERENCE_EXTRA,
    GATE_SAMPLES, GATE_CENTER, SWEET_INDEX, DISPERSION_SAMPLES, DISPERSION_PER_DECADE, ASYMPTOTIC_MIN_RATIO, ASYMPTOTIC_FROM,
    PHASE_SAMPLES, AMPLITUDE, BOTTOM_ROOM, TOP_ROOM, MAX_TICKS, FRAMES, READOUTS, READOUT_IDS, CHANGE_FLOOR, UNRESOLVED_GAP,
    parameters, ratioAt, ratioPosition, gateChargeAt, dispersionRatioAt, phaseAt,
    cpbHamiltonian, sturmCount, tridiagEigenvalues, tridiagEigenvector, residual, spectrum, chargeDispersion, dispersions,
    asymptoticDispersion, phaseWavefunction, density, densityPeak, meanCharge, potential, allowedInterval,
    formatScientific, formatSignificant, formatDecimals, formatChange, formatRatio,
    values, readouts, summary, levelsPlot, chargeParabolas, dispersionPlot, transitionPlot, statesAt, wavefunctionPlot,
    tickStep, potentialFrame, potentialPlot, compute
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // Four plots. (1) The potential U/E_C = -r cos(phi) over one period, shaded below, with each shown level E_k/E_C
  // dashed over the phases where U < E_k and its density drawn about it, E_k/E_C + A |psi_k|^2, filled lightly down to
  // the level and marked at its highest point on 0 <= phi <= pi: one energy axis in units of E_C. (2) The levels against the gate charge, with the charging energies
  // 4 (n - n_g)^2 of the kept charge states dotted, so that the bands show as rounded crossings, and each level
  // marked at the chosen gate charge. (3) The charge dispersion against E_J/E_C, log-log, the asymptotic form dashed.
  // (4) E_01 and alpha against E_J/E_C, the transmon forms dashed.
  //
  // Each level k has one color (the kit's plot roles in the order of LEVEL_ROLES) and one marker shape (in the order
  // of SHAPES) in every plot and in the level key above the plots. Color never works alone: the marker shapes, the
  // index labels at the right of each plot and the order of the levels (k counts up from the lowest) tell the levels
  // apart in print. Neutral lines (the potential, the charging parabolas, the chosen value) use plot-reference.
  //
  // Each plot is one SVG drawn at the measured width of its figure, one SVG unit per CSS pixel, with 12 px text;
  // two plots to a row from 616 px, one below. Every series is clipped at its frame. The frames of plots (2) to (4)
  // never change; the frame of plot (1) depends on the ratio, N and the levels shown, never on the gate charge.
  // The index labels stand in a column right of the frame at the heights where their curves end, pushed apart to
  // LABEL_GAP; a curve of plots (2) to (4) that leaves the frame before the right edge is labeled beside it.
  //
  // The controls are built here: the ratio moves on the 151 positions j = 0..150 of the grid 10^((j - 50)/50),
  // 1/50 decade apart, which the card's numeric range cannot express; the other three knobs are the SDK's sliders.
  // A preset or Defaults sets its exact ratio, and the ratio slider shows the nearest position.

  const FONT = 12;                                    // px
  const ASCENT = 0.78 * FONT, DESCENT = 0.24 * FONT;  // the text box around a baseline
  const SUB = 3;                                      // px a subscript is lowered
  const MARGIN = Object.freeze({ left: 46, top: 12, bottom: 44 });
  const TITLE_X = 13;                                 // px: the baseline of the rotated y title
  const LABEL_GAP = 13;                               // px between two index labels of a column
  const GAP = 3;                                      // px between a beside label and any other curve
  const CELL_GAP = 16;
  const WIDE = '(min-width: 720px)';                  // the readouts in two columns from this viewport, one below
  const NARROW = 420;                                 // below this width the legend stacks
  const SVG_NS = 'http://www.w3.org/2000/svg';
  const MINUS = '−';
  const LEVEL_ROLES = Object.freeze(['primary', 'secondary', 'tertiary', 'input', 'accent', 'warning']);
  const SHAPES = Object.freeze(['circle', 'square', 'triangle', 'diamond', 'down', 'plus']);
  const STYLE = Object.freeze({ solid: null, dashed: '6 4', level: '4 3', dotted: '2 3', parabola: '1 3' });
  const WIDTH = Object.freeze({ curve: 2, density: 1.75, potential: 1.75, level: 1.25, asymptotic: 1.5, marker: 1.5, parabola: 1.25 });
  const SHADE = 0.1, FILL = 0.16;                     // fill opacities: below the potential, under each density
  const MARK = 4.2;                                   // px: the size of a level's marker
  const TRANSITION = Object.freeze({ e01: Object.freeze({ role: 'primary', shape: 'circle', text: 'E_{01}' }), alpha: Object.freeze({ role: 'warning', shape: 'diamond', text: 'α' }) });

  const HEADER_TITLE = 'The Hamiltonian the lab diagonalizes';
  const HEADER_ROWS = Object.freeze([
    Object.freeze(['Hamiltonian in units of E_C', '\\hat H/E_C=4(\\hat n-n_g)^2-(E_J/E_C)\\cos\\hat\\varphi']),
    Object.freeze(['Cosine as hopping', '\\cos\\hat\\varphi=\\frac12\\sum_n\\big(|n+1\\rangle\\langle n|+\\mathrm{h.c.}\\big)'])
  ]);

  // Conservative advances in em for the plot text (system sans fonts at 12 px), used to place labels and margins
  const ADVANCE = (() => {
    const a = { ' ': 0.3, '.': 0.32, ',': 0.32, '|': 0.32, '/': 0.42, '(': 0.4, ')': 0.4, '+': 0.68, '-': 0.42,
      '−': 0.68, '=': 0.68, '≤': 0.68, '½': 0.92, '√': 0.66, '²': 0.42,
      'ε': 0.56, 'ϵ': 0.56, 'α': 0.66, 'ψ': 0.74, 'φ': 0.72, 'π': 0.7,
      i: 0.28, j: 0.28, l: 0.28, f: 0.4, r: 0.42, t: 0.42, m: 0.92, w: 0.86 };
    for (const c of '0123456789') a[c] = 0.66;
    for (const c of '⁰¹²³⁴⁵⁶⁷⁸⁹⁻') a[c] = 0.5;
    return a;
  })();
  const advance = c => (ADVANCE[c] !== undefined ? ADVANCE[c] : c >= 'A' && c <= 'Z' ? 0.74 : 0.62);

  // Text with subscripts: "E_{J}/E_{C}" is E with the subscript J, a slash, E with the subscript C
  function runs(s) {
    const out = [], re = /_\{([^}]*)\}/g;
    let last = 0, m;
    while ((m = re.exec(s))) {
      if (m.index > last) out.push({ text: s.slice(last, m.index), sub: false });
      out.push({ text: m[1], sub: true });
      last = re.lastIndex;
    }
    if (last < s.length) out.push({ text: s.slice(last), sub: false });
    return out;
  }
  const plain = s => runs(s).map(r => r.text).join('');
  const hasSub = s => runs(s).some(r => r.sub);
  const textWidth = (s, px = FONT) => [...plain(s)].reduce((w, c) => w + advance(c) * px, 0);
  const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
  function svgText(s) {
    let shift = 0, out = '';
    for (const r of runs(s)) {
      const target = r.sub ? SUB : 0, dy = target - shift;
      shift = target;
      out += dy ? `<tspan dy="${dy}">${esc(r.text)}</tspan>` : esc(r.text);
    }
    return out;
  }
  const htmlText = s => runs(s).map(r => (r.sub ? `<sub style="font-size:inherit;line-height:0">${esc(r.text)}</sub>` : esc(r.text))).join('');
  const r2 = v => String(Math.round(v * 100) / 100 + 0);
  const colorOf = k => `var(--plot-${LEVEL_ROLES[k]})`;

  // Tick numerals from the tick values: "0" for zero, U+2212 for negatives; powers of ten as 10 with a
  // superscript exponent; multiples of pi/2 with the letter pi
  const SUPERSCRIPT = { '0': '⁰', '1': '¹', '2': '²', '3': '³', '4': '⁴', '5': '⁵', '6': '⁶', '7': '⁷', '8': '⁸', '9': '⁹', '-': '⁻' };
  function tickText(v) {
    if (Math.abs(v) < 1e-9) return '0';
    const s = String(Number(Math.abs(v).toPrecision(12)));
    return v < 0 ? MINUS + s : s;
  }
  function powerText(v) {
    const p = Math.round(Math.log10(v));
    if (p === 0) return '1';
    if (p > 0 && p <= 2) return String(10 ** p);
    if (p === -1) return '0.1';
    return '10' + [...String(p)].map(c => SUPERSCRIPT[c]).join('');
  }
  function piText(v) {
    const half = Math.round(2 * v / Math.PI);
    if (half === 0) return '0';
    const sign = half < 0 ? MINUS : '', n = Math.abs(half);
    return sign + (n % 2 === 0 ? (n === 2 ? 'π' : `${n / 2}π`) : (n === 1 ? 'π/2' : `${n}π/2`));
  }

  // A marker of the given shape centered at (x, y) with size r
  function shapePath(shape, x, y, r) {
    const p = (dx, dy) => `${r2(x + dx)} ${r2(y + dy)}`;
    switch (shape) {
      case 'circle': return `M${p(-r, 0)}A${r2(r)} ${r2(r)} 0 1 0 ${p(r, 0)}A${r2(r)} ${r2(r)} 0 1 0 ${p(-r, 0)}Z`;
      case 'square': { const q = 0.86 * r; return `M${p(-q, -q)}L${p(q, -q)}L${p(q, q)}L${p(-q, q)}Z`; }
      case 'triangle': return `M${p(0, -1.15 * r)}L${p(r, 0.8 * r)}L${p(-r, 0.8 * r)}Z`;
      case 'diamond': return `M${p(0, -1.2 * r)}L${p(1.05 * r, 0)}L${p(0, 1.2 * r)}L${p(-1.05 * r, 0)}Z`;
      case 'down': return `M${p(0, 1.15 * r)}L${p(r, -0.8 * r)}L${p(-r, -0.8 * r)}Z`;
      default: { const a = 0.38 * r, b = 1.05 * r; return `M${p(-a, -b)}L${p(a, -b)}L${p(a, -a)}L${p(b, -a)}L${p(b, a)}L${p(a, a)}L${p(a, b)}L${p(-a, b)}L${p(-a, a)}L${p(-b, a)}L${p(-b, -a)}L${p(-a, -a)}Z`; }
    }
  }
  const markSvg = (shape, role, x, y, r = MARK, id = '') => `<path${id ? ` data-mark="${id}"` : ''} d="${shapePath(shape, x, y, r)}" fill="var(--plot-${role})" stroke="var(--panel)" stroke-width="1"/>`;
  const SAMPLE = (body, w = 26, h = 12) => `<svg xmlns="${SVG_NS}" width="${w}" height="${h}" viewBox="0 0 ${w} ${h}" style="width:${w}px;height:${h}px;flex:0 0 ${w}px;display:inline-block;vertical-align:middle" aria-hidden="true" focusable="false">${body}</svg>`;
  const swatch = k => SAMPLE(`<path d="M1 6H25" stroke="${colorOf(k)}" stroke-width="2" fill="none"/>${markSvg(SHAPES[k], LEVEL_ROLES[k], 13, 6, 4)}`);

  // The four plots: frames, ticks, axis titles, the right margin of the label column, the frame height as a
  // fraction of the frame width with its bounds, and where the y title is centered (the frame's middle, except in
  // the dispersion plot, where it stands between the tick labels 10^-8 and 10^-4, clear of both)
  function plotSpecs(model) {
    const F = model.FRAMES, size = { ratio: 0.75, minH: 180, maxH: 300 };
    return Object.freeze([
      { id: 'potential', title: 'Potential, levels and densities', frame: null, right: 22,
        xTicks: [-2, -1, 0, 1, 2].map(h => [h * Math.PI / 2, piText(h * Math.PI / 2)]), yTicks: null,
        xTitle: 'φ (rad)', yTitle: 'U and E_{k} (E_{C})', yTitleAt: null, ...size },
      { id: 'levels', title: 'Levels against gate charge', frame: F.levels, right: 22,
        xTicks: [-1, -0.5, 0, 0.5, 1].map(v => [v, tickText(v)]), yTicks: [0, 1, 2, 3, 4].map(v => [v, tickText(v)]),
        xTitle: 'gate charge n_{g} (Cooper pairs)', yTitle: '(E_{k} − min E_{0})/E_{01}(½)', yTitleAt: 2, ...size },
      { id: 'dispersion', title: 'Charge dispersion in the window |n| ≤ N', frame: F.dispersion, right: 22,
        xTicks: [0.1, 1, 10, 100].map(v => [v, powerText(v)]), yTicks: [1e-12, 1e-8, 1e-4, 1].map(v => [v, powerText(v)]),
        xTitle: 'E_{J}/E_{C}', yTitle: '|ϵ_{k}| (E_{C})', yTitleAt: 1e-6, ...size },
      { id: 'transitions', title: 'Transition and anharmonicity', frame: F.transitions, right: 34,
        xTicks: [0.1, 1, 10, 100].map(v => [v, powerText(v)]), yTicks: [-5, 0, 10, 20, 30].map(v => [v, tickText(v)]),
        xTitle: 'E_{J}/E_{C}', yTitle: 'E_{01} and α (E_{C})', yTitleAt: 12.5, ...size }
    ].map(Object.freeze));
  }
  // The energy ticks of the potential plot: the multiples of its step inside the frame
  function energyTicks(frame) {
    const out = [], step = frame.yStep;
    for (let j = Math.ceil(frame.y[0] / step - 1e-9); j * step <= frame.y[1] + 1e-9 * step; j++) out.push([j * step, tickText(j * step)]);
    return out;
  }

  // The frame of a plot at the width w (and, for the potential plot, its energy frame): margins, frame size, ticks
  // and the data transforms (logarithmic where set). The left margin holds the widest tick label 8 px clear of the
  // rotated y title, and is at least MARGIN.left.
  function frameAt(spec, width, energy) {
    const F = spec.frame || energy;
    const yTicks = spec.yTicks || energyTicks(energy);
    const widest = Math.max(...yTicks.map(([, t]) => textWidth(t)));
    const left = Math.max(MARGIN.left, Math.ceil(TITLE_X + DESCENT + SUB + 8 + widest));
    const w = Math.max(1, Math.round(width));
    const fw = Math.max(40, w - left - spec.right);
    const fh = Math.round(Math.min(spec.maxH, Math.max(spec.minH, fw * spec.ratio)));
    const top = MARGIN.top, right = left + fw, bottom = top + fh;
    const tx = F.logX ? Math.log10 : v => v, ty = F.logY ? Math.log10 : v => v;
    const [x0, x1] = F.x.map(tx), [y0, y1] = F.y.map(ty);
    return {
      width: w, height: bottom + MARGIN.bottom, left, top, right, bottom, fw, fh, xTicks: spec.xTicks, yTicks,
      yTitleAt: spec.yTitleAt === null ? (F.y[0] + F.y[1]) / 2 : spec.yTitleAt,
      X: x => left + fw * (tx(x) - x0) / (x1 - x0), Y: y => bottom - fh * (ty(y) - y0) / (y1 - y0)
    };
  }

  // A polyline in SVG units, null where a sample is missing or not finite (a break)
  const toSvg = (points, f) => points.map(p => { if (!p) return null; const X = f.X(p[0]), Y = f.Y(p[1]); return Number.isFinite(X) && Number.isFinite(Y) ? [X, Y] : null; });
  function pathData(svgPoints) {
    let d = '', pen = false;
    for (const p of svgPoints) {
      if (!p) { pen = false; continue; }
      d += `${pen ? 'L' : 'M'}${r2(p[0])} ${r2(p[1])}`;
      pen = true;
    }
    return d;
  }

  // The axes, ticks, grid and titles of a frame
  function axesMarkup(spec, f) {
    let s = '<g class="plot-axis">';
    for (const [v, text] of f.xTicks) {
      const x = f.X(v);
      s += `<path d="M${r2(x)} ${f.top}V${f.bottom}" class="plot-grid" fill="none"/>`;
      s += `<text x="${r2(x)}" y="${f.bottom + 17}" text-anchor="middle" font-size="${FONT}" data-tick="x">${esc(text)}</text>`;
    }
    for (const [v, text] of f.yTicks) {
      const y = f.Y(v);
      s += `<path d="M${f.left} ${r2(y)}H${f.right}" class="plot-grid" fill="none"/>`;
      s += `<text x="${f.left - 6}" y="${r2(y + 4)}" text-anchor="end" font-size="${FONT}" data-tick="y">${esc(text)}</text>`;
    }
    s += `<path d="M${f.left} ${f.top}V${f.bottom}H${f.right}V${f.top}H${f.left}" fill="none"/>`;
    s += `<text x="${r2(f.left + f.fw / 2)}" y="${f.bottom + 36}" text-anchor="middle" font-size="${FONT}" data-axis="x">${svgText(spec.xTitle)}</text>`;
    s += `<text x="0" y="0" text-anchor="middle" font-size="${FONT}" data-axis="y" transform="translate(${TITLE_X} ${r2(f.Y(f.yTitleAt))}) rotate(-90)">${svgText(spec.yTitle)}</text>`;
    return s + '</g>';
  }
  function seriesMarkup(s, svgPoints) {
    const dash = s.dash ? ` stroke-dasharray="${s.dash}"` : '';
    const level = s.level === null ? '' : ` data-level="${s.level}"`;
    return `<g class="plot-series" data-series="${s.id}" data-series-kind="line" data-role="${s.role}"${level} stroke="var(--plot-${s.role})" stroke-width="${s.width}" fill="none"${dash}><path d="${pathData(svgPoints)}" fill="none"/></g>`;
  }
  // A light fill between a curve and the level it is drawn about, or below a curve down to the frame's bottom
  function fillMarkup(fill, f) {
    const pts = toSvg(fill.points, f).filter(Boolean);
    if (!pts.length) return '';
    const base = fill.base === null ? f.bottom : f.Y(fill.base);
    const d = `M${r2(pts[0][0])} ${r2(base)}` + pts.map(p => `L${r2(p[0])} ${r2(Math.max(f.top - 2, Math.min(f.bottom, p[1])))}`).join('') + `L${r2(pts[pts.length - 1][0])} ${r2(base)}Z`;
    return `<path class="plot-shade" data-fill="${fill.id}" d="${d}" fill="var(--plot-${fill.role})" fill-opacity="${fill.opacity}" stroke="none"/>`;
  }

  // ---------------------------------------------------------------------------
  // Labels: a column right of the frame, and a label beside a curve that leaves the frame early
  // ---------------------------------------------------------------------------

  // Index labels at the heights where their curves end (want, in SVG units), LABEL_GAP apart and inside the frame:
  // the nearest such heights in the least-squares sense. In the order of the wanted heights, y_i - i LABEL_GAP must
  // not decrease; pooling adjacent violators gives the nearest such sequence, and clamping it to the frame keeps it
  // the nearest one that fits.
  function labelColumn(items, f) {
    const lo = f.top + 6, hi = f.bottom - 4;
    const list = items.map(it => ({ ...it })).sort((a, b) => a.want - b.want || a.order - b.order);
    const pools = [];
    list.forEach((it, i) => {
      pools.push({ sum: it.want - i * LABEL_GAP, count: 1 });
      while (pools.length > 1) {
        const b = pools[pools.length - 1], a = pools[pools.length - 2];
        if (a.sum / a.count <= b.sum / b.count) break;
        a.sum += b.sum; a.count += b.count; pools.pop();
      }
    });
    const top = hi - (list.length - 1) * LABEL_GAP;
    let i = 0;
    for (const pool of pools) {
      const z = Math.min(top, Math.max(lo, pool.sum / pool.count));
      for (let n = 0; n < pool.count; n++, i++) list[i].y = z + i * LABEL_GAP;
    }
    return list.sort((a, b) => a.order - b.order);
  }
  // Whether a polyline in SVG units enters a box widened by g on every side (each segment clipped to the box)
  function enters(points, box, g) {
    const x0 = box.x0 - g, x1 = box.x1 + g, y0 = box.y0 - g, y1 = box.y1 + g;
    for (let i = 0; i < points.length; i++) {
      const p = points[i], q = points[i + 1];
      if (!p) continue;
      if (p[0] > x0 && p[0] < x1 && p[1] > y0 && p[1] < y1) return true;
      if (!q) continue;
      const dx = q[0] - p[0], dy = q[1] - p[1];
      let t0 = 0, t1 = 1, hit = true;
      for (const [pp, qq] of [[-dx, p[0] - x0], [dx, x1 - p[0]], [-dy, p[1] - y0], [dy, y1 - p[1]]]) {
        if (pp === 0) { if (qq <= 0) { hit = false; break; } continue; }
        const r = qq / pp;
        if (pp < 0) { if (r > t0) t0 = r; } else if (r < t1) t1 = r;
        if (t0 >= t1) { hit = false; break; }
      }
      if (hit) return true;
    }
    return false;
  }
  // A label beside a curve that does not reach the right edge inside the frame. The places tried, in order: the
  // lowest visible sample on the half n_g >= 0, then on the half n_g < 0, then every fifth visible sample of the
  // half n_g >= 0 and of the half n_g < 0, the lower first; at each, above the curve, below it, right of it, left of
  // it. The first place inside the frame whose box keeps GAP from every other curve, from the marks and from the
  // labels placed wins; if none does, the first place inside the frame.
  function besideLabel(text, own, others, f, placed) {
    const mid = f.left + f.fw / 2, w = textWidth(text), h = ASCENT + DESCENT + (hasSub(text) ? SUB : 0);
    const visible = own.filter(p => p && p[1] >= f.top && p[1] <= f.bottom), anchors = [];
    const lowest = list => list.reduce((at, p) => (!at || p[1] > at[1] ? p : at), null);
    const halves = [visible.filter(p => p[0] >= mid), visible.filter(p => p[0] < mid)];
    for (const half of halves) { const at = lowest(half); if (at) anchors.push(at); }
    for (const half of halves) anchors.push(...half.filter((_, i) => i % 5 === 0).sort((a, b) => b[1] - a[1]));
    const apart = b => placed.every(q => !q.box || b.x1 + GAP <= q.box.x0 || q.box.x1 + GAP <= b.x0 || b.y1 + GAP <= q.box.y0 || q.box.y1 + GAP <= b.y0);
    const clear = b => apart(b) && others.every(c => !enters(c, b, GAP)) && !enters(own, b, 1);
    let first = null;
    for (const [x, y] of anchors) {
      const boxes = [
        { x0: x - w / 2, x1: x + w / 2, y0: y - 4 - h, y1: y - 4 },
        { x0: x - w / 2, x1: x + w / 2, y0: y + 4, y1: y + 4 + h },
        { x0: x + 6, x1: x + 6 + w, y0: y - h / 2, y1: y + h / 2 },
        { x0: x - 6 - w, x1: x - 6, y0: y - h / 2, y1: y + h / 2 }
      ].filter(b => b.x0 >= f.left + 1 && b.x1 <= f.right - 1 && b.y0 >= f.top + 1 && b.y1 <= f.bottom - 1);
      const box = boxes.find(clear);
      if (box) return { box, clear: true, baseline: box.y0 + ASCENT };
      if (!first && boxes.length) first = boxes[0];
    }
    return first ? { box: first, clear: false, baseline: first.y0 + ASCENT } : null;
  }

  // ---------------------------------------------------------------------------
  // The drawn content of each plot, in data units: fills, series in drawing order, marks and labels
  // ---------------------------------------------------------------------------

  const line = (id, level, role, dash, width, points) => ({ id, level, role, dash, width, points });
  // Where a density carries its level's marker: its highest sample on 0 <= phi <= pi (samples 180 to 360), the
  // first of any that tie to 1e-9 of the frame
  function peakIndex(curve) {
    let best = 180;
    for (let j = 181; j < curve.length; j++) if (curve[j][1] > curve[best][1] + 1e-9) best = j;
    return best;
  }
  function potentialDrawn(P) {
    const K = P.curves.length;
    const fills = [{ id: 'potential', role: 'reference', opacity: SHADE, base: null, points: P.potential }];
    for (let k = 0; k < K; k++) fills.push({ id: `density-${k}`, role: LEVEL_ROLES[k], opacity: FILL, base: P.energies[k], points: P.curves[k] });
    const series = [line('potential', null, 'reference', STYLE.solid, WIDTH.potential, P.potential)];
    for (let k = 0; k < K; k++) series.push(line(`level-${k}`, k, LEVEL_ROLES[k], STYLE.level, WIDTH.level, P.levels[k]));
    for (let k = 0; k < K; k++) series.push(line(`density-${k}`, k, LEVEL_ROLES[k], STYLE.solid, WIDTH.density, P.curves[k]));
    const labels = P.curves.map((c, k) => ({ id: `density-${k}`, text: String(k), role: LEVEL_ROLES[k], end: c[c.length - 1][1] }));
    return { fills, series, marks: P.curves.map((c, k) => { const [x, y] = c[peakIndex(c)]; return { id: `density-${k}`, shape: SHAPES[k], role: LEVEL_ROLES[k], x, y }; }), marker: null, labels };
  }
  function levelsDrawn(D, s, F) {
    const i = s.kng + 100;
    const series = D.parabolas.map(p => line(`parabola-${p.n}`, null, 'reference', STYLE.parabola, WIDTH.parabola, p.points));
    series.push(line('marker', null, 'reference', STYLE.dotted, WIDTH.marker, [[s.ng, F.y[0]], [s.ng, F.y[1]]]));
    D.curves.forEach((c, k) => series.push(line(`level-${k}`, k, LEVEL_ROLES[k], STYLE.solid, WIDTH.curve, c)));
    const marks = D.curves.map((c, k) => ({ id: `level-${k}`, shape: SHAPES[k], role: LEVEL_ROLES[k], x: c[i][0], y: c[i][1] }));
    const labels = D.curves.map((c, k) => ({ id: `level-${k}`, text: String(k), role: LEVEL_ROLES[k], end: c[c.length - 1][1], series: `level-${k}` }));
    return { fills: [], series, marks, marker: s.ng, labels, beside: true };
  }
  function dispersionDrawn(D, at, s, F) {
    const series = [line('marker', null, 'reference', STYLE.dotted, WIDTH.marker, [[s.ratio, F.y[0]], [s.ratio, F.y[1]]])];
    D.asymptotic.forEach((c, k) => series.push(line(`asymptotic-${k}`, k, LEVEL_ROLES[k], STYLE.dashed, WIDTH.asymptotic, c)));
    D.exact.forEach((c, k) => series.push(line(`dispersion-${k}`, k, LEVEL_ROLES[k], STYLE.solid, WIDTH.curve, c)));
    const marks = D.exact.map((_, k) => ({ id: `dispersion-${k}`, shape: SHAPES[k], role: LEVEL_ROLES[k], x: s.ratio, y: Math.abs(at[k]) }));
    const labels = D.exact.map((c, k) => ({ id: `dispersion-${k}`, text: String(k), role: LEVEL_ROLES[k], end: c[c.length - 1][1], series: `dispersion-${k}` }));
    return { fills: [], series, marks, marker: s.ratio, labels, beside: true };
  }
  function transitionsDrawn(T, s, F) {
    const { e01, alpha } = TRANSITION;
    const series = [line('marker', null, 'reference', STYLE.dotted, WIDTH.marker, [[s.ratio, F.y[0]], [s.ratio, F.y[1]]]),
      line('transmon-e01', null, e01.role, STYLE.dashed, WIDTH.asymptotic, T.transmonE01),
      line('transmon-alpha', null, alpha.role, STYLE.dashed, WIDTH.asymptotic, T.transmonAlpha),
      line('e01', null, e01.role, STYLE.solid, WIDTH.curve, T.e01),
      line('alpha', null, alpha.role, STYLE.solid, WIDTH.curve, T.alpha)];
    const marks = [{ id: 'e01', shape: e01.shape, role: e01.role, x: s.ratio, y: s.values.e01 }, { id: 'alpha', shape: alpha.shape, role: alpha.role, x: s.ratio, y: s.values.alpha }];
    const labels = [{ id: 'e01', text: e01.text, role: e01.role, end: T.e01[T.e01.length - 1][1], series: 'e01' }, { id: 'alpha', text: alpha.text, role: alpha.role, end: T.alpha[T.alpha.length - 1][1], series: 'alpha' }];
    return { fills: [], series, marks, marker: s.ratio, labels, beside: true };
  }

  // The full SVG of one plot at the width w
  function plotMarkup(spec, width, drawn, uid, energy) {
    const f = frameAt(spec, width, energy), clip = `${uid}-clip`;
    const svgPoints = new Map(drawn.series.map(s => [s.id, toSvg(s.points, f)]));
    let body = drawn.fills.map(fill => fillMarkup(fill, f)).join('');
    body += drawn.series.map(s => seriesMarkup(s, svgPoints.get(s.id))).join('');
    // the marks at the chosen value, outside the clip, drawn where they lie inside the frame
    let marks = '';
    for (const m of drawn.marks) {
      const X = f.X(m.x), Y = f.Y(m.y);
      if (Number.isFinite(X) && Number.isFinite(Y) && Y >= f.top - 0.5 && Y <= f.bottom + 0.5) marks += markSvg(m.shape, m.role, X, Y, MARK, m.id);
    }
    const cap = drawn.marker === null ? '' : `<path data-mark="cap" d="M${r2(f.X(drawn.marker) - 4.5)} ${f.top - 9}H${r2(f.X(drawn.marker) + 4.5)}L${r2(f.X(drawn.marker))} ${f.top - 1}Z" fill="var(--plot-reference)" stroke="none"/>`;
    // the labels: in the column where the curve ends inside the frame, else beside the curve (levels plot)
    const inFrame = y => Number.isFinite(y) && y >= f.top - 0.5 && y <= f.bottom + 0.5;
    const column = [], beside = [];
    drawn.labels.forEach((L, order) => {
      const Y = f.Y(L.end);
      if (inFrame(Y)) column.push({ ...L, want: Y, order });
      else if (drawn.beside) beside.push(L);
    });
    const placed = labelColumn(column, f).map(it => {
      const x0 = f.right + 7, base = it.y + 4;
      const box = { x0, x1: x0 + textWidth(it.text), y0: base - ASCENT, y1: base + DESCENT + (hasSub(it.text) ? SUB : 0) };
      return { id: it.id, text: it.text, role: it.role, column: true, want: it.want, y: it.y, x: x0, box, clear: true, baseline: base };
    });
    // the marks at the chosen value are obstacles for a beside label
    const markBoxes = drawn.marks.map(m => ({ box: { x0: f.X(m.x) - MARK - 1, x1: f.X(m.x) + MARK + 1, y0: f.Y(m.y) - MARK - 1, y1: f.Y(m.y) + MARK + 1 } }));
    for (const L of beside) {
      const own = svgPoints.get(L.series), others = drawn.series.filter(s => s.id !== L.series && s.id !== 'marker').map(s => svgPoints.get(s.id));
      const b = besideLabel(L.text, own, others, f, placed.concat(markBoxes));
      if (b) placed.push({ id: L.id, text: L.text, role: L.role, column: false, box: b.box, clear: b.clear, x: (b.box.x0 + b.box.x1) / 2, y: b.baseline - 4, baseline: b.baseline });
    }
    let labels = '';
    for (const p of placed) {
      if (p.column && Math.abs(p.y - p.want) > 2) labels += `<path d="M${f.right + 1} ${r2(p.want)}L${f.right + 5} ${r2(p.y)}" stroke="var(--plot-${p.role})" stroke-width="1" fill="none"/>`;
      const anchor = p.column ? 'start' : 'middle';
      labels += `<text x="${r2(p.x)}" y="${r2(p.y + 4)}" text-anchor="${anchor}" font-size="${FONT}" fill="var(--plot-${p.role})" stroke="var(--panel)" stroke-width="3" stroke-linejoin="round" paint-order="stroke" data-label="${p.id}">${svgText(p.text)}</text>`;
    }
    const svg = `<svg xmlns="${SVG_NS}" viewBox="0 0 ${f.width} ${f.height}" width="100%" role="img" aria-label="${esc(spec.title)}" data-output="${spec.id}">` +
      `<defs><clipPath id="${clip}"><rect x="${f.left}" y="${f.top}" width="${f.fw}" height="${f.fh}"/></clipPath></defs>` +
      axesMarkup(spec, f) + `<g clip-path="url(#${clip})">${body}</g>` +
      `<g class="plot-annotation" data-marks="${spec.id}">${cap}${marks}</g><g class="plot-annotation plot-curve-labels">${labels}</g></svg>`;
    return { svg, frame: f, labels: placed };
  }

  // ---------------------------------------------------------------------------
  // Legends: the line styles of each plot in neutral samples, and the level key above the plots
  // ---------------------------------------------------------------------------

  const legendItem = (sample, text) => `<span class="legend-item">${SAMPLE(sample)}<span>${htmlText(text)}</span></span>`;
  const neutral = (dash, width) => `<path d="M1 6H25" stroke="var(--muted)" stroke-width="${width}" fill="none"${dash ? ` stroke-dasharray="${dash}"` : ''}/>`;
  const markerSample = `<path d="M13 3V12" stroke="var(--plot-reference)" stroke-width="${WIDTH.marker}" stroke-dasharray="${STYLE.dotted}" fill="none"/><path d="M9 0H17L13 4Z" fill="var(--plot-reference)" stroke="none"/>`;
  const amplitudeText = A => A.toPrecision(3);
  function legendEntries(id, amplitude) {
    if (id === 'potential') return [
      [`<path d="M1 3Q13 13 25 3V12H1Z" fill="var(--plot-reference)" fill-opacity="${SHADE}" stroke="none"/><path d="M1 3Q13 13 25 3" stroke="var(--plot-reference)" stroke-width="${WIDTH.potential}" fill="none"/>`, 'potential U = −E_{J} cos φ, shaded below'],
      [neutral(STYLE.level, WIDTH.level), 'level E_{k}, dashed where U < E_{k}'],
      [`<path d="M1 10H25" stroke="var(--muted)" stroke-width="1" stroke-dasharray="${STYLE.level}" fill="none"/><path d="M1 10C7 10 9 2 13 2S19 10 25 10Z" fill="var(--muted)" fill-opacity="${FILL}" stroke="none"/><path d="M1 10C7 10 9 2 13 2S19 10 25 10" stroke="var(--muted)" stroke-width="${WIDTH.density}" fill="none"/>`, `E_{k} + A|ψ_{k}|², A = ${amplitudeText(amplitude)} E_{C} rad`]];
    if (id === 'levels') return [
      [neutral(STYLE.solid, WIDTH.curve), 'level E_{k}'],
      [`<path d="M1 6H25" stroke="var(--plot-reference)" stroke-width="${WIDTH.parabola}" stroke-dasharray="${STYLE.parabola}" fill="none"/>`, 'charge state n alone, 4(n − n_{g})²'],
      [markerSample, 'chosen gate charge']];
    if (id === 'dispersion') return [
      [neutral(STYLE.solid, WIDTH.curve), '|ϵ_{k}| in the window |n| ≤ N'],
      [neutral(STYLE.dashed, WIDTH.asymptotic), 'asymptotic form, from E_{J}/E_{C} = 5'],
      [markerSample, 'chosen ratio']];
    return [
      [neutral(STYLE.solid, WIDTH.curve), 'E_{01} and α'],
      [neutral(STYLE.dashed, WIDTH.asymptotic), 'transmon forms √(8E_{J}/E_{C}) − 1 and −1'],
      [markerSample, 'chosen ratio']];
  }
  const legendMarkup = entries => entries.map(([sample, text]) => legendItem(sample, text)).join('');
  const keyMarkup = K => `<span class="legend-item"><span>Level k</span></span>` + Array.from({ length: K }, (_, k) => `<span class="legend-item" data-key="${k}">${swatch(k)}<span>${k}</span></span>`).join('');

  StudyLab.register('cooper-pair-box-spectrum', function mount(root, ctx) {
    const model = ctx.model;
    const doc = root.ownerDocument || document;
    const make = (tag, parent, className) => {
      const e = doc.createElement(tag);
      if (className) e.className = className;
      if (parent) parent.appendChild(e);
      return e;
    };
    const SPECS = plotSpecs(model);
    const param = id => ctx.card.parameters.find(p => p.id === id);

    // The equation display at the top of the interactive area: the matrix the lab diagonalizes, in two rows
    const definition = make('section', root, 'lab-state-definition');
    Object.assign(definition.style, { padding: '16px 20px', minWidth: '0', fontSize: '14px' });
    definition.setAttribute('aria-label', HEADER_TITLE);
    const definitionTitle = make('strong', definition);
    definitionTitle.textContent = HEADER_TITLE;
    const definitionRows = make('div', definition);
    Object.assign(definitionRows.style, { display: 'flex', flexWrap: 'wrap', alignItems: 'center', columnGap: '28px', maxWidth: '100%' });
    const rows = HEADER_ROWS.map(([name, tex]) => {
      const row = make('div', definitionRows);
      // 2 px on the right hold the 2 px strut KaTeX sets after a fraction, so the row does not scroll
      Object.assign(row.style, { flex: '0 1 auto', minWidth: '0', maxWidth: '100%', overflowX: 'auto', paddingRight: '2px' });
      row.setAttribute('tabindex', '0');
      row.setAttribute('role', 'group');
      row.setAttribute('aria-label', name);
      row.innerHTML = ctx.tex(tex, { display: true });
      return row;
    });

    const layout = ctx.layout(root);

    // The controls: the ratio on its 151 positions, the SDK's sliders for the other knobs, the presets and Defaults
    const ratioSpec = param('ratio');
    const ratioHolder = make('label', layout.controls, 'lab-control');
    const ratioLabel = make('span', ratioHolder, 'control-label');
    const compiled = ctx.card.rendered && ctx.card.rendered.parameters && ctx.card.rendered.parameters.ratio;
    ratioLabel.innerHTML = ((compiled && compiled.symbol) || ctx.tex(ratioSpec.symbol)) + ' ' + esc(ratioSpec.label);
    ratioHolder.title = String(ratioSpec.meaning).replace(/\$/g, '');
    const ratioInput = make('input', ratioHolder);
    ratioInput.type = 'range';
    ratioInput.min = '0';
    ratioInput.max = String(model.RATIO_POSITIONS - 1);
    ratioInput.step = '1';
    ratioInput.id = `${ctx.id}-ratio`;
    const ratioOutput = make('output', ratioHolder);
    ratioOutput.htmlFor = ratioInput.id;
    const onRatioInput = () => ctx.state.set('ratio', model.ratioAt(Number(ratioInput.value)));
    ratioInput.addEventListener('input', onRatioInput);
    function refreshRatio() {
      const r = ctx.state.get('ratio'), text = model.formatRatio(r);
      ratioInput.value = String(model.ratioPosition(r));
      ratioInput.setAttribute('aria-valuetext', text);
      ratioOutput.textContent = text;
    }
    for (const id of ['ng', 'levels', 'nmax']) ctx.controls.slider(layout.controls, param(id));
    const bar = make('div', layout.controls, 'presets');
    const presetButtons = (ctx.card.presets || []).map(p => {
      const b = ctx.controls.button(bar, { label: p.label, onClick: () => ctx.state.applyPreset(p.id) });
      b.title = p.shows || '';
      return b;
    });
    const defaultsButton = ctx.controls.button(bar, { label: 'Defaults', onClick: () => ctx.state.reset() });

    // The level key, then the plots: one column until each of two gets at least 300 px
    const key = make('div', layout.plots, 'plot-legend');
    Object.assign(key.style, { fontSize: '12px', margin: '4px 0 2px' });
    key.setAttribute('aria-label', 'Level colors and markers');
    const grid = make('div', layout.plots, 'lab-plot-row');
    Object.assign(grid.style, { display: 'flex', flexWrap: 'wrap', gap: `0 ${CELL_GAP}px`, alignItems: 'flex-start' });
    const host = typeof window !== 'undefined' ? window : null;
    const wide = host && typeof host.matchMedia === 'function' ? host.matchMedia(WIDE) : null;
    const outputs = ctx.card.outputs || [];
    const plots = SPECS.map(spec => {
      const cell = make('div', grid, 'lab-plot-cell');
      Object.assign(cell.style, { flex: `1 1 max(300px, calc(50% - ${CELL_GAP / 2}px))`, minWidth: '0' });
      const figure = make('figure', cell, 'study-plot');
      Object.assign(figure.style, { overflowX: 'hidden' });
      const caption = make('figcaption', figure, 'plot-title');
      const cardTitle = (outputs.find(o => o.id === spec.id) || {}).title || spec.title;
      // the card's title with its formula; KaTeX's line height is set to 1, so that the title keeps the height
      // of the others
      caption.innerHTML = String(cardTitle).split(/(\$[^$]+\$)/).map(part => (/^\$[^$]+\$$/.test(part) ? ctx.tex(part.slice(1, -1)) : esc(part))).join('');
      if (typeof caption.querySelectorAll === 'function') for (const k of caption.querySelectorAll('.katex')) k.style.lineHeight = '1';
      const holder = make('div', figure, 'plot-svg');
      const legend = make('div', figure, 'plot-legend');
      // the SDK's legend size: the stylesheet gives .plot-legend 10 px, and the SDK sets its own legends to 12 px
      legend.style.fontSize = '12px';
      legend.style.paddingBottom = '4px';               // room for the subscripts of the last row
      return { spec, cell, figure, caption, holder, legend, width: 0, markup: null, shownSvg: null, shownLegend: null };
    });
    const widthOf = node => (node && typeof node.getBoundingClientRect === 'function' ? node.getBoundingClientRect().width : 0);

    // The plot data, recomputed only when an input of that plot changes
    const memo = new Map();
    function cached(id, k, compute) {
      const hit = memo.get(id);
      if (hit && hit.key === k) return hit.value;
      const value = compute();
      memo.set(id, { key: k, value });
      return value;
    }
    let destroyed = false, last = null, drawn = null, data = null, shownKey = null;
    function plotData(s) {
      const frame = cached('frame', `${s.ratio}|${s.N}|${s.K}`, () => model.potentialFrame(s.ratio, s.N, s.K));
      return {
        frame,
        potential: cached('potential', `${s.ratio}|${s.kng}|${s.N}|${s.K}`, () => model.potentialPlot(s.ratio, s.ng, s.N, s.K, frame)),
        levels: cached('levels', `${s.ratio}|${s.N}|${s.K}`, () => model.levelsPlot(s.ratio, s.N, s.K)),
        dispersion: cached('dispersion', `${s.N}|${s.K}`, () => model.dispersionPlot(s.N, s.K)),
        dispersionAt: cached('dispersionAt', `${s.ratio}|${s.N}|${s.K}`, () => model.dispersions(s.ratio, s.K, s.N)),
        transitions: cached('transitions', `${s.kng}|${s.N}`, () => model.transitionPlot(s.ng, s.N))
      };
    }
    function render(p) {
      if (!drawn) return;
      p.width = Math.round(widthOf(p.figure) || widthOf(p.cell) || 600);
      p.markup = plotMarkup(p.spec, p.width, drawn[p.spec.id], `${ctx.id}-${p.spec.id}`, data.frame);
      if (p.markup.svg !== p.shownSvg) { p.holder.innerHTML = p.markup.svg; p.shownSvg = p.markup.svg; }
      const legendHtml = legendMarkup(legendEntries(p.spec.id, data.frame.amplitude));
      if (legendHtml !== p.shownLegend) { p.legend.innerHTML = legendHtml; p.shownLegend = legendHtml; }
      p.legend.style.flexDirection = p.width < NARROW ? 'column' : 'row';
    }
    const observers = plots.map(p => {
      if (typeof ResizeObserver !== 'function') return null;
      const o = new ResizeObserver(() => { if (!destroyed && Math.round(widthOf(p.figure)) !== p.width) render(p); });
      o.observe(p.figure);
      return o;
    });
    const onResize = () => { if (!destroyed) for (const p of plots) if (Math.round(widthOf(p.figure)) !== p.width) render(p); };
    if (!observers.some(Boolean) && host && typeof host.addEventListener === 'function') host.addEventListener('resize', onResize);

    function columns() {
      const group = layout.readouts && typeof layout.readouts.querySelector === 'function' ? layout.readouts.querySelector(':scope > .readout-items') : null;
      if (group) Object.assign(group.style, { display: 'grid', gridTemplateColumns: wide && wide.matches ? 'repeat(2, minmax(0, 1fr))' : 'minmax(0, 1fr)', gap: '14px 20px' });
    }
    function draw() {
      if (destroyed) return;
      const s = model.summary(ctx.state.all());
      last = s;
      data = plotData(s);
      drawn = {
        potential: potentialDrawn(data.potential), levels: levelsDrawn(data.levels, s, model.FRAMES.levels),
        dispersion: dispersionDrawn(data.dispersion, data.dispersionAt, s, model.FRAMES.dispersion),
        transitions: transitionsDrawn(data.transitions, s, model.FRAMES.transitions)
      };
      refreshRatio();
      const keyHtml = keyMarkup(s.K);
      if (keyHtml !== shownKey) { key.innerHTML = keyHtml; shownKey = keyHtml; }
      for (const p of plots) render(p);
      ctx.readouts(layout.readouts, s.readouts);
      columns();
    }

    const unsubscribe = ctx.state.onChange(draw);
    if (wide && typeof wide.addEventListener === 'function') wide.addEventListener('change', columns);
    draw();
    return {
      destroy() {
        destroyed = true;
        unsubscribe();
        ratioInput.removeEventListener('input', onRatioInput);
        for (const o of observers) if (o) o.disconnect();
        if (host && typeof host.removeEventListener === 'function') host.removeEventListener('resize', onResize);
        if (wide && typeof wide.removeEventListener === 'function') wide.removeEventListener('change', columns);
        last = null;
      },
      // For the checks: the plots, the controls, the equation display, the last update and the text estimate
      resize: onResize,
      plots, SPECS, HEADER_TITLE, HEADER_ROWS, MARGIN, FONT, GAP, LABEL_GAP, ASCENT, DESCENT, SUB, TITLE_X, STYLE, WIDTH, WIDE,
      LEVEL_ROLES, SHAPES, TRANSITION, SHADE, FILL, MARK,
      textWidth, plain, svgText, htmlText, tickText, powerText, piText, shapePath, frameAt, energyTicks, labelColumn, enters, peakIndex,
      legendEntries, key,
      ratio: { holder: ratioHolder, label: ratioLabel, input: ratioInput, output: ratioOutput },
      presetButtons, defaultsButton, memo,
      definition: { section: definition, title: definitionTitle, rows },
      get last() { return last; },
      get drawn() { return drawn; },
      get data() { return data; }
    };
  });
})();

}).call(window);
