/* zero-pi-spectrum: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['zero-pi-spectrum'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // The 0-π qubit: its levels against flux, its potential and its six lowest states. Energies as E/h in GHz, the
  // flux in units of the flux quantum Phi_0 = h/2e, phases in rad. With the decoupled coordinate zeta set aside, the
  // Hamiltonian of the result box is
  //   H = 2 E_CJ n_phi^2 + E_L phi^2 + 4 E_Ctheta (n_theta - n_g)^2 - 2 E_J cos(theta) cos(phi - phi_ext/2),
  // theta compact (the node combination shifted by phi_ext/2), phi extended, phi_ext = 2 pi Phi_ext/Phi_0. Fixed:
  // E_C/h = 0.15 GHz and E_CJ/h = 10 GHz, so 4 E_Ctheta = 2/(1/E_CJ + 1/E_C); the knobs are the flux, the offset
  // charge n_g of theta, E_J and E_L.
  //
  // The basis: the first M = 40 Fock states |j> of an oscillator of phi with the fixed zero-point phase s = 1.8 rad,
  // phi = s (a + a^dag) and n_phi = i (a^dag - a)/(2 s), and the 2 N_ch + 1 = 17 pair states |n> of theta,
  // |n| <= 8, with e^{i theta}|n> = |n + 1>, so cos(theta) = (d + d^dag)/2. The circuit's own oscillator has the
  // zero-point phase phi_zpf = (E_CJ/2 E_L)^(1/4), 2.49 at the default and 4.73 at E_L/h = 0.01 GHz; its Fock
  // states are too wide to resolve a state inside one well of the junctions' cosine when E_L is small, so the
  // lab uses one width for every setting. In that basis
  //   2 E_CJ n_phi^2 + E_L phi^2 = A (2 a^dag a + 1) + B (a^2 + a^dag^2),  A = E_L s^2 + E_CJ/(2 s^2),
  //   B = E_L s^2 - E_CJ/(2 s^2),
  // so <j|.|j> = A (2j + 1) and <j + 2|.|j> = B sqrt((j + 1)(j + 2)); B vanishes at s = phi_zpf. The product state
  // |j>|n> has the index (n + N_ch) M + j (charge-major). With c = phi_ext/2 the matrix is real and symmetric:
  //   the charge diagonal 4 E_Ctheta (n - n_g)^2, and n to n +- 1:  -E_J <j| cos(phi - c) |j'>,
  //   <m| cos(phi - c) |l> = sqrt(l!/m!) s^(m-l) e^(-s^2/2) L_l^(m-l)(s^2) cos((m - l) pi/2 - c),  m >= l,
  // with the generalized Laguerre polynomials by their three-term recurrence and the factorial ratios in
  // logarithms. The absolute energies are kept (the zero-point terms included), so that E_k can be set against the
  // potential's minimum and saddles.
  //
  // The levels: shift and invert. The matrix is block tridiagonal in the charge, so H - sigma = L L^T by block
  // Cholesky (diagonal blocks L_a, coupling blocks G_a = B L_{a-1}^{-T}), which succeeds exactly when H - sigma is
  // positive definite. H >= -2 E_J on the truncated basis (the oscillator and charge terms are compressions of
  // positive operators, and the coupling has norm at most 2 E_J), so sigma_0 = -2 E_J - 0.5 GHz always factors.
  // Stage 1: a block Krylov space of (H - sigma_0)^{-1} from two fixed start vectors, 12 vectors, gives an upper
  // bound E_est of the ground level. Stage 2: sigma_1 = E_est - 0.25 GHz (the offset doubled until the factorization
  // succeeds), a block Krylov space of (H - sigma_1)^{-1} from the same two start vectors, with full
  // reorthogonalization (classical Gram-Schmidt, twice), and Rayleigh-Ritz on the projected matrix (Householder tridiagonalization and the implicit QL method).
  // A block of two resolves the exact double degeneracy at half a flux quantum with n_g = 1/2. The checks at 40, 56,
  // 72, 88 and 104 vectors pass when each of the seven lowest levels has the residual |H v - E v| < 1e-9 GHz,
  // computed with the original operator; if none passes, the 680 by 680 matrix is diagonalized densely
  // (Householder tridiagonalization and the implicit QL method). Eigenvector sign rule: the component of largest
  // magnitude is positive (between components equal to within a relative 1e-12, the first).
  //
  // The sweep: the five lowest transitions f_0k = (E_k - E_0)/h at the 21 fluxes 0, 0.025, ..., 0.5, mirrored to
  // the 41 points of [0, 1] by Phi -> 1 - Phi (shifting theta by pi and reversing phi carries phi_ext to
  // 2 pi - phi_ext, for every n_g). It depends on n_g, E_J and E_L and is kept for each setting computed; the
  // default sweep is embedded as data (DEFAULT_SWEEP). Everything at the chosen flux is computed at that flux.
  //
  // The states: psi_k(theta, phi) = sum_j sum_n c_jn <phi|j>_s e^{i n theta}/sqrt(2 pi), with <phi|j>_s the
  // normalized Fock function of phi in rad of the basis oscillator, (sqrt 2 s)^(-1/2) h_j(phi/(sqrt 2 s)), h_j the
  // Hermite functions; plotted as |psi_k|^2 in rad^-2 on theta = -pi/2 + 2 pi i/48, i = 0..47, and
  // phi = -4 pi + 8 pi l/128, l = 0..128. At n_g = 0 every level is even or odd under n -> -n (theta -> -theta),
  // so psi_k is real or i times real; the sign of that real function is returned (its value of largest magnitude
  // on the grid made positive). At other n_g the states are complex and no sign is returned. Two levels within
  // 1e-6 GHz of each other form an exact pair, and both panels show the pair's mean density, which does not depend
  // on the vectors the solver picks inside it. At half a flux quantum with n_g = 1/2 a symmetry pairs every level
  // (see stateMaps), and consecutive levels are paired there.
  //
  // The potential: V(theta, phi) = E_L phi^2 - 2 E_J cos(theta) cos(phi - c), shown as V - V_min on the same grid,
  // with its critical points in the window: on theta = 0 and theta = pi the roots of dV/dphi = 0 (minima or saddles
  // by the signs of the two curvatures), and off those lines the saddles at phi = c + pi/2 + m pi with
  // cos(theta) = -E_L phi/(E_J sin(phi - c)). V_min is the lowest minimum.
  //
  // Step grids: the flux is replaced by k/200, n_g by k/100 and E_J by k/20 with integers k; E_L, set on a
  // logarithmic slider, is rounded to four significant figures. Pure arithmetic: no DOM, no storage, no clock; the
  // only draws come from the fixed-seed generator of the start vectors.

  const MINUS = '−';
  const LAB = 'zero-pi-spectrum';
  const FOCK_STATES = 40;
  const CHARGE_CUTOFF = 8;
  const BASIS_SCALE = 1.8;
  const EC_GHZ = 0.15;
  const ECJ_GHZ = 10;
  const SWEEP_STEP = 0.025;
  const SWEEP_FLUXES = 21;
  const GRID_THETA = 48;
  const GRID_PHI = 129;
  const PHI_HALF = 4 * Math.PI;
  const THETA_LOW = -Math.PI / 2;
  const BLOCK_SIZE = 2;
  const STAGE_ONE = 12;
  const CHECKS = Object.freeze([40, 56, 72, 88, 104]);
  const FIRST_OFFSET = 0.25;
  const RESIDUAL_TOLERANCE = 1e-9;
  const PAIR_TOLERANCE = 1e-6;
  const PARITY_TOLERANCE = 1e-6;
  const DENSITY_MAX = 0.4;
  const POTENTIAL_MAX = 20;
  const POTENTIAL_STEP = 2;
  const LEVELS = 7;
  const SHOWN = 6;
  const TRANSITIONS = 5;
  const FRAME_GHZ = 4;
  const START_SEED = 20261202;
  const READOUT_DIGITS = 4;
  const READOUT_FLOOR = 1e-9;
  const SCIENTIFIC_BELOW = 1e-2;
  const CACHE_SIZE = 24;

  // The default sweep at E_J/h = 5 GHz, E_L/h = 0.13 GHz, n_g = 0 on the lab's basis: rows [flux, f_01, ..., f_05],
  // transitions in GHz at full double precision, at the 21 computed fluxes 0, 0.025, ..., 0.5. Computed separately
  // by an independent route (the same basis assembled by another program and diagonalized densely by cyclic
  // Jacobi); the checks compare it with this model's own sweep to 1e-9 GHz.
  const DEFAULT_SWEEP = Object.freeze([
    [0, 0.6936772948220421, 1.4234030433211626, 1.9144539254788429, 2.0382771891639226, 2.4326353171701767],
    [0.025, 0.6908335584367841, 1.4232070783568274, 1.9173849504488691, 2.0363840903569717, 2.432128608012297],
    [0.05, 0.6823848837393766, 1.4226163660913578, 1.9260924782793305, 2.030737840045763, 2.430610979978053],
    [0.075, 0.6685678153324415, 1.4216223290938266, 1.9403302644930278, 2.0214355588151625, 2.42809064860461],
    [0.1, 0.6497430470069222, 1.4202102449713139, 1.9597190296486957, 2.0086327500445016, 2.4245839111564207],
    [0.125, 0.6263550319778749, 1.4183585744303615, 1.9837823684862355, 1.9925349198323716, 2.4201199108416898],
    [0.15, 0.5988905067860759, 1.4160379548256228, 1.973387863275918, 2.0119797785994242, 2.4147494924414183],
    [0.175, 0.5678431241475164, 1.4132097895923867, 1.95146803312565, 2.043725955709479, 2.408561819482647],
    [0.2, 0.5336877079488914, 1.409824340372003, 1.9270742132034666, 2.0783846064117206, 2.4017170073489194],
    [0.225, 0.49686441960887295, 1.4058182070569796, 1.9005213845875595, 2.115216815119164, 2.3945144741364532],
    [0.25, 0.4577712269629991, 1.4011110711652441, 1.8721373122828888, 2.1532358338546636, 2.387546793744011],
    [0.275, 0.4167624404541188, 1.3956016030998475, 1.8422620640564848, 2.1908441526565063, 2.382065506231361],
    [0.3, 0.3741512814673468, 1.3891625444886022, 1.8112504066926565, 2.2250090581253734, 2.3808048642091624],
    [0.325, 0.3302150641743842, 1.3816352764876867, 1.7794767494818324, 2.2502714425565005, 2.3889704982791415],
    [0.35, 0.28520244132595335, 1.3728248762671056, 1.7473419233317973, 2.2612777899101606, 2.411704406394962],
    [0.375, 0.23934355537426483, 1.3624981400051563, 1.7152805784196765, 2.259129233710966, 2.4477336108429224],
    [0.4, 0.1928672987033251, 1.350390191064695, 1.6837679336092526, 2.248764110552618, 2.4919881667568813],
    [0.425, 0.1460419502840355, 1.336233180335753, 1.6533286329703958, 2.2336383105300768, 2.5409308595428115],
    [0.45, 0.09931734464722869, 1.3198523942464246, 1.6245804729432163, 2.2155524559279116, 2.5927801556740455],
    [0.475, 0.05417166383658201, 1.3016345054494303, 1.598611257084062, 2.195948573588176, 2.6465060640046496],
    [0.5, 0.024827343455232243, 1.2884437916182456, 1.5827773515295276, 2.1822380916628736, 2.6911634086181753]
  ].map(Object.freeze));

  const IDS = Object.freeze(['flux', 'ng', 'EJ', 'EL']);
  const RANGES = Object.freeze({
    flux: Object.freeze([0, 1]), ng: Object.freeze([0, 0.5]), EJ: Object.freeze([2.5, 10]), EL: Object.freeze([0.01, 0.3])
  });
  const GRIDS = Object.freeze({ flux: 200, ng: 100, EJ: 20 });   // steps 0.005, 0.01 and 0.05; E_L to four figures
  const EL_DIGITS = 4;
  const DEFAULTS = Object.freeze({ flux: 0, ng: 0, EJ: 5, EL: 0.13 });

  // Fixed frames: nothing rescales while a control moves
  const FRAMES = Object.freeze({
    sweep: Object.freeze({ x: Object.freeze([0, 1]), y: Object.freeze([0, FRAME_GHZ]) }),
    map: Object.freeze({ x: Object.freeze([-PHI_HALF, PHI_HALF]), y: Object.freeze([THETA_LOW, THETA_LOW + 2 * Math.PI]) }),
    potential: Object.freeze({ z: Object.freeze([0, POTENTIAL_MAX]), step: POTENTIAL_STEP }),
    density: Object.freeze({ z: Object.freeze([0, DENSITY_MAX]) })
  });

  // Readouts in display order: [id, label, units]
  const READOUTS = Object.freeze([
    ['r-f01', 'Qubit frequency $f_{01}$', 'GHz'],
    ['r-f01-zero', '$f_{01}$ at zero flux', 'GHz'],
    ['r-f01-half', '$f_{01}$ at half flux', 'GHz'],
    ['r-transitions', '$f_{02}$ to $f_{05}$', 'GHz'],
    ['r-family', 'Weight on the $\\theta=0$ wells, $\\psi_0$ and $\\psi_1$', null],
    ['r-saddle', 'Lowest saddle above $V_{\\min}$', 'GHz'],
    ['r-ground', 'Ground level above $V_{\\min}$', 'GHz'],
    ['r-omega', 'Oscillator frequency of $\\varphi$', 'GHz'],
    ['r-zpf', 'Circuit\'s $\\varphi_{\\mathrm{zpf}}$', 'rad'],
    ['r-pair', 'Pair energy $4E_{C\\theta}$', 'GHz'],
    ['r-basis', 'Basis:', null]
  ].map(Object.freeze));
  const READOUT_IDS = Object.freeze(READOUTS.map(r => r[0]));
  const BASIS_TEXT = `${FOCK_STATES} Fock states (s = ${BASIS_SCALE} rad) by ${2 * CHARGE_CUTOFF + 1} pair states`;

  // ---------------------------------------------------------------------------
  // Parameters
  // ---------------------------------------------------------------------------

  const clamp = (v, [lo, hi]) => Math.min(hi, Math.max(lo, v));
  function finite(...values) {
    for (const v of values) if (typeof v !== 'number' || !Number.isFinite(v)) throw new TypeError('the arguments must be finite numbers');
  }
  // The knob values, clamped to their ranges and snapped to their steps (E_L to four significant figures)
  function parameters(params) {
    if (params === null || typeof params !== 'object') throw new TypeError('parameters must be an object');
    for (const key of Object.keys(params)) if (!Object.hasOwn(DEFAULTS, key)) throw new RangeError(`Unknown parameter ${key}`);
    const p = { ...DEFAULTS, ...params };
    for (const key of IDS) if (typeof p[key] !== 'number' || !Number.isFinite(p[key])) throw new TypeError(`${key} must be a finite number`);
    const v = {};
    for (const key of IDS) {
      const x = clamp(p[key], RANGES[key]);
      v[key] = key === 'EL' ? Number(x.toPrecision(EL_DIGITS)) : (Math.round(x * GRIDS[key]) + 0) / GRIDS[key];
    }
    return Object.freeze({ values: Object.freeze({ ...v }), ...v });
  }
  // The physical values of a direct call (not clamped: the checks also call the model outside the knob ranges)
  function physical(params) {
    if (params === null || typeof params !== 'object') throw new TypeError('parameters must be an object');
    const p = { ...DEFAULTS, ...params };
    finite(p.flux, p.ng, p.EJ, p.EL);
    if (!(p.EL > 0) || !(p.EJ >= 0)) throw new RangeError('E_L must be positive and E_J at least 0');
    return p;
  }
  // The derived constants in GHz and rad
  function derived(EL) {
    finite(EL);
    if (!(EL > 0)) throw new RangeError('E_L must be positive');
    return Object.freeze({
      omega: Math.sqrt(8 * ECJ_GHZ * EL),            // hbar omega_phi/h
      zpf: Math.pow(ECJ_GHZ / (2 * EL), 0.25),       // the circuit's phi_zpf
      pair: 2 / (1 / ECJ_GHZ + 1 / EC_GHZ)           // 4 E_Ctheta/h
    });
  }

  // ---------------------------------------------------------------------------
  // The matrix
  // ---------------------------------------------------------------------------

  // The generalized Laguerre polynomial L_n^(k)(x) by the recurrence
  // (j + 1) L_{j+1} = (2j + 1 + k - x) L_j - (j + k) L_{j-1}, L_0 = 1, L_1 = 1 + k - x
  function laguerre(n, k, x) {
    finite(n, k, x);
    if (!Number.isInteger(n) || n < 0) throw new RangeError('n must be a nonnegative integer');
    if (n === 0) return 1;
    let a = 1, b = 1 + k - x;
    for (let j = 1; j < n; j++) { const c = ((2 * j + 1 + k - x) * b - (j + k) * a) / (j + 1); a = b; b = c; }
    return b;
  }
  const LOG_FACTORIAL = [0];
  function logFactorial(n) {
    for (let j = LOG_FACTORIAL.length; j <= n; j++) LOG_FACTORIAL.push(LOG_FACTORIAL[j - 1] + Math.log(j));
    return LOG_FACTORIAL[n];
  }
  // <m| cos(phi - c) |l> on the first M Fock states of the oscillator with phi = z (a + a^dag), row-major, symmetric
  function fockCosineMatrix(M, z, c) {
    finite(M, z, c);
    if (!Number.isInteger(M) || M < 1 || !(z > 0)) throw new RangeError('M must be a positive integer and z positive');
    const out = new Float64Array(M * M), x = z * z, lz = Math.log(z);
    for (let m = 0; m < M; m++) for (let n = 0; n <= m; n++) {
      const d = m - n;
      const prefactor = Math.exp(0.5 * (logFactorial(n) - logFactorial(m)) + d * lz - x / 2);
      const v = prefactor * laguerre(n, d, x) * Math.cos(d * Math.PI / 2 - c);
      out[m * M + n] = v;
      out[n * M + m] = v;
    }
    return out;
  }
  // The oscillator 2 E_CJ n_phi^2 + E_L phi^2 in the Fock basis of width s: { diag, off2 }, with diag[j] =
  // A (2j + 1) and off2[j] = B sqrt((j + 1)(j + 2)) between j and j + 2
  function oscillatorBands(M, s, EL) {
    finite(M, s, EL);
    const A = EL * s * s + ECJ_GHZ / (2 * s * s), B = EL * s * s - ECJ_GHZ / (2 * s * s);
    const diag = new Float64Array(M), off2 = new Float64Array(M);
    for (let j = 0; j < M; j++) { diag[j] = A * (2 * j + 1); off2[j] = j + 2 < M ? B * Math.sqrt((j + 1) * (j + 2)) : 0; }
    return Object.freeze({ A, B, diag, off2 });
  }
  // The charge diagonal 4 E_Ctheta (n - n_g)^2 for n = -Nch..Nch
  function chargeDiagonal(Nch, EC4, ng) {
    finite(Nch, EC4, ng);
    const out = new Float64Array(2 * Nch + 1);
    for (let n = -Nch; n <= Nch; n++) out[n + Nch] = EC4 * (n - ng) * (n - ng);
    return out;
  }
  // The Hamiltonian on the product basis. opts.M, opts.Nch and opts.s are for the checks; the lab uses 40, 8, 1.8.
  function zeroPiOperator(params, opts = {}) {
    const p = physical(params), M = opts.M === undefined ? FOCK_STATES : opts.M;
    const Nch = opts.Nch === undefined ? CHARGE_CUTOFF : opts.Nch, s = opts.s === undefined ? BASIS_SCALE : opts.s;
    const k = derived(p.EL), c = Math.PI * p.flux;          // c = phi_ext/2
    const cos = fockCosineMatrix(M, s, c), charge = chargeDiagonal(Nch, k.pair, p.ng), osc = oscillatorBands(M, s, p.EL);
    const N = charge.length, dim = M * N, EJ = p.EJ;
    const B = new Float64Array(M * M);
    for (let i = 0; i < M * M; i++) B[i] = -EJ * cos[i];
    const u = new Float64Array(M);
    // out = H v
    function matvec(v, out = new Float64Array(dim)) {
      for (let a = 0; a < N; a++) {
        const o = a * M, q = charge[a];
        for (let j = 0; j < M; j++) {
          let t = (osc.diag[j] + q) * v[o + j];
          if (j + 2 < M) t += osc.off2[j] * v[o + j + 2];
          if (j >= 2) t += osc.off2[j - 2] * v[o + j - 2];
          out[o + j] = t;
        }
        if (EJ === 0) continue;
        for (let l = 0; l < M; l++) u[l] = (a > 0 ? v[o - M + l] : 0) + (a + 1 < N ? v[o + M + l] : 0);
        for (let j = 0; j < M; j++) {
          let t = 0;
          const row = j * M;
          for (let l = 0; l < M; l++) t += B[row + l] * u[l];
          out[o + j] += t;
        }
      }
      return out;
    }
    // The full matrix, row-major
    function dense() {
      const A = new Float64Array(dim * dim);
      for (let a = 0; a < N; a++) for (let j = 0; j < M; j++) {
        const r = a * M + j;
        A[r * dim + r] = osc.diag[j] + charge[a];
        if (j + 2 < M) { A[r * dim + r + 2] = osc.off2[j]; A[(r + 2) * dim + r] = osc.off2[j]; }
        if (a + 1 < N) for (let l = 0; l < M; l++) { const w = B[j * M + l], cIdx = (a + 1) * M + l; A[r * dim + cIdx] = w; A[cIdx * dim + r] = w; }
      }
      return A;
    }
    // H - sigma = L L^T by block Cholesky, or null when H - sigma is not positive definite. The inverse is applied by
    // forward and back substitution: z_a = L_a^{-1}(b_a - Y_a^T z_{a-1}), x_a = L_a^{-T}(z_a - Y_{a+1} x_{a+1}),
    // with Y_a = L_{a-1}^{-1} B, so that G_a = Y_a^T
    function factor(sigma) {
      const Ls = [], Ys = [];
      for (let a = 0; a < N; a++) {
        const S = new Float64Array(M * M);
        for (let j = 0; j < M; j++) {
          S[j * M + j] = osc.diag[j] + charge[a] - sigma;
          if (j + 2 < M) { S[j * M + j + 2] = osc.off2[j]; S[(j + 2) * M + j] = osc.off2[j]; }
        }
        let Y = null;
        if (a > 0 && EJ !== 0) {
          const Lp = Ls[a - 1];
          Y = new Float64Array(M * M);                       // column-major solve, stored row-major: Y[i][col]
          const col = new Float64Array(M);
          for (let cIdx = 0; cIdx < M; cIdx++) {
            for (let i = 0; i < M; i++) col[i] = B[i * M + cIdx];
            forward(Lp, col, M);
            for (let i = 0; i < M; i++) Y[i * M + cIdx] = col[i];
          }
          // S -= Y^T Y
          for (let i = 0; i < M; i++) for (let j = 0; j <= i; j++) {
            let t = 0;
            for (let l = 0; l < M; l++) t += Y[l * M + i] * Y[l * M + j];
            S[i * M + j] -= t;
            if (j !== i) S[j * M + i] -= t;
          }
        }
        if (!cholesky(S, M)) return null;
        Ls.push(S);
        Ys.push(Y);
      }
      const z = new Float64Array(dim), t = new Float64Array(M);
      function solve(b, out = new Float64Array(dim)) {
        for (let a = 0; a < N; a++) {
          const o = a * M, Y = Ys[a];
          for (let i = 0; i < M; i++) z[o + i] = b[o + i];
          if (Y) for (let i = 0; i < M; i++) { let s2 = 0; for (let l = 0; l < M; l++) s2 += Y[l * M + i] * z[o - M + l]; z[o + i] -= s2; }
          forward(Ls[a], z.subarray(o, o + M), M);
        }
        for (let a = N - 1; a >= 0; a--) {
          const o = a * M;
          for (let i = 0; i < M; i++) t[i] = z[o + i];
          if (a + 1 < N && Ys[a + 1]) {
            const Y = Ys[a + 1];
            for (let i = 0; i < M; i++) { let s2 = 0; const row = i * M; for (let l = 0; l < M; l++) s2 += Y[row + l] * out[o + M + l]; t[i] -= s2; }
          }
          backward(Ls[a], t, M);
          for (let i = 0; i < M; i++) out[o + i] = t[i];
        }
        return out;
      }
      return Object.freeze({ sigma, solve });
    }
    return Object.freeze({ dim, M, N, Nch, s, flux: p.flux, ng: p.ng, EJ, EL: p.EL, c, omega: k.omega, zpf: k.zpf, pair: k.pair, cos, charge, osc, matvec, dense, factor });
  }
  // In-place Cholesky of the symmetric M by M matrix S (lower triangle); false if it is not positive definite
  function cholesky(S, M) {
    for (let j = 0; j < M; j++) {
      let d = S[j * M + j];
      for (let k = 0; k < j; k++) d -= S[j * M + k] * S[j * M + k];
      if (!(d > 0)) return false;
      d = Math.sqrt(d);
      S[j * M + j] = d;
      for (let i = j + 1; i < M; i++) {
        let t = S[i * M + j];
        for (let k = 0; k < j; k++) t -= S[i * M + k] * S[j * M + k];
        S[i * M + j] = t / d;
      }
    }
    for (let i = 0; i < M; i++) for (let j = i + 1; j < M; j++) S[i * M + j] = 0;
    return true;
  }
  function forward(L, b, M) {
    for (let i = 0; i < M; i++) { let s = b[i]; const row = i * M; for (let k = 0; k < i; k++) s -= L[row + k] * b[k]; b[i] = s / L[row + i]; }
    return b;
  }
  function backward(L, b, M) {
    for (let i = M - 1; i >= 0; i--) { let s = b[i]; for (let k = i + 1; k < M; k++) s -= L[k * M + i] * b[k]; b[i] = s / L[i * M + i]; }
    return b;
  }

  // ---------------------------------------------------------------------------
  // Dense linear algebra: cyclic Jacobi for the projected matrices, Householder and QL for the dense route
  // ---------------------------------------------------------------------------

  // All eigenpairs of the symmetric n by n matrix A (row-major, not changed): { values, vectors } in ascending order
  function jacobi(source, n) {
    const A = Float64Array.from(source), V = new Float64Array(n * n);
    for (let i = 0; i < n; i++) V[i * n + i] = 1;
    let scale = 0;
    for (let i = 0; i < n * n; i++) scale = Math.max(scale, Math.abs(A[i]));
    for (let sweep = 0; sweep < 80; sweep++) {
      let off = 0;
      for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) off += A[i * n + j] * A[i * n + j];
      if (off <= 1e-30 * scale * scale) break;
      for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) {
        const apq = A[p * n + q];
        if (Math.abs(apq) <= 1e-300) continue;
        const th = (A[q * n + q] - A[p * n + p]) / (2 * apq);
        const t = (th >= 0 ? 1 : -1) / (Math.abs(th) + Math.sqrt(th * th + 1)), c = 1 / Math.sqrt(t * t + 1), s = t * c;
        for (let k = 0; k < n; k++) { const a = A[k * n + p], b = A[k * n + q]; A[k * n + p] = c * a - s * b; A[k * n + q] = s * a + c * b; }
        for (let k = 0; k < n; k++) { const a = A[p * n + k], b = A[q * n + k]; A[p * n + k] = c * a - s * b; A[q * n + k] = s * a + c * b; }
        for (let k = 0; k < n; k++) { const a = V[k * n + p], b = V[k * n + q]; V[k * n + p] = c * a - s * b; V[k * n + q] = s * a + c * b; }
      }
    }
    const order = Array.from({ length: n }, (_, i) => i).sort((x, y) => A[x * n + x] - A[y * n + y]);
    return {
      values: order.map(i => A[i * n + i]),
      vectors: order.map(i => Float64Array.from({ length: n }, (_, k) => V[k * n + i]))
    };
  }
  // Householder reduction of a symmetric matrix to tridiagonal form, the transformation accumulated (tred2)
  function householder(A, n) {
    const a = Float64Array.from(A), d = new Float64Array(n), e = new Float64Array(n);
    for (let i = n - 1; i > 0; i--) {
      const l = i - 1;
      let h = 0, scale = 0;
      if (l > 0) {
        for (let k = 0; k <= l; k++) scale += Math.abs(a[i * n + k]);
        if (scale === 0) e[i] = a[i * n + l];
        else {
          for (let k = 0; k <= l; k++) { a[i * n + k] /= scale; h += a[i * n + k] * a[i * n + k]; }
          let f = a[i * n + l];
          const g = f >= 0 ? -Math.sqrt(h) : Math.sqrt(h);
          e[i] = scale * g;
          h -= f * g;
          a[i * n + l] = f - g;
          f = 0;
          for (let j = 0; j <= l; j++) {
            a[j * n + i] = a[i * n + j] / h;
            let g2 = 0;
            for (let k = 0; k <= j; k++) g2 += a[j * n + k] * a[i * n + k];
            for (let k = j + 1; k <= l; k++) g2 += a[k * n + j] * a[i * n + k];
            e[j] = g2 / h;
            f += e[j] * a[i * n + j];
          }
          const hh = f / (h + h);
          for (let j = 0; j <= l; j++) {
            const f2 = a[i * n + j], g3 = e[j] - hh * f2;
            e[j] = g3;
            for (let k = 0; k <= j; k++) a[j * n + k] -= f2 * e[k] + g3 * a[i * n + k];
          }
        }
      } else e[i] = a[i * n + l];
      d[i] = h;
    }
    d[0] = 0;
    e[0] = 0;
    for (let i = 0; i < n; i++) {
      const l = i - 1;
      if (d[i]) {
        for (let j = 0; j <= l; j++) {
          let g = 0;
          for (let k = 0; k <= l; k++) g += a[i * n + k] * a[k * n + j];
          for (let k = 0; k <= l; k++) a[k * n + j] -= g * a[k * n + i];
        }
      }
      d[i] = a[i * n + i];
      a[i * n + i] = 1;
      for (let j = 0; j <= l; j++) { a[j * n + i] = 0; a[i * n + j] = 0; }
    }
    return { d, e, z: a };
  }
  // The implicit QL method on the tridiagonal (d, e) with the transformation z (tqli)
  function implicitQL(d, e, z, n) {
    for (let i = 1; i < n; i++) e[i - 1] = e[i];
    e[n - 1] = 0;
    for (let l = 0; l < n; l++) {
      let iter = 0, m;
      do {
        for (m = l; m < n - 1; m++) { const dd = Math.abs(d[m]) + Math.abs(d[m + 1]); if (Math.abs(e[m]) <= Number.EPSILON * dd) break; }
        if (m !== l) {
          if (iter++ === 60) throw new Error('implicit QL did not converge');
          let g = (d[l + 1] - d[l]) / (2 * e[l]), r = Math.hypot(g, 1);
          g = d[m] - d[l] + e[l] / (g + (g >= 0 ? Math.abs(r) : -Math.abs(r)));
          let s = 1, c = 1, p = 0, i;
          for (i = m - 1; i >= l; i--) {
            let f = s * e[i];
            const b = c * e[i];
            e[i + 1] = r = Math.hypot(f, g);
            if (r === 0) { d[i + 1] -= p; e[m] = 0; break; }
            s = f / r;
            c = g / r;
            g = d[i + 1] - p;
            r = (d[i] - g) * s + 2 * c * b;
            d[i + 1] = g + (p = s * r);
            g = c * r - b;
            for (let k = 0; k < n; k++) { f = z[k * n + i + 1]; z[k * n + i + 1] = s * z[k * n + i] + c * f; z[k * n + i] = c * z[k * n + i] - s * f; }
          }
          if (r === 0 && i >= l) continue;
          d[l] -= p;
          e[l] = g;
          e[m] = 0;
        }
      } while (m !== l);
    }
  }
  // The count lowest eigenpairs of a dense symmetric matrix
  function denseLowest(A, n, count) {
    const { d, e, z } = householder(A, n);
    implicitQL(d, e, z, n);
    const order = Array.from({ length: n }, (_, i) => i).sort((x, y) => d[x] - d[y]).slice(0, count);
    return { values: order.map(i => d[i]), vectors: order.map(i => Float64Array.from({ length: n }, (_, k) => z[k * n + i])) };
  }

  // ---------------------------------------------------------------------------
  // The lowest levels: shift and invert, block Krylov, Rayleigh-Ritz
  // ---------------------------------------------------------------------------

  // A fixed-seed generator (mulberry32) for the start vectors
  function generator(seed) {
    let a = seed >>> 0;
    return function () {
      a = (a + 0x6D2B79F5) >>> 0;
      let t = a;
      t = Math.imul(t ^ (t >>> 15), t | 1);
      t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }
  const START_CACHE = new Map();
  function startBlock(dim) {
    if (START_CACHE.has(dim)) return START_CACHE.get(dim);
    const rnd = generator(START_SEED), out = [];
    for (let b = 0; b < BLOCK_SIZE; b++) out.push(Float64Array.from({ length: dim }, () => rnd() - 0.5));
    START_CACHE.set(dim, out);
    return out;
  }
  const dot = (x, y, n) => { let s = 0; for (let i = 0; i < n; i++) s += x[i] * y[i]; return s; };
  // The sign rule: the component of largest magnitude is positive (ties within a relative 1e-12: the first)
  function signed(v) {
    let big = 0;
    for (let i = 0; i < v.length; i++) big = Math.max(big, Math.abs(v[i]));
    let lead = 0;
    for (let i = 0; i < v.length; i++) if (Math.abs(v[i]) >= big * (1 - 1e-12)) { lead = v[i]; break; }
    return lead < 0 ? Float64Array.from(v, x => -x) : v;
  }
  function residualNorm(matvec, v, value) {
    const h = matvec(v, new Float64Array(v.length));
    let r = 0, n = 0;
    for (let i = 0; i < v.length; i++) { const d = h[i] - value * v[i]; r += d * d; n += v[i] * v[i]; }
    return Math.sqrt(r / n);
  }
  // The block Krylov space of (H - sigma)^{-1} from the start vectors, grown to each size in sizes; at each size the
  // Ritz pairs of the count lowest levels; done(values, vectors) decides whether to stop
  function krylov(factorization, dim, start, sizes, count, done) {
    const V = [], AV = [];
    const push = w => {
      let norm0 = Math.sqrt(dot(w, w, dim));
      for (let pass = 0; pass < 2; pass++) for (const q of V) { const c = dot(q, w, dim); for (let i = 0; i < dim; i++) w[i] -= c * q[i]; }
      const norm = Math.sqrt(dot(w, w, dim));
      if (!(norm > 1e-10 * Math.max(norm0, 1e-300))) return false;
      for (let i = 0; i < dim; i++) w[i] /= norm;
      V.push(w);
      return true;
    };
    for (const s of start) push(Float64Array.from(s));
    let next = 0, last = null;
    for (const size of sizes) {
      while (V.length < size && next < V.length) {
        if (AV.length <= next) AV.push(factorization.solve(V[next], new Float64Array(dim)));
        const w = Float64Array.from(AV[next]);
        next++;
        push(w);
      }
      while (AV.length < V.length) AV.push(factorization.solve(V[AV.length], new Float64Array(dim)));
      const m = V.length, T = new Float64Array(m * m);
      for (let i = 0; i < m; i++) for (let j = 0; j <= i; j++) { const t = 0.5 * (dot(V[i], AV[j], dim) + dot(V[j], AV[i], dim)); T[i * m + j] = t; T[j * m + i] = t; }
      for (let i = 0; i < m * m; i++) T[i] = -T[i];
      const eig = denseLowest(T, m, Math.min(count, m)), values = [], vectors = [];
      for (let q = 0; q < eig.values.length; q++) {
        const theta = -eig.values[q], y = new Float64Array(dim), sv = eig.vectors[q];
        for (let l = 0; l < m; l++) { const c = sv[l]; if (c !== 0) { const v = V[l]; for (let i = 0; i < dim; i++) y[i] += c * v[i]; } }
        const f = 1 / Math.sqrt(dot(y, y, dim));
        for (let i = 0; i < dim; i++) y[i] *= f;
        values.push(factorization.sigma + 1 / theta);
        vectors.push(y);
      }
      last = { values, vectors, size: m };
      if (done(values, vectors, m)) return { ...last, converged: true };
    }
    return { ...last, converged: false };
  }
  // The count lowest levels of the operator: { values, vectors, residuals, steps, sigma, offsets, dense }
  function lowestLevels(op, count = LEVELS, opts = {}) {
    const dim = op.dim, start = opts.start || startBlock(dim), tol = opts.tol === undefined ? RESIDUAL_TOLERANCE : opts.tol;
    const sizes = opts.checks || CHECKS;
    const sigma0 = -2 * op.EJ - 0.5;
    const f0 = op.factor(sigma0);
    if (!f0) throw new Error('H - sigma_0 is not positive definite');
    const stage1 = krylov(f0, dim, start, [Math.min(STAGE_ONE, dim)], 1, () => true);
    const estimate = stage1.values[0];
    let offset = FIRST_OFFSET, f1 = op.factor(estimate - offset), tries = 1;
    while (!f1 && tries < 30) { offset *= 2; f1 = op.factor(estimate - offset); tries++; }
    const finish = (values, vectors, steps, dense, sigma) => {
      const vs = vectors.map(v => signed(v));
      const residuals = vs.map((v, q) => residualNorm(op.matvec, v, values[q]));
      return { values, vectors: vs, residuals, steps, sigma, offset, dense };
    };
    if (f1 && !opts.forceDense) {
      const r = krylov(f1, dim, start, sizes.map(x => Math.min(x, dim)), count, (values, vectors) => {
        if (values.length < count) return false;
        for (let q = 0; q < count; q++) if (!(residualNorm(op.matvec, vectors[q], values[q]) < tol)) return false;
        return true;
      });
      if (r.converged) {
        const order = r.values.map((v, i) => i).sort((x, y) => r.values[x] - r.values[y]);
        return finish(order.map(i => r.values[i]), order.map(i => r.vectors[i]), r.size, false, f1.sigma);
      }
    }
    const d = denseLowest(op.dense(), dim, count);
    return finish(d.values, d.vectors, dim, true, null);
  }

  // ---------------------------------------------------------------------------
  // Levels and sweep
  // ---------------------------------------------------------------------------

  let levelRuns = 0;
  // The seven lowest levels at one setting and the transitions f_0k = E_k - E_0, k = 1..5, in GHz
  function zeroPiLevels(params, opts = {}) {
    const op = zeroPiOperator(params, opts);
    levelRuns++;
    const r = lowestLevels(op, LEVELS, opts);
    const E = r.values;
    return {
      op, E, f: E.slice(1, 1 + TRANSITIONS).map(v => v - E[0]), vectors: r.vectors, residuals: r.residuals,
      steps: r.steps, sigma: r.sigma, dense: r.dense
    };
  }
  // The sweep fluxes 0, 0.025, ..., 0.5 (exact as j/40) and their mirror on [0, 1]
  const SWEEP_LIST = Object.freeze(Array.from({ length: SWEEP_FLUXES }, (_, j) => j / Math.round(1 / SWEEP_STEP)));
  const SWEEP_POINTS = 2 * SWEEP_FLUXES - 1;
  function mirrored(rows) {
    const out = rows.map(r => Object.freeze([...r]));
    for (let j = rows.length - 2; j >= 0; j--) out.push(Object.freeze([1 - rows[j][0], ...rows[j].slice(1)]));
    return Object.freeze(out);
  }
  // The transitions at the given fluxes (by default the 21 of the sweep, mirrored to [0, 1]): { ng, EJ, EL, rows }
  // with rows [flux, f_01, ..., f_05]
  function zeroPiSweep(params, fluxes = SWEEP_LIST, opts = {}) {
    const p = physical(params), rows = [];
    for (const flux of fluxes) rows.push([flux, ...zeroPiLevels({ ...p, flux }, opts).f]);
    return Object.freeze({ ng: p.ng, EJ: p.EJ, EL: p.EL, rows: fluxes === SWEEP_LIST ? mirrored(rows) : Object.freeze(rows.map(Object.freeze)) });
  }
  const sweepKey = (ng, EJ, EL) => `${ng}|${EJ}|${EL}`;
  const DEFAULT_KEY = sweepKey(DEFAULTS.ng, DEFAULTS.EJ, DEFAULTS.EL);
  const EMBEDDED = Object.freeze({ ng: DEFAULTS.ng, EJ: DEFAULTS.EJ, EL: DEFAULTS.EL, rows: mirrored(DEFAULT_SWEEP), embedded: true });
  const kept = new Map([[DEFAULT_KEY, EMBEDDED]]);
  let sweepRuns = 0;
  function keep(key, value) {
    kept.delete(key);
    kept.set(key, value);
    while (kept.size > CACHE_SIZE) for (const k of kept.keys()) if (k !== DEFAULT_KEY) { kept.delete(k); break; }
    return value;
  }
  function keptSweep(params) {
    const p = parameters(params);
    return kept.get(sweepKey(p.ng, p.EJ, p.EL)) || null;
  }
  function sweepFor(params) {
    const p = parameters(params), key = sweepKey(p.ng, p.EJ, p.EL);
    if (kept.has(key)) return kept.get(key);
    sweepRuns++;
    return keep(key, zeroPiSweep({ ng: p.ng, EJ: p.EJ, EL: p.EL }));
  }
  // The same in pieces, one flux per step (the view runs one step per frame): { key, done, step(), result }
  function sweepJob(params) {
    const p = parameters(params), key = sweepKey(p.ng, p.EJ, p.EL), rows = [];
    if (kept.has(key)) return Object.freeze({ key, done: true, step: () => true, result: kept.get(key) });
    let result = null;
    return {
      key,
      get done() { return result !== null; },
      get result() { return result; },
      step() {
        if (result) return true;
        const flux = SWEEP_LIST[rows.length];
        rows.push([flux, ...zeroPiLevels({ ng: p.ng, EJ: p.EJ, EL: p.EL, flux }).f]);
        if (rows.length === SWEEP_FLUXES) {
          sweepRuns++;
          result = keep(key, Object.freeze({ ng: p.ng, EJ: p.EJ, EL: p.EL, rows: mirrored(rows) }));
        }
        return result !== null;
      }
    };
  }
  const testHook = Object.freeze({
    sweepRuns: () => sweepRuns, levelRuns: () => levelRuns, keptKeys: () => [...kept.keys()],
    clear() { for (const k of [...kept.keys()]) if (k !== DEFAULT_KEY) kept.delete(k); }
  });

  // ---------------------------------------------------------------------------
  // The states on the grid
  // ---------------------------------------------------------------------------

  // The normalized Hermite function h_n(x) = (2^n n! sqrt pi)^(-1/2) H_n(x) e^(-x^2/2), by the recurrence
  // h_{j+1} = sqrt(2/(j+1)) x h_j - sqrt(j/(j+1)) h_{j-1}
  function hermiteFunction(n, x) {
    finite(n, x);
    if (!Number.isInteger(n) || n < 0) throw new RangeError('n must be a nonnegative integer');
    let a = Math.pow(Math.PI, -0.25) * Math.exp(-x * x / 2);
    if (n === 0) return a;
    let b = Math.SQRT2 * x * a;
    for (let j = 1; j < n; j++) { const c = Math.sqrt(2 / (j + 1)) * x * b - Math.sqrt(j / (j + 1)) * a; a = b; b = c; }
    return b;
  }
  // <phi|j>_s for j = 0..M-1 at the phase phi, in rad^(-1/2): h_j(phi/x0)/sqrt(x0), x0 = sqrt 2 s
  function fockFunctions(M, s, phi) {
    const x0 = Math.SQRT2 * s, x = phi / x0, f = 1 / Math.sqrt(x0), out = new Float64Array(M);
    let a = Math.pow(Math.PI, -0.25) * Math.exp(-x * x / 2), b = Math.SQRT2 * x * a;
    out[0] = a * f;
    if (M > 1) out[1] = b * f;
    for (let j = 1; j + 1 < M; j++) { const c = Math.sqrt(2 / (j + 1)) * x * b - Math.sqrt(j / (j + 1)) * a; a = b; b = c; out[j + 1] = c * f; }
    return out;
  }
  // The plot grid: theta = -pi/2 + 2 pi i/48, i = 0..47, and phi = -4 pi + 8 pi l/128, l = 0..128
  function mapGrid(nt = GRID_THETA, np = GRID_PHI) {
    const theta = Float64Array.from({ length: nt }, (_, i) => THETA_LOW + 2 * Math.PI * i / nt);
    const phi = Float64Array.from({ length: np }, (_, l) => -PHI_HALF + 2 * PHI_HALF * l / (np - 1));
    return Object.freeze({ theta, phi, nt, np });
  }
  const GRID = mapGrid();
  const TABLES = new Map();
  function tablesFor(grid, M, s, Nch) {
    const key = `${grid.nt}|${grid.np}|${grid.theta[0]}|${grid.phi[0]}|${M}|${s}|${Nch}`;
    if (TABLES.has(key)) return TABLES.get(key);
    const N = 2 * Nch + 1, fock = new Float64Array(grid.np * M), cosT = new Float64Array(N * grid.nt), sinT = new Float64Array(N * grid.nt);
    for (let l = 0; l < grid.np; l++) fock.set(fockFunctions(M, s, grid.phi[l]), l * M);
    for (let a = 0; a < N; a++) for (let i = 0; i < grid.nt; i++) { const n = a - Nch; cosT[a * grid.nt + i] = Math.cos(n * grid.theta[i]); sinT[a * grid.nt + i] = Math.sin(n * grid.theta[i]); }
    const t = { fock, cosT, sinT };
    if (TABLES.size > 8) TABLES.clear();
    TABLES.set(key, t);
    return t;
  }
  // psi(theta, phi) of a vector on the grid: { re, im } (Float64Arrays, index i np + l for theta_i, phi_l), in rad^-1
  function stateGrid(vec, basis = {}, grid = GRID) {
    const M = basis.M === undefined ? FOCK_STATES : basis.M, Nch = basis.Nch === undefined ? CHARGE_CUTOFF : basis.Nch;
    const s = basis.s === undefined ? BASIS_SCALE : basis.s, N = 2 * Nch + 1;
    if (vec.length !== M * N) throw new RangeError('the vector does not match the basis');
    const { fock, cosT, sinT } = tablesFor(grid, M, s, Nch), nt = grid.nt, np = grid.np;
    const Acoef = new Float64Array(N * np);
    for (let a = 0; a < N; a++) for (let l = 0; l < np; l++) {
      let t = 0;
      const o = a * M, fo = l * M;
      for (let j = 0; j < M; j++) t += vec[o + j] * fock[fo + j];
      Acoef[a * np + l] = t;
    }
    const re = new Float64Array(nt * np), im = new Float64Array(nt * np), norm = 1 / Math.sqrt(2 * Math.PI);
    for (let i = 0; i < nt; i++) for (let l = 0; l < np; l++) {
      let x = 0, y = 0;
      for (let a = 0; a < N; a++) { const A = Acoef[a * np + l]; x += A * cosT[a * nt + i]; y += A * sinT[a * nt + i]; }
      re[i * np + l] = x * norm;
      im[i * np + l] = y * norm;
    }
    return { re, im };
  }
  // The charge parity of a vector, sum c_{n,j} c_{-n,j}: +1 for psi real, -1 for psi i times real
  function chargeParity(vec, M = FOCK_STATES, Nch = CHARGE_CUTOFF) {
    const N = 2 * Nch + 1;
    let p = 0, n2 = 0;
    for (let a = 0; a < N; a++) for (let j = 0; j < M; j++) { p += vec[a * M + j] * vec[(N - 1 - a) * M + j]; n2 += vec[a * M + j] * vec[a * M + j]; }
    return p / n2;
  }
  // The weight of a state on the wells at theta = 0, the integral of |psi|^2 over |theta| < pi/2 and the whole phi
  // axis, in closed form: with psi = sum c_{n,j} <phi|j> e^{i n theta}/sqrt(2 pi) and orthonormal Fock functions it is
  // sum_j sum_{n,n'} c_{n,j} c_{n',j} K(n - n'), K(0) = 1/2 and K(d) = sin(d pi/2)/(d pi)
  function familyWeight(vec, M = FOCK_STATES, Nch = CHARGE_CUTOFF) {
    const N = 2 * Nch + 1;
    if (vec.length !== M * N) throw new RangeError('the vector does not match the basis');
    const K = d => (d === 0 ? 0.5 : Math.sin(d * Math.PI / 2) / (d * Math.PI));
    let w = 0, n2 = 0;
    for (let a = 0; a < N; a++) for (let b = 0; b < N; b++) {
      const kab = K(a - b);
      let t = 0;
      for (let j = 0; j < M; j++) t += vec[a * M + j] * vec[b * M + j];
      w += kab * t;
      if (a === b) n2 += t;
    }
    return w / n2;
  }
  // The six panels: for each shown level k the density |psi_k|^2 (or a pair's mean), the sign of the real form
  // where the state is real (n_g = 0), the level's E_k - E_0, and its pair partner (-1 if none)
  function stateMaps(levels, params, grid = GRID, basis = {}) {
    const p = physical(params), E = levels.E, out = [], count = Math.min(SHOWN, E.length);
    const realCase = p.ng === 0;
    // At half a flux quantum with n_g = 1/2 two symmetries that anticommute, (-1)^(j + n) and n -> 1 - n, make
    // every level doubly degenerate. The interval |n| <= 8 is not symmetric under n -> 1 - n and splits the upper
    // pairs there by up to 7e-5 GHz (at E_J/h = 10 GHz, E_L/h = 0.3 GHz), so at that point consecutive levels are
    // paired by the symmetry; elsewhere two levels within PAIR_TOLERANCE form a pair.
    const paired = p.flux === 0.5 && p.ng === 0.5;
    const grids = [];
    const gridOf = k => grids[k] || (grids[k] = stateGrid(levels.vectors[k], basis, grid));
    const density = k => { const g = gridOf(k), r = new Float64Array(g.re.length); for (let i = 0; i < r.length; i++) r[i] = g.re[i] * g.re[i] + g.im[i] * g.im[i]; return r; };
    for (let k = 0; k < count; k++) {
      let partner = -1;
      if (paired) partner = k ^ 1;
      else if (k + 1 < E.length && Math.abs(E[k + 1] - E[k]) < PAIR_TOLERANCE) partner = k + 1;
      else if (k > 0 && Math.abs(E[k] - E[k - 1]) < PAIR_TOLERANCE) partner = k - 1;
      let rho = density(k), sign = null, parity = null;
      if (partner >= 0) {
        const r2 = density(partner);
        for (let i = 0; i < rho.length; i++) rho[i] = 0.5 * (rho[i] + r2[i]);
      } else if (realCase) {
        parity = chargeParity(levels.vectors[k], basis.M, basis.Nch);
        if (Math.abs(Math.abs(parity) - 1) < PARITY_TOLERANCE) {
          const g = gridOf(k), part = parity > 0 ? g.re : g.im;
          let big = 0, lead = 0;
          for (let i = 0; i < part.length; i++) if (Math.abs(part[i]) > big * (1 + 1e-12)) { big = Math.abs(part[i]); lead = part[i]; }
          const flip = lead < 0 ? -1 : 1;
          sign = new Int8Array(part.length);
          for (let i = 0; i < part.length; i++) sign[i] = part[i] * flip < 0 ? -1 : 1;
        }
      }
      let max = 0, weight = 0;
      for (let i = 0; i < rho.length; i++) { max = Math.max(max, rho[i]); weight += rho[i]; }
      weight *= (2 * Math.PI / grid.nt) * (2 * PHI_HALF / (grid.np - 1));
      out.push(Object.freeze({ k, rho, sign, parity, partner, gap: E[k] - E[0], max, weight }));
    }
    return Object.freeze(out);
  }

  // ---------------------------------------------------------------------------
  // The potential and its critical points
  // ---------------------------------------------------------------------------

  const potential = (p, theta, phi) => p.EL * phi * phi - 2 * p.EJ * Math.cos(theta) * Math.cos(phi - Math.PI * p.flux);
  // The curvatures: [V_thth, V_phph, V_thph]
  function hessian(p, theta, phi) {
    const c = Math.PI * p.flux, ct = Math.cos(theta), st = Math.sin(theta), cp = Math.cos(phi - c), sp = Math.sin(phi - c);
    return [2 * p.EJ * ct * cp, 2 * p.EL + 2 * p.EJ * ct * cp, -2 * p.EJ * st * sp];
  }
  function gradient(p, theta, phi) {
    const c = Math.PI * p.flux;
    return [2 * p.EJ * Math.sin(theta) * Math.cos(phi - c), 2 * p.EL * phi + 2 * p.EJ * Math.cos(theta) * Math.sin(phi - c)];
  }
  // theta folded into the window [-pi/2, 3 pi/2)
  const fold = theta => { const t = theta - THETA_LOW, w = 2 * Math.PI; return THETA_LOW + (((t % w) + w) % w); };
  // The critical points in the window |phi| <= 4 pi: { minima, saddles } as [theta, phi, V] lists, in order of V
  function criticalPoints(params) {
    const p = physical(params), c = Math.PI * p.flux, minima = [], saddles = [];
    const lo = -PHI_HALF, hi = PHI_HALF, steps = 2048;
    // on theta = 0 (sign +1) and theta = pi (sign -1): g(phi) = E_L phi + sign E_J sin(phi - c) = 0
    for (const [theta, sg] of [[0, 1], [Math.PI, -1]]) {
      const g = x => p.EL * x + sg * p.EJ * Math.sin(x - c);
      let x0 = lo, g0 = g(x0);
      for (let i = 1; i <= steps; i++) {
        const x1 = lo + (hi - lo) * i / steps, g1 = g(x1);
        if (g0 === 0 || g0 * g1 < 0) {
          let a = x0, b = x1, ga = g0;
          if (g0 !== 0) for (let it = 0; it < 80; it++) { const m = 0.5 * (a + b), gm = g(m); if (gm === 0) { a = b = m; break; } if (ga * gm < 0) b = m; else { a = m; ga = gm; } }
          const x = g0 === 0 ? x0 : 0.5 * (a + b), [hth, hph] = hessian(p, theta, x);
          const point = [fold(theta), x, potential(p, theta, x)];
          if (hth > 0 && hph > 0) minima.push(point);
          else if (hth * hph < 0) saddles.push(point);
        }
        x0 = x1;
        g0 = g1;
      }
    }
    // off the two lines: phi = c + pi/2 + m pi, cos(theta) = -E_L phi/(E_J sin(phi - c)), sin(phi - c) = (-1)^m
    if (p.EJ > 0) {
      for (let m = Math.ceil((lo - c - Math.PI / 2) / Math.PI); c + Math.PI / 2 + m * Math.PI <= hi; m++) {
        const x = c + Math.PI / 2 + m * Math.PI, sigma = m % 2 === 0 ? 1 : -1, ct = -p.EL * x / (p.EJ * sigma);
        if (!(Math.abs(ct) < 1)) continue;
        const t0 = Math.acos(ct);
        for (const theta of [t0, -t0]) {
          if (Math.abs(Math.sin(theta)) < 1e-12) continue;
          saddles.push([fold(theta), x, potential(p, theta, x)]);
        }
      }
    }
    const byV = (a, b) => a[2] - b[2] || a[1] - b[1] || a[0] - b[0];
    minima.sort(byV);
    saddles.sort(byV);
    const Vmin = minima.length ? minima[0][2] : null;
    return Object.freeze({ minima: Object.freeze(minima.map(Object.freeze)), saddles: Object.freeze(saddles.map(Object.freeze)), Vmin });
  }
  // V - V_min on the grid, index i np + l
  function potentialGrid(params, Vmin, grid = GRID) {
    const p = physical(params), out = new Float64Array(grid.nt * grid.np);
    for (let i = 0; i < grid.nt; i++) for (let l = 0; l < grid.np; l++) out[i * grid.np + l] = potential(p, grid.theta[i], grid.phi[l]) - Vmin;
    return out;
  }

  // Which transitions lie above the 4 GHz frame: at a vertex of the sweep, and at the chosen flux
  function aboveFlags(sweep, f) {
    const top = FRAME_GHZ, out = { sweep: [], current: [] };
    for (let k = 0; k < TRANSITIONS; k++) {
      out.sweep.push(sweep ? sweep.rows.some(r => r[1 + k] > top) : false);
      out.current.push(f ? f[k] > top : false);
    }
    return Object.freeze({ sweep: Object.freeze(out.sweep), current: Object.freeze(out.current) });
  }
  const aboveTags = flags => flags.map((on, k) => (on ? `${k + 1} above` : null)).filter(Boolean);

  // ---------------------------------------------------------------------------
  // Formatting: U+2212 for negatives, never a negative zero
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
  function formatQubit(v) {
    if (Math.abs(v) < PAIR_TOLERANCE) return '0';
    return Math.abs(v) < SCIENTIFIC_BELOW ? formatScientific(v, READOUT_DIGITS) : formatSignificant(v, READOUT_DIGITS);
  }
  function formatReadout(v) {
    return Math.abs(v) < READOUT_FLOOR ? '0' : formatSignificant(v, READOUT_DIGITS);
  }
  function formatKnob(value) {
    if (!Number.isFinite(value)) throw new RangeError('formatKnob needs a finite value');
    const s = String(Number(Math.abs(value).toPrecision(4)));
    return Number(s) === 0 ? '0' : value < 0 ? MINUS + s : s;
  }
  // A panel's energy E_k - E_0 in plain text: three significant figures, in MHz below 0.1 GHz; "0" for the ground
  // level and for an exact pair's upper member
  function formatGap(v) {
    if (!Number.isFinite(v) || v < -1e-12) throw new RangeError('formatGap needs a finite nonnegative value');
    if (v < PAIR_TOLERANCE) return '0';
    if (v < 0.1) return `${String(Number((v * 1000).toPrecision(3)))} MHz`;
    return `${(v).toPrecision(3)} GHz`;
  }

  // ---------------------------------------------------------------------------
  // Readouts and the state at one setting
  // ---------------------------------------------------------------------------

  // Everything at the chosen flux: the levels, the transitions, the six panels, the potential and its points
  function atFlux(params) {
    const p = parameters(params), levels = zeroPiLevels(p), points = criticalPoints(p);
    const states = stateMaps(levels, p), map = potentialGrid(p, points.Vmin);
    const saddle = points.saddles.length ? points.saddles[0][2] - points.Vmin : null;
    // the weights of psi_0 and psi_1 on the wells at theta = 0; a pair shows its mean, as its panels do
    const own = levels.vectors.slice(0, SHOWN).map(v => familyWeight(v));
    const family = [0, 1].map(k => (states[k].partner >= 0 ? 0.5 * (own[k] + own[states[k].partner]) : own[k]));
    return Object.freeze({
      params: p.values, levels, f: levels.f, states, points, potential: map, saddle, ground: levels.E[0] - points.Vmin, family,
      constants: derived(p.EL), flags: aboveFlags(null, levels.f).current
    });
  }
  function readouts(state, sweep) {
    const f = state.f, c = state.constants, rows = sweep.rows, half = (SWEEP_POINTS - 1) / 2;
    const raw = {
      'r-f01': formatQubit(f[0]),
      'r-f01-zero': formatReadout(rows[0][1]),
      'r-f01-half': formatReadout(rows[half][1]),
      'r-transitions': f.slice(1).map(formatReadout).join(', '),
      'r-family': state.family.map(w => Math.min(1, Math.max(0, w)).toFixed(2)).join(', '),
      'r-saddle': state.saddle === null ? 'none in view' : formatReadout(state.saddle),
      'r-ground': formatReadout(state.ground),
      'r-omega': formatReadout(c.omega),
      'r-zpf': formatReadout(c.zpf),
      'r-pair': formatReadout(c.pair),
      'r-basis': BASIS_TEXT
    };
    return READOUTS.map(([id, label, units]) => (units && !(id === 'r-saddle' && state.saddle === null) ? { id, label, value: raw[id], units } : { id, label, value: raw[id] }));
  }
  function summary(params = {}) {
    const state = atFlux(params), sweep = sweepFor(params);
    return { ...state, sweep, sweepFlags: aboveFlags(sweep, null).sweep, readouts: readouts(state, sweep) };
  }

  return {
    LAB, MINUS, FOCK_STATES, CHARGE_CUTOFF, BASIS_SCALE, EC_GHZ, ECJ_GHZ, SWEEP_STEP, SWEEP_FLUXES, GRID_THETA, GRID_PHI,
    PHI_HALF, THETA_LOW, BLOCK_SIZE, STAGE_ONE, CHECKS, FIRST_OFFSET, RESIDUAL_TOLERANCE, PAIR_TOLERANCE, PARITY_TOLERANCE,
    DENSITY_MAX, POTENTIAL_MAX, POTENTIAL_STEP, LEVELS, SHOWN, TRANSITIONS, FRAME_GHZ, START_SEED, READOUT_DIGITS,
    READOUT_FLOOR, SCIENTIFIC_BELOW, CACHE_SIZE, EL_DIGITS, DEFAULT_SWEEP, IDS, RANGES, GRIDS, DEFAULTS, FRAMES, READOUTS,
    READOUT_IDS, BASIS_TEXT, SWEEP_LIST, SWEEP_POINTS, GRID,
    parameters, physical, derived, laguerre, logFactorial, fockCosineMatrix, oscillatorBands, chargeDiagonal, zeroPiOperator,
    cholesky, jacobi, householder, implicitQL, denseLowest, generator, startBlock, signed, residualNorm, krylov, lowestLevels,
    zeroPiLevels, zeroPiSweep, keptSweep, sweepFor, sweepJob, testHook, hermiteFunction, fockFunctions, mapGrid, stateGrid,
    chargeParity, familyWeight, stateMaps, potential, gradient, hessian, criticalPoints, potentialGrid, aboveFlags, aboveTags,
    formatScientific, formatSignificant, formatDecimals, formatQubit, formatReadout, formatKnob, formatGap, atFlux, readouts,
    summary
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // Three outputs. (1) The transitions against flux and (2) the potential map are SVGs of 325 by 240 units on fixed
  // frames, scaled to the width of their cells: the title inside the SVG with its baseline at 18 (13-unit type), the
  // plot area x in [52, 313] and y in [30, 196] (the map: x in [52, 273], with its color bar at x in [281, 291]),
  // the tick labels at 13 units, the vertical ones right-aligned at x = 46 and the horizontal ones centered under
  // their ticks with the baseline at 212, the vertical axis title rotated about x = 14 and the horizontal one centered
  // with the baseline at 232. (3) The six states are SVGs of 156 by 130 units in a grid of two, three or six columns:
  // the title at x = 4 on the baseline 16, the plot area x in [34, 144] and y in [24, 98], the tick labels at 13
  // units (baseline 112 under the frame, right-aligned at x = 28 beside it), the axis titles centered with the
  // baseline at 126 and rotated about x = 8. The cells of the first two are never narrower than 300 px (12 px type from
  // 300 px) and the state cells never narrower than 146 px (from 144 px), so that 13-unit text renders at 12 px or more.
  //
  // Colors: one kit color per level, psi_0 plot-primary, psi_1 plot-secondary, psi_2 plot-tertiary, psi_3 plot-input,
  // psi_4 plot-accent, psi_5 plot-bound, and the transition f_0k in the first plot takes the color of psi_k. The five
  // transitions also differ by line pattern and marker (f_01 solid with circles, f_02 dashed 6 3 with squares, f_03
  // dash-dot 7 3 2 3 with triangles, f_04 long dashes 11 3 with diamonds, f_05 dotted 2 2.5 with inverted
  // triangles), so that they stay apart in print, where every plot color is black. The chosen flux: plot-reference
  // dotted 2 3, 1.5 px, vertical, with a filled triangle above the frame. A transition above the 4 GHz frame is cut at
  // the top edge and named there, "k above", right-aligned at the plot's right end on the title's baseline.
  // The map: V - V_min in bands of 2 GHz from 0 to 20 GHz (11 shades of the text color mixed into the panel color,
  // the last for 20 GHz and above), with a labeled bar; its minima as rings and its saddles as crosses, in the text
  // color, clipped to the frame. The states: |psi_k|^2 on a sequential scale of 12 steps of the level's color mixed into the panel color,
  // fixed from 0 to the model's DENSITY_MAX, the steps equal in the square root of the density (a density above
  // DENSITY_MAX takes the top step); where the state is real (n_g = 0) the cells where it is negative carry
  // panel-colored hatching; the same rings and crosses, smaller, align each state with the map.
  //
  // Controls: the SDK's sliders in the card's order, then the presets and Defaults. Every input event computes the
  // levels, the states, the map and the readouts at the chosen flux directly. The sweep of the first plot depends on
  // the offset charge, E_J and E_L: it is kept for each setting computed, the default one embedded. A new sweep
  // starts when a knob of those three is released (the change event, which bubbles to the lab's root) or a preset is
  // applied, never on an input event; it runs one flux per frame, and until it is done the previous curves and the
  // two readouts taken from them are dimmed.

  const W = 325, H = 240;
  const FONT = 13;
  const AREA = Object.freeze({ left: 52, right: 313, top: 30, bottom: 196 });
  const MAP_AREA = Object.freeze({ left: 52, right: 273, top: 30, bottom: 196 });
  const BAR = Object.freeze({ left: 281, right: 291, labelX: 294, end: 323 });
  const CELL = Object.freeze({ width: 156, height: 130, left: 34, right: 144, top: 24, bottom: 98, titleX: 4, titleY: 16, xTicks: 112, xTitle: 126, yTicks: 28, yTitle: 8 });
  const CELL_MIN = 146, CELL_GAP = 10;
  const TITLE_Y = 18, TITLE_X = 8;
  const TICK_X = 46, X_TICK_BASELINE = 212, Y_TITLE_X = 14, X_TITLE_BASELINE = 232;
  const STEPS = 12;
  const BANDS = 10;
  const DIM = '0.35';
  const SVG_NS = 'http://www.w3.org/2000/svg';
  const MINUS = '−';
  const LEVEL_ROLES = Object.freeze(['primary', 'secondary', 'tertiary', 'input', 'accent', 'bound']);
  const STYLES = Object.freeze([
    Object.freeze({ role: 'secondary', dash: null, width: 2, marker: 'circle' }),
    Object.freeze({ role: 'tertiary', dash: '6 3', width: 1.75, marker: 'square' }),
    Object.freeze({ role: 'input', dash: '7 3 2 3', width: 1.75, marker: 'triangle' }),
    Object.freeze({ role: 'accent', dash: '11 3', width: 1.75, marker: 'diamond' }),
    Object.freeze({ role: 'bound', dash: '2 2.5', width: 1.75, marker: 'down' })
  ]);
  const MARKER = Object.freeze({ role: 'reference', dash: '2 3', width: 1.5 });
  const NAMES = Object.freeze(['f_{01}', 'f_{02}', 'f_{03}', 'f_{04}', 'f_{05}']);
  const AXES = Object.freeze({
    sweep: Object.freeze({ x: 'Φ_{ext}/Φ_{0}', y: 'f_{0k} (GHz)' }),
    map: Object.freeze({ x: 'φ (rad)', y: 'θ (rad)' })
  });
  const BAR_UNIT = 'GHz';
  const TICKS = Object.freeze({
    flux: Object.freeze([[0, '0'], [0.25, '0.25'], [0.5, '0.5'], [0.75, '0.75'], [1, '1']]),
    ghz: Object.freeze([0, 1, 2, 3, 4].map(v => Object.freeze([v, String(v)]))),
    phi: Object.freeze([[-4 * Math.PI, MINUS + '4π'], [-2 * Math.PI, MINUS + '2π'], [0, '0'], [2 * Math.PI, '2π'], [4 * Math.PI, '4π']]),
    theta: Object.freeze([[-Math.PI / 2, MINUS + 'π/2'], [0, '0'], [Math.PI / 2, 'π/2'], [Math.PI, 'π'], [3 * Math.PI / 2, '3π/2']]),
    cellPhi: Object.freeze([[-4 * Math.PI, MINUS + '4π'], [0, '0'], [4 * Math.PI, '4π']]),
    cellPhiGrid: Object.freeze([-2 * Math.PI, 2 * Math.PI]),
    cellTheta: Object.freeze([[0, '0'], [Math.PI, 'π']])
  });

  // Conservative advances in em of the plot text (system sans fonts), used to place and check the labels
  const ADVANCE = (() => {
    const a = { ' ': 0.3, '.': 0.32, ',': 0.32, '/': 0.42, '(': 0.4, ')': 0.4, '−': 0.68, 'π': 0.7, 'φ': 0.72, 'θ': 0.66, 'ψ': 0.78, 'Φ': 0.8,
      i: 0.28, j: 0.28, l: 0.28, f: 0.4, r: 0.42, t: 0.42, m: 0.92, w: 0.86 };
    for (const c of '0123456789') a[c] = 0.66;
    return a;
  })();
  const advance = c => (ADVANCE[c] !== undefined ? ADVANCE[c] : c >= 'A' && c <= 'Z' ? 0.74 : 0.62);
  const SUB = 3, ASCENT = 0.96, DESCENT = 0.24;
  // Text with subscripts: "f_{01}" is f with the subscript 01, set at the full size and lowered by 3 units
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
  const textWidth = (s, px = FONT) => runs(s).reduce((w, r) => w + [...r.text].reduce((a, c) => a + advance(c) * px, 0), 0);
  const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
  // The coordinates θ and φ and the state ψ are set in the page's math font, italic, as the page sets them
  const MATH_FONT = 'KaTeX_Math, serif';
  const mathGlyphs = t => esc(t).replace(/[θφψ]/g, c => `<tspan font-family="${MATH_FONT}" font-style="italic">${c}</tspan>`);
  function svgRuns(s) {
    let out = '', shifted = false;
    for (const r of runs(s)) {
      if (r.sub) { out += `<tspan dy="${SUB}">${esc(r.text)}</tspan>`; shifted = true; }
      else { out += shifted ? `<tspan dy="${-SUB}">${mathGlyphs(r.text)}</tspan>` : mathGlyphs(r.text); shifted = false; }
    }
    return out;
  }
  const r2 = v => String(Math.round(v * 100) / 100 + 0);
  // A text element; anchor start, middle or end; the estimated box is recorded for the checks
  function text(list, s, x, y, anchor, fill, extra = '') {
    const w = textWidth(s), x0 = anchor === 'middle' ? x - w / 2 : anchor === 'end' ? x - w : x;
    list.push({ text: plain(s), x0, x1: x0 + w, y0: y - ASCENT * FONT, y1: y + DESCENT * FONT + (/_\{/.test(s) ? SUB : 0), baseline: y });
    return `<text x="${r2(x)}" y="${r2(y)}" text-anchor="${anchor}" font-size="${FONT}" fill="${fill}"${extra}>${svgRuns(s)}</text>`;
  }
  // A rotated axis title centered on (cx, cy), its box recorded
  function rotatedTitle(list, s, cx, cy) {
    const w = textWidth(s), bx = cx + (ASCENT - DESCENT) * FONT / 2;
    list.push({ text: plain(s), x0: bx - ASCENT * FONT, x1: bx + DESCENT * FONT + (/_\{/.test(s) ? SUB : 0), y0: cy - w / 2, y1: cy + w / 2, rotated: true });
    return `<text x="0" y="0" text-anchor="middle" font-size="${FONT}" fill="var(--muted)" data-axis="y" transform="translate(${r2(bx)} ${r2(cy)}) rotate(-90)">${svgRuns(s)}</text>`;
  }
  const frameOf = (area, x, y) => ({
    ...area, X: v => area.left + (area.right - area.left) * (v - x[0]) / (x[1] - x[0]),
    Y: v => area.bottom - (area.bottom - area.top) * (v - y[0]) / (y[1] - y[0])
  });
  // The frame, its grid and its ticks (the two large plots)
  function axesMarkup(list, f, xTicks, yTicks, axes) {
    let s = '<g data-part="axes">';
    for (const [v, label] of xTicks) {
      const x = f.X(v);
      s += `<path d="M${r2(x)} ${f.top}V${f.bottom}" stroke="var(--line)" stroke-dasharray="2 4" fill="none"/>`;
      s += text(list, label, x, X_TICK_BASELINE, 'middle', 'var(--muted)', ' data-tick="x"');
    }
    for (const [v, label] of yTicks) {
      const y = f.Y(v);
      s += `<path d="M${f.left} ${r2(y)}H${f.right}" stroke="var(--line)" stroke-dasharray="2 4" fill="none"/>`;
      s += text(list, label, TICK_X, Math.max(Math.min(y + 4.5, f.bottom), f.top + 9), 'end', 'var(--muted)', ' data-tick="y"');
    }
    s += `<path d="M${f.left} ${f.top}V${f.bottom}H${f.right}V${f.top}H${f.left}" stroke="var(--muted)" fill="none"/>`;
    s += text(list, axes.x, (f.left + f.right) / 2, X_TITLE_BASELINE, 'middle', 'var(--muted)', ' data-axis="x"');
    s += rotatedTitle(list, axes.y, Y_TITLE_X, (f.top + f.bottom) / 2);
    return s + '</g>';
  }
  function markerShape(kind, x, y, color) {
    const a = r2(x), b = r2(y);
    if (kind === 'circle') return `<circle cx="${a}" cy="${b}" r="2.6" fill="${color}"/>`;
    if (kind === 'square') return `<path d="M${r2(x - 2.4)} ${r2(y - 2.4)}h4.8v4.8h-4.8Z" fill="${color}"/>`;
    if (kind === 'triangle') return `<path d="M${a} ${r2(y - 3)}L${r2(x + 3)} ${r2(y + 2.4)}H${r2(x - 3)}Z" fill="${color}"/>`;
    if (kind === 'down') return `<path d="M${a} ${r2(y + 3)}L${r2(x + 3)} ${r2(y - 2.4)}H${r2(x - 3)}Z" fill="${color}"/>`;
    return `<path d="M${a} ${r2(y - 3.2)}L${r2(x + 3.2)} ${b}L${a} ${r2(y + 3.2)}L${r2(x - 3.2)} ${b}Z" fill="${color}"/>`;
  }
  // The critical points: rings for the minima, crosses for the saddles
  function pointsMarkup(f, points, size, clip) {
    const inside = (x, y) => x >= f.left - 0.01 && x <= f.right + 0.01 && y >= f.top - 0.01 && y <= f.bottom + 0.01;
    let s = `<g data-part="points" clip-path="url(#${clip})">`;
    for (const [theta, phi] of points.minima) {
      const x = f.X(phi), y = f.Y(theta);
      if (inside(x, y)) s += `<circle data-point="minimum" cx="${r2(x)}" cy="${r2(y)}" r="${r2(size)}" fill="var(--panel)" stroke="var(--text)" stroke-width="${size > 2.5 ? 1.5 : 1.1}"/>`;
    }
    for (const [theta, phi] of points.saddles) {
      const x = f.X(phi), y = f.Y(theta), d = size * 0.95;
      if (inside(x, y)) s += `<path data-point="saddle" d="M${r2(x - d)} ${r2(y - d)}L${r2(x + d)} ${r2(y + d)}M${r2(x - d)} ${r2(y + d)}L${r2(x + d)} ${r2(y - d)}" stroke="var(--text)" stroke-width="${size > 2.5 ? 1.5 : 1.1}" fill="none"/>`;
    }
    return s + '</g>';
  }

  function sweepLegend(tex) {
    return STYLES.map((st, k) => {
      const color = `var(--plot-${st.role})`;
      const line = `<path d="M1 5H25" stroke="${color}" stroke-width="${st.width}" fill="none"${st.dash ? ` stroke-dasharray="${st.dash}"` : ''}/>`;
      const sample = `<svg xmlns="${SVG_NS}" width="26" height="10" viewBox="0 0 26 10" style="width:26px;height:10px;flex:0 0 26px;display:inline-block" aria-hidden="true" focusable="false">${line}${markerShape(st.marker, 13, 5, color)}</svg>`;
      return `<span class="legend-item" role="img" aria-label="Transition ${plain(NAMES[k])}">${sample}<span>${tex(NAMES[k])}</span></span>`;
    }).join('');
  }
  function mapLegend(tex) {
    const ring = `<svg xmlns="${SVG_NS}" width="12" height="12" viewBox="0 0 12 12" style="width:12px;height:12px;flex:0 0 12px;display:inline-block" aria-hidden="true" focusable="false"><circle cx="6" cy="6" r="3.6" fill="var(--panel)" stroke="var(--text)" stroke-width="1.5"/></svg>`;
    const cross = `<svg xmlns="${SVG_NS}" width="12" height="12" viewBox="0 0 12 12" style="width:12px;height:12px;flex:0 0 12px;display:inline-block" aria-hidden="true" focusable="false"><path d="M2.5 2.5L9.5 9.5M2.5 9.5L9.5 2.5" stroke="var(--text)" stroke-width="1.5" fill="none"/></svg>`;
    return `<span class="legend-item" role="img" aria-label="Minimum">${ring}<span>minimum</span></span><span class="legend-item" role="img" aria-label="Saddle">${cross}<span>saddle</span></span>`;
  }

  // Plot 1: the transitions against flux
  function sweepMarkup(model, sweep, flux, pending, uid) {
    const list = [], F = model.FRAMES.sweep, f = frameOf(AREA, F.x, F.y), clip = `${uid}-clip`;
    let s = `<svg xmlns="${SVG_NS}" viewBox="0 0 ${W} ${H}" width="100%" role="img" aria-label="Transitions against flux" data-output="sweep">`;
    s += `<defs><clipPath id="${clip}"><rect x="${f.left}" y="${f.top}" width="${f.right - f.left}" height="${f.bottom - f.top}"/></clipPath></defs>`;
    s += text(list, 'Transitions against flux', TITLE_X, TITLE_Y, 'start', 'var(--text)', ' font-weight="600"');
    s += axesMarkup(list, f, TICKS.flux, TICKS.ghz, AXES.sweep);
    const vertices = [];
    let curves = `<g data-part="curves" clip-path="url(#${clip})"${pending ? ` opacity="${DIM}" data-pending="true"` : ''}>`;
    for (let k = 0; k < STYLES.length; k++) {
      const st = STYLES[k], color = `var(--plot-${st.role})`, pts = sweep.rows.map(r => [f.X(r[0]), f.Y(r[1 + k])]);
      vertices.push(sweep.rows.map(r => [r[0], r[1 + k]]));
      curves += `<g class="plot-series" data-series="f0${k + 1}" stroke="${color}" stroke-width="${st.width}" fill="none"${st.dash ? ` stroke-dasharray="${st.dash}"` : ''}><path d="${pts.map((p, i) => `${i ? 'L' : 'M'}${r2(p[0])} ${r2(p[1])}`).join('')}"/></g>`;
      curves += `<g data-markers="f0${k + 1}">${pts.filter((p, i) => p[1] >= f.top && i % 2 === 0).map(p => markerShape(st.marker, p[0], p[1], color)).join('')}</g>`;
    }
    s += curves + '</g>';
    const x = f.X(flux);
    s += `<g data-part="marker"><path d="M${r2(x)} ${f.top}V${f.bottom}" stroke="var(--plot-${MARKER.role})" stroke-width="${MARKER.width}" stroke-dasharray="${MARKER.dash}" fill="none"/>`;
    s += `<path d="M${r2(x - 4)} ${f.top - 8}H${r2(x + 4)}L${r2(x)} ${f.top - 1}Z" fill="var(--plot-${MARKER.role})"/></g>`;
    const tags = model.aboveTags(model.aboveFlags(sweep, null).sweep);
    s += '<g data-part="tags">';
    // one label on the title row, right-aligned: "4 above", or "3, 4, 5 above" for several
    if (tags.length) s += text(list, `${tags.map(t => t.split(' ')[0]).join(', ')} above`, AREA.right, TITLE_Y, 'end', 'var(--text)', ' data-tag="above"');
    s += '</g>';
    return { svg: s + '</svg>', texts: list, frame: f, vertices, tags };
  }

  // Cells of a map: run-length paths per row, one path per bin. value(i, l) gives the bin (or -1 for none)
  function binPaths(grid, f, binOf) {
    const nt = grid.nt, np = grid.np, dx = (f.right - f.left) / (np - 1), dy = (f.bottom - f.top) / nt, bins = new Map();
    for (let i = 0; i < nt; i++) {
      // the cell of theta_i spans [theta_i, theta_i + 2 pi/nt): rows from the bottom up
      const y1 = f.bottom - i * dy, y0 = y1 - dy;
      let run = null;
      const flush = () => { if (run && run.b >= 0) { if (!bins.has(run.b)) bins.set(run.b, []); bins.get(run.b).push(`M${r2(run.x0)} ${r2(y0)}H${r2(run.x1)}V${r2(y1)}H${r2(run.x0)}Z`); } run = null; };
      for (let l = 0; l < np; l++) {
        const b = binOf(i, l), x0 = Math.max(f.left, f.left + (l - 0.5) * dx), x1 = Math.min(f.right, f.left + (l + 0.5) * dx);
        if (run && run.b === b) run.x1 = x1;
        else { flush(); run = { b, x0, x1 }; }
      }
      flush();
    }
    return bins;
  }

  // Plot 2: the potential V - V_min, bands of 2 GHz
  const band = b => `color-mix(in srgb, var(--text) ${r2(6 + 5 * b)}%, var(--panel))`;
  function mapMarkup(model, state, uid) {
    const list = [], F = model.FRAMES.map, f = frameOf(MAP_AREA, F.x, F.y), clip = `${uid}-clip`, grid = model.GRID, step = model.FRAMES.potential.step;
    let s = `<svg xmlns="${SVG_NS}" viewBox="0 0 ${W} ${H}" width="100%" role="img" aria-label="Potential map" data-output="potential">`;
    s += `<defs><clipPath id="${clip}"><rect x="${f.left}" y="${f.top}" width="${f.right - f.left}" height="${f.bottom - f.top}"/></clipPath></defs>`;
    s += text(list, 'Potential V − V_{min}', TITLE_X, TITLE_Y, 'start', 'var(--text)', ' font-weight="600"');
    const bins = binPaths(grid, f, (i, l) => Math.min(BANDS, Math.max(0, Math.floor(state.potential[i * grid.np + l] / step))));
    s += `<g data-part="bands" clip-path="url(#${clip})">`;
    for (const b of [...bins.keys()].sort((a, c) => a - c)) s += `<path d="${bins.get(b).join('')}" fill="${band(b)}" data-band="${b}"/>`;
    s += '</g>';
    s += axesMarkup(list, f, TICKS.phi, TICKS.theta, AXES.map);
    s += pointsMarkup(f, state.points, 3.6, clip);
    // the bar: one band per 2 GHz, labels every 4 GHz
    const bh = (f.bottom - f.top) / (BANDS + 1);
    s += '<g data-part="colorbar">';
    for (let b = 0; b <= BANDS; b++) s += `<rect x="${BAR.left}" y="${r2(f.bottom - (b + 1) * bh)}" width="${BAR.right - BAR.left}" height="${r2(bh)}" fill="${band(b)}"/>`;
    s += `<rect x="${BAR.left}" y="${f.top}" width="${BAR.right - BAR.left}" height="${f.bottom - f.top}" fill="none" stroke="var(--muted)"/>`;
    const barTicks = [];
    for (let v = 0; v <= model.POTENTIAL_MAX; v += 2 * step) {
      const y = f.bottom - bh * v / step;
      barTicks.push([v, y]);
      s += `<path d="M${BAR.right} ${r2(y)}H${BAR.right + 2}" stroke="var(--muted)"/>`;
      s += text(list, String(v), BAR.labelX, Math.max(y + 4.5, f.top + 9), 'start', 'var(--muted)', ' data-tick="bar"');
    }
    s += text(list, BAR_UNIT, BAR.right + 2, TITLE_Y, 'middle', 'var(--muted)', ' data-axis="bar"');
    s += '</g>';
    return { svg: s + '</svg>', texts: list, frame: f, barTicks, bands: bins.size };
  }

  // Plot 3: one state, |psi_k|^2 on 12 square-root steps of the level's color, hatched where psi_k < 0
  const shade = (role, b) => `color-mix(in srgb, var(--plot-${role}) ${r2(100 * (b + 0.5) / STEPS)}%, var(--panel))`;
  const stepOf = (v, top) => Math.max(0, Math.min(STEPS - 1, Math.floor(Math.sqrt(Math.max(0, v) / top) * STEPS)));
  function stateTitle(model, st) {
    const name = `ψ_{${st.k}}`;
    if (st.k === 0) return st.partner >= 0 ? `${name} (pair)` : name;
    return `${name}${st.partner >= 0 ? ' (pair)' : ''} ${model.formatGap(st.gap)}`;
  }
  function stateMarkup(model, st, points, uid) {
    const list = [], F = model.FRAMES.map, f = frameOf(CELL, F.x, F.y), grid = model.GRID, top = model.FRAMES.density.z[1];
    const role = LEVEL_ROLES[st.k], clip = `${uid}-clip`, hatch = `${uid}-hatch`, title = stateTitle(model, st);
    let s = `<svg xmlns="${SVG_NS}" viewBox="0 0 ${CELL.width} ${CELL.height}" width="100%" role="img" aria-label="${esc(plain(title))}" data-output="states" data-state="${st.k}">`;
    s += `<defs><clipPath id="${clip}"><rect x="${f.left}" y="${f.top}" width="${f.right - f.left}" height="${f.bottom - f.top}"/></clipPath>`;
    s += `<pattern id="${hatch}" width="3.5" height="3.5" patternUnits="userSpaceOnUse" patternTransform="rotate(45)"><rect width="1.3" height="3.5" fill="var(--panel)"/></pattern></defs>`;
    s += text(list, title, CELL.titleX, CELL.titleY, 'start', 'var(--text)', ' font-weight="600"');
    const bins = binPaths(grid, f, (i, l) => { const b = stepOf(st.rho[i * grid.np + l], top); return b > 0 ? b : -1; });
    s += `<g data-part="density" clip-path="url(#${clip})">`;
    for (const b of [...bins.keys()].sort((a, c) => a - c)) s += `<path d="${bins.get(b).join('')}" fill="${shade(role, b)}" data-step="${b}"/>`;
    let hatched = 0;
    if (st.sign) {
      const neg = binPaths(grid, f, (i, l) => (st.sign[i * grid.np + l] < 0 && stepOf(st.rho[i * grid.np + l], top) > 0 ? 1 : -1));
      if (neg.has(1)) { s += `<path d="${neg.get(1).join('')}" fill="url(#${hatch})" data-sign="negative"/>`; hatched = neg.get(1).length; }
    }
    s += '</g>';
    // the frame, two grid lines in phi and one in theta, the ticks and the axis titles
    s += '<g data-part="axes">';
    for (const v of TICKS.cellPhiGrid) s += `<path d="M${r2(f.X(v))} ${f.top}V${f.bottom}" stroke="var(--line)" stroke-dasharray="2 4" fill="none"/>`;
    for (const [v, label] of TICKS.cellPhi) {
      if (v !== -4 * Math.PI && v !== 4 * Math.PI) s += `<path d="M${r2(f.X(v))} ${f.top}V${f.bottom}" stroke="var(--line)" stroke-dasharray="2 4" fill="none"/>`;
      s += text(list, label, f.X(v), CELL.xTicks, 'middle', 'var(--muted)', ' data-tick="x"');
    }
    for (const [v, label] of TICKS.cellTheta) {
      const y = f.Y(v);
      s += `<path d="M${f.left} ${r2(y)}H${f.right}" stroke="var(--line)" stroke-dasharray="2 4" fill="none"/>`;
      s += text(list, label, CELL.yTicks, y + 4.5, 'end', 'var(--muted)', ' data-tick="y"');
    }
    s += `<path d="M${f.left} ${f.top}V${f.bottom}H${f.right}V${f.top}H${f.left}" stroke="var(--muted)" fill="none"/>`;
    s += text(list, AXES.map.x, (f.left + f.right) / 2, CELL.xTitle, 'middle', 'var(--muted)', ' data-axis="x"');
    s += rotatedTitle(list, AXES.map.y, CELL.yTitle, (f.top + f.bottom) / 2);
    s += '</g>';
    s += pointsMarkup(f, points, 1.9, clip);
    return { svg: s + '</svg>', texts: list, frame: f, steps: bins.size, hatched, title };
  }

  // The number of state columns for a width in px: six, three or two
  function columnsFor(width) {
    const n = Math.floor((width + CELL_GAP) / (CELL_MIN + CELL_GAP));
    return n >= 6 ? 6 : n >= 3 ? 3 : 2;
  }

  StudyLab.register('zero-pi-spectrum', function mount(root, ctx) {
    const model = ctx.model;
    const doc = root.ownerDocument || document;
    const host = typeof window !== 'undefined' ? window : null;
    const make = (tag, parent, className) => {
      const e = doc.createElement(tag);
      if (className) e.className = className;
      if (parent) parent.appendChild(e);
      return e;
    };
    const param = id => ctx.card.parameters.find(p => p.id === id);
    const layout = ctx.layout(root);
    // The large frames are 325 units wide with 13-unit text, which renders at 12 px from 300 px: the plot region gives
    // up its side padding, so that at a 360 px screen a plot is 303 px wide and a state cell 146.5 px
    if (layout.plots && layout.plots.style) { layout.plots.style.paddingLeft = '0'; layout.plots.style.paddingRight = '0'; }
    for (const id of model.IDS) ctx.controls.slider(layout.controls, param(id));
    const bar = make('div', layout.controls, 'presets');
    const presetButtons = (ctx.card.presets || []).map(p => {
      const b = ctx.controls.button(bar, { label: p.label, onClick: () => { ctx.state.applyPreset(p.id); startSweep(); } });
      b.title = p.shows || '';
      return b;
    });
    const defaultsButton = ctx.controls.button(bar, { label: 'Defaults', onClick: () => { ctx.state.reset(); startSweep(); } });

    // Row 1: the sweep and the map, side by side where the width allows
    const row = make('div', layout.plots, 'lab-plot-row');
    Object.assign(row.style, { display: 'flex', flexWrap: 'wrap', gap: '0 16px', alignItems: 'flex-start' });
    const large = ['sweep', 'potential'].map(id => {
      const cell = make('div', row, 'lab-plot-cell');
      Object.assign(cell.style, { flex: '1 1 310px', minWidth: '0', maxWidth: '480px' });
      const figure = make('figure', cell, 'study-plot');
      Object.assign(figure.style, { overflowX: 'auto', overflowY: 'hidden', margin: '8px 0' });
      const holder = make('div', figure, 'plot-svg');
      holder.style.minWidth = '300px';
      const legend = make('div', figure, 'plot-legend');
      Object.assign(legend.style, { fontSize: '12px', flexDirection: 'row', flexWrap: 'wrap' });
      legend.innerHTML = id === 'sweep' ? sweepLegend(name => ctx.tex(name)) : mapLegend(name => ctx.tex(name));
      return { id, cell, figure, holder, shown: null, markup: null };
    });
    // Row 2: the six states
    const statesFigure = make('figure', layout.plots, 'study-plot');
    Object.assign(statesFigure.style, { margin: '8px 0', overflow: 'visible' });
    const statesGrid = make('div', statesFigure, 'lab-state-grid');
    Object.assign(statesGrid.style, { display: 'grid', gap: `4px ${CELL_GAP}px`, gridTemplateColumns: 'repeat(2, minmax(0, 1fr))' });
    const cells = Array.from({ length: model.SHOWN }, (_, k) => {
      const holder = make('div', statesGrid, 'plot-svg');
      holder.style.minWidth = '0';
      return { id: `state-${k}`, k, holder, shown: null, markup: null };
    });
    const caption = make('figcaption', statesFigure, 'plot-legend');
    Object.assign(caption.style, { fontSize: '12px', display: 'block' });
    caption.innerHTML = `${ctx.tex('|\\psi_k|^2')} in the level's color, from 0 to ${model.DENSITY_MAX} ${ctx.tex('\\mathrm{rad}^{-2}')} in equal steps of its square root; hatching where ${ctx.tex('\\psi_k<0')} (at ${ctx.tex('n_g=0')}, where the states are real); rings and crosses mark the minima and saddles of the map. Each title gives ${ctx.tex('(E_k-E_0)/h')}.`;
    let columns = 2;
    const setColumns = width => {
      const n = columnsFor(width);
      if (n !== columns) { columns = n; statesGrid.style.gridTemplateColumns = `repeat(${n}, minmax(0, 1fr))`; }
    };
    let observer = null;
    if (host && typeof host.ResizeObserver === 'function') {
      observer = new host.ResizeObserver(entries => { for (const e of entries) setColumns(e.contentRect.width); });
      observer.observe(statesGrid);
    }
    const show = (p, markup) => { p.markup = markup; if (markup.svg !== p.shown) { p.holder.innerHTML = markup.svg; p.shown = markup.svg; } };

    let destroyed = false, inForce = null, pending = false, job = null, timer = null, last = null;
    const values = () => ctx.state.all();
    const later = fn => (host && typeof host.requestAnimationFrame === 'function' ? host.requestAnimationFrame(fn) : setTimeout(fn, 0));
    const cancelLater = t => (host && typeof host.cancelAnimationFrame === 'function' ? host.cancelAnimationFrame(t) : clearTimeout(t));
    function startSweep() {
      if (destroyed) return;
      const kept = model.keptSweep(values());
      if (kept) { stopJob(); const changed = inForce !== kept || pending; inForce = kept; pending = false; if (changed) draw(); return; }
      const next = model.sweepJob(values());
      if (job && job.key === next.key) return;
      stopJob();
      job = next;
      const tick = () => {
        timer = null;
        if (destroyed || job !== next) return;
        if (next.step()) { job = null; draw(); return; }
        timer = later(tick);
      };
      timer = later(tick);
    }
    function stopJob() { if (timer !== null) cancelLater(timer); timer = null; job = null; }
    function finishSweep() { const j = job; if (!j) return false; stopJob(); while (!j.step()); draw(); return true; }
    const onRelease = event => {
      const id = event && event.target && event.target.id ? String(event.target.id) : '';
      if (!id || /-(?:ng|EJ|EL)$/.test(id)) startSweep();
    };
    root.addEventListener('change', onRelease);

    function dimReadouts() {
      const group = layout.readouts && typeof layout.readouts.querySelector === 'function' ? layout.readouts.querySelector(':scope > .readout-items') : null;
      const nodes = group && group.children ? group.children : [];
      model.READOUT_IDS.forEach((id, i) => {
        if (!nodes[i] || (id !== 'r-f01-zero' && id !== 'r-f01-half')) return;
        nodes[i].style.opacity = pending ? DIM : '';
        if (typeof nodes[i].setAttribute === 'function') nodes[i].setAttribute('aria-busy', pending ? 'true' : 'false');
      });
    }
    let shownReadouts = [];
    function draw() {
      if (destroyed) return;
      const v = values(), kept = model.keptSweep(v);
      if (kept) { inForce = kept; pending = false; } else pending = true;
      if (!inForce) inForce = model.keptSweep({ ...v, ng: model.DEFAULTS.ng, EJ: model.DEFAULTS.EJ, EL: model.DEFAULTS.EL });
      const state = model.atFlux(v);
      last = state;
      show(large[0], sweepMarkup(model, inForce, state.params.flux, pending, `${ctx.id}-sweep`));
      show(large[1], mapMarkup(model, state, `${ctx.id}-map`));
      for (const c of cells) show(c, stateMarkup(model, state.states[c.k], state.points, `${ctx.id}-state${c.k}`));
      const readouts = model.readouts(state, inForce);
      if (readouts.some((item, i) => item.value !== shownReadouts[i])) {
        ctx.readouts(layout.readouts, readouts);
        shownReadouts = readouts.map(item => item.value);
      }
      dimReadouts();
    }
    const unsubscribe = ctx.state.onChange(draw);
    draw();
    if (pending) startSweep();
    return {
      destroy() {
        destroyed = true;
        stopJob();
        unsubscribe();
        if (observer) observer.disconnect();
        root.removeEventListener('change', onRelease);
        last = null;
      },
      // For the checks: the plots and their markup, the controls, the sweep state and the layout constants
      plots: [...large, ...cells], large, cells, presetButtons, defaultsButton, startSweep, finishSweep, setColumns, columnsFor,
      W, H, FONT, AREA, MAP_AREA, BAR, CELL, CELL_MIN, CELL_GAP, TITLE_Y, TITLE_X, TICK_X, X_TICK_BASELINE, Y_TITLE_X,
      X_TITLE_BASELINE, STEPS, BANDS, STYLES, LEVEL_ROLES, MARKER, NAMES, AXES, TICKS, MATH_FONT, textWidth, plain, shade,
      band, stepOf, stateTitle: st => stateTitle(model, st),
      sweepMarkup: (sweep, flux, isPending) => sweepMarkup(model, sweep, flux, isPending, 'check'),
      mapMarkup: state => mapMarkup(model, state, 'check'),
      stateMarkup: (st, points) => stateMarkup(model, st, points, 'check'),
      get columns() { return columns; },
      get pending() { return pending; },
      get running() { return job !== null; },
      get inForce() { return inForce; },
      get last() { return last; }
    };
  });
})();

}).call(window);
