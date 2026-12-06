/* tunable-transmon-spectrum: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['tunable-transmon-spectrum'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // The tunable transmon against flux: a dc SQUID shunted by a large capacitor, with a static external flux.
  // Energies as E/h in GHz, the flux in units of the flux quantum Phi_0 = h/2e. With the total Josephson energy
  // E_JS = E_J1 + E_J2, the asymmetry d = (E_J1 - E_J2)/E_JS and x = pi Phi_ext/Phi_0, the pair acts as one
  // junction of energy
  //   E_J(Phi_ext) = E_JS sqrt(cos^2 x + d^2 sin^2 x),
  // and for static flux the offset phase of the SQUID drops out exactly, so that the shunted SQUID has the levels
  // of the box H = 4 E_C n^2 - E_J(Phi_ext) cos(phi) at the gate charge n_g = 0, with E_C = e^2/2C_Sigma. On the
  // charge states |n>, |n| <= NMAX, this is the real symmetric tridiagonal matrix with diagonal 4 E_C n^2 and
  // off-diagonal -E_J(Phi_ext)/2 (the hopping -E_J cos(phi) = -(E_J/2) sum_n (|n+1><n| + h.c.)).
  //
  // At n_g = 0 the matrix does not mix states even and odd under n -> -n, so it splits into two blocks:
  //   even: |0> and (|n> + |-n>)/sqrt 2, n = 1..NMAX, diagonal 4 E_C n^2, the coupling -E_J/sqrt 2 between the
  //         first two states and -E_J/2 elsewhere (size NMAX + 1);
  //   odd:  (|n> - |-n>)/sqrt 2, n = 1..NMAX, diagonal 4 E_C n^2, off-diagonal -E_J/2 (size NMAX).
  // The levels alternate between the blocks, the ground state even: E_0 and E_2 are the two lowest of the even
  // block and E_1 the lowest of the odd block. Levels by Sturm bisection to the last bit; states by inverse
  // iteration, normalized, with the sign rule: the component of largest magnitude is positive (between components
  // equal to within a relative 1e-12, the first).
  //
  // The flux enters H only through E_J(Phi_ext), the coefficient of -cos(phi), so the derivative of a level in the
  // flux is the expectation value of the derivative of H (Hellmann and Feynman):
  //   ∂E_m/∂Phi_ext = -(∂E_J/∂Phi_ext) <psi_m| cos(phi) |psi_m>,
  //   Phi_0 ∂E_J/∂Phi_ext = -pi E_JS (1 - d^2) sin(2x) / (2 sqrt(cos^2 x + d^2 sin^2 x))  (GHz per flux quantum).
  // Each expectation value is formed in the block of its level, from that block's own eigenvector, so that levels 1
  // and 2, nearly degenerate where E_J(Phi_ext) is small, never mix. In the even block
  //   <cos(phi)> = sqrt 2 c_0 c_1 + sum_{i>=1} c_i c_{i+1},   in the odd block   <cos(phi)> = sum_i c_i c_{i+1}.
  // At the symmetric node, d = 0 and an odd multiple of half a flux quantum, E_J(Phi_ext) has a cusp and no
  // derivative; there ∂E_J/∂Phi_ext is set to 0 (a computational convention: the slope of f_01 is 0 there, and the
  // floating-point cos(pi/2) = 6.1e-17 would make the formula return -pi E_JS instead). The node is detected from
  // the values themselves: d exactly 0 and 200 Phi_ext/Phi_0 within 1e-9 of an integer k with k = 100 (mod 200).
  //
  //   f_01 = E_1 - E_0, f_02 = E_2 - E_0, the anharmonicity (E_2 - 2 E_1 + E_0), the transmon form
  //   sqrt(8 E_J(Phi_ext) E_C) - E_C (drawn dashed where it is at least 0), the ratio E_J(Phi_ext)/E_C.
  //
  // The circuit panel: E_J,1 = (1 + d) E_JS/2 and E_J,2 = (1 - d) E_JS/2, and the phasor of the pair (the
  // exercise on two cosines as one phasor): U = -Re(Z e^{i phibar}) with Z = E_J,1 e^{ix} + E_J,2 e^{-ix}
  // = E_JS (cos x + i d sin x), so |Z| = E_J(Phi_ext) and arg Z = phi_d; as the flux runs from -Phi_0 to Phi_0 the tip
  // of Z runs once round the ellipse of semi-axes E_JS along Re and |d| E_JS along Im.
  //
  // The potential panel: U(phi) = -E_J(Phi_ext) cos phi on -pi <= phi <= pi (the box with the offset removed, at
  // n_g = 0) and the three states in the phase. With e^{i phi}|n> = |n + 1>, <phi|n> = e^{i n phi}/sqrt(2 pi); a state
  // of the even block (c_0 on |0>, c_n on (|n> + |-n>)/sqrt 2) is psi = (c_0 + sqrt 2 sum_n c_n cos n phi)/sqrt(2 pi),
  // one of the odd block (c_n on (|n> - |-n>)/sqrt 2) is i sqrt 2 sum_n c_n sin n phi/sqrt(2 pi), drawn real without
  // its factor i; each keeps the sign rule of its charge coefficients. The phases phi_j = (j - 120) pi/120,
  // j = 0..240, are symmetric about 0, so each state is summed on the first half and mirrored. The sweep also keeps,
  // at each of its fluxes, the smallest and largest value of each drawn state, and from them the panel's frame and
  // amplitude scale: one scale A (GHz per rad^-1/2) for the three states, fixed while only the flux moves, chosen so
  // that the tallest state over the sweep spans WAVE_FRACTION of the frame height; the frame runs from below
  // -E_JS and every E_k + A psi_k to above every E_k + A psi_k, padded by POTENTIAL_PAD of that span on each side,
  // so that no drawn state is ever cut (A and the frame are a fixed point, iterated to convergence).
  //
  // The sweep: 401 fluxes Phi_ext/Phi_0 = (j - 200)/200, j = 0..400, from -1 to 1; three levels, the slope of
  // f_01 and the range of each drawn state at each. It depends on E_JS, d and E_C only and is kept while only the flux moves; a counter on the test
  // hook counts its computations. The readouts at the chosen flux come from a direct solve there; f_01 at zero
  // and at half flux from the sweep's samples j = 200 and j = 300.
  //
  // Step grids: E_JS is replaced by k/2, d and E_C by k/100 and the flux by k/200 with integers k, so that the
  // presets, zero and half a flux quantum are exact and slider arithmetic never flips a tie.
  // Display floor: a readout whose magnitude is below 1e-9 in its unit prints 0 (the floating-point residues of
  // sin(pi) and cos(pi/2) at the sweet spots, of order 1e-15).
  // Pure arithmetic: no DOM, no storage, no randomness, no clock.

  const MINUS = '−';
  const LAB = 'tunable-transmon-spectrum';
  const NMAX = 20;
  const SWEEP_POINTS = 401;
  const FLUX_SPAN = 1;
  const NG = 0;
  const WARN_RATIO = 20;
  const DISPLAY_FLOOR = 1e-9;
  const READOUT_DIGITS = 4;
  const IDS = Object.freeze(['EJS', 'd', 'EC', 'flux']);
  const RANGES = Object.freeze({
    EJS: Object.freeze([2, 60]), d: Object.freeze([0, 0.95]), EC: Object.freeze([0.1, 1.0]), flux: Object.freeze([-1, 1])
  });
  const GRIDS = Object.freeze({ EJS: 2, d: 100, EC: 100, flux: 200 });   // steps 0.5, 0.01, 0.01 and 0.005
  const DEFAULTS = Object.freeze({ EJS: 20, d: 0.3, EC: 0.25, flux: 0.25 });
  const FLUX_GRID = GRIDS.flux;                 // the node test: 200 Phi_ext/Phi_0 near an integer
  const PARITY = Object.freeze(['even', 'odd', 'even']);   // the blocks of E_0, E_1 and E_2
  const PHASE_DIV = 120;                        // the phase grid phi_j = (j - 120) pi/120, j = 0..240
  const PHASE_POINTS = 2 * PHASE_DIV + 1;
  const WAVE_FRACTION = 0.12;                   // the tallest drawn state over the sweep spans this share of the frame
  const POTENTIAL_PAD = 0.04;                   // the potential frame's margin above and below, a share of its span
  const PHASOR_SPAN = 1.15;                     // the phasor frame: |Re Z| and |Im Z| up to 1.15 E_JS
  const NODE_TOLERANCE = 1e-9;
  const SWEEP_CENTER = (SWEEP_POINTS - 1) / 2;  // j = 200: zero flux
  const SWEEP_ZERO = SWEEP_CENTER;
  const SWEEP_HALF = SWEEP_CENTER + SWEEP_CENTER / (2 * FLUX_SPAN);   // j = 300: half a flux quantum

  // Fixed frames: nothing rescales while a control moves
  const FRAMES = Object.freeze({
    ej: Object.freeze({ x: Object.freeze([-FLUX_SPAN, FLUX_SPAN]), y: Object.freeze([0, 1.05]) }),
    transitions: Object.freeze({ x: Object.freeze([-FLUX_SPAN, FLUX_SPAN]), y: Object.freeze([0, 30]) }),
    slope: Object.freeze({ x: Object.freeze([-FLUX_SPAN, FLUX_SPAN]), y: Object.freeze([-40, 40]) })
  });
  // The lines under a plot's legend when a drawn sample lies beyond the top or the bottom edge of its frame
  const CLIP_TEXT = Object.freeze({ above: 'above the frame', below: 'below the frame' });

  // Readouts in display order: [id, label, units field, units value]
  const READOUTS = Object.freeze([
    ['r-f01', 'First transition $f_{01}$', 'units', 'GHz'],
    ['r-f02', 'Second transition $f_{02}$', 'units', 'GHz'],
    ['r-anh', 'Anharmonicity', 'units', 'GHz'],
    ['r-ejec', 'Ratio $E_J/E_C$', null, null],
    ['r-slope', 'Slope of $f_{01}$', 'units_tex', '\\mathrm{GHz}/\\Phi_0'],
    ['r-f01-zero', '$f_{01}$ at zero flux', 'units', 'GHz'],
    ['r-f01-half', '$f_{01}$ at half flux', 'units', 'GHz'],
    ['r-range', 'Tuning range', 'units', 'GHz']
  ].map(Object.freeze));
  const READOUT_IDS = Object.freeze(READOUTS.map(r => r[0]));
  const WARN_NOTE = 'below 20: the transmon form is not reliable here';

  // ---------------------------------------------------------------------------
  // Parameters
  // ---------------------------------------------------------------------------

  const clamp = (v, [lo, hi]) => Math.min(hi, Math.max(lo, v));
  function parameters(params) {
    if (params === null || typeof params !== 'object') throw new TypeError('parameters must be an object');
    for (const key of Object.keys(params)) if (!Object.hasOwn(DEFAULTS, key)) throw new RangeError(`Unknown parameter ${key}`);
    const p = { ...DEFAULTS, ...params };
    for (const key of IDS) if (typeof p[key] !== 'number' || !Number.isFinite(p[key])) throw new TypeError(`${key} must be a finite number`);
    const k = Object.fromEntries(IDS.map(key => [key, Math.round(clamp(p[key], RANGES[key]) * GRIDS[key]) + 0]));
    const EJS = k.EJS / GRIDS.EJS, d = k.d / GRIDS.d, EC = k.EC / GRIDS.EC, flux = k.flux / GRIDS.flux;
    return { values: { EJS, d, EC, flux }, EJS, d, EC, flux, kflux: k.flux };
  }
  function finite(...values) {
    for (const v of values) if (typeof v !== 'number' || !Number.isFinite(v)) throw new TypeError('the arguments must be finite numbers');
  }
  function energies(EJS, d, EC) {
    finite(EJS, d, EC);
    if (!(EJS > 0) || !(EC > 0) || !(Math.abs(d) <= 1)) throw new RangeError('E_JS and E_C must be positive and |d| at most 1');
  }

  // ---------------------------------------------------------------------------
  // The SQUID as one junction
  // ---------------------------------------------------------------------------

  // E_J(Phi_ext) in GHz, the flux in flux quanta
  function ejEff(EJS, d, flux) {
    finite(EJS, d, flux);
    const x = Math.PI * flux, c = Math.cos(x), s = Math.sin(x);
    return EJS * Math.sqrt(c * c + d * d * s * s);
  }
  // The symmetric node: d exactly 0 and the flux an odd multiple of 1/2 on the 0.005 grid
  function atNode(d, flux) {
    if (d !== 0) return false;
    const u = FLUX_GRID * flux, k = Math.round(u);
    return Math.abs(u - k) < NODE_TOLERANCE && ((k % FLUX_GRID) + FLUX_GRID) % FLUX_GRID === FLUX_GRID / 2;
  }
  // Phi_0 ∂E_J/∂Phi_ext in GHz per flux quantum; 0 at the symmetric node
  function dEjdFlux(EJS, d, flux) {
    finite(EJS, d, flux);
    if (atNode(d, flux)) return 0;
    const x = Math.PI * flux, c = Math.cos(x), s = Math.sin(x);
    return -Math.PI * EJS * (1 - d * d) * Math.sin(2 * x) / (2 * Math.sqrt(c * c + d * d * s * s)) + 0;
  }
  // The transmon form sqrt(8 E_J E_C) - E_C in GHz
  const transmonForm = (EJ, EC) => Math.sqrt(8 * EJ * EC) - EC;

  // ---------------------------------------------------------------------------
  // The matrices
  // ---------------------------------------------------------------------------

  // The full matrix on |n| <= nmax: diagonal 4 E_C (n - n_g)^2 (n = -nmax..nmax), off-diagonal -E_J/2
  function hamiltonian(EJ, EC, nmax = NMAX) {
    const size = 2 * nmax + 1, d = new Float64Array(size), e = new Float64Array(size - 1);
    for (let i = 0; i < size; i++) { const n = i - nmax; d[i] = 4 * EC * (n - NG) * (n - NG); }
    e.fill(-EJ / 2);
    return { d, e };
  }
  // The even block on |0> and (|n> + |-n>)/sqrt 2, n = 1..nmax
  function evenBlock(EJ, EC, nmax = NMAX) {
    const d = new Float64Array(nmax + 1), e = new Float64Array(nmax);
    for (let n = 0; n <= nmax; n++) d[n] = 4 * EC * n * n;
    for (let i = 0; i < nmax; i++) e[i] = i === 0 ? -EJ / Math.SQRT2 : -EJ / 2;
    return { d, e };
  }
  // The odd block on (|n> - |-n>)/sqrt 2, n = 1..nmax
  function oddBlock(EJ, EC, nmax = NMAX) {
    const d = new Float64Array(nmax), e = new Float64Array(nmax - 1);
    for (let n = 1; n <= nmax; n++) d[n - 1] = 4 * EC * n * n;
    e.fill(-EJ / 2);
    return { d, e };
  }

  // ---------------------------------------------------------------------------
  // The tridiagonal solvers (as in the Cooper pair box lab)
  // ---------------------------------------------------------------------------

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
    const solveOnce = y => {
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
      x = solveOnce(x);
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
  // max_i |((T - lambda) c)_i|, in GHz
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

  // ---------------------------------------------------------------------------
  // Levels, expectation values and slopes
  // ---------------------------------------------------------------------------

  // <cos(phi)> of a state of the even block and of the odd block
  function cosEven(c) {
    let s = c.length > 1 ? Math.SQRT2 * c[0] * c[1] : 0;
    for (let i = 1; i + 1 < c.length; i++) s += c[i] * c[i + 1];
    return s;
  }
  function cosOdd(c) {
    let s = 0;
    for (let i = 0; i + 1 < c.length; i++) s += c[i] * c[i + 1];
    return s;
  }

  // The three lowest levels E_0, E_1, E_2 of the box with Josephson energy EJ at n_g = 0, with their states (each
  // in its own block) and <cos(phi)> in each: E_0 and E_2 from the even block, E_1 from the odd block
  function blockLevels(EJ, EC, nmax = NMAX) {
    finite(EJ, EC);
    const even = evenBlock(EJ, EC, nmax), odd = oddBlock(EJ, EC, nmax);
    const ev = tridiagEigenvalues(even.d, even.e, 2), ov = tridiagEigenvalues(odd.d, odd.e, 1);
    const states = [tridiagEigenvector(even.d, even.e, ev[0]), tridiagEigenvector(odd.d, odd.e, ov[0]), tridiagEigenvector(even.d, even.e, ev[1])];
    const residuals = [residual(even.d, even.e, ev[0], states[0]), residual(odd.d, odd.e, ov[0], states[1]), residual(even.d, even.e, ev[1], states[2])];
    return { E: [ev[0], ov[0], ev[1]], parity: ['even', 'odd', 'even'], states, residuals, cos: [cosEven(states[0]), cosOdd(states[1]), cosEven(states[2])] };
  }
  // The three lowest levels in GHz
  function spectrum(EJ, EC, nmax = NMAX) {
    return blockLevels(EJ, EC, nmax).E;
  }
  // <psi_m| cos(phi) |psi_m> for m = 0, 1, 2, each in its own block
  function cosExpectation(EJ, EC, nmax = NMAX) {
    return blockLevels(EJ, EC, nmax).cos;
  }

  // Everything at one setting and one flux: E_J, its derivative, the levels, the transitions, the anharmonicity, the
  // ratio E_J/E_C, the transmon form, and the slopes of the levels and of f_01 (GHz per flux quantum)
  function solve(EJS, d, EC, flux, nmax = NMAX) {
    energies(EJS, d, EC);
    finite(flux);
    const EJ = ejEff(EJS, d, flux), dEj = dEjdFlux(EJS, d, flux), b = blockLevels(EJ, EC, nmax), E = b.E;
    const levelSlopes = b.cos.map(c => -dEj * c + 0);
    return {
      EJ, dEj, E, cos: b.cos, states: b.states, residuals: b.residuals, levelSlopes,
      f01: E[1] - E[0], f02: E[2] - E[0], anh: (E[2] - E[1]) - (E[1] - E[0]),
      slope: levelSlopes[1] - levelSlopes[0] + 0, ratio: EJ / EC, form: transmonForm(EJ, EC)
    };
  }
  // The slope of f_01, ∂f_01/∂Phi_ext in GHz per flux quantum
  const slope = (EJS, d, EC, flux, nmax = NMAX) => solve(EJS, d, EC, flux, nmax).slope;

  // ---------------------------------------------------------------------------
  // The two junctions and their phasor
  // ---------------------------------------------------------------------------

  // E_J,1 = (1 + d) E_JS/2 and E_J,2 = (1 - d) E_JS/2 in GHz
  function junctions(EJS, d) {
    finite(EJS, d);
    return { EJ1: EJS * (1 + d) / 2, EJ2: EJS * (1 - d) / 2 };
  }
  // The arrows of the phasor diagram in GHz: a = E_J,1 e^{ix} from the origin, b = E_J,2 e^{-ix} from the tip of a,
  // and their sum Z = a + b, drawn from the origin; |Z| and arg Z (atan2, so that cos arg Z has the sign of cos x and
  // sin arg Z that of d sin x); where |Z| is below the display floor, the energy is 0 and arg Z is left undefined
  function phasor(EJS, d, flux) {
    finite(EJS, d, flux);
    const x = Math.PI * flux, { EJ1, EJ2 } = junctions(EJS, d);
    const a = Object.freeze([EJ1 * Math.cos(x) + 0, EJ1 * Math.sin(x) + 0]), b = Object.freeze([EJ2 * Math.cos(-x) + 0, EJ2 * Math.sin(-x) + 0]);
    const Z = Object.freeze([a[0] + b[0] + 0, a[1] + b[1] + 0]), mod = Math.hypot(Z[0], Z[1]), zero = mod < DISPLAY_FLOOR;
    return Object.freeze({ x, EJ1, EJ2, a, b, Z, mod, zero, arg: zero ? null : Math.atan2(Z[1], Z[0]) + 0, semi: Object.freeze([EJS, Math.abs(d) * EJS]) });
  }
  // The ellipse that the tip of Z traces, in units of E_JS: (cos t, d sin t) at t = -pi + 2 pi i/(points - 1)
  function ellipse(d, points = 181) {
    finite(d);
    const out = [];
    for (let i = 0; i < points; i++) { const t = -Math.PI + 2 * Math.PI * i / (points - 1); out.push(Object.freeze([Math.cos(t) + 0, d * Math.sin(t) + 0])); }
    return Object.freeze(out);
  }

  // ---------------------------------------------------------------------------
  // The states in the phase, and the frame of the potential panel
  // ---------------------------------------------------------------------------

  // The phase grid and the tables cos(n phi_j), sin(n phi_j) on its first half (j = 0..120, phi from -pi to 0),
  // grown on demand to the largest n asked for
  const PHASES = Object.freeze(Array.from({ length: PHASE_POINTS }, (_, j) => (j - PHASE_DIV) / PHASE_DIV * Math.PI + 0));
  const tables = { cos: [], sin: [] };
  function rowsUpTo(n) {
    for (let m = tables.cos.length; m <= n; m++) {
      const c = new Float64Array(PHASE_DIV + 1), s = new Float64Array(PHASE_DIV + 1);
      for (let j = 0; j <= PHASE_DIV; j++) { c[j] = Math.cos(m * PHASES[j]); s[j] = Math.sin(m * PHASES[j]); }
      tables.cos.push(c); tables.sin.push(s);
    }
    return tables;
  }
  // A state on the first half of the grid, phi from -pi to 0. A term whose weight is below WAVE_TERM_FLOOR rad^-1/2
  // is left out: the 21 terms of a state that is about 1 rad^-1/2 tall change it by less than its rounding, 2e-16
  const WAVE_TERM_FLOOR = 1e-17;
  function halfWave(c, even) {
    const T = rowsUpTo(even ? c.length - 1 : c.length), half = new Float64Array(PHASE_DIV + 1);
    const norm = 1 / Math.sqrt(2 * Math.PI);
    for (let i = 0; i < c.length; i++) {
      const n = even ? i : i + 1, w = (n === 0 ? 1 : Math.SQRT2) * c[i] * norm;
      if (!(Math.abs(w) >= WAVE_TERM_FLOOR)) continue;
      const row = even ? T.cos[n] : T.sin[n];
      for (let j = 0; j <= PHASE_DIV; j++) half[j] += w * row[j];
    }
    return half;
  }
  const evenOf = parity => {
    if (parity !== 'even' && parity !== 'odd') throw new RangeError('parity must be even or odd');
    return parity === 'even';
  };
  // The real wavefunction of a state of the even or the odd block on the phase grid, in rad^-1/2
  function wavefunction(c, parity) {
    const even = evenOf(parity), half = halfWave(c, even), out = new Float64Array(PHASE_POINTS);
    for (let j = 0; j <= PHASE_DIV; j++) { out[j] = half[j] + 0; out[PHASE_POINTS - 1 - j] = (even ? half[j] : -half[j]) + 0; }
    if (!even) out[PHASE_DIV] = 0;
    return out;
  }
  // The smallest and largest value of a drawn state, from its first half (an odd state takes both signs)
  function extent(c, parity) {
    const even = evenOf(parity), half = halfWave(c, even);
    let lo = Infinity, hi = -Infinity;
    for (let j = 0; j <= PHASE_DIV; j++) { if (half[j] < lo) lo = half[j]; if (half[j] > hi) hi = half[j]; }
    if (!even) { const a = Math.max(hi, -lo, 0); lo = -a; hi = a; }
    return Object.freeze([lo + 0, hi + 0]);
  }
  // The frame and the amplitude scale of the potential panel from the levels and the ranges of the drawn states at
  // every flux of the sweep (see the header): the scale A and the frame solve A = WAVE_FRACTION (top - bottom)/peak,
  // peak the largest |psi| over the sweep
  function potentialFrame(EJS, levels, ranges) {
    let peak = 0;
    for (const r of ranges) for (const [lo, hi] of r) peak = Math.max(peak, -lo, hi);
    const span = A => {
      let bottom = -EJS, top = -Infinity;
      for (let j = 0; j < levels.length; j++) for (let k = 0; k < 3; k++) {
        bottom = Math.min(bottom, levels[j][k] + A * ranges[j][k][0]);
        top = Math.max(top, levels[j][k] + A * ranges[j][k][1]);
      }
      return [bottom, top];
    };
    let A = 0;
    for (let it = 0; it < 80; it++) {
      const [bottom, top] = span(A), next = WAVE_FRACTION * (top - bottom) * (1 + 2 * POTENTIAL_PAD) / peak;
      const done = Math.abs(next - A) <= 1e-15 * next;
      A = next;
      if (done) break;
    }
    const [bottom, top] = span(A), pad = POTENTIAL_PAD * (top - bottom);
    return Object.freeze({ x: Object.freeze([-Math.PI, Math.PI]), y: Object.freeze([bottom - pad, top + pad]), scale: A, peak });
  }
  // The potential panel at one setting, from the direct solve at the chosen flux (the values of summary): the
  // potential U(phi) = -E_J(Phi_ext) cos phi on the grid, the three levels and their drawn states
  function potentialPlot(v) {
    if (!v || !Array.isArray(v.E) || !Array.isArray(v.states)) throw new TypeError('potentialPlot needs the values of a solve');
    const U = Object.freeze(PHASES.map(phi => -v.EJ * Math.cos(phi) + 0));
    const psi = Object.freeze(v.states.map((c, k) => wavefunction(c, PARITY[k])));
    return Object.freeze({ phi: PHASES, U, E: Object.freeze(v.E.slice()), psi });
  }

  // ---------------------------------------------------------------------------
  // The sweep, kept while only the flux moves
  // ---------------------------------------------------------------------------

  const sweepFluxAt = j => (j - SWEEP_CENTER) * FLUX_SPAN / SWEEP_CENTER;
  let kept = null, sweepRuns = 0;
  function sweep(EJS, d, EC) {
    energies(EJS, d, EC);
    const key = `${EJS}|${d}|${EC}`;
    if (kept && kept.key === key) return kept.value;
    sweepRuns++;
    const flux = [], ej = [], floor = [], f01 = [], f02 = [], form = [], slopes = [], ratio = [], levels = [], ranges = [];
    for (let j = 0; j < SWEEP_POINTS; j++) {
      const phi = sweepFluxAt(j), s = solve(EJS, d, EC, phi);
      levels.push(Object.freeze(s.E.slice()));
      ranges.push(Object.freeze(s.states.map((c, k) => extent(c, PARITY[k]))));
      flux.push(phi);
      ej.push(Object.freeze([phi, s.EJ / EJS]));
      floor.push(Object.freeze([phi, Math.abs(d)]));
      f01.push(Object.freeze([phi, s.f01]));
      f02.push(Object.freeze([phi, s.f02]));
      form.push(s.form >= 0 ? Object.freeze([phi, s.form]) : null);
      slopes.push(Object.freeze([phi, s.slope]));
      ratio.push(s.ratio);
    }
    const value = Object.freeze({
      EJS, d, EC, flux: Object.freeze(flux), ej: Object.freeze(ej), floor: Object.freeze(floor), f01: Object.freeze(f01),
      f02: Object.freeze(f02), form: Object.freeze(form), slope: Object.freeze(slopes), ratio: Object.freeze(ratio),
      levels: Object.freeze(levels), ranges: Object.freeze(ranges), potential: potentialFrame(EJS, levels, ranges)
    });
    kept = { key, value };
    return value;
  }
  // For the checks: the number of sweeps computed, and a way to forget the kept one
  const testHook = Object.freeze({ sweepRuns: () => sweepRuns, clear() { kept = null; } });

  // Whether a drawn sample of each plot lies beyond the top or the bottom edge of its frame (the form is drawn only
  // where it is at least 0, so its cut there is no excursion). The potential's largest value over the sweep is
  // E_J(0) = E_JS, at phi = +-pi; its frame lies below -E_JS and holds every drawn state, so only the potential's top
  // can leave it.
  function excursions(w) {
    const beyond = (series, frame) => {
      let above = false, below = false;
      for (const list of series) for (const p of list) {
        if (!p) continue;
        if (p[1] > frame.y[1]) above = true;
        if (p[1] < frame.y[0]) below = true;
      }
      return Object.freeze({ above, below });
    };
    return Object.freeze({
      potential: Object.freeze({ above: w.EJS > w.potential.y[1], below: false }),
      ej: beyond([w.ej, w.floor], FRAMES.ej),
      transitions: beyond([w.f01, w.f02, w.form], FRAMES.transitions),
      slope: beyond([w.slope], FRAMES.slope)
    });
  }
  // The lines printed under a legend, top edge first
  const clipLines = flags => ['above', 'below'].filter(side => flags[side]).map(side => CLIP_TEXT[side]);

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
  // A change: three significant figures, scientific below 1e-3 so that no change rounds to zero; a change below
  // the 1e-12 GHz to which the levels are computed is not resolved and prints as that bound
  const CHANGE_FLOOR = 1e-12;
  function formatChange(value) {
    if (!Number.isFinite(value) || value < 0) throw new RangeError('formatChange needs a finite nonnegative value');
    if (value < CHANGE_FLOOR) return `$<10^{${MINUS}12}$`;
    return value < 1e-3 ? formatScientific(value, 3) : formatSignificant(value, 3);
  }
  // A readout: four significant figures, and 0 below the display floor
  function formatReadout(value) {
    if (!Number.isFinite(value)) throw new RangeError('formatReadout needs a finite value');
    return Math.abs(value) < DISPLAY_FLOOR ? '0' : formatSignificant(value, READOUT_DIGITS);
  }
  // The flux on its knob: at most four significant figures, trailing zeros dropped, U+2212 (0.25, 0.415, -0.5)
  function formatFlux(value) {
    if (!Number.isFinite(value)) throw new RangeError('formatFlux needs a finite value');
    const s = String(Number(Math.abs(value).toPrecision(4)));
    return Number(s) === 0 ? '0' : value < 0 ? MINUS + s : s;
  }

  // ---------------------------------------------------------------------------
  // Readouts
  // ---------------------------------------------------------------------------

  // The values behind the readouts at one setting, at full precision
  function values(p) {
    const s = solve(p.EJS, p.d, p.EC, p.flux), w = sweep(p.EJS, p.d, p.EC);
    const f01Zero = w.f01[SWEEP_ZERO][1], f01Half = w.f01[SWEEP_HALF][1];
    return { ...s, f01Zero, f01Half, range: f01Zero - f01Half, warn: s.ratio < WARN_RATIO };
  }
  function readouts(v) {
    const raw = {
      'r-f01': v.f01, 'r-f02': v.f02, 'r-anh': v.anh, 'r-ejec': v.ratio, 'r-slope': v.slope,
      'r-f01-zero': v.f01Zero, 'r-f01-half': v.f01Half, 'r-range': v.range
    };
    return READOUTS.map(([id, label, field, unit]) => {
      const item = { id, label, value: formatReadout(raw[id]) };
      if (field) item[field] = unit;
      if (id === 'r-ejec' && v.warn) item.note = WARN_NOTE;
      return item;
    });
  }
  function summary(params = {}) {
    const p = parameters(params), v = values(p);
    return { params: p.values, EJS: p.EJS, d: p.d, EC: p.EC, flux: p.flux, kflux: p.kflux, values: v, readouts: readouts(v) };
  }

  // The two drawn panels at one setting (a summary): the circuit's values and the phasor, with their printed
  // strings, and the potential panel at the chosen flux. The values print as the readouts do (four significant
  // figures, 0 below the display floor); E_C and the flux as on their knobs; arg Z in radians
  function scene(s) {
    if (!s || !s.values) throw new TypeError('scene needs a summary');
    const j = junctions(s.EJS, s.d), z = phasor(s.EJS, s.d, s.flux);
    const text = Object.freeze({
      EJ1: formatReadout(j.EJ1), EJ2: formatReadout(j.EJ2), EC: formatFlux(s.EC), flux: formatFlux(s.flux),
      mod: formatReadout(z.mod), arg: z.zero ? null : formatReadout(z.arg)
    });
    return Object.freeze({ circuit: Object.freeze({ ...j, EC: s.EC, flux: s.flux, text }), phasor: z, potential: potentialPlot(s.values) });
  }

  // Everything at one setting: the readouts, the kept sweep and its frame excursions, and the drawn panels
  function compute(params = {}) {
    const s = summary(params), w = sweep(s.EJS, s.d, s.EC);
    return { ...s, sweep: w, excursions: excursions(w), scene: scene(s) };
  }

  return {
    LAB, MINUS, NMAX, SWEEP_POINTS, FLUX_SPAN, NG, WARN_RATIO, DISPLAY_FLOOR, READOUT_DIGITS, IDS, RANGES, GRIDS, DEFAULTS,
    FLUX_GRID, NODE_TOLERANCE, SWEEP_CENTER, SWEEP_ZERO, SWEEP_HALF, FRAMES, CLIP_TEXT, READOUTS, READOUT_IDS, WARN_NOTE, CHANGE_FLOOR,
    PARITY, PHASE_DIV, PHASE_POINTS, PHASES, WAVE_FRACTION, POTENTIAL_PAD, PHASOR_SPAN,
    parameters, ejEff, atNode, dEjdFlux, transmonForm, hamiltonian, evenBlock, oddBlock,
    sturmCount, tridiagEigenvalues, tridiagEigenvector, residual, cosEven, cosOdd,
    blockLevels, spectrum, cosExpectation, solve, slope, junctions, phasor, ellipse, wavefunction, extent, potentialFrame, potentialPlot,
    sweepFluxAt, sweep, testHook, excursions, clipLines, scene,
    formatScientific, formatSignificant, formatDecimals, formatChange, formatReadout, formatFlux,
    values, readouts, summary, compute
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // Five panels, each its own SVG drawn at the measured width of its figure, one SVG unit per CSS pixel, with the
  // plot text at 12 px; nothing relies on horizontal scrolling. In the card's order:
  //   1. The circuit and its two junctions, across the full width: the shunted dc SQUID as the module's figure draws
  //      it (node 1 on the top wire, node 0 on the rail, junction 1 and junction 2 as crossed squares, the capacitor
  //      on a third branch, a clockwise loop arrow between the junctions), with E_J,1 = (1 + d) E_JS/2, E_J,2 =
  //      (1 - d) E_JS/2, E_C and Phi_ext/Phi_0 printed beside their elements; beside it (below it under
  //      CIRCUIT_WIDE px) the phasor diagram of the pair in the complex plane, in units of E_JS on a frame fixed at
  //      +-PHASOR_SPAN: E_J,1 e^{ix} from the origin, E_J,2 e^{-ix} from its tip, their sum Z from the origin
  //      (heavier), the ellipse its tip traces as the flux runs from -Phi_0 to Phi_0 (dotted), the angle phi_d = arg Z
  //      as a small arc, and under it |Z| = E_J(Phi_ext) and phi_d printed.
  //   2. The potential and the levels at the chosen flux: -E_J(Phi_ext) cos phi on -pi..pi, shaded below, the three
  //      levels as dashed lines and the real states drawn about them as E_k + A psi_k(phi), lightly filled between
  //      curve and level; a column at the right names each level with its marker (pushed apart where two levels
  //      meet, as E_1 and E_2 do at d = 0 and half a flux quantum, each then with a leader to its line). Its frame
  //      and the amplitude A come from the model's sweep: they change with E_JS, d and E_C, never with the flux.
  //   3.-5. The three plots against flux (the Josephson energy, the transitions, the slope of f_01) on fixed frames.
  // Colors keep one meaning across the panels: plot-tertiary the flux (the loop arrow, the dotted marker at the
  // chosen flux with its triangle above each frame); the text color the SQUID as one junction (Z, the potential,
  // E_J(Phi_ext)/E_JS); plot-secondary junction 1 and its arrow, and level 0; plot-bound junction 2 and its arrow
  // (dashed), and the floor |d|; plot-primary level 1, f_01 and its slope (square markers); plot-accent level 2 and
  // f_02 (triangle markers, the state psi_2 dashed); plot-reference the transmon form (dashed) and the ellipse
  // (dotted). Every pair is also told apart by dash, width or marker, so the print theme (black only) reads; the
  // curves of the transitions plot also carry their names inside the frame.
  //
  // In the plots against flux the title stands above the SVG, the tick labels and axis titles in the margins, and
  // the legend under it as one row of short entries that wraps rather than overlap; under the legend, on its own
  // line, "above the frame" or "below the frame" when a drawn sample of that plot lies beyond the top or the bottom
  // edge (the model's flags). Fixed frames: the domains and ticks never change with a control; every series is
  // clipped at the frame. At the chosen flux each plot draws its dotted marker and a marker on each curve there. The
  // plots stand two to a row from a 640 px plot area, one below it; the circuit always spans the row.
  //
  // The controls: the SDK's sliders of the total Josephson energy, the asymmetry and the charging energy, the flux
  // knob built here (so that a negative flux prints with U+2212), the button "Sweep the flux" (it moves the flux
  // over the knob's range and back, SWEEP_MS for the round trip, and reads "Stop the sweep" while it runs), the
  // presets and Defaults. A press or a drag on any plot against flux sets the flux there, on the knob's grid. The
  // sweep stops on any other change of a control, on a press on a plot and on destroy. The model keeps its sweep
  // while only the flux moves; the view redraws the panels from it.

  const MIN_TEXT = 12;                                // px: the smallest plot text
  const FONT = MIN_TEXT;                              // px
  const ASCENT = 0.78 * FONT, DESCENT = 0.24 * FONT;  // the text box around a baseline
  const SUB = 3;                                      // px a subscript is lowered
  const SPACE_DX = 0.28 * 12;                         // px: the advance of a space at the plot text size
  const SUP = 5;                                      // px a superscript is raised
  const MARGIN = Object.freeze({ left: 56, right: 12, top: 10, bottom: 47 });
  const POTENTIAL_MARGIN = Object.freeze({ left: 56, right: 38, top: 10, bottom: 47 });   // the right column names the levels
  const X_TICK_DY = 20;                               // px from the frame's bottom to the baseline of an x tick label
  const X_TITLE_DY = 39;                              // px from the frame's bottom to the baseline of the x title
  const TICK_GAP = 6;                                 // px between a y tick label and the frame
  const Y_TITLE_X = 13;                               // px: the center line of the rotated y title
  const GAP = 3;                                      // px between a curve label and any curve or label
  const STYLE = Object.freeze({ solid: null, dashed: '6 4', dotted: '2 3', level: '5 4', wave: '6 3', junction2: '5 3' });
  const WIDTH = Object.freeze({ curve: 2, thin: 1.5, dotted: 1.5, level: 1.25, wave: 2, potential: 2, arrow: 2, sum: 3, wire: 1.5, plate: 2.5 });
  const LEVEL_DASH_OFFSET = 4.5;                      // px: level 2's dashes fall in level 1's gaps where the two meet
  const FILL = 0.13, SHADE = 0.1;                     // fill opacities: under each state, below the potential
  // The three levels: color, marker and the dash of the state, the same in the potential panel, its legend and the
  // markers of the transitions and slope plots (f_01 with level 1, f_02 with level 2)
  const LEVELS = Object.freeze([
    Object.freeze({ k: 0, role: 'secondary', shape: 'circle', dash: null }),
    Object.freeze({ k: 1, role: 'primary', shape: 'square', dash: null }),
    Object.freeze({ k: 2, role: 'accent', shape: 'triangle', dash: STYLE.wave })
  ]);
  const LABEL_GAP = 13;                               // px between two level names in the right column
  const SWEEP_MS = 12000;                             // ms: the sweep's round trip over the knob's range
  const CELL_GAP = 16;
  const NARROW = 640;                                 // px: below this plot area, one plot per row
  const WIDE = '(min-width: 720px)';                  // the readouts in two columns from this viewport, one below
  const SVG_NS = 'http://www.w3.org/2000/svg';
  const MINUS = '−';

  const HEADER_TITLE = 'The Hamiltonian the lab diagonalizes';
  const HEADER_ROWS = Object.freeze([
    Object.freeze(['Hamiltonian', '\\hat H=4E_C\\hat n^2-E_J(\\Phi_{\\mathrm{ext}})\\cos\\hat\\varphi']),
    Object.freeze(['Josephson energy of the SQUID', 'E_J(\\Phi_{\\mathrm{ext}})=E_{J\\Sigma}\\sqrt{\\cos^2x+d^2\\sin^2x}']),
    Object.freeze(['Half the loop phase', 'x=\\pi\\Phi_{\\mathrm{ext}}/\\Phi_0'])
  ]);

  // Conservative advances in em for the plot text (system sans fonts at 12 px), used to place labels
  const ADVANCE = (() => {
    const a = { ' ': 0.3, '.': 0.32, ',': 0.32, '|': 0.32, '/': 0.42, '(': 0.4, ')': 0.4, '+': 0.68, '-': 0.42,
      '−': 0.68, '=': 0.68, '½': 0.92, 'Φ': 0.8, 'Σ': 0.74, '∂': 0.62, 'φ': 0.72, 'π': 0.7, 'ψ': 0.74,
      i: 0.28, j: 0.28, l: 0.28, f: 0.4, r: 0.42, t: 0.42, m: 0.92, w: 0.86 };
    for (const c of '0123456789') a[c] = 0.66;
    return a;
  })();
  const advance = c => (ADVANCE[c] !== undefined ? ADVANCE[c] : c >= 'A' && c <= 'Z' ? 0.74 : 0.62);

  // Text with subscripts and superscripts: "E_{J}/E_{C}" is E with the subscript J, a slash, E with the subscript C;
  // "e^{ix}" is e with the superscript ix
  function runs(s) {
    const out = [], re = /([_^])\{([^}]*)\}/g;
    let last = 0, m;
    while ((m = re.exec(s))) {
      if (m.index > last) out.push({ text: s.slice(last, m.index), sub: false, sup: false });
      out.push({ text: m[2], sub: m[1] === '_', sup: m[1] === '^' });
      last = re.lastIndex;
    }
    if (last < s.length) out.push({ text: s.slice(last), sub: false, sup: false });
    return out;
  }
  const plain = s => runs(s).map(r => r.text).join('');
  const hasSub = s => runs(s).some(r => r.sub);
  // The height of a text box: ASCENT above the baseline, and below it the lowest of a descender (DESCENT) and a
  // subscript (SUB, plus DESCENT where the subscript has a descender); "f_{01}" has no descender and drops SUB
  const DESCENDS = /[gjpqy(),;|\/ΦΣ∂]/;
  const textHeight = s => ASCENT + Math.max(0, ...runs(s).map(r => (r.sub ? SUB : 0) + (DESCENDS.test(r.text) ? DESCENT : 0)));
  const textWidth = (s, px = FONT) => [...plain(s)].reduce((w, c) => w + advance(c) * px, 0);
  const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
  function svgText(s) {
    let shift = 0, out = '';
    for (const r of runs(s)) {
      const target = r.sub ? SUB : r.sup ? -SUP : 0, dy = target - shift;
      shift = target;
      // a space that opens a shifted run becomes an offset of one space, which no renderer can drop
      const lead = dy && r.text[0] === ' ', text = lead ? r.text.slice(1) : r.text;
      out += dy ? `<tspan dy="${dy}"${lead ? ` dx="${SPACE_DX}"` : ''}>${esc(text)}</tspan>` : esc(text);
    }
    return out;
  }
  const r2 = v => String(Math.round(v * 100) / 100 + 0);
  const colorOf = role => (role === 'text' ? 'var(--text)' : `var(--plot-${role})`);
  // A string with inline TeX between dollars: the TeX rendered, the rest escaped
  const withTex = (s, tex) => String(s).split(/(\$[^$]+\$)/).map(part => (/^\$[^$]+\$$/.test(part) ? tex(part.slice(1, -1)) : esc(part))).join('');

  // Tick numerals from the tick values: "0" for zero, U+2212 for negatives; on the flux axis half a flux quantum
  // as the fraction sign, on the y axes decimals
  function tickText(v, halves = false) {
    if (v === 0) return '0';
    const a = Math.abs(v), s = halves && a === 0.5 ? '½' : String(Number(a.toPrecision(12)));
    return v < 0 ? MINUS + s : s;
  }

  // The three plots: frames, ticks, axis titles, the frame height as a fraction of the frame width, where the y
  // title is centered, and the lines under the legend kept for the clipping messages the plot can show (with these
  // frames only f_02 leaves the transitions frame, above it, and the slope leaves its frame on both sides)
  function plotSpecs(model) {
    const F = model.FRAMES, fluxTicks = [-1, -0.5, 0, 0.5, 1].map(v => [v, tickText(v, true)]), xTitle = 'external flux Φ_{ext}/Φ_{0}';
    return Object.freeze([
      { id: 'ej', frame: F.ej, xTicks: fluxTicks, yTicks: [0, 0.25, 0.5, 0.75, 1].map(v => [v, tickText(v)]),
        xTitle, yTitle: 'E_{J}/E_{JΣ}', yTitleAt: 0.525, ratio: 0.6, minH: 180, maxH: 240, notes: 0 },
      { id: 'transitions', frame: F.transitions, xTicks: fluxTicks, yTicks: [0, 10, 20, 30].map(v => [v, tickText(v)]),
        xTitle, yTitle: 'f_{01}, f_{02} (GHz)', yTitleAt: 15, ratio: 0.6, minH: 180, maxH: 240, notes: 1 },
      { id: 'slope', frame: F.slope, xTicks: fluxTicks, yTicks: [-40, -20, 0, 20, 40].map(v => [v, tickText(v)]),
        xTitle, yTitle: '∂f_{01}/∂Φ_{ext} (GHz/Φ_{0})', yTitleAt: 0, ratio: 0.6, minH: 180, maxH: 240, notes: 2 }
    ].map(Object.freeze));
  }

  // The frame of a plot at the width w: margins, frame size and the data transforms
  function frameAt(spec, width) {
    const M = spec.margin || MARGIN, w = Math.max(1, Math.round(width));
    const fw = Math.max(40, w - M.left - M.right);
    const fh = Math.round(Math.min(spec.maxH, Math.max(spec.minH, fw * spec.ratio)));
    const left = M.left, top = M.top, right = left + fw, bottom = top + fh;
    const [x0, x1] = spec.frame.x, [y0, y1] = spec.frame.y;
    return {
      width: w, height: bottom + M.bottom, left, top, right, bottom, fw, fh,
      X: x => left + fw * (x - x0) / (x1 - x0), Y: y => bottom - fh * (y - y0) / (y1 - y0)
    };
  }

  // A polyline in SVG units, or null where a sample is missing or not finite (a break)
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
    for (const [v, text] of spec.xTicks) {
      const x = f.X(v);
      s += `<path d="M${r2(x)} ${f.top}V${f.bottom}" class="plot-grid" fill="none"/>`;
      s += `<text x="${r2(x)}" y="${f.bottom + X_TICK_DY}" text-anchor="middle" font-size="${FONT}" data-tick="x">${esc(text)}</text>`;
    }
    for (const [v, text] of spec.yTicks) {
      const y = f.Y(v);
      s += `<path d="M${f.left} ${r2(y)}H${f.right}" class="plot-grid" fill="none"/>`;
      s += `<text x="${f.left - TICK_GAP}" y="${r2(y + 4)}" text-anchor="end" font-size="${FONT}" data-tick="y">${esc(text)}</text>`;
    }
    s += `<path d="M${f.left} ${f.top}V${f.bottom}H${f.right}V${f.top}H${f.left}" fill="none"/>`;
    s += `<text x="${r2(f.left + f.fw / 2)}" y="${f.bottom + X_TITLE_DY}" text-anchor="middle" font-size="${FONT}" data-axis="x">${svgText(spec.xTitle)}</text>`;
    s += `<text x="0" y="0" text-anchor="middle" font-size="${FONT}" data-axis="y" transform="translate(${Y_TITLE_X} ${r2(f.Y(spec.yTitleAt))}) rotate(-90)">${svgText(spec.yTitle)}</text>`;
    return s + '</g>';
  }
  function seriesMarkup(s, svgPoints) {
    const dash = s.dash ? ` stroke-dasharray="${s.dash}"` : '';
    return `<g class="plot-series" data-series="${s.id}" data-role="${s.role}" stroke="${colorOf(s.role)}" stroke-width="${s.width}" fill="none"${dash}><path d="${pathData(svgPoints)}"/></g>`;
  }
  // A marker shape centered at (x, y) of size r: a circle, a square or a triangle pointing up
  function shapePath(shape, x, y, r) {
    if (shape === 'circle') return `M${r2(x - r)} ${r2(y)}A${r} ${r} 0 1 0 ${r2(x + r)} ${r2(y)}A${r} ${r} 0 1 0 ${r2(x - r)} ${r2(y)}Z`;
    if (shape === 'square') { const h = 0.86 * r; return `M${r2(x - h)} ${r2(y - h)}H${r2(x + h)}V${r2(y + h)}H${r2(x - h)}Z`; }
    return `M${r2(x)} ${r2(y - 1.15 * r)}L${r2(x + r)} ${r2(y + 0.7 * r)}H${r2(x - r)}Z`;
  }

  // ---------------------------------------------------------------------------
  // Curve labels: a box beside its curve, inside the frame, clear of every drawn curve and of the other labels
  // (the placer of the Cooper pair box lab)
  // ---------------------------------------------------------------------------

  // A drawn curve prepared for range queries: its finite points in order (every series here is sampled on an
  // increasing grid, so x never decreases along it, which is checked), and whether each point joins the next
  function prepare(points) {
    const xs = [], ys = [], joins = [];
    for (let i = 0; i < points.length; i++) {
      const p = points[i];
      if (!p) continue;
      xs.push(p[0]); ys.push(p[1]); joins.push(Boolean(points[i + 1]));
    }
    let sorted = true;
    for (let i = 1; i < xs.length && sorted; i++) sorted = xs[i] >= xs[i - 1];
    return { xs, ys, joins, sorted };
  }
  // The exact vertical range of a prepared curve over [xa, xb], or null where it has no point there
  function rangeY(c, xa, xb) {
    const { xs, ys, joins, sorted } = c, n = xs.length;
    let lo = 0, hi = n;
    if (sorted) while (lo < hi) { const m = (lo + hi) >> 1; if (xs[m] < xa) lo = m + 1; else hi = m; }
    let min = Infinity, max = -Infinity;
    const take = y => { if (y < min) min = y; if (y > max) max = y; };
    for (let i = sorted ? Math.max(0, lo - 1) : 0; i < n; i++) {
      if (sorted && xs[i] > xb) break;
      if (xs[i] >= xa && xs[i] <= xb) take(ys[i]);
      if (!joins[i] || i + 1 >= n) continue;
      let ax = xs[i], ay = ys[i], bx = xs[i + 1], by = ys[i + 1];
      if (ax > bx) { const tx = ax, ty = ay; ax = bx; ay = by; bx = tx; by = ty; }
      if (bx < xa || ax > xb) continue;
      if (bx === ax) { take(ay); take(by); continue; }
      const slope = (by - ay) / (bx - ax);
      take(ay + slope * (Math.max(ax, xa) - ax)); take(ay + slope * (Math.min(bx, xb) - ax));
    }
    return min === Infinity ? null : [min, max];
  }
  // The horizontal extent of a polyline per pixel row: for the rows [c, c + 1) from 0 to H - 1, the smallest and
  // largest x of the polyline there; a query over [a, b] reads the rows floor(a) to floor(b), a range that holds
  // the exact one. It places a label beside a steep curve; the clearance is then checked exactly.
  function rows(points, H) {
    const size = Math.max(1, H);
    const min = new Float64Array(size).fill(Infinity), max = new Float64Array(size).fill(-Infinity);
    const put = (c, v) => { if (c >= 0 && c < size) { if (v < min[c]) min[c] = v; if (v > max[c]) max[c] = v; } };
    for (let i = 0; i < points.length; i++) {
      const p = points[i];
      if (!p) continue;
      put(Math.floor(p[1]), p[0]);
      const q = points[i + 1];
      if (!q) continue;
      let a0 = p[1], b0 = p[0], a1 = q[1], b1 = q[0];
      if (a0 > a1) { const ta = a0, tb = b0; a0 = a1; b0 = b1; a1 = ta; b1 = tb; }
      const c0 = Math.max(Math.floor(a0), 0), c1 = Math.min(Math.floor(a1), size - 1);
      if (a1 === a0) { if (c0 <= c1) { put(c0, b0); put(c0, b1); } continue; }
      const slope = (b1 - b0) / (a1 - a0);
      for (let c = c0; c <= c1; c++) { put(c, b0 + slope * (Math.max(a0, c) - a0)); put(c, b0 + slope * (Math.min(a1, c + 1) - a0)); }
    }
    return (a, b) => {
      let lo = Infinity, hi = -Infinity;
      for (let i = Math.max(0, Math.floor(a)); i <= Math.min(size - 1, Math.floor(b)); i++) { if (min[i] < lo) lo = min[i]; if (max[i] > hi) hi = max[i]; }
      return lo === Infinity ? null : [lo, hi];
    };
  }
  // The clearance between a box and a curve: 0 when the curve's range over the box's span widened by GAP meets
  // the box, else the vertical distance between them; a clearance of GAP or more keeps the curve out of the box
  // widened by GAP on every side
  function clearance(box, c) {
    const r = rangeY(c, box.x0 - GAP, box.x1 + GAP);
    if (!r) return Infinity;
    if (r[1] <= box.y0) return box.y0 - r[1];
    if (r[0] >= box.y1) return r[0] - box.y1;
    return 0;
  }
  const boxesApart = (a, b) => a.x1 + GAP <= b.x0 || b.x1 + GAP <= a.x0 || a.y1 + GAP <= b.y0 || b.y1 + GAP <= a.y0;

  // The quantity a series carries: the first transition (with its form) or the second; none for the marker. A
  // label belongs to the curves of its quantity.
  const indexOf = id => (id === 'f02' ? 'f02' : id === 'f01' || id === 'form' ? 'f01' : null);
  const DISTINCT = 3;   // px by which the ink of a label stands nearer its own curve than any curve of another quantity
  const INK = 0.72 * FONT;  // px the figures of a label stand above the baseline
  const SIDE = 0.17 * FONT; // px between the estimated advance and the ink on each side of a centered label
  // The least distance from a box to a curve (each segment within R of the box sampled every 0.5 px); R where no
  // part comes nearer
  function gapTo(box, c, R = 12) {
    const { xs, ys, joins, sorted } = c, n = xs.length;
    let lo = 0, d = R;
    if (sorted) { let hi = n; while (lo < hi) { const m = (lo + hi) >> 1; if (xs[m] < box.x0 - R) lo = m + 1; else hi = m; } lo = Math.max(0, lo - 1); }
    const at = (x, y) => Math.hypot(Math.max(box.x0 - x, 0, x - box.x1), Math.max(box.y0 - y, 0, y - box.y1));
    for (let i = lo; i < n; i++) {
      if (sorted && xs[i] > box.x1 + R) break;
      d = Math.min(d, at(xs[i], ys[i]));
      if (!joins[i] || i + 1 >= n) continue;
      const steps = Math.max(1, Math.ceil(Math.hypot(xs[i + 1] - xs[i], ys[i + 1] - ys[i]) / 0.5));
      for (let j = 1; j < steps; j++) d = Math.min(d, at(xs[i] + (xs[i + 1] - xs[i]) * j / steps, ys[i] + (ys[i + 1] - ys[i]) * j / steps));
    }
    return d;
  }
  // px: two labeled curves never farther apart than this leave no room for a label between them (a label is 12.4 px
  // tall), so they carry one joint label rather than a label that stands nearer the other curve
  const COINCIDE = 7;

  // labels: [{id, text, role, series}], curves: [{id, points}] in SVG points. Labeled curves that never part by more
  // than COINCIDE inside the frame carry one joint label. A label is clear when every drawn curve keeps GAP from its
  // box and every curve of another quantity stands DISTINCT farther from it than its own curve, so that the label
  // names the curve beside it. The first clear place found: scanning from the right end of the frame to the left,
  // above the target, then below it; then, for a steep curve, scanning the frame height from the top, to the right
  // of the target, then to its left. Where curves crowd and no clear place exists, the label stands on its own
  // curve, which it interrupts (a knockout of the panel color under the text), at the first place where every curve
  // of another quantity and the marker keep GAP from its box; else, of the places above, the one apart from the
  // other labels and farthest from the curves.
  function placeLabels(labels, curves, f) {
    const placed = [], prepared = new Map(curves.map(c => [c.id, prepare(c.points)])), all = [...prepared.values()];
    const pointsOf = id => curves.find(c => c.id === id).points;
    const inFrame = y => y >= f.top && y <= f.bottom, pin = y => Math.min(Math.max(y, f.top), f.bottom);
    const groups = [];
    for (const L of labels) {
      if (!prepared.get(L.series).ys.some(inFrame)) continue;
      const a = pointsOf(L.series);
      const joint = groups.find(G => {
        const b = pointsOf(G[0].series);
        if (b.length !== a.length) return false;
        let shared = 0;
        for (let i = 0; i < a.length; i++) {
          const p = a[i], q = b[i];
          if (!p || !q || (!inFrame(p[1]) && !inFrame(q[1]))) continue;
          if (Math.abs(p[0] - q[0]) > 1e-9 || Math.abs(pin(p[1]) - pin(q[1])) > COINCIDE) return false;
          shared++;
        }
        return shared > 0;
      });
      if (joint) joint.push(L); else groups.push([L]);
    }
    for (const G of groups) {
      const L = G[0], text = G.map(M => M.text).join(', '), own = new Set(G.map(M => indexOf(M.series)));
      const target = prepared.get(L.series), points = pointsOf(L.series);
      const mine = G.map(M => prepared.get(M.series));
      const foreign = curves.filter(c => indexOf(c.id) !== null && !own.has(indexOf(c.id))).map(c => prepared.get(c.id));
      const others = curves.filter(c => !own.has(indexOf(c.id))).map(c => prepared.get(c.id));
      const w = textWidth(text), h = textHeight(text);
      const fits = box => box.x0 >= f.left + 1 && box.x1 <= f.right - 1 && box.y0 >= f.top + 1 && box.y1 <= f.bottom - 1;
      const nearest = (box, list) => { let d = Infinity; for (const c of list) { d = Math.min(d, clearance(box, c)); if (d === 0) break; } return d; };
      // the ink of the label, centered on its box: figures stand INK above the baseline, a subscript drops SUB below
      // it, and the ink is SIDE narrower on each side than the estimated advance
      const inkOf = box => ({ x0: box.x0 + SIDE, x1: box.x1 - SIDE, y0: box.y0 + ASCENT - INK, y1: box.y0 + ASCENT + (hasSub(text) ? SUB : 0) });
      const gap = (box, list) => (list.length ? Math.min(...list.map(c => gapTo(inkOf(box), c))) : 12);
      let chosen = null, mode = null, best = null;
      const tried = [];
      const consider = box => {
        if (!fits(box)) return false;
        tried.push(box);
        const apart = placed.every(p => boxesApart(box, p.box));
        const clear = nearest(box, all);
        if (apart && clear >= GAP && gap(box, foreign) >= gap(box, mine) + DISTINCT) { chosen = box; mode = 'clear'; return true; }
        const score = (apart ? 0 : -50) + Math.min(clear, GAP);
        if (!best || score > best.score) best = { box, score };
        return false;
      };
      for (let x1 = f.right - GAP; x1 - w >= f.left + GAP && !chosen; x1 -= 2) {
        const x0 = x1 - w, r = rangeY(target, x0 - GAP, x1 + GAP);
        if (!r) continue;
        if (consider({ x0, x1, y0: r[0] - GAP - h, y1: r[0] - GAP })) break;
        if (consider({ x0, x1, y0: r[1] + GAP, y1: r[1] + GAP + h })) break;
      }
      const across = rows(points, f.height);
      if (!chosen) {
        for (let y0 = f.top + 1; y0 + h <= f.bottom - 1; y0 += 2) {
          const r = across(y0 - GAP, y0 + h + GAP);
          if (!r) continue;
          if (consider({ x0: r[1] + GAP, x1: r[1] + GAP + w, y0, y1: y0 + h })) break;
          if (consider({ x0: r[0] - GAP - w, x1: r[0] - GAP, y0, y1: y0 + h })) break;
        }
      }
      // on its own curve: first with every other curve GAP from the box, then with 1 px, so that the knockout never
      // hides another curve
      for (const keep of [GAP, 1]) {
        if (chosen) break;
        const onOwn = box => {
          if (!fits(box) || !placed.every(p => boxesApart(box, p.box)) || nearest(box, others) < keep) return false;
          chosen = box; mode = 'on';
          return true;
        };
        for (let y0 = f.top + 1; y0 + h <= f.bottom - 1 && !chosen; y0 += 1) {
          const r = across(y0, y0 + h);
          if (r && r[1] - r[0] <= w) onOwn({ x0: (r[0] + r[1] - w) / 2, x1: (r[0] + r[1] + w) / 2, y0, y1: y0 + h });
        }
        for (let x1 = f.right - 1; x1 - w >= f.left + 1 && !chosen; x1 -= 1) {
          const r = rangeY(target, x1 - w, x1);
          if (r && r[1] - r[0] <= h) onOwn({ x0: x1 - w, x1, y0: (r[0] + r[1] - h) / 2, y1: (r[0] + r[1] + h) / 2 });
        }
      }
      if (!chosen) {
        // no clear place and none on its own curve: of the places tried, the one apart from the other labels, clear of
        // the curves and nearest its own curve against the others
        best = null;
        for (const box of tried) {
          const apart = placed.every(p => boxesApart(box, p.box));
          const score = (apart ? 0 : -50) + Math.min(nearest(box, all), GAP) + Math.max(-2 * GAP, Math.min(2 * GAP, gap(box, foreign) - gap(box, mine)));
          if (!best || score > best.score) best = { box, score };
        }
      }
      const box = chosen || (best && best.box);
      if (!box) continue;
      placed.push({ id: L.id, ids: G.map(M => M.id), text, role: L.role, box, clear: mode === 'clear', on: mode === 'on', baseline: box.y0 + ASCENT });
    }
    return placed;
  }
  function labelsMarkup(placed) {
    return '<g class="plot-annotation plot-curve-labels">' + placed.map(p =>
      (p.on ? `<rect x="${r2(p.box.x0)}" y="${r2(p.box.y0)}" width="${r2(p.box.x1 - p.box.x0)}" height="${r2(p.box.y1 - p.box.y0)}" fill="var(--panel)" stroke="none" data-knockout="${p.id}"/>` : '') +
      `<text x="${r2((p.box.x0 + p.box.x1) / 2)}" y="${r2(p.baseline)}" text-anchor="middle" font-size="${FONT}" fill="${colorOf(p.role)}" stroke="var(--panel)" stroke-width="3" stroke-linejoin="round" paint-order="stroke" data-label="${p.id}">${svgText(p.text)}</text>`).join('') + '</g>';
  }

  // ---------------------------------------------------------------------------
  // The series of each plot against flux, in drawing order (the marker first, the dotted lines next, the solid curves
  // over them, and the transmon form, thin and dashed, on top of f_01 so that it shows where the two nearly agree), the
  // markers at the chosen flux, the curve labels and the legends
  // ---------------------------------------------------------------------------

  // Legend entries: [text with inline TeX, role, dash, width, marker triangle, marker shape]
  const LEGENDS = Object.freeze({
    ej: Object.freeze([
      Object.freeze(['$E_J(\\Phi_{\\mathrm{ext}})/E_{J\\Sigma}$', 'text', STYLE.solid, WIDTH.curve, false, 'circle']),
      Object.freeze(['floor $\\lvert d\\rvert$', 'bound', STYLE.dotted, WIDTH.dotted]),
      Object.freeze(['chosen flux', 'tertiary', STYLE.dotted, WIDTH.dotted, true])]),
    transitions: Object.freeze([
      Object.freeze(['$f_{01}$', 'primary', STYLE.solid, WIDTH.curve, false, 'square']),
      Object.freeze(['$f_{02}$', 'accent', STYLE.solid, WIDTH.thin, false, 'triangle']),
      Object.freeze(['form', 'reference', STYLE.dashed, WIDTH.thin])]),
    slope: Object.freeze([
      Object.freeze(['$\\partial f_{01}/\\partial\\Phi_{\\mathrm{ext}}$', 'primary', STYLE.solid, WIDTH.curve, false, 'square']),
      Object.freeze(['chosen flux', 'tertiary', STYLE.dotted, WIDTH.dotted, true])]),
    potential: Object.freeze([
      Object.freeze(['$U(\\varphi)$', 'text', STYLE.solid, WIDTH.potential]),
      ...LEVELS.map(L => Object.freeze([`$E_${L.k}$ and $\\psi_${L.k}$`, L.role, L.dash, WIDTH.wave, false, L.shape]))]),
    circuit: Object.freeze([
      Object.freeze(['junction 1, $E_{J,1}e^{ix}$', 'secondary', STYLE.solid, WIDTH.arrow]),
      Object.freeze(['junction 2, $E_{J,2}e^{-ix}$', 'bound', STYLE.junction2, WIDTH.arrow]),
      Object.freeze(['$Z$, of length $E_J(\\Phi_{\\mathrm{ext}})$', 'text', STYLE.solid, WIDTH.sum]),
      Object.freeze(['tip of $Z$ from $-\\Phi_0$ to $\\Phi_0$', 'reference', STYLE.dotted, WIDTH.dotted])])
  });

  function seriesOf(id, w, s, model) {
    const F = model.FRAMES[id], line = (sid, role, dash, width, points) => ({ id: sid, role, dash, width, points });
    const marker = line('marker', 'tertiary', STYLE.dotted, WIDTH.dotted, [[s.flux, F.y[0]], [s.flux, F.y[1]]]);
    const v = s.values, at = (shape, role, y) => ({ shape, role, x: s.flux, y });
    if (id === 'ej') return {
      series: [marker, line('floor', 'bound', STYLE.dotted, WIDTH.dotted, w.floor), line('ej', 'text', STYLE.solid, WIDTH.curve, w.ej)],
      labels: [], points: [at('circle', 'text', v.EJ / s.EJS)]
    };
    if (id === 'transitions') return {
      series: [marker, line('f02', 'accent', STYLE.solid, WIDTH.thin, w.f02), line('f01', 'primary', STYLE.solid, WIDTH.curve, w.f01),
        line('form', 'reference', STYLE.dashed, WIDTH.thin, w.form)],
      labels: [{ id: 'f01', text: 'f_{01}', role: 'primary', series: 'f01' }, { id: 'f02', text: 'f_{02}', role: 'accent', series: 'f02' }],
      points: [at('triangle', 'accent', v.f02), at('square', 'primary', v.f01)]
    };
    return { series: [marker, line('slope', 'primary', STYLE.solid, WIDTH.curve, w.slope)], labels: [], points: [at('square', 'primary', v.slope)] };
  }

  // The full SVG of one plot against flux at the width w
  function plotMarkup(spec, width, drawn, uid) {
    const f = frameAt(spec, width), svgPoints = new Map(drawn.series.map(s => [s.id, toSvg(s.points, f)]));
    const body = drawn.series.map(s => seriesMarkup(s, svgPoints.get(s.id))).join('');
    const curves = drawn.series.map(s => ({ id: s.id, points: svgPoints.get(s.id).map(p => (p && p[1] >= f.top - 1e6 && p[1] <= f.bottom + 1e6 ? p : null)) }));
    // the labels are placed from the curves alone, never from the marker, so that they stay put while only the flux
    // moves; drawn after the marker, with their halo, they stay legible where the marker passes under them
    const placed = placeLabels(drawn.labels, curves.filter(c => c.id !== 'marker'), f), marker = drawn.series.find(s => s.id === 'marker');
    const clip = `${uid}-clip`;
    const svg = `<svg xmlns="${SVG_NS}" viewBox="0 0 ${f.width} ${f.height}" width="100%" role="img" aria-label="${esc(spec.title || spec.id)}" data-output="${spec.id}" style="touch-action:pan-y;cursor:crosshair">` +
      `<defs><clipPath id="${clip}"><rect x="${f.left}" y="${f.top}" width="${f.fw}" height="${f.fh}"/></clipPath></defs>` +
      axesMarkup(spec, f) + `<g clip-path="url(#${clip})">${body}</g>` + (marker ? markerCap(f.X(marker.points[0][0]), f) : '') +
      pointsMarkup(drawn.points || [], f) + labelsMarkup(placed) + '</svg>';
    return { svg, frame: f, labels: placed };
  }

  // The chosen flux also as a filled triangle in the top margin, pointing at the frame, outside the clip: it stays
  // visible where the dotted marker lies on the frame's edge or on a grid line, and in print
  function markerCap(x, f) {
    return `<g class="plot-annotation plot-marker-cap" fill="var(--plot-tertiary)" stroke="none"><path d="M${r2(x - 4)} ${f.top - 8}H${r2(x + 4)}L${r2(x)} ${f.top - 1}Z"/></g>`;
  }
  // A marker on each curve at the chosen flux, in the curve's color, with a ring of the panel color; none where the
  // curve lies beyond the frame there
  function pointsMarkup(points, f) {
    let out = '';
    for (const p of points) {
      const x = f.X(p.x), y = f.Y(p.y);
      if (!Number.isFinite(y) || y < f.top - 0.5 || y > f.bottom + 0.5) continue;
      out += `<path data-point="${p.shape}" d="${shapePath(p.shape, x, y, 4.5)}" fill="${colorOf(p.role)}" stroke="var(--panel)" stroke-width="1.25"/>`;
    }
    return `<g class="plot-annotation plot-marker-points">${out}</g>`;
  }

  // A legend sample: the line with its dash and width, the triangle of the marker or the marker shape
  function legendSample(role, dash, width, cap, shape) {
    const color = colorOf(role);
    return `<path d="M1 ${cap ? 7 : 5}H25" stroke="${color}" stroke-width="${width}" fill="none"${dash ? ` stroke-dasharray="${dash}"` : ''}/>` +
      (cap ? `<path d="M9 0H17L13 4Z" fill="${color}" stroke="none"/>` : '') +
      (shape ? `<path d="${shapePath(shape, 13, 5, 3.6)}" fill="${color}" stroke="var(--panel)" stroke-width="1"/>` : '');
  }
  function legendMarkup(entries, tex) {
    return entries.map(([label, role, dash, width, cap, shape]) =>
      `<span class="legend-item"><svg xmlns="${SVG_NS}" width="26" height="10" viewBox="0 0 26 10" style="width:26px;height:10px;flex:0 0 26px;display:inline-block;overflow:visible" aria-hidden="true" focusable="false">${legendSample(role, dash, width, cap, shape)}</svg><span>${withTex(label, tex)}</span></span>`).join('');
  }

  // ---------------------------------------------------------------------------
  // The potential and the levels at the chosen flux
  // ---------------------------------------------------------------------------

  const PHASE_TICKS = Object.freeze([[-Math.PI, '−π'], [-Math.PI / 2, '−π/2'], [0, '0'], [Math.PI / 2, 'π/2'], [Math.PI, 'π']].map(Object.freeze));
  // px: the widest energy tick label the left margin holds beside the rotated y title
  const TICK_ROOM = MARGIN.left - TICK_GAP - (Y_TITLE_X + DESCENT + SUB) - 2;
  // Energy ticks on the frame of the potential: the step 1, 2 or 5 times a power of ten, the smallest that gives at
  // most seven intervals and labels that fit the margin
  function energyTicks(lo, hi) {
    const raw = (hi - lo) / 7;
    let mag = 10 ** Math.floor(Math.log10(raw));
    for (let guard = 0; guard < 12; guard++, mag *= 10) {
      for (const m of [1, 2, 5]) {
        const step = m * mag;
        if (step < raw * (1 - 1e-12)) continue;
        const out = [];
        for (let k = Math.ceil(lo / step - 1e-9); k * step <= hi + 1e-9 * step; k++) out.push(Number((k * step).toPrecision(12)) + 0);
        if (out.every(v => textWidth(tickText(v)) <= TICK_ROOM)) return out;
      }
    }
    return [];
  }
  // The spec of the potential plot on the frame of a sweep
  function potentialSpec(frame, title) {
    return Object.freeze({
      id: 'potential', title, frame, margin: POTENTIAL_MARGIN, xTicks: PHASE_TICKS,
      yTicks: Object.freeze(energyTicks(frame.y[0], frame.y[1]).map(v => Object.freeze([v, tickText(v)]))),
      xTitle: 'phase φ (rad)', yTitle: 'U/h, E_{k}/h (GHz)', yTitleAt: (frame.y[0] + frame.y[1]) / 2, ratio: 0.72, minH: 210, maxH: 290, notes: 1
    });
  }
  // The names of the levels in the right column, at their levels' heights, pushed apart to LABEL_GAP and kept inside
  // the frame; where two levels meet, the lower one's name goes below and the upper one's above
  function levelColumn(ys, f) {
    const items = ys.map((want, k) => ({ k, want })).sort((a, b) => b.want - a.want || a.k - b.k);
    const lo = f.top + 6, hi = f.bottom - 4;
    for (const it of items) it.y = Math.min(hi, Math.max(lo, it.want));
    for (let pass = 0; pass < 40; pass++) {
      let moved = false;
      for (let i = 1; i < items.length; i++) {
        const a = items[i - 1], b = items[i];
        if (a.y - b.y < LABEL_GAP - 1e-9) { const m = (a.y + b.y) / 2; a.y = m + LABEL_GAP / 2; b.y = m - LABEL_GAP / 2; moved = true; }
      }
      for (const it of items) it.y = Math.min(hi, Math.max(lo, it.y));
      if (!moved) break;
    }
    return items.sort((a, b) => a.k - b.k);
  }
  // The full SVG of the potential plot: the potential shaded below, each state drawn about its level as
  // E_k + A psi_k(phi) and filled lightly between curve and level, the three levels dashed over them, and the column
  // of names
  function potentialMarkup(spec, width, pot, uid) {
    const f = frameAt(spec, width), A = spec.frame.scale, clip = `${uid}-clip`, n = pot.phi.length;
    const xs = pot.phi.map(f.X), u = pot.U.map(f.Y);
    const shade = `M${r2(xs[0])} ${f.bottom}` + xs.map((x, j) => `L${r2(x)} ${r2(Math.max(f.top - 2, u[j]))}`).join('') + `L${r2(xs[n - 1])} ${f.bottom}Z`;
    let body = `<path class="plot-shade" data-shade="potential" d="${shade}" fill="var(--plot-reference)" fill-opacity="${SHADE}" stroke="none"/>`;
    const waves = LEVELS.map(L => {
      const E = pot.E[L.k], psi = pot.psi[L.k];
      return { k: L.k, L, E, y: f.Y(E), values: Array.from(psi, p => E + A * p), points: xs.map((x, j) => [x, f.Y(E + A * psi[j])]) };
    });
    let levels = '';
    for (const w of waves) {
      levels += `<g class="plot-series" data-series="level-${w.k}" data-role="${w.L.role}" stroke="${colorOf(w.L.role)}" stroke-width="${WIDTH.level}" fill="none" stroke-dasharray="${STYLE.level}"` +
        `${w.k === 2 ? ` stroke-dashoffset="${LEVEL_DASH_OFFSET}"` : ''}><path d="M${f.left} ${r2(w.y)}H${f.right}"/></g>`;
    }
    for (const w of waves.slice().reverse()) {
      body += `<path class="plot-shade" data-fill="${w.k}" d="M${r2(xs[0])} ${r2(w.y)}${w.points.map(p => `L${r2(p[0])} ${r2(p[1])}`).join('')}L${r2(xs[n - 1])} ${r2(w.y)}Z" fill="${colorOf(w.L.role)}" fill-opacity="${FILL}" stroke="none"/>`;
    }
    body += seriesMarkup({ id: 'potential', role: 'text', dash: null, width: WIDTH.potential }, xs.map((x, j) => [x, u[j]]));
    for (const w of waves.slice().reverse()) body += seriesMarkup({ id: `wave-${w.k}`, role: w.L.role, dash: w.L.dash, width: WIDTH.wave }, w.points);
    // the level lines last, over the potential and the states, so that each level reads at its height even where a
    // state drawn about a lower level rises past it (the flat ground state of a bare box at half a flux quantum)
    body += levels;
    const column = levelColumn(waves.map(w => w.y), f);
    let names = '';
    for (const it of column) {
      const L = LEVELS[it.k], color = colorOf(L.role), y0 = waves[it.k].y;
      if (Math.abs(it.y - y0) > 1.5) names += `<path data-leader="${it.k}" d="M${f.right} ${r2(y0)}L${f.right + 4} ${r2(it.y)}" stroke="${color}" stroke-width="1" fill="none"/>`;
      names += `<path data-point="${L.shape}" d="${shapePath(L.shape, f.right + 9, it.y, 4)}" fill="${color}" stroke="var(--panel)" stroke-width="1"/>`;
      names += `<text x="${f.right + 16}" y="${r2(it.y + 4)}" font-size="${FONT}" fill="${color}" data-level-name="${it.k}">${svgText(`E_{${it.k}}`)}</text>`;
    }
    const svg = `<svg xmlns="${SVG_NS}" viewBox="0 0 ${f.width} ${f.height}" width="100%" role="img" aria-label="${esc(spec.title || spec.id)}" data-output="potential">` +
      `<defs><clipPath id="${clip}"><rect x="${f.left}" y="${f.top}" width="${f.fw}" height="${f.fh}"/></clipPath></defs>` +
      axesMarkup(spec, f) + `<g clip-path="url(#${clip})">${body}</g><g class="plot-annotation" data-levels="names">${names}</g></svg>`;
    return { svg, frame: f, column, waves };
  }

  // ---------------------------------------------------------------------------
  // The circuit and the phasor of its two junctions
  // ---------------------------------------------------------------------------

  // The schematic's natural box (px) and its parts, after the module's figure: the top wire and the rail, junction 1,
  // junction 2 and the capacitor on three branches, the loop arrow between the junctions, node 1 at the top of
  // junction 2 and the ground of node 0 on the rail
  const SCHEMATIC = Object.freeze({ width: 280, height: 206, top: 30, rail: 146, mid: 88, j1: 52, j2: 144, cap: 230, box: 7,
    loop: Object.freeze({ x: 98, y: 80, r: 14 }), ground: 188, plate: 10, plateGap: 3.5 });
  // The phasor's box: at most 248 px square, at least 200 beside the schematic; the caption above the plane, the
  // plane with room for "Re" at its right and "Im" above it, two lines of values under it
  const PHASOR = Object.freeze({ max: 248, min: 200, caption: 17, top: 41, left: 14, right: 24, below: 20, line: 18, pad: 6 });
  const CIRCUIT_WIDE = 520;                           // px: the schematic and the phasor side by side from this width
  const CIRCUIT_GAP = 24;                             // px between them side by side, 12 stacked
  const phasorHeight = side => PHASOR.top + (side - PHASOR.left - PHASOR.right) + PHASOR.below + PHASOR.line + PHASOR.pad;

  function circuitLayout(width, model) {
    const W = Math.max(SCHEMATIC.width, Math.floor(width + 1e-6)), wide = W >= CIRCUIT_WIDE;
    let side, sx, px, py, height;
    if (wide) {
      side = Math.max(PHASOR.min, Math.min(PHASOR.max, W - SCHEMATIC.width - CIRCUIT_GAP));
      const free = Math.max(0, W - SCHEMATIC.width - CIRCUIT_GAP - side);
      sx = Math.floor(free / 3); px = sx + SCHEMATIC.width + CIRCUIT_GAP + Math.floor(free / 3); py = 0;
      height = Math.max(SCHEMATIC.height, phasorHeight(side));
    } else {
      side = Math.min(PHASOR.max, W);
      sx = Math.floor((W - SCHEMATIC.width) / 2); px = Math.floor((W - side) / 2); py = SCHEMATIC.height + CIRCUIT_GAP / 2;
      height = py + phasorHeight(side);
    }
    const Q = side - PHASOR.left - PHASOR.right, plane = { left: px + PHASOR.left, top: py + PHASOR.top, size: Q };
    return { width: W, height, wide, schematic: { x: sx, y: 0 }, phasor: { x: px, y: py, side }, plane,
      origin: [plane.left + Q / 2, plane.top + Q / 2], scale: Q / 2 / model.PHASOR_SPAN };
  }

  // A text with its estimated box (for the checks): anchor start, middle or end at x, baseline y
  function placedText(out, s, x, y, anchor, id, fill, extra = '') {
    const w = textWidth(s), x0 = anchor === 'start' ? x : anchor === 'end' ? x - w : x - w / 2, R = runs(s);
    out.push({ id, text: s, x0, x1: x0 + w, y0: y - ASCENT - (R.some(r => r.sup) ? SUP : 0), y1: y + DESCENT + (R.some(r => r.sub) ? SUB : 0) });
    return `<text x="${r2(x)}" y="${r2(y)}" text-anchor="${anchor}" font-size="${FONT}" fill="${fill}" data-text="${id}"${extra}>${svgText(s)}</text>`;
  }
  const HALO = ' stroke="var(--panel)" stroke-width="3" stroke-linejoin="round" paint-order="stroke"';

  // An arrow from p0 to p1 in px: the shaft stops at the head's base, the head a filled triangle
  function arrowMarkup(p0, p1, role, dash, width, head, id) {
    const dx = p1[0] - p0[0], dy = p1[1] - p0[1], len = Math.hypot(dx, dy);
    if (!(len > 0.5)) return '';
    const h = Math.min(head, 0.5 * len), ux = dx / len, uy = dy / len, bx = p1[0] - ux * h, by = p1[1] - uy * h, hw = 0.42 * h + width / 2;
    const color = colorOf(role);
    return `<g data-arrow="${id}" data-from="${r2(p0[0])} ${r2(p0[1])}" data-to="${r2(p1[0])} ${r2(p1[1])}">` +
      `<path d="M${r2(p0[0])} ${r2(p0[1])}L${r2(bx)} ${r2(by)}" stroke="${color}" stroke-width="${width}" fill="none"${dash ? ` stroke-dasharray="${dash}"` : ''}/>` +
      `<path d="M${r2(p1[0])} ${r2(p1[1])}L${r2(bx - uy * hw)} ${r2(by + ux * hw)}L${r2(bx + uy * hw)} ${r2(by - ux * hw)}Z" fill="${color}" stroke="none"/></g>`;
  }

  function schematicMarkup(L, c, boxes) {
    const S = SCHEMATIC, X = v => L.schematic.x + v, Y = v => L.schematic.y + v, T = 'var(--text)', b = S.box;
    const top = Y(S.top), rail = Y(S.rail), mid = Y(S.mid), x1 = X(S.j1), x2 = X(S.j2), xc = X(S.cap), g = X(S.ground);
    let wires = `M${x1} ${top}H${xc}M${x1} ${rail}H${xc}`;
    for (const x of [x1, x2]) wires += `M${x} ${top}V${mid - b}M${x} ${mid + b}V${rail}`;
    wires += `M${xc} ${top}V${r2(mid - S.plateGap)}M${xc} ${r2(mid + S.plateGap)}V${rail}`;
    wires += `M${g} ${rail}V${rail + 8}M${g - 10} ${rail + 8}H${g + 10}M${g - 6} ${rail + 13}H${g + 6}M${g - 2.5} ${rail + 18}H${g + 2.5}`;
    const junction = (x, role, id) => `<g data-element="${id}" stroke="${colorOf(role)}" stroke-width="1.75" stroke-linecap="round">` +
      `<rect x="${x - b}" y="${mid - b}" width="${2 * b}" height="${2 * b}" fill="var(--panel)"/><path d="M${x - b} ${mid - b}L${x + b} ${mid + b}M${x + b} ${mid - b}L${x - b} ${mid + b}" fill="none"/></g>`;
    let parts = junction(x1, 'secondary', 'junction-1') + junction(x2, 'bound', 'junction-2');
    parts += `<path data-element="capacitor" d="M${xc - S.plate} ${r2(mid - S.plateGap)}H${xc + S.plate}M${xc - S.plate} ${r2(mid + S.plateGap)}H${xc + S.plate}" stroke="${T}" stroke-width="${WIDTH.plate}" fill="none"/>`;
    // the loop arrow, clockwise as in the figure: an arc of 300 degrees from the upper right to the top, its head
    // pointing along the arc
    const lx = X(S.loop.x), ly = Y(S.loop.y), r = S.loop.r, tip = 32 * Math.PI / 180;
    parts += `<g data-element="loop-arrow" fill="var(--plot-tertiary)" stroke="var(--plot-tertiary)">` +
      `<path d="M${r2(lx + r * Math.cos(Math.PI / 6))} ${r2(ly - r * Math.sin(Math.PI / 6))}A${r} ${r} 0 1 1 ${lx} ${ly - r}" fill="none" stroke-width="1.5" stroke-linecap="round"/>` +
      `<path d="M${r2(lx + r * Math.sin(tip))} ${r2(ly - r * Math.cos(tip))}L${lx} ${r2(ly - r - 3.8)}L${lx} ${r2(ly - r + 3.8)}Z" stroke="none"/></g>`;
    const dots = [[x2, top], [x2, rail]].map(([x, y]) => `<circle cx="${x}" cy="${y}" r="2.75"/>`).join('');
    let labels = '';
    labels += placedText(boxes, 'E_{J,1}', x1 - 14, mid - 3, 'end', 'ej1-symbol', colorOf('secondary'));
    labels += placedText(boxes, c.text.EJ1, x1 - 14, mid + 13, 'end', 'ej1-value', T);
    labels += placedText(boxes, 'E_{J,2}', x2 + 14, mid - 3, 'start', 'ej2-symbol', colorOf('bound'));
    labels += placedText(boxes, c.text.EJ2, x2 + 14, mid + 13, 'start', 'ej2-value', T);
    labels += placedText(boxes, 'E_{C}', xc + 16, mid - 3, 'start', 'ec-symbol', T);
    labels += placedText(boxes, c.text.EC, xc + 16, mid + 13, 'start', 'ec-value', T);
    labels += placedText(boxes, 'Φ_{ext}/Φ_{0}', lx, ly + r + 18, 'middle', 'flux-symbol', colorOf('tertiary'));
    labels += placedText(boxes, c.text.flux, lx, ly + r + 34, 'middle', 'flux-value', T);
    labels += placedText(boxes, '1', x2, top - 8, 'middle', 'node-1', T);
    labels += placedText(boxes, '0', g, rail + 34, 'middle', 'node-0', T);
    labels += placedText(boxes, 'energies E/h in GHz', X(4), Y(200), 'start', 'units', 'var(--muted)');
    return `<g data-part="schematic"><g fill="none" stroke="${T}" stroke-width="${WIDTH.wire}" stroke-linecap="round"><path d="${wires}"/></g>${parts}` +
      `<g fill="${T}" stroke="none">${dots}</g><g stroke="none">${labels}</g></g>`;
  }

  function phasorMarkup(L, z, EJS, ellipsePoints, text, boxes) {
    const k = L.scale, [ox, oy] = L.origin, P = ([re, im]) => [ox + k * re / EJS, oy - k * im / EJS], pl = L.plane, Q = pl.size;
    const T = 'var(--text)', cx = L.phasor.x + L.phasor.side / 2;
    let s = '';
    // the axes, with ticks at E_JS on both
    const tick = `M${r2(ox + k)} ${r2(oy - 3)}V${r2(oy + 3)}M${r2(ox - k)} ${r2(oy - 3)}V${r2(oy + 3)}M${r2(ox - 3)} ${r2(oy - k)}H${r2(ox + 3)}M${r2(ox - 3)} ${r2(oy + k)}H${r2(ox + 3)}`;
    s += `<g data-axes="phasor" stroke="var(--muted)" stroke-width="1" fill="none"><path d="M${pl.left} ${r2(oy)}H${pl.left + Q}M${r2(ox)} ${pl.top}V${pl.top + Q}${tick}"/></g>`;
    // the ellipse of the tip, in units of E_JS
    s += `<path data-ellipse="tip" d="${pathData(ellipsePoints.map(([re, im]) => [ox + k * re, oy - k * im]))}" stroke="var(--plot-reference)" stroke-width="${WIDTH.dotted}" stroke-dasharray="${STYLE.dotted}" fill="none"/>`;
    const O = [ox, oy], A = P(z.a), Zp = P(z.Z);
    s += arrowMarkup(O, A, 'secondary', null, WIDTH.arrow, 9, 'a');
    s += arrowMarkup(A, Zp, 'bound', STYLE.junction2, WIDTH.arrow, 9, 'b');
    let arc = null;
    if (!z.zero) {
      const len = Math.hypot(Zp[0] - ox, Zp[1] - oy), rho = Math.min(20, 0.55 * len), t = z.arg;
      if (rho >= 8 && Math.abs(t) >= 0.03) {
        arc = { rho, t };
        s += `<path data-arc="phi-d" d="M${r2(ox + rho)} ${r2(oy)}A${r2(rho)} ${r2(rho)} 0 0 ${t > 0 ? 0 : 1} ${r2(ox + rho * Math.cos(t))} ${r2(oy - rho * Math.sin(t))}" stroke="${T}" stroke-width="1" fill="none"/>`;
        if (rho >= 12 && Math.abs(t) >= 0.4) s += placedText(boxes, 'φ_{d}', ox + (rho + 12) * Math.cos(t / 2), oy - (rho + 12) * Math.sin(t / 2) + 4, 'middle', 'phi-d', T, HALO);
      }
      s += arrowMarkup(O, Zp, 'text', null, WIDTH.sum, 11, 'Z');
    }
    s += `<circle data-tip="Z" cx="${r2(Zp[0])}" cy="${r2(Zp[1])}" r="3" fill="${T}" stroke="var(--panel)" stroke-width="1"/>`;
    s += placedText(boxes, 'Re', pl.left + Q + 4, oy + 4, 'start', 're', 'var(--muted)');
    s += placedText(boxes, 'Im', ox, pl.top - 6, 'middle', 'im', 'var(--muted)');
    s += placedText(boxes, 'E_{JΣ}', ox + k, oy + 17, 'middle', 'tick-ejs', 'var(--muted)', HALO);
    s += placedText(boxes, 'Z = E_{J,1}e^{ix} + E_{J,2}e^{−ix}', cx, L.phasor.y + PHASOR.caption, 'middle', 'caption', T);
    const y1 = pl.top + Q + PHASOR.below;
    s += placedText(boxes, `|Z| = E_{J}(Φ_{ext}) = ${text.mod} GHz`, cx, y1, 'middle', 'mod', T);
    s += placedText(boxes, z.zero ? 'Z = 0: φ_{d} is arbitrary' : `φ_{d} = arg Z = ${text.arg} rad`, cx, y1 + PHASOR.line, 'middle', 'arg', T);
    return { markup: `<g data-part="phasor">${s}</g>`, geometry: { origin: O, scale: k, a: A, Z: Zp, arc } };
  }

  // The drawing in words, for a reader who cannot see it
  function circuitAlt(c, text) {
    return `A dc SQUID shunted by a capacitor: junction 1 with E_J,1 = ${text.EJ1} GHz and junction 2 with E_J,2 = ${text.EJ2} GHz ` +
      `join node 1 to node 0, the capacitor with E_C = ${text.EC} GHz lies across them, and the flux ${text.flux} flux quanta threads ` +
      `the loop of the two junctions. Beside it the two junctions as arrows in the complex plane, head to tail, and their sum Z, ` +
      `of length ${text.mod} GHz, ${text.arg === null ? 'zero' : `at the angle ${text.arg} rad`}, with the ellipse its tip traces dotted.`;
  }
  function circuitMarkup(width, sc, EJS, ellipsePoints, model) {
    const L = circuitLayout(width, model), boxes = [], c = sc.circuit;
    const ph = phasorMarkup(L, sc.phasor, EJS, ellipsePoints, c.text, boxes);
    const svg = `<svg xmlns="${SVG_NS}" viewBox="0 0 ${L.width} ${L.height}" width="100%" role="img" aria-label="${esc(circuitAlt(c, c.text))}" data-output="circuit">` +
      schematicMarkup(L, c, boxes) + ph.markup + '</svg>';
    return { svg, layout: L, boxes, geometry: ph.geometry, frame: { width: L.width, height: L.height } };
  }

  // The line under the potential's legend: the amplitude scale of the drawn states
  const scaleText = A => `states drawn as $E_k+A\\,\\psi_k(\\varphi)$, $A=${String(Number(A.toPrecision(4)))}$ GHz per $\\mathrm{rad}^{-1/2}$`;

  StudyLab.register('tunable-transmon-spectrum', function mount(root, ctx) {
    const model = ctx.model;
    const doc = root.ownerDocument || document;
    const make = (tag, parent, className) => {
      const e = doc.createElement(tag);
      if (className) e.className = className;
      if (parent) parent.appendChild(e);
      return e;
    };
    const outputs = ctx.card.outputs || [];
    const titleOf = id => (outputs.find(o => o.id === id) || {}).title || id;
    const SPECS = plotSpecs(model).map(spec => Object.freeze({ ...spec, title: titleOf(spec.id) }));
    const param = id => ctx.card.parameters.find(p => p.id === id);
    const tex = (s, o) => ctx.tex(s, o);
    const host = typeof window !== 'undefined' ? window : null;
    const listeners = [];
    const listen = (node, type, fn) => { if (node && typeof node.addEventListener === 'function') { node.addEventListener(type, fn); listeners.push([node, type, fn]); } };

    // The equation display at the top of the interactive area: the Hamiltonian the lab diagonalizes, in three rows
    const definition = make('section', root, 'lab-state-definition');
    Object.assign(definition.style, { padding: '16px 20px', minWidth: '0', fontSize: '14px' });
    definition.setAttribute('aria-label', HEADER_TITLE);
    const definitionTitle = make('strong', definition);
    definitionTitle.textContent = HEADER_TITLE;
    const definitionRows = make('div', definition);
    Object.assign(definitionRows.style, { display: 'flex', flexWrap: 'wrap', alignItems: 'center', columnGap: '28px', maxWidth: '100%' });
    const headerRows = HEADER_ROWS.map(([name, t]) => {
      const row = make('div', definitionRows);
      // 2 px on the right hold the 2 px strut KaTeX sets after a fraction, so the row does not scroll
      Object.assign(row.style, { flex: '0 1 auto', minWidth: '0', maxWidth: '100%', overflowX: 'auto', paddingRight: '2px' });
      row.setAttribute('tabindex', '0');
      row.setAttribute('role', 'group');
      row.setAttribute('aria-label', name);
      row.innerHTML = tex(t, { display: true });
      return row;
    });

    const layout = ctx.layout(root);

    // The controls: the SDK's sliders of the three energies, the flux knob, the sweep, the presets and Defaults
    const sliders = {};
    for (const id of ['EJS', 'd', 'EC']) sliders[id] = ctx.controls.slider(layout.controls, param(id));
    const fluxSpec = param('flux');
    const fluxHolder = make('label', layout.controls, 'lab-control');
    const fluxLabel = make('span', fluxHolder, 'control-label');
    const compiled = ctx.card.rendered && ctx.card.rendered.parameters && ctx.card.rendered.parameters.flux;
    fluxLabel.innerHTML = ((compiled && compiled.symbol) || tex(fluxSpec.symbol)) + ' ' + esc(fluxSpec.label);
    const fluxUnits = make('small', fluxHolder);
    fluxUnits.innerHTML = (compiled && compiled.units) || tex(fluxSpec.units_tex);
    fluxHolder.title = String(fluxSpec.meaning).replace(/\$/g, '');
    const fluxInput = make('input', fluxHolder);
    fluxInput.type = 'range';
    fluxInput.min = String(fluxSpec.range[0]);
    fluxInput.max = String(fluxSpec.range[1]);
    fluxInput.step = String(fluxSpec.step);
    fluxInput.id = `${ctx.id}-flux`;
    const fluxOutput = make('output', fluxHolder);
    fluxOutput.htmlFor = fluxInput.id;
    const onFluxInput = () => ctx.state.set('flux', Number(fluxInput.value));
    fluxInput.addEventListener('input', onFluxInput);
    function refreshFlux() {
      const v = ctx.state.get('flux'), text = model.formatFlux(v);
      fluxInput.value = String(v);
      fluxInput.setAttribute('aria-valuetext', text);
      fluxOutput.textContent = text;
    }
    const sweepBar = make('div', layout.controls, 'presets');
    const sweepButton = ctx.controls.button(sweepBar, { label: 'Sweep the flux', onClick: () => toggleSweep() });
    sweepButton.setAttribute('aria-pressed', 'false');
    const bar = make('div', layout.controls, 'presets');
    const presetButtons = (ctx.card.presets || []).map(p => {
      const b = ctx.controls.button(bar, { label: p.label, onClick: () => { stopSweep(); ctx.state.applyPreset(p.id); } });
      b.title = p.shows || '';
      return b;
    });
    const defaultsButton = ctx.controls.button(bar, { label: 'Defaults', onClick: () => { stopSweep(); ctx.state.reset(); } });

    // The panels: the circuit across the row, then the potential and the three plots, two to a row from a 640 px
    // plot area, one below it
    const grid = make('div', layout.plots, 'lab-plot-row');
    Object.assign(grid.style, { display: 'flex', flexWrap: 'wrap', gap: `0 ${CELL_GAP}px`, alignItems: 'flex-start' });
    const wide = host && typeof host.matchMedia === 'function' ? host.matchMedia(WIDE) : null;
    function panel(id, full, notes, spec) {
      const cell = make('div', grid, 'lab-plot-cell');
      Object.assign(cell.style, { flex: full ? '1 1 100%' : `1 1 max(${(NARROW - CELL_GAP) / 2}px, calc(50% - ${CELL_GAP / 2}px))`, minWidth: '0' });
      const figure = make('figure', cell, 'study-plot');
      // hidden in both directions: KaTeX subscripts in a legend reach a pixel or two below the box, and an
      // overflow-y of auto (what overflow-x: hidden implies) would then show a vertical scrollbar
      Object.assign(figure.style, { overflowX: 'hidden', overflowY: 'hidden' });
      const caption = make('figcaption', figure, 'plot-title');
      // the card's title on its own line above the frame
      caption.innerHTML = withTex(titleOf(id), tex);
      if (typeof caption.querySelectorAll === 'function') for (const k of caption.querySelectorAll('.katex')) k.style.lineHeight = '1';
      const holder = make('div', figure, 'plot-svg');
      const legend = make('div', figure, 'plot-legend');
      // the SDK's legend size: the stylesheet gives .plot-legend 10 px, and the SDK sets its own legends to 12 px;
      // one row of entries that wraps rather than overlaps
      Object.assign(legend.style, { fontSize: `${MIN_TEXT}px`, flexDirection: 'row', flexWrap: 'wrap', paddingBottom: '3px' });
      if (LEGENDS[id] && id !== 'potential') legend.innerHTML = legendMarkup(LEGENDS[id], tex);
      const clipNote = make('div', figure, 'plot-clip-note');
      // the lines are kept whether or not a message shows, so that nothing below moves when one appears
      Object.assign(clipNote.style, { fontSize: `${MIN_TEXT}px`, lineHeight: '1.5', padding: '2px 15px 0', color: 'var(--muted)', minHeight: `${notes * 1.5 * MIN_TEXT + 2}px` });
      clipNote.hidden = notes === 0;
      return { id, spec: spec || null, cell, figure, caption, holder, legend, clipNote, width: 0, markup: null, shownSvg: null, lines: [] };
    }
    const circuit = panel('circuit', true, 0);
    const potential = panel('potential', false, 1);
    const plots = SPECS.map(spec => panel(spec.id, false, spec.notes, spec));
    const panels = [circuit, potential, ...plots];
    const widthOf = node => (node && typeof node.getBoundingClientRect === 'function' ? node.getBoundingClientRect().width : 0);

    let destroyed = false, last = null, drawn = null, flags = null, scene = null, potSpec = null, ellipsePoints = null, ellipseD = null;
    function render(p) {
      if (!drawn) return;
      p.width = Math.round(widthOf(p.figure) || widthOf(p.cell) || 600);
      if (p === circuit) p.markup = circuitMarkup(p.width, scene, last.EJS, ellipsePoints, model);
      else if (p === potential) p.markup = potentialMarkup(potSpec, p.width, scene.potential, `${ctx.id}-potential`);
      else p.markup = plotMarkup(p.spec, p.width, drawn[p.spec.id], `${ctx.id}-${p.spec.id}`);
      if (p.markup.svg !== p.shownSvg) { p.holder.innerHTML = p.markup.svg; p.shownSvg = p.markup.svg; }
      p.lines = flags[p.id] ? model.clipLines(flags[p.id]) : [];
      const note = p.lines.map(t => `<div>${esc(t)}</div>`).join('');
      if (p.clipNote.innerHTML !== note) p.clipNote.innerHTML = note;
    }
    const observers = panels.map(p => {
      if (typeof ResizeObserver !== 'function') return null;
      const o = new ResizeObserver(() => { if (!destroyed && Math.round(widthOf(p.figure)) !== p.width) render(p); });
      o.observe(p.figure);
      return o;
    });
    const onResize = () => { if (!destroyed) for (const p of panels) if (Math.round(widthOf(p.figure)) !== p.width) render(p); };
    if (!observers.some(Boolean) && host && typeof host.addEventListener === 'function') host.addEventListener('resize', onResize);

    // A press or a drag on a plot against flux sets the flux at the pointer, on the knob's grid
    const [fluxLo, fluxHi] = fluxSpec.range;
    const snap = v => Math.round(Math.min(fluxHi, Math.max(fluxLo, v)) * model.FLUX_GRID) / model.FLUX_GRID + 0;
    function pointerFlux(p, event) {
      const svg = p.holder.firstElementChild || p.holder.firstChild;
      if (!svg || typeof svg.getBoundingClientRect !== 'function' || !p.markup || !p.markup.frame) return null;
      const r = svg.getBoundingClientRect(), f = p.markup.frame, k = r.width ? f.width / r.width : 1;
      const x = (event.clientX - r.left) * k;
      if (!(x >= f.left - 8 && x <= f.right + 8)) return null;
      const [x0, x1] = p.spec.frame.x;
      return snap(x0 + (x - f.left) * (x1 - x0) / f.fw);
    }
    let dragging = null;
    for (const p of plots) {
      listen(p.holder, 'pointerdown', event => {
        const flux = pointerFlux(p, event);
        if (flux === null || destroyed) return;
        stopSweep();
        dragging = p;
        if (typeof p.holder.setPointerCapture === 'function' && event.pointerId !== undefined) { try { p.holder.setPointerCapture(event.pointerId); } catch (e) { /* no capture */ } }
        ctx.state.set('flux', flux);
      });
      listen(p.holder, 'pointermove', event => {
        if (dragging !== p) return;
        const flux = pointerFlux(p, event);
        if (flux !== null && flux !== ctx.state.get('flux')) ctx.state.set('flux', flux);
      });
      for (const type of ['pointerup', 'pointercancel', 'lostpointercapture']) listen(p.holder, type, () => { if (dragging === p) dragging = null; });
    }

    // The sweep: the flux from the bottom of the knob's range to its top and back, on the knob's grid, from the
    // current flux; stopped by any other change of a control
    let animating = false;
    const animation = typeof ctx.animate === 'function' ? ctx.animate({
      duration: SWEEP_MS, loop: true,
      onFrame(t) {
        const flux = snap(fluxLo + (fluxHi - fluxLo) * (t < 0.5 ? 2 * t : 2 - 2 * t));
        if (destroyed || flux === ctx.state.get('flux')) return;
        animating = true;
        try { ctx.state.set('flux', flux); } finally { animating = false; }
      }
    }) : null;
    function showSweep(on) {
      sweepButton.textContent = on ? 'Stop the sweep' : 'Sweep the flux';
      sweepButton.setAttribute('aria-pressed', String(on));
    }
    function stopSweep() { if (animation && animation.playing) { animation.pause(); showSweep(false); } }
    function toggleSweep() {
      if (!animation || destroyed) return;
      if (animation.playing) { stopSweep(); return; }
      animation.seek(Math.min(0.5, Math.max(0, (ctx.state.get('flux') - fluxLo) / (fluxHi - fluxLo) / 2)));
      animation.play();
      showSweep(true);
    }
    for (const input of [...Object.values(sliders), fluxInput]) listen(input, 'pointerdown', stopSweep);

    function columns() {
      const group = layout.readouts && typeof layout.readouts.querySelector === 'function' ? layout.readouts.querySelector(':scope > .readout-items') : null;
      if (group) Object.assign(group.style, { display: 'grid', gridTemplateColumns: wide && wide.matches ? 'repeat(2, minmax(0, 1fr))' : 'minmax(0, 1fr)', gap: '14px 20px' });
      return group;
    }
    // The note of a readout (the ratio below 20), under its value inside the readout
    function readoutNotes(items) {
      const group = columns();
      const nodes = group && group.children ? group.children : [];
      items.forEach((item, i) => {
        if (!item.note || !nodes[i]) return;
        const note = make('small', nodes[i], 'readout-note');
        Object.assign(note.style, { display: 'block', fontSize: `${MIN_TEXT}px`, lineHeight: '1.5', marginTop: '2px', color: 'var(--red)', whiteSpace: 'normal' });
        note.textContent = item.note;
      });
    }
    let shownSweep = null;
    function draw() {
      if (destroyed) return;
      // any change that the sweep did not make stops it
      if (!animating) stopSweep();
      const s = model.summary(ctx.state.all());
      last = s;
      const w = model.sweep(s.EJS, s.d, s.EC);
      if (w !== shownSweep) {
        flags = model.excursions(w); shownSweep = w;
        potSpec = potentialSpec(w.potential, titleOf('potential'));
        const html = legendMarkup(LEGENDS.potential, tex) + `<span class="legend-item"><span>${withTex(scaleText(w.potential.scale), tex)}</span></span>`;
        if (potential.legend.innerHTML !== html) potential.legend.innerHTML = html;
      }
      if (ellipseD !== s.d) { ellipsePoints = model.ellipse(s.d); ellipseD = s.d; }
      scene = model.scene(s);
      drawn = Object.fromEntries(SPECS.map(spec => [spec.id, seriesOf(spec.id, w, s, model)]));
      refreshFlux();
      for (const p of panels) render(p);
      ctx.readouts(layout.readouts, s.readouts);
      readoutNotes(s.readouts);
    }

    const unsubscribe = ctx.state.onChange(draw);
    if (wide && typeof wide.addEventListener === 'function') wide.addEventListener('change', columns);
    draw();
    return {
      destroy() {
        stopSweep();
        destroyed = true;
        dragging = null;
        unsubscribe();
        fluxInput.removeEventListener('input', onFluxInput);
        for (const [node, type, fn] of listeners) node.removeEventListener(type, fn);
        for (const o of observers) if (o) o.disconnect();
        if (host && typeof host.removeEventListener === 'function') host.removeEventListener('resize', onResize);
        if (wide && typeof wide.removeEventListener === 'function') wide.removeEventListener('change', columns);
        last = null;
      },
      // For the checks: the panels, the controls, the equation display, the last update and the text estimate
      resize: onResize, toggleSweep, stopSweep, pointerFlux,
      plots, circuit, potential, panels, SPECS, LEGENDS, LEVELS, HEADER_TITLE, HEADER_ROWS, MARGIN, POTENTIAL_MARGIN, MIN_TEXT, FONT, GAP, ASCENT, DESCENT, SUB, SUP,
      STYLE, WIDTH, NARROW, WIDE, TICK_GAP, Y_TITLE_X, X_TICK_DY, X_TITLE_DY, CELL_GAP, SWEEP_MS, SCHEMATIC, PHASOR, CIRCUIT_WIDE, TICK_ROOM, LABEL_GAP,
      textWidth, textHeight, plain, svgText, tickText, frameAt, prepare, rangeY, rows, placeLabels, shapePath, energyTicks, makePotentialSpec: potentialSpec,
      levelColumn, circuitLayout: w => circuitLayout(w, model), runs,
      flux: { holder: fluxHolder, label: fluxLabel, units: fluxUnits, input: fluxInput, output: fluxOutput },
      sliders, sweepButton, presetButtons, defaultsButton, animation,
      definition: { section: definition, title: definitionTitle, rows: headerRows },
      get last() { return last; },
      get drawn() { return drawn; },
      get flags() { return flags; },
      get scene() { return scene; },
      get potentialSpec() { return potSpec; },
      get playing() { return Boolean(animation && animation.playing); }
    };
  });
})();

}).call(window);
