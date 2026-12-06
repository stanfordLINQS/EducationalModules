/* fluxonium-spectrum: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['fluxonium-spectrum'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // The fluxonium (the result box of section 20.5), made interactive. A junction with Josephson energy E_J, shunted
  // by a capacitance and an inductance L, with the flux Phi_ext through the loop of the junction and the inductor:
  //   H = 4 E_C n^2 + (E_L/2) (phi - phi_ext)^2 - E_J cos(phi),   n = -i d/dphi,   phi_ext = 2 pi Phi_ext/Phi_0,
  // on wavefunctions on the whole line. Energies are E/h in GHz, the phase in rad, wavefunctions in rad^(-1/2).
  //
  // The basis. In the shifted phase x = phi - phi_ext the inductor's term is (E_L/2) x^2 and the junction's is
  // -E_J cos(x + phi_ext). The lab writes x = s (a + a^dag) and n = i (a^dag - a)/(2 s) with the ladder operators of
  // an oscillator of spread s, and keeps its BASIS lowest number states |m>. The spread is the geometric mean
  // s = sqrt(s_LC s_w) of the LC oscillator's spread s_LC = (2 E_C/E_L)^(1/4) and the central well's
  // s_w = (2 E_C/(E_J + E_L))^(1/4): the LC spread alone needs many states to resolve a narrow well, and the well's
  // spread alone needs many to reach the far wells. In this basis
  //   4 E_C n^2 + (E_L/2) x^2 = A (2 a^dag a + 1) + B (a^2 + a^dag^2),   A = E_C/s^2 + E_L s^2/2,  B = E_L s^2/2 - E_C/s^2,
  //   cos(x + phi_ext) = cos(phi_ext) cos(x) - sin(phi_ext) sin(x),
  // and <m|e^{i x}|n> = e^{-s^2/2} sqrt(n!/m!) (i s)^(m-n) L_n^(m-n)(s^2) for m >= n (a displaced oscillator), whose
  // real part is <m|cos x|n> and imaginary part <m|sin x|n>. The Laguerre factors come from their three-term
  // recurrence in n, carried with the normalization so that nothing overflows. The matrix is real and symmetric; it
  // is reduced to tridiagonal form by Householder reflections. Where the states are needed (at the chosen flux) the
  // implicit QL method diagonalizes it and accumulates the eigenvectors; where only the levels are (the sweep and the
  // truncation check), Sturm bisection finds the lowest levels of the tridiagonal matrix to the last bit.
  //
  // The levels: the LEVELS lowest. The states: their coefficients c_m, and the wavefunction
  // psi(phi) = sum_m c_m u_m(xi)/sqrt(sqrt(2) s), xi = x/(sqrt(2) s), with the Hermite functions u_m from their
  // recurrence; so int |psi|^2 dphi = sum_m c_m^2 = 1. The sign of an eigenvector is free: the lab makes psi
  // positive at the sample of largest |psi| on the plot grid; at a whole or half flux quantum, where every state
  // is even or odd in x, an odd state is made positive at its largest sample on the side x < 0.
  //
  // The truncation check: the levels again with CHECK_BASIS states, far more than BASIS; the readout is the largest
  // change of the six, an estimate of the error of the levels drawn.
  //
  // Readouts: f_01 = E_1 - E_0; the highlighted level's f_0k (E_0 itself for k = 0); the flux slope
  // d f_01/d(Phi_ext/Phi_0) = -2 pi E_L (<x>_1 - <x>_0) (Hellmann-Feynman: dE_k/dphi_ext = <dH/dphi_ext> = -E_L <x>_k),
  // zero by symmetry at a whole or half flux quantum; the wells; the ground state's phase spread
  // Delta phi = sqrt(<x^2> - <x>^2); |<psi_0|phi|psi_1>| = |<psi_0|x|psi_1>|; |<psi_0|n|psi_1>| = (E_1 - E_0)/(8 E_C)
  // |<psi_0|phi|psi_1>|, from n = (i/8E_C)[H, phi]; and the truncation check. Moments of x are sums over the
  // coefficients, with x = s (a + a^dag).
  //
  // The wells, by bracketing: every stationary point obeys E_L (phi - phi_ext) = -E_J sin(phi), so all lie in
  // |phi - phi_ext| <= E_J/E_L. With r = E_J/E_L: for r <= 1, U'' = E_L + E_J cos(phi) >= 0 everywhere and there is
  // one well. For r > 1 the interval |phi - phi_ext| <= r + pi is split at the zeros of U''; on each piece U' is
  // monotone, so it has at most one root there. A well is a piece where U'' > 0 with U' negative at its left end and
  // positive at its right; its minimum by bisection.
  //
  // The sweep: the six levels at the 51 fluxes 0, 0.01, ..., 0.5, mirrored onto (0.5, 1] (the spectrum is even and
  // periodic in the flux). It depends on E_J, E_C and E_L only, so the frames, which come from it, stay fixed while
  // the flux moves.
  //
  // The frames. Energy: from just below -E_J (the lowest the potential reaches at any flux) to above the highest
  // level the sweep finds, with room for its wavefunction, rounded out to a tick step (1, 2, 2.5 or 5 times a power
  // of ten, the smallest at least a seventh of the range). Phase: centered on pi (the
  // middle of the flux range), half-width pi + sqrt(2 (E_top + E_J)/E_L) rounded up to a multiple of pi, so that at
  // every flux from 0 to 1 the potential leaves through the top of the frame on both sides before it reaches a side
  // edge: U >= (E_L/2)(phi - phi_ext)^2 - E_J >= E_top there; then widened by pi on each side while a wavefunction at
  // zero flux (where the parabola stands nearest the left edge, and by the mirror phi -> 2 pi - phi at one flux
  // quantum nearest the right) is above TAIL of its peak at an edge. A wavefunction is drawn about its level at
  // AMPLITUDE times the frame's height in GHz per rad^(-1/2).
  // Pure arithmetic: no DOM, no storage, no randomness, no time.

  const LAB = 'fluxonium-spectrum';
  const MINUS = '−';
  const TWO_PI = 2 * Math.PI;
  const IDS = Object.freeze(['EJ', 'EC', 'EL', 'flux', 'level']);
  const RANGES = Object.freeze({
    EJ: Object.freeze([1, 15]), EC: Object.freeze([0.5, 5]), EL: Object.freeze([0.2, 2]), flux: Object.freeze([0, 1]), level: Object.freeze([0, 5])
  });
  const DEFAULTS = Object.freeze({ EJ: 8.93, EC: 2.39, EL: 0.52, flux: 0, level: 0 });
  const ENERGY_GRID = 100;
  const FLUX_GRID = 200;
  const LEVELS = 6;
  const BASIS = 80;
  const CHECK_BASIS = 120;
  const SWEEP_SAMPLES = 51;
  const SWEEP_STEP = 0.01;
  const PHASE_SAMPLES = 721;
  const AMPLITUDE = 0.1;
  const TOP_ROOM = 0.12;
  const BOTTOM_ROOM = 0.02;
  const TAIL = 0.001;
  const ACCURACY = 1e-8;

  // Readouts in display order: [id, label, units field, units value]; the label of r-f0k depends on the level
  const READOUTS = Object.freeze([
    ['r-f01', 'First transition $f_{01}$', 'units', 'GHz'],
    ['r-f0k', null, 'units', 'GHz'],
    ['r-slope', 'Flux slope $\\partial f_{01}/\\partial\\Phi_{\\mathrm{ext}}$', 'units_tex', '\\mathrm{GHz}/\\Phi_0'],
    ['r-wells', 'Wells of the potential', null, null],
    ['r-dphi', 'Ground-state phase spread $\\Delta\\varphi$', 'units', 'rad'],
    ['r-n01', 'Charge matrix element $|\\langle\\psi_0|\\hat n|\\psi_1\\rangle|$', null, null],
    ['r-phi01', 'Phase matrix element $|\\langle\\psi_0|\\hat\\varphi|\\psi_1\\rangle|$', 'units', 'rad'],
    ['r-check', `Truncation check, ${BASIS} against ${CHECK_BASIS} states`, 'units', 'GHz']
  ].map(Object.freeze));
  const READOUT_IDS = Object.freeze(READOUTS.map(r => r[0]));
  const levelLabel = k => (k === 0 ? 'Highlighted level: ground-state energy $E_0/h$' : `Highlighted transition $f_{0${k}}$`);

  // ---------------------------------------------------------------------------
  // Parameters
  // ---------------------------------------------------------------------------

  const clamp = (v, [lo, hi]) => Math.min(hi, Math.max(lo, v));
  // The energies are replaced by k/100 GHz and the flux by k/200 flux quanta with integers k, so that 0, 1/4, 1/2
  // and the presets are exact; the level is rounded to an integer
  function parameters(params) {
    if (params === null || typeof params !== 'object') throw new TypeError('parameters must be an object');
    for (const key of Object.keys(params)) if (!Object.hasOwn(DEFAULTS, key)) throw new RangeError(`Unknown parameter ${key}`);
    const p = { ...DEFAULTS, ...params };
    for (const key of IDS) if (typeof p[key] !== 'number' || !Number.isFinite(p[key])) throw new TypeError(`${key} must be a finite number`);
    const snap = (v, range, grid) => (Math.round(clamp(v, range) * grid) + 0) / grid;
    const EJ = snap(p.EJ, RANGES.EJ, ENERGY_GRID), EC = snap(p.EC, RANGES.EC, ENERGY_GRID), EL = snap(p.EL, RANGES.EL, ENERGY_GRID);
    const kflux = Math.round(clamp(p.flux, RANGES.flux) * FLUX_GRID) + 0, flux = kflux / FLUX_GRID;
    const level = Math.round(clamp(p.level, RANGES.level)) + 0;
    return { values: { EJ, EC, EL, flux, level }, EJ, EC, EL, flux, kflux, level };
  }
  function checkEnergies(EC, EJ, EL) {
    for (const [name, v] of [['E_C', EC], ['E_J', EJ], ['E_L', EL]]) if (typeof v !== 'number' || !Number.isFinite(v)) throw new TypeError(`${name} must be a finite number`);
    if (!(EC > 0) || !(EL > 0) || !(EJ >= 0)) throw new RangeError('E_C and E_L must be positive and E_J nonnegative');
  }
  // A whole or half flux quantum, where the potential is even in x
  const symmetricFlux = flux => Math.abs(2 * flux - Math.round(2 * flux)) < 1e-12;

  // ---------------------------------------------------------------------------
  // The potential and its wells
  // ---------------------------------------------------------------------------

  const potential = (EJ, EL, flux, phi) => 0.5 * EL * (phi - TWO_PI * flux) ** 2 - EJ * Math.cos(phi);
  const slope = (EJ, EL, flux, phi) => EL * (phi - TWO_PI * flux) + EJ * Math.sin(phi);
  const curvature = (EJ, EL, phi) => EL + EJ * Math.cos(phi);
  function slopeRoot(EJ, EL, flux, a, b) {
    for (;;) {
      const mid = 0.5 * (a + b);
      if (mid <= a || mid >= b) return mid;
      if (slope(EJ, EL, flux, mid) < 0) a = mid; else b = mid;
    }
  }
  // Every well of U: its minimum phi and U there, in increasing phi
  function wells(EJ, EL, flux) {
    if (typeof EJ !== 'number' || typeof EL !== 'number' || typeof flux !== 'number' || !Number.isFinite(EJ + EL + flux)) throw new TypeError('wells needs finite numbers');
    if (!(EL > 0) || !(EJ >= 0)) throw new RangeError('E_L must be positive and E_J nonnegative');
    const pe = TWO_PI * flux, r = EJ / EL, span = r + Math.PI, lo = pe - span, hi = pe + span;
    const minimum = phi => ({ phi, U: potential(EJ, EL, flux, phi) });
    if (r <= 1) return [minimum(slopeRoot(EJ, EL, flux, lo, hi))];
    const a = Math.acos(-1 / r), cuts = [lo];
    for (let m = Math.floor((lo + a) / TWO_PI) - 1; m <= Math.ceil((hi + a) / TWO_PI) + 1; m++) {
      for (const z of [-a + TWO_PI * m, a + TWO_PI * m]) if (z > lo && z < hi) cuts.push(z);
    }
    cuts.push(hi);
    cuts.sort((u, v) => u - v);
    const found = [];
    for (let i = 0; i + 1 < cuts.length; i++) {
      const p = cuts[i], q = cuts[i + 1];
      if (!(curvature(EJ, EL, 0.5 * (p + q)) > 0)) continue;
      if (slope(EJ, EL, flux, p) < 0 && slope(EJ, EL, flux, q) > 0) found.push(minimum(slopeRoot(EJ, EL, flux, p, q)));
    }
    return found;
  }

  // ---------------------------------------------------------------------------
  // The oscillator basis
  // ---------------------------------------------------------------------------

  // The spreads: the LC oscillator's, the central well's and the basis's (their geometric mean)
  function spreads(EC, EJ, EL) {
    checkEnergies(EC, EJ, EL);
    const lc = Math.pow(2 * EC / EL, 0.25), well = Math.pow(2 * EC / (EJ + EL), 0.25);
    return { lc, well, basis: Math.sqrt(lc * well) };
  }
  const lnFactorial = n => { let s = 0; for (let i = 2; i <= n; i++) s += Math.log(i); return s; };
  // <m|cos x|n> and <m|sin x|n> for x = s (a + a^dag), N states, as N x N row-major arrays: the real and imaginary
  // parts of e^{-s^2/2} sqrt(n!/m!) (i s)^d L_n^(d)(s^2), d = m - n >= 0, both symmetric. g_n = sqrt(n!/(n + d)!)
  // s^d e^{-s^2/2} L_n^(d)(s^2) obeys g_{n+1} = ((2n + 1 + d - s^2) g_n - sqrt(n (n + d)) g_{n-1})/sqrt((n + 1)(n + 1 + d))
  const trigCache = new Map();
  function trigMatrices(N, s) {
    const key = `${N}|${s}`;
    if (trigCache.has(key)) return trigCache.get(key);
    const z = s * s, C = new Float64Array(N * N), S = new Float64Array(N * N);
    for (let d = 0; d < N; d++) {
      const sign = d % 4 === 0 || d % 4 === 1 ? 1 : -1, M = d % 2 === 0 ? C : S;
      let previous = 0, g = Math.exp(d * Math.log(s) - z / 2 - 0.5 * lnFactorial(d));
      for (let n = 0; n + d < N; n++) {
        const m = n + d, v = sign * g;
        M[m * N + n] = v; M[n * N + m] = v;
        const next = ((2 * n + 1 + d - z) * g - Math.sqrt(n * (n + d)) * previous) / Math.sqrt((n + 1) * (n + 1 + d));
        previous = g; g = next;
      }
    }
    const value = Object.freeze({ C, S });
    if (trigCache.size > 8) trigCache.delete(trigCache.keys().next().value);
    trigCache.set(key, value);
    return value;
  }
  // The Hamiltonian in N number states of spread s: rows of Float64Array
  function hamiltonianFlat(EC, EJ, EL, flux, N = BASIS, s = spreads(EC, EJ, EL).basis) {
    const { C, S } = trigMatrices(N, s), pe = TWO_PI * flux, c = -EJ * Math.cos(pe), sn = EJ * Math.sin(pe);
    const A = EC / (s * s) + EL * s * s / 2, B = EL * s * s / 2 - EC / (s * s), H = new Float64Array(N * N);
    for (let i = 0; i < N * N; i++) H[i] = c * C[i] + sn * S[i];
    for (let m = 0; m < N; m++) {
      H[m * N + m] += A * (2 * m + 1);
      if (m + 2 < N) { const v = B * Math.sqrt((m + 1) * (m + 2)); H[m * N + m + 2] += v; H[(m + 2) * N + m] += v; }
    }
    return H;
  }
  function hamiltonian(EC, EJ, EL, flux, N = BASIS, s = spreads(EC, EJ, EL).basis) {
    const H = hamiltonianFlat(EC, EJ, EL, flux, N, s);
    return Array.from({ length: N }, (_, m) => H.slice(m * N, (m + 1) * N));
  }

  // ---------------------------------------------------------------------------
  // The symmetric eigenproblem: Householder tridiagonalization and the implicit QL method (after the public-domain
  // EISPACK tred2 and tql2), with the vectors accumulated only when asked for
  // ---------------------------------------------------------------------------

  function symmetricEigen(A, vectors = false) {
    const n = A.length, V = A.map(r => Float64Array.from(r)), d = new Float64Array(n), e = new Float64Array(n);
    for (let j = 0; j < n; j++) d[j] = V[n - 1][j];
    for (let i = n - 1; i > 0; i--) {
      let scale = 0, h = 0;
      for (let k = 0; k < i; k++) scale += Math.abs(d[k]);
      if (scale === 0) {
        e[i] = d[i - 1];
        for (let j = 0; j < i; j++) { d[j] = V[i - 1][j]; V[i][j] = 0; V[j][i] = 0; }
      } else {
        for (let k = 0; k < i; k++) { d[k] /= scale; h += d[k] * d[k]; }
        let f = d[i - 1], g = Math.sqrt(h);
        if (f > 0) g = -g;
        e[i] = scale * g; h -= f * g; d[i - 1] = f - g;
        for (let j = 0; j < i; j++) e[j] = 0;
        for (let j = 0; j < i; j++) {
          f = d[j]; V[j][i] = f; g = e[j] + V[j][j] * f;
          for (let k = j + 1; k <= i - 1; k++) { g += V[k][j] * d[k]; e[k] += V[k][j] * f; }
          e[j] = g;
        }
        f = 0;
        for (let j = 0; j < i; j++) { e[j] /= h; f += e[j] * d[j]; }
        const hh = f / (h + h);
        for (let j = 0; j < i; j++) e[j] -= hh * d[j];
        for (let j = 0; j < i; j++) {
          f = d[j]; g = e[j];
          for (let k = j; k <= i - 1; k++) V[k][j] -= (f * e[k] + g * d[k]);
          d[j] = V[i - 1][j]; V[i][j] = 0;
        }
      }
      d[i] = h;
    }
    if (vectors) {
      for (let i = 0; i < n - 1; i++) {
        V[n - 1][i] = V[i][i]; V[i][i] = 1;
        const h = d[i + 1];
        if (h !== 0) {
          for (let k = 0; k <= i; k++) d[k] = V[k][i + 1] / h;
          for (let j = 0; j <= i; j++) {
            let g = 0;
            for (let k = 0; k <= i; k++) g += V[k][i + 1] * V[k][j];
            for (let k = 0; k <= i; k++) V[k][j] -= g * d[k];
          }
        }
        for (let k = 0; k <= i; k++) V[k][i + 1] = 0;
      }
      for (let j = 0; j < n; j++) { d[j] = V[n - 1][j]; V[n - 1][j] = 0; }
      V[n - 1][n - 1] = 1;
    } else {
      for (let j = 0; j < n; j++) d[j] = V[j][j];
    }
    e[0] = 0;
    // QL
    for (let i = 1; i < n; i++) e[i - 1] = e[i];
    e[n - 1] = 0;
    let f = 0, tst1 = 0;
    const eps = 2 ** -52;
    for (let l = 0; l < n; l++) {
      tst1 = Math.max(tst1, Math.abs(d[l]) + Math.abs(e[l]));
      let m = l;
      while (m < n && Math.abs(e[m]) > eps * tst1) m++;
      if (m > l) {
        let iterations = 0;
        do {
          if (++iterations > 60) throw new Error('symmetricEigen: no convergence');
          let g = d[l], p = (d[l + 1] - g) / (2 * e[l]), r = Math.hypot(p, 1);
          if (p < 0) r = -r;
          d[l] = e[l] / (p + r); d[l + 1] = e[l] * (p + r);
          const dl1 = d[l + 1];
          let h = g - d[l];
          for (let i = l + 2; i < n; i++) d[i] -= h;
          f += h;
          p = d[m];
          let c = 1, c2 = 1, c3 = 1, s = 0, s2 = 0;
          const el1 = e[l + 1];
          for (let i = m - 1; i >= l; i--) {
            c3 = c2; c2 = c; s2 = s;
            g = c * e[i]; h = c * p; r = Math.hypot(p, e[i]);
            e[i + 1] = s * r; s = e[i] / r; c = p / r;
            p = c * d[i] - s * g;
            d[i + 1] = h + s * (c * g + s * d[i]);
            if (vectors) for (let k = 0; k < n; k++) { h = V[k][i + 1]; V[k][i + 1] = s * V[k][i] + c * h; V[k][i] = c * V[k][i] - s * h; }
          }
          p = -s * s2 * c3 * el1 * e[l] / dl1;
          e[l] = s * p; d[l] = c * p;
        } while (Math.abs(e[l]) > eps * tst1);
      }
      d[l] += f; e[l] = 0;
    }
    const order = Array.from({ length: n }, (_, i) => i).sort((a, b) => d[a] - d[b]);
    const values = order.map(i => d[i]);
    if (!vectors) return { values };
    return { values, vectors: order.map(j => Float64Array.from({ length: n }, (_, k) => V[k][j])) };
  }

  // The levels alone (the sweep and the truncation check): the same Hamiltonian in one row-major array, reduced by
  // Householder reflections row by row (the matrix, overwritten, is read along its rows, which is faster than tred2's
  // columns), and
  // the lowest levels of the tridiagonal matrix by Sturm bisection to the last bit
  function tridiagonal(a, N) {
    const d = new Float64Array(N), e = new Float64Array(N);
    for (let i = N - 1; i > 0; i--) {
      const l = i - 1, ri = i * N;
      let h = 0, scale = 0;
      if (l > 0) {
        for (let k = 0; k <= l; k++) scale += Math.abs(a[ri + k]);
        if (scale === 0) e[i] = a[ri + l];
        else {
          for (let k = 0; k <= l; k++) { a[ri + k] /= scale; h += a[ri + k] * a[ri + k]; }
          let f = a[ri + l], g = f >= 0 ? -Math.sqrt(h) : Math.sqrt(h);
          e[i] = scale * g; h -= f * g; a[ri + l] = f - g; f = 0;
          for (let j = 0; j <= l; j++) {
            const rj = j * N;
            g = 0;
            for (let k = 0; k <= j; k++) g += a[rj + k] * a[ri + k];
            for (let k = j + 1; k <= l; k++) g += a[k * N + j] * a[ri + k];
            e[j] = g / h; f += e[j] * a[ri + j];
          }
          const hh = f / (h + h);
          for (let j = 0; j <= l; j++) {
            const rj = j * N;
            f = a[ri + j]; g = e[j] - hh * f; e[j] = g;
            for (let k = 0; k <= j; k++) a[rj + k] -= f * e[k] + g * a[ri + k];
          }
        }
      } else e[i] = a[ri + l];
    }
    for (let i = 0; i < N; i++) d[i] = a[i * N + i];
    return { d, e };
  }
  function lowestLevels(d, e, count) {
    const N = d.length, e2 = new Float64Array(N);
    let lo0 = Infinity, hi0 = -Infinity;
    for (let i = 0; i < N; i++) {
      if (i) e2[i] = e[i] * e[i];
      const r = Math.abs(e[i]) + (i + 1 < N ? Math.abs(e[i + 1]) : 0);
      lo0 = Math.min(lo0, d[i] - r); hi0 = Math.max(hi0, d[i] + r);
    }
    lo0 -= 1; hi0 += 1;
    const below = x => { let c = 0, q = 1; for (let i = 0; i < N; i++) { q = d[i] - x - (i ? e2[i] / q : 0); if (q < 0) c++; else if (q === 0) q = 1e-300; } return c; };
    const out = [];
    let start = lo0;
    for (let k = 0; k < count; k++) {
      let lo = start, hi = hi0;
      for (;;) { const mid = 0.5 * (lo + hi); if (mid <= lo || mid >= hi) break; if (below(mid) > k) hi = mid; else lo = mid; }
      out.push(0.5 * (lo + hi)); start = lo;
    }
    return out;
  }
  // The lowest LEVELS levels at one flux, in N states of spread s
  function levelsAt(EC, EJ, EL, flux, N = BASIS, s = spreads(EC, EJ, EL).basis) {
    const { d, e } = tridiagonal(hamiltonianFlat(EC, EJ, EL, flux, N, s), N);
    return lowestLevels(d, e, LEVELS);
  }
  // The levels and the coefficients of their states
  function statesAt(EC, EJ, EL, flux, N = BASIS) {
    const s = spreads(EC, EJ, EL).basis, r = symmetricEigen(hamiltonian(EC, EJ, EL, flux, N, s), true);
    return { s, N, levels: r.values.slice(0, LEVELS), coefficients: r.vectors.slice(0, LEVELS) };
  }

  // Moments of x = s (a + a^dag) between two coefficient vectors
  function xElement(u, v, s) {
    let sum = 0;
    for (let m = 0; m + 1 < u.length; m++) sum += Math.sqrt(m + 1) * (u[m] * v[m + 1] + u[m + 1] * v[m]);
    return s * sum;
  }
  function x2Element(u, s) {
    let sum = 0;
    for (let m = 0; m < u.length; m++) {
      sum += (2 * m + 1) * u[m] * u[m];
      if (m + 2 < u.length) sum += 2 * Math.sqrt((m + 1) * (m + 2)) * u[m] * u[m + 2];
    }
    return s * s * sum;
  }
  const oddState = u => { let even = 0; for (let m = 0; m < u.length; m += 2) even += u[m] * u[m]; return even < 1e-12; };

  // ---------------------------------------------------------------------------
  // The sweep and the frames
  // ---------------------------------------------------------------------------

  const sweepFluxAt = i => i * SWEEP_STEP;
  function sweep(EC, EJ, EL) {
    const s = spreads(EC, EJ, EL).basis, half = [];
    for (let i = 0; i < SWEEP_SAMPLES; i++) half.push(levelsAt(EC, EJ, EL, sweepFluxAt(i), BASIS, s));
    const rows = [];
    for (let i = 0; i < 2 * SWEEP_SAMPLES - 1; i++) rows.push(half[i < SWEEP_SAMPLES ? i : 2 * (SWEEP_SAMPLES - 1) - i]);
    const fluxes = rows.map((_, i) => i / (2 * (SWEEP_SAMPLES - 1)));
    const curves = Array.from({ length: LEVELS }, (_, k) => rows.map((E, i) => [fluxes[i], E[k]]));
    return { half, fluxes, curves };
  }
  function niceStep(v) {
    const p = 10 ** Math.floor(Math.log10(v));
    for (const m of [1, 2, 2.5, 5, 10]) if (m * p >= v * (1 - 1e-12)) return m * p;
    return 10 * p;
  }
  function frames(EC, EJ, EL, sw = sweep(EC, EJ, EL)) {
    let top = -Infinity;
    for (const E of sw.half) top = Math.max(top, E[LEVELS - 1]);
    const bottom = -EJ, span = top - bottom;
    const rawTop = top + TOP_ROOM * span, rawBottom = bottom - BOTTOM_ROOM * span;
    const step = niceStep((rawTop - rawBottom) / 7);
    const y0 = Math.floor(rawBottom / step) * step + 0, y1 = Math.ceil(rawTop / step) * step + 0;
    const reach = Math.sqrt(2 * (y1 + EJ) / EL);
    let periods = Math.ceil((Math.PI + reach) / Math.PI - 1e-12);
    const make = n => ({ x: [Math.PI - n * Math.PI, Math.PI + n * Math.PI], y: [y0, y1], yStep: step, periods: n, amplitude: AMPLITUDE * (y1 - y0), reach });
    // widened by a period while a wavefunction at zero flux, where the parabola stands nearest the left edge (and, by
    // the mirror phi -> 2 pi - phi, at one flux quantum nearest the right), is above TAIL of its peak at an edge
    const st = statesAt(EC, EJ, EL, 0);
    while (periods < 16) {
      const psi = wavefunctions(st, 0, make(periods));
      if (psi.every(w => { let peak = 0; for (const y of w) peak = Math.max(peak, Math.abs(y)); return Math.abs(w[0]) <= TAIL * peak && Math.abs(w[w.length - 1]) <= TAIL * peak; })) break;
      periods++;
    }
    return make(periods);
  }

  // ---------------------------------------------------------------------------
  // Everything at the chosen flux
  // ---------------------------------------------------------------------------

  const phiAt = (frame, i) => frame.x[0] + (frame.x[1] - frame.x[0]) * i / (PHASE_SAMPLES - 1);
  // psi_k on the plot grid from its coefficients: the Hermite functions u_m(xi) by their recurrence
  function wavefunctions(st, flux, frame) {
    const { s, coefficients } = st, N = coefficients[0].length, pe = TWO_PI * flux, scale = 1 / Math.sqrt(Math.SQRT2 * s);
    const out = coefficients.map(() => new Float64Array(PHASE_SAMPLES)), u = new Float64Array(N);
    for (let j = 0; j < PHASE_SAMPLES; j++) {
      const xi = (phiAt(frame, j) - pe) / (Math.SQRT2 * s);
      u[0] = Math.pow(Math.PI, -0.25) * Math.exp(-0.5 * xi * xi);
      if (N > 1) u[1] = Math.SQRT2 * xi * u[0];
      for (let m = 1; m + 1 < N; m++) u[m + 1] = Math.sqrt(2 / (m + 1)) * xi * u[m] - Math.sqrt(m / (m + 1)) * u[m - 1];
      for (let k = 0; k < coefficients.length; k++) {
        const c = coefficients[k];
        let v = 0;
        for (let m = 0; m < N; m++) v += c[m] * u[m];
        out[k][j] = v * scale;
      }
    }
    // the sign: positive at the largest |psi|; an odd state at a whole or half flux quantum, positive at its largest
    // sample on the side x < 0
    const symmetric = symmetricFlux(flux);
    return out.map((psi, k) => {
      const odd = symmetric && oddState(coefficients[k]);
      let at = -1, best = -1;
      for (let j = 0; j < PHASE_SAMPLES; j++) {
        if (odd && !(phiAt(frame, j) < pe)) continue;
        if (Math.abs(psi[j]) > best) { best = Math.abs(psi[j]); at = j; }
      }
      if (psi[at] < 0) { for (let j = 0; j < PHASE_SAMPLES; j++) psi[j] = -psi[j] + 0; }
      return psi;
    });
  }
  // The intervals of the frame where U < E, each end refined by bisection on the continuous U
  function belowIntervals(EJ, EL, flux, E, frame) {
    const f = phi => potential(EJ, EL, flux, phi) - E, out = [];
    const edge = (a, b) => {
      const fa = f(a);
      for (;;) {
        const mid = 0.5 * (a + b);
        if (mid <= a || mid >= b) return mid;
        if ((f(mid) < 0) === (fa < 0)) a = mid; else b = mid;
      }
    };
    let start = f(frame.x[0]) < 0 ? frame.x[0] : null;
    for (let i = 1; i < PHASE_SAMPLES; i++) {
      const a = phiAt(frame, i - 1), b = phiAt(frame, i), ia = f(a) < 0, ib = f(b) < 0;
      if (!ia && ib) start = edge(a, b);
      if (ia && !ib) { out.push([start, edge(a, b)]); start = null; }
    }
    if (start !== null) out.push([start, frame.x[1]]);
    return out;
  }

  // The values at the chosen flux: levels, states, moments and the truncation check
  function atFlux(p) {
    const { EC, EJ, EL, flux } = p;
    const st = statesAt(EC, EJ, EL, flux), E = st.levels, c = st.coefficients, s = st.s;
    const check = levelsAt(EC, EJ, EL, flux, CHECK_BASIS, s);
    let truncation = 0;
    for (let k = 0; k < LEVELS; k++) truncation = Math.max(truncation, Math.abs(E[k] - check[k]));
    const means = c.map(u => xElement(u, u, s));
    const symmetric = symmetricFlux(flux);
    const dphi = Math.sqrt(Math.max(0, x2Element(c[0], s) - means[0] * means[0]));
    const phi01 = Math.abs(xElement(c[0], c[1], s));
    const f01 = E[1] - E[0];
    const slopeF01 = symmetric ? 0 : -TWO_PI * EL * (means[1] - means[0]);
    return {
      st, levels: E, means: symmetric ? means.map(() => 0) : means, f01, f0k: p.level === 0 ? E[0] : E[p.level] - E[0], slope: slopeF01,
      wells: wells(EJ, EL, flux).length, dphi, phi01, n01: f01 / (8 * EC) * phi01, truncation, check
    };
  }

  // ---------------------------------------------------------------------------
  // Formatting: U+2212 for negatives, never a negative zero
  // ---------------------------------------------------------------------------

  function formatScientific(value, digits = 3) {
    if (!Number.isFinite(value)) throw new RangeError('formatScientific needs a finite value');
    if (value === 0) return '0';
    if (Math.abs(value) === 1) return value < 0 ? MINUS + '1' : '1';
    const [mantissa, exponent] = Math.abs(value).toExponential(digits - 1).split('e'), q = Number(exponent);
    if (q === 0) return (value < 0 ? MINUS : '') + mantissa;
    return `$${value < 0 ? MINUS : ''}${mantissa}\\times10^{${q < 0 ? MINUS : ''}${Math.abs(q)}}$`;
  }
  function formatSignificant(value, digits = 4) {
    if (!Number.isFinite(value)) throw new RangeError('formatSignificant needs a finite value');
    const t = Math.abs(value).toPrecision(digits);
    if (/e/.test(t)) return formatScientific(value, digits);
    if (Number(t) === 0) return t;
    return value < 0 ? MINUS + t : t;
  }
  const SMALL = 1e-2;
  const formatSmall = value => (value !== 0 && Math.abs(value) < SMALL ? formatScientific(value, 4) : formatSignificant(value, 4));
  const CHANGE_FLOOR = 1e-12;
  function formatChange(value) {
    if (!Number.isFinite(value) || value < 0) throw new RangeError('formatChange needs a finite nonnegative value');
    if (value < CHANGE_FLOOR) return `$<10^{${MINUS}12}$`;
    return formatScientific(value, 2);
  }

  function readouts(v, level) {
    const text = {
      'r-f01': formatSmall(v.f01), 'r-f0k': formatSmall(v.f0k), 'r-slope': v.slope === 0 ? '0' : formatSmall(v.slope),
      'r-wells': String(v.wells), 'r-dphi': formatSignificant(v.dphi, 4), 'r-n01': formatSmall(v.n01),
      'r-phi01': formatSmall(v.phi01), 'r-check': formatChange(v.truncation)
    };
    return READOUTS.map(([id, label, field, unit]) => {
      const item = { id, label: label === null ? levelLabel(level) : label, value: text[id] };
      if (field) item[field] = unit;
      return item;
    });
  }
  function summary(params = {}) {
    const p = parameters(params), v = atFlux(p);
    return { params: p.values, EJ: p.EJ, EC: p.EC, EL: p.EL, flux: p.flux, kflux: p.kflux, level: p.level, values: v, readouts: readouts(v, p.level) };
  }

  // ---------------------------------------------------------------------------
  // The plotted data
  // ---------------------------------------------------------------------------

  // The potential panel: U on the plot grid; each level over the intervals where U < E_k; each wavefunction drawn
  // about its level, E_k + amplitude psi_k(phi), between its first and last sample above TAIL of its largest, with one
  // sample more on each side; and its norm over the frame (trapezoid rule)
  function potentialPlot(p, v, frame) {
    const { EJ, EL, flux } = p, psi = wavefunctions(v.st, flux, frame), h = (frame.x[1] - frame.x[0]) / (PHASE_SAMPLES - 1);
    const curve = Array.from({ length: PHASE_SAMPLES }, (_, i) => { const phi = phiAt(frame, i); return [phi, potential(EJ, EL, flux, phi)]; });
    const lines = v.levels.map(E => {
      const pts = [];
      for (const [a, b] of belowIntervals(EJ, EL, flux, E, frame)) { if (pts.length) pts.push(null); pts.push([a, E], [b, E]); }
      return pts;
    });
    const waves = psi.map((w, k) => {
      let peak = 0;
      for (const y of w) peak = Math.max(peak, Math.abs(y));
      let first = 0, last = PHASE_SAMPLES - 1;
      while (first < last && Math.abs(w[first]) < TAIL * peak) first++;
      while (last > first && Math.abs(w[last]) < TAIL * peak) last--;
      first = Math.max(0, first - 1); last = Math.min(PHASE_SAMPLES - 1, last + 1);
      const pts = [];
      for (let j = first; j <= last; j++) pts.push([phiAt(frame, j), v.levels[k] + frame.amplitude * w[j]]);
      return pts;
    });
    const norms = psi.map(w => { let sum = 0; for (let j = 0; j < PHASE_SAMPLES; j++) sum += (j === 0 || j === PHASE_SAMPLES - 1 ? 0.5 : 1) * w[j] * w[j]; return sum * h; });
    return { potential: curve, levels: lines, waves, psi, norms, energies: v.levels.slice() };
  }
  // Everything at one setting
  function compute(params = {}) {
    const s = summary(params), p = parameters(params), sw = sweep(p.EC, p.EJ, p.EL), frame = frames(p.EC, p.EJ, p.EL, sw);
    return { ...s, frame, sweep: sw, potential: potentialPlot(p, s.values, frame) };
  }

  return {
    LAB, MINUS, IDS, RANGES, DEFAULTS, ENERGY_GRID, FLUX_GRID, LEVELS, BASIS, CHECK_BASIS, SWEEP_SAMPLES, SWEEP_STEP, PHASE_SAMPLES,
    AMPLITUDE, TOP_ROOM, BOTTOM_ROOM, TAIL, ACCURACY, READOUTS, READOUT_IDS, SMALL, CHANGE_FLOOR,
    parameters, symmetricFlux, potential, slope, curvature, wells, spreads, trigMatrices, hamiltonian, symmetricEigen, levelsAt, statesAt,
    xElement, x2Element, oddState, hamiltonianFlat, tridiagonal, lowestLevels, sweepFluxAt, sweep, niceStep, frames, phiAt, wavefunctions, belowIntervals, atFlux,
    formatScientific, formatSignificant, formatSmall, formatChange, levelLabel, readouts, summary, potentialPlot, compute
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // Two plots that share one energy axis: on the left the potential U(phi)/h, shaded below, with each level E_k/h
  // dashed where U < E_k and its wavefunction psi_k(phi) drawn about it, positive above the level and negative
  // below; on the right the six levels against the external flux, with the chosen flux dotted and each level marked
  // there. Each level k has one color (the kit's plot roles, in the order of LEVEL_ROLES) and one marker shape (in
  // the order of SHAPES), the same in both plots, in the level buttons and in the legend; the highlighted level is
  // drawn thick, its wavefunction filled lightly between the curve and its level, and its level solid; the others
  // are drawn at QUIET opacity in the potential plot, so that the highlighted state stands out. Color never
  // works alone: the marker shapes, the index labels at the right of the levels plot and the order of the levels
  // (k counts up from the lowest) tell the levels apart in print.
  //
  // Interaction: the four sliders; the level buttons (a radio group: click, or the arrow keys); "Sweep the flux",
  // which moves the flux from 0 to 1 and back (12 s for the round trip) and stops when the flux is set any other way;
  // a click on the potential plot highlights the level nearest the pointer's energy; a click or a horizontal drag on
  // the levels plot sets the flux there and, on the click, highlights the level nearest the pointer. The sweep and
  // the frames depend on E_J, E_C and E_L only and are kept while only the flux or the level changes.
  //
  // Each plot is one SVG drawn at its measured width, one SVG unit per CSS pixel, with 12 px text. Side by side
  // when the plot area is at least SIDE_BY_SIDE px wide (the levels plot then drops its tick numerals and shares
  // the potential plot's), stacked below that.

  const FONT = 12;
  const SUB = 3;
  const MARGIN = Object.freeze({ left: 46, right: 12, top: 18, bottom: 44 });
  const SHARED_LEFT = 8;            // px: the levels plot's left margin when it shares the energy axis
  const LABEL_COLUMN = 24;          // px: the levels plot's right margin, for its index labels
  const LABEL_GAP = 13;             // px between two index labels
  const CELL_GAP = 14;
  const SIDE_BY_SIDE = 600;
  const POTENTIAL_SHARE = 0.62;
  const WIDE = '(min-width: 720px)';
  const NARROW = 420;
  const SVG_NS = 'http://www.w3.org/2000/svg';
  const MINUS = '−';
  const LEVEL_ROLES = Object.freeze(['primary', 'secondary', 'tertiary', 'input', 'accent', 'warning']);
  const SHAPES = Object.freeze(['circle', 'square', 'triangle', 'diamond', 'down', 'plus']);
  const WIDTH = Object.freeze({ potential: 1.75, level: 1, wave: 1.5, highlight: 2.75, curve: 1.5, marker: 1.5 });
  const DASH = Object.freeze({ level: '4 3', marker: '2 3' });
  const SHADE = 0.1, FILL = 0.22;   // fill opacities: below the potential, under the highlighted wavefunction
  const QUIET = 0.6;                // stroke opacity of the levels and wavefunctions not highlighted
  const SWEEP_MS = 12000;

  const HEADER_TITLE = 'The Hamiltonian the lab diagonalizes';
  const HEADER_ROWS = Object.freeze([
    Object.freeze(['Hamiltonian', '\\hat H=4E_C\\hat n^2+U(\\hat\\varphi),\\quad\\hat n=-i\\,\\partial/\\partial\\varphi']),
    Object.freeze(['Potential', 'U(\\varphi)=\\frac{E_L}{2}\\big(\\varphi-\\varphi_{\\mathrm{ext}}\\big)^2-E_J\\cos\\varphi']),
    Object.freeze(['External phase', '\\varphi_{\\mathrm{ext}}=2\\pi\\Phi_{\\mathrm{ext}}/\\Phi_0'])
  ]);

  // Conservative advances in em for the plot text (system sans fonts at 12 px)
  const ADVANCE = (() => {
    const a = { ' ': 0.3, '.': 0.32, ',': 0.32, '/': 0.42, '(': 0.4, ')': 0.4, '−': 0.68, 'φ': 0.72, 'π': 0.7, 'ψ': 0.74, 'Φ': 0.8, i: 0.28, l: 0.28, t: 0.42, r: 0.42 };
    for (const c of '0123456789') a[c] = 0.66;
    return a;
  })();
  const advance = c => (ADVANCE[c] !== undefined ? ADVANCE[c] : c >= 'A' && c <= 'Z' ? 0.74 : 0.62);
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
  function tickText(v) {
    if (Math.abs(v) < 1e-9) return '0';
    const s = String(Number(Math.abs(v).toPrecision(12)));
    return v < 0 ? MINUS + s : s;
  }
  function piText(v) {
    const n = Math.round(v / Math.PI);
    if (n === 0) return '0';
    return (n < 0 ? MINUS : '') + (Math.abs(n) === 1 ? 'π' : `${Math.abs(n)}π`);
  }
  const colorOf = k => `var(--plot-${LEVEL_ROLES[k]})`;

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
  const swatch = (k, w = 26, h = 12) => `<svg xmlns="${SVG_NS}" width="${w}" height="${h}" viewBox="0 0 ${w} ${h}" style="width:${w}px;height:${h}px;flex:0 0 ${w}px;display:inline-block;vertical-align:middle" aria-hidden="true" focusable="false"><path d="M1 ${h / 2}H${w - 1}" stroke="${colorOf(k)}" stroke-width="2" fill="none"/><path d="${shapePath(SHAPES[k], w / 2, h / 2, 4)}" fill="${colorOf(k)}" stroke="var(--panel)" stroke-width="1"/></svg>`;

  // The frame of a plot: its width, margins and the data transforms
  function frameAt(width, height, x, y, left, right) {
    const w = Math.max(1, Math.round(width)), fw = Math.max(40, w - left - right), fh = Math.max(60, Math.round(height));
    const top = MARGIN.top, bottom = top + fh, L = left, R = L + fw;
    return { width: w, height: bottom + MARGIN.bottom, left: L, right: R, top, bottom, fw, fh, X: v => L + fw * (v - x[0]) / (x[1] - x[0]), Y: v => bottom - fh * (v - y[0]) / (y[1] - y[0]) };
  }
  function pathData(points, f) {
    let d = '', pen = false;
    for (const p of points) {
      if (!p) { pen = false; continue; }
      const X = f.X(p[0]), Y = f.Y(p[1]);
      if (!Number.isFinite(X) || !Number.isFinite(Y)) { pen = false; continue; }
      d += `${pen ? 'L' : 'M'}${r2(X)} ${r2(Y)}`;
      pen = true;
    }
    return d;
  }
  function axesMarkup(f, xTicks, yTicks, xTitle, yTitle, numerals) {
    let s = '<g class="plot-axis">';
    for (const [v, text] of xTicks) {
      const x = f.X(v);
      s += `<path d="M${r2(x)} ${f.top}V${f.bottom}" class="plot-grid" fill="none"/>`;
      s += `<text x="${r2(x)}" y="${f.bottom + 17}" text-anchor="middle" font-size="${FONT}" data-tick="x">${esc(text)}</text>`;
    }
    for (const [v, text] of yTicks) {
      const y = f.Y(v);
      s += `<path d="M${f.left} ${r2(y)}H${f.right}" class="plot-grid" fill="none"/>`;
      if (numerals) s += `<text x="${f.left - 6}" y="${r2(y + 4)}" text-anchor="end" font-size="${FONT}" data-tick="y">${esc(text)}</text>`;
    }
    s += `<path d="M${f.left} ${f.top}V${f.bottom}H${f.right}V${f.top}H${f.left}" fill="none"/>`;
    s += `<text x="${r2(f.left + f.fw / 2)}" y="${f.bottom + 36}" text-anchor="middle" font-size="${FONT}" data-axis="x">${svgText(xTitle)}</text>`;
    if (numerals) s += `<text x="0" y="0" text-anchor="middle" font-size="${FONT}" data-axis="y" transform="translate(13 ${r2(f.top + f.fh / 2)}) rotate(-90)">${svgText(yTitle)}</text>`;
    return s + '</g>';
  }
  const line = (id, k, d, width, dash, extra = '') => `<g class="plot-series" data-series="${id}" data-series-kind="line" data-level="${k}" stroke="${k === null ? 'var(--plot-reference)' : colorOf(k)}" stroke-width="${width}" fill="none"${dash ? ` stroke-dasharray="${dash}"` : ''}${extra}><path d="${d}" fill="none"/></g>`;

  // The ticks: phase in multiples of 2 pi (4 pi on a narrow plot), energy at the frame's step, flux in quarters
  function phaseTicks(frame, fw) {
    const n = frame.periods, step = fw / n < 34 ? 4 : 2, out = [];
    for (let m = Math.ceil((1 - n) / step) * step; m <= 1 + n; m += step) out.push([m * Math.PI, piText(m * Math.PI)]);
    return out.filter(([v]) => v >= frame.x[0] - 1e-9 && v <= frame.x[1] + 1e-9);
  }
  function energyTicks(frame) {
    const out = [];
    for (let v = frame.y[0]; v <= frame.y[1] + 1e-9; v += frame.yStep) out.push([v, tickText(v)]);
    return out;
  }
  const FLUX_TICKS = Object.freeze([0, 0.25, 0.5, 0.75, 1].map(v => Object.freeze([v, tickText(v)])));

  // The potential plot
  function potentialMarkup(data, s, f, uid, highlight) {
    const { frame, potential } = data, clip = `${uid}-clip`;
    const curve = pathData(potential.potential, f);
    // the shading below the potential: the curve, then down to the frame's bottom
    const pts = potential.potential.filter(p => Number.isFinite(f.Y(p[1])));
    const shade = pts.length ? `M${r2(f.X(pts[0][0]))} ${f.bottom}` + pts.map(p => `L${r2(f.X(p[0]))} ${r2(Math.max(f.top - 2, f.Y(p[1])))}`).join('') + `L${r2(f.X(pts[pts.length - 1][0]))} ${f.bottom}Z` : '';
    let body = `<path class="plot-shade" d="${shade}" fill="var(--plot-reference)" fill-opacity="${SHADE}" stroke="none"/>`;
    body += line('potential', null, curve, WIDTH.potential, null);
    const order = [...potential.waves.keys()].filter(k => k !== highlight).concat([highlight]);
    for (const k of order) {
      const on = k === highlight, E = potential.energies[k], wave = potential.waves[k];
      if (on && wave.length) {
        const fill = `M${r2(f.X(wave[0][0]))} ${r2(f.Y(E))}` + wave.map(p => `L${r2(f.X(p[0]))} ${r2(f.Y(p[1]))}`).join('') + `L${r2(f.X(wave[wave.length - 1][0]))} ${r2(f.Y(E))}Z`;
        body += `<path class="plot-shade" data-fill="${k}" d="${fill}" fill="${colorOf(k)}" fill-opacity="${FILL}" stroke="none"/>`;
      }
      const quiet = on ? '' : ` stroke-opacity="${QUIET}"`;
      body += line(`level-${k}`, k, pathData(potential.levels[k], f), on ? WIDTH.curve : WIDTH.level, on ? null : DASH.level, quiet);
      body += line(`wave-${k}`, k, pathData(wave, f), on ? WIDTH.highlight : WIDTH.wave, null, quiet);
    }
    // the parabola's center phi_ext: a triangle in the top margin, labeled
    const xe = f.X(2 * Math.PI * s.flux);
    const cap = `<g class="plot-annotation" data-mark="phi-ext"><path d="M${r2(xe - 4.5)} ${f.top - 9}H${r2(xe + 4.5)}L${r2(xe)} ${f.top - 1}Z" fill="var(--plot-reference)" stroke="none"/>` +
      `<text x="${r2(Math.min(f.right - 4, Math.max(f.left + 4, xe + 7)))}" y="${f.top - 5}" text-anchor="${xe + 7 + 40 > f.right ? 'end' : 'start'}" font-size="${FONT - 1}" fill="var(--muted)">${svgText('φ_{ext}')}</text></g>`;
    // the highlighted level's label: psi_k at the right end of its level, on a halo
    const lev = potential.levels[highlight].filter(Boolean), E = potential.energies[highlight];
    let label = '';
    if (lev.length && Number.isFinite(f.Y(E)) && f.Y(E) > f.top + 8) {
      const text = `ψ_{${highlight}}`, w = textWidth(text);
      let x = f.X(lev[lev.length - 1][0]) + 5;
      if (x + w > f.right - 2) x = f.X(lev[0][0]) - 5 - w;
      x = Math.max(f.left + 2, Math.min(f.right - 2 - w, x));
      label = `<g class="plot-annotation" data-label="highlight"><text x="${r2(x)}" y="${r2(f.Y(E) - 5)}" font-size="${FONT}" fill="${colorOf(highlight)}" stroke="var(--panel)" stroke-width="3" stroke-linejoin="round" paint-order="stroke">${svgText(text)}</text></g>`;
    }
    const ticks = axesMarkup(f, phaseTicks(frame, f.fw), energyTicks(frame), 'φ (rad)', 'U/h and E_{k}/h (GHz)', true);
    return `<defs><clipPath id="${clip}"><rect x="${f.left}" y="${f.top}" width="${f.fw}" height="${f.fh}"/></clipPath></defs>${ticks}<g clip-path="url(#${clip})">${body}</g>${cap}${label}`;
  }

  // Index labels in the right margin at the levels' energies at one flux quantum (where every curve ends), pushed
  // apart to LABEL_GAP and kept inside the frame, each with a short leader where it moved
  function labelColumn(ends, f) {
    const items = ends.map((E, k) => ({ k, want: f.Y(E) })).sort((a, b) => b.want - a.want);
    const lo = f.top + 6, hi = f.bottom - 4;
    for (const it of items) it.y = Math.min(hi, Math.max(lo, it.want));
    for (let pass = 0; pass < 40; pass++) {
      let moved = false;
      for (let i = 1; i < items.length; i++) {
        const a = items[i - 1], b = items[i];
        if (a.y - b.y < LABEL_GAP) { const mid = (a.y + b.y) / 2; a.y = mid + LABEL_GAP / 2; b.y = mid - LABEL_GAP / 2; moved = true; }
      }
      for (const it of items) it.y = Math.min(hi, Math.max(lo, it.y));
      if (!moved) break;
    }
    return items.sort((a, b) => a.k - b.k);
  }
  function levelsMarkup(data, s, f, uid, highlight, shared) {
    const { frame, sweep } = data, clip = `${uid}-clip`;
    let body = '';
    const order = [...sweep.curves.keys()].filter(k => k !== highlight).concat([highlight]);
    for (const k of order) body += line(`curve-${k}`, k, pathData(sweep.curves[k], f), k === highlight ? WIDTH.highlight : WIDTH.curve, null);
    const xm = f.X(s.flux);
    body += line('marker', null, `M${r2(xm)} ${f.top}V${f.bottom}`, WIDTH.marker, DASH.marker);
    let marks = '';
    for (const k of order) {
      const y = f.Y(s.values.levels[k]);
      if (y < f.top - 1 || y > f.bottom + 1) continue;
      marks += `<path data-mark="level-${k}" d="${shapePath(SHAPES[k], xm, y, k === highlight ? 5.5 : 4.2)}" fill="${colorOf(k)}" stroke="var(--panel)" stroke-width="1"/>`;
    }
    const cap = `<path d="M${r2(xm - 4.5)} ${f.top - 9}H${r2(xm + 4.5)}L${r2(xm)} ${f.top - 1}Z" fill="var(--plot-reference)" stroke="none"/>`;
    const ends = sweep.curves.map(c => c[c.length - 1][1]), column = labelColumn(ends, f);
    let labels = '';
    for (const it of column) {
      const yEnd = f.Y(ends[it.k]);
      if (yEnd < f.top - 1 || yEnd > f.bottom + 1) continue;
      if (Math.abs(it.y - yEnd) > 2) labels += `<path d="M${f.right} ${r2(yEnd)}L${f.right + 5} ${r2(it.y)}" stroke="${colorOf(it.k)}" stroke-width="1" fill="none"/>`;
      labels += `<text x="${f.right + 7}" y="${r2(it.y + 4)}" font-size="${FONT}" font-weight="${it.k === highlight ? 700 : 400}" fill="${colorOf(it.k)}" data-index="${it.k}">${it.k}</text>`;
    }
    const ticks = axesMarkup(f, FLUX_TICKS, energyTicks(frame), 'Φ_{ext}/Φ_{0}', 'E_{k}/h (GHz)', !shared);
    return `<defs><clipPath id="${clip}"><rect x="${f.left}" y="${f.top}" width="${f.fw}" height="${f.fh}"/></clipPath></defs>${ticks}<g clip-path="url(#${clip})">${body}</g>` +
      `<g class="plot-annotation" data-mark="flux">${cap}${marks}</g><g class="plot-annotation" data-labels="levels">${labels}</g>`;
  }

  const legendItem = (sample, text) => `<span class="legend-item"><svg xmlns="${SVG_NS}" width="26" height="12" viewBox="0 0 26 12" style="width:26px;height:12px;flex:0 0 26px;display:inline-block" aria-hidden="true" focusable="false">${sample}</svg><span>${htmlText(text)}</span></span>`;
  function legendMarkup(amplitude) {
    return legendItem(`<path d="M1 3Q13 13 25 3V12H1Z" fill="var(--plot-reference)" fill-opacity="${SHADE}" stroke="none"/><path d="M1 3Q13 13 25 3" stroke="var(--plot-reference)" stroke-width="${WIDTH.potential}" fill="none"/>`, 'potential U/h, shaded below') +
      legendItem(`<path d="M1 6H25" stroke="var(--muted)" stroke-width="1" stroke-dasharray="${DASH.level}" fill="none"/>`, 'level E_{k}/h, dashed where U < E_{k}') +
      legendItem(`<path d="M1 6C5 -1 9 -1 13 6S21 13 25 6" stroke="var(--muted)" stroke-width="${WIDTH.wave}" fill="none"/>`, `ψ_{k}(φ) about its level, ${String(Number(amplitude.toPrecision(3)))} GHz per rad^−1/2`) +
      legendItem(`<path d="M13 0V12" stroke="var(--plot-reference)" stroke-width="${WIDTH.marker}" stroke-dasharray="${DASH.marker}" fill="none"/>`, 'chosen flux (dotted)');
  }

  StudyLab.register('fluxonium-spectrum', function mount(root, ctx) {
    const model = ctx.model;
    const doc = root.ownerDocument || document;
    const make = (tag, parent, className) => {
      const e = doc.createElement(tag);
      if (className) e.className = className;
      if (parent) parent.appendChild(e);
      return e;
    };
    const param = id => ctx.card.parameters.find(p => p.id === id);
    const host = typeof window !== 'undefined' ? window : null;

    // The equation display
    const definition = make('section', root, 'lab-state-definition');
    Object.assign(definition.style, { padding: '16px 20px', minWidth: '0', fontSize: '14px' });
    definition.setAttribute('aria-label', HEADER_TITLE);
    const definitionTitle = make('strong', definition);
    definitionTitle.textContent = HEADER_TITLE;
    const definitionRows = make('div', definition);
    Object.assign(definitionRows.style, { display: 'flex', flexWrap: 'wrap', alignItems: 'center', columnGap: '28px', maxWidth: '100%' });
    const rows = HEADER_ROWS.map(([name, tex]) => {
      const row = make('div', definitionRows);
      Object.assign(row.style, { flex: '0 1 auto', minWidth: '0', maxWidth: '100%', overflowX: 'auto', paddingRight: '2px' });
      row.setAttribute('tabindex', '0');
      row.setAttribute('role', 'group');
      row.setAttribute('aria-label', name);
      row.innerHTML = ctx.tex(tex, { display: true });
      return row;
    });

    const layout = ctx.layout(root);

    // The controls: four sliders, the sweep button after the flux, the level buttons, the presets and Defaults
    const sliders = {};
    for (const id of ['EJ', 'EC', 'EL', 'flux']) sliders[id] = ctx.controls.slider(layout.controls, param(id));
    const sweepBar = make('div', layout.controls, 'presets');
    const sweepButton = ctx.controls.button(sweepBar, { label: 'Sweep the flux', onClick: () => toggleSweep() });
    sweepButton.setAttribute('aria-pressed', 'false');
    const levelSpec = param('level');
    const levelBox = make('div', layout.controls, 'lab-control lab-control-segmented');
    const levelLabel = make('span', levelBox, 'control-label');
    levelLabel.textContent = levelSpec.label;
    levelLabel.id = `${ctx.id}-level-label`;
    if (levelSpec.meaning) levelBox.title = String(levelSpec.meaning).replace(/\$/g, '');
    const levelRow = make('div', levelBox, 'lab-segments');
    levelRow.setAttribute('role', 'radiogroup');
    levelRow.setAttribute('aria-labelledby', levelLabel.id);
    Object.assign(levelRow.style, { display: 'flex', flexWrap: 'wrap', gap: '4px' });
    const levelButtons = Array.from({ length: model.LEVELS }, (_, k) => {
      const b = ctx.controls.button(levelRow, { label: String(k), onClick: () => ctx.state.set('level', k) });
      b.setAttribute('role', 'radio');
      b.setAttribute('aria-label', `level ${k}`);
      b.innerHTML = `${swatch(k, 16, 12)}<span>${k}</span>`;
      Object.assign(b.style, { display: 'inline-flex', alignItems: 'center', gap: '3px', padding: '4px 6px', fontSize: '12px' });
      if (typeof b.addEventListener === 'function') b.addEventListener('keydown', event => {
        const step = { ArrowRight: 1, ArrowDown: 1, ArrowLeft: -1, ArrowUp: -1 }[event.key];
        let next = step === undefined ? null : (k + step + model.LEVELS) % model.LEVELS;
        if (event.key === 'Home') next = 0;
        if (event.key === 'End') next = model.LEVELS - 1;
        if (next === null) return;
        if (typeof event.preventDefault === 'function') event.preventDefault();
        ctx.state.set('level', next);
        if (typeof levelButtons[next].focus === 'function') levelButtons[next].focus();
      });
      return b;
    });
    const bar = make('div', layout.controls, 'presets');
    const presetButtons = (ctx.card.presets || []).map(p => {
      const b = ctx.controls.button(bar, { label: p.label, onClick: () => { stopSweep(); ctx.state.applyPreset(p.id); } });
      b.title = p.shows || '';
      return b;
    });
    const defaultsButton = ctx.controls.button(bar, { label: 'Defaults', onClick: () => { stopSweep(); ctx.state.reset(); } });

    // The plots
    const grid = make('div', layout.plots, 'lab-plot-row');
    Object.assign(grid.style, { display: 'flex', flexWrap: 'wrap', gap: `0 ${CELL_GAP}px`, alignItems: 'flex-start' });
    const outputs = ctx.card.outputs || [];
    const plots = ['potential', 'flux'].map(id => {
      const cell = make('div', grid, 'lab-plot-cell');
      Object.assign(cell.style, { minWidth: '0', flex: '0 0 auto' });
      const figure = make('figure', cell, 'study-plot');
      Object.assign(figure.style, { overflowX: 'hidden', margin: '10px 0 4px' });
      const caption = make('figcaption', figure, 'plot-title');
      const title = (outputs.find(o => o.id === id) || {}).title || id;
      caption.innerHTML = String(title).split(/(\$[^$]+\$)/).map(part => (/^\$[^$]+\$$/.test(part) ? ctx.tex(part.slice(1, -1)) : esc(part))).join('');
      const holder = make('div', figure, 'plot-svg');
      return { id, cell, figure, caption, holder, title, width: 0, svg: null, frame: null };
    });
    const legend = make('div', layout.plots, 'plot-legend');
    legend.style.fontSize = '12px';
    const widthOf = node => (node && typeof node.getBoundingClientRect === 'function' ? node.getBoundingClientRect().width : 0);

    // Data: the sweep and the frames for the energies, the values and the potential plot for the flux
    let destroyed = false, last = null, data = null, shown = null, rowWidth = 0;
    const memo = new Map();
    function cached(id, key, compute) {
      const hit = memo.get(id);
      if (hit && hit.key === key) return hit.value;
      const value = compute();
      memo.set(id, { key, value });
      return value;
    }
    function dataFor(s) {
      const energies = cached('energies', `${s.EJ}|${s.EC}|${s.EL}`, () => {
        const sweep = model.sweep(s.EC, s.EJ, s.EL);
        return { sweep, frame: model.frames(s.EC, s.EJ, s.EL, sweep) };
      });
      const potential = cached('potential', `${s.EJ}|${s.EC}|${s.EL}|${s.kflux}`, () => model.potentialPlot(s, s.values, energies.frame));
      return { ...energies, potential };
    }
    function layoutCells() {
      const W = Math.round(widthOf(grid) || widthOf(layout.plots) || 640);
      const side = W >= SIDE_BY_SIDE;
      const a = side ? Math.round((W - CELL_GAP) * POTENTIAL_SHARE) : W, b = side ? W - CELL_GAP - a : W;
      plots[0].cell.style.width = `${a}px`; plots[1].cell.style.width = `${b}px`;
      return { W, side, widths: [a, b] };
    }
    function render() {
      if (!data || destroyed) return;
      const { W, side, widths } = layoutCells();
      rowWidth = W;
      const lw = widths[0], fwPotential = Math.max(40, lw - MARGIN.left - MARGIN.right);
      const height = Math.round(Math.min(380, Math.max(220, fwPotential * (side ? 0.78 : 0.72))));
      const highlight = last.level;
      const fP = frameAt(lw, height, data.frame.x, data.frame.y, MARGIN.left, MARGIN.right);
      const fL = frameAt(widths[1], height, [0, 1], data.frame.y, side ? SHARED_LEFT : MARGIN.left, LABEL_COLUMN);
      const svgs = [
        `<svg xmlns="${SVG_NS}" viewBox="0 0 ${fP.width} ${fP.height}" width="100%" role="img" aria-label="${esc(plots[0].title)}" data-output="potential">${potentialMarkup(data, last, fP, `${ctx.id}-potential`, highlight)}</svg>`,
        `<svg xmlns="${SVG_NS}" viewBox="0 0 ${fL.width} ${fL.height}" width="100%" role="img" aria-label="${esc(plots[1].title)}" data-output="flux" style="touch-action:pan-y;cursor:crosshair">${levelsMarkup(data, last, fL, `${ctx.id}-levels`, highlight, side)}</svg>`
      ];
      [fP, fL].forEach((f, i) => {
        const p = plots[i];
        p.width = widths[i]; p.frame = f;
        if (svgs[i] !== p.svg) { p.holder.innerHTML = svgs[i]; p.svg = svgs[i]; }
      });
      const legendHtml = legendMarkup(data.frame.amplitude);
      if (legend.innerHTML !== legendHtml) legend.innerHTML = legendHtml;
      legend.style.flexDirection = W < NARROW ? 'column' : 'row';
    }

    // Pointer: data coordinates of an event on a plot
    function pointerAt(p, event) {
      const svg = p.holder.firstChild || p.holder.firstElementChild;
      if (!svg || typeof svg.getBoundingClientRect !== 'function' || !p.frame) return null;
      const r = svg.getBoundingClientRect(), f = p.frame, k = r.width ? f.width / r.width : 1;
      const x = (event.clientX - r.left) * k, y = (event.clientY - r.top) * k;
      return { x, y, f };
    }
    const nearestLevel = (energies, E) => energies.reduce((best, v, k) => (Math.abs(v - E) < Math.abs(energies[best] - E) ? k : best), 0);
    const energyAt = (f, y) => data.frame.y[0] + (f.bottom - y) * (data.frame.y[1] - data.frame.y[0]) / f.fh;
    const fluxAt = (f, x) => Math.min(1, Math.max(0, (x - f.left) / f.fw));
    let dragging = false;
    const listeners = [];
    const listen = (node, type, fn) => { if (node && typeof node.addEventListener === 'function') { node.addEventListener(type, fn); listeners.push([node, type, fn]); } };
    listen(plots[0].holder, 'click', event => {
      const at = pointerAt(plots[0], event);
      if (!at || !last) return;
      ctx.state.set('level', nearestLevel(last.values.levels, energyAt(at.f, at.y)));
    });
    listen(plots[1].holder, 'pointerdown', event => {
      const at = pointerAt(plots[1], event);
      if (!at || !last || at.x < at.f.left - 4 || at.x > at.f.right + 4) return;
      stopSweep();
      dragging = true;
      if (typeof plots[1].holder.setPointerCapture === 'function' && event.pointerId !== undefined) { try { plots[1].holder.setPointerCapture(event.pointerId); } catch (e) { /* no capture */ } }
      const flux = Math.round(fluxAt(at.f, at.x) * model.FLUX_GRID) / model.FLUX_GRID;
      const i = Math.round(flux / model.SWEEP_STEP), E = energyAt(at.f, at.y);
      ctx.state.set('level', nearestLevel(data.sweep.curves.map(c => c[i][1]), E));
      ctx.state.set('flux', flux);
    });
    listen(plots[1].holder, 'pointermove', event => {
      if (!dragging) return;
      const at = pointerAt(plots[1], event);
      if (at) ctx.state.set('flux', Math.round(fluxAt(at.f, at.x) * model.FLUX_GRID) / model.FLUX_GRID);
    });
    for (const type of ['pointerup', 'pointercancel']) listen(plots[1].holder, type, () => { dragging = false; });

    // The sweep: the flux from 0 to 1 and back, on the slider's grid; stopped when the flux is set any other way
    let animating = false;
    const animation = typeof ctx.animate === 'function' ? ctx.animate({
      duration: SWEEP_MS, loop: true,
      onFrame(t) {
        const f = t < 0.5 ? 2 * t : 2 - 2 * t, flux = Math.round(f * model.FLUX_GRID) / model.FLUX_GRID;
        if (flux === ctx.state.get('flux')) return;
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
      if (!animation) return;
      if (animation.playing) { stopSweep(); return; }
      animation.seek(Math.min(0.5, Math.max(0, ctx.state.get('flux') / 2)));
      animation.play();
      showSweep(true);
    }
    listen(sliders.flux, 'input', stopSweep);
    listen(sliders.flux, 'pointerdown', stopSweep);

    const observers = [];
    if (typeof ResizeObserver === 'function') {
      const o = new ResizeObserver(() => { if (!destroyed && Math.round(widthOf(grid)) !== rowWidth) render(); });
      o.observe(grid);
      observers.push(o);
    }
    const onResize = () => { if (!destroyed && Math.round(widthOf(grid) || widthOf(layout.plots)) !== rowWidth) render(); };
    if (!observers.length && host && typeof host.addEventListener === 'function') host.addEventListener('resize', onResize);
    const wide = host && typeof host.matchMedia === 'function' ? host.matchMedia(WIDE) : null;
    function columns() {
      const group = layout.readouts && typeof layout.readouts.querySelector === 'function' ? layout.readouts.querySelector(':scope > .readout-items') : null;
      if (group) Object.assign(group.style, { display: 'grid', gridTemplateColumns: wide && wide.matches ? 'repeat(2, minmax(0, 1fr))' : 'minmax(0, 1fr)', gap: '14px 20px' });
    }
    let previousFlux = null;
    function draw() {
      if (destroyed) return;
      const s = model.summary(ctx.state.all());
      if (previousFlux !== null && s.flux !== previousFlux && !animating) stopSweep();
      previousFlux = s.flux;
      last = s;
      data = dataFor(s);
      for (const [k, b] of levelButtons.entries()) {
        const on = k === s.level;
        b.setAttribute('aria-checked', String(on));
        b.tabIndex = on ? 0 : -1;
        Object.assign(b.style, { borderColor: on ? colorOf(k) : '', fontWeight: on ? '700' : '400', boxShadow: on ? `inset 0 0 0 1px ${colorOf(k)}` : 'none' });
      }
      render();
      ctx.readouts(layout.readouts, s.readouts);
      columns();
    }

    const unsubscribe = ctx.state.onChange(draw);
    if (wide && typeof wide.addEventListener === 'function') wide.addEventListener('change', columns);
    draw();
    return {
      destroy() {
        destroyed = true;
        stopSweep();
        unsubscribe();
        for (const o of observers) o.disconnect();
        for (const [node, type, fn] of listeners) node.removeEventListener(type, fn);
        if (host && typeof host.removeEventListener === 'function') host.removeEventListener('resize', onResize);
        if (wide && typeof wide.removeEventListener === 'function') wide.removeEventListener('change', columns);
        last = null;
      },
      // For the checks
      resize: onResize, toggleSweep, stopSweep, pointerAt,
      plots, legend, levelButtons, sweepButton, presetButtons, defaultsButton, sliders, memo, animation,
      HEADER_TITLE, HEADER_ROWS, MARGIN, FONT, LEVEL_ROLES, SHAPES, WIDTH, DASH, SIDE_BY_SIDE, SWEEP_MS,
      textWidth, plain, svgText, htmlText, tickText, piText, shapePath, frameAt, phaseTicks, energyTicks, labelColumn,
      definition: { section: definition, title: definitionTitle, rows },
      get last() { return last; },
      get data() { return data; },
      get playing() { return Boolean(animation && animation.playing); }
    };
  });
})();

}).call(window);
