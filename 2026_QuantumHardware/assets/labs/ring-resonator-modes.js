/* ring-resonator-modes: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['ring-resonator-modes'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // The TE modes of a symmetric dielectric slab and the resonances of a ring made from its fundamental mode.
  //
  // The slab: a core of index n_1 and thickness d in a cladding of index n_2 = 1.44, uniform along y, TE modes
  // only, material indices independent of frequency. With k_0 = omega/c_0 and V = (1/2) k_0 d sqrt(n_1^2 - n_2^2),
  // branch j = 0, 1, 2, ... exists only for V > j pi/2, its parity that of j. On branch j the root u lies in the
  // open interval j pi/2 < u < min((j + 1) pi/2, V) and is found by bisection of
  //   u sin u - w cos u        (even j)      or      -u cos u - w sin u        (odd j),      w = sqrt(V^2 - u^2),
  // the guidance conditions w = u tan u and w = -u cot u multiplied by cos u or sin u, with the same roots there.
  // The bisection stops when the bracket is narrower than 4e-16 u or its endpoints are adjacent doubles; a root
  // with w <= 0 is never returned. Then n_eff^2 = n_1^2 - (2u/k_0 d)^2, k_x = 2u/d, gamma = 2w/d and
  // beta(omega) = n_eff(omega) omega/c_0.
  //
  // The profile of mode j: e_y = cos(k_x x) (even) or sin(k_x x) (odd) for |x| <= d/2, and
  // e_y = cos(u) exp(-gamma(|x| - d/2)) or sgn(x) sin(u) exp(-gamma(|x| - d/2)) outside, which makes e_y and
  // de_y/dx continuous at the core faces. The core holds a peak where |cos| or |sin| is 1, and the cladding value
  // never exceeds the value at the face, so max|e_y| = 1 with e_y(0) > 0 (even) or e_y > 0 just right of x = 0
  // (odd).
  //
  // Derivatives of beta of the fundamental mode by five-point differences with h = 2e-4 omega:
  //   beta_1 = [beta(omega - 2h) - 8 beta(omega - h) + 8 beta(omega + h) - beta(omega + 2h)]/(12 h),
  //   beta_2 = [-beta(omega - 2h) + 16 beta(omega - h) - 30 beta(omega) + 16 beta(omega + h) - beta(omega + 2h)]/(12 h^2),
  // so n_g = c_0 beta_1. The waveguide readouts and the curves are at the free-space wavelength 1550 nm.
  //
  // The ring: L = 2 pi R; the central mode l_0 = floor(beta(omega_c) L/2 pi + 1/2) at omega_c = 2 pi c_0/1550 nm.
  // The resonances omega_l, l = l_0 - 10 .. l_0 + 10, solve beta(omega) L = 2 pi l: the bracket
  // [omega_g - Omega_g/2, omega_g + Omega_g/2] about the linear estimate omega_g = omega_c + (l - beta(omega_c) L/2 pi)
  // Omega_g, Omega_g = 2 pi/(beta_1 L) at omega_c, is widened by Omega_g/2 on the failing side until the residual
  // changes sign; each Newton step takes the five-point beta_1 as the slope and is replaced by bisection when it
  // leaves the bracket. The iteration stops when |beta L/2 pi - l| <= 16 eps l (eps = 2^-52), when the bracket's
  // endpoints are adjacent doubles, or when an iterate repeats; after 100 iterations the solve throws.
  // Formula values with beta_1 and beta_2 at the resonance omega_0 of mode l_0:
  //   Omega = 2 pi/(beta_1 L) (27.17),   zeta_2 = -(beta_2/beta_1^3)(2 pi/L)^2 (27.20);
  // exact values from the roots: the forward spacing omega_{l0+1} - omega_{l0}, the backward spacing
  // omega_{l0} - omega_{l0-1}, their mean (omega_{l0+1} - omega_{l0-1})/2 and the second difference
  // omega_{l0+1} - 2 omega_{l0} + omega_{l0-1} (kept for the checks, not shown on the page); and the departure
  // D_mu = omega_{l0+mu} - omega_0 - mu Omega of each of the 21 roots from the evenly spaced comb, beside the
  // second-order term (1/2) zeta_2 mu^2.
  //
  // Loss: a dB/cm gives the power attenuation alpha = 10 a ln 10 per meter; the propagation constant is
  // beta_r + i alpha/2, so the power falls as exp(-2 Im(beta) z) = exp(-alpha z); the imaginary part of the
  // resonance condition gives (kappa/2) beta_1 = Im(beta), so kappa = alpha/beta_1 = alpha v_g with beta_1 at
  // omega_0, and Q = omega_0/kappa.
  //
  // The panels. The plane of u and w: the branches w = u tan u (even j) and w = -u cot u (odd j) on
  // j pi/2 < u < (j + 1) pi/2, cut where they leave the frame 0 <= u, w <= 5.5, the quarter circle u^2 + w^2 = V^2
  // and the crossings (u_j, w_j) of the guided modes. The spectrum: the five lines l_0 - 2 .. l_0 + 2 as the sum
  // of 1/(1 + [2(nu - nu_l)/(kappa/2 pi)]^2), the power spectrum of each decaying amplitude, in dB, cut at -60 dB,
  // over a span of +-F GHz with F the smallest of 1, 1.2, 1.5, 2, 2.5, 3, 4, 5, 6 or 8 times a power of ten
  // holding 2.5 free spectral ranges; sampled on a uniform grid and at offsets of kappa/4 pi times powers of the
  // square root of 2 about each line, so that every line's top and skirt are drawn. One resonance: the central
  // line on a linear scale over a half span of 10, 20, 50, ... or 10000 MHz (1, 2, 5 steps, ZOOM_FRAMES_MHZ), the smallest
  // holding 1.5 kappa/2 pi. The
  // departures: D_mu/2 pi and (1/2) zeta_2 mu^2/2 pi in MHz over a symmetric frame of 1, 2 or 5 times a power of
  // ten holding the dots and +-kappa/2 pi with a tenth to spare, in GHz from 1000 MHz on.
  //
  // Pure arithmetic: no DOM, no storage, no clock and no randomness. The curves against the thickness depend on
  // the core index alone and are kept for each core index computed; the result is the same either way.

  const MINUS = '−';

  // Physical constants and the fixed setting
  const C0 = 299792458;                     // m/s, exact
  const N_CLAD = 1.44;                      // the cladding index n_2
  const LAMBDA_C_NM = 1550;                 // nm: the free-space wavelength of the waveguide readouts
  const UM_PER_M = 1e6;
  const NM_PER_M = 1e9;
  const FS2_PER_MM = 1e-27;                 // s^2/m in one fs^2/mm
  const HZ_PER_GHZ = 1e9;
  const HZ_PER_MHZ = 1e6;

  // The numerics
  const STEP_FRACTION = 2e-4;               // the five-point step h = STEP_FRACTION omega
  const BISECT_REL = 4e-16;                 // the slab bisection stops below a bracket of BISECT_REL u
  const BISECT_MAX = 200;                   // bisection steps at most (the two stops come first)
  const EPS = 2.220446049250313e-16;        // 2^-52
  const RING_STOP_ULPS = 16;                // |beta L/2 pi - l| <= RING_STOP_ULPS EPS l stops the ring iteration
  const RING_MAX_ITER = 100;                // iterations at most, after which the solve throws
  const RING_WIDEN_MAX = 100;               // widenings of the starting bracket at most
  const RING_MU = [-2, 2];                  // the resonances l_0 - 2 .. l_0 + 2 of the spectrum
  const COMB_MU = [-10, 10];                // the resonances l_0 - 10 .. l_0 + 10 of the departure panel

  // The controls
  const IDS = ['d', 'n1', 'R', 'loss'];
  const D_RANGE = [0.20, 1.40];             // µm
  const D_STEP = 0.01;                      // µm
  const N1_RANGE = [1.80, 2.30];
  const N1_STEP = 0.01;
  const R_RANGE = [20, 1000];               // µm, a logarithmic slider
  const LOSS_RANGE = [0.01, 3];             // dB/cm, a logarithmic slider
  const DEFAULTS = { d: 0.60, n1: 2.14, R: 100, loss: 0.10 };

  // Fixed frames and grids
  const D_GRID = [0.20, 1.40, 0.01];        // µm: the thicknesses of the two curves, first, last and step
  const PROFILE_X_FRAME = [-2.5, 2.5];      // µm
  const PROFILE_Y_FRAME = [-1.1, 1.1];
  const PROFILE_STEP_UM = 0.0125;           // µm between profile samples; the core faces are added
  const INDEX_FRAME = [1.40, 2.40];
  const GVD_FRAME = [-150, 450];            // fs^2/mm
  const GVD_INSET = [0.86, 210];            // µm and fs^2/mm: the lower-left corner of the overview inset, to the frame's top right
  const UW_FRAME = [0, 5.5];                // u and w: the plane of the slab conditions (V reaches 5.089)
  const UW_BRANCHES = 4;                    // the branches j = 0 .. 3 drawn
  const UW_SAMPLES = 120;                   // points of each branch
  const CIRCLE_SAMPLES = 90;                // segments of the quarter circle
  const SPECTRUM_FLOOR_DB = -60;            // dB: the spectrum is cut below this level
  const SPECTRUM_TOP_DB = 14;               // dB: the frame's top, with room for the mode labels
  const SPECTRUM_HOLD = 2.5;                // the half span holds this many free spectral ranges
  const SPECTRUM_STEPS = [1, 1.2, 1.5, 2, 2.5, 3, 4, 5, 6, 8];   // the half span: one of these times a power of ten, GHz
  const SPECTRUM_GRID = 600;                // uniform intervals across the span
  const SPECTRUM_OFFSETS = 46;              // offsets kappa/4 pi times 2^(k/2), k = -4 .. 41, on each side of each line
  const ZOOM_FRAMES_MHZ = [10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000];   // the half spans of One resonance: 1, 2, 5 steps
  const ZOOM_HOLD = 1.5;                    // the half span holds this many linewidths
  const ZOOM_SAMPLES = 400;                 // intervals across the zoom
  const ZOOM_Y_FRAME = [0, 1.1];
  const DEPARTURE_X_FRAME = [-10.5, 10.5];
  const DEPARTURE_STEPS = [1, 2, 5];        // the half span: one of these times a power of ten
  const DEPARTURE_FILL = 0.9;               // the dots and the band fill at most this fraction of the half span
  const DEPARTURE_GHZ_FROM = 1000;          // MHz: from this half span on, the departure axis is in GHz
  const DEPARTURE_STEP_MU = 0.05;           // the step of the second-order curve in mu

  // The note on the bend: a ring this small built from a weakly confined guide
  const BEND_NOTE_R_UM = 50;                // µm
  const BEND_NOTE_DN = 0.2;                 // n_eff - n_2 below this

  // The readouts
  const SIG_DIGITS = 4;
  const SPACING_DIGITS = 7;
  const INDEX_DECIMALS = 4;
  const LAMBDA_DECIMALS = 3;
  const V_DECIMALS = 3;
  const CURVE_CACHE_SIZE = 64;              // core indices whose curves are kept

  for (const a of [RING_MU, COMB_MU, IDS, D_RANGE, N1_RANGE, R_RANGE, LOSS_RANGE, D_GRID, PROFILE_X_FRAME, PROFILE_Y_FRAME, INDEX_FRAME, GVD_FRAME,
    UW_FRAME, SPECTRUM_STEPS, ZOOM_FRAMES_MHZ, ZOOM_Y_FRAME, DEPARTURE_X_FRAME, DEPARTURE_STEPS, GVD_INSET]) Object.freeze(a);
  Object.freeze(DEFAULTS);

  const TWO_PI = 2 * Math.PI;
  const OMEGA_C = TWO_PI * C0 / (LAMBDA_C_NM / NM_PER_M);   // rad/s at 1550 nm
  const RANGES = Object.freeze({ d: D_RANGE, n1: N1_RANGE, R: R_RANGE, loss: LOSS_RANGE });

  // ---------------------------------------------------------------------------
  // Parameters
  // ---------------------------------------------------------------------------

  // The four knobs, checked: a value of the wrong type is a TypeError, a value that is not finite or lies outside
  // its range a RangeError; a thickness or index between the 0.01 steps is accepted
  function parameters(params) {
    if (params === null || typeof params !== 'object' || Array.isArray(params)) throw new TypeError('parameters must be an object');
    for (const key of Object.keys(params)) if (!Object.hasOwn(DEFAULTS, key)) throw new RangeError(`Unknown parameter ${key}`);
    const p = { ...DEFAULTS, ...params };
    for (const key of IDS) {
      const v = p[key], [lo, hi] = RANGES[key];
      if (typeof v !== 'number') throw new TypeError(`${key} must be a number`);
      if (!Number.isFinite(v) || v < lo || v > hi) throw new RangeError(`${key} must lie from ${lo} to ${hi}, not ${v}`);
    }
    return { d: p.d, n1: p.n1, R: p.R, loss: p.loss };
  }

  // ---------------------------------------------------------------------------
  // The slab
  // ---------------------------------------------------------------------------

  // V = (1/2) k_0 d sqrt(n_1^2 - n_2^2), with d in µm and omega in rad/s
  function vNumber(n1, dUm, omega) {
    return 0.5 * (omega / C0) * (dUm / UM_PER_M) * Math.sqrt(n1 * n1 - N_CLAD * N_CLAD);
  }
  // The residual of branch j at u: u sin u - w cos u (even j) or -u cos u - w sin u (odd j)
  function residual(j, V, u) {
    const w = Math.sqrt(Math.max(0, V * V - u * u));
    return j % 2 === 0 ? u * Math.sin(u) - w * Math.cos(u) : -u * Math.cos(u) - w * Math.sin(u);
  }
  // The root of branch j by bisection on the open interval j pi/2 < u < min((j + 1) pi/2, V), or null when the
  // branch does not exist (V <= j pi/2) or its root would have w <= 0
  function branchRoot(j, V) {
    const start = j * Math.PI / 2;
    if (!(V > start)) return null;
    let lo = start, hi = Math.min((j + 1) * Math.PI / 2, V);
    let flo = residual(j, V, lo);
    const fhi = residual(j, V, hi);
    if (!((flo < 0 && fhi > 0) || (flo > 0 && fhi < 0))) throw new Error(`branch ${j}: the residual does not change sign on its bracket`);
    let steps = 0;
    while (steps < BISECT_MAX) {
      const mid = lo + (hi - lo) / 2;
      if (mid <= lo || mid >= hi || hi - lo < BISECT_REL * mid) break;
      const fm = residual(j, V, mid);
      steps++;
      if (fm === 0) { lo = mid; hi = mid; break; }
      if ((fm < 0) === (flo < 0)) { lo = mid; flo = fm; } else hi = mid;
    }
    let u = lo + (hi - lo) / 2, w = Math.sqrt(Math.max(0, V * V - u * u));
    if (!(w > 0)) { u = lo; w = Math.sqrt(Math.max(0, V * V - u * u)); }
    if (!(w > 0) || !(u > start)) return null;
    return { j, u, w, steps };
  }
  // One mode from its root: n_eff^2 = n_1^2 - (2u/k_0 d)^2, k_x = 2u/d and gamma = 2w/d (per µm), beta in 1/m
  function modeFrom(root, n1, dUm, omega, V) {
    const k0d = (omega / C0) * (dUm / UM_PER_M), q = 2 * root.u / k0d;
    const neff = Math.sqrt(n1 * n1 - q * q);
    return {
      j: root.j, name: `TE${root.j}`, parity: root.j % 2 === 0 ? 'even' : 'odd', u: root.u, w: root.w, V, steps: root.steps,
      neff, beta: neff * omega / C0, kx: 2 * root.u / dUm, gamma: 2 * root.w / dUm
    };
  }
  // Every guided TE mode of the slab at omega, branch by branch
  function slabModes(n1, dUm, omega) {
    const V = vNumber(n1, dUm, omega), modes = [];
    for (let j = 0; V > j * Math.PI / 2; j++) {
      const root = branchRoot(j, V);
      if (root) modes.push(modeFrom(root, n1, dUm, omega, V));
    }
    return { V, modes };
  }
  // The fundamental mode alone, which the derivatives and the ring use
  let slabSolves = 0;
  function fundamental(n1, dUm, omega) {
    const V = vNumber(n1, dUm, omega), root = branchRoot(0, V);
    slabSolves++;
    if (!root) throw new Error('the fundamental mode has no root');
    return modeFrom(root, n1, dUm, omega, V);
  }
  // beta and its five-point derivatives at omega
  function stencil(n1, dUm, omega) {
    const h = STEP_FRACTION * omega;
    const center = fundamental(n1, dUm, omega);
    const bm2 = fundamental(n1, dUm, omega - 2 * h).beta, bm1 = fundamental(n1, dUm, omega - h).beta;
    const bp1 = fundamental(n1, dUm, omega + h).beta, bp2 = fundamental(n1, dUm, omega + 2 * h).beta, b0 = center.beta;
    const beta1 = (bm2 - 8 * bm1 + 8 * bp1 - bp2) / (12 * h);
    const beta2 = (-bm2 + 16 * bm1 - 30 * b0 + 16 * bp1 - bp2) / (12 * h * h);
    return { omega, h, beta: b0, neff: center.neff, beta1, beta2, ng: C0 * beta1, mode: center };
  }

  // The profile of a mode at x in µm, from its root: the core piece and the cladding piece
  function coreValue(mode, x) { return mode.parity === 'even' ? Math.cos(mode.kx * x) : Math.sin(mode.kx * x); }
  function claddingValue(mode, x, dUm) {
    const edge = mode.parity === 'even' ? Math.cos(mode.u) : Math.sign(x) * Math.sin(mode.u);
    return edge * Math.exp(-mode.gamma * (Math.abs(x) - dUm / 2));
  }
  function profileValue(mode, x, dUm) { return Math.abs(x) <= dUm / 2 ? coreValue(mode, x) : claddingValue(mode, x, dUm); }
  // The sample points of the profile plot: a uniform grid over the frame with the two core faces added
  function profileGrid(dUm) {
    const [x0, x1] = PROFILE_X_FRAME, n = Math.round((x1 - x0) / PROFILE_STEP_UM), xs = [];
    for (let k = 0; k <= n; k++) xs.push(x0 + k * (x1 - x0) / n);
    xs.push(-dUm / 2, dUm / 2);
    xs.sort((a, b) => a - b);
    return xs.filter((x, i) => i === 0 || x !== xs[i - 1]);
  }
  // Each mode with its tail: the decay length 1/gamma (µm), whether it is longer than the cladding shown, and the
  // profile at the two edges of the window
  function profiles(modes, dUm) {
    const xs = profileGrid(dUm), [x0, x1] = PROFILE_X_FRAME;
    return modes.map(m => ({
      j: m.j, name: m.name, neff: m.neff, points: xs.map(x => [x, profileValue(m, x, dUm)]),
      decay: 1 / m.gamma, past: 1 / m.gamma > x1 - dUm / 2, edges: [[x0, profileValue(m, x0, dUm)], [x1, profileValue(m, x1, dUm)]]
    }));
  }

  // ---------------------------------------------------------------------------
  // The ring
  // ---------------------------------------------------------------------------

  const nextUp = (a, b) => { const mid = a + (b - a) / 2; return mid <= a || mid >= b; };
  // The resonance of mode l: beta(omega) L = 2 pi l, from the waveguide's values at the carrier
  function resonance(n1, dUm, L, l, guide) {
    const Og = TWO_PI / (guide.beta1 * L);
    const og = guide.omega + (l - guide.beta * L / TWO_PI) * Og;
    const g = omega => fundamental(n1, dUm, omega).beta * L / TWO_PI - l;
    let lo = og - Og / 2, hi = og + Og / 2, widen = 0;
    while (g(lo) > 0) { lo -= Og / 2; if (++widen > RING_WIDEN_MAX) throw new Error(`mode ${l}: no bracket`); }
    while (g(hi) < 0) { hi += Og / 2; if (++widen > RING_WIDEN_MAX) throw new Error(`mode ${l}: no bracket`); }
    const seen = new Set();
    let omega = og, stop = null, iterations = 0, last = null;
    while (iterations < RING_MAX_ITER) {
      iterations++;
      const s = stencil(n1, dUm, omega);
      const r = s.beta * L / TWO_PI - l;
      last = { omega, residual: r };
      if (Math.abs(r) <= RING_STOP_ULPS * EPS * l) { stop = 'residual'; break; }
      if (r < 0) lo = omega; else hi = omega;
      if (nextUp(lo, hi)) { stop = 'adjacent'; break; }
      seen.add(omega);
      let next = omega - r * TWO_PI / (s.beta1 * L);
      if (!(next > lo && next < hi)) next = lo + (hi - lo) / 2;
      if (seen.has(next)) { stop = 'repeat'; break; }
      omega = next;
    }
    if (!stop) throw new Error(`the resonance of mode ${l} did not converge in ${RING_MAX_ITER} iterations`);
    return { l, omega: last.omega, residual: last.residual, iterations, stop, widen };
  }
  // The ring of radius R (µm): the central mode and its neighbors l_0 - 10 .. l_0 + 10 (the comb), the five of the
  // spectrum (the roots), the formula values at omega_0, the exact spacings and the departures from even spacing
  function ring(n1, dUm, R, guide) {
    const L = TWO_PI * R / UM_PER_M;
    const continuous = guide.beta * L / TWO_PI;
    const l0 = Math.floor(continuous + 0.5);
    const comb = [];
    for (let mu = COMB_MU[0]; mu <= COMB_MU[1]; mu++) comb.push({ mu, ...resonance(n1, dUm, L, l0 + mu, guide) });
    const at = mu => comb[mu - COMB_MU[0]].omega;
    const roots = comb.filter(x => x.mu >= RING_MU[0] && x.mu <= RING_MU[1]);
    const omega0 = at(0);
    const atRes = stencil(n1, dUm, omega0);
    const fsr = TWO_PI / (atRes.beta1 * L);
    const zeta2 = -(atRes.beta2 / atRes.beta1 ** 3) * (TWO_PI / L) ** 2;
    const departures = comb.map(x => ({ mu: x.mu, l: x.l, D: x.omega - omega0 - x.mu * fsr, second: zeta2 * x.mu * x.mu / 2 }));
    return {
      R, L, continuous, l0, comb, roots, omega0, lambda0Nm: TWO_PI * C0 / omega0 * NM_PER_M, atRes, fsr, zeta2, departures,
      forward: at(1) - at(0), backward: at(0) - at(-1), mean: (at(1) - at(-1)) / 2, second: at(1) - 2 * at(0) + at(-1)
    };
  }

  // ---------------------------------------------------------------------------
  // Loss
  // ---------------------------------------------------------------------------

  // alpha in 1/m from a dB/cm: the power falls by 10^(-a/10) per cm
  function alphaOf(a) { return 10 * a * Math.LN10; }
  // The imaginary part of the propagation constant, beta = beta_r + i alpha/2
  function imBeta(alpha) { return alpha / 2; }
  // The power after z meters of guide, |exp(i beta z)|^2
  function powerAfter(alpha, zM) { return Math.exp(-2 * imBeta(alpha) * zM); }
  // The energy decay rate from the imaginary part of the resonance condition, (kappa/2) beta_1 = Im(beta)
  function decayRate(alpha, beta1) { return 2 * imBeta(alpha) / beta1; }

  // ---------------------------------------------------------------------------
  // The curves against the thickness, kept for each core index
  // ---------------------------------------------------------------------------

  function thicknessGrid() {
    const scale = Math.round(1 / D_GRID[2]), i0 = Math.round(D_GRID[0] * scale), i1 = Math.round(D_GRID[1] * scale), out = [];
    for (let i = i0; i <= i1; i++) out.push(i / scale);
    return out;
  }
  const THICKNESSES = Object.freeze(thicknessGrid());
  const curveCache = new Map();
  let curveComputations = 0;
  function curves(n1) {
    if (curveCache.has(n1)) return curveCache.get(n1);
    curveComputations++;
    const d = THICKNESSES.slice(), neff = [], ng = [], beta2 = [];
    for (const di of d) {
      const s = stencil(n1, di, OMEGA_C);
      neff.push(s.neff); ng.push(s.ng); beta2.push(s.beta2 / FS2_PER_MM);
    }
    const out = Object.freeze({ n1, d, neff, ng, beta2, above: aboveRuns(d, beta2, GVD_FRAME[1]) });
    if (curveCache.size >= CURVE_CACHE_SIZE) curveCache.delete(curveCache.keys().next().value);
    curveCache.set(n1, out);
    return out;
  }
  // The runs of consecutive grid points above the level top: their first and last thickness and where the
  // polyline through the points crosses the level on each side (the frame's edge where the run reaches it)
  function aboveRuns(xs, ys, top) {
    const runs = [];
    let i = 0;
    const cross = (a, b) => xs[a] + (xs[b] - xs[a]) * (top - ys[a]) / (ys[b] - ys[a]);
    while (i < xs.length) {
      if (!(ys[i] > top)) { i++; continue; }
      let k = i;
      while (k + 1 < xs.length && ys[k + 1] > top) k++;
      runs.push({ from: xs[i], to: xs[k], cutFrom: i > 0 ? cross(i - 1, i) : xs[i], cutTo: k + 1 < xs.length ? cross(k, k + 1) : xs[k] });
      i = k + 1;
    }
    return runs;
  }
  // A polyline cut at the levels lo and hi: the pieces inside, with the crossings computed on each segment
  function cutPolyline(points, [lo, hi]) {
    const pieces = [];
    let piece = [];
    const inside = y => y >= lo && y <= hi;
    const at = (p, q, level) => [p[0] + (q[0] - p[0]) * (level - p[1]) / (q[1] - p[1]), level];
    for (let i = 0; i < points.length; i++) {
      const p = points[i];
      if (i === 0) { if (inside(p[1])) piece.push(p); continue; }
      const q = points[i - 1];
      if (inside(q[1]) && inside(p[1])) { piece.push(p); continue; }
      if (inside(q[1]) && !inside(p[1])) { piece.push(at(q, p, p[1] > hi ? hi : lo)); pieces.push(piece); piece = []; continue; }
      if (!inside(q[1]) && inside(p[1])) { piece = [at(q, p, q[1] > hi ? hi : lo), p]; continue; }
      // both outside: a segment from above to below the frame crosses it entirely
      if ((q[1] > hi && p[1] < lo) || (q[1] < lo && p[1] > hi)) pieces.push([at(q, p, q[1] > hi ? hi : lo), at(q, p, p[1] > hi ? hi : lo)]);
    }
    if (piece.length) pieces.push(piece);
    return pieces.filter(s => s.length >= 2);
  }

  // ---------------------------------------------------------------------------
  // The panels of the slab conditions and of the ring
  // ---------------------------------------------------------------------------

  // The branch of mode j in the plane of u and w: w = u tan u (even j) or w = -u cot u (odd j)
  function branchW(j, u) { return j % 2 === 0 ? u * Math.tan(u) : -u / Math.tan(u); }
  // Branch j from its start (j pi/2, 0) to where it leaves the frame: through the top, where w = 5.5 (the u found
  // by bisection, the last point exactly on the edge), or through the right edge
  function branchCurve(j) {
    const [, top] = UW_FRAME, right = UW_FRAME[1], u0 = j * Math.PI / 2;
    if (!(u0 < right)) return [];
    let lo = u0, hi = Math.min((j + 1) * Math.PI / 2, right), end = hi, endW = null;
    const wHi = hi < (j + 1) * Math.PI / 2 ? branchW(j, hi) : Infinity;
    if (wHi > top) {
      for (let k = 0; k < 200; k++) {
        const mid = lo + (hi - lo) / 2;
        if (mid <= lo || mid >= hi) break;
        if (branchW(j, mid) > top) hi = mid; else lo = mid;
      }
      end = lo; endW = top;
    }
    const points = [];
    for (let k = 0; k <= UW_SAMPLES; k++) {
      const u = k === UW_SAMPLES ? end : u0 + (end - u0) * k / UW_SAMPLES;
      points.push([u, k === 0 ? 0 : k === UW_SAMPLES && endW !== null ? endW : branchW(j, u)]);
    }
    return points;
  }
  const BRANCHES = Object.freeze(Array.from({ length: UW_BRANCHES }, (_, j) => Object.freeze(branchCurve(j))));
  // The plane for a slab: the four branches (guided when the slab has the mode), the quarter circle of radius V and
  // the crossings of the guided modes
  function uwPlane(slab) {
    const circle = [];
    for (let k = 0; k <= CIRCLE_SAMPLES; k++) {
      const t = (Math.PI / 2) * k / CIRCLE_SAMPLES;
      circle.push([k === CIRCLE_SAMPLES ? 0 : slab.V * Math.cos(t), k === 0 ? 0 : slab.V * Math.sin(t)]);
    }
    return {
      frame: UW_FRAME, V: slab.V, circle,
      branches: BRANCHES.map((points, j) => ({ j, guided: j < slab.modes.length, points })),
      crossings: slab.modes.map(m => ({ j: m.j, name: m.name, u: m.u, w: m.w, neff: m.neff }))
    };
  }

  // A half span from a list of steps: the smallest step times a power of ten not below need, written exactly
  function steppedSpan(need, steps) {
    if (!(need > 0) || !Number.isFinite(need)) throw new RangeError('steppedSpan needs a positive finite value');
    for (let e = Math.floor(Math.log10(need)) - 1; ; e++) for (const step of steps) { const v = Number(`${step}e${e}`); if (v >= need) return v; }
  }
  // The power spectrum of the lines at nu (GHz from nu_0): the sum of 1/(1 + [2(nu - nu_l)/(kappa/2 pi)]^2)
  function lineSum(nuGHz, centersGHz, kappaGHz) {
    let s = 0;
    for (const c of centersGHz) { const x = 2 * (nuGHz - c) / kappaGHz; s += 1 / (1 + x * x); }
    return s;
  }
  const toDb = s => 10 * Math.log10(s);
  // The spectrum panel: its span, the five lines, the sampled sum in dB cut at the floor, the free spectral range
  // between the central line and the next, and the window of One resonance
  function spectrum(rg, kappa, zoomMHz) {
    const toGHzFrom0 = w => (w - rg.omega0) / TWO_PI / HZ_PER_GHZ;
    const centers = rg.roots.map(x => toGHzFrom0(x.omega));
    const kappaGHz = kappa / TWO_PI / HZ_PER_GHZ, fsrGHz = rg.fsr / TWO_PI / HZ_PER_GHZ;
    const span = steppedSpan(SPECTRUM_HOLD * fsrGHz, SPECTRUM_STEPS);
    const xs = [];
    for (let k = 0; k <= SPECTRUM_GRID; k++) xs.push(-span + 2 * span * k / SPECTRUM_GRID);
    for (const c of centers) {
      xs.push(c);
      for (let k = 0; k < SPECTRUM_OFFSETS; k++) { const off = (kappaGHz / 2) * 2 ** ((k - 4) / 2); xs.push(c - off, c + off); }
    }
    const inside = xs.filter(x => x >= -span && x <= span).sort((a, b) => a - b).filter((x, i, a) => i === 0 || x !== a[i - 1]);
    const points = inside.map(x => [x, toDb(lineSum(x, centers, kappaGHz))]);
    return {
      xFrame: [-span, span], yFrame: [SPECTRUM_FLOOR_DB, SPECTRUM_TOP_DB], floor: SPECTRUM_FLOOR_DB, span, kappaGHz, fsrGHz,
      lines: rg.roots.map((x, i) => ({ mu: x.mu, l: x.l, x: centers[i], peakDb: toDb(lineSum(centers[i], centers, kappaGHz)) })),
      pieces: cutPolyline(points, [SPECTRUM_FLOOR_DB, Infinity]), points: points.length,
      fsr: { from: centers[-RING_MU[0]], to: centers[1 - RING_MU[0]] },
      window: { from: -zoomMHz / 1000, to: zoomMHz / 1000 }
    };
  }
  // One resonance: the central line on a linear scale over the smallest half span of ZOOM_FRAMES_MHZ (1, 2, 5 steps)
  // holding 1.5 kappa/2 pi
  function zoomSpan(kappaMHz) {
    for (const f of ZOOM_FRAMES_MHZ) if (f >= ZOOM_HOLD * kappaMHz) return f;
    return ZOOM_FRAMES_MHZ[ZOOM_FRAMES_MHZ.length - 1];
  }
  function lorentzian(nuMHz, kappaMHz) { const x = 2 * nuMHz / kappaMHz; return 1 / (1 + x * x); }
  function zoom(kappaMHz) {
    const span = zoomSpan(kappaMHz), half = kappaMHz / 2, xs = [];
    for (let k = 0; k <= ZOOM_SAMPLES; k++) xs.push(-span + 2 * span * k / ZOOM_SAMPLES);
    xs.push(-half, half);
    xs.sort((a, b) => a - b);
    const points = xs.filter((x, i, a) => i === 0 || x !== a[i - 1]).map(x => [x, lorentzian(x, kappaMHz)]);
    return { xFrame: [-span, span], yFrame: ZOOM_Y_FRAME, span, kappaMHz, half: [-half, half], points };
  }
  // The departure panel: D_mu/2 pi and (1/2) zeta_2 mu^2/2 pi in the panel's unit (MHz, or GHz from 1000 MHz on),
  // the dots within one linewidth marked, the band +-kappa/2 pi
  function departurePanel(rg, kappa) {
    const toMHz = w => w / TWO_PI / HZ_PER_MHZ, kappaMHz = toMHz(kappa);
    const dots = rg.departures.map(x => ({ mu: x.mu, l: x.l, D: toMHz(x.D), second: toMHz(x.second), inside: Math.abs(x.D) <= kappa }));
    const largest = Math.max(kappaMHz, ...dots.map(x => Math.abs(x.D)));
    const spanMHz = steppedSpan(largest / DEPARTURE_FILL, DEPARTURE_STEPS);
    const unit = spanMHz >= DEPARTURE_GHZ_FROM ? 'GHz' : 'MHz', scale = unit === 'GHz' ? 1e-3 : 1, span = spanMHz * scale;
    const curve = [];
    const n = Math.round((DEPARTURE_X_FRAME[1] - DEPARTURE_X_FRAME[0]) / DEPARTURE_STEP_MU);
    for (let k = 0; k <= n; k++) { const mu = DEPARTURE_X_FRAME[0] + k * DEPARTURE_STEP_MU; curve.push([mu, toMHz(rg.zeta2) * mu * mu / 2 * scale]); }
    return {
      xFrame: DEPARTURE_X_FRAME, yFrame: [-span, span], span, unit, scale, kappaMHz, band: kappaMHz * scale,
      dots: dots.map(x => ({ ...x, y: x.D * scale })), within: dots.filter(x => x.inside).length,
      pieces: cutPolyline(curve, [-span, span])
    };
  }

  // ---------------------------------------------------------------------------
  // Notes: pure functions of the plotted values and the knobs
  // ---------------------------------------------------------------------------

  const NOTES = Object.freeze({
    currentAbove: '$\\beta_2$ is above the frame',
    bend: 'The mode extends well into the cladding at this radius. The profile is that of the straight guide.'
  });
  function noteFlags({ beta2Fs, R, neff }) {
    return {
      currentAbove: beta2Fs > GVD_FRAME[1],
      bend: R < BEND_NOTE_R_UM && neff - N_CLAD < BEND_NOTE_DN
    };
  }

  // ---------------------------------------------------------------------------
  // Formats: U+2212 for negatives, never a negative zero; a value of exactly one prints "1" in scientific form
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
  // 1e-12 is not resolved and prints as that bound
  const CHANGE_FLOOR = 1e-12;
  function formatChange(value) {
    if (!Number.isFinite(value) || value < 0) throw new RangeError('formatChange needs a finite nonnegative value');
    if (value < CHANGE_FLOOR) return `$<10^{${MINUS}12}$`;
    return value < 1e-3 ? formatScientific(value, 3) : formatSignificant(value, 3);
  }

  // ---------------------------------------------------------------------------
  // Readouts
  // ---------------------------------------------------------------------------

  const READOUTS = Object.freeze([
    { id: 'ro-modes', label: 'TE modes guided' },
    { id: 'ro-V', label: 'Circle radius $V$' },
    { id: 'ro-neff', label: 'TE0 effective index $n_\\mathrm{eff}$' },
    { id: 'ro-ng', label: 'TE0 group index $n_g$' },
    { id: 'ro-beta2', label: 'TE0 dispersion $\\beta_2$', units: 'fs²/mm' },
    { id: 'ro-l0', label: 'Central mode $l_0$' },
    { id: 'ro-fsr', label: 'Free spectral range $\\Omega/2\\pi$', units: 'GHz' },
    { id: 'ro-zeta2', label: 'Curvature $\\zeta_2/2\\pi$', units: 'MHz' },
    { id: 'ro-alpha', label: 'Attenuation $\\alpha$', units_tex: '\\mathrm{m}^{-1}' },
    { id: 'ro-kappa', label: 'Decay rate $\\kappa/2\\pi$', units: 'MHz' },
    { id: 'ro-q', label: 'Quality factor $Q$' }
  ].map(Object.freeze));
  const READOUT_IDS = Object.freeze(READOUTS.map(r => r.id));
  // Computed and checked, not shown: the exact spacings of the roots, which the departure panel now draws
  const CHECK_READOUTS = Object.freeze([
    { id: 'ro-fsr-exact', label: 'Mean adjacent spacing', units: 'GHz' },
    { id: 'ro-fsr-fwd', label: 'Forward spacing', units: 'GHz' },
    { id: 'ro-fsr-bwd', label: 'Backward spacing', units: 'GHz' },
    { id: 'ro-zeta2-exact', label: 'Second difference of $\\omega_l/2\\pi$', units: 'MHz' }
  ].map(Object.freeze));

  // The readout strings from the values at full precision: the page's eleven, then the four of the checks
  function readoutText(v) {
    return {
      'ro-modes': String(v.modes),
      'ro-V': formatDecimals(v.V, V_DECIMALS),
      'ro-neff': formatDecimals(v.neff, INDEX_DECIMALS),
      'ro-ng': formatDecimals(v.ng, INDEX_DECIMALS),
      'ro-beta2': formatSignificant(v.beta2Fs, SIG_DIGITS),
      'ro-l0': `${v.l0}, $\\lambda_0=${formatDecimals(v.lambda0Nm, LAMBDA_DECIMALS)}$ nm`,
      'ro-fsr': formatSignificant(v.fsrGHz, SPACING_DIGITS),
      'ro-fsr-exact': formatSignificant(v.meanGHz, SPACING_DIGITS),
      'ro-fsr-fwd': formatSignificant(v.forwardGHz, SPACING_DIGITS),
      'ro-fsr-bwd': formatSignificant(v.backwardGHz, SPACING_DIGITS),
      'ro-zeta2': formatSignificant(v.zeta2MHz, SIG_DIGITS),
      'ro-zeta2-exact': formatSignificant(v.secondMHz, SIG_DIGITS),
      'ro-alpha': formatSignificant(v.alpha, SIG_DIGITS),
      'ro-kappa': formatSignificant(v.kappaMHz, SIG_DIGITS),
      'ro-q': formatSignificant(v.Q, SIG_DIGITS)
    };
  }
  function readouts(v) { const text = readoutText(v); return READOUTS.map(r => ({ ...r, value: text[r.id] })); }
  function checkReadouts(v) { const text = readoutText(v); return CHECK_READOUTS.map(r => ({ ...r, value: text[r.id] })); }

  // ---------------------------------------------------------------------------
  // One update
  // ---------------------------------------------------------------------------

  function compute(params = {}) {
    const p = parameters(params);
    const slab = slabModes(p.n1, p.d, OMEGA_C);
    const guide = stencil(p.n1, p.d, OMEGA_C);
    const rg = ring(p.n1, p.d, p.R, guide);
    const alpha = alphaOf(p.loss), kappa = decayRate(alpha, rg.atRes.beta1), Q = rg.omega0 / kappa;
    const cv = curves(p.n1);
    const toGHz = w => w / TWO_PI / HZ_PER_GHZ, toMHz = w => w / TWO_PI / HZ_PER_MHZ;
    const values = {
      modes: slab.modes.length, V: slab.V, neff: guide.neff, ng: guide.ng, beta1: guide.beta1, beta2: guide.beta2, beta2Fs: guide.beta2 / FS2_PER_MM,
      l0: rg.l0, continuous: rg.continuous, omega0: rg.omega0, lambda0Nm: rg.lambda0Nm, L: rg.L,
      fsrGHz: toGHz(rg.fsr), meanGHz: toGHz(rg.mean), forwardGHz: toGHz(rg.forward), backwardGHz: toGHz(rg.backward),
      zeta2: rg.zeta2, zeta2MHz: toMHz(rg.zeta2), secondMHz: toMHz(rg.second),
      alpha, imBeta: imBeta(alpha), kappa, kappaMHz: toMHz(kappa), Q
    };
    const flags = noteFlags({ beta2Fs: values.beta2Fs, R: p.R, neff: guide.neff });
    const gvdPoints = cv.d.map((d, i) => [d, cv.beta2[i]]);
    const zoomed = zoom(values.kappaMHz);
    return {
      params: p, slab, guide, ring: rg, values, flags, readouts: readouts(values), checkReadouts: checkReadouts(values),
      notes: Object.keys(NOTES).filter(k => flags[k]).map(k => NOTES[k]),
      plots: {
        profiles: { xFrame: PROFILE_X_FRAME, yFrame: PROFILE_Y_FRAME, faces: [-p.d / 2, p.d / 2], n1: p.n1, n2: N_CLAD, modes: profiles(slab.modes, p.d) },
        uw: uwPlane(slab),
        index: {
          xFrame: [D_GRID[0], D_GRID[1]], yFrame: INDEX_FRAME, n1: p.n1, n2: N_CLAD, current: { d: p.d, neff: guide.neff, ng: guide.ng },
          neff: cutPolyline(cv.d.map((d, i) => [d, cv.neff[i]]), INDEX_FRAME), ng: cutPolyline(cv.d.map((d, i) => [d, cv.ng[i]]), INDEX_FRAME),
          above: [...aboveRuns(cv.d, cv.neff, INDEX_FRAME[1]), ...aboveRuns(cv.d, cv.ng, INDEX_FRAME[1])]
        },
        gvd: {
          xFrame: [D_GRID[0], D_GRID[1]], yFrame: GVD_FRAME, current: { d: p.d, beta2: values.beta2Fs, above: flags.currentAbove },
          pieces: cutPolyline(gvdPoints, GVD_FRAME), above: cv.above,
          // the overview: the whole curve and its range, drawn small in the corner of the frame it never enters
          inset: { corner: GVD_INSET, whole: gvdPoints, range: [Math.min(...cv.beta2), Math.max(...cv.beta2)] }
        },
        spectrum: spectrum(rg, kappa, zoomed.span),
        zoom: zoomed,
        departure: departurePanel(rg, kappa)
      }
    };
  }

  return {
    MINUS, C0, N_CLAD, LAMBDA_C_NM, UM_PER_M, NM_PER_M, FS2_PER_MM, HZ_PER_GHZ, HZ_PER_MHZ,
    STEP_FRACTION, BISECT_REL, BISECT_MAX, EPS, RING_STOP_ULPS, RING_MAX_ITER, RING_WIDEN_MAX, RING_MU, COMB_MU,
    IDS, D_RANGE, D_STEP, N1_RANGE, N1_STEP, R_RANGE, LOSS_RANGE, DEFAULTS, RANGES,
    D_GRID, PROFILE_X_FRAME, PROFILE_Y_FRAME, PROFILE_STEP_UM, INDEX_FRAME, GVD_FRAME, GVD_INSET,
    UW_FRAME, UW_BRANCHES, UW_SAMPLES, CIRCLE_SAMPLES, SPECTRUM_FLOOR_DB, SPECTRUM_TOP_DB, SPECTRUM_HOLD, SPECTRUM_STEPS, SPECTRUM_GRID,
    SPECTRUM_OFFSETS, ZOOM_FRAMES_MHZ, ZOOM_HOLD, ZOOM_SAMPLES, ZOOM_Y_FRAME, DEPARTURE_X_FRAME, DEPARTURE_STEPS, DEPARTURE_FILL,
    DEPARTURE_GHZ_FROM, DEPARTURE_STEP_MU,
    BEND_NOTE_R_UM, BEND_NOTE_DN, SIG_DIGITS, SPACING_DIGITS, INDEX_DECIMALS, LAMBDA_DECIMALS, V_DECIMALS, CURVE_CACHE_SIZE,
    OMEGA_C, THICKNESSES, NOTES, READOUTS, READOUT_IDS, CHECK_READOUTS, CHANGE_FLOOR, BRANCHES,
    parameters, vNumber, residual, branchRoot, slabModes, fundamental, stencil,
    coreValue, claddingValue, profileValue, profileGrid, profiles,
    resonance, ring, alphaOf, imBeta, powerAfter, decayRate,
    thicknessGrid, curves, aboveRuns, cutPolyline, noteFlags,
    branchW, branchCurve, uwPlane, steppedSpan, lineSum, spectrum, zoomSpan, lorentzian, zoom, departurePanel,
    formatScientific, formatSignificant, formatDecimals, formatChange, readoutText, readouts, checkReadouts, compute,
    // the test hook: the counters of the slab solves and of the curve computations
    get slabSolves() { return slabSolves; },
    get curveComputations() { return curveComputations; }
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // Seven panels in a grid, two to a row when the plot region holds two cells of 310 px with a 16 px gap, one
  // below that. Each panel is its own SVG drawn at the measured width of its cell (310 to 660 units, one unit a
  // CSS pixel), so that its 13-unit text renders at 13 px at every width; below 310 px the SVG keeps that width and
  // its cell scrolls. In each SVG the legend stands in a band above the plot rectangle (two columns, 20 units to a
  // row), never over the data; the rectangle starts 68 units from the left (the tick labels right-aligned at 62,
  // the rotated axis title about x = 14) and ends 14 units from the right (30 for the index plot, whose n_1 and n_2
  // labels stand in the right margin; more when a tick label on the right edge needs it); it is 156 units tall, except the square plane of u and w (at most 236 units
  // a side, with its legend beside it when the cell has 150 units to spare). The tick labels' baselines are 21
  // units below the rectangle and the horizontal axis title's 38; the SVG ends 46 units below the rectangle. The
  // slab panel has a strip of 22 units above its rectangle naming the indices, with the core shaded through both.
  //
  // Colors are theme tokens only (the plot roles, --text, --muted, --line, --panel), and every series is also told
  // apart by its dash or marker, for print and the dark themes. The modes keep one style in every panel: TE0
  // plot-primary solid, TE1 plot-secondary dashed 6 4, TE2 plot-tertiary dotted 2 3, TE3 plot-accent dash-dot
  // 8 3 2 3, each 2 px; a branch without a guided mode is drawn at a third of its opacity. The core: a plot-input
  // band at 0.12 opacity. The circle of radius V: plot-bound, long dashes 12 4, 1.75 px. The index plot: n_eff
  // plot-primary solid with a filled circle, n_g plot-secondary dashed with an open circle, the levels n_1 and n_2
  // plot-tertiary dotted; the dispersion: beta_2 plot-primary solid with a filled circle, a dotted zero line, a
  // plot-warning bar on the top edge over thicknesses whose beta_2 lies above the frame, a filled triangle there
  // for a current value above it; the current thickness a plot-accent dash-dot vertical; in the top-right corner,
  // which no curve of the grid enters, an inset of the whole curve with the frame's range a plot-reference band.
  // A mode whose decay length 1/gamma is longer than the cladding shown has an arrowhead of its color at each edge
  // of the slab panel. The spectrum: the summed
  // lines plot-primary solid 1.5 px, the free spectral range a plot-secondary double arrow, the window of One
  // resonance a plot-accent dash-dot box at least 6 units wide. One resonance: the line plot-primary solid, the half
  // maximum plot-reference dotted, the full width a plot-secondary double arrow. The departures: dots plot-primary,
  // filled within one linewidth and open beyond, the second-order curve plot-secondary dashed, the band +-kappa/2 pi
  // plot-reference dotted over a 0.10 fill. Labels inside a plot carry a halo of the panel color.
  //
  // The controls are the SDK's sliders and presets with Defaults; when the lab's layout has one column they stand
  // above the plots, so that a slider and the first panels are in view together. Every state change recomputes the
  // model and redraws the panels whose drawing changed; a change of a cell's width redraws that panel alone.

  const SVG_NS = 'http://www.w3.org/2000/svg';
  const MINUS = '−';
  const FONT = 13;                                    // SVG units (CSS px): every text of the plots
  const SUB = 3;                                      // units a subscript is lowered
  const ASCENT = 0.96, DESCENT = 0.24;                // the text box about a baseline, in em
  const LEFT = 68, RIGHT = 14, RIGHT_LEVELS = 30;     // the rectangle's left edge and its right margins
  const RECT_H = 156;                                 // the rectangle's height, except the square plane
  const SQUARE_MAX = 236;                             // the side of the square plane at most
  const STRIP_H = 22;                                 // the index strip above the slab panel
  const X_TICK_DY = 21, X_TITLE_DY = 38, BOTTOM = 46; // below the rectangle: tick baselines, axis title, the end
  const TICK_GAP = 6;                                 // between a y tick label and the frame
  const Y_TITLE_X = 14;                               // the center line of the rotated y title
  const MARGIN_LABEL_GAP = 7;                         // between the frame and a label in the right margin
  const LEGEND = Object.freeze({ left: 8, first: 15, pitch: 20, sample: 20, gap: 4, top: 12, sideGap: 16, sideMin: 150, sideTop: 16 });
  const W_MIN = 310, W_MAX = 660, W_DEFAULT = 318;    // the drawn width: at least, at most, and before a cell is measured
  const GRID_MIN = 310, GRID_GAP = 16;                // px: the grid's least column and its gap
  const MARK_R = 3.5, DOT_R = 3.5, TRI = 5, HEAD = 6, HEAD_W = 3.5;
  const MIN_WINDOW = 6;                               // units: the window of One resonance at least this wide
  const FAINT = 0.33;                                 // the opacity of a branch without a guided mode
  const NOTE_PX = 12;
  const INSET_PAD = 4, INSET_IN = 4;                  // the inset's gap to the frame, and its own inner margin
  // The grid: a solid hairline, so that in print, where every token is black, it is not one more dotted line
  const GRID = 'stroke="var(--line)" stroke-width="0.5" stroke-opacity="0.6" fill="none"';
  const HALO = ' paint-order="stroke" stroke="var(--panel)" stroke-width="3" stroke-linejoin="round"';

  const STYLES = Object.freeze({
    te0: Object.freeze({ role: 'primary', dash: null, width: 2 }),
    te1: Object.freeze({ role: 'secondary', dash: '6 4', width: 2 }),
    te2: Object.freeze({ role: 'tertiary', dash: '2 3', width: 2 }),
    te3: Object.freeze({ role: 'accent', dash: '8 3 2 3', width: 2 }),
    circle: Object.freeze({ role: 'bound', dash: '12 4', width: 1.75 }),
    crossing: Object.freeze({ role: 'text', dash: null, width: 0, marker: 'dot' }),
    neff: Object.freeze({ role: 'primary', dash: null, width: 2, marker: 'filled' }),
    ng: Object.freeze({ role: 'secondary', dash: '6 4', width: 2, marker: 'open' }),
    level: Object.freeze({ role: 'tertiary', dash: '2 3', width: 1.5 }),
    beta2: Object.freeze({ role: 'primary', dash: null, width: 2, marker: 'filled' }),
    current: Object.freeze({ role: 'accent', dash: '8 3 2 3', width: 1.5 }),
    clip: Object.freeze({ role: 'warning', dash: null, width: 4 }),
    spectrum: Object.freeze({ role: 'primary', dash: null, width: 1.5 }),
    window: Object.freeze({ role: 'accent', dash: '8 3 2 3', width: 1.25, fill: 0.12 }),
    fsr: Object.freeze({ role: 'secondary', dash: null, width: 1.5 }),
    line: Object.freeze({ role: 'primary', dash: null, width: 2 }),
    half: Object.freeze({ role: 'reference', dash: '2 3', width: 1.5 }),
    width: Object.freeze({ role: 'secondary', dash: null, width: 1.5 }),
    inside: Object.freeze({ role: 'primary', dash: null, width: 0, marker: 'filled' }),
    outside: Object.freeze({ role: 'primary', dash: null, width: 0, marker: 'open' }),
    second: Object.freeze({ role: 'secondary', dash: '6 4', width: 2 }),
    band: Object.freeze({ role: 'reference', dash: '2 3', width: 1.25, fill: 0.10 }),
    inset: Object.freeze({ role: 'reference', dash: null, width: 1, fill: 0.12 }),
    core: Object.freeze({ role: 'input', fill: 0.12 })
  });
  const MODE_STYLE = j => STYLES[`te${j}`];
  const color = role => (role === 'text' ? 'var(--text)' : `var(--plot-${role})`);

  // Text as runs: a string, or {t, i} for italic, {t, s} for a subscript (italic too with i)
  const it = t => ({ t, i: true });
  const sub = (t, i = false) => ({ t, s: true, i });
  const runsOf = list => list.map(r => (typeof r === 'string' ? { t: r, i: false, s: false } : { t: r.t, i: Boolean(r.i), s: Boolean(r.s) }));
  const plain = list => runsOf(list).map(r => r.t).join('');
  const hasSub = list => runsOf(list).some(r => r.s);

  // Ticks: values with their labels; the frames that step take their ticks from the drawn span
  const PI = Math.PI;
  const shortest = v => { if (v === 0) return '0'; const s = String(Number(Math.abs(v).toPrecision(12))); return v < 0 ? MINUS + s : s; };
  const fixedTick = d => v => { if (v === 0) return '0'; const s = Math.abs(v).toFixed(d); return v < 0 ? MINUS + s : s; };
  const ticks = (values, label) => values.map(v => ({ v, text: label(v) }));
  const spanTicks = span => ticks([-span, -span / 2, 0, span / 2, span], shortest);
  const PI_TICKS = Object.freeze([{ v: 0, text: '0' }, { v: PI / 2, text: 'π/2' }, { v: PI, text: 'π' }, { v: 3 * PI / 2, text: '3π/2' }]);
  const D_TICKS = ticks([0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4], fixedTick(1));
  const NU = [it('ν'), ' − ', it('ν'), sub('0')];

  const PANELS = Object.freeze([
    Object.freeze({ id: 'plot-profiles', key: 'profiles', rows: 2, strip: true, notes: Object.freeze([]),
      xTicks: () => ticks([-2, -1, 0, 1, 2], shortest), yTicks: () => ticks([-1, -0.5, 0, 0.5, 1], shortest),
      xTitle: () => [it('x'), ' (µm)'], yTitle: () => [it('e'), sub('y', true), '/max|', it('e'), sub('y', true), '|'] }),
    Object.freeze({ id: 'plot-uw', key: 'uw', rows: 3, square: true, notes: Object.freeze([]),
      xTicks: () => PI_TICKS, yTicks: () => PI_TICKS,
      xTitle: () => [it('u'), ' = ', it('k'), sub('x', true), it('d'), '/2'], yTitle: () => [it('w'), ' = ', it('γd'), '/2'] }),
    Object.freeze({ id: 'plot-index', key: 'index', rows: 2, right: RIGHT_LEVELS, notes: Object.freeze([]),
      xTicks: () => D_TICKS, yTicks: () => ticks([1.4, 1.6, 1.8, 2.0, 2.2, 2.4], fixedTick(1)),
      xTitle: () => ['core thickness ', it('d'), ' (µm)'], yTitle: () => ['index'] }),
    Object.freeze({ id: 'plot-gvd', key: 'gvd', rows: 2, notes: Object.freeze(['currentAbove']),
      xTicks: () => D_TICKS, yTicks: () => ticks([-150, 0, 150, 300, 450], shortest),
      xTitle: () => ['core thickness ', it('d'), ' (µm)'], yTitle: () => [it('β'), sub('2'), ' (fs²/mm)'] }),
    Object.freeze({ id: 'plot-spectrum', key: 'spectrum', rows: 1, notes: Object.freeze([]),
      xTicks: d => spanTicks(d.span), yTicks: () => ticks([-60, -40, -20, 0], shortest),
      xTitle: () => [...NU, ' (GHz)'], yTitle: () => ['spectrum (dB)'] }),
    Object.freeze({ id: 'plot-zoom', key: 'zoom', rows: 1, notes: Object.freeze([]),
      xTicks: d => spanTicks(d.span), yTicks: () => ticks([0, 0.5, 1], shortest),
      xTitle: () => [...NU, ' (MHz)'], yTitle: () => ['power (peak 1)'] }),
    Object.freeze({ id: 'plot-departure', key: 'departure', rows: 2, notes: Object.freeze([]),
      xTicks: () => ticks([-10, -5, 0, 5, 10], shortest), yTicks: d => spanTicks(d.span),
      xTitle: () => [it('μ'), ' = ', it('l'), ' − ', it('l'), sub('0')], yTitle: d => [it('D'), sub('μ', true), '/2', it('π'), ` (${d.unit})`] })
  ]);
  // The Defaults button's tooltip: the default setting described, as a preset's shows is
  const DEFAULT_SHOWS = 'Core thickness 0.60 µm, core index 2.14, ring radius 100 µm and propagation loss 0.10 dB/cm.';

  // Conservative advances in em of the plot text (system sans fonts), used to place and check the labels
  const ADVANCE = (() => {
    const a = { ' ': 0.3, '.': 0.32, ',': 0.32, '/': 0.42, '|': 0.32, '(': 0.4, ')': 0.4, '−': 0.68, '=': 0.68, '+': 0.68, '±': 0.68, '½': 0.9,
      'β': 0.66, 'µ': 0.66, 'μ': 0.66, 'ν': 0.62, 'κ': 0.62, 'ζ': 0.58, 'π': 0.66, 'γ': 0.62, 'Ω': 0.82, '²': 0.42,
      i: 0.28, j: 0.28, l: 0.28, f: 0.4, r: 0.42, t: 0.42, m: 0.92, w: 0.86 };
    for (const c of '0123456789') a[c] = 0.66;
    return a;
  })();
  const advance = c => (ADVANCE[c] !== undefined ? ADVANCE[c] : c >= 'A' && c <= 'Z' ? 0.74 : 0.62);
  const textWidth = list => [...plain(list)].reduce((w, c) => w + advance(c) * FONT, 0);
  const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
  const r2 = v => String(Math.round(v * 100) / 100 + 0);
  // A string with inline TeX between dollars: the TeX rendered, the rest escaped
  const withTex = (s, tex) => String(s).split(/(\$[^$]+\$)/).map(part => (/^\$[^$]+\$$/.test(part) ? tex(part.slice(1, -1)) : esc(part))).join('');

  // The runs as tspans: italic runs in italic, subscripts lowered by SUB and raised again after
  function svgRuns(list) {
    let out = '', low = false;
    for (const r of runsOf(list)) {
      const attrs = [];
      if (r.s !== low) { attrs.push(`dy="${r.s ? SUB : -SUB}"`); low = r.s; }
      if (r.i) attrs.push('font-style="italic"');
      out += attrs.length ? `<tspan ${attrs.join(' ')}>${esc(r.t)}</tspan>` : esc(r.t);
    }
    return out;
  }
  // A text element, its box recorded: the advances above, an ascent of 0.96 em and a descent of 0.24 em, and the
  // subscript's drop
  function text(list, runs, x, y, anchor, fill, kind, extra = '') {
    const w = textWidth(runs), x0 = anchor === 'middle' ? x - w / 2 : anchor === 'end' ? x - w : x;
    list.push({ kind, text: plain(runs), x0, x1: x0 + w, y0: y - ASCENT * FONT, y1: y + DESCENT * FONT + (hasSub(runs) ? SUB : 0) });
    return `<text x="${r2(x)}" y="${r2(y)}" text-anchor="${anchor}" font-size="${FONT}" fill="${fill}"${extra}>${svgRuns(runs)}</text>`;
  }

  // The drawn width of a cell: its measured width within [W_MIN, W_MAX], or W_DEFAULT before it is measured
  function drawnWidth(px) { return Number.isFinite(px) && px > 0 ? Math.max(W_MIN, Math.min(W_MAX, Math.round(px))) : W_DEFAULT; }

  // The geometry of a panel at width W: the legend's place, the rectangle and the SVG's height; edgeLabel is the
  // width of a tick label standing on the right edge of the frame, which the right margin then holds
  function geometry(spec, W, edgeLabel = 0) {
    const right = W - Math.max(spec.right || RIGHT, Math.ceil(edgeLabel / 2) + 2);
    if (spec.square) {
      const side = Math.min(W - LEFT - RIGHT, SQUARE_MAX), beside = W - LEFT - side - RIGHT >= LEGEND.sideMin;
      const top = beside ? LEGEND.sideTop : LEGEND.top + LEGEND.pitch * spec.rows;
      return { W, left: LEFT, right: LEFT + side, top, bottom: top + side, stripTop: top, height: top + side + BOTTOM, legend: beside ? 'side' : 'top' };
    }
    const legendBottom = LEGEND.top + LEGEND.pitch * spec.rows, top = legendBottom + (spec.strip ? STRIP_H : 0);
    return { W, left: LEFT, right, top, bottom: top + RECT_H, stripTop: legendBottom, height: top + RECT_H + BOTTOM, legend: 'top' };
  }
  // The frame of a plot and its data transforms
  function frameOf(g, xFrame, yFrame) {
    return {
      ...g, x: xFrame, y: yFrame,
      X: v => g.left + (g.right - g.left) * (v - xFrame[0]) / (xFrame[1] - xFrame[0]),
      Y: v => g.bottom - (g.bottom - g.top) * (v - yFrame[0]) / (yFrame[1] - yFrame[0])
    };
  }
  const strokeOf = (st, opacity = 1) => `stroke="${color(st.role)}" stroke-width="${st.width}" fill="none"${st.dash ? ` stroke-dasharray="${st.dash}"` : ''}${opacity < 1 ? ` stroke-opacity="${opacity}"` : ''}`;
  const pathOf = (points, f) => points.map((p, i) => `${i ? 'L' : 'M'}${r2(f.X(p[0]))} ${r2(f.Y(p[1]))}`).join('');
  // A line series: its paths, each with no fill
  function linePaths(id, st, ds, opacity = 1) {
    return `<g class="plot-series" data-series-kind="line" data-series="${id}" data-role="${st.role}" ${strokeOf(st, opacity)}>${ds.map(d => `<path d="${d}" fill="none"/>`).join('')}</g>`;
  }
  function seriesMarkup(id, st, pieces, f, opacity = 1) { return linePaths(id, st, pieces.map(p => pathOf(p, f)), opacity); }
  function marker(kind, role, x, y, r = MARK_R) {
    const c = color(role);
    if (kind === 'open') return `<circle cx="${r2(x)}" cy="${r2(y)}" r="${r}" stroke="${c}" stroke-width="1.5" fill="var(--panel)"/>`;
    if (kind === 'dot') return `<circle cx="${r2(x)}" cy="${r2(y)}" r="${r + 1}" fill="${c}" stroke="var(--panel)" stroke-width="1.25"/>`;
    return `<circle cx="${r2(x)}" cy="${r2(y)}" r="${r}" fill="${c}" stroke="none"/>`;
  }
  // A horizontal double arrow from x0 to x1 at y: heads at the ends pointing out, or, when the arrow is shorter than
  // two and a half heads, short stubs outside each end with heads pointing in
  function doubleArrow(x0, x1, y, st) {
    const c = color(st.role), head = (tip, dir) => `<path d="M${r2(tip)} ${r2(y)}L${r2(tip - dir * HEAD)} ${r2(y - HEAD_W)}L${r2(tip - dir * HEAD)} ${r2(y + HEAD_W)}Z" fill="${c}" stroke="none"/>`;
    if (x1 - x0 >= 2.5 * HEAD) return `<path d="M${r2(x0 + HEAD)} ${r2(y)}H${r2(x1 - HEAD)}" ${strokeOf(st)}/>${head(x0, -1)}${head(x1, 1)}`;
    return `<path d="M${r2(x0 - 3 * HEAD)} ${r2(y)}H${r2(x0 - HEAD)}M${r2(x1 + HEAD)} ${r2(y)}H${r2(x1 + 3 * HEAD)}" ${strokeOf(st)}/>${head(x0, 1)}${head(x1, -1)}`;
  }

  // The frame, its grid, its ticks and its axis titles
  function axesMarkup(list, spec, f, data) {
    let s = '<g data-part="axes">';
    for (const t of spec.xTicks(data)) {
      const x = f.X(t.v);
      s += `<path d="M${r2(x)} ${f.top}V${f.bottom}" ${GRID}/>`;
      s += text(list, [t.text], x, f.bottom + X_TICK_DY, 'middle', 'var(--muted)', 'tick', ' data-tick="x"');
    }
    for (const t of spec.yTicks(data)) {
      const y = f.Y(t.v);
      s += `<path d="M${f.left} ${r2(y)}H${f.right}" ${GRID}/>`;
      s += text(list, [t.text], f.left - TICK_GAP, y + 4.5, 'end', 'var(--muted)', 'tick', ' data-tick="y"');
    }
    s += `<path d="M${f.left} ${f.stripTop}V${f.bottom}H${f.right}V${f.stripTop}H${f.left}" stroke="var(--muted)" fill="none"/>`;
    if (f.stripTop < f.top) s += `<path d="M${f.left} ${f.top}H${f.right}" stroke="var(--muted)" stroke-width="0.75" fill="none"/>`;
    s += text(list, spec.xTitle(data), (f.left + f.right) / 2, f.bottom + X_TITLE_DY, 'middle', 'var(--text)', 'axis', ' data-axis="x"');
    const yTitle = spec.yTitle(data), cy = (f.top + f.bottom) / 2, w = textWidth(yTitle);
    // rotated, its baseline placed so that the box from its ascent to its descent is centered on Y_TITLE_X
    const bx = Y_TITLE_X + (ASCENT - DESCENT) * FONT / 2;
    list.push({ kind: 'axis', text: plain(yTitle), x0: bx - ASCENT * FONT, x1: bx + DESCENT * FONT + (hasSub(yTitle) ? SUB : 0), y0: cy - w / 2, y1: cy + w / 2, rotated: true });
    s += `<text x="0" y="0" text-anchor="middle" font-size="${FONT}" fill="var(--text)" data-axis="y" transform="translate(${r2(bx)} ${r2(cy)}) rotate(-90)">${svgRuns(yTitle)}</text>`;
    return s + '</g>';
  }

  // The legend entries of a panel for a result: a style, its runs and, for the slab panel, a fixed slot
  function legendEntries(spec, r, model) {
    const p = r.plots;
    if (spec.key === 'profiles') return p.profiles.modes.map(m => ({ id: m.name, slot: m.j, style: MODE_STYLE(m.j), runs: [`${m.name}, `, it('n'), sub('eff'), `=${model.formatDecimals(m.neff, model.INDEX_DECIMALS)}`] }));
    if (spec.key === 'uw') {
      return [0, 1, 2, 3].map(j => ({ id: `TE${j}`, style: MODE_STYLE(j), runs: [`TE${j} branch`] }))
        .concat([{ id: 'circle', style: STYLES.circle, runs: ['circle of radius ', it('V')] }, { id: 'crossing', style: STYLES.crossing, runs: ['a guided mode'] }]);
    }
    if (spec.key === 'index') {
      return [
        { id: 'neff', style: STYLES.neff, runs: [it('n'), sub('eff'), ' of TE0'] },
        { id: 'ng', style: STYLES.ng, runs: [it('n'), sub('g', true), ' of TE0'] },
        { id: 'current', style: STYLES.current, runs: ['current ', it('d')] }
      ];
    }
    if (spec.key === 'gvd') {
      return [
        { id: 'beta2', style: STYLES.beta2, runs: [it('β'), sub('2'), ' of TE0'] },
        { id: 'current', style: STYLES.current, runs: ['current ', it('d')] },
        { id: 'clip', style: STYLES.clip, runs: ['above the frame'] },
        { id: 'inset', style: STYLES.inset, runs: ['inset: whole curve'] }
      ];
    }
    if (spec.key === 'spectrum') return [{ id: 'spectrum', style: STYLES.spectrum, runs: ['five lines, summed'] }, { id: 'window', style: STYLES.window, runs: ['zoom window'] }];
    if (spec.key === 'zoom') return [{ id: 'line', style: STYLES.line, runs: ['central line'] }, { id: 'half', style: STYLES.half, runs: ['half maximum'] }];
    return [
      { id: 'inside', style: STYLES.inside, runs: ['within ', it('κ'), '/2', it('π')] },
      { id: 'outside', style: STYLES.outside, runs: ['beyond ', it('κ'), '/2', it('π')] },
      { id: 'second', style: STYLES.second, runs: ['½', it('ζ'), sub('2'), it('μ'), '²'] },
      { id: 'band', style: STYLES.band, runs: ['±', it('κ'), '/2', it('π')] }
    ];
  }
  function legendSample(e, x0, y) {
    const st = e.style, x1 = x0 + LEGEND.sample, mid = x0 + LEGEND.sample / 2;
    if (st.marker === 'dot') return marker('dot', 'text', mid, y);
    if (st.marker && !st.width) return marker(st.marker, st.role, mid, y);
    if (st.fill) return `<rect x="${r2(x0)}" y="${r2(y - 5)}" width="${LEGEND.sample}" height="10" fill="${color(st.role)}" fill-opacity="${st.fill}" ${strokeOf(st)}/>`;
    return `<path d="M${r2(x0)} ${r2(y)}H${r2(x1)}" ${strokeOf(st)}/>` + (st.marker ? marker(st.marker, st.role, mid, y) : '');
  }
  function legendMarkup(list, entries, g) {
    let s = '<g data-part="legend">';
    const column = (g.W - 2 * LEGEND.left) / 2;
    entries.forEach((e, k) => {
      const slot = e.slot === undefined ? k : e.slot;
      const x0 = g.legend === 'side' ? g.right + LEGEND.sideGap : LEGEND.left + column * (slot % 2);
      const base = g.legend === 'side' ? g.top + LEGEND.first - 4 + LEGEND.pitch * slot : LEGEND.first + LEGEND.pitch * (slot >> 1), y = base - 4.5;
      s += `<g data-legend="${e.id}">${legendSample(e, x0, y)}`;
      s += text(list, e.runs, x0 + LEGEND.sample + LEGEND.gap, base, 'start', 'var(--text)', 'legend', ' data-legend-text="entry"') + '</g>';
    });
    return s + '</g>';
  }

  // The data of each panel, drawn into its frame
  function bodyMarkup(spec, data, f, list, model) {
    let body = '';
    if (spec.key === 'profiles') {
      const [a, b] = data.faces.map(f.X);
      body += `<rect data-part="core" x="${r2(a)}" y="${r2(f.stripTop)}" width="${r2(b - a)}" height="${r2(f.bottom - f.stripTop)}" fill="${color(STYLES.core.role)}" fill-opacity="${STYLES.core.fill}" stroke="none"/>`;
      const base = f.stripTop + 16, n = v => model.formatDecimals(v, 2);
      body += text(list, [it('n'), sub('1'), `=${n(data.n1)}`], f.X(0), base, 'middle', 'var(--text)', 'strip', ' data-strip="core"');
      for (const x of [-1.6, 1.6]) body += text(list, [it('n'), sub('2'), `=${n(data.n2)}`], f.X(x), base, 'middle', 'var(--muted)', 'strip', ' data-strip="cladding"');
      for (const m of data.modes) body += seriesMarkup(m.name, MODE_STYLE(m.j), model.cutPolyline(m.points, data.yFrame), f);
      body += tailsMarkup(data, f);
    } else if (spec.key === 'uw') {
      for (const br of data.branches) body += seriesMarkup(`branch-${br.j}`, MODE_STYLE(br.j), [br.points], f, br.guided ? 1 : FAINT);
      body += seriesMarkup('circle', STYLES.circle, [data.circle], f);
      body += `<g data-part="crossings">${data.crossings.map(c => marker('dot', MODE_STYLE(c.j).role, f.X(c.u), f.Y(c.w))).join('')}</g>`;
      const y = Math.max(f.top + ASCENT * FONT + 1, f.Y(data.V) - 5);
      body += text(list, [it('V')], f.X(0) + 6, y, 'start', color(STYLES.circle.role), 'label', ` data-label="V"${HALO}`);
    } else if (spec.key === 'index') {
      const levels = [[data.n1, [it('n'), sub('1')]], [data.n2, [it('n'), sub('2')]]];
      body += linePaths('levels', STYLES.level, levels.map(([v]) => `M${f.left} ${r2(f.Y(v))}H${f.right}`));
      for (const [v, runs] of levels) body += text(list, runs, f.right + MARGIN_LABEL_GAP, f.Y(v) + 4.5, 'start', 'var(--text)', 'level', ' data-level="label"');
      body += seriesMarkup('neff', STYLES.neff, data.neff, f) + seriesMarkup('ng', STYLES.ng, data.ng, f);
      body += marksMarkup(data.above, f);
      const x = f.X(data.current.d);
      body += linePaths('current', STYLES.current, [`M${r2(x)} ${f.top}V${f.bottom}`]);
      body += `<g data-part="current">${marker('filled', STYLES.neff.role, x, f.Y(data.current.neff))}${marker('open', STYLES.ng.role, x, f.Y(data.current.ng))}</g>`;
    } else if (spec.key === 'gvd') {
      body += linePaths('zero', STYLES.level, [`M${f.left} ${r2(f.Y(0))}H${f.right}`]);
      body += seriesMarkup('beta2', STYLES.beta2, data.pieces, f);
      body += marksMarkup(data.above, f);
      const x = f.X(data.current.d);
      body += linePaths('current', STYLES.current, [`M${r2(x)} ${f.top}V${f.bottom}`]);
      body += data.current.above
        ? `<g data-part="current" data-above="true"><path d="M${r2(x - TRI)} ${f.top}H${r2(x + TRI)}L${r2(x)} ${f.top - 8}Z" fill="${color(STYLES.beta2.role)}" stroke="none"/></g>`
        : `<g data-part="current">${marker('filled', STYLES.beta2.role, x, f.Y(data.current.beta2))}</g>`;
      body += insetMarkup(data, f);
    } else if (spec.key === 'spectrum') {
      const w0 = f.X(data.window.from), w1 = f.X(data.window.to), wc = (w0 + w1) / 2, ww = Math.max(MIN_WINDOW, w1 - w0);
      body += `<rect data-part="window" x="${r2(wc - ww / 2)}" y="${r2(f.Y(0))}" width="${r2(ww)}" height="${r2(f.bottom - f.Y(0))}" fill="${color(STYLES.window.role)}" fill-opacity="${STYLES.window.fill}" ${strokeOf(STYLES.window)}/>`;
      body += seriesMarkup('spectrum', STYLES.spectrum, data.pieces, f);
      const ya = f.Y(-48);
      body += `<g data-part="fsr">${doubleArrow(f.X(data.fsr.from), f.X(data.fsr.to), ya, STYLES.fsr)}</g>`;
      body += text(list, ['Ω/2', it('π')], (f.X(data.fsr.from) + f.X(data.fsr.to)) / 2, ya + 15, 'middle', color(STYLES.fsr.role), 'label', ` data-label="fsr"${HALO}`);
      for (const line of data.lines) {
        const runs = line.mu === 0 ? [it('l'), sub('0')] : [it('l'), sub('0'), `${line.mu < 0 ? MINUS : '+'}${Math.abs(line.mu)}`];
        body += text(list, runs, f.X(line.x), f.Y(0) - 5, 'middle', 'var(--text)', 'label', ` data-label="mode"${HALO}`);
      }
    } else if (spec.key === 'zoom') {
      body += linePaths('half', STYLES.half, [`M${f.left} ${r2(f.Y(0.5))}H${f.right}`]);
      body += seriesMarkup('line', STYLES.line, [data.points], f);
      const y = f.Y(0.5);
      body += `<g data-part="width">${doubleArrow(f.X(data.half[0]), f.X(data.half[1]), y, STYLES.width)}</g>`;
      body += text(list, [it('κ'), '/2', it('π')], f.X(0), y - 7, 'middle', color(STYLES.width.role), 'label', ` data-label="kappa"${HALO}`);
    } else {
      const yb = [f.Y(data.band), f.Y(-data.band)];
      body += `<rect data-part="band" x="${f.left}" y="${r2(yb[0])}" width="${f.right - f.left}" height="${r2(yb[1] - yb[0])}" fill="${color(STYLES.band.role)}" fill-opacity="${STYLES.band.fill}" stroke="none"/>`;
      body += linePaths('band', STYLES.band, yb.map(y => `M${f.left} ${r2(y)}H${f.right}`));
      body += seriesMarkup('second', STYLES.second, data.pieces, f);
      body += `<g data-part="dots">${data.dots.map(d => marker(d.inside ? 'filled' : 'open', STYLES.inside.role, f.X(d.mu), f.Y(d.y), DOT_R)).join('')}</g>`;
    }
    return body;
  }
  // The tails: for each mode whose 1/gamma is longer than the cladding shown, an arrowhead of its color pointing out
  // at each edge of the window, its tip on the edge where the profile meets it
  function tailsMarkup(data, f) {
    let s = '';
    for (const m of data.modes) {
      if (!m.past) continue;
      const c = color(MODE_STYLE(m.j).role);
      for (const [x, v] of m.edges) {
        const dir = x < 0 ? -1 : 1, tip = f.X(x), y = f.Y(Math.max(data.yFrame[0], Math.min(data.yFrame[1], v)));
        s += `<path data-tail="${m.name}" d="M${r2(tip)} ${r2(y)}L${r2(tip - dir * HEAD)} ${r2(y - HEAD_W)}L${r2(tip - dir * HEAD)} ${r2(y + HEAD_W)}Z" fill="${c}" stroke="none"/>`;
      }
    }
    return s ? `<g data-part="tails">${s}</g>` : '';
  }
  // The inset of the dispersion panel: from the corner (in the frame's units) to the frame's top right, less a gap;
  // inside it the whole curve over the thickness grid, scaled to its own range and the frame's, with the frame's
  // range as a band and the current thickness as a dot
  function insetBox(data, f) {
    const c = data.inset.corner, box = { x0: f.X(c[0]), x1: f.right - INSET_PAD, y0: f.top + INSET_PAD, y1: f.Y(c[1]) };
    const lo = Math.min(data.inset.range[0], data.yFrame[0]), hi = Math.max(data.inset.range[1], data.yFrame[1]);
    const inner = { x0: box.x0 + INSET_IN, x1: box.x1 - INSET_IN, y0: box.y0 + INSET_IN, y1: box.y1 - INSET_IN };
    const X = v => inner.x0 + (inner.x1 - inner.x0) * (v - data.xFrame[0]) / (data.xFrame[1] - data.xFrame[0]);
    const Y = v => inner.y1 - (inner.y1 - inner.y0) * (v - lo) / (hi - lo);
    return { box, inner, lo, hi, X, Y };
  }
  function insetMarkup(data, f) {
    const b = insetBox(data, f), st = STYLES.inset, c = color(st.role);
    let s = `<g data-part="inset"><rect data-inset="box" x="${r2(b.box.x0)}" y="${r2(b.box.y0)}" width="${r2(b.box.x1 - b.box.x0)}" height="${r2(b.box.y1 - b.box.y0)}" fill="var(--panel)" stroke="var(--muted)" stroke-width="0.75"/>`;
    s += `<rect data-inset="band" x="${r2(b.inner.x0)}" y="${r2(b.Y(data.yFrame[1]))}" width="${r2(b.inner.x1 - b.inner.x0)}" height="${r2(b.Y(data.yFrame[0]) - b.Y(data.yFrame[1]))}" fill="${c}" fill-opacity="${st.fill}" stroke="${c}" stroke-width="${st.width}"/>`;
    s += `<path data-inset="curve" d="${data.inset.whole.map((p, i) => `${i ? 'L' : 'M'}${r2(b.X(p[0]))} ${r2(b.Y(p[1]))}`).join('')}" stroke="${color(STYLES.beta2.role)}" stroke-width="1.25" fill="none"/>`;
    s += `<circle data-inset="current" cx="${r2(b.X(data.current.d))}" cy="${r2(b.Y(data.current.beta2))}" r="2.5" fill="${color(STYLES.beta2.role)}" stroke="none"/>`;
    return s + '</g>';
  }
  // The clip marks: a bar on the top edge over each run of thicknesses cut off above the frame
  function marksMarkup(runs, f) {
    if (!runs.length) return '';
    return linePaths('clip', STYLES.clip, runs.map(u => `M${r2(f.X(u.cutFrom))} ${f.top}H${r2(f.X(u.cutTo))}`));
  }

  // The full SVG of one panel for a result at width W
  function plotMarkup(spec, r, model, W = W_DEFAULT) {
    const list = [], data = r.plots[spec.key], xFrame = data.xFrame || data.frame, xt = spec.xTicks(data);
    const edge = xt.filter(t => t.v >= xFrame[1]).reduce((w, t) => Math.max(w, textWidth([t.text])), 0);
    const g = geometry(spec, W, edge);
    const f = frameOf(g, xFrame, data.yFrame || data.frame);
    const entries = legendEntries(spec, r, model);
    const body = bodyMarkup(spec, data, f, list, model);
    const svg = `<svg xmlns="${SVG_NS}" viewBox="0 0 ${g.W} ${g.height}" width="100%" role="img" aria-label="${esc(spec.title || spec.id)}" data-output="${spec.id}" style="min-width:${W_MIN}px;display:block">` +
      legendMarkup(list, entries, g) + axesMarkup(list, spec, f, data) + body + '</svg>';
    return { svg, texts: list, frame: f, entries, width: g.W, height: g.height };
  }

  StudyLab.register('ring-resonator-modes', function mount(root, ctx) {
    const model = ctx.model;
    const doc = root.ownerDocument || document;
    const view = typeof window !== 'undefined' ? window : null;
    const make = (tag, parent, className) => {
      const e = doc.createElement(tag);
      if (className) e.className = className;
      if (parent) parent.appendChild(e);
      return e;
    };
    const tex = s => ctx.tex(s);
    const layout = ctx.layout(root);
    // The plot region gives up its side padding, so that at a 360 px screen a cell is 318 px wide
    if (layout.plots && layout.plots.style) { layout.plots.style.paddingLeft = '0'; layout.plots.style.paddingRight = '0'; }
    ctx.controls.fromCard(layout.controls);
    // One column (the engine's narrow layout): the controls above the plots, so that a slider and the first panels
    // are in view together; two columns: the engine's order, the controls beside the plots
    const wrap = layout.controls && layout.controls.parentNode;
    let controlsFirst = null;
    function placeControls() {
      if (!wrap || !view || typeof view.getComputedStyle !== 'function' || !layout.controls.style || !layout.plots.style) return;
      const first = String(view.getComputedStyle(wrap).gridTemplateColumns || '').trim().split(/\s+/).filter(Boolean).length === 1;
      if (first === controlsFirst) return;
      controlsFirst = first;
      layout.controls.style.order = first ? '-1' : '';
      layout.controls.style.borderTop = first ? '0' : '';
      layout.plots.style.borderTop = first ? '1px solid var(--line)' : '';
    }
    placeControls();
    // The SDK's Defaults button carries no tooltip; give it the default's description
    if (layout.controls && typeof layout.controls.querySelectorAll === 'function') {
      for (const button of layout.controls.querySelectorAll('.presets button')) if (button.textContent === 'Defaults') button.title = DEFAULT_SHOWS;
    }

    // The panels in a grid of cells, each a figure with its title, its SVG and its notes
    const grid = make('div', layout.plots, 'lab-plot-grid');
    Object.assign(grid.style, { display: 'grid', gridTemplateColumns: `repeat(auto-fill, minmax(${GRID_MIN}px, 1fr))`, columnGap: `${GRID_GAP}px`, rowGap: '0', alignItems: 'start' });
    const outputs = ctx.card.outputs || [];
    const plots = PANELS.map(base => {
      const spec = Object.freeze({ ...base, title: (outputs.find(o => o.id === base.id) || {}).title || base.id });
      const cell = make('div', grid, 'lab-plot-cell');
      Object.assign(cell.style, { minWidth: '0' });
      const figure = make('figure', cell, 'study-plot');
      Object.assign(figure.style, { margin: '8px 0', overflowX: 'auto' });
      const caption = make('figcaption', figure, 'plot-title');
      caption.textContent = spec.title;
      const holder = make('div', figure, 'plot-svg');
      const note = make('div', figure, 'plot-note');
      // the lines are kept whether or not a note shows, so that nothing below moves when one appears
      Object.assign(note.style, { fontSize: `${NOTE_PX}px`, lineHeight: '1.5', padding: '2px 14px 0', color: 'var(--muted)', minHeight: `${spec.notes.length * 1.5 * NOTE_PX}px` });
      return { spec, cell, figure, caption, holder, note, markup: null, shown: null, lines: [], width: null };
    });
    const measure = p => drawnWidth(p.holder && typeof p.holder.getBoundingClientRect === 'function' ? p.holder.getBoundingClientRect().width : NaN);

    let destroyed = false, last = null;
    function drawPanel(p, r) {
      p.width = measure(p);
      p.markup = plotMarkup(p.spec, r, model, p.width);
      if (p.markup.svg !== p.shown) { p.holder.innerHTML = p.markup.svg; p.shown = p.markup.svg; }
    }
    function draw() {
      if (destroyed) return;
      const r = model.compute(ctx.state.all());
      last = r;
      for (const p of plots) {
        drawPanel(p, r);
        p.lines = p.spec.notes.filter(k => r.flags[k]).map(k => model.NOTES[k]);
        // every note keeps its line, shown or hidden, so that nothing below moves when one appears or goes
        p.note.innerHTML = p.spec.notes.map(k => `<div data-note="${k}"${r.flags[k] ? '' : ' style="visibility:hidden" aria-hidden="true"'}>${withTex(model.NOTES[k], tex)}</div>`).join('');
      }
      ctx.readouts(layout.readouts, r.readouts);
      ctx.warn(layout.notes, r.flags.bend ? model.NOTES.bend : null);
    }
    // A change of a cell's width redraws that panel at the next frame, from the last result
    let pending = null;
    const raf = view && typeof view.requestAnimationFrame === 'function' ? cb => view.requestAnimationFrame(cb) : cb => setTimeout(cb, 0);
    const caf = view && typeof view.cancelAnimationFrame === 'function' ? id => view.cancelAnimationFrame(id) : id => clearTimeout(id);
    function resized() {
      if (destroyed || pending !== null) return;
      pending = raf(() => { pending = null; if (destroyed || !last) return; placeControls(); for (const p of plots) if (measure(p) !== p.width) drawPanel(p, last); });
    }
    const observer = view && typeof view.ResizeObserver === 'function' ? new view.ResizeObserver(resized) : null;
    if (observer) { for (const p of plots) observer.observe(p.holder); if (wrap) observer.observe(wrap); }
    else if (view && typeof view.addEventListener === 'function') view.addEventListener('resize', resized);
    // Redraws on every state change, which the SDK's sliders send on each input event
    const unsubscribe = ctx.state.onChange(draw);
    draw();
    return {
      destroy() {
        destroyed = true; unsubscribe(); last = null;
        if (observer) observer.disconnect(); else if (view && typeof view.removeEventListener === 'function') view.removeEventListener('resize', resized);
        if (pending !== null) caf(pending);
      },
      // For the checks: the panels, the drawing helpers and the last update
      plots, PANELS, STYLES, FONT, SUB, ASCENT, DESCENT, LEFT, RIGHT, RIGHT_LEVELS, RECT_H, SQUARE_MAX, STRIP_H, LEGEND, W_MIN, W_MAX, W_DEFAULT,
      GRID_MIN, GRID_GAP, X_TITLE_DY, X_TICK_DY, TICK_GAP, Y_TITLE_X, MARGIN_LABEL_GAP, MIN_WINDOW, FAINT, DEFAULT_SHOWS, grid,
      INSET_PAD, INSET_IN, textWidth, plain, svgRuns, frameOf, geometry, drawnWidth, legendEntries, plotMarkup, withTex, insetBox, placeControls,
      get last() { return last; }, get controlsFirst() { return controlsFirst; }
    };
  });
})();

}).call(window);
