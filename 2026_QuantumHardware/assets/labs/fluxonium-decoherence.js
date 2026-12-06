/* fluxonium-decoherence: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['fluxonium-decoherence'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // The relaxation and dephasing times of a fluxonium against the external flux (section 23.5), made interactive.
  // The circuit is the fluxonium of Module 20:
  //   H = 4 E_C n^2 + (E_L/2) (phi - phi_ext)^2 - E_J cos(phi),   n = -i d/dphi,   phi_ext = 2 pi Phi_ext/Phi_0,
  // on wavefunctions on the whole line, with the external flux on the inductor and none on the junction. Energies
  // are E/h in GHz; the two lowest levels |0> and |1> give the transition f_01 = (E_1 - E_0)/h > 0 and
  // omega_10 = 2 pi f_01.
  //
  // The grid follows the shifted phase of Module 20's lab note (that lab now uses an oscillator basis): in the shifted phase x = phi - phi_ext, |x| <= W with
  // W = sqrt(2 (E_J + 40)/E_L) + 4 pi (energies in GHz), the target step 0.05 min(1, sqrt(10 E_C/E_J)), n_0 =
  // ceil(2 W/target) intervals and delta = 2 W/n_0; psi = 0 at the edges. The three-point difference makes H the
  // symmetric tridiagonal matrix with diagonal 8 E_C/delta^2 + U(phi_ext + x_j) and off-diagonal -4 E_C/delta^2.
  // At a whole or half flux quantum the matrix is written mirror symmetric and each state is made even or odd.
  // The two lowest eigenvalues by Sturm bisection, their vectors by inverse iteration (both copied from the spectrum
  // lab of Module 20, which copied them from the Cooper pair box lab).
  //
  // On one grid, with unit vectors v_0 and v_1 (so that a sum over the grid points is the integral):
  //   phi_01 = |sum v_0 x v_1|                      (the constant phi_ext drops out between different states)
  //   s_01   = |sum v_0 sin(phi/2) v_1|             (the operator the quasiparticles couple through)
  //   n_01   = (f_01/8 E_C) phi_01                  (the commutator [H, phi] = -8 i E_C n)
  //   dE_k/dphi_ext = -E_L <k|x|k>,  dE_k/dE_J = -<k|cos phi|k>   (Hellmann-Feynman), so that the slope against
  //   the flux in flux quanta is d f_01/d(Phi_ext/Phi_0) = -2 pi E_L (<1|x|1> - <0|x|0>) and the slope against E_J
  //   is d f_01/dE_J = <0|cos phi|0> - <1|cos phi|1>.
  //
  // At the chosen flux every quantity is computed on delta and on delta/2 and combined once, (4 X(delta/2) -
  // X(delta))/3 (one Richardson step). The second derivative in E_J: the slopes against E_J from two more solves at
  // E_J (1 +- 1e-3) on the same grid, so that the grid error cancels, and their central difference. The second
  // derivative in flux: the slopes against the flux at Phi +- 1e-3 and Phi +- 5e-4, each with the Richardson step in
  // delta, their central differences D(1e-3) and D(5e-4), and one Richardson step in the difference step,
  // (4 D(5e-4) - D(1e-3))/3. The Grid error estimate is the change of f_01 when both spacings are halved once more.
  //
  // The curves: 101 fluxes on [0, 1/2] in steps of 0.005, one grid each, mirrored onto (1/2, 1] by the symmetry
  // Phi -> 1 - Phi (f_01, the elements and the slopes against E_J are even about half a flux quantum, the slope
  // against the flux is odd). At every sample the two displaced solves at E_J (1 +- 1e-3); the second derivative
  // in flux from the slopes of the neighboring samples (step 0.005), except at the samples 0 and 1/2 (and 1),
  // where the slope vanishes and the method of the chosen flux is used.
  //
  // The rates, from the golden rule with the spectral densities of section 23.3 (kernel exp(+i omega tau), a
  // positive frequency absorbed by the bath): Gamma_down = |O_01|^2 S(omega_10)/hbar^2 and Gamma_up =
  // |O_01|^2 S(-omega_10)/hbar^2, each density in the form 2 hbar omega R/(1 - exp(-hbar omega/k_B T)) with the
  // element's own loss in place of R, which is positive at both signs and has no cancellation:
  //   capacitor:  O = q = -2 e n,         R = 1/(|omega| C Q_cap(omega)),  C = e^2/2 E_C,
  //               Q_cap(omega) = Q_6 (2 pi 6 GHz/|omega|)^p
  //   inductor:   O = phi_0 (phi - phi_ext), R = 1/(|omega| L Q_ind(omega)), L = phi_0^2/E_L, phi_0 = hbar/2e,
  //               Q_ind(omega) = Q_0.5 K0(z_0) sinh(z_0)/(K0(z) sinh(z)), z = hbar |omega|/2 k_B T, z_0 at 0.5 GHz
  //   junction:   O = sin(phi/2),         S = (hbar/e)^2 2 hbar omega Re Y_qp(omega)/(1 - exp(-hbar omega/k_B T)),
  //               Re Y_qp = sqrt(2/pi) (8 E_J/R_K Delta) (2 Delta/hbar |omega|)^(3/2) x_qp sqrt(z) K0(z) sinh(z)
  // and 1/T_1 of a channel is Gamma_down + Gamma_up. At exactly half a flux quantum the reflection phi -> 2 pi - phi
  // maps the potential onto itself and s_01 vanishes; there (the chosen flux at 1/2 and the curves' sample 1/2),
  // after the model confirms s_01 < 1e-7, the two quasiparticle rates are set to zero and the channel reads closed
  // by symmetry. At every other flux the element is used as computed, however small.
  //
  // Dephasing, from the dephasing rate of section 23.3 with omega_low = 2 pi x 1 Hz, omega_hi = 2 pi x 3 GHz and
  // t_exp = 10 us:
  //   gamma_phi^2 = 2 A^2 (d omega_10/d lambda)^2 |ln omega_low t_exp|
  //               + 2 A^4 (d^2 omega_10/d lambda^2)^2 (ln^2(omega_hi/omega_low) + 2 ln^2(omega_low t_exp)),
  // with lambda = Phi_ext/Phi_0 and A the flux noise amplitude in flux quanta, and with lambda = E_J/E_J0 and
  // A = A_J/E_J for critical-current noise (d omega/d lambda = E_J d omega/d E_J). T_phi = 1/gamma_phi.
  // Pure arithmetic: no DOM, no storage, no randomness, no time.

  const MINUS = '−';
  const LAB = 'fluxonium-decoherence';
  const TWO_PI = 2 * Math.PI;

  // Constants of nature, exact in the SI
  const PLANCK = 6.62607015e-34;               // J s
  const ELEMENTARY_CHARGE = 1.602176634e-19;   // C (and J per eV)
  const BOLTZMANN = 1.380649e-23;              // J/K
  const HBAR = PLANCK / TWO_PI;
  const PHI0 = HBAR / (2 * ELEMENTARY_CHARGE); // the reduced flux quantum phi_0 = hbar/2e, Wb
  const KLITZING = PLANCK / (ELEMENTARY_CHARGE * ELEMENTARY_CHARGE); // R_K = h/e^2, ohm
  const GHZ = 1e9;

  // The values the card states (the method and the fixed quantities)
  const CAP_REFERENCE_GHZ = 6;                 // the capacitor's law is referred to 6 GHz
  const IND_REFERENCE_GHZ = 0.5;               // the inductor's law is referred to 0.5 GHz
  const GAP_EV = 3.4e-4;                       // the superconducting gap Delta, eV
  const CUTOFF_LOW_HZ = 1;                     // omega_low = 2 pi x 1 Hz
  const CUTOFF_HIGH_HZ = 3e9;                  // omega_hi = 2 pi x 3 GHz
  const MEASUREMENT_TIME = 1e-5;               // t_exp, s
  const EJ_STEP = 1e-3;                        // the displaced solves at E_J (1 +- EJ_STEP)
  const FLUX_STEP_WIDE = 1e-3;                 // the flux steps of the curvature, flux quanta
  const FLUX_STEP_NARROW = 5e-4;
  const SYMMETRY_CUT = 1e-7;                   // s_01 below this at half a flux quantum confirms the symmetry
  const STEP = 0.05;                           // the grid step up to E_J/E_C = STEP_RATIO
  const STEP_RATIO = 10;
  const EDGE_ENERGY = 40;                      // GHz above the junction's depth at the grid edges
  const EDGE_PERIODS = 2;                      // and two more periods of the cosine
  const SWEEP_SAMPLES = 101;                   // fluxes k/200, k = 0..100, on [0, 1/2]
  const SWEEP_STEP = 0.005;
  const RESOLVED = 1e-12;                      // an element below this is not resolved and prints as the bound
  const K0_STEP = 0.05;                        // the trapezoid step of K0
  const K0_TAIL = 50;                          // the trapezoid stops where z (cosh t - 1) exceeds this

  const FLUX_GRID = 200;                       // Phi_ext/Phi_0 = k/200 with an integer k
  const QEXP_GRID = 20;                        // p = k/20
  const CIRCUITS = Object.freeze({
    device: Object.freeze({ EC: 2.39, EJ: 8.93, EL: 0.52 }),
    'loss-figure': Object.freeze({ EC: 3.6, EJ: 10.2, EL: 0.46 })
  });
  const IDS = Object.freeze(['circuit', 'flux', 'T', 'Q6', 'qexp', 'Qind', 'xqp', 'Aflux', 'Acc']);
  const NUMERIC = Object.freeze(IDS.slice(1));
  const RANGES = Object.freeze({
    flux: Object.freeze([0, 1]), T: Object.freeze([5, 100]), Q6: Object.freeze([1e5, 1e7]), qexp: Object.freeze([0, 1]),
    Qind: Object.freeze([1e7, 1e10]), xqp: Object.freeze([1e-8, 1e-4]), Aflux: Object.freeze([0.1, 10]), Acc: Object.freeze([1e-8, 1e-6])
  });
  const DEFAULTS = Object.freeze({ circuit: 'device', flux: 0.5, T: 15, Q6: 1e6, qexp: 0.7, Qind: 5e8, xqp: 3e-6, Aflux: 1, Acc: 1e-7 });
  const MUTATIONS = Object.freeze(['no-hbar-over-e', 'kernel-sign', 'no-sgn', 'sweet-spot-difference']);

  // Fixed frames, in seconds on log axes and flux quanta: nothing rescales while a control moves
  const FRAMES = Object.freeze({
    t1: Object.freeze({ x: Object.freeze([0, 1]), y: Object.freeze([1e-6, 10]) }),
    tphi: Object.freeze({ x: Object.freeze([0, 1]), y: Object.freeze([1e-7, 100]) })
  });
  const SERIES = Object.freeze({
    t1: Object.freeze(['capacitive', 'inductive', 'quasiparticle', 'total']),
    tphi: Object.freeze(['flux', 'cc'])
  });
  // The states panel: a fixed frame for both circuits and every flux, the phase from -3 pi to 5 pi (centered on pi)
  // and the energy from -11 to 10 GHz; at most STATES_POINTS samples of the grid inside it; each state drawn about
  // its level as E_k/h + WAVE_SCALE psi_k, in GHz per rad^(-1/2)
  const STATES_FRAME = Object.freeze({ x: Object.freeze([-3 * Math.PI, 5 * Math.PI]), y: Object.freeze([-11, 10]) });
  const STATES_POINTS = 400;
  const WAVE_SCALE = 5;
  // The three relaxation channels in the order of the circuit drawing: the capacitor, the junction, the inductor
  const CHANNELS = Object.freeze(['cap', 'qp', 'ind']);

  // Readouts in display order: [id, label, kind]
  const READOUTS = Object.freeze([
    ['r-f01', 'First transition $f_{01}$', 'frequency'],
    ['r-phi01', 'Phase element $|\\langle0|\\hat\\varphi|1\\rangle|$', 'element'],
    ['r-n01', 'Charge element $|\\langle0|\\hat n|1\\rangle|$', 'element'],
    ['r-s01', 'Quasiparticle element $|\\langle0|\\sin(\\hat\\varphi/2)|1\\rangle|$', 'element'],
    ['r-qcap', 'Capacitor quality $Q_{\\text{cap}}(\\omega_{10})$', 'quality'],
    ['r-qind', 'Inductor quality $Q_{\\text{ind}}(\\omega_{10})$', 'quality'],
    ['r-t1cap', 'Capacitive $T_1^{\\text{cap}}$', 'time'],
    ['r-t1ind', 'Inductive $T_1^{\\text{ind}}$', 'time'],
    ['r-t1qp', 'Quasiparticle $T_1^{\\text{qp}}$', 'time'],
    ['r-t1', 'Total $T_1$', 'time'],
    ['r-tphi-flux', 'Flux noise $T_\\varphi$', 'time'],
    ['r-tphi-cc', 'Critical-current noise $T_\\varphi$', 'time'],
    ['r-coth', 'Thermal factor $\\coth(hf_{01}/2k_BT)$', 'number'],
    ['r-p1', 'Excited population $p_1=1/(1+e^{hf_{01}/k_BT})$', 'number'],
    ['r-grid', 'Grid error estimate', 'change']
  ].map(Object.freeze));
  const READOUT_IDS = Object.freeze(READOUTS.map(r => r[0]));
  const CLOSED = 'closed by symmetry';

  // ---------------------------------------------------------------------------
  // Parameters
  // ---------------------------------------------------------------------------

  const clamp = (v, [lo, hi]) => Math.min(hi, Math.max(lo, v));
  // The flux snaps to k/200 flux quanta, the temperature to whole millikelvin and the loss exponent to k/20, so
  // that zero, half a flux quantum, the samples of the curves and the presets are exact; the quality factors, the
  // density and the noise amplitudes (log sliders) are clamped to their ranges
  function parameters(params) {
    if (params === null || typeof params !== 'object') throw new TypeError('parameters must be an object');
    for (const key of Object.keys(params)) if (!Object.hasOwn(DEFAULTS, key)) throw new RangeError(`Unknown parameter ${key}`);
    const p = { ...DEFAULTS, ...params };
    if (typeof p.circuit !== 'string') throw new TypeError('circuit must be a string');
    if (!Object.hasOwn(CIRCUITS, p.circuit)) throw new RangeError(`Unknown circuit ${p.circuit}`);
    for (const key of NUMERIC) if (typeof p[key] !== 'number' || !Number.isFinite(p[key])) throw new TypeError(`${key} must be a finite number`);
    const kflux = Math.round(clamp(p.flux, RANGES.flux) * FLUX_GRID) + 0, flux = kflux / FLUX_GRID;
    const T = Math.round(clamp(p.T, RANGES.T)) + 0, qexp = (Math.round(clamp(p.qexp, RANGES.qexp) * QEXP_GRID) + 0) / QEXP_GRID;
    const values = {
      circuit: p.circuit, flux, T, Q6: clamp(p.Q6, RANGES.Q6), qexp, Qind: clamp(p.Qind, RANGES.Qind),
      xqp: clamp(p.xqp, RANGES.xqp), Aflux: clamp(p.Aflux, RANGES.Aflux), Acc: clamp(p.Acc, RANGES.Acc)
    };
    const { EC, EJ, EL } = CIRCUITS[p.circuit];
    return { values, ...values, kflux, half: 2 * kflux === FLUX_GRID, EC, EJ, EL, kelvin: T / 1000, mutation: null, level: 0 };
  }
  function checkEnergies(EC, EJ, EL) {
    for (const [name, v] of [['E_C', EC], ['E_J', EJ], ['E_L', EL]]) if (typeof v !== 'number' || !Number.isFinite(v)) throw new TypeError(`${name} must be a finite number`);
    if (!(EC > 0) || !(EL > 0) || !(EJ >= 0)) throw new RangeError('E_C and E_L must be positive and E_J nonnegative');
  }
  // The settings of one evaluation: the parameters, and the test-only overrides that the view never passes (a
  // circuit outside the two choices, a temperature outside the slider's range, a mutation of the model, and the
  // grid level: 1 halves both spacings of the Richardson step)
  const TEST_KEYS = Object.freeze(['EC', 'EJ', 'EL', 'T', 'mutation', 'level']);
  function settings(params, testOnly = null) {
    const s = parameters(params);
    if (testOnly === null || testOnly === undefined) return s;
    if (typeof testOnly !== 'object') throw new TypeError('testOnly must be an object');
    for (const key of Object.keys(testOnly)) if (!TEST_KEYS.includes(key)) throw new RangeError(`Unknown test-only option ${key}`);
    const out = { ...s };
    for (const key of ['EC', 'EJ', 'EL']) if (testOnly[key] !== undefined) out[key] = testOnly[key];
    checkEnergies(out.EC, out.EJ, out.EL);
    if (testOnly.T !== undefined) {
      if (typeof testOnly.T !== 'number' || !(testOnly.T > 0) || !Number.isFinite(testOnly.T)) throw new RangeError('the test-only temperature must be positive');
      out.T = testOnly.T; out.kelvin = testOnly.T / 1000;
    }
    if (testOnly.mutation !== undefined && testOnly.mutation !== null) {
      if (!MUTATIONS.includes(testOnly.mutation)) throw new RangeError(`Unknown mutation ${testOnly.mutation}`);
      out.mutation = testOnly.mutation;
    }
    if (testOnly.level !== undefined) {
      if (!Number.isInteger(testOnly.level) || testOnly.level < 0 || testOnly.level > 2) throw new RangeError('the grid level is 0, 1 or 2');
      out.level = testOnly.level;
    }
    return out;
  }

  // ---------------------------------------------------------------------------
  // The grid (the spectrum lab of Module 20)
  // ---------------------------------------------------------------------------

  const stepFor = (EC, EJ) => STEP * Math.min(1, Math.sqrt(STEP_RATIO * EC / EJ));
  const halfWidth = (EJ, EL) => Math.sqrt(2 * (EJ + EDGE_ENERGY) / EL) + EDGE_PERIODS * TWO_PI;
  // The half-width W, the number of intervals n_0 and the step delta = 2 W/n_0. It depends on the circuit alone:
  // the loss values and the temperature never enter the grid
  function gridFor(EC, EJ, EL) {
    checkEnergies(EC, EJ, EL);
    const W = halfWidth(EJ, EL), intervals = Math.ceil(2 * W / stepFor(EC, EJ));
    return { W, intervals, delta: 2 * W / intervals, target: stepFor(EC, EJ) };
  }
  // A flux at which the potential is even in x: a whole or half flux quantum
  const symmetricFlux = flux => Math.abs(2 * flux - Math.round(2 * flux)) < 1e-12;

  // The matrix on n intervals of [-W, W]: diagonal d, off-diagonal e, the points x_j and phi_j = phi_ext + x_j
  function hamiltonian(EC, EJ, EL, flux, W, n) {
    const size = n - 1, delta = 2 * W / n, kin = 4 * EC / (delta * delta), pe = TWO_PI * flux;
    const d = new Float64Array(size), e = new Float64Array(Math.max(0, size - 1)), x = new Float64Array(size), phi = new Float64Array(size);
    const mirror = symmetricFlux(flux);
    for (let j = 0; j < size; j++) {
      const i = mirror && j >= size / 2 ? size - 1 - j : j;
      const xi = -W + (i + 1) * delta;
      x[j] = i === j ? xi : -xi;
      d[j] = 2 * kin + 0.5 * EL * xi * xi - EJ * Math.cos(pe + xi);
      phi[j] = pe + x[j];
    }
    e.fill(-kin);
    let floor = Infinity;
    for (let j = 0; j < size; j++) floor = Math.min(floor, d[j] - 2 * kin);
    return { d, e, x, phi, delta, kin, floor, mirror, size, flux, W, n };
  }

  // ---------------------------------------------------------------------------
  // The tridiagonal solvers (copied from the spectrum lab of Module 20)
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
  // The counts at seven points in one pass (the seven recurrences are independent, so they run side by side)
  function sturmCount7(d, e2, x, out) {
    const x1 = x[0], x2 = x[1], x3 = x[2], x4 = x[3], x5 = x[4], x6 = x[5], x7 = x[6], d0 = d[0];
    let q1 = d0 - x1, q2 = d0 - x2, q3 = d0 - x3, q4 = d0 - x4, q5 = d0 - x5, q6 = d0 - x6, q7 = d0 - x7;
    let c1 = q1 < 0 ? 1 : 0, c2 = q2 < 0 ? 1 : 0, c3 = q3 < 0 ? 1 : 0, c4 = q4 < 0 ? 1 : 0, c5 = q5 < 0 ? 1 : 0, c6 = q6 < 0 ? 1 : 0, c7 = q7 < 0 ? 1 : 0;
    for (let i = 1; i < d.length; i++) {
      const di = d[i], f = e2[i - 1];
      if (q1 === 0) q1 = 1e-300;
      if (q2 === 0) q2 = 1e-300;
      if (q3 === 0) q3 = 1e-300;
      if (q4 === 0) q4 = 1e-300;
      if (q5 === 0) q5 = 1e-300;
      if (q6 === 0) q6 = 1e-300;
      if (q7 === 0) q7 = 1e-300;
      q1 = di - x1 - f / q1; q2 = di - x2 - f / q2; q3 = di - x3 - f / q3; q4 = di - x4 - f / q4;
      q5 = di - x5 - f / q5; q6 = di - x6 - f / q6; q7 = di - x7 - f / q7;
      if (q1 < 0) c1++;
      if (q2 < 0) c2++;
      if (q3 < 0) c3++;
      if (q4 < 0) c4++;
      if (q5 < 0) c5++;
      if (q6 < 0) c6++;
      if (q7 < 0) c7++;
    }
    out[0] = c1; out[1] = c2; out[2] = c3; out[3] = c4; out[4] = c5; out[5] = c6; out[6] = c7;
  }

  // The lowest k eigenvalues, ascending, by Sturm counts: every count at a point x bounds every level at once
  // (level j lies below x when the count exceeds j, else at or above x). The floor is a lower bound of the spectrum
  // (for the circuit, the lowest potential, since the difference operator is positive); without one, Gershgorin's.
  // A guess for each level in the interval [guess - below, guess + above] places its first bracket. Then each pass
  // counts at seven points, the midpoints of the seven widest brackets still open (or, with fewer open, several
  // points spread in each), until every bracket is narrower than 1e-12 of its level's size (at least 1e-12 absolute).
  function tridiagEigenvalues(d, e, k, floor, guess = null, below = 0.05, above = 0.05) {
    const n = d.length, count = Math.min(k, n), e2 = new Float64Array(Math.max(0, n - 1));
    for (let i = 0; i < n - 1; i++) e2[i] = e[i] * e[i];
    if (floor === undefined) {
      floor = Infinity;
      for (let i = 0; i < n; i++) floor = Math.min(floor, d[i] - (i > 0 ? Math.abs(e[i - 1]) : 0) - (i < n - 1 ? Math.abs(e[i]) : 0));
    }
    if (count === 0) return [];
    const lo = new Float64Array(count).fill(floor - 1e-9 * (1 + Math.abs(floor))), hi = new Float64Array(count).fill(Infinity);
    const xs = new Float64Array(7), cs = [0, 0, 0, 0, 0, 0, 0];
    let queue = [];
    const flush = () => {
      for (let start = 0; start < queue.length; start += 7) {
        for (let p = 0; p < 7; p++) xs[p] = queue[Math.min(start + p, queue.length - 1)];
        sturmCount7(d, e2, xs, cs);
        for (let p = 0; p < 7; p++) {
          const x = xs[p], c = cs[p];
          for (let j = 0; j < count; j++) {
            if (c > j) { if (x < hi[j]) hi[j] = x; } else if (x > lo[j]) lo[j] = x;
          }
        }
      }
      queue = [];
    };
    if (guess) {
      for (let j = 0; j < count && j < guess.length; j++) queue.push(guess[j] - (typeof below === 'number' ? below : below[j]), guess[j] + (typeof above === 'number' ? above : above[j]));
      flush();
    }
    // an upper bound for the highest level asked for
    for (let span = 1; hi[count - 1] === Infinity; span *= 128) {
      for (let p = 0; p < 7; p++) queue.push(floor + span * 2 ** p);
      flush();
    }
    const open = j => {
      const width = hi[j] - lo[j], mid = 0.5 * (lo[j] + hi[j]);
      return width > 1e-12 * Math.max(1, Math.abs(lo[j]), Math.abs(hi[j])) && mid > lo[j] && mid < hi[j];
    };
    for (;;) {
      const list = [];
      for (let j = 0; j < count; j++) if (open(j) && !(j > 0 && lo[j] === lo[j - 1] && hi[j] === hi[j - 1] && list.includes(j - 1))) list.push(j);
      if (list.length === 0) break;
      if (list.length >= 7) {
        list.sort((i, j) => (hi[j] - lo[j]) - (hi[i] - lo[i]));
        for (let p = 0; p < 7; p++) queue.push(0.5 * (lo[list[p]] + hi[list[p]]));
      } else {
        const per = Math.floor(7 / list.length), extra = 7 - per * list.length;
        list.forEach((j, i) => {
          const q = per + (i < extra ? 1 : 0), width = hi[j] - lo[j];
          for (let p = 1; p <= q; p++) queue.push(lo[j] + width * p / (q + 1));
        });
      }
      flush();
    }
    return Array.from({ length: count }, (_, j) => 0.5 * (lo[j] + hi[j]));
  }

  // The eigenvector at the eigenvalue lambda by inverse iteration: (T - lambda) is factored once by Gaussian
  // elimination with partial pivoting (a zero pivot replaced by the rounding unit times the norm), then three to
  // eight solves from a fixed start vector, each start and each result orthogonalized against the given states,
  // until the residual is below 1e-13 of the norm. For a mirror-symmetric matrix the state is then made even or odd
  // (the larger of its two parts). Normalized to unit length, with the sign rule.
  function tridiagEigenvector(d, e, lambda, below = [], mirror = false) {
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
    const orthogonal = y => {
      for (let pass = 0; pass < 2; pass++) for (const v of below) {
        let s = 0;
        for (let i = 0; i < n; i++) s += v[i] * y[i];
        for (let i = 0; i < n; i++) y[i] -= s * v[i];
      }
      return y;
    };
    let x = new Float64Array(n);
    for (let i = 0; i < n; i++) x[i] = 1 + 0.01 * i;
    for (let it = 0; it < 8; it++) {
      x = orthogonal(solve(orthogonal(x)));
      if (it >= 2 && residual(d, e, lambda, normalized(x)) < 1e-13 * Math.max(norm, 1)) break;
    }
    if (mirror) {
      const even = new Float64Array(n), odd = new Float64Array(n);
      let se = 0, so = 0;
      for (let i = 0; i < n; i++) {
        even[i] = 0.5 * (x[i] + x[n - 1 - i]); odd[i] = 0.5 * (x[i] - x[n - 1 - i]);
        se += even[i] * even[i]; so += odd[i] * odd[i];
      }
      x = orthogonal(se >= so ? even : odd);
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
  // The sign rule: the component of largest magnitude positive (between components equal to within a relative
  // 1e-12, the one with the lowest index)
  function signed(x) {
    let big = 0;
    for (let i = 0; i < x.length; i++) big = Math.max(big, Math.abs(x[i]));
    let at = 0;
    while (Math.abs(x[at]) < big * (1 - 1e-12)) at++;
    if (x[at] < 0) for (let i = 0; i < x.length; i++) x[i] = -x[i] + 0;
    return x;
  }
  // max_j |((T - lambda) c)_j|, in GHz for the circuit's matrix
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
  // The two lowest levels, their states and the sums over one grid
  // ---------------------------------------------------------------------------

  // One grid of n intervals on [-W, W]: f_01, the elements and the Hellmann-Feynman slopes. The phase element
  // carries the sign of sum v_0 x v_1, and the quasiparticle element is given the same sign convention (both change
  // sign together when a state's sign does), so that the two grids of a Richardson step are combined alike.
  // states: false gives the levels alone.
  function solveGrid(EC, EJ, EL, flux, W, n, states = true) {
    const H = hamiltonian(EC, EJ, EL, flux, W, n);
    const [e0, e1] = tridiagEigenvalues(H.d, H.e, 2, H.floor);
    const out = { e0, e1, f01: e1 - e0, mirror: H.mirror, n };
    if (!states) return out;
    const v0 = tridiagEigenvector(H.d, H.e, e0, [], H.mirror), v1 = tridiagEigenvector(H.d, H.e, e1, [], H.mirror);
    let x00 = 0, x11 = 0, x01 = 0, c00 = 0, c11 = 0, s01 = 0;
    const { x, phi, size } = H;
    for (let j = 0; j < size; j++) {
      const a = v0[j], b = v1[j], xj = x[j], pj = phi[j], c = Math.cos(pj);
      x00 += a * a * xj; x11 += b * b * xj; x01 += a * xj * b;
      c00 += a * a * c; c11 += b * b * c; s01 += a * Math.sin(0.5 * pj) * b;
    }
    const sign = x01 < 0 ? -1 : 1;
    out.phi01 = Math.abs(x01);
    out.s01 = sign * s01;
    out.slopeFlux = -TWO_PI * EL * (x11 - x00);
    out.slopeEJ = c00 - c11;
    return out;
  }
  const richardson = (coarse, fine) => (4 * fine - coarse) / 3;
  // One Richardson step over the grids of n and 2 n intervals
  function pairOf(EC, EJ, EL, flux, W, n) {
    const a = solveGrid(EC, EJ, EL, flux, W, n), b = solveGrid(EC, EJ, EL, flux, W, 2 * n);
    return {
      coarse: a, fine: b, f01: richardson(a.f01, b.f01), phi01: richardson(a.phi01, b.phi01), s01: richardson(a.s01, b.s01),
      slopeFlux: richardson(a.slopeFlux, b.slopeFlux), slopeEJ: richardson(a.slopeEJ, b.slopeEJ)
    };
  }
  // The second derivative in flux at the flux Phi from slopes with the Richardson step in delta: the central
  // differences D(h) = (s(Phi + h) - s(Phi - h))/2h at h = 1e-3 and 5e-4, and (4 D(5e-4) - D(1e-3))/3
  function fluxCurvature(EC, EJ, EL, flux, W, n) {
    const D = h => (pairOf(EC, EJ, EL, flux + h, W, n).slopeFlux - pairOf(EC, EJ, EL, flux - h, W, n).slopeFlux) / (2 * h);
    return richardson(D(FLUX_STEP_WIDE), D(FLUX_STEP_NARROW));
  }

  // Everything the readouts need at one flux: the Richardson step (delta and delta/2 at level 0; delta/2 and delta/4
  // at level 1), the two displaced solves in E_J, the curvature in flux and the Grid error estimate (f_01 with both
  // spacings halved once more)
  function knobSpectrum(EC, EJ, EL, flux, level = 0) {
    checkEnergies(EC, EJ, EL);
    if (typeof flux !== 'number' || !Number.isFinite(flux)) throw new TypeError('the flux must be a finite number');
    const grid = gridFor(EC, EJ, EL), W = grid.W, n = grid.intervals * 2 ** level;
    const base = pairOf(EC, EJ, EL, flux, W, n);
    let curvEJ = 0;
    if (EJ > 0) {
      const up = pairOf(EC, EJ * (1 + EJ_STEP), EL, flux, W, n), down = pairOf(EC, EJ * (1 - EJ_STEP), EL, flux, W, n);
      curvEJ = (up.slopeEJ - down.slopeEJ) / (2 * EJ * EJ_STEP);
    }
    const curvFlux = fluxCurvature(EC, EJ, EL, flux, W, n);
    const quarter = solveGrid(EC, EJ, EL, flux, W, 4 * n, false);
    const refined = richardson(base.fine.f01, quarter.f01);
    return {
      flux, EC, EJ, EL, grid, intervals: n, level, f01: base.f01, phi01: base.phi01, s01: Math.abs(base.s01),
      s01Coarse: Math.abs(base.coarse.s01), s01Fine: Math.abs(base.fine.s01),
      slopeFlux: base.slopeFlux, slopeEJ: base.slopeEJ, curvFlux, curvEJ, refined, gridError: Math.abs(refined - base.f01)
    };
  }

  // The curves' spectrum: the 101 fluxes k/200 on [0, 1/2], one grid each, with the displaced solves in E_J at
  // every sample; the curvature in flux from the neighbors' slopes, and by the method of the chosen flux at the
  // samples 0 and 1/2; then mirrored onto the 201 fluxes of [0, 1]. It depends on the circuit alone.
  function sweepSpectrum(EC, EJ, EL, mutation = null) {
    checkEnergies(EC, EJ, EL);
    const grid = gridFor(EC, EJ, EL), W = grid.W, n = grid.intervals, half = [];
    for (let i = 0; i < SWEEP_SAMPLES; i++) {
      const flux = i / FLUX_GRID, a = solveGrid(EC, EJ, EL, flux, W, n);
      let curvEJ = 0;
      if (EJ > 0) {
        const up = solveGrid(EC, EJ * (1 + EJ_STEP), EL, flux, W, n), down = solveGrid(EC, EJ * (1 - EJ_STEP), EL, flux, W, n);
        curvEJ = (up.slopeEJ - down.slopeEJ) / (2 * EJ * EJ_STEP);
      }
      half.push({ flux, f01: a.f01, phi01: a.phi01, s01: Math.abs(a.s01), slopeFlux: a.slopeFlux, slopeEJ: a.slopeEJ, curvEJ, curvFlux: NaN, curvMethod: 'neighbors' });
    }
    const last = SWEEP_SAMPLES - 1;
    for (let i = 1; i < last; i++) half[i].curvFlux = (half[i + 1].slopeFlux - half[i - 1].slopeFlux) / (half[i + 1].flux - half[i - 1].flux);
    for (const i of [0, last]) {
      if (mutation === 'sweet-spot-difference') {
        // the neighbors' difference across the sweet spot, the slope beyond it given by the symmetry
        const inner = i === 0 ? half[1] : half[last - 1], step = 2 * SWEEP_STEP;
        half[i].curvFlux = i === 0 ? (inner.slopeFlux - -inner.slopeFlux) / step : (-inner.slopeFlux - inner.slopeFlux) / step;
      } else {
        half[i].curvFlux = fluxCurvature(EC, EJ, EL, half[i].flux, W, n);
        half[i].curvMethod = 'steps';
      }
    }
    const rows = [];
    for (let j = 0; j < 2 * SWEEP_SAMPLES - 1; j++) {
      const i = j <= last ? j : 2 * last - j, h = half[i];
      rows.push({ ...h, flux: j / FLUX_GRID, slopeFlux: j <= last ? h.slopeFlux : -h.slopeFlux + 0, mirrored: j > last });
    }
    return { EC, EJ, EL, grid, half, rows, mutation };
  }

  // The states panel at one flux: the potential U(phi)/h, the levels E_0/h and E_1/h and the states psi_0 and psi_1
  // (rad^(-1/2)) on the grid of spacing delta of the curves, without the Richardson step. The samples: the grid points
  // inside STATES_FRAME, every stride-th one counted from the point nearest the frame's center pi, with stride the
  // least integer that keeps their number at most STATES_POINTS (2 on both circuits, a spacing near 0.1 rad). At half
  // a flux quantum the frame's center is phi_ext and the samples come in mirror pairs about it (the number of
  // intervals is even on both circuits). psi_k = v_k/sqrt(delta), with v_k the unit vector of the grid, so that the
  // trapezoid sum of psi_k^2 over the samples is the weight of the state inside the frame. The sign rule is the
  // solver's: each state positive at its largest magnitude, and at a whole or half flux quantum, where each state is
  // even or odd about phi_ext, an odd state positive at its largest magnitude on the side phi < phi_ext. U/h is the
  // closed form (E_L/2) (phi - phi_ext)^2 - E_J cos(phi) at the same points.
  function statesAt(EC, EJ, EL, flux) {
    checkEnergies(EC, EJ, EL);
    if (typeof flux !== 'number' || !Number.isFinite(flux)) throw new TypeError('the flux must be a finite number');
    const grid = gridFor(EC, EJ, EL), H = hamiltonian(EC, EJ, EL, flux, grid.W, grid.intervals);
    const [e0, e1] = tridiagEigenvalues(H.d, H.e, 2, H.floor);
    const v0 = tridiagEigenvector(H.d, H.e, e0, [], H.mirror), v1 = tridiagEigenvector(H.d, H.e, e1, [], H.mirror);
    const pe = TWO_PI * flux, [a, b] = STATES_FRAME.x, center = 0.5 * (a + b) - pe, half = 0.5 * (b - a);
    // the grid point j holds x_j = -W + (j + 1) delta
    const at = x => (x + H.W) / H.delta - 1;
    const lo = Math.max(0, Math.ceil(at(center - half) - 1e-9)), hi = Math.min(H.size - 1, Math.floor(at(center + half) + 1e-9));
    const stride = Math.max(1, Math.ceil((hi - lo + 1) / STATES_POINTS));
    const mid = Math.min(hi, Math.max(lo, Math.round(at(center))));
    const phi = [], potential = [], psi0 = [], psi1 = [], index = [], f = 1 / Math.sqrt(H.delta);
    for (let j = mid - stride * Math.floor((mid - lo) / stride); j <= hi; j += stride) {
      const x = H.x[j];
      index.push(j);
      phi.push(H.phi[j]);
      potential.push(0.5 * EL * x * x - EJ * Math.cos(H.phi[j]));
      psi0.push(v0[j] * f + 0);
      psi1.push(v1[j] * f + 0);
    }
    return {
      flux, EC, EJ, EL, intervals: grid.intervals, delta: H.delta, stride, spacing: stride * H.delta, mirror: H.mirror,
      e0, e1, f01: e1 - e0, index, phi, potential, psi0, psi1, frame: STATES_FRAME, scale: WAVE_SCALE
    };
  }

  // ---------------------------------------------------------------------------
  // The losses: quality factors, the quasiparticle admittance, the densities and the rates
  // ---------------------------------------------------------------------------

  // K0(z) e^z = integral_0^inf exp(-z (cosh t - 1)) dt by the trapezoid rule, the step K0_STEP, to where the
  // exponent passes K0_TAIL (the integrand is even and analytic, so the trapezoid converges geometrically)
  function besselK0Scaled(z) {
    if (typeof z !== 'number' || !(z > 0) || !Number.isFinite(z)) throw new RangeError('K0 needs a positive argument');
    let sum = 0.5;
    for (let k = 1; ; k++) {
      const u = z * (Math.cosh(k * K0_STEP) - 1);
      sum += Math.exp(-u);
      if (u > K0_TAIL) break;
    }
    return sum * K0_STEP;
  }
  const besselK0 = z => besselK0Scaled(z) * Math.exp(-z);
  // K0(z) sinh(z), without overflow: K0(z) e^z (1 - e^(-2 z))/2
  const k0Sinh = z => besselK0Scaled(z) * -Math.expm1(-2 * z) / 2;
  const angular = ghz => TWO_PI * ghz * GHZ;
  // Q_cap(omega) = Q_6 (2 pi 6 GHz/|omega|)^p
  const qualityCap = (w, Q6, p) => Q6 * Math.pow(angular(CAP_REFERENCE_GHZ) / Math.abs(w), p);
  // Q_ind(omega) = Q_0.5 K0(z_0) sinh(z_0)/(K0(z) sinh(z)), z = hbar |omega|/2 k_B T, z_0 at 0.5 GHz
  function qualityInd(w, Qind, kelvin) {
    const kT = BOLTZMANN * kelvin, z0 = PLANCK * IND_REFERENCE_GHZ * GHZ / (2 * kT), z = HBAR * Math.abs(w) / (2 * kT);
    return Qind * k0Sinh(z0) / k0Sinh(z);
  }
  // Re Y_qp(omega) = sqrt(2/pi) (8 E_J/R_K Delta) (2 Delta/hbar |omega|)^(3/2) x_qp sqrt(z) K0(z) sinh(z), in S
  function admittanceQp(w, EJghz, xqp, kelvin) {
    const kT = BOLTZMANN * kelvin, gap = GAP_EV * ELEMENTARY_CHARGE, EJ = PLANCK * EJghz * GHZ, z = HBAR * Math.abs(w) / (2 * kT);
    return Math.sqrt(2 / Math.PI) * 8 * EJ / (KLITZING * gap) * Math.pow(2 * gap / (HBAR * Math.abs(w)), 1.5) * xqp * Math.sqrt(z) * k0Sinh(z);
  }
  // A dissipative element's density, 2 hbar omega R(omega)/(1 - exp(-hbar omega/k_B T)): positive at both signs
  const density = (w, R, kT) => 2 * HBAR * w * R / -Math.expm1(-HBAR * w / kT);
  // The same without sgn(omega): (hbar/c Q)(1 + coth(hbar omega/2 k_B T)) = 2 hbar |omega| R/(1 - exp(-hbar omega/k_B T))
  const densityNoSign = (w, R, kT) => 2 * HBAR * Math.abs(w) * R / -Math.expm1(-HBAR * w / kT);

  // The downward and upward rates of the three channels at f_01 (GHz), from the elements, for the settings s
  function channelRates(spec, s, closed) {
    const w = angular(spec.f01), kT = BOLTZMANN * s.kelvin, mutation = s.mutation;
    const EC = PLANCK * s.EC * GHZ, EL = PLANCK * s.EL * GHZ;
    const C = ELEMENTARY_CHARGE * ELEMENTARY_CHARGE / (2 * EC), L = PHI0 * PHI0 / EL;
    const Qcap = qualityCap(w, s.Q6, s.qexp), Qind = qualityInd(w, s.Qind, s.kelvin);
    const n01 = spec.f01 * spec.phi01 / (8 * s.EC);
    const linear = mutation === 'no-sgn' ? densityNoSign : density;
    // the density of each element at +omega_10 (absorbed by the bath) and -omega_10 (given by the bath)
    const capS = sg => linear(sg * w, 1 / (w * C * Qcap), kT);
    const indS = sg => linear(sg * w, 1 / (w * L * Qind), kT);
    const unit = mutation === 'no-hbar-over-e' ? 1 : (HBAR / ELEMENTARY_CHARGE) ** 2;
    const qpS = sg => unit * density(sg * w, admittanceQp(w, s.EJ, s.xqp, s.kelvin), kT);
    const down = mutation === 'kernel-sign' ? -1 : 1;
    const pair = (O2, S) => ({ down: O2 * S(down) / (HBAR * HBAR), up: O2 * S(-down) / (HBAR * HBAR) });
    const cap = pair((2 * ELEMENTARY_CHARGE * n01) ** 2, capS);
    const ind = pair((PHI0 * spec.phi01) ** 2, indS);
    const qp = closed ? { down: 0, up: 0 } : pair(spec.s01 * spec.s01, qpS);
    return { w, Qcap, Qind, n01, cap, ind, qp };
  }
  const lifetime = rate => (rate > 0 ? 1 / rate : Infinity);
  // The dephasing rate: derivatives of f_01 (GHz per unit of lambda) and the amplitude A in units of lambda
  const LOW_LOG = Math.log(TWO_PI * CUTOFF_LOW_HZ * MEASUREMENT_TIME);
  const RATIO_LOG = Math.log(CUTOFF_HIGH_HZ / CUTOFF_LOW_HZ);
  function dephasing(slope, curvature, A) {
    const w1 = TWO_PI * GHZ * slope, w2 = TWO_PI * GHZ * curvature;
    const first = 2 * A * A * w1 * w1 * Math.abs(LOW_LOG);
    const second = 2 * A ** 4 * w2 * w2 * (RATIO_LOG * RATIO_LOG + 2 * LOW_LOG * LOW_LOG);
    const rate = Math.sqrt(first + second);
    return { first, second, rate, time: lifetime(rate) };
  }
  // Every rate and time at one point of the spectrum (the chosen flux, or a sample of the curves)
  function lossesAt(spec, s, isHalf) {
    const closed = isHalf && Math.abs(spec.s01) < SYMMETRY_CUT;
    const r = channelRates(spec, s, closed);
    const t1cap = lifetime(r.cap.down + r.cap.up), t1ind = lifetime(r.ind.down + r.ind.up), t1qp = lifetime(r.qp.down + r.qp.up);
    const total = r.cap.down + r.cap.up + r.ind.down + r.ind.up + r.qp.down + r.qp.up;
    const flux = dephasing(spec.slopeFlux, spec.curvFlux, s.Aflux * 1e-6);
    const cc = dephasing(s.EJ * spec.slopeEJ, s.EJ * s.EJ * spec.curvEJ, s.Acc);
    const x = PLANCK * spec.f01 * GHZ / (BOLTZMANN * s.kelvin);
    return {
      ...r, closed, t1cap, t1ind, t1qp, t1: lifetime(total), rate: total, dephasingFlux: flux, dephasingCc: cc,
      tphiFlux: flux.time, tphiCc: cc.time, ratio: x, coth: 1 / Math.tanh(x / 2), p1: 1 / (1 + Math.exp(x))
    };
  }
  // The channel with the largest relaxation rate (downward plus upward) at one point: 'cap', 'qp' or 'ind', the
  // first in the order of CHANNELS between equal rates; a closed channel, with no rate, never; null with no rate at all
  function limitingChannel(v) {
    let best = null, most = 0;
    for (const ch of CHANNELS) {
      const rate = v[ch].down + v[ch].up;
      if (rate > most) { most = rate; best = ch; }
    }
    return best;
  }

  // ---------------------------------------------------------------------------
  // Formatting: U+2212 for negatives, never a negative zero (the formatters of the spectrum lab of Module 20)
  // ---------------------------------------------------------------------------

  // Scientific in TeX, digits significant: 2.42\times10^{-10} with U+2212 for the signs; 0 prints "0". A value
  // whose decimal exponent is zero prints without the factor 10^0, as its digits, and a value of exactly one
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
  // 10^digits up; a value of exactly one prints "1"
  function formatSignificant(value, digits = 4) {
    if (!Number.isFinite(value)) throw new RangeError('formatSignificant needs a finite value');
    if (Math.abs(value) === 1) return value < 0 ? MINUS + '1' : '1';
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
  // The Grid error estimate: two significant figures in scientific form; below 1e-12 GHz, where the levels are
  // not resolved, it prints as that bound
  const CHANGE_FLOOR = 1e-12;
  function formatChange(value) {
    if (!Number.isFinite(value) || value < 0) throw new RangeError('formatChange needs a finite nonnegative value');
    if (value < CHANGE_FLOOR) return `$<10^{${MINUS}12}$`;
    return formatScientific(value, 2);
  }
  // Four significant figures, scientific below 1e-2
  const SMALL = 1e-2;
  const formatSmall = value => (value !== 0 && Math.abs(value) < SMALL ? formatScientific(value, 4) : formatSignificant(value, 4));
  // A matrix element: four significant figures, scientific below 1e-2; below RESOLVED it prints as that bound
  const formatElement = value => (Math.abs(value) < RESOLVED ? `$<10^{${MINUS}12}$` : formatSmall(value));
  // A time in us below 1 ms, in ms from 1 ms to below 1 s, in s from 1 s, four significant figures, the unit apart
  function formatTime(seconds) {
    if (!(seconds > 0) || !Number.isFinite(seconds)) throw new RangeError('formatTime needs a finite positive time');
    for (const [unit, scale] of [['μs', 1e-6], ['ms', 1e-3]]) {
      const v = seconds / scale;
      if (Number(v.toPrecision(4)) < 1000) return { value: formatSignificant(v, 4), unit };
    }
    return { value: formatSignificant(seconds, 4), unit: 's' };
  }

  // ---------------------------------------------------------------------------
  // Readouts, curves and excursions
  // ---------------------------------------------------------------------------

  function readouts(v) {
    const time = (id, t) => {
      if (id === 'r-t1qp' && v.closed) return { value: CLOSED };
      // an infinite time (a channel with no rate, reached only through the test-only overrides) prints as such
      if (t === Infinity) return { value: '$\\infty$' };
      const f = formatTime(t);
      return { value: f.value, units: f.unit };
    };
    const text = {
      'r-f01': { value: formatSmall(v.f01), units: 'GHz' },
      'r-phi01': { value: formatElement(v.phi01) },
      'r-n01': { value: formatElement(v.n01) },
      'r-s01': { value: formatElement(v.s01) },
      'r-qcap': { value: formatScientific(v.Qcap, 4) },
      'r-qind': { value: formatScientific(v.Qind, 4) },
      'r-t1cap': time('r-t1cap', v.t1cap), 'r-t1ind': time('r-t1ind', v.t1ind), 'r-t1qp': time('r-t1qp', v.t1qp), 'r-t1': time('r-t1', v.t1),
      'r-tphi-flux': time('r-tphi-flux', v.tphiFlux), 'r-tphi-cc': time('r-tphi-cc', v.tphiCc),
      'r-coth': { value: formatSignificant(v.coth, 4) },
      'r-p1': { value: formatSmall(v.p1) },
      'r-grid': { value: formatChange(v.gridError), units: 'GHz' }
    };
    return READOUTS.map(([id, label]) => {
      const item = { id, label, value: text[id].value };
      if (text[id].units) item.units = text[id].units;
      return item;
    });
  }

  // The runs of consecutive samples beyond an edge of the frame (above its top or below its bottom): one per
  // excursion, at the flux of its most extreme sample (the first of equal extremes)
  function excursions(points, [lo, hi]) {
    const out = [];
    let run = null;
    for (const [x, y] of points) {
      const side = y > hi ? 'top' : y < lo ? 'bottom' : null;
      if (run && run.side !== side) { out.push(run); run = null; }
      if (!side) continue;
      if (!run) run = { side, flux: x, value: y, from: x, to: x };
      run.to = x;
      if (side === 'top' ? y > run.value : y < run.value) { run.flux = x; run.value = y; }
    }
    if (run) out.push(run);
    return out;
  }
  // The curves of the two plots from the spectrum of the curves and the settings
  function curves(sweep, s) {
    const rows = sweep.rows.map(row => ({ flux: row.flux, ...lossesAt(row, s, row.flux === 0.5) }));
    const series = {
      capacitive: rows.map(r => [r.flux, r.t1cap]), inductive: rows.map(r => [r.flux, r.t1ind]),
      quasiparticle: rows.map(r => [r.flux, r.t1qp]), total: rows.map(r => [r.flux, r.t1]),
      flux: rows.map(r => [r.flux, r.tphiFlux]), cc: rows.map(r => [r.flux, r.tphiCc])
    };
    const plots = {};
    for (const id of Object.keys(SERIES)) {
      plots[id] = { frame: FRAMES[id], series: SERIES[id].map(k => ({ id: k, points: series[k], excursions: excursions(series[k], FRAMES[id].y) })) };
    }
    return { rows, plots };
  }

  // The values at the chosen flux, the readouts and the curves, from the two spectra and the settings
  function valuesAt(knob, s) {
    const at = lossesAt(knob, s, s.half);
    return {
      flux: s.flux, f01: knob.f01, phi01: knob.phi01, s01: knob.s01, slopeFlux: knob.slopeFlux, slopeEJ: knob.slopeEJ,
      curvFlux: knob.curvFlux, curvEJ: knob.curvEJ, gridError: knob.gridError, ...at
    };
  }
  function evaluate(s, sweep, knob) {
    const values = valuesAt(knob, s), c = curves(sweep, s);
    return { params: s.values, settings: s, values, readouts: readouts(values), rows: c.rows, plots: c.plots };
  }
  // A full computation at one setting, with nothing kept from an earlier one (the view keeps the spectra of the
  // circuit and of the chosen flux between settings). testOnly: the overrides of settings(), never passed by the view
  function compute(params = {}, { testOnly = null } = {}) {
    const s = settings(params, testOnly);
    const sweep = sweepSpectrum(s.EC, s.EJ, s.EL, s.mutation), knob = knobSpectrum(s.EC, s.EJ, s.EL, s.flux, s.level);
    return { ...evaluate(s, sweep, knob), sweep, knob };
  }
  // The readouts alone, at the chosen flux
  function summary(params = {}, { testOnly = null } = {}) {
    const s = settings(params, testOnly), knob = knobSpectrum(s.EC, s.EJ, s.EL, s.flux, s.level), values = valuesAt(knob, s);
    return { params: s.values, settings: s, knob, values, readouts: readouts(values) };
  }

  return {
    LAB, MINUS, IDS, RANGES, DEFAULTS, CIRCUITS, MUTATIONS, TEST_KEYS, FLUX_GRID, QEXP_GRID, FRAMES, SERIES, READOUTS, READOUT_IDS, CLOSED,
    STATES_FRAME, STATES_POINTS, WAVE_SCALE, CHANNELS, statesAt, limitingChannel,
    PLANCK, ELEMENTARY_CHARGE, BOLTZMANN, HBAR, PHI0, KLITZING, GHZ,
    CAP_REFERENCE_GHZ, IND_REFERENCE_GHZ, GAP_EV, CUTOFF_LOW_HZ, CUTOFF_HIGH_HZ, MEASUREMENT_TIME, EJ_STEP, FLUX_STEP_WIDE, FLUX_STEP_NARROW,
    SYMMETRY_CUT, STEP, STEP_RATIO, EDGE_ENERGY, EDGE_PERIODS, SWEEP_SAMPLES, SWEEP_STEP, RESOLVED, K0_STEP, K0_TAIL, CHANGE_FLOOR, SMALL,
    parameters, settings, stepFor, halfWidth, gridFor, symmetricFlux, hamiltonian,
    sturmCount, sturmCount7, tridiagEigenvalues, tridiagEigenvector, normalized, signed, residual,
    solveGrid, richardson, pairOf, fluxCurvature, knobSpectrum, sweepSpectrum,
    besselK0Scaled, besselK0, k0Sinh, qualityCap, qualityInd, admittanceQp, density, densityNoSign, channelRates, dephasing, lossesAt,
    formatScientific, formatSignificant, formatDecimals, formatChange, formatSmall, formatElement, formatTime,
    readouts, excursions, curves, valuesAt, evaluate, compute, summary
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // Roles and line styles. The relaxation plot: capacitive plot-primary solid 1.5 px, inductive plot-secondary dashed
  // 6 4 and quasiparticle plot-tertiary dotted 2 3, 2 px each, and the total plot-reference solid 2.5 px (in print
  // the two solid curves differ in width by a factor of 1.67, besides the total lying lowest). The dephasing
  // plot: flux noise plot-primary solid and critical-current noise plot-secondary dashed, 2 px. The chosen flux on
  // both plots: plot-accent dash-dot 8 3 2 3, 1.5 px, told apart in print from the dotted quasiparticle curve and
  // from the dashed curves. Each curve is named, with a sample of its line, in the legend under its plot, never
  // over the data, since color alone never tells two things apart. Between the marker and the curves, each curve is
  // drawn once more, HALO px wider, in the panel color: where a curve runs along the marker or a grid line (the
  // closed quasiparticle channel at half a flux quantum, the sweet spots of flux noise), the marker and the grid give
  // way and the curve keeps its own pattern.
  //
  // Each plot is its own SVG drawn at the measured width of its figure, one SVG unit per CSS pixel, with a 70 px
  // left, 14 px right, 14 px top and 46 px bottom margin around the frame and the plot text at 12 px. Fixed frames
  // on log axes in time (one tick per decade, labeled with its unit) and the flux from 0 to 1, set INSET px inside
  // the left and right sides of the frame, so that a peak or the marker at 0 or 1 stands clear of the frame line:
  // nothing rescales while a control moves. Every series is clipped at the frame; a curve beyond the frame is cut
  // at the edge it crosses, and each excursion beyond an edge carries one filled triangle in the curve's color just
  // outside that edge, at the flux of its most extreme sample (pointing up at the top, down at the bottom). Where two
  // triangles would coincide, the later one in the legend's order stands 9 px beside the earlier, toward the middle.
  //
  // Above the plots, each at full width with its title and legend: the circuit drawing (the circuit solved, each
  // element with its loss and its channel's T_1 at the chosen flux, the element of the largest rate emphasized) and
  // the states panel (the potential at the chosen flux with the two levels and the two states drawn about them);
  // both are described where they are drawn, below. The two plots stack at full width, the relaxation plot above
  // the dephasing plot, the readouts below them; the legend wraps, and stacks below 420 px. The controls are the
  // SDK's select for the circuit and its sliders for the other eight parameters, then the presets and Defaults. The
  // spectrum of the curves depends on the circuit alone, and the spectrum and the states at the chosen flux on the
  // circuit and the flux, so each is kept while only the losses, the temperature or the noise amplitudes move.
  //
  // The model card's longest display, the relaxation rate on its two lines, is a few pixels wider than the card's
  // equation box at a 360 px viewport even at the smallest scale the page gives a display, so it would scroll. Below
  // CARD_NARROW the equations of this lab's card take a 4 px side padding instead of 10 px (one style element in the
  // document head, added once): the display keeps its two lines and its type size and no longer scrolls.

  const FONT = 12;                                    // px
  const MARGIN = Object.freeze({ left: 70, right: 14, top: 14, bottom: 46 });
  const SUB = 3;                                      // px a subscript is lowered
  const SUP = 5;                                      // px a superscript is raised
  const NARROW = 420;                                 // below this width the legend stacks
  const WIDE = '(min-width: 720px)';                  // the readouts in two columns from this viewport, one below
  const SVG_NS = 'http://www.w3.org/2000/svg';
  const MINUS = '−';
  const HALO = 4;                                     // px the panel-colored band under a curve is wider than the curve
  const INSET = 6;                                    // px between a side of the frame and the flux 0 or 1
  const BEYOND = 3;                                   // decades beyond the top edge where an infinite time is drawn
  const TRI = Object.freeze({ half: 4, near: 2, far: 9, side: 9 });  // triangle half-width, its gap and tip, the side shift
  const CARD_NARROW = '(max-width: 400px)';           // the viewports where the card's equations take the narrow padding
  const CARD_STYLE_ID = 'fluxonium-decoherence-card-style';
  const PANELS = Object.freeze(['circuit', 'states']);  // the outputs drawn above the two plots, in order

  const STYLES = Object.freeze({
    capacitive: Object.freeze({ role: 'primary', dash: null, width: 1.5, legend: 'capacitive (solid)' }),
    inductive: Object.freeze({ role: 'secondary', dash: '6 4', width: 2, legend: 'inductive (dashed)' }),
    quasiparticle: Object.freeze({ role: 'tertiary', dash: '2 3', width: 2, legend: 'quasiparticle (dotted)' }),
    total: Object.freeze({ role: 'reference', dash: null, width: 2.5, legend: 'total (thick solid)' }),
    flux: Object.freeze({ role: 'primary', dash: null, width: 2, legend: 'flux noise (solid)' }),
    cc: Object.freeze({ role: 'secondary', dash: '6 4', width: 2, legend: 'critical-current noise (dashed)' })
  });
  const MARKER = Object.freeze({ role: 'accent', dash: '8 3 2 3', width: 1.5, legend: 'chosen flux (dash-dot)' });
  const TRIANGLE_LEGEND = 'triangle: farthest point beyond the frame';

  // Text with subscripts and superscripts: "T_{1}" is T with the subscript 1, "10^{6}" is 10 with the superscript 6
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
  const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
  function svgText(s) {
    let shift = 0, out = '';
    for (const r of runs(s)) {
      const target = r.sub ? SUB : r.sup ? -SUP : 0, dy = target - shift;
      shift = target;
      out += dy ? `<tspan dy="${dy}">${esc(r.text)}</tspan>` : esc(r.text);
    }
    return out;
  }
  const r2 = v => String(Math.round(v * 100) / 100 + 0);

  // Tick numerals: "0" for zero, U+2212 for negatives
  function tickText(v) {
    if (v === 0) return '0';
    const s = String(Number(Math.abs(v).toPrecision(12)));
    return v < 0 ? MINUS + s : s;
  }
  // A decade of time, 10^p s, in us below 1 ms, in ms below 1 s and in s from 1 s: "0.1 μs", "10 ms", "100 s"
  function decadeText(p) {
    const [unit, base] = p < -3 ? ['μs', -6] : p < 0 ? ['ms', -3] : ['s', 0];
    const k = p - base;
    const digits = k >= 0 ? '1' + '0'.repeat(k) : '0.' + '0'.repeat(-k - 1) + '1';
    return `${digits} ${unit}`;
  }

  // The two plots: frames, ticks, axis titles and the frame height as a fraction of the frame width with its bounds
  function plotSpecs(model) {
    const F = model.FRAMES, decades = ([a, b]) => { const out = []; for (let p = Math.round(Math.log10(a)); p <= Math.round(Math.log10(b)); p++) out.push([10 ** p, decadeText(p)]); return out; };
    return Object.freeze([
      { id: 't1', title: 'Relaxation time by channel', frame: F.t1, xTicks: [0, 0.25, 0.5, 0.75, 1].map(v => [v, tickText(v)]),
        yTicks: decades(F.t1.y), xTitle: 'Φ_{ext}/Φ_{0}', yTitle: 'T_{1}', ratio: 0.62, minH: 200, maxH: 300 },
      { id: 'tphi', title: 'Dephasing time by channel', frame: F.tphi, xTicks: [0, 0.25, 0.5, 0.75, 1].map(v => [v, tickText(v)]),
        yTicks: decades(F.tphi.y), xTitle: 'Φ_{ext}/Φ_{0}', yTitle: 'T_{φ}', ratio: 0.72, minH: 230, maxH: 340 }
    ].map(Object.freeze));
  }

  // The frame of a plot at the width w: margins, frame size and the data transforms (log in time)
  function frameAt(spec, width) {
    const w = Math.max(1, Math.round(width));
    const fw = Math.max(40, w - MARGIN.left - MARGIN.right);
    const fh = Math.round(Math.min(spec.maxH, Math.max(spec.minH, fw * spec.ratio)));
    const left = MARGIN.left, top = MARGIN.top, right = left + fw, bottom = top + fh;
    const [x0, x1] = spec.frame.x, l0 = Math.log10(spec.frame.y[0]), l1 = Math.log10(spec.frame.y[1]);
    const Y = t => (t === Infinity ? top - fh * BEYOND / (l1 - l0) : bottom - fh * (Math.log10(t) - l0) / (l1 - l0));
    return { width: w, height: bottom + MARGIN.bottom, left, top, right, bottom, fw, fh, X: x => left + INSET + (fw - 2 * INSET) * (x - x0) / (x1 - x0), Y };
  }

  function pathData(points, f) {
    let d = '', pen = false;
    for (const [x, t] of points) {
      const X = f.X(x), Y = f.Y(t);
      if (!Number.isFinite(X) || !Number.isFinite(Y)) { pen = false; continue; }
      d += `${pen ? 'L' : 'M'}${r2(X)} ${r2(Y)}`;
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
      s += `<text x="${r2(x)}" y="${f.bottom + 20}" text-anchor="middle" font-size="${FONT}" data-tick="x">${esc(text)}</text>`;
    }
    for (const [v, text] of spec.yTicks) {
      const y = f.Y(v);
      s += `<path d="M${f.left} ${r2(y)}H${f.right}" class="plot-grid" fill="none"/>`;
      s += `<text x="${f.left - 6}" y="${r2(y + 4)}" text-anchor="end" font-size="${FONT}" data-tick="y">${esc(text)}</text>`;
    }
    s += `<path d="M${f.left} ${f.top}V${f.bottom}H${f.right}V${f.top}H${f.left}" fill="none"/>`;
    s += `<text x="${r2(f.left + f.fw / 2)}" y="${f.bottom + 38}" text-anchor="middle" font-size="${FONT}" data-axis="x">${svgText(spec.xTitle)}</text>`;
    s += `<text x="0" y="0" text-anchor="middle" font-size="${FONT}" data-axis="y" transform="translate(13 ${r2((f.top + f.bottom) / 2)}) rotate(-90)">${svgText(spec.yTitle)}</text>`;
    return s + '</g>';
  }
  function seriesMarkup(id, style, d) {
    const dash = style.dash ? ` stroke-dasharray="${style.dash}"` : '';
    return `<g class="plot-series" data-series="${id}" data-role="${style.role}" stroke="var(--plot-${style.role})" stroke-width="${style.width}" fill="none"${dash}><path d="${d}"/></g>`;
  }

  // The triangles of the excursions, in the legend's order: each at its flux just outside its edge, moved 9 px
  // toward the middle of the frame while it would coincide with one drawn before it at the same edge
  function triangles(plot, f) {
    const placed = [];
    for (const s of plot.series) for (const e of s.excursions) {
      const at = f.X(e.flux), toward = at < (f.left + f.right) / 2 ? 1 : -1;
      let x = at;
      while (placed.some(p => p.side === e.side && Math.abs(p.x - x) < TRI.side - 1e-9)) x += toward * TRI.side;
      placed.push({ series: s.id, side: e.side, flux: e.flux, x, role: STYLES[s.id].role });
    }
    return placed;
  }
  function triangleMarkup(list, f) {
    return '<g class="plot-annotation plot-excursions" stroke="none">' + list.map(t => {
      const base = t.side === 'top' ? f.top - TRI.near : f.bottom + TRI.near, tip = t.side === 'top' ? f.top - TRI.far : f.bottom + TRI.far;
      return `<path d="M${r2(t.x - TRI.half)} ${base}H${r2(t.x + TRI.half)}L${r2(t.x)} ${tip}Z" fill="var(--plot-${t.role})" data-excursion="${t.series}" data-side="${t.side}" data-flux="${t.flux}"/>`;
    }).join('') + '</g>';
  }

  // The full SVG of one plot at the width w
  function plotMarkup(spec, width, plot, flux, uid) {
    const f = frameAt(spec, width), clip = `${uid}-clip`, X = f.X(flux);
    const order = spec.id === 't1' ? ['capacitive', 'inductive', 'quasiparticle', 'total'] : ['flux', 'cc'];
    const marker = `<g class="plot-series" data-series="marker" data-role="${MARKER.role}" stroke="var(--plot-${MARKER.role})" stroke-width="${MARKER.width}" fill="none" stroke-dasharray="${MARKER.dash}"><path d="M${r2(X)} ${f.top}V${f.bottom}"/></g>`;
    const paths = order.map(id => [id, pathData(plot.series.find(s => s.id === id).points, f)]);
    const halo = '<g class="plot-halo" stroke="var(--panel)" stroke-linejoin="round" stroke-linecap="round" fill="none">' +
      paths.map(([id, d]) => `<path d="${d}" stroke-width="${STYLES[id].width + HALO}"/>`).join('') + '</g>';
    const body = marker + halo + paths.map(([id, d]) => seriesMarkup(id, STYLES[id], d)).join('');
    const marks = triangles(plot, f);
    const svg = `<svg xmlns="${SVG_NS}" viewBox="0 0 ${f.width} ${f.height}" width="100%" role="img" aria-label="${esc(spec.title)}" data-output="${spec.id}">` +
      `<defs><clipPath id="${clip}"><rect x="${f.left}" y="${f.top}" width="${f.fw}" height="${f.fh}"/></clipPath></defs>` +
      axesMarkup(spec, f) + `<g clip-path="url(#${clip})">${body}</g>` + triangleMarkup(marks, f) + '</svg>';
    return { svg, frame: f, triangles: marks };
  }

  // The legend under each plot: a sample of each line, then the triangle
  function legendEntries(id) {
    const order = id === 't1' ? ['capacitive', 'inductive', 'quasiparticle', 'total'] : ['flux', 'cc'];
    return [...order.map(k => [STYLES[k].legend, STYLES[k].role, STYLES[k].dash, STYLES[k].width, false]), [MARKER.legend, MARKER.role, MARKER.dash, MARKER.width, false], [TRIANGLE_LEGEND, 'reference', null, 0, true]];
  }
  function legendMarkup(entries) {
    return entries.map(([label, role, dash, width, triangle]) => {
      const color = `var(--plot-${role})`;
      const sample = triangle ? `<path d="M 9 9 H 17 L 13 2 Z" fill="${color}" stroke="none"/>` : `<path d="M 1 5 H 25" stroke="${color}" stroke-width="${width}" fill="none"${dash ? ` stroke-dasharray="${dash}"` : ''}/>`;
      return `<span class="legend-item"><svg xmlns="${SVG_NS}" width="26" height="10" viewBox="0 0 26 10" style="width:26px;height:10px;flex:0 0 26px;display:inline-block" aria-hidden="true" focusable="false">${sample}</svg><span>${esc(label)}</span></span>`;
    }).join('');
  }

  // The narrow padding of the card's equations, once per document; nothing where the document has no head (the checks)
  function cardStyle(doc) {
    if (!doc || !doc.head || typeof doc.getElementById !== 'function' || typeof doc.createElement !== 'function') return null;
    const present = doc.getElementById(CARD_STYLE_ID);
    if (present) return present;
    const style = doc.createElement('style');
    style.id = CARD_STYLE_ID;
    style.textContent = `@media ${CARD_NARROW}{.lab[data-lab-src="fluxonium-decoherence"] .model-card .equation{padding-left:4px;padding-right:4px}}`;
    doc.head.appendChild(style);
    return style;
  }

  // ---------------------------------------------------------------------------
  // The circuit drawing and the states panel, above the two plots
  // ---------------------------------------------------------------------------

  // Conservative advances in em for the text of the two panels (system sans fonts at 12 px; the table of the
  // spectrum lab of Module 20, with the symbols this lab prints and capitals at 0.8), bold text 8 percent wider
  const ADVANCE = (() => {
    const a = { ' ': 0.3, '.': 0.32, ',': 0.32, ':': 0.32, '/': 0.42, '(': 0.4, ')': 0.4, '=': 0.62, '×': 0.62, '−': 0.68, 'φ': 0.72, 'π': 0.7, 'ψ': 0.74,
      'Φ': 0.8, 'Σ': 0.74, 'μ': 0.62, i: 0.28, l: 0.28, j: 0.28, f: 0.36, t: 0.42, r: 0.42, m: 0.9, w: 0.82 };
    for (const c of '0123456789') a[c] = 0.66;
    return a;
  })();
  const advance = c => (ADVANCE[c] !== undefined ? ADVANCE[c] : c >= 'A' && c <= 'Z' ? 0.8 : 0.62);
  const plain = s => runs(s).map(r => r.text).join('');
  const textWidth = (s, bold = false) => [...plain(s)].reduce((w, c) => w + advance(c) * FONT, 0) * (bold ? 1.08 : 1);
  const ASCENT = 0.72, DESCENT = 0.21;                // of the font size, for the boxes of the text
  const htmlText = s => runs(s).map(r => (r.sub ? `<sub style="font-size:inherit;line-height:0">${esc(r.text)}</sub>` : r.sup ? `<sup style="font-size:inherit;line-height:0">${esc(r.text)}</sup>` : esc(r.text))).join('');
  // A TeX numeral of the model's formatters as plain text: "$7.615\times10^{6}$" is "7.615×10^{6}"
  const numeral = s => String(s).replace(/\$/g, '').replace(/\\times10\^\{([^}]*)\}/g, '×10^{$1}');
  // A density on its log slider in four significant figures, trailing zeros dropped: "3×10^{−6}", "1.5×10^{−6}"
  function densityText(v) {
    const [m, e] = v.toExponential(3).split('e'), p = Number(e), mant = String(Number(m));
    return p === 0 ? mant : `${mant}×10^{${p < 0 ? MINUS : ''}${Math.abs(p)}}`;
  }
  const fluxText = v => String(Number(v.toFixed(3)) + 0);

  // The circuit drawing. One SVG at the measured width of its figure, its content at most STRIP.max px wide and
  // centered: the node phi on the top wire, the ground wire under it, and between them, from left to right, the
  // capacitor C_Sigma, the junction E_J and the inductor L, each at the center of a third of the content; the external
  // flux, a circled cross with its value, inside the loop of the junction and the inductor. Beside each element its
  // name and a sample of its channel's line in the relaxation plot. Under it, in its third: the loss, its value as
  // the readouts give it (Q_cap and Q_ind at omega_10; the density as on its slider), the channel's T_1 at the chosen
  // flux as the readouts give it, and a tag. The element of the channel with the largest rate (the model's
  // limitingChannel) is drawn STRIP.emphasis px wide in the accent color, its T_1 bold and tagged "limits T_{1}";
  // the closed channel at half a flux quantum reads "closed" and "by symmetry" in the muted color, its sample faded.
  // The value of the loss takes one line when it fits every third, else its symbol and its number take two. Last, one
  // line across: the three rates add to the total T_1.
  const STRIP = Object.freeze({ max: 600, pad: 4, top: 30, ground: 90, node: 24, row0: 124, row: 16, bottom: 6,
    stroke: 1.5, plate: 2.5, emphasis: 3, sample: 20, gap: 4, faded: 0.35 });
  const ELEMENTS = Object.freeze([
    Object.freeze({ id: 'cap', element: 'capacitor', name: 'C_{Σ}', loss: 'dielectric loss', symbol: 'Q_{cap}', time: 't1cap', curve: 'capacitive' }),
    Object.freeze({ id: 'qp', element: 'junction', name: 'E_{J}', loss: 'quasiparticles', symbol: 'x_{qp}', time: 't1qp', curve: 'quasiparticle' }),
    Object.freeze({ id: 'ind', element: 'inductor', name: 'L', loss: 'inductive loss', symbol: 'Q_{ind}', time: 't1ind', curve: 'inductive' })
  ]);
  const LIMIT_TAG = 'limits T_{1}';
  const CLOSED_TAG = 'by symmetry';

  // The strings of the drawing at one evaluation: v the values at the chosen flux, s the settings
  function stripData(model, v, s) {
    const limit = model.limitingChannel(v);
    const time = t => { if (!Number.isFinite(t)) return '∞'; const f = model.formatTime(t); return `${numeral(f.value)} ${f.unit}`; };
    const items = ELEMENTS.map(e => {
      const closed = e.id === 'qp' && v.closed, value = e.id === 'cap' ? numeral(model.formatScientific(v.Qcap, 4)) : e.id === 'ind' ? numeral(model.formatScientific(v.Qind, 4)) : densityText(s.xqp);
      return { ...e, closed, limits: e.id === limit, rate: v[e.id].down + v[e.id].up, value, t1: closed ? 'closed' : `T_{1} ${time(v[e.time])}`, tag: e.id === limit ? LIMIT_TAG : closed ? CLOSED_TAG : '' };
    });
    return { flux: s.flux, limit, items, total: `the rates add: total T_{1} = ${time(v.t1)}` };
  }
  function stripLayout(width) {
    const W = Math.max(1, Math.round(width)), w = Math.min(STRIP.max, W), ox = (W - w) / 2, cw = (w - 2 * STRIP.pad) / 3;
    return { W, w, ox, cw, cx: [0, 1, 2].map(k => ox + STRIP.pad + cw * (k + 0.5)), mid: (STRIP.top + STRIP.ground) / 2 };
  }
  function stripMarkup(width, data) {
    const L = stripLayout(width), out = { boxes: [] }, { cx, mid } = L, top = STRIP.top, gnd = STRIP.ground, xNode = cx[0] - STRIP.node;
    const text = (s, x, y, anchor, id, { fill = 'var(--text)', bold = false } = {}) => {
      const w = textWidth(s, bold), x0 = anchor === 'end' ? x - w : anchor === 'middle' ? x - w / 2 : x, rs = runs(s);
      out.boxes.push({ id, text: plain(s), x0, x1: x0 + w, y0: y - ASCENT * FONT - (rs.some(r => r.sup) ? SUP : 0), y1: y + DESCENT * FONT + (rs.some(r => r.sub) ? SUB : 0) });
      return `<text x="${r2(x)}" y="${r2(y)}" text-anchor="${anchor}" font-size="${FONT}" fill="${fill}"${bold ? ' font-weight="700"' : ''} data-text="${esc(id)}">${svgText(s)}</text>`;
    };
    // the wires, the node and the ground
    let wires = `<path d="M${r2(xNode)} ${top}H${r2(cx[2])}M${r2(xNode)} ${gnd}H${r2(cx[2])}"/>`;
    wires += `<path d="M${r2(cx[0])} ${top}V${mid - 4}M${r2(cx[0])} ${mid + 4}V${gnd}M${r2(cx[1])} ${top}V${gnd}M${r2(cx[2])} ${top}V${mid - 20}M${r2(cx[2])} ${mid + 20}V${gnd}"/>`;
    wires += `<path d="M${r2(xNode)} ${gnd}V${gnd + 4}M${r2(xNode - 11)} ${gnd + 4}H${r2(xNode + 11)}M${r2(xNode - 7)} ${gnd + 9}H${r2(xNode + 7)}M${r2(xNode - 3)} ${gnd + 14}H${r2(xNode + 3)}"/>`;
    let marks = `<circle cx="${r2(xNode)}" cy="${top}" r="3" fill="var(--text)" stroke="none"/>`;
    let labels = text('node φ', xNode - 3, top - 9, 'start', 'node');
    // the three elements
    const symbols = [
      x => `<path d="M${r2(x - 11)} ${mid - 4}H${r2(x + 11)}M${r2(x - 11)} ${mid + 4}H${r2(x + 11)}"/>`,
      x => `<path d="M${r2(x - 7)} ${mid - 7}L${r2(x + 7)} ${mid + 7}M${r2(x - 7)} ${mid + 7}L${r2(x + 7)} ${mid - 7}"/>`,
      x => { let d = `M${r2(x)} ${mid - 20}`; for (let k = 0; k < 4; k++) d += `A6 5 0 0 1 ${r2(x)} ${mid - 20 + 10 * (k + 1)}`; return `<path d="${d}"/>`; }
    ];
    const plate = [STRIP.plate, STRIP.stroke, STRIP.stroke];
    // the name and the sample: right of the capacitor and of the inductor, left of the junction
    const nameAt = [[cx[0] + 16, 'start'], [cx[1] - 12, 'end'], [cx[2] + 12, 'start']];
    let elements = '';
    data.items.forEach((it, k) => {
      const style = STYLES[it.curve], on = it.limits, color = on ? 'var(--plot-accent)' : 'var(--text)';
      const sw = on ? STRIP.emphasis + (k === 0 ? 1 : 0) : plate[k];
      elements += `<g class="lab-element" data-element="${it.id}" data-limits="${on}" data-closed="${it.closed}" fill="none" stroke="${color}" stroke-width="${sw}" stroke-linecap="round">${symbols[k](cx[k])}</g>`;
      const [nx, anchor] = nameAt[k], sx = anchor === 'end' ? nx - STRIP.sample : nx;
      labels += text(it.name, nx, mid - 3, anchor, `name-${it.id}`, { fill: color, bold: on });
      marks += `<path d="M${r2(sx)} ${mid + 9}H${r2(sx + STRIP.sample)}" stroke="var(--plot-${style.role})" stroke-width="${style.width}" fill="none"${style.dash ? ` stroke-dasharray="${style.dash}"` : ''}${it.closed ? ` stroke-opacity="${STRIP.faded}"` : ''} data-sample="${it.curve}"/>`;
    });
    // the external flux through the loop of the junction and the inductor
    const fx = cx[1] + 22;
    marks += `<g class="lab-flux" fill="none" stroke="var(--text)" stroke-width="1.25"><circle cx="${r2(fx)}" cy="${mid}" r="6"/><path d="M${r2(fx - 4)} ${mid - 4}L${r2(fx + 4)} ${mid + 4}M${r2(fx - 4)} ${mid + 4}L${r2(fx + 4)} ${mid - 4}"/></g>`;
    labels += text('Φ_{ext}', fx + 11, mid - 3, 'start', 'flux-name') + text(`${fluxText(data.flux)} Φ_{0}`, fx + 11, mid + 12, 'start', 'flux-value');
    // the columns: the loss, its value (one line or two), the channel's T_1, the tag
    const room = L.cw - STRIP.gap, one = data.items.every(it => textWidth(`${it.symbol} ${it.value}`) <= room);
    let y = STRIP.row0;
    const rows = one ? ['loss', 'value', 't1', 'tag'] : ['loss', 'symbol', 'number', 't1', 'tag'];
    for (const row of rows) {
      data.items.forEach((it, k) => {
        const muted = it.closed && (row === 't1' || row === 'tag');
        const fill = muted ? 'var(--muted)' : row === 'tag' && it.limits ? 'var(--plot-accent)' : 'var(--text)';
        const s = { loss: it.loss, value: `${it.symbol} ${it.value}`, symbol: it.symbol, number: it.value, t1: it.t1, tag: it.tag }[row];
        if (s) labels += text(s, cx[k], y, 'middle', `${row}-${it.id}`, { fill, bold: it.limits && (row === 't1' || row === 'tag') });
      });
      y += STRIP.row;
    }
    labels += text(data.total, L.ox + L.w / 2, y + 4, 'middle', 'total');
    const height = Math.ceil(y + 4 + DESCENT * FONT + STRIP.bottom);
    const summary = data.items.map(it => `${it.element} ${plain(it.name)}, ${it.loss} ${plain(it.symbol)} ${plain(it.value)}, ${it.closed ? 'channel closed by symmetry' : plain(it.t1)}${it.limits ? ', limits T1' : ''}`).join('; ');
    const svg = `<svg xmlns="${SVG_NS}" viewBox="0 0 ${L.W} ${height}" width="100%" role="img" aria-label="The circuit and its losses" data-output="circuit" data-limit="${data.limit || 'none'}">` +
      `<desc>${esc(`${summary}; external flux ${fluxText(data.flux)} flux quanta; ${plain(data.total)}`)}</desc>` +
      `<g class="lab-wires" fill="none" stroke="var(--text)" stroke-width="${STRIP.stroke}" stroke-linecap="round" stroke-linejoin="round">${wires}</g>` +
      `${elements}${marks}<g class="lab-labels" stroke="none" style="font-family:var(--sans)">${labels}</g></svg>`;
    return { svg, width: L.W, height, layout: L, oneLine: one, boxes: out.boxes };
  }
  function stripLegend() {
    const accent = `<path d="M 1 5 H 25" stroke="var(--plot-accent)" stroke-width="${STRIP.emphasis}" fill="none"/>`;
    const sample = `<path d="M 1 5 H 11" stroke="var(--plot-primary)" stroke-width="1.5" fill="none"/><path d="M 15 5 H 25" stroke="var(--plot-secondary)" stroke-width="2" stroke-dasharray="3 2" fill="none"/>`;
    return [[accent, 'thick, accent color: the element whose channel has the largest rate'], [sample, 'beside each element: the line of its channel in the relaxation plot']]
      .map(([svg, label]) => `<span class="legend-item"><svg xmlns="${SVG_NS}" width="26" height="10" viewBox="0 0 26 10" style="width:26px;height:10px;flex:0 0 26px;display:inline-block" aria-hidden="true" focusable="false">${svg}</svg><span>${htmlText(label)}</span></span>`).join('');
  }

  // The states panel. One SVG at the measured width of its figure with the margins of the plots (a taller top margin
  // for the label of phi_ext), the fixed frame of the model (phase from -3 pi to 5 pi, energy from -11 to 10 GHz):
  // the potential U/h, shaded below; each level E_k/h over the intervals where U < E_k; each state drawn about its
  // level as E_k/h + A psi_k (A the model's WAVE_SCALE) from its first to its last sample above STATES.tail of its
  // largest magnitude, with one sample more on each side; the external phase phi_ext dash-dot in the accent color of
  // the chosen flux, under a band of the panel color beneath each curve, as in the plots. State 0 solid in the primary
  // color, state 1 dashed in the secondary color, its level dashed too; the legend names each.
  const STATES = Object.freeze({ left: 70, right: 14, top: 26, bottom: 46, ratio: 0.62, minH: 200, maxH: 320, tail: 1e-3, shade: 0.1 });
  const POTENTIAL = Object.freeze({ role: 'reference', dash: null, width: 1.75, legend: 'potential U/h, shaded below' });
  const STATE_STYLES = Object.freeze([
    Object.freeze({ role: 'primary', dash: null, level: null, width: 2, legend: 'ψ_{0} drawn about its level E_{0}/h (solid)' }),
    Object.freeze({ role: 'secondary', dash: '6 4', level: '4 3', width: 2, legend: 'ψ_{1} drawn about its level E_{1}/h (dashed)' })
  ]);
  const PHI_EXT_LEGEND = 'φ_{ext} = 2πΦ_{ext}/Φ_{0}, the chosen flux (dash-dot)';
  const STATES_AXES = Object.freeze({
    xTicks: Object.freeze([-2, 0, 2, 4].map(k => Object.freeze([k * Math.PI, k === 0 ? '0' : `${k < 0 ? MINUS : ''}${Math.abs(k)}π`]))),
    yTicks: Object.freeze([-10, -5, 0, 5, 10].map(v => Object.freeze([v, tickText(v)]))),
    xTitle: 'φ (rad)', yTitle: 'U/h and E_{k}/h (GHz)'
  });
  function statesFrameAt(width, frame) {
    const w = Math.max(1, Math.round(width)), fw = Math.max(40, w - STATES.left - STATES.right);
    const fh = Math.round(Math.min(STATES.maxH, Math.max(STATES.minH, fw * STATES.ratio)));
    const left = STATES.left, top = STATES.top, right = left + fw, bottom = top + fh, [x0, x1] = frame.x, [y0, y1] = frame.y;
    return { width: w, height: bottom + STATES.bottom, left, top, right, bottom, fw, fh, X: x => left + fw * (x - x0) / (x1 - x0), Y: y => bottom - fh * (y - y0) / (y1 - y0) };
  }
  // The intervals of the samples where U < E, each end at the linear crossing between two samples
  function belowIntervals(phi, U, E) {
    const out = [];
    let start = U[0] < E ? phi[0] : null;
    for (let i = 1; i < phi.length; i++) {
      const a = U[i - 1] < E, b = U[i] < E;
      if (a === b) continue;
      const x = phi[i - 1] + (phi[i] - phi[i - 1]) * (E - U[i - 1]) / (U[i] - U[i - 1]);
      if (b) start = x; else { out.push([start, x]); start = null; }
    }
    if (start !== null) out.push([start, phi[phi.length - 1]]);
    return out;
  }
  // A state about its level: the points E + A psi from the first to the last sample above the tail, one more each side
  function wavePoints(st, k) {
    const psi = k === 0 ? st.psi0 : st.psi1, E = k === 0 ? st.e0 : st.e1;
    let big = 0;
    for (const v of psi) big = Math.max(big, Math.abs(v));
    let first = psi.findIndex(v => Math.abs(v) >= STATES.tail * big), last = psi.length - 1;
    while (last > 0 && Math.abs(psi[last]) < STATES.tail * big) last--;
    first = Math.max(0, first - 1); last = Math.min(psi.length - 1, last + 1);
    const pts = [];
    for (let i = first; i <= last; i++) pts.push([st.phi[i], E + st.scale * psi[i]]);
    return pts;
  }
  function statesMarkup(width, st, uid) {
    const f = statesFrameAt(width, st.frame), clip = `${uid}-clip`, pe = 2 * Math.PI * st.flux, xe = f.X(pe);
    const pts = st.phi.map((x, i) => [x, st.potential[i]]);
    const curve = pathData(pts, f);
    const shade = `M${r2(f.X(pts[0][0]))} ${f.bottom}` + pts.map(([x, u]) => `L${r2(f.X(x))} ${r2(Math.max(f.top - 2, f.Y(u)))}`).join('') + `L${r2(f.X(pts[pts.length - 1][0]))} ${f.bottom}Z`;
    const waves = [0, 1].map(k => pathData(wavePoints(st, k), f));
    const levels = [0, 1].map(k => belowIntervals(st.phi, st.potential, k === 0 ? st.e0 : st.e1).map(([a, b]) => `M${r2(f.X(a))} ${r2(f.Y(k === 0 ? st.e0 : st.e1))}H${r2(f.X(b))}`).join(''));
    let body = `<path class="plot-shade" data-series="shade" d="${shade}" fill="var(--plot-reference)" fill-opacity="${STATES.shade}" stroke="none"/>`;
    body += `<g class="plot-series" data-series="marker" data-role="${MARKER.role}" stroke="var(--plot-${MARKER.role})" stroke-width="${MARKER.width}" fill="none" stroke-dasharray="${MARKER.dash}"><path d="M${r2(xe)} ${f.top}V${f.bottom}"/></g>`;
    body += '<g class="plot-halo" stroke="var(--panel)" stroke-linejoin="round" stroke-linecap="round" fill="none">' +
      `<path d="${curve}" stroke-width="${POTENTIAL.width + HALO}"/>` + waves.map((d, k) => `<path d="${d}" stroke-width="${STATE_STYLES[k].width + HALO}"/>`).join('') + '</g>';
    body += seriesMarkup('potential', POTENTIAL, curve);
    body += [0, 1].map(k => seriesMarkup(`level-${k}`, { role: STATE_STYLES[k].role, dash: STATE_STYLES[k].level, width: 1 }, levels[k])).join('');
    body += [0, 1].map(k => seriesMarkup(`psi-${k}`, STATE_STYLES[k], waves[k])).join('');
    const lw = textWidth('φ_{ext}'), lx = Math.min(f.right - lw / 2, Math.max(f.left + lw / 2, xe));
    const label = `<g class="plot-annotation" data-mark="phi-ext"><text x="${r2(lx)}" y="${f.top - 9}" text-anchor="middle" font-size="${FONT}" fill="var(--text)">${svgText('φ_{ext}')}</text></g>`;
    const svg = `<svg xmlns="${SVG_NS}" viewBox="0 0 ${f.width} ${f.height}" width="100%" role="img" aria-label="Potential, levels and the two states" data-output="states">` +
      `<defs><clipPath id="${clip}"><rect x="${f.left}" y="${f.top}" width="${f.fw}" height="${f.fh}"/></clipPath></defs>` +
      axesMarkup(STATES_AXES, f) + `<g clip-path="url(#${clip})">${body}</g>${label}</svg>`;
    return { svg, frame: f, label: { x: lx, y: f.top - 9, width: lw }, waves, levels };
  }
  function statesLegend(scale) {
    const item = (sample, label) => `<span class="legend-item"><svg xmlns="${SVG_NS}" width="26" height="10" viewBox="0 0 26 10" style="width:26px;height:10px;flex:0 0 26px;display:inline-block" aria-hidden="true" focusable="false">${sample}</svg><span>${htmlText(label)}</span></span>`;
    const line = st => `<path d="M 1 5 H 25" stroke="var(--plot-${st.role})" stroke-width="${st.width}" fill="none"${st.dash ? ` stroke-dasharray="${st.dash}"` : ''}/>`;
    return item(`<path d="M 1 3 Q 13 12 25 3 V 10 H 1 Z" fill="var(--plot-reference)" fill-opacity="${STATES.shade}" stroke="none"/><path d="M 1 3 Q 13 12 25 3" stroke="var(--plot-reference)" stroke-width="${POTENTIAL.width}" fill="none"/>`, POTENTIAL.legend) +
      STATE_STYLES.map(st => item(line(st), st.legend)).join('') + item(line(MARKER), PHI_EXT_LEGEND) +
      `<span class="legend-item"><span>${htmlText(`each state at ${scale} GHz per rad^{${MINUS}1/2}`)}</span></span>`;
  }

  StudyLab.register('fluxonium-decoherence', function mount(root, ctx) {
    const model = ctx.model;
    const doc = root.ownerDocument || document;
    const make = (tag, parent, className) => {
      const e = doc.createElement(tag);
      if (className) e.className = className;
      if (parent) parent.appendChild(e);
      return e;
    };
    cardStyle(doc);
    const SPECS = plotSpecs(model);
    const param = id => ctx.card.parameters.find(p => p.id === id);
    const layout = ctx.layout(root);

    // The controls: the circuit's select, the sliders, the presets and Defaults
    // The circuit's select spans the row of controls, so that its longer choice is never cut at a narrow width
    const circuitSelect = ctx.controls.select(layout.controls, param('circuit'));
    const circuitCell = circuitSelect && typeof circuitSelect.closest === 'function' ? circuitSelect.closest('.lab-control') : null;
    if (circuitCell) circuitCell.style.gridColumn = '1 / -1';
    for (const id of model.IDS.slice(1)) ctx.controls.slider(layout.controls, param(id));
    const bar = make('div', layout.controls, 'presets');
    const presetButtons = (ctx.card.presets || []).map(p => {
      const b = ctx.controls.button(bar, { label: p.label, onClick: () => ctx.state.applyPreset(p.id) });
      b.title = p.shows ? String(p.shows).replace(/\$/g, '') : '';
      return b;
    });
    const defaultsButton = ctx.controls.button(bar, { label: 'Defaults', onClick: () => ctx.state.reset() });

    // The plots, stacked at full width
    const host = typeof window !== 'undefined' ? window : null;
    const wide = host && typeof host.matchMedia === 'function' ? host.matchMedia(WIDE) : null;
    const outputs = ctx.card.outputs || [];
    // The circuit drawing and the states panel, above the plots, each a figure with its title and legend
    const panels = PANELS.map(id => {
      const figure = make('figure', layout.plots, 'study-plot');
      Object.assign(figure.style, { overflowX: 'hidden' });
      const caption = make('figcaption', figure, 'plot-title');
      caption.textContent = (outputs.find(o => o.id === id) || {}).title || id;
      const holder = make('div', figure, 'plot-svg');
      const legend = make('div', figure, 'plot-legend');
      legend.style.fontSize = '12px';
      legend.innerHTML = id === 'circuit' ? stripLegend() : statesLegend(model.WAVE_SCALE);
      return { id, figure, caption, holder, legend, width: 0, markup: null, shownSvg: null };
    });
    const plots = SPECS.map(spec => {
      const figure = make('figure', layout.plots, 'study-plot');
      Object.assign(figure.style, { overflowX: 'hidden' });
      const caption = make('figcaption', figure, 'plot-title');
      caption.textContent = (outputs.find(o => o.id === spec.id) || {}).title || spec.title;
      const holder = make('div', figure, 'plot-svg');
      const legend = make('div', figure, 'plot-legend');
      legend.style.fontSize = '12px';
      legend.innerHTML = legendMarkup(legendEntries(spec.id));
      return { spec, figure, caption, holder, legend, width: 0, markup: null, shownSvg: null };
    });
    const widthOf = node => (node && typeof node.getBoundingClientRect === 'function' ? node.getBoundingClientRect().width : 0);

    // The spectra, recomputed only when their inputs change
    const memo = new Map();
    function cached(id, key, compute) {
      const hit = memo.get(id);
      if (hit && hit.key === key) return hit.value;
      const value = compute();
      memo.set(id, { key, value });
      return value;
    }
    let destroyed = false, last = null, states = null, strip = null;
    function renderPanel(p) {
      if (!last || !states) return;
      p.width = Math.round(widthOf(p.figure) || 600);
      p.markup = p.id === 'circuit' ? stripMarkup(p.width, strip) : statesMarkup(p.width, states, `${ctx.id}-states`);
      if (p.markup.svg !== p.shownSvg) { p.holder.innerHTML = p.markup.svg; p.shownSvg = p.markup.svg; }
      p.legend.style.flexDirection = p.width < NARROW ? 'column' : 'row';
    }
    function render(p) {
      if (!last) return;
      p.width = Math.round(widthOf(p.figure) || 600);
      p.markup = plotMarkup(p.spec, p.width, last.plots[p.spec.id], last.settings.flux, `${ctx.id}-${p.spec.id}`);
      if (p.markup.svg !== p.shownSvg) { p.holder.innerHTML = p.markup.svg; p.shownSvg = p.markup.svg; }
      p.legend.style.flexDirection = p.width < NARROW ? 'column' : 'row';
    }
    const figures = [...panels.map(p => [p, renderPanel]), ...plots.map(p => [p, render])];
    const observers = figures.map(([p, draw1]) => {
      if (typeof ResizeObserver !== 'function') return null;
      const o = new ResizeObserver(() => { if (!destroyed && Math.round(widthOf(p.figure)) !== p.width) draw1(p); });
      o.observe(p.figure);
      return o;
    });
    const onResize = () => { if (!destroyed) for (const [p, draw1] of figures) if (Math.round(widthOf(p.figure)) !== p.width) draw1(p); };
    if (!observers.some(Boolean) && host && typeof host.addEventListener === 'function') host.addEventListener('resize', onResize);

    function columns() {
      const group = layout.readouts && typeof layout.readouts.querySelector === 'function' ? layout.readouts.querySelector(':scope > .readout-items') : null;
      if (group) Object.assign(group.style, { display: 'grid', gridTemplateColumns: wide && wide.matches ? 'repeat(2, minmax(0, 1fr))' : 'minmax(0, 1fr)', gap: '14px 20px' });
    }
    function draw() {
      if (destroyed) return;
      const s = model.parameters(ctx.state.all());
      const sweep = cached('sweep', s.circuit, () => model.sweepSpectrum(s.EC, s.EJ, s.EL));
      const knob = cached('knob', `${s.circuit}|${s.kflux}`, () => model.knobSpectrum(s.EC, s.EJ, s.EL, s.flux));
      states = cached('states', `${s.circuit}|${s.kflux}`, () => model.statesAt(s.EC, s.EJ, s.EL, s.flux));
      last = model.evaluate(s, sweep, knob);
      strip = stripData(model, last.values, s);
      for (const p of panels) renderPanel(p);
      for (const p of plots) render(p);
      ctx.readouts(layout.readouts, last.readouts);
      columns();
    }

    const unsubscribe = ctx.state.onChange(draw);
    if (wide && typeof wide.addEventListener === 'function') wide.addEventListener('change', columns);
    draw();
    return {
      destroy() {
        destroyed = true;
        unsubscribe();
        for (const o of observers) if (o) o.disconnect();
        if (host && typeof host.removeEventListener === 'function') host.removeEventListener('resize', onResize);
        if (wide && typeof wide.removeEventListener === 'function') wide.removeEventListener('change', columns);
        last = null; states = null; strip = null;
      },
      // For the checks: the plots, the controls, the last evaluation and the drawing helpers
      resize: onResize,
      plots, SPECS, STYLES, MARKER, TRIANGLE_LEGEND, MARGIN, FONT, TRI, BEYOND, HALO, INSET, WIDE, NARROW,
      decadeText, tickText, frameAt, triangles, legendEntries, presetButtons, defaultsButton, memo,
      panels, PANELS, STRIP, STATES, ELEMENTS, STATE_STYLES, POTENTIAL, LIMIT_TAG, CLOSED_TAG, ADVANCE, SUP, SUB,
      textWidth, plain, runs, svgText, htmlText, stripData, stripLayout, stripMarkup, statesFrameAt, statesMarkup, belowIntervals, wavePoints,
      get last() { return last; },
      get states() { return states; },
      get strip() { return strip; }
    };
  });
})();

}).call(window);
