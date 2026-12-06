/* kubo-response: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['kubo-response'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // Kubo's formula at work for the two systems of Module 41: a two-level system (H0 = hbar Omega sigma_z / 2,
  // A = x0 sigma_x) and a harmonic oscillator (A = x). The probe adds -f(t) A. Time is u = Omega t and the drive is
  // rho(u) = 2 a0 f / (hbar Omega), with a0 = x0 or x_zpf. Two independent routes give the mean response:
  //   exact : the Heisenberg equations of the means, stepped exactly for a drive held constant over each step
  //           (a rotation of the Bloch vector, or a rotation of the oscillator's mean about the shifted origin);
  //   Kubo  : y_K(u) = P int_0^inf ds sin(s) rho(u - s), with P = p (two-level) or 1 (oscillator), evaluated as a
  //           cumulative complex sum of the exact step integrals of e^{-is}.
  // Both routes use the same stepped drive, so their difference is the physics of the nonlinearity alone.
  // The exact route also returns the kernel amplitude of the driven state: the commutator <[A_I(tau), A]> taken in the
  // state the drive has made is -m_z times the equilibrium one divided by p for the two-level system, and a number,
  // P = 1, for the oscillator. Kubo keeps the equilibrium value P throughout.

  const K = 315;                      // steps per half period: h = pi / K, so u = 0 and u = pi are grid points
  const H = Math.PI / K;
  const U0 = -Math.PI, U1 = 6 * Math.PI;
  const N = 7 * K;                    // steps from U0 to U1
  const ZERO = K;                     // index of u = 0
  const SYSTEMS = ['two-level', 'oscillator'];
  const SHAPES = ['kick', 'push', 'tone'];
  const DEFAULTS = Object.freeze({ system: 'two-level', shape: 'push', strength: 1, 'thermal-scale': 0.5, 'tone-frequency': 1 });
  const RANGES = Object.freeze({ strength: [-3.2, 3.2], 'thermal-scale': [0, 3], 'tone-frequency': [0, 2] });
  const INVALID = 'Enter values within the displayed range.';

  function parameters(params) {
    const p = Object.assign({}, DEFAULTS, params || {});
    if (!SYSTEMS.includes(p.system) || !SHAPES.includes(p.shape)) throw new RangeError(INVALID);
    for (const id of Object.keys(RANGES)) {
      const x = Number(p[id]);
      if (!Number.isFinite(x) || x < RANGES[id][0] || x > RANGES[id][1]) throw new RangeError(INVALID);
      p[id] = x === 0 ? 0 : x;
    }
    return { system: p.system, shape: p.shape, strength: p.strength, 'thermal-scale': p['thermal-scale'], 'tone-frequency': p['tone-frequency'] };
  }

  // Equilibrium factors. p = tanh(1/(2 q_T)) is the population imbalance p_g - p_e of the two-level system;
  // n = 1/(e^{1/q_T} - 1) is the Bose occupation of the oscillator. Both have their ground-state limits at q_T = 0.
  function imbalance(q) { return q === 0 ? 1 : Math.tanh(0.5 / q); }
  function occupation(q) { return q === 0 ? 0 : 1 / Math.expm1(1 / q); }

  // The continuous drive rho(u) for the push and the tone; the kick is a delta of area epsilon at u = 0.
  function drive(shape, eps, nu, u) {
    if (u < 0) return 0;
    if (shape === 'push') return u < Math.PI ? eps / Math.PI : 0;
    if (shape === 'tone') return (eps / Math.PI) * Math.cos(nu * u);
    return 0;
  }
  // The value held over step j, from u_j to u_j + H: the drive at the midpoint of the step.
  function stepDrive(shape, eps, nu, j) { return drive(shape, eps, nu, U0 + (j + 0.5) * H); }

  function grid(j) { return j === N ? U1 : U0 + j * H; }

  // Exact route, two-level system: d r/du = n x r with n = (-rho, 0, 1), r the Bloch vector, r(0^-) = (0, 0, -p).
  // Over one step the axis is fixed, so r turns by |n| H about n (Rodrigues). The kick turns r by -epsilon about x.
  function rotate(r, kx, ky, kz, angle) {
    const c = Math.cos(angle), s = Math.sin(angle), d = (kx * r[0] + ky * r[1] + kz * r[2]) * (1 - c);
    return [r[0] * c + (ky * r[2] - kz * r[1]) * s + kx * d,
            r[1] * c + (kz * r[0] - kx * r[2]) * s + ky * d,
            r[2] * c + (kx * r[1] - ky * r[0]) * s + kz * d];
  }
  function exactTwoLevel(P) {
    const eps = P.strength, nu = P['tone-frequency'], p = imbalance(P['thermal-scale']);
    let r = [0, 0, -p];
    const x = new Float64Array(N + 1), z = new Float64Array(N + 1);
    x[0] = 0; z[0] = -p;
    for (let j = 0; j < N; j++) {
      if (j === ZERO && P.shape === 'kick') r = rotate(r, 1, 0, 0, -eps);
      const rho = stepDrive(P.shape, eps, nu, j), len = Math.hypot(rho, 1);
      r = rotate(r, -rho / len, 0, 1 / len, len * H);
      x[j + 1] = r[0]; z[j + 1] = r[2];
    }
    return { mean: x, energy: Array.from(z, v => (v + p) / 2), amplitude: Array.from(z, v => -v), final: r };
  }
  // Exact route, oscillator: X = <x>/x_zpf, Y = <p>/p_zpf, dX/du = Y, dY/du = -X + rho, X = Y = 0 before the drive.
  // Over one step (X - rho, Y) turns by the angle H; the kick adds epsilon to Y.
  function exactOscillator(P) {
    const eps = P.strength, nu = P['tone-frequency'];
    let X = 0, Y = 0;
    const x = new Float64Array(N + 1), w = new Float64Array(N + 1);
    const c = Math.cos(H), s = Math.sin(H);
    for (let j = 0; j < N; j++) {
      if (j === ZERO && P.shape === 'kick') Y += eps;
      const rho = stepDrive(P.shape, eps, nu, j), d = X - rho;
      const Xn = rho + d * c + Y * s, Yn = -d * s + Y * c;
      X = Xn; Y = Yn; x[j + 1] = X; w[j + 1] = (X * X + Y * Y) / 4;
    }
    return { mean: x, energy: Array.from(w), amplitude: new Array(N + 1).fill(1), final: [X, Y] };
  }

  // Kubo route: y_K(u) = P Im[e^{iu} C(u)], C(u) = int_{-inf}^{u} e^{-is} rho(s) ds, with the same stepped drive.
  // On a step of constant rho the integral is i rho (e^{-i s_{j+1}} - e^{-i s_j}); the kick adds epsilon at s = 0.
  function kubo(P, amplitude) {
    const eps = P.strength, nu = P['tone-frequency'];
    const y = new Float64Array(N + 1);
    let cr = 0, ci = 0;
    for (let j = 0; j < N; j++) {
      if (j === ZERO && P.shape === 'kick') cr += eps;
      const rho = stepDrive(P.shape, eps, nu, j);
      if (rho !== 0) {
        const a = grid(j), b = grid(j + 1);
        // e^{-ib} - e^{-ia} = (cos b - cos a) - i (sin b - sin a); times i this is (sin b - sin a) + i (cos b - cos a).
        cr += rho * (Math.sin(b) - Math.sin(a));
        ci += rho * (Math.cos(b) - Math.cos(a));
      }
      const u = grid(j + 1), cu = Math.cos(u), su = Math.sin(u);
      y[j + 1] = amplitude * (su * cr + cu * ci);   // Im[(cos u + i sin u)(cr + i ci)]
    }
    return y;
  }

  // Equilibrium correlation G(tau)/a0^2 and the causal kernel hbar chi(tau)/(2 a0^2) = -theta(tau) Im G/a0^2.
  function correlation(system, q, tau) {
    if (system === 'two-level') { const p = imbalance(q); return { re: Math.cos(tau), im: -p * Math.sin(tau) }; }
    const n = occupation(q); return { re: (2 * n + 1) * Math.cos(tau), im: -Math.sin(tau) };
  }

  function compute(params) {
    const P = parameters(params);
    const two = P.system === 'two-level', q = P['thermal-scale'];
    const amplitude = two ? imbalance(q) : 1;
    const exact = two ? exactTwoLevel(P) : exactOscillator(P);
    const y = kubo(P, amplitude);
    const u = new Float64Array(N + 1);
    for (let j = 0; j <= N; j++) u[j] = grid(j);
    let maxExact = 0, maxKubo = 0, maxDiff = 0;
    for (let j = 0; j <= N; j++) {
      maxExact = Math.max(maxExact, Math.abs(exact.mean[j]));
      maxKubo = Math.max(maxKubo, Math.abs(y[j]));
      maxDiff = Math.max(maxDiff, Math.abs(exact.mean[j] - y[j]));
    }
    const eps = P.strength, nu = P['tone-frequency'];
    const driveCurve = [];
    if (P.shape !== 'kick') {
      // Draw the continuous drive with its jumps at u = 0 (and u = pi for the push) as vertical segments.
      for (let j = 0; j <= N; j++) {
        const uj = grid(j);
        if (j === ZERO) driveCurve.push([0, 0]);
        if (P.shape === 'push' && j === 2 * K) driveCurve.push([Math.PI, eps / Math.PI]);
        driveCurve.push([uj, drive(P.shape, eps, nu, uj)]);
      }
    }
    const G = { re: [], kernel: [], past: [] };
    for (let j = 0; j <= N; j++) {
      const t = u[j], g = correlation(P.system, q, t);
      G.re.push([t, g.re]);
      if (t <= 0) G.past.push([t, -g.im]);
      G.kernel.push([t, t < 0 ? 0 : -g.im]);
    }
    const readouts = {
      imbalance: two ? amplitude : null,
      occupation: two ? null : occupation(q),
      kernel: amplitude,
      'max-kubo': maxKubo,
      'max-exact': maxExact,
      'max-difference': maxDiff,
      'relative-difference': maxKubo > 0 ? maxDiff / maxKubo : 0,
      energy: exact.energy[N]
    };
    return { params: P, u, exact: exact.mean, kubo: y, energy: exact.energy, amplitude: exact.amplitude, drive: driveCurve, correlation: G, readouts };
  }

  return {
    constants: Object.freeze({ K, H, U0, U1, N, ZERO, SYSTEMS, SHAPES, DEFAULTS, RANGES, INVALID }),
    parameters, imbalance, occupation, drive, stepDrive, grid, rotate, exactTwoLevel, exactOscillator, kubo, correlation, compute
  };
});

}).call(window);
(function(){
StudyLab.register('kubo-response', function mount(root, ctx) {
  'use strict';

  // Four SDK plots share one time axis from -pi to 6 pi: the drive, the equilibrium correlation with the causal
  // kernel cut from it, the mean response computed twice (exact equations of motion, solid; Kubo convolution,
  // dashed), and the kernel amplitude of the driven state against the equilibrium amplitude that Kubo keeps. The kernel and the Kubo prediction share the secondary color and the dashed style, so the curve that
  // predicts and the prediction read as one family. Every legend entry names its line style, so color is never the
  // only cue. The model recomputes everything on each change; at the default settings that takes about a millisecond.

  const C = ctx.model.constants;
  const layout = ctx.layout(root);
  ctx.controls.fromCard(layout.controls);
  const X = [C.U0, C.U1];

  const driveOpts = { title: 'A · Drive', x: { label: 'time u = Ωt', domain: X }, y: { label: 'drive ρ = 2a₀f/(ħΩ)', domain: [-1, 1] }, legend: true };
  const corrOpts = { title: 'B · Equilibrium correlation and causal kernel', x: { label: 'delay Ωτ', domain: X }, y: { label: 'divided by a₀²', domain: [-1.1, 1.1] }, legend: true };
  const respOpts = { title: 'C · Mean response: exact and Kubo', x: { label: 'time u = Ωt', domain: X }, y: { label: '⟨A⟩/a₀', domain: [-1, 1] }, legend: true };
  const stateOpts = { title: 'D · Kernel amplitude in the driven state', x: { label: 'time u = Ωt', domain: X }, y: { label: 'kernel amplitude', domain: [-1, 1] }, legend: true };
  const drivePlot = ctx.plot(layout.plots, driveOpts);
  const corrPlot = ctx.plot(layout.plots, corrOpts);
  const respPlot = ctx.plot(layout.plots, respOpts);
  const statePlot = ctx.plot(layout.plots, stateOpts);

  const pairs = (u, y) => { const out = new Array(u.length); for (let j = 0; j < u.length; j++) out[j] = [u[j], y[j]]; return out; };

  function draw() {
    const r = ctx.model.compute(ctx.state.all());
    const P = r.params, two = P.system === 'two-level', eps = P.strength;

    // A. The drive: a delta of area epsilon is drawn as an arrow; the push and the tone as lines. The tone's legend is
    // written in the lab's time u = Omega t, so its phase is (nu/Omega) u, the card's nu t.
    let driveSeries;
    if (P.shape === 'kick') {
      const top = Math.max(Math.abs(eps), 0.05) * 1.25;
      driveOpts.y.domain = [-top, top];
      driveSeries = [
        { id: 'kick', label: 'kick of area ε at u = 0 (arrow)', role: 'input', kind: 'arrows', points: [[0, 0, 0, eps === 0 ? 1e-9 : eps]], width: 2.4 },
        { id: 'zero', label: 'no drive elsewhere (solid)', role: 'input', kind: 'line', points: [[C.U0, 0], [C.U1, 0]], width: 1.4 }
      ];
    } else {
      const top = Math.max(Math.abs(eps) / Math.PI, 0.02) * 1.25;
      driveOpts.y.domain = [-top, top];
      driveSeries = [{ id: 'drive', label: P.shape === 'push' ? 'push ρ = ε/π for 0 < u < π (solid)' : 'tone ρ = (ε/π) cos((ν/Ω)u) for u > 0 (solid)', role: 'input', kind: 'line', points: r.drive, width: 2.2 }];
    }
    drivePlot.update(driveSeries, [{ type: 'vline', x: 0, role: 'reference', label: 'drive starts' }]);

    // B. Re G (fluctuation part) and the kernel hbar chi/(2 a0^2) = -theta Im G; the cut-off part of -Im G is dotted.
    const g = r.correlation;
    const reTop = two ? 1 : (2 * r.readouts.occupation + 1);
    corrOpts.y.domain = [-1.1 * reTop, 1.1 * reTop];
    corrPlot.update([
      { id: 're', label: 'Re G/a₀² (solid)', role: 'reference', kind: 'line', points: g.re, width: 1.8 },
      { id: 'kernel', label: 'kernel ħχ/(2a₀²) = −θ Im G/a₀² (dashed)', role: 'secondary', kind: 'line', points: g.kernel, width: 2.4, dash: '7 4' },
      { id: 'past', label: '−Im G/a₀² for τ < 0, cut off by θ (dotted)', role: 'secondary', kind: 'line', points: g.past, width: 1.4, dash: '2 3' }
    ], [{ type: 'vline', x: 0, role: 'reference', label: 'τ = 0' }]);

    // C. The mean response by both routes and their difference; the range holds all three drawn curves, the difference included.
    const diff = new Array(r.u.length);
    for (let j = 0; j < r.u.length; j++) diff[j] = [r.u[j], r.exact[j] - r.kubo[j]];
    const top = Math.max(r.readouts['max-exact'], r.readouts['max-kubo'], r.readouts['max-difference'], 0.02) * 1.12;
    respOpts.y.domain = [-top, top];
    respPlot.update([
      { id: 'exact', label: 'exact mean (solid)', role: 'primary', kind: 'line', points: pairs(r.u, r.exact), width: 2.2 },
      { id: 'kubo', label: 'Kubo prediction (dashed)', role: 'secondary', kind: 'line', points: pairs(r.u, r.kubo), width: 2.2, dash: '7 4' },
      { id: 'difference', label: 'exact minus Kubo (dotted)', role: 'tertiary', kind: 'line', points: diff, width: 1.6, dash: '2 3' }
    ], [{ type: 'vline', x: 0, role: 'reference', label: 'drive starts' }]);

    // D. The kernel amplitude of the state the drive has made: -m_z for the two-level system, one for the oscillator,
    // against the equilibrium amplitude P that the Kubo curve of plot C uses at every time.
    let big = r.readouts.kernel;
    for (let j = 0; j < r.u.length; j++) big = Math.max(big, Math.abs(r.amplitude[j]));
    const topD = Math.max(big, 0.02) * 1.3;   // room above a flat line for the label of the drive start
    stateOpts.y.domain = [-topD, topD];
    statePlot.update([
      { id: 'now', label: 'amplitude in the driven state (solid)', role: 'primary', kind: 'line', points: pairs(r.u, r.amplitude), width: 2.2 },
      { id: 'start', label: 'equilibrium amplitude P, used by Kubo (dashed)', role: 'secondary', kind: 'line', points: [[C.U0, r.readouts.kernel], [C.U1, r.readouts.kernel]], width: 2.2, dash: '7 4' }
    ], [{ type: 'vline', x: 0, role: 'reference', label: 'drive starts' }]);

    const R = r.readouts;
    const items = [];
    if (two) items.push({ label: 'Population imbalance', tex: 'p', value: R.imbalance, digits: 4, format: 'sig', units: '' });
    else items.push({ label: 'Thermal occupation', tex: 'n_B', value: R.occupation, digits: 4, format: 'sig', units: '' });
    items.push(
      { label: 'Kernel amplitude', tex: 'P', value: R.kernel, digits: 4, format: 'sig', units: '' },
      { label: 'Largest Kubo response', value: R['max-kubo'], digits: 4, format: 'sig', units: 'a₀' },
      { label: 'Largest exact response', value: R['max-exact'], digits: 4, format: 'sig', units: 'a₀' },
      { label: 'Largest difference', value: R['max-difference'], digits: 3, format: 'sig', units: 'a₀' },
      { label: 'Difference over response', value: 100 * R['relative-difference'], digits: 3, format: 'sig', units: '%' },
      { label: 'Energy absorbed by u = 6π', value: R.energy, digits: 4, format: 'sig', units: 'ħΩ' }
    );
    ctx.readouts(layout.readouts, items);
  }
  const unsubscribe = ctx.state.onChange(draw);
  draw();
  return { destroy() { unsubscribe(); } };
});

}).call(window);
