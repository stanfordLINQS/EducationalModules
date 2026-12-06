/* ensemble-ambiguity: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['ensemble-ambiguity'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // Notation of m1 (conventions.md, "Linear polarization states"):
  // |theta> = cos(theta)|H> + sin(theta)|V>, angles in degrees from |H> toward |V>.
  // A real density matrix is rho = (1/2)[[1+u, v], [v, 1-u]] with u = rho_HH - rho_VV,
  // v = 2 rho_HV, and |theta> sits at (u, v) = (cos 2theta, sin 2theta).
  // Box X in {A, B} emits |theta_{X,1}> with probability p_{X,1} and
  // |theta_{X,2}> with probability 1 - p_{X,1}.

  const DEFAULTS = Object.freeze({
    thetaA1: 0, thetaA2: 90, pA1: 0.5, thetaB1: 0, thetaB2: 45, pB1: 0.5, theta: 0
  });
  const SAMPLES = 361;          // polarizer angles 0, 0.5, ..., 180 deg
  const AGREE = 1e-9;           // (u, v) closer than this: "the boxes agree"
  const DEG = Math.PI / 180;

  function parameters(params = {}) {
    if (params === null || typeof params !== 'object' || Array.isArray(params))
      throw new TypeError('Parameters must be an object of numbers.');
    for (const id of Object.keys(params))
      if (!Object.hasOwn(DEFAULTS, id)) throw new RangeError('Unknown parameter: ' + id);
    const p = { ...DEFAULTS };
    for (const [id, value] of Object.entries(params)) {
      if (value === undefined) continue;
      if (typeof value !== 'number' || !Number.isFinite(value))
        throw new TypeError(id + ' must be a finite number.');
      p[id] = value;
    }
    // A probability outside [0, 1] is clamped; angles are periodic and taken as given.
    p.pA1 = Math.min(1, Math.max(0, p.pA1));
    p.pB1 = Math.min(1, Math.max(0, p.pB1));
    return p;
  }

  // (cos 2theta, sin 2theta) for theta in degrees. The doubled angle is reduced to
  // [0, 360) first so that multiples of 90 deg give exact 0 and +-1.
  function doubledAngle(thetaDeg) {
    let a = (2 * thetaDeg) % 360;
    if (a < 0) a += 360;
    if (a === 0) return [1, 0];
    if (a === 90) return [0, 1];
    if (a === 180) return [-1, 0];
    if (a === 270) return [0, -1];
    return [Math.cos(a * DEG), Math.sin(a * DEG)];
  }

  // eq-m1-add-uv: the point of the pure state |theta>.
  function stateUV(thetaDeg) {
    const [u, v] = doubledAngle(thetaDeg);
    return { u, v };
  }

  // eq-m1-add-mixture-uv: (u, v) = sum_k p_k (cos 2theta_k, sin 2theta_k).
  function mixtureUV(angles, weights) {
    let u = 0, v = 0;
    for (let k = 0; k < angles.length; k++) {
      const s = stateUV(angles[k]);
      u += weights[k] * s.u;
      v += weights[k] * s.v;
    }
    return { u, v };
  }

  // eq-m1-add-uv: rho_HH = (1+u)/2, rho_VV = (1-u)/2, rho_HV = v/2.
  function entries(u, v) {
    return { HH: (1 + u) / 2, HV: v / 2, VV: (1 - u) / 2 };
  }

  // eq-m1-add-pass-probability: p(theta) = (1/2)(1 + u cos 2theta + v sin 2theta).
  function passProbability(u, v, thetaDeg) {
    const [c, s] = doubledAngle(thetaDeg);
    return (1 + u * c + v * s) / 2;
  }

  // eq-m1-add-purity-uv: P = Tr[rho^2] = (1/2)(1 + u^2 + v^2).
  function purity(u, v) {
    return (1 + u * u + v * v) / 2;
  }

  // Reduce an angle in degrees to [0, 180).
  function reduce180(deg) {
    let r = deg % 180;
    if (r < 0) r += 180;
    if (r >= 180) r -= 180;
    return r === 0 ? 0 : r;   // no negative zero
  }

  // p_A - p_B = (1/2)(du cos 2theta + dv sin 2theta) = (R/2) cos(2theta - phi).
  // D = R/2 at theta* = phi/2 (A passes more) and at theta* + 90 deg (B passes more).
  function largestDifference(a, b) {
    const du = a.u - b.u, dv = a.v - b.v, R = Math.hypot(du, dv);
    const agree = R < AGREE;
    const half = Math.atan2(dv, du) / DEG / 2;
    return {
      du, dv, R, D: R / 2, agree,
      thetaStar: agree ? null : reduce180(half),
      thetaStarB: agree ? null : reduce180(half + 90)
    };
  }

  function box(t1, t2, p1) {
    const angles = [t1, t2], weights = [p1, 1 - p1];
    const states = angles.map(stateUV);
    const { u, v } = mixtureUV(angles, weights);
    return { angles, weights, states, u, v, rho: entries(u, v), purity: purity(u, v) };
  }

  // Readout formatting. Fixed decimals, with a rounded negative zero shown as zero.
  function formatFixed(value, digits) {
    const text = value.toFixed(digits);
    return /^-0\.?0*$/.test(text) ? text.slice(1) : text;
  }
  // An angle to one decimal, reduced to [0, 180) after rounding (179.96 -> "0.0").
  function formatAngle(deg) {
    const text = formatFixed(reduce180(deg), 1);
    return text === '180.0' ? '0.0' : text;
  }
  // The largest difference: four decimals, except a nonzero difference too small
  // for four decimals, which is shown in scientific form so it never reads as zero.
  function formatDifference(D, agree) {
    if (agree || D >= 5e-5) return formatFixed(D, 4);
    const [mantissa, exponent] = D.toExponential(1).split('e');
    return '$' + mantissa + '\\times10^{' + Number(exponent) + '}$';
  }

  function entriesText(rho) {
    return '$\\rho_{HH}=' + formatFixed(rho.HH, 4) + '$, $\\rho_{HV}=' + formatFixed(rho.HV, 4) +
      '$, $\\rho_{VV}=' + formatFixed(rho.VV, 4) + '$';
  }

  function readouts(r) {
    const d = r.difference;
    const angle = (id, label, value) => value === null ?
      { id, label, value: 'none' } : { id, label, value: formatAngle(value), units: 'deg' };
    return [
      { id: 'rho-a', label: 'Box A, density-matrix entries', value: entriesText(r.A.rho) },
      { id: 'rho-b', label: 'Box B, density-matrix entries', value: entriesText(r.B.rho) },
      { id: 'purity-a', label: 'Purity of box A, $P_A$', value: formatFixed(r.A.purity, 4) },
      { id: 'purity-b', label: 'Purity of box B, $P_B$', value: formatFixed(r.B.purity, 4) },
      { id: 'pass-a', label: 'Pass probability at the polarizer angle, box A, $p_A(\\theta)$', value: formatFixed(r.A.pass, 4) },
      { id: 'pass-b', label: 'Pass probability at the polarizer angle, box B, $p_B(\\theta)$', value: formatFixed(r.B.pass, 4) },
      { id: 'largest-difference', label: 'Largest difference in pass probability over all angles, $D$', value: formatDifference(d.D, d.agree) },
      angle('angle-a', 'Angle where box A passes more, $\\theta^*$', d.thetaStar),
      angle('angle-b', 'Angle where box B passes more', d.thetaStarB)
    ];
  }

  function note(r) {
    const d = r.difference;
    if (d.agree)
      return 'The two boxes have the same $u$ and $v$ to within $10^{-9}$, so their pass probabilities agree at every polarizer angle.';
    return 'The pass probabilities differ by at most $D=' + formatDifference(d.D, false).replace(/\$/g, '') +
      '$: box A passes more at $' + formatAngle(d.thetaStar) + '^\\circ$ ($\\theta^*$) and box B passes more at $' +
      formatAngle(d.thetaStarB) + '^\\circ$ ($\\theta^*+90^\\circ$, taken modulo $180^\\circ$).';
  }

  function compute(params = {}) {
    const p = parameters(params);
    const A = box(p.thetaA1, p.thetaA2, p.pA1), B = box(p.thetaB1, p.thetaB2, p.pB1);
    for (const X of [A, B]) {
      X.pass = passProbability(X.u, X.v, p.theta);
      X.curve = Array.from({ length: SAMPLES }, (_, j) => {
        const t = j / 2;
        return [t, passProbability(X.u, X.v, t)];
      });
    }
    const result = { params: p, A, B, difference: largestDifference(A, B) };
    result.readouts = readouts(result);
    result.note = note(result);
    return result;
  }

  return Object.freeze({
    compute, stateUV, mixtureUV, entries, passProbability, purity, largestDifference,
    reduce180, formatFixed, formatAngle, formatDifference, DEFAULTS, SAMPLES, AGREE
  });
});

}).call(window);
(function(){
(function () {
  'use strict';

  // Marker outlines in data coordinates for the equal-aspect (u, v) plot. Several
  // shapes share one line series; a non-finite sample breaks the path between them.
  const BREAK = [NaN, NaN];
  function square([x, y], h) {
    return [[x - h, y - h], [x + h, y - h], [x + h, y + h], [x - h, y + h], [x - h, y - h]];
  }
  function diamond([x, y], h) {
    return [[x, y - h], [x + h, y], [x, y + h], [x - h, y], [x, y - h]];
  }
  function cross([x, y], h) {
    return [[x - h, y - h], [x + h, y + h], BREAK, [x - h, y + h], [x + h, y - h]];
  }
  function joined(shapes) {
    return shapes.flatMap((shape, i) => (i ? [BREAK, ...shape] : shape));
  }
  const CIRCLE = Array.from({ length: 361 }, (_, j) => [Math.cos(j * Math.PI / 180), Math.sin(j * Math.PI / 180)]);

  StudyLab.register('ensemble-ambiguity', function mount(root, ctx) {
    const layout = ctx.layout(root);
    ctx.controls.fromCard(layout.controls);

    const pass = ctx.plot(layout.plots, {
      title: 'Pass probability versus polarizer angle',
      x: { label: 'Polarizer angle θ (deg)', domain: [0, 180] },
      y: { label: 'Pass probability', domain: [0, 1] },
      legend: true
    });
    pass.svg.setAttribute('data-output', 'pass');
    const disk = ctx.plot(layout.plots, {
      title: 'The two numbers that fix the density matrix',
      x: { label: 'u = ρHH − ρVV', domain: [-1.1, 1.1] },
      y: { label: 'v = 2ρHV', domain: [-1.1, 1.1] },
      aspect: 'equal',
      legend: true
    });
    disk.svg.setAttribute('data-output', 'disk');

    function draw() {
      const r = ctx.model.compute(ctx.state.all());
      const point = s => [s.u, s.v];
      pass.update([
        // Box A is drawn wider underneath, so B's dashes stay visible where the curves coincide.
        { id: 'pass-a', label: 'Box A (solid)', role: 'primary', kind: 'line', width: 4, points: r.A.curve },
        { id: 'pass-b', label: 'Box B (dashed)', role: 'secondary', kind: 'line', dash: '7 5', points: r.B.curve }
      ], [{ type: 'vline', x: r.params.theta, label: 'Polarizer angle θ' }]);
      disk.update([
        { id: 'circle', label: 'Pure states: the unit circle', role: 'reference', kind: 'line', width: 1.5, points: CIRCLE },
        { id: 'chord-a', label: 'Box A: chord (solid)', role: 'primary', kind: 'line', points: r.A.states.map(point) },
        { id: 'states-a', label: 'Box A: its two states (dots)', role: 'primary', kind: 'scatter', width: 3, points: r.A.states.map(point) },
        { id: 'chord-b', label: 'Box B: chord (dashed)', role: 'secondary', kind: 'line', dash: '7 5', points: r.B.states.map(point) },
        { id: 'states-b', label: 'Box B: its two states (squares)', role: 'secondary', kind: 'line', width: 2,
          points: joined(r.B.states.map(s => square(point(s), 0.045))) },
        { id: 'rho-a', label: 'Box A: density matrix (cross)', role: 'accent', kind: 'line', width: 3,
          points: cross([r.A.u, r.A.v], 0.07) },
        { id: 'rho-b', label: 'Box B: density matrix (diamond)', role: 'bound', kind: 'line', width: 2.5,
          points: diamond([r.B.u, r.B.v], 0.1) }
      ]);
      ctx.readouts(layout.readouts, r.readouts);
      ctx.notes(layout.notes, r.note);
    }

    const unsubscribe = ctx.state.onChange(draw);
    draw();
    return { destroy() { unsubscribe(); } };
  });
})();

}).call(window);
