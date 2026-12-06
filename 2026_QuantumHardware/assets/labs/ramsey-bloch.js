/* ramsey-bloch: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['ramsey-bloch'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // Ramsey interference on the Bloch sphere (m6, plan section 7 as amended by sections 13 and 14;
  // section 14 items 2 and 6(4): full-cycle contrast, period and contrast when the fringe is
  // constant, arcs sampled by angular resolution).
  // The sequence of the text's exercise "Qubit Dynamics and Ramsey Interference", hbar = 1:
  //   |psi_1> = R_y(theta_p)|0>,
  //   |psi_2> = e^{-i H T}|psi_1> = R_z(-Delta T)|psi_1>   with H = -(1/2) Delta sigma_z,
  //   |psi_3> = R_y(theta_p)|psi_2>.
  // Each rotation is the closed form below equation 5.3 (eq-m6-qubit-rotation),
  //   R_k(phi) = cos(phi/2) I - i sin(phi/2) sigma_k,
  // as an exact 2 x 2 complex matrix. Bloch components by equation 5.6 (eq-m6-06):
  //   m = (2 Re[a0^* a1], 2 Im[a0^* a1], |a0|^2 - |a1|^2);  P_1 = |<1|psi_3>|^2 = |a1|^2.
  // During the wait the azimuth goes from phi to phi - Delta T (equation 5.7, eq-m6-07).
  // Lab units: theta_p = pi * area; Delta T = 2 pi * (Delta/2pi in MHz) * (T in microseconds).
  // The pulses are instantaneous. The closed form of P_1 is used only by the tests.
  // Pure functions only: no DOM, no storage, no randomness.

  const TWO_PI = 2 * Math.PI;
  const RANGES = Object.freeze({
    area: Object.freeze([0, 1]),
    detuning: Object.freeze([-2, 2]),
    wait: Object.freeze([0, 4])
  });
  const DEFAULTS = Object.freeze({ area: 0.5, detuning: 0.5, wait: 0.3 });
  // Fixed frames (Amir, 2026-11-14): nothing rescales while a control is dragged.
  const SPHERE_AXIS = Object.freeze([-1.15, 1.15]);
  const WAIT_AXIS = Object.freeze([0, 4]);
  const P1_AXIS = Object.freeze([-0.02, 1.02]);
  const MIN_ARC_POINTS = 61;      // at least this many samples on each arc
  const ARC_STEP = Math.PI / 60;  // and at most 3 degrees between samples
  const FRINGE_POINTS = 801;      // waits from 0 to 4 microseconds
  const CONTRAST_POINTS = 721;    // precession angles Delta T from 0 to 2 pi; the grid holds 0 and pi
  const CIRCLE_POINTS = 241;      // the thin unit circle of both views
  const ZERO = 1e-9;              // |Delta/2pi| or |sin theta_p| below this counts as zero
  // Arrowheads in data units; both views have equal scales, so they keep their shape.
  const HEAD_LENGTH = 0.1, HEAD_FRACTION = 0.3, HEAD_ANGLE = 0.45;
  const MINUS = '−';
  const NOTES = Object.freeze({
    resonant: 'With no detuning the wait does not turn the vector, so $P_1$ does not depend on the wait.',
    polar: 'The vector lies on the $z$ axis during the wait, which therefore changes nothing, so the fringe has no period and no contrast.'
  });

  // ---------------------------------------------------------------------------
  // Parameters
  // ---------------------------------------------------------------------------

  function parameters(params = {}) {
    if (params === null || typeof params !== 'object' || Array.isArray(params)) throw new TypeError('Parameters must be an object.');
    for (const id of Object.keys(params))
      if (!Object.prototype.hasOwnProperty.call(DEFAULTS, id)) throw new RangeError('Unknown parameter: ' + id);
    const p = Object.assign({}, DEFAULTS, params);
    const out = {};
    for (const id of Object.keys(RANGES)) {
      const v = p[id];
      if (typeof v !== 'number' || !Number.isFinite(v)) throw new TypeError(id + ' must be a finite number.');
      out[id] = Math.min(RANGES[id][1], Math.max(RANGES[id][0], v));
    }
    return out;
  }

  // ---------------------------------------------------------------------------
  // 2 x 2 complex algebra: a complex number is [re, im], a matrix [[z00, z01], [z10, z11]],
  // a state [a0, a1] in the basis (|0>, |1>).
  // ---------------------------------------------------------------------------

  const PAULI = Object.freeze({
    x: [[[0, 0], [1, 0]], [[1, 0], [0, 0]]],
    y: [[[0, 0], [0, -1]], [[0, 1], [0, 0]]],
    z: [[[1, 0], [0, 0]], [[0, 0], [-1, 0]]]
  });

  // R_k(phi) = cos(phi/2) I - i sin(phi/2) sigma_k (the closed form below equation 5.3):
  // entry (i, j) is c delta_ij + (-i s)(a + i b) = [c delta_ij + s b, -s a] for sigma_ij = a + i b.
  function rotation(axis, phi) {
    const S = PAULI[axis];
    if (!S) throw new RangeError('Unknown axis: ' + axis);
    const c = Math.cos(phi / 2), s = Math.sin(phi / 2);
    return [
      [[c + s * S[0][0][1], -s * S[0][0][0]], [s * S[0][1][1], -s * S[0][1][0]]],
      [[s * S[1][0][1], -s * S[1][0][0]], [c + s * S[1][1][1], -s * S[1][1][0]]]
    ];
  }

  // U psi for a 2 x 2 complex matrix U and a state psi = [a0, a1].
  function apply(U, psi) {
    const a = psi[0], b = psi[1], u = U[0], v = U[1];
    return [
      [u[0][0] * a[0] - u[0][1] * a[1] + u[1][0] * b[0] - u[1][1] * b[1],
        u[0][0] * a[1] + u[0][1] * a[0] + u[1][0] * b[1] + u[1][1] * b[0]],
      [v[0][0] * a[0] - v[0][1] * a[1] + v[1][0] * b[0] - v[1][1] * b[1],
        v[0][0] * a[1] + v[0][1] * a[0] + v[1][0] * b[1] + v[1][1] * b[0]]
    ];
  }

  // Equation 6.6: (<sigma_x>, <sigma_y>, <sigma_z>) = (2 Re[a0^* a1], 2 Im[a0^* a1], |a0|^2 - |a1|^2).
  function bloch(psi) {
    const [a, b] = psi;
    const re = a[0] * b[0] + a[1] * b[1], im = a[0] * b[1] - a[1] * b[0];   // a0^* a1
    return [2 * re, 2 * im, a[0] * a[0] + a[1] * a[1] - b[0] * b[0] - b[1] * b[1]];
  }

  const population1 = psi => psi[1][0] * psi[1][0] + psi[1][1] * psi[1][1];
  const START = Object.freeze([[1, 0], [0, 0]]);   // |0>

  // P_1 at the end of the sequence for the pulse matrix and a precession angle Delta T, from
  // the three matrices (the fringe and the contrast use this; no closed form). psi1 = pulse|0>
  // may be passed in, since it does not depend on the wait.
  function finalPopulation(pulse, precession, psi1 = apply(pulse, START)) {
    return population1(apply(pulse, apply(rotation('z', -precession), psi1)));
  }

  // ---------------------------------------------------------------------------
  // Formatting (plan section 4 rounding rule, section 7 readouts)
  // ---------------------------------------------------------------------------

  // Fixed decimals with a true minus sign (U+2212); a value that rounds to zero prints
  // without a sign, so no readout shows "−0.000".
  function formatFixed(value, digits) {
    if (!Number.isFinite(value)) return '—';
    const s = Math.abs(value).toFixed(digits);
    if (Number(s) === 0) return s;
    return value < 0 ? MINUS + s : s;
  }

  // Readouts named in words, with the stable ids of plan section 7.
  function readouts(r) {
    return [
      { id: 'p1', label: 'Population of $|1\\rangle$ at the end, $P_1$', value: formatFixed(r.p1, 4) },
      { id: 'm-x', label: 'Final Bloch vector, $x$ component', value: formatFixed(r.vectors.m3[0], 3) },
      { id: 'm-y', label: 'Final Bloch vector, $y$ component', value: formatFixed(r.vectors.m3[1], 3) },
      { id: 'm-z', label: 'Final Bloch vector, $z$ component', value: formatFixed(r.vectors.m3[2], 3) },
      { id: 'period', label: 'Fringe period $2\\pi/|\\Delta|$, in μs', value: r.period === null ? 'none' : formatFixed(r.period, 2) },
      { id: 'contrast', label: 'Fringe contrast over a full cycle, largest minus smallest $P_1$', value: formatFixed(r.contrast, 4) },
      { id: 'turns', label: 'Precession during the wait, $\\Delta T/2\\pi$, in turns', value: formatFixed(r.turns, 2) }
    ];
  }

  // Each sentence is true of the displayed run; no other messages (plan section 7).
  function note(r) {
    const parts = [];
    if (r.resonant) parts.push(NOTES.resonant);
    if (r.polar) parts.push(NOTES.polar);
    return parts.join(' ');
  }

  // Beside the detuning control: turns per microsecond, |Delta|/2pi (exact on the 0.05 grid).
  function turnRateText(p) {
    const q = parameters(p);
    return `turns per microsecond, $|\\Delta|/2\\pi=${formatFixed(Math.abs(q.detuning), 2)}$`;
  }

  // ---------------------------------------------------------------------------
  // Plot data
  // ---------------------------------------------------------------------------

  // Samples of an arc turning by the angle span: at most 3 degrees apart, and at least 61.
  function arcPoints(span) {
    return Math.max(MIN_ARC_POINTS - 1, Math.ceil(Math.abs(span) / ARC_STEP - ZERO)) + 1;
  }

  // Bloch vectors of R_axis(from + s * span)|psi> at arcPoints(span) equally spaced s from 0 to 1.
  function arc(axis, from, span, psi) {
    const n = arcPoints(span), out = new Array(n);
    for (let k = 0; k < n; k++) out[k] = bloch(apply(rotation(axis, from + span * k / (n - 1)), psi));
    return out;
  }

  // The wait turns the vector by -Delta T about z. A wait of more than one turn is drawn as
  // its last full turn, so that the dotted arc never runs over itself: the arc starts after
  // the skipped whole turns and ends at the vector after the wait.
  function waitArc(precession, psi1) {
    const shown = Math.sign(precession) * Math.min(Math.abs(precession), TWO_PI);
    return arc('z', -(precession - shown), -shown, psi1);
  }

  // An arrow from the origin to (u, v) as line pieces that each start at the tip, so that a
  // dash pattern always draws the tip: tip to origin, then the two sides of the head.
  function arrow(u, v) {
    const length = Math.hypot(u, v);
    if (length < 1e-6) return [];
    const h = Math.min(HEAD_LENGTH, HEAD_FRACTION * length);
    const bx = -u / length, by = -v / length, c = Math.cos(HEAD_ANGLE), s = Math.sin(HEAD_ANGLE);
    const left = [u + h * (bx * c - by * s), v + h * (bx * s + by * c)];
    const right = [u + h * (bx * c + by * s), v + h * (-bx * s + by * c)];
    return [[NaN, NaN], [u, v], [0, 0], [NaN, NaN], [u, v], left, [NaN, NaN], [u, v], right];
  }

  // One step drawn in one style: its arc, then the vector after it. A view that contains the
  // rotation axis sees the arc edge-on, as a straight segment that the vector may run along and
  // back; there the projected samples are drawn in order across the view, so that the segment is
  // drawn once and its dash pattern stays readable. The drawn points are the same.
  function stepSeries(points, end, project, edgeOn) {
    const [u, v] = project(end);
    const drawn = points.map(project);
    if (edgeOn) drawn.sort((a, b) => a[0] - b[0]);
    return drawn.concat(arrow(u, v));
  }

  const UNIT_CIRCLE = Object.freeze(Array.from({ length: CIRCLE_POINTS }, (_, k) => {
    const a = TWO_PI * k / (CIRCLE_POINTS - 1);
    return Object.freeze([Math.cos(a), Math.sin(a)]);
  }));

  // Side view, seen from -y: x across, z up. Top view, seen from +z: x across, y up.
  const PROJECT = Object.freeze({ side: m => [m[0], m[2]], top: m => [m[0], m[1]] });
  // Which arcs each view sees edge-on: the side view contains the z axis of the wait, the top
  // view the y axis of the pulses. In both, the edge-on arc keeps its other coordinate fixed.
  const EDGE_ON = Object.freeze({
    side: Object.freeze({ first: false, wait: true, second: false }),
    top: Object.freeze({ first: true, wait: false, second: true })
  });

  // ---------------------------------------------------------------------------
  // One update
  // ---------------------------------------------------------------------------

  function compute(params = {}) {
    const p = parameters(params);
    const theta = Math.PI * p.area;
    const turns = p.detuning * p.wait;               // Delta T / 2 pi
    const precession = TWO_PI * turns;               // Delta T, radians
    const pulse = rotation('y', theta), wait = rotation('z', -precession);
    const psi1 = apply(pulse, START), psi2 = apply(wait, psi1), psi3 = apply(pulse, psi2);
    const vectors = { m0: bloch(START), m1: bloch(psi1), m2: bloch(psi2), m3: bloch(psi3) };
    const resonant = Math.abs(p.detuning) < ZERO;
    const polar = Math.abs(Math.sin(theta)) < ZERO;
    const constant = resonant || polar;              // P_1 does not depend on the wait

    const arcs = {
      first: arc('y', 0, theta, START),
      wait: waitArc(precession, psi1),
      second: arc('y', 0, theta, psi2)
    };

    const waits = new Float64Array(FRINGE_POINTS), fringe = new Float64Array(FRINGE_POINTS);
    for (let k = 0; k < FRINGE_POINTS; k++) {
      waits[k] = WAIT_AXIS[0] + (WAIT_AXIS[1] - WAIT_AXIS[0]) * k / (FRINGE_POINTS - 1);
      fringe[k] = finalPopulation(pulse, TWO_PI * p.detuning * waits[k], psi1);
    }
    // The contrast over a full cycle of the fringe: largest minus smallest P_1 over Delta T from
    // 0 to 2 pi, whatever part of a cycle the plotted window holds; 0 with no detuning, where
    // the fringe is constant.
    let contrast = 0;
    if (!resonant) {
      let largest = -Infinity, smallest = Infinity;
      for (let k = 0; k < CONTRAST_POINTS; k++) {
        const value = finalPopulation(pulse, TWO_PI * k / (CONTRAST_POINTS - 1), psi1);
        if (value > largest) largest = value;
        if (value < smallest) smallest = value;
      }
      contrast = largest - smallest;
    }

    const views = {};
    for (const [name, project] of Object.entries(PROJECT)) {
      views[name] = {
        circle: UNIT_CIRCLE,
        first: stepSeries(arcs.first, vectors.m1, project, EDGE_ON[name].first),
        wait: stepSeries(arcs.wait, vectors.m2, project, EDGE_ON[name].wait),
        second: stepSeries(arcs.second, vectors.m3, project, EDGE_ON[name].second),
        start: project(vectors.m0)
      };
    }

    const p1 = population1(psi3);
    const result = {
      params: p, theta, turns, precession,
      matrices: { pulse, wait },
      states: { psi0: START, psi1, psi2, psi3 },
      vectors, p1,
      period: constant ? null : 1 / Math.abs(p.detuning),   // 2 pi/|Delta| in microseconds
      contrast,
      resonant, polar, constant,
      arcs,
      fringe: { waits, p1: fringe },
      plots: {
        side: views.side,
        top: views.top,
        fringe: { curve: Array.from(waits, (T, k) => [T, fringe[k]]), current: [p.wait, p1] },
        sphereDomain: SPHERE_AXIS, waitDomain: WAIT_AXIS, p1Domain: P1_AXIS
      }
    };
    result.readouts = readouts(result);
    result.note = note(result);
    result.turnRate = turnRateText(p);
    return result;
  }

  return {
    DEFAULTS, RANGES, SPHERE_AXIS, WAIT_AXIS, P1_AXIS, MIN_ARC_POINTS, ARC_STEP, FRINGE_POINTS, CONTRAST_POINTS,
    CIRCLE_POINTS, ZERO, NOTES, PAULI, EDGE_ON,
    parameters, rotation, apply, bloch, population1, finalPopulation, arcPoints, arc, waitArc, arrow,
    formatFixed, readouts, note, turnRateText, compute
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // Roles as in the module's figure of the Ramsey sequence: the first pulse is secondary and
  // dashed, the wait tertiary and dotted, the second pulse primary and solid; each step's arc
  // and the arrow to the vector after it share one series, so one legend entry names both.
  // The unit circle and the start |0> are the reference; the current wait on the fringe is the accent.
  const DASHED = '7 5';
  const DOTTED = '2 3';

  const escapeText = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', '\'': '&#39;' }[c]));

  StudyLab.register('ramsey-bloch', function mount(root, ctx) {
    const layout = ctx.layout(root);
    const doc = root.ownerDocument || (typeof document !== 'undefined' ? document : null);
    ctx.controls.fromCard(layout.controls);
    const model = ctx.model;

    // The turns per microsecond, a derived value, shown beside the detuning control.
    let derived = null;
    const detuningInput = typeof layout.controls.querySelector === 'function'
      ? layout.controls.querySelector(`[id="${ctx.id}-detuning"]`) : null;
    const holder = detuningInput && typeof detuningInput.closest === 'function' ? detuningInput.closest('.lab-control') : null;
    if (holder && doc) {
      derived = doc.createElement('small');
      derived.className = 'lab-derived';
      holder.appendChild(derived);
    }
    const withTex = text => String(text).split(/(\$[^$]+\$)/).map(part =>
      (part.length > 1 && part.startsWith('$') && part.endsWith('$') && typeof ctx.tex === 'function'
        ? ctx.tex(part.slice(1, -1)) : escapeText(part))).join('');

    // The two views of the sphere sit side by side when the plot column holds two 300 px
    // plots, and one above the other otherwise; the fringe plot spans the column below them.
    const views = doc.createElement('div');
    const sideBox = doc.createElement('div'), topBox = doc.createElement('div');
    if (views.style) {
      views.style.display = 'grid';
      views.style.gridTemplateColumns = 'repeat(auto-fit, minmax(min(300px, 100%), 1fr))';
      views.style.columnGap = '8px';
    }
    for (const box of [sideBox, topBox]) {
      if (box.style) box.style.minWidth = '0';
      views.appendChild(box);
    }
    layout.plots.appendChild(views);
    const fringeBox = doc.createElement('div');
    layout.plots.appendChild(fringeBox);

    // Fixed frames: every plot is made once with explicit domains and only updated.
    const sphereOptions = (title, xLabel, yLabel) => ({
      title,
      x: { label: xLabel, domain: model.SPHERE_AXIS.slice() },
      y: { label: yLabel, domain: model.SPHERE_AXIS.slice() },
      aspect: 'equal',
      legend: true
    });
    const side = ctx.plot(sideBox, sphereOptions('Bloch vector, side view', 'x component of the Bloch vector', 'z component'));
    const top = ctx.plot(topBox, sphereOptions('Bloch vector, top view', 'x component', 'y component'));
    const fringe = ctx.plot(fringeBox, {
      title: 'Ramsey fringe',
      x: { label: 'wait T (μs)', domain: model.WAIT_AXIS.slice() },
      y: { label: 'population of |1⟩, P1', domain: model.P1_AXIS.slice() },
      legend: true
    });
    for (const [chart, id] of [[side, 'side-view'], [top, 'top-view'], [fringe, 'fringe']])
      if (chart.svg && chart.svg.setAttribute) chart.svg.setAttribute('data-output', id);

    function drawSphere(chart, d) {
      chart.update([
        { id: 'unit-circle', label: 'unit circle (thin)', role: 'reference', kind: 'line', width: 1, points: d.circle },
        { id: 'first-pulse', label: 'first pulse (dashed)', role: 'secondary', kind: 'line', width: 2, dash: DASHED, points: d.first },
        { id: 'wait', label: 'wait (dotted)', role: 'tertiary', kind: 'line', width: 2, dash: DOTTED, points: d.wait },
        { id: 'second-pulse', label: 'second pulse (solid)', role: 'primary', kind: 'line', width: 2, points: d.second },
        { id: 'start', label: 'start, |0⟩ (dot)', role: 'reference', kind: 'scatter', width: 2, points: [d.start] }
      ]);
    }

    function drawFringe(d) {
      fringe.update([
        { id: 'fringe', label: 'P1 at the end (solid)', role: 'primary', kind: 'line', width: 2, points: d.curve },
        { id: 'current-wait', label: 'current wait (dot)', role: 'accent', kind: 'scatter', width: 3, points: [d.current] }
      ]);
    }

    let destroyed = false;
    function draw() {
      if (destroyed) return;
      const r = model.compute(ctx.state.all());
      drawSphere(side, r.plots.side);
      drawSphere(top, r.plots.top);
      drawFringe(r.plots.fringe);
      ctx.readouts(layout.readouts, r.readouts);
      ctx.notes(layout.notes, r.note);
      if (derived) derived.innerHTML = withTex(r.turnRate);
    }

    // Measured: the model takes about 0.3 ms and a full redraw about 2 to 3 ms in Chrome;
    // every change redraws at once.
    const unsubscribe = ctx.state.onChange(draw);
    draw();
    return {
      destroy() {
        destroyed = true;
        unsubscribe();
        if (derived && derived.remove) derived.remove();
        if (views.remove) views.remove();
        if (fringeBox.remove) fringeBox.remove();
      }
    };
  });
})();

}).call(window);
