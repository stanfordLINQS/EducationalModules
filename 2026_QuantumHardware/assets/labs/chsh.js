/* chsh: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['chsh'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // CHSH settings for the singlet (m2, plan section 8). Notation as in the text:
  // directions e_{A,k}, e_{B,l} in the x-y plane at angles theta_{A,k}, theta_{B,l}
  // (degrees, measured from the x-axis about the z-axis); observables
  // a_k = sigma_A . e_{A,k}, b_l = sigma_B . e_{B,l}; the state |Psi^->.
  // Pure functions only: no DOM, no storage, no randomness.

  const DEG = Math.PI / 180;
  const ANGLE_IDS = Object.freeze(['theta_a1', 'theta_a2', 'theta_b1', 'theta_b2']);
  const VALUE_IDS = Object.freeze(['a1', 'a2', 'b1', 'b2']);
  const MODELS = Object.freeze(['singlet', 'definite']);
  const SWEEP_POINTS = 361;
  const DEFAULTS = Object.freeze({
    model: 'singlet', theta_a1: 0, theta_a2: 90, theta_b1: 45, theta_b2: 135,
    sweep: 'theta_b2', a1: 1, a2: 1, b1: 1, b2: 1
  });

  function parameters(params = {}) {
    if (params === null || typeof params !== 'object' || Array.isArray(params))
      throw new TypeError('Parameters must be an object.');
    for (const id of Object.keys(params))
      if (!Object.prototype.hasOwnProperty.call(DEFAULTS, id)) throw new RangeError('Unknown parameter: ' + id);
    const p = Object.assign({}, DEFAULTS, params);
    if (!MODELS.includes(p.model)) throw new RangeError('model must be "singlet" or "definite".');
    for (const id of ANGLE_IDS)
      if (typeof p[id] !== 'number' || !Number.isFinite(p[id])) throw new TypeError(id + ' must be a finite angle in degrees.');
    if (!ANGLE_IDS.includes(p.sweep)) throw new RangeError('sweep must name one of the four angles.');
    for (const id of VALUE_IDS)
      if (p[id] !== 1 && p[id] !== -1) throw new RangeError(id + ' must be +1 or -1.');
    return p;
  }

  // Angle difference reduced to (-180, 180] degrees before conversion, so that
  // equal physical directions give identical cosines.
  function wrapDegrees(d) {
    const r = ((d % 360) + 360) % 360;
    return r > 180 ? r - 360 : r;
  }

  // eq-m2-add-singlet-correlator: <a_k b_l> = -e_{A,k} . e_{B,l} = -cos(theta_{A,k} - theta_{B,l}).
  function correlation(thetaA, thetaB) {
    return -Math.cos(wrapDegrees(thetaA - thetaB) * DEG);
  }

  function correlations(p) {
    return {
      a1b1: correlation(p.theta_a1, p.theta_b1),
      a2b1: correlation(p.theta_a2, p.theta_b1),
      a2b2: correlation(p.theta_a2, p.theta_b2),
      a1b2: correlation(p.theta_a1, p.theta_b2)
    };
  }

  // eq-m2-add-chsh-angles, in the sign pattern of the text's first line:
  // <C> = <a1 b1> + <a2 b1> + <a2 b2> - <a1 b2>
  //     = -cos(tA1-tB1) - cos(tA2-tB1) - cos(tA2-tB2) + cos(tA1-tB2).
  function combine(e) { return e.a1b1 + e.a2b1 + e.a2b2 - e.a1b2; }
  function averageC(angles) {
    const p = parameters(pick(angles, ANGLE_IDS));
    return combine(correlations(p));
  }

  // eq-m2-add-chsh-definite: C = (a1 + a2) b1 + (a2 - a1) b2 for predetermined values +-1.
  function definiteC(values) {
    const p = parameters(pick(values, VALUE_IDS));
    return (p.a1 + p.a2) * p.b1 + (p.a2 - p.a1) * p.b2;
  }

  function pick(source, ids) {
    if (source === null || typeof source !== 'object') throw new TypeError('Expected an object of values.');
    const out = {};
    for (const id of ids) if (Object.prototype.hasOwnProperty.call(source, id)) out[id] = source[id];
    return out;
  }

  const unitVector = theta => [Math.cos(wrapDegrees(theta) * DEG), Math.sin(wrapDegrees(theta) * DEG)];

  // <C> while one angle runs over 0..360 degrees in 1-degree steps, the other three fixed.
  function sweepCurve(p) {
    const points = new Array(SWEEP_POINTS);
    const varied = Object.assign({}, p);
    for (let i = 0; i < SWEEP_POINTS; i++) {
      varied[p.sweep] = i;
      points[i] = [i, combine(correlations(varied))];
    }
    return points;
  }

  // Signed fixed-point text: '+2.828', '−2.828' (U+2212), and '0.000' (never '-0.000').
  function signed(value, digits) {
    if (!Number.isFinite(value)) return '—';
    const rounded = Number(value.toFixed(digits));
    if (rounded === 0) return (0).toFixed(digits);
    return (rounded > 0 ? '+' : '−') + Math.abs(rounded).toFixed(digits);
  }

  function compute(params = {}) {
    const p = parameters(params);
    const e = correlations(p);
    const average = combine(e);
    const curve = sweepCurve(p);
    const sumA = p.a1 + p.a2, diffA = p.a2 - p.a1;
    const C = sumA * p.b1 + diffA * p.b2;
    // Position of the shown value relative to the interval [-2, 2], judged at the
    // printed rounding (three decimals) so the note never contradicts a readout.
    const shown = p.model === 'singlet' ? average : C;
    const excessShown = Number((Math.abs(shown) - 2).toFixed(3));
    const status = excessShown > 0 ? 'outside' : excessShown === 0 ? 'edge' : 'inside';
    return {
      model: p.model,
      angles: pick(p, ANGLE_IDS),
      directions: { a1: unitVector(p.theta_a1), a2: unitVector(p.theta_a2), b1: unitVector(p.theta_b1), b2: unitVector(p.theta_b2) },
      correlations: e,
      averageC: average,
      excess: Math.abs(average) - 2,
      status,
      sweep: { parameter: p.sweep, current: p[p.sweep], points: curve, valueAtCurrent: average },
      definite: { a1: p.a1, a2: p.a2, b1: p.b1, b2: p.b2, sumA, diffA, C },
      // What the lower plot draws in the current mode: the singlet curve, or the constant C.
      plotted: p.model === 'singlet' ? curve : curve.map(([x]) => [x, C])
    };
  }

  // Readouts as printed (plan section 8, amendment 11e): words first, symbol after.
  function readouts(result) {
    if (result.model === 'definite') {
      const d = result.definite;
      return [
        { id: 'sum-a', label: '$a_1+a_2$', value: signed(d.sumA, 0) },
        { id: 'diff-a', label: '$a_2-a_1$', value: signed(d.diffA, 0) },
        { id: 'definite-c', label: '$C$ for these predetermined values', value: signed(d.C, 0) }
      ];
    }
    const e = result.correlations;
    return [
      { id: 'a1b1', label: 'average of $\\hat a_1\\hat b_1$ in the singlet, $\\langle\\hat a_1\\hat b_1\\rangle$', value: signed(e.a1b1, 3) },
      { id: 'a2b1', label: 'average of $\\hat a_2\\hat b_1$ in the singlet, $\\langle\\hat a_2\\hat b_1\\rangle$', value: signed(e.a2b1, 3) },
      { id: 'a2b2', label: 'average of $\\hat a_2\\hat b_2$ in the singlet, $\\langle\\hat a_2\\hat b_2\\rangle$', value: signed(e.a2b2, 3) },
      { id: 'a1b2', label: 'average of $\\hat a_1\\hat b_2$ in the singlet, $\\langle\\hat a_1\\hat b_2\\rangle$', value: signed(e.a1b2, 3) },
      { id: 'average-c', label: 'average of $C$ in the singlet, $\\langle C\\rangle$', value: signed(result.averageC, 3) },
      { id: 'excess', label: 'distance of $\\langle C\\rangle$ beyond $\\pm2$, $|\\langle C\\rangle|-2$', value: signed(result.excess, 3) }
    ];
  }

  return { DEFAULTS, ANGLE_IDS, VALUE_IDS, SWEEP_POINTS, parameters, wrapDegrees, correlation, averageC, definiteC, compute, readouts, signed };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // Plain-text names for SVG labels (axis and annotation text is not TeX).
  const ANGLE_NAMES = { theta_a1: 'θA,1', theta_a2: 'θA,2', theta_b1: 'θB,1', theta_b2: 'θB,2' };
  const VECTOR_NAMES = { a1: 'eA,1', a2: 'eA,2', b1: 'eB,1', b2: 'eB,2' };
  const DIRECTION_RANGE = 1.25;           // vertical half-range of the upper plot
  const CHAR_PX = 6.6, TEXT_PX = 12;      // estimated label glyph width and font size
  const ROOT2 = Math.SQRT2;

  function horizontalPair(y, xMax) {
    // Two horizontal lines at +y and -y in one series; NaN breaks the path.
    return [[0, y], [xMax, y], [NaN, NaN], [0, -y], [xMax, -y]];
  }

  StudyLab.register('chsh', function mount(root, ctx) {
    const layout = ctx.layout(root);
    const doc = root.ownerDocument || document;
    ctx.controls.fromCard(layout.controls);

    // Separate holders so the lower plot can be rebuilt (new title and axis label)
    // when the swept angle or the model changes, while the upper plot stays.
    const upperBox = doc.createElement('div'), lowerBox = doc.createElement('div');
    layout.plots.appendChild(upperBox);
    layout.plots.appendChild(lowerBox);
    let upper = null, lower = null, upperKey = '', lowerKey = '', destroyed = false;

    function upperOptions(model) {
      return {
        title: model === 'singlet' ? 'Directions' : 'Directions (predetermined values ignore them)',
        x: { label: 'x component of the unit vector', domain: [-DIRECTION_RANGE, DIRECTION_RANGE] },
        y: { label: 'y component of the unit vector', domain: [-DIRECTION_RANGE, DIRECTION_RANGE] },
        aspect: 'equal', legend: true
      };
    }
    function lowerOptions(model, sweep) {
      return model === 'singlet' ? {
        title: 'Average of C in the singlet while ' + ANGLE_NAMES[sweep] + ' sweeps',
        x: { label: ANGLE_NAMES[sweep] + ', the swept angle (degrees)', domain: [0, 360] },
        y: { label: '⟨C⟩', domain: [-3, 3] }, legend: true
      } : {
        title: 'C for the predetermined values (no angle enters)',
        x: { label: 'any measurement angle (degrees)', domain: [0, 360] },
        y: { label: 'C', domain: [-3, 3] }, legend: true
      };
    }
    function ensurePlots(p) {
      const uKey = p.model, lKey = p.model + ':' + (p.model === 'singlet' ? p.sweep : '');
      if (uKey !== upperKey || !upper) {
        if (upper) upper.destroy();
        upperBox.replaceChildren();
        upper = ctx.plot(upperBox, upperOptions(p.model));
        upperKey = uKey;
      }
      if (lKey !== lowerKey || !lower) {
        if (lower) lower.destroy();
        lowerBox.replaceChildren();
        lower = ctx.plot(lowerBox, lowerOptions(p.model, p.sweep));
        lowerKey = lKey;
      }
    }

    // Scale of the upper plot from the SDK's own layout rule: pixels per data unit
    // and the half-width of the horizontal range. The vertical range is the fixed
    // one because the plot is wider than tall, so equal aspect widens x only.
    function upperScale(opts) {
      const box = String(upper.svg.getAttribute('viewBox') || '').split(/\s+/).map(Number);
      const width = Number.isFinite(box[2]) && box[2] > 0 ? box[2] : 600;
      const layoutBox = StudyLab.plotLayout(width, opts);
      const ppu = layoutBox.plotHeight / (2 * DIRECTION_RANGE);
      return { ppu, xHalf: Math.max(DIRECTION_RANGE, layoutBox.plotWidth / ppu / 2),
        width: layoutBox.plotWidth, height: layoutBox.plotHeight };
    }

    // One text label per distinct direction, placed just beyond the arrow tip and
    // kept inside the plot; where the tip is too close to a side, the label moves
    // beside the arrow instead. SDK label annotations start 5 px right of and 15 px
    // below their anchor, so the anchor is shifted to centre the text on its target.
    function tipLabels(result, scale) {
      const { ppu, xHalf, width, height } = scale;
      const inset = 3, gap = 4, rectHeight = TEXT_PX + 3; // include descenders
      const clamp = (v, lo, hi) => Math.max(lo, Math.min(hi, v));
      const groups = new Map();
      for (const key of ['a1', 'a2', 'b1', 'b2']) {
        const theta = result.angles['theta_' + key];
        const id = Math.round((((theta % 360) + 360) % 360) * 1e6) % 360000000;
        if (!groups.has(id)) groups.set(id, { keys: [], u: result.directions[key] });
        groups.get(id).keys.push(key);
      }
      const rects = [];
      for (const { keys, u } of groups.values()) {
        const text = keys.map(k => VECTOR_NAMES[k]).join(', ');
        const w = text.length * CHAR_PX, h = TEXT_PX;
        const reach = 1 + (8 + Math.abs(u[0]) * w / 2 + Math.abs(u[1]) * h / 2) / ppu;
        const limitX = xHalf - (w / 2 + 3) / ppu, limitY = DIRECTION_RANGE - (h / 2 + 3) / ppu;
        let cx = u[0] * reach, cy = u[1] * reach;
        if (Math.abs(cx) > limitX) {
          cx = Math.sign(cx) * Math.max(0, limitX);
          cy = u[1] * Math.min(1, Math.abs(cx / u[0])) + (u[1] >= 0 ? 1 : -1) * (h / 2 + 7) / ppu;
        }
        cy = Math.max(-limitY, Math.min(limitY, cy));
        const alice = keys.every(k => k[0] === 'a'), bob = keys.every(k => k[0] === 'b');
        // Rectangle in plot-local screen pixels, including the SDK's label offset.
        // Clamp the whole rectangle before considering any pair for stacking.
        const x = clamp((cx + xHalf) * ppu - w / 2, inset, width - w - inset);
        const y = clamp((DIRECTION_RANGE - cy) * ppu + 4.5 - TEXT_PX, inset, height - rectHeight - inset);
        rects.push({ text, w, x, y, preferredY: y, u,
          role: alice ? 'primary' : bob ? 'secondary' : 'tertiary', stacked: false });
      }
      const collides = (a, b) => a.x < b.x + b.w + gap && b.x < a.x + a.w + gap &&
        a.y < b.y + rectHeight + gap && b.y < a.y + rectHeight + gap;
      const stacks = rects.map(r => [r]);
      // A moved stack can meet another label. Merge and recheck until no pair
      // collides; every merge removes one stack, so four labels need at most three.
      for (;;) {
        let merged = false;
        for (let i = 0; i < stacks.length && !merged; i++) for (let j = i + 1; j < stacks.length; j++) {
          if (!stacks[i].some(a => stacks[j].some(b => collides(a, b)))) continue;
          const stack = [...stacks[i], ...stacks[j]].sort((a, b) => a.preferredY - b.preferredY);
          const span = stack.length * rectHeight + (stack.length - 1) * gap;
          const meanY = stack.reduce((sum, r) => sum + r.preferredY, 0) / stack.length;
          let top = clamp(meanY - (span - rectHeight) / 2, inset, height - inset - span);
          // At a narrow edge the labels sit beside, rather than beyond, the tips.
          // Keep the whole stack above or below those tips when space permits.
          const tipYs = stack.filter(r => stack.some(s => {
            const x = (r.u[0] + xHalf) * ppu;
            return x >= s.x - gap && x <= s.x + s.w + gap;
          })).map(r => (DIRECTION_RANGE - r.u[1]) * ppu);
          if (tipYs.length) {
            const above = Math.min(...tipYs) - gap - span, below = Math.max(...tipYs) + gap;
            const choices = [Math.min(top, above), Math.max(top, below)]
              .filter(y => y >= inset && y + span <= height - inset);
            if (choices.length) top = choices.sort((a, b) => Math.abs(a - top) - Math.abs(b - top))[0];
          }
          stack.forEach((r, k) => { r.y = top + k * (rectHeight + gap); r.stacked = true; });
          stacks[i] = stack;
          stacks.splice(j, 1);
          merged = true;
          break;
        }
        if (!merged) break;
      }
      const labels = [], leaders = [];
      for (const stack of stacks) if (stack.length > 1) {
        const right = stack.reduce((sum, r) => sum + r.u[0], 0) >= 0;
        const trunk = right ? Math.min(...stack.map(r => r.x)) - gap : Math.max(...stack.map(r => r.x + r.w)) + gap;
        for (const r of stack) r.leader = { trunk, edge: right ? r.x : r.x + r.w };
      }
      for (const r of rects) {
        labels.push({ type: 'label', text: r.text, role: r.role,
          x: (r.x - 5) / ppu - xHalf,
          y: DIRECTION_RANGE - (r.y + TEXT_PX - 15) / ppu });
        if (r.stacked) {
          const tipX = (r.u[0] + xHalf) * ppu, tipY = (DIRECTION_RANGE - r.u[1]) * ppu;
          const y = r.y + rectHeight / 2;
          const pixels = [[tipX, tipY], [r.leader.trunk, tipY], [r.leader.trunk, y], [r.leader.edge, y]];
          leaders.push([NaN, NaN], ...pixels.map(([x, y]) => [x / ppu - xHalf, DIRECTION_RANGE - y / ppu]));
        }
      }
      return { labels, leaders };
    }

    function drawUpper(p, result) {
      const d = result.directions;
      const circle = Array.from({ length: 361 }, (_, i) => [Math.cos(i * Math.PI / 180), Math.sin(i * Math.PI / 180)]);
      const opts = upperOptions(p.model);
      const { labels, leaders } = tipLabels(result, upperScale(opts));
      upper.update([
        // Neutral leaders share the circle's line style and series, preserving the legend.
        { id: 'unit-circle', label: 'unit circle', role: 'tertiary', kind: 'line', width: 1, dash: '2 4', points: [...circle, ...leaders] },
        { id: 'alice', label: 'Alice: eA,1 and eA,2 (solid)', role: 'primary', kind: 'arrows', width: 2.5,
          points: [[0, 0, d.a1[0], d.a1[1]], [0, 0, d.a2[0], d.a2[1]]] },
        { id: 'bob', label: 'Bob: eB,1 and eB,2 (dashed)', role: 'secondary', kind: 'arrows', width: 2.5, dash: '6 4',
          points: [[0, 0, d.b1[0], d.b1[1]], [0, 0, d.b2[0], d.b2[1]]] }
      ], labels);
      // Dim the directions when predetermined values ignore them; the element
      // survives SDK redraws, so the style persists across resizes.
      upper.svg.style.opacity = p.model === 'singlet' ? '' : '0.4';
    }

    function drawLower(p, result) {
      const lines = [
        { id: 'bound', label: '±2, bound for predetermined values', role: 'bound', kind: 'line', width: 1.5,
          points: horizontalPair(2, 360) },
        { id: 'text-value', label: '±2√2 ≈ ±2.828, value at the text\'s settings', role: 'reference', kind: 'line',
          width: 1.5, dash: '6 4', points: horizontalPair(2 * ROOT2, 360) }
      ];
      if (p.model === 'singlet') {
        const name = ANGLE_NAMES[result.sweep.parameter], x = result.sweep.current;
        const text = name + ' = ' + String(Number(x.toFixed(3))) + '°';
        // Keep the value label inside the plot: SDK label text starts 5 px right
        // of its anchor, so near the right edge the anchor moves left of the line.
        const box = String(lower.svg.getAttribute('viewBox') || '').split(/\s+/).map(Number);
        const plotWidth = StudyLab.plotLayout(Number.isFinite(box[2]) && box[2] > 0 ? box[2] : 600,
          lowerOptions(p.model, p.sweep)).plotWidth;
        const perDegree = plotWidth / 360, w = text.length * CHAR_PX;
        const labelX = x + (5 + w) / perDegree > 360 ? x - (w + 12) / perDegree : x;
        // The reference lines go first so that the curve is drawn on top of them.
        lower.update([
          ...lines,
          { id: 'average-c', label: '⟨C⟩ in the singlet as ' + name + ' sweeps', role: 'primary', kind: 'line',
            width: 2.5, points: result.plotted },
          { id: 'current', label: 'current ' + name, role: 'accent', kind: 'scatter', width: 3,
            points: [[x, result.sweep.valueAtCurrent]] }
        ], [
          { type: 'vline', x, role: 'accent' },
          { type: 'label', x: labelX, y: 2.6, text, role: 'accent' }
        ]);
      } else {
        // C always lies on a line at +2 or -2, so it is drawn last and wider.
        lower.update([
          ...lines,
          { id: 'definite-c', label: 'C for these predetermined values (the same at every angle)', role: 'primary',
            kind: 'line', width: 3.5, points: result.plotted }
        ]);
      }
    }

    function note(p, result) {
      if (p.model === 'definite') {
        return 'Predetermined values ignore the four directions, so the arrows are dimmed and the lower curve is flat. ' +
          'One of $a_1+a_2$ and $a_2-a_1$ is $0$ and the other is $\\pm2$, so $C=(a_1+a_2)b_1+(a_2-a_1)b_2$ is ' +
          (result.definite.C > 0 ? '$+2$' : '$-2$') + ' here, on a line of the bound.';
      }
      if (result.status === 'outside') return '$\\langle C\\rangle$ lies outside the interval from $-2$ to $2$.';
      if (result.status === 'edge') return '$\\langle C\\rangle$ lies on the edge of the interval from $-2$ to $2$ (to three decimals).';
      return '$\\langle C\\rangle$ lies inside the interval from $-2$ to $2$.';
    }

    function draw() {
      if (destroyed) return;
      const p = ctx.state.all();
      const result = ctx.model.compute(p);
      ensurePlots(p);
      drawUpper(p, result);
      drawLower(p, result);
      ctx.readouts(layout.readouts, ctx.model.readouts(result));
      ctx.notes(layout.notes, note(p, result));
    }

    const unsubscribe = ctx.state.onChange(draw);
    draw();
    return {
      destroy() {
        destroyed = true;
        unsubscribe();
        if (upper) upper.destroy();
        if (lower) lower.destroy();
        upperBox.remove();
        lowerBox.remove();
      }
    };
  });
})();

}).call(window);
