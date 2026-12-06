/* qfdt-spectra: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['qfdt-spectra'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // The quantum fluctuation-dissipation theorem as a product. A dissipation r(u)=d(u)/u, set by the system, times a
  // thermal energy eps(u), set by the temperature alone, gives the ordered noise s(u)=2 r(u) eps(u). Everything is in
  // the module's normalized units: u is frequency over the reference frequency, tau the thermal energy over hbar
  // times that frequency, and densities are in the reference spectral unit of the chosen system.
  //   oscillator: r(u)=g/D(u), D(u)=(1-u^2)^2+g^2u^2, d(u)=m w_m^2 Im chi_xx
  //   rc:         r(u)=1/(1+u^2),                       d(u)=C Im chi_VV, u=omega RC
  //   eps(u)=u/(1-exp(-u/tau)), eps(0)=tau; at tau=0, eps(u)=u for u>0 and 0 otherwise.

  const U_MAX = 3;
  const ENERGY_FRAME = Object.freeze([0, 8.5]);
  const SYSTEMS = Object.freeze(['oscillator', 'rc']);
  const defaults = Object.freeze({ system: 'oscillator', tau: 0.5, g: 0.1, u: 1 });
  const limits = Object.freeze({ tau: [0, 5], g: [0.01, 0.3], u: [0.05, 3] });

  function format(value) {
    if (typeof value === 'string') return value;
    if (!Number.isFinite(value)) throw new RangeError('A readout must be finite.');
    if (value === 0) return '0';
    const a = Math.abs(value);
    if (a < 1e-3 || a >= 1e5) {
      const [mantissa, exponent] = value.toExponential(4).split('e');
      return '$' + mantissa + '\\times10^{' + Number(exponent) + '}$';
    }
    return String(Number(value.toPrecision(5))).replace(/-/g, '−');
  }

  function validate(raw = {}) {
    if (!raw || typeof raw !== 'object' || Array.isArray(raw)) throw new TypeError('Lab settings must be an object.');
    const p = { ...defaults, ...raw };
    if (!SYSTEMS.includes(p.system)) throw new RangeError('The dissipation model must be oscillator or rc.');
    for (const name of Object.keys(limits)) {
      const [lo, hi] = limits[name];
      if (typeof p[name] !== 'number' || !Number.isFinite(p[name]) || p[name] < lo || p[name] > hi) {
        throw new RangeError(name + ' must be a finite number from ' + lo + ' to ' + hi + '.');
      }
    }
    return Object.freeze({ system: p.system, tau: p.tau === 0 ? 0 : p.tau, g: p.g, u: p.u });
  }

  // The dissipation of the chosen system: r(u)=d(u)/u, even and positive.
  function dissipation(u, p) {
    if (p.system === 'rc') return 1 / (1 + u * u);
    const D = (1 - u * u) ** 2 + p.g * p.g * u * u;
    return p.g / D;
  }

  // The ordered thermal energy eps(u)=u/(1-exp(-u/tau)) in units of hbar times the reference frequency.
  // For u>0 it is u[n(u)+1]; for u<0 it is |u| n(|u|); eps(0)=tau. Each sign uses expm1 of a nonnegative argument.
  function energy(u, tau) {
    if (tau === 0) return u > 0 ? u : 0;
    if (u === 0) return tau;
    const v = Math.abs(u), x = v / tau;
    if (u > 0) return v / -Math.expm1(-x);
    return x < 700 ? v / Math.expm1(x) : Math.exp(Math.log(v) - x);
  }

  // Thermal occupation n(u)=1/(exp(u/tau)-1) for u>0.
  function occupation(u, tau) {
    if (tau === 0) return 0;
    const x = u / tau;
    return x < 700 ? 1 / Math.expm1(x) : Math.exp(-x);
  }

  // Every quantity the lab draws at one frequency.
  function point(u, p) {
    const r = dissipation(u, p), up = energy(u, p.tau), down = energy(-u, p.tau);
    const s = 2 * r * up, mirror = 2 * r * down;
    return {
      u, r, d: u * r,
      energy: up, energyMirror: down, energySymmetric: (up + down) / 2,
      ordered: s, mirror, symmetric: (s + mirror) / 2, half: (s - mirror) / 2,
      classical: 2 * p.tau * r, vacuum: u > 0 ? u : 0
    };
  }

  // Drawing frequencies: 601 even steps on [-3, 3], and for the oscillator 401 more within ten linewidths of each peak.
  function grid(p) {
    const set = new Set();
    for (let j = 0; j <= 600; j++) set.add(Number((-U_MAX + j / 100).toFixed(12)));
    if (p.system === 'oscillator') {
      for (const sign of [-1, 1]) for (let j = -200; j <= 200; j++) {
        const u = sign + p.g * j / 20;
        if (u >= -U_MAX && u <= U_MAX) set.add(u);
      }
    }
    set.add(0);
    return Array.from(set).sort((a, b) => a - b);
  }

  function frame(lo, hi) {
    if (!(hi > lo)) return [lo, lo + 1];
    return [lo, hi];
  }

  function compute(raw, frequencies) {
    const p = validate(raw), us = frequencies || grid(p), rows = us.map(u => point(u, p));
    const col = key => rows.map(row => [row.u, row[key]]);
    let rMax = 0, sMax = 0, sMin = 0;
    for (const row of rows) {
      rMax = Math.max(rMax, row.r);
      sMax = Math.max(sMax, row.ordered, row.symmetric, row.classical);
      sMin = Math.min(sMin, row.half);
    }
    const probe = point(p.u, p), minusProbe = point(-p.u, p);
    const ratio = p.tau === 0 ? 0 : Math.exp(-p.u / p.tau);
    const n = occupation(p.u, p.tau);
    const readouts = [
      { id: 'positive', label: 'Ordered $s(+u)$', value: probe.ordered },
      { id: 'negative', label: 'Ordered $s(-u)$', value: probe.mirror },
      { id: 'ratio', label: 'Ratio $s(-u)/s(+u)$', value: ratio },
      { id: 'occupation', label: 'Occupation $n(u)$', value: n },
      { id: 'half', label: 'Half difference $\\tfrac12[s(u)-s(-u)]$', value: probe.half },
      { id: 'response', label: 'Response $d(u)$', value: probe.d },
      { id: 'symmetric', label: 'Symmetric $\\bar s(u)$', value: probe.symmetric },
      { id: 'classical', label: 'Classical $s_{\\mathrm{cl}}(u)$', value: probe.classical }
    ];
    return {
      params: p, count: rows.length, probe, minusProbe, ratio, occupation: n,
      series: {
        dissipation: col('r'),
        energy: col('energy'), energySymmetric: col('energySymmetric'), vacuum: col('vacuum'),
        classicalEnergy: [[-U_MAX, p.tau], [U_MAX, p.tau]],
        ordered: col('ordered'), symmetric: col('symmetric'), half: col('half'), classical: col('classical')
      },
      frames: {
        dissipation: frame(0, 1.08 * rMax),
        energy: ENERGY_FRAME.slice(),
        spectra: frame(sMin < 0 ? 1.08 * sMin : 0, 1.08 * sMax)
      },
      readouts
    };
  }

  return { defaults, limits, U_MAX, ENERGY_FRAME, SYSTEMS, validate, dissipation, energy, occupation, point, grid, compute, format };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // Three SDK plots stacked in the order of the theorem: the dissipation r(u) that the system sets, the thermal
  // energy eps(u) that the temperature sets, and the noise spectra s(u)=2 r(u) eps(u) with their symmetric part, half
  // difference and classical limit. One quantity keeps one style everywhere: ordered solid, symmetric dashed (6 4),
  // classical dash-dot (8 3 2 3), half difference dotted (2 3), zero temperature long dashes (12 5). Every legend
  // entry carries a sample of its line, so color never carries meaning alone, and print keeps the dashes. The probe
  // frequency is marked at +u and -u in every plot. Above the plots a sketch shows the system being solved (spring, mass
  // and dashpot, or a resistor shunted by a capacitor), its dissipative element shaded by the thermal scale, and the two
  // energy flows at the probe: absorption, weight n+1, drawn with a fixed width, and emission, weight n, whose width is that times
  // n/(n+1)=exp(-u/tau) and which is not drawn at tau=0. The model recomputes everything on each change (about 1 ms).

  const MINUS = '−';
  const SVG_NS = 'http://www.w3.org/2000/svg';
  const STYLE = Object.freeze({
    ordered: { role: 'primary', width: 2.5 },
    symmetric: { role: 'secondary', width: 2, dash: '6 4' },
    classical: { role: 'reference', width: 1.75, dash: '8 3 2 3' },
    half: { role: 'tertiary', width: 2.25, dash: '2 3' },
    vacuum: { role: 'bound', width: 1.5, dash: '12 5' }
  });

  // The sketch: plain SVG in user units, scaled to the column (at most 430 px wide), text 14.5 units.
  const SKETCH_W = 360, SKETCH_H = 128, ARROW = 11;
  function svgEl(doc, tag, attrs, parent) {
    const e = doc.createElementNS(SVG_NS, tag);
    for (const k in attrs) e.setAttribute(k, String(attrs[k]));
    if (parent) parent.appendChild(e);
    return e;
  }
  function zigzag(x0, y0, x1, y1, teeth, amp) {
    // a straight lead, then 2*teeth half-waves of amplitude amp across the middle, then a straight lead
    const dx = x1 - x0, dy = y1 - y0, len = Math.hypot(dx, dy), ux = dx / len, uy = dy / len, nx = -uy, ny = ux;
    const lead = len * 0.14, step = (len - 2 * lead) / (2 * teeth);
    let d = `M${x0} ${y0}L${x0 + ux * lead} ${y0 + uy * lead}`;
    for (let i = 1; i <= 2 * teeth; i++) {
      const t = lead + step * (i - 0.5), side = i % 2 ? 1 : -1;
      d += `L${(x0 + ux * t + nx * amp * side).toFixed(2)} ${(y0 + uy * t + ny * amp * side).toFixed(2)}`;
    }
    return d + `L${x0 + ux * (len - lead)} ${y0 + uy * (len - lead)}L${x1} ${y1}`;
  }
  function arrowPath(xTail, xTip, y, width) {
    // a filled horizontal arrow; the shaft is width thick and the head is a fixed size
    const dir = Math.sign(xTip - xTail), head = 11, h = Math.max(width, 0.01) / 2, hw = Math.max(h + 4.5, 7);
    const xb = xTip - dir * head;
    return `M${xTail} ${y - h}L${xb} ${y - h}L${xb} ${y - hw}L${xTip} ${y}L${xb} ${y + hw}L${xb} ${y + h}L${xTail} ${y + h}Z`;
  }
  function buildSketch(parent, tauMax) {
    const doc = parent.ownerDocument || document;
    const fig = doc.createElement('figure');
    fig.className = 'qfdt-sketch';
    Object.assign(fig.style, { margin: '6px 0 2px', maxWidth: '430px' });
    const cap = doc.createElement('figcaption');
    cap.className = 'plot-title';
    cap.textContent = 'The system, its bath and the two energy flows at the probe';
    fig.appendChild(cap);
    const svg = svgEl(doc, 'svg', { viewBox: `0 0 ${SKETCH_W} ${SKETCH_H}`, role: 'img', focusable: 'false' }, fig);
    Object.assign(svg.style, { width: '100%', height: 'auto', display: 'block' });
    const ink = { stroke: 'var(--text)', 'stroke-width': 2, fill: 'none', 'stroke-linecap': 'round', 'stroke-linejoin': 'round' };
    const stroke = (g, d, extra) => svgEl(doc, 'path', Object.assign({}, ink, { d }, extra || {}), g);
    const label = (g, x, y, text, italic) => {
      const t = svgEl(doc, 'text', { x, y, 'text-anchor': 'middle', fill: 'var(--text)', 'font-size': 14.5 }, g);
      if (italic) t.setAttribute('font-style', 'italic');
      t.style.fontFamily = italic ? 'var(--serif)' : 'var(--sans)';
      t.textContent = text;
      return t;
    };
    const desc = svgEl(doc, 'title', {}, svg);
    // the oscillator: wall, spring, mass and a dashpot, the dashpot being the bath
    const osc = svgEl(doc, 'g', { 'data-system': 'oscillator' }, svg);
    stroke(osc, 'M16 18V100');
    for (let y = 22; y <= 92; y += 10) stroke(osc, `M16 ${y}L9 ${y + 7}`, { stroke: 'var(--muted)', 'stroke-width': 1.2 });
    stroke(osc, zigzag(16, 38, 104, 38, 5, 7));
    stroke(osc, 'M16 80H38');
    const oscShade = svgEl(doc, 'rect', { x: 38, y: 69, width: 30, height: 22, fill: 'var(--plot-warning)', stroke: 'none' }, osc);
    stroke(osc, 'M68 69H38V91H68');
    stroke(osc, 'M58 72V88M58 80H104');
    svgEl(doc, 'rect', Object.assign({}, ink, { x: 104, y: 24, width: 44, height: 70, rx: 3, fill: 'var(--panel)' }), osc);
    label(osc, 126, 64, 'm', true);
    label(osc, 82, 120, 'damped oscillator');
    // the port: two terminals and a resistor, the bath, shunted by a capacitor
    const rc = svgEl(doc, 'g', { 'data-system': 'rc' }, svg);
    const rcShade = svgEl(doc, 'rect', { x: 68, y: 40, width: 24, height: 40, rx: 4, fill: 'var(--plot-warning)', stroke: 'none' }, rc);
    for (const y of [30, 90]) {
      stroke(rc, `M24 ${y}H138`);
      svgEl(doc, 'circle', { cx: 20, cy: y, r: 4, fill: 'var(--panel)', stroke: 'var(--text)', 'stroke-width': 2 }, rc);
    }
    stroke(rc, zigzag(80, 30, 80, 90, 4, 7));
    stroke(rc, 'M138 30V55M138 65V90M124 55H152M124 65H152');
    label(rc, 103, 66, 'R', true);
    label(rc, 165, 66, 'C', true);
    label(rc, 86, 120, 'resistor and capacitor');
    // the probe: a two-level detector at the probe frequency
    stroke(svg, 'M306 34H350M306 92H350');
    stroke(svg, 'M328 40V86', { stroke: 'var(--muted)', 'stroke-width': 1.5, 'stroke-dasharray': '3 3' });
    label(svg, 328, 120, 'probe');
    // the two energy flows: absorbed by the system (pointing left) and emitted by it (pointing right, dashed edge)
    svgEl(doc, 'path', { d: arrowPath(298, 186, 46, ARROW), fill: 'var(--plot-primary)', stroke: 'none' }, svg);
    const emit = svgEl(doc, 'path', { fill: 'var(--plot-secondary)', 'fill-opacity': 0.85, stroke: 'var(--plot-secondary)',
      'stroke-width': 1.25, 'stroke-dasharray': '4 3' }, svg);
    label(svg, 242, 26, 'absorbed: n+1');
    label(svg, 242, 116, 'emitted: n');
    parent.appendChild(fig);
    return {
      root: fig,
      update(system, tau, ratio) {
        const isOsc = system !== 'rc';
        osc.style.display = isOsc ? '' : 'none';
        rc.style.display = isOsc ? 'none' : '';
        // the dissipative element runs from pale at tau=0 to strong at the largest thermal scale
        const shade = (0.12 + 0.7 * Math.sqrt(Math.min(Math.max(tau, 0) / tauMax, 1))).toFixed(3);
        oscShade.setAttribute('fill-opacity', shade);
        rcShade.setAttribute('fill-opacity', shade);
        emit.setAttribute('d', arrowPath(186, 298, 90, ARROW * Math.min(Math.max(ratio, 0), 1)));
        emit.style.display = ratio > 0 ? '' : 'none';
        desc.textContent = (isOsc ? 'A damped oscillator' : 'A resistor shunted by a capacitor') +
          ', its dissipative element shaded by the temperature, and the energy flows at the probe: ' +
          (ratio > 0 ? 'absorption, and emission thinner by the factor exp(-u/tau).' : 'absorption only, since nothing is emitted at zero temperature.');
      }
    };
  }

  StudyLab.register('qfdt-spectra', function mount(root, ctx) {
    const model = ctx.model, doc = root.ownerDocument || document;
    const make = (tag, parent, className, text) => {
      const e = doc.createElement(tag);
      if (className) e.className = className;
      if (text !== undefined) e.textContent = text;
      if (parent) parent.appendChild(e);
      return e;
    };
    const layout = ctx.layout(root);
    ctx.controls.fromCard(layout.controls);

    const x = { label: 'Frequency u', domain: [-model.U_MAX, model.U_MAX] };
    const opts = {
      dissipation: { title: 'Dissipation, set by the system', x, y: { label: 'r(u) = d(u)/u', domain: [0, 1] } },
      energy: { title: 'Thermal energy, set by the temperature', x, y: { label: 'energy ε(u)', domain: model.ENERGY_FRAME.slice() } },
      spectra: { title: 'Noise spectra, their product', x, y: { label: 'density s(u)', domain: [0, 1] } }
    };
    const sketch = buildSketch(layout.plots, model.limits.tau[1]);
    const plots = {};
    for (const key of ['dissipation', 'energy', 'spectra']) plots[key] = ctx.plot(layout.plots, opts[key]);
    const figureOf = plot => (plot.svg && plot.svg.parentElement) || null;

    // The legend under a plot, each entry with a sample of its line
    function legend(plot, series) {
      const figure = figureOf(plot), box = figure && figure.querySelector && figure.querySelector('.plot-legend');
      if (!box) return;
      box.replaceChildren();
      for (const s of series) {
        if (!s.label) continue;
        const item = make('span', box, 'legend-item'), svg = doc.createElementNS(SVG_NS, 'svg');
        svg.setAttribute('viewBox', '0 0 30 10'); svg.setAttribute('aria-hidden', 'true'); svg.setAttribute('focusable', 'false');
        Object.assign(svg.style, { width: '30px', height: '10px', minWidth: '30px', flex: '0 0 30px' });
        const line = doc.createElementNS(SVG_NS, 'path');
        line.setAttribute('d', 'M 0 5 H 30'); line.setAttribute('fill', 'none'); line.setAttribute('stroke', 'var(--plot-' + s.role + ')');
        line.setAttribute('stroke-width', String(s.width || 2)); if (s.dash) line.setAttribute('stroke-dasharray', s.dash);
        svg.appendChild(line);
        item.appendChild(svg);
        make('span', item, '', s.label);
      }
    }
    // Tick numerals and annotation labels with a true minus sign
    function minus(plot) {
      if (!plot.svg || !plot.svg.querySelectorAll) return;
      for (const t of plot.svg.querySelectorAll('text')) if (t.textContent.includes('-')) t.textContent = t.textContent.replace(/-/g, MINUS);
    }
    const observers = [];
    if (typeof MutationObserver === 'function') {
      for (const key of Object.keys(plots)) {
        if (!plots[key].svg) continue;
        const watch = new MutationObserver(() => minus(plots[key]));
        watch.observe(plots[key].svg, { childList: true });
        observers.push(watch);
      }
    }
    const line = (id, label, points, style) => ({ id, label, kind: 'line', points, ...style });
    function probeLines(u) {
      return [{ type: 'vline', x: u, role: 'accent', label: '+u' }, { type: 'vline', x: -u, role: 'accent', label: '-u' }];
    }
    function show(key, series, annotations) {
      plots[key].update(series, annotations);
      legend(plots[key], series);
      minus(plots[key]);
    }

    let destroyed = false, last = null;
    function draw() {
      if (destroyed) return;
      const r = model.compute(ctx.state.all()), S = r.series, u = r.params.u;
      last = r;
      sketch.update(r.params.system, r.params.tau, r.ratio);
      opts.dissipation.y.domain = r.frames.dissipation;
      opts.spectra.y.domain = r.frames.spectra;
      show('dissipation', [line('r', 'dissipation r(u)', S.dissipation, STYLE.ordered)], probeLines(u));
      show('energy', [
        line('energy', 'ordered ε(u)', S.energy, STYLE.ordered),
        line('energy-symmetric', 'symmetric ε̄(u)', S.energySymmetric, STYLE.symmetric),
        line('energy-classical', 'classical τ', S.classicalEnergy, STYLE.classical),
        line('energy-vacuum', 'zero temperature', S.vacuum, STYLE.vacuum)
      ], probeLines(u));
      show('spectra', [
        line('ordered', 'ordered s(u)', S.ordered, STYLE.ordered),
        line('symmetric', 'symmetric s̄(u)', S.symmetric, STYLE.symmetric),
        line('half', 'half difference', S.half, STYLE.half),
        line('classical', 'classical s_cl(u)', S.classical, STYLE.classical)
      ], [
        ...probeLines(u),
        { type: 'point', x: u, y: r.probe.ordered, role: 'accent' },
        { type: 'point', x: -u, y: r.probe.mirror, role: 'accent' }
      ]);
      // The labels carry math, so they are rendered once; later draws replace only the value text. Re-rendering math
      // inside the lab on every draw would make the page refit every equation (about 0.2 s per frame at 360 px).
      const values = r.readouts.map(item => plainValue(model.format(item.value)));
      let cells = [...layout.readouts.querySelectorAll('.readout strong')];
      if (cells.length !== values.length) {
        ctx.readouts(layout.readouts, r.readouts.map(item => ({ label: item.label, value: '0' })));
        // Element ids m42-ro-positive, -negative, -symmetric, -response, -ratio and -classical keep their meaning.
        layout.readouts.querySelectorAll('.readout').forEach((e, i) => { e.id = 'm42-ro-' + r.readouts[i].id; });
        cells = [...layout.readouts.querySelectorAll('.readout strong')];
      }
      cells.forEach((cell, i) => { if (cell.innerHTML !== values[i]) cell.innerHTML = values[i]; });
    }
    // `$m\times10^{e}$` from model.format becomes m×10<sup>e</sup>, which needs no math renderer.
    function plainValue(text) {
      const m = /^\$(.+?)\\times10\^\{(.+?)\}\$$/.exec(text);
      return m ? m[1] + '×10<sup>' + m[2].replace('-', '−') + '</sup>' : text;
    }
    const unsubscribe = ctx.state.onChange(draw);
    draw();
    return {
      destroy() { destroyed = true; unsubscribe(); observers.forEach(o => o.disconnect()); last = null; },
      plots, get last() { return last; }
    };
  });
})();

}).call(window);
