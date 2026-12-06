/* line-vacuum-noise: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['line-vacuum-noise'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';
  const h = 6.62607015e-34;
  const kB = 1.380649e-23;
  const hbar = h / (2 * Math.PI);
  const Z0 = 50;
  const V_LINE = 2e8;
  const SPECTRUM_POINTS = 601;
  const POSITION_POINTS = 601;
  const TEMPERATURE_POINTS = 401;
  const DEFAULTS = Object.freeze({
    'line-temperature': 0.010, 'load-temperature': 0.010,
    'reflection-magnitude': 0.50, 'reflection-phase': 30,
    distance: 0.100, 'center-frequency': 6.0, bandwidth: 2.0
  });
  const RANGES = Object.freeze({
    'line-temperature': [0.001, 300], 'load-temperature': [0.001, 300],
    'reflection-magnitude': [0, 1], 'reflection-phase': [-180, 180],
    distance: [0, 2], 'center-frequency': [1, 12], bandwidth: [0.1, 10]
  });
  const FRAMES = Object.freeze({
    spectrum: { x: [-3, 3], y: [-30, -17] },
    position: { x: [0, 2], y: [-30, -17] },
    temperature: { x: [-3, Math.log10(300)], y: [-1, 4] }
  });
  const TEMPERATURE_GRID = Object.freeze([
    ...Array.from({ length: 548 }, (_, j) => 10 ** (-3 + j / 100)), 300
  ]);

  function params(input = {}) {
    if (!input || typeof input !== 'object' || Array.isArray(input)) throw new TypeError('Expected controls');
    const p = { ...DEFAULTS };
    for (const [key, value] of Object.entries(input)) {
      if (!Object.hasOwn(p, key)) throw new RangeError('Unknown control: ' + key);
      if (typeof value !== 'number' || !Number.isFinite(value)) throw new TypeError('Control must be finite');
      if (value < RANGES[key][0] || value > RANGES[key][1]) throw new RangeError('Control outside range: ' + key);
      p[key] = value;
    }
    return p;
  }
  function occupation(f, T) {
    if (T === 0) return 0;
    const x = h * Math.abs(f) / (kB * T);
    if (x === 0) return Infinity;
    // The exponential form preserves representable cold populations beyond expm1 overflow.
    if (x > 700) return Math.exp(-x) / (1 - Math.exp(-x));
    return 1 / Math.expm1(x);
  }
  function thermalEnergy(f, T) {
    const E = h * Math.abs(f);
    if (T === 0) return 0;
    if (E === 0) return kB * T;
    const x = E / (kB * T);
    if (x < 1e-3) {
      const x2 = x * x;
      return kB * T * (1 - x / 2 + x2 / 12 - x2 * x2 / 720 + x2 * x2 * x2 / 30240);
    }
    return E * occupation(f, T);
  }
  function energyGap(f, T) {
    const E = h * Math.abs(f);
    if (E === 0) return 0;
    if (T === 0) return E / 2;
    const x = E / (kB * T), x2 = x * x;
    if (x < 0.1) return E * x * (1 / 12 - x2 / 720 + x2 * x2 / 30240 - x2 * x2 * x2 / 1209600);
    return E * (occupation(f, T) + 0.5 - 1 / x);
  }
  // Reduce in turns before evaluating sin near a destructive node. Only an exact half
  // turn is a node; there is no density or phase tolerance that erases a positive value.
  function geometry(r, thetaDegrees, wavelengths, frequencyRatio = 1) {
    const turns = thetaDegrees / 360 + 2 * Math.abs(frequencyRatio) * wavelengths;
    const u = turns - Math.round(turns);
    const nodeOffset = 0.5 - Math.abs(u);
    const c = nodeOffset === 0 ? 0 : Math.sin(Math.PI * nodeOffset);
    return { G: (1 - r) ** 2 + 4 * r * c * c, A: (1 - r) * (1 + r) };
  }
  function oneWave(f, T) {
    if (f === 0) return kB * T * Z0 / 2;
    return Z0 / 2 * (thermalEnergy(f, T) + (f > 0 ? h * f : 0));
  }
  function density(f, p, ratio, wavelengths = p.distance) {
    const { G, A } = geometry(p['reflection-magnitude'], p['reflection-phase'], wavelengths, ratio);
    const lineT = p['line-temperature'], loadT = p['load-temperature'];
    const quantum = G * oneWave(f, lineT) + A * oneWave(f, loadT);
    const classical = kB * Z0 / 2 * (G * lineT + A * loadT);
    const vacuum = f > 0 ? (G + A) * h * f * Z0 / 2 : 0;
    const physicalZero = G + A === 0 || (f <= 0 && (G === 0 || lineT === 0) && (A === 0 || loadT === 0));
    return { quantum, classical, vacuum, G, A, underflow: quantum === 0 && !physicalZero };
  }
  function band(p, lineT = p['line-temperature'], loadT = p['load-temperature']) {
    const f = p['center-frequency'] * 1e9, B = p.bandwidth * 1e6;
    const { G, A } = geometry(p['reflection-magnitude'], p['reflection-phase'], p.distance);
    const classicalVariance = B * kB * Z0 * (G * lineT + A * loadT);
    const vacuumVariance = B * h * f * Z0 * (G + A) / 2;
    const quantumVariance = B * Z0 * (G * (thermalEnergy(f, lineT) + h * f / 2) + A * (thermalEnergy(f, loadT) + h * f / 2));
    return { quantum: Math.sqrt(quantumVariance) * 1e9, classical: Math.sqrt(classicalVariance) * 1e9,
      vacuum: Math.sqrt(vacuumVariance) * 1e9, quantumVariance, classicalVariance, vacuumVariance };
  }
  function format(value) {
    if (value === null) return 'undefined at a voltage node';
    if (!Number.isFinite(value)) throw new RangeError('Nonfinite readout');
    if (value === 0) return '0';
    if (value === 1) return '1';
    return (Math.abs(value) < 1e-3 || Math.abs(value) >= 1e5 ? value.toExponential(3) : value.toPrecision(4)).replace(/-/g, '−');
  }
  function compute(input = {}) {
    const p = params(input), f = p['center-frequency'] * 1e9;
    const wavelength = V_LINE / f, distance = p.distance * wavelength;
    const positive = density(f, p, 1), negative = density(-f, p, -1), rms = band(p);
    const ratio = positive.quantum === 0 ? null : negative.quantum / positive.quantum;
    const values = [positive.quantum, negative.quantum, ratio, rms.quantum, rms.classical, rms.vacuum, distance, occupation(f, p['line-temperature'])];
    const ids = ['positive', 'negative', 'balance', 'band-rms', 'classical-rms', 'vacuum-floor', 'distance', 'occupation'];
    const labels = ['S(+ω₀)', 'S(−ω₀)', 'Negative/positive density', 'Center-estimated band rms', 'Classical band rms', 'Vacuum band floor', 'Physical distance', 'Incoming line occupation'];
    const unitTex = ['\\mathrm{V^2/Hz}', '\\mathrm{V^2/Hz}', '', '\\mathrm{nV}', '\\mathrm{nV}', '\\mathrm{nV}', '\\mathrm m', ''];
    const readouts = values.map((value, i) => ({ id: 'm35-ln-' + ids[i], label: labels[i], value: format(value),
      raw: value, units_tex: unitTex[i], ...(i < 2 ? { tex: i === 0 ? 'S(+\\omega_0)' : 'S(-\\omega_0)' } : {}) }));
    const spectrum = Array.from({ length: SPECTRUM_POINTS }, (_, j) => {
      const x = -3 + 6 * j / (SPECTRUM_POINTS - 1);
      return { x, ...density(x * f, p, x) };
    });
    const position = Array.from({ length: POSITION_POINTS }, (_, j) => {
      const x = 2 * j / (POSITION_POINTS - 1);
      return { x, ...density(f, p, 1, x) };
    });
    const temperature = Array.from({ length: TEMPERATURE_POINTS }, (_, j) => {
      const x = j === TEMPERATURE_POINTS - 1 ? 300 : 10 ** (-3 + (Math.log10(300) + 3) * j / (TEMPERATURE_POINTS - 1));
      return { x, ...band(p, x, x) };
    });
    return { params: p, f, wavelength, distance, G: positive.G, A: positive.A, positive: positive.quantum,
      negative: negative.quantum, ratio, rms, occupation: values[7], readouts, spectrum, position, temperature,
      equilibrium: p['line-temperature'] === p['load-temperature'] };
  }
  // The view's normalization, added beside compute() and changing none of its outputs. Densities at the
  // carrier and along the line are divided by U = h f0 Z0/2 (= hbar omega0 Z0/2), the vacuum density of
  // one traveling wave at +omega0. Along the line the positive-frequency density splits into the line
  // share G(d)(n_line + 1) and the load share A(n_load + 1).
  function normalized(r) {
    const f = r.f, U = h * f * Z0 / 2, p = r.params;
    const lineUnit = oneWave(f, p['line-temperature']) / U, loadUnit = oneWave(f, p['load-temperature']) / U;
    const position = r.position.map(row => ({ x: row.x, line: row.G * lineUnit, load: row.A * loadUnit,
      total: row.quantum / U, classical: row.classical / U, vacuum: row.vacuum / U }));
    const spectrum = r.spectrum.map(row => ({ x: row.x, quantum: row.quantum / U, classical: row.classical / U, vacuum: row.vacuum / U }));
    return { unit: U, lineUnit, loadUnit, position, spectrum, positive: r.positive / U, negative: r.negative / U,
      halfEnergyTemperature: h * f / (2 * kB) };
  }
  return { h, kB, hbar, Z0, V_LINE, SPECTRUM_POINTS, POSITION_POINTS, TEMPERATURE_POINTS,
    DEFAULTS, RANGES, FRAMES, TEMPERATURE_GRID, params, occupation, thermalEnergy, energyGap, geometry, oneWave, density, band, format, compute, normalized };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // Three panels, each one SVG drawn at the measured width of its figure (never narrower than 300 px), one
  // SVG unit per CSS pixel, tick text 12 px, labels 13 px with 12 px scripts.
  //
  // position: a drawing of the line from d = 2 wavelengths on the left to its end at d = 0 on the right,
  //   the termination box with the current reflection amplitude and the load box with its temperature.
  //   Three arrows above the line: the incoming line field (solid), its reflected copy (dashed, length in
  //   proportion to |Gamma|) and the load field (dotted, length in proportion to sqrt(1 - |Gamma|^2)). The
  //   probe is a voltmeter on a stem at the current d. Under the drawing, on the same horizontal mapping,
  //   the density at +omega0 along the line divided by U = hbar omega0 Z0/2: the line share G(n_line + 1)
  //   and the load share A(n_load + 1) stacked as areas, the total (solid), the classical density
  //   (dashed) and the vacuum density G + A (dotted). The probe's stem continues as a vertical marker.
  // spectrum: the two-sided density at the probe divided by U for -3 <= omega/omega0 <= 3, linear from
  //   zero, with diamonds at +omega0 and -omega0.
  // temperature: the band rms against the common reservoir temperature, both axes logarithmic, with a
  //   marker where the classical rms meets the vacuum floor, T = h f0/(2 kB).
  //
  // Colors come from theme tokens only. Every pair of series also differs by dash or hatching, so the
  // print theme (black only) stays readable. Line series are <g class="plot-series"
  // data-series-kind="line"> groups whose paths have no fill.

  const FONT = 12;                  // px: ticks and legends
  const LABEL = 13;                 // px: titles and the labels of the drawing
  const SCRIPT = 12;                // px: a subscript or superscript, never smaller
  const SUB = 3, SUP = 5;           // px a subscript is lowered and a superscript raised
  const MINUS = '−';
  const SVG_NS = 'http://www.w3.org/2000/svg';
  const MIN_WIDTH = 300;
  const LEFT = 82, RIGHT = 16, LINE_RIGHT = 78, BOTTOM = 52;
  const SPECTRUM_TOP = 30, TEMPERATURE_TOP = 16;
  // Rows of the drawing (px from the top of the position panel)
  const ROW = Object.freeze({ lineText: 14, lineArrow: 26, reflText: 46, reflArrow: 58, loadText: 78, loadArrow: 90,
    gamma: 112, cable: 136, probe: 166, plotTop: 194 });
  const CABLE_HALF = 4, BOX_HALF = 17, TERM_W = 14, LOAD_GAP = 4, LOAD_W = 56, PROBE_R = 11, HEAD = 8;
  const SHADE = 0.2, HATCH_SHADE = 0.24, DIAMOND = 5.5, DOT = 4.5;
  const LOG_T = Object.freeze([-3, Math.log10(300)]), LOG_V = Object.freeze([-1, 4]);
  const T_LABELS = Object.freeze(['0.001', '0.01', '0.1', '1', '10', '100']);
  const V_LABELS = Object.freeze(['0.1', '1', '10', '100', '1000', '10^{4}']);
  const NICE = Object.freeze([[1, 0.2], [1.5, 0.5], [2, 0.5], [2.5, 0.5], [3, 1], [4, 1], [5, 1], [6, 2], [8, 2], [10, 2]]);

  const STYLE = Object.freeze({
    total: Object.freeze({ role: 'primary', dash: null, width: 2.25 }),
    quantum: Object.freeze({ role: 'primary', dash: null, width: 2.25 }),
    classical: Object.freeze({ role: 'reference', dash: '7 4', width: 1.75 }),
    vacuum: Object.freeze({ role: 'bound', dash: '1.5 3.5', width: 2.25, cap: 'round' })
  });
  const LEGENDS = Object.freeze({
    position: Object.freeze([['line field share', 'area', 'primary'], ['load field share', 'hatch', 'secondary'],
      ['quantum total', 'line', 'total'], ['classical', 'line', 'classical'], ['vacuum', 'line', 'vacuum']]),
    spectrum: Object.freeze([['quantum', 'line', 'quantum'], ['classical', 'line', 'classical'], ['vacuum', 'line', 'vacuum'],
      ['at ±*ω*_{0}', 'diamond', 'primary']]),
    temperature: Object.freeze([['quantum', 'line', 'quantum'], ['classical', 'line', 'classical'], ['vacuum floor', 'line', 'vacuum'],
      ['selected state', 'diamond', 'primary']])
  });
  const TITLES = Object.freeze({
    position: { x: 'distance from the end, *d*/*λ*_{0}', y: ['density at +*ω*_{0}', 'over *ħω*_{0}*Z*_{0}/2'] },
    spectrum: { x: 'frequency, *ω*/*ω*_{0}', y: ['density over *ħω*_{0}*Z*_{0}/2'] },
    temperature: { x: 'common reservoir temperature (K)', y: ['band rms (nV)'] }
  });
  const PANELS = Object.freeze(['position', 'spectrum', 'temperature']);

  const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
  const r2 = v => String(Math.round(v * 100) / 100 + 0);
  const color = role => (role === 'muted' ? 'var(--muted)' : role === 'text' ? 'var(--text)' : `var(--plot-${role})`);

  // Text: "Z_{0}" is Z with the subscript 0, "10^{4}" 10 with the superscript 4, "*d*" an italic d
  function runs(s) {
    const out = [], re = /([_^])\{([^}]*)\}|\*([^*]+)\*/g;
    let last = 0, m;
    while ((m = re.exec(s))) {
      if (m.index > last) out.push({ text: s.slice(last, m.index), shift: 0, italic: false });
      if (m[3] !== undefined) out.push({ text: m[3], shift: 0, italic: true });
      else out.push({ text: m[2], shift: m[1] === '_' ? SUB : -SUP, italic: false });
      last = re.lastIndex;
    }
    if (last < s.length) out.push({ text: s.slice(last), shift: 0, italic: false });
    return out;
  }
  function svgText(s, px) {
    let shift = 0, out = '';
    for (const r of runs(s)) {
      const dy = r.shift - shift;
      shift = r.shift;
      const attrs = (dy ? ` dy="${dy}"` : '') + (r.shift && px > SCRIPT ? ` font-size="${SCRIPT}"` : '') + (r.italic ? ' font-style="italic"' : '');
      out += attrs ? `<tspan${attrs}>${esc(r.text)}</tspan>` : esc(r.text);
    }
    return out;
  }
  function htmlText(s) {
    return runs(s).map(r => {
      const style = (r.shift ? `position:relative;top:${r.shift}px;font-size:${SCRIPT}px;` : '') + (r.italic ? 'font-style:italic;' : '');
      return style ? `<span style="${style}">${esc(r.text)}</span>` : esc(r.text);
    }).join('');
  }
  // Estimated advance of a text in a sans-serif face, with a 10 percent margin
  const ADVANCE = { ' ': 0.28, '.': 0.28, ',': 0.28, '|': 0.26, '(': 0.34, ')': 0.34, '−': 0.59, '-': 0.34, '/': 0.28, '=': 0.58,
    '+': 0.58, '±': 0.58, '°': 0.4, i: 0.23, l: 0.23, f: 0.29, t: 0.29, r: 0.34, j: 0.23, m: 0.84, w: 0.73, I: 0.28, M: 0.84,
    'Γ': 0.6, 'ω': 0.72, 'λ': 0.56, 'ħ': 0.58, 'K': 0.68, 'V': 0.68 };
  const advance = c => (Object.hasOwn(ADVANCE, c) ? ADVANCE[c] : /[0-9]/.test(c) ? 0.56 : /[A-Z]/.test(c) ? 0.72 : 0.56);
  function textWidth(s, px = LABEL) {
    let w = 0;
    for (const r of runs(s)) for (const c of r.text) w += advance(c) * (r.shift ? Math.min(px, SCRIPT) : px);
    return w * 1.1;
  }
  function label(s, x, y, anchor, id, { fill = 'var(--text)', px = LABEL, weight = '' } = {}) {
    return `<text x="${r2(x)}" y="${r2(y)}" text-anchor="${anchor}" fill="${fill}" stroke="none" style="font-size:${px}px${weight ? ';font-weight:' + weight : ''}" data-text="${id}">${svgText(s, px)}</text>`;
  }

  // Numbers: U+2212 for a negative sign, no padded zeros
  function tickText(v) {
    if (v === 0) return '0';
    const s = String(Number(Math.abs(v).toPrecision(12)));
    return v < 0 ? MINUS + s : s;
  }
  const trimmed = (v, digits) => tickText(Number(v.toFixed(digits)));
  function temperatureText(T) {
    const v = T < 1 ? T * 1000 : T, unit = T < 1 ? 'mK' : 'K';
    return String(Number(v.toPrecision(3))) + ' ' + unit;
  }
  function gammaText(magnitude, phase) {
    if (magnitude === 0) return 'Γ = 0';
    const m = magnitude === 1 ? '' : trimmed(magnitude, 2) + ' ';
    if (phase === 0) return 'Γ = ' + trimmed(magnitude, 2);
    return `Γ = ${m}e^{${phase < 0 ? MINUS : ''}i${trimmed(Math.abs(phase), 1)}°}`;
  }
  // A linear axis from zero: the smallest nice maximum at least 4 percent above the largest value
  function niceAxis(peak) {
    const target = Number.isFinite(peak) && peak > 0 ? peak * 1.04 : 1;
    const e = Math.floor(Math.log10(target)), scale = 10 ** e, m = target / scale;
    const [top, step] = NICE.find(([t]) => t >= m - 1e-12) || NICE[NICE.length - 1];
    const max = Number((top * scale).toPrecision(12)), s = step * scale, ticks = [];
    for (let k = 0; k * s <= max * (1 + 1e-9); k++) ticks.push(Number((k * s).toPrecision(12)));
    return { max, ticks };
  }

  function linePath(xs, ys, X, Y) {
    let d = '', pen = false;
    for (let i = 0; i < xs.length; i++) {
      const x = X(xs[i]), y = Y(ys[i]);
      if (!Number.isFinite(x) || !Number.isFinite(y)) { pen = false; continue; }
      d += (pen ? 'L' : 'M') + r2(x) + ' ' + r2(y);
      pen = true;
    }
    return d;
  }
  function areaPath(xs, lower, upper, X, Y) {
    let d = '';
    for (let i = 0; i < xs.length; i++) d += (i ? 'L' : 'M') + r2(X(xs[i])) + ' ' + r2(Y(upper[i]));
    for (let i = xs.length - 1; i >= 0; i--) d += 'L' + r2(X(xs[i])) + ' ' + r2(Y(lower[i]));
    return d + 'Z';
  }
  function lineSeries(id, style, d) {
    const dash = (style.dash ? ` stroke-dasharray="${style.dash}"` : '') + (style.cap ? ` stroke-linecap="${style.cap}"` : '');
    return `<g class="plot-series" data-series="${id}" data-series-kind="line" data-role="${style.role}" stroke="${color(style.role)}" stroke-width="${style.width}" fill="none"${dash}><path d="${d}" fill="none"/></g>`;
  }
  function areaSeries(id, role, d, hatch) {
    let s = `<g class="plot-series" data-series="${id}" data-series-kind="area" data-role="${role}" stroke="none"><path d="${d}" fill="${color(role)}" fill-opacity="${hatch ? HATCH_SHADE : SHADE}" stroke="none"/>`;
    if (hatch) s += `<path d="${d}" fill="url(#${hatch})" stroke="none"/>`;
    return s + '</g>';
  }
  const diamondPath = (x, y, s = DIAMOND) => `M${r2(x)} ${r2(y - s)}L${r2(x + s)} ${r2(y)}L${r2(x)} ${r2(y + s)}L${r2(x - s)} ${r2(y)}Z`;
  const dotPath = (x, y, r = DOT) => `M${r2(x - r)} ${r2(y)}A${r} ${r} 0 1 0 ${r2(x + r)} ${r2(y)}A${r} ${r} 0 1 0 ${r2(x - r)} ${r2(y)}Z`;
  function markers(id, d) {
    return `<g class="plot-series" data-series="${id}" data-series-kind="marker" data-role="primary" stroke="var(--panel)" stroke-width="1.25" fill="var(--plot-primary)"><path d="${d}"/></g>`;
  }

  // Axes: grid, ticks, frame and titles; a y title of two strings is set on two lines
  function axesMarkup(f, xTicks, yTicks, titles, grid = {}) {
    let s = '<g class="plot-axis">';
    for (const x of grid.x || xTicks.map(t => t[0])) s += `<path d="M${r2(x)} ${f.top}V${f.bottom}" class="plot-grid" fill="none"/>`;
    for (const y of grid.y || yTicks.map(t => t[0])) s += `<path d="M${f.left} ${r2(y)}H${f.right}" class="plot-grid" fill="none"/>`;
    for (const [x, text] of xTicks) s += `<text x="${r2(x)}" y="${f.bottom + 20}" text-anchor="middle" data-tick="x">${svgText(text, FONT)}</text>`;
    for (const [y, text] of yTicks) s += `<text x="${f.left - 6}" y="${r2(y + 4)}" text-anchor="end" data-tick="y">${svgText(text, FONT)}</text>`;
    s += `<path d="M${f.left} ${f.top}V${f.bottom}H${f.right}V${f.top}H${f.left}" fill="none"/>`;
    s += `<text x="${r2(f.left + f.fw / 2)}" y="${f.bottom + 42}" text-anchor="middle" style="font-size:${LABEL}px" data-axis="x">${svgText(titles.x, LABEL)}</text>`;
    const mid = (f.top + f.bottom) / 2, lines = titles.y.length === 2 && textWidth(titles.y.join(' ')) <= f.fh - 8 ? [titles.y.join(' ')] : titles.y;
    const xs = lines.length === 2 ? [12.5, 32] : [18];
    lines.forEach((line, i) => {
      s += `<text x="0" y="0" text-anchor="middle" style="font-size:${LABEL}px" data-axis="y" transform="translate(${xs[i]} ${r2(mid)}) rotate(-90)">${svgText(line, LABEL)}</text>`;
    });
    return s + '</g>';
  }
  const svgOpen = (f, id, alt) => `<svg xmlns="${SVG_NS}" viewBox="0 0 ${f.width} ${f.height}" width="100%" role="img" aria-label="${esc(alt)}" data-output="${id}" style="min-width:${MIN_WIDTH}px;height:auto;display:block">`;
  const clipDef = (f, uid) => `<clipPath id="${uid}-clip"><rect x="${f.left}" y="${f.top - 1}" width="${f.fw}" height="${f.fh + 2}"/></clipPath>`;
  function plotFrame(width, right, top, ratio, min, max) {
    const w = Math.max(MIN_WIDTH, Math.floor(width + 1e-6)), fw = w - LEFT - right;
    const fh = Math.round(Math.min(max, Math.max(min, fw * ratio)));
    return { width: w, left: LEFT, right: LEFT + fw, top, bottom: top + fh, fw, fh, height: top + fh + BOTTOM };
  }

  // An arrow along a row, its head filled; dash only on the shaft
  function arrow(id, x0, x1, y, style) {
    const dir = x1 > x0 ? 1 : -1, hx = x1 - dir * HEAD;
    const dash = (style.dash ? ` stroke-dasharray="${style.dash}"` : '') + (style.cap ? ` stroke-linecap="${style.cap}"` : '');
    return `<g data-arrow="${id}" data-x0="${r2(x0)}" data-x1="${r2(x1)}"><path d="M${r2(x0)} ${y}H${r2(hx)}" stroke="${color(style.role)}" stroke-width="${style.width}" fill="none"${dash}/>` +
      `<path d="M${r2(hx)} ${y - 4.5}L${r2(x1)} ${y}L${r2(hx)} ${y + 4.5}Z" fill="${color(style.role)}" stroke="none"/></g>`;
  }

  // Panel 1: the drawing and the density along the line on one horizontal mapping
  function positionMarkup(width, r, n, uid) {
    const W = Math.max(MIN_WIDTH, Math.floor(width + 1e-6)), fw = W - LEFT - LINE_RIGHT;
    const fh = Math.round(Math.min(220, Math.max(150, fw * 0.45))), top = ROW.plotTop;
    const f = { width: W, left: LEFT, right: LEFT + fw, top, bottom: top + fh, fw, fh, height: top + fh + BOTTOM };
    const X = d => LEFT + fw * (2 - d) / 2, start = X(2), end = X(0);
    const rows = n.position, xs = rows.map(row => row.x);
    let peak = 0;
    for (const row of rows) peak = Math.max(peak, row.total, row.line + row.load, row.classical, row.vacuum);
    const axis = niceAxis(peak);
    f.yMax = axis.max;
    const Y = v => f.bottom - fh * v / axis.max;
    const p = r.params, g = p['reflection-magnitude'], phase = p['reflection-phase'], a = Math.sqrt(Math.max(0, 1 - g * g));
    const cy = ROW.cable, full = end - start - 8, loadX = end + TERM_W + LOAD_GAP, loadMid = loadX + LOAD_W / 2;

    // The drawing
    let draw = `<g data-element="drawing" style="font-family:var(--sans)">`;
    draw += `<path d="M${r2(start - 14)} ${cy - CABLE_HALF}H${r2(start)}M${r2(start - 14)} ${cy + CABLE_HALF}H${r2(start)}" stroke="var(--muted)" stroke-width="1.5" stroke-dasharray="2 3" fill="none"/>`;
    draw += `<rect x="${r2(start)}" y="${cy - CABLE_HALF}" width="${r2(end - start)}" height="${2 * CABLE_HALF}" fill="var(--plot-primary)" fill-opacity="0.12" stroke="none"/>`;
    draw += `<path d="M${r2(start)} ${cy - CABLE_HALF}H${r2(end)}M${r2(start)} ${cy + CABLE_HALF}H${r2(end)}M${r2(end + TERM_W)} ${cy - CABLE_HALF}H${r2(loadX)}M${r2(end + TERM_W)} ${cy + CABLE_HALF}H${r2(loadX)}" stroke="var(--text)" stroke-width="1.5" fill="none" data-element="cable"/>`;
    draw += `<rect x="${r2(end)}" y="${cy - BOX_HALF}" width="${TERM_W}" height="${2 * BOX_HALF}" rx="2" fill="var(--panel)" stroke="var(--text)" stroke-width="1.5" data-element="termination" data-magnitude="${g}" data-phase="${phase}"/>`;
    draw += label('Γ', end + TERM_W / 2, cy + 4.5, 'middle', 'termination-symbol');
    draw += `<rect x="${r2(loadX)}" y="${cy - BOX_HALF}" width="${LOAD_W}" height="${2 * BOX_HALF}" rx="3" fill="var(--plot-secondary)" fill-opacity="0.14" stroke="var(--plot-secondary)" stroke-width="1.5" data-element="load" data-temperature="${p['load-temperature']}"/>`;
    draw += label('load', loadMid, cy - 3, 'middle', 'load-name', { fill: 'var(--muted)', px: FONT });
    draw += label(temperatureText(p['load-temperature']), loadMid, cy + 12, 'middle', 'load-temperature', { px: FONT });
    draw += label(gammaText(g, phase), W - 4, ROW.gamma, 'end', 'gamma');
    // The three fields, each arrow as long as its amplitude
    draw += label('line field, ' + temperatureText(p['line-temperature']), start, ROW.lineText, 'start', 'line-field', { fill: color('primary') });
    draw += arrow('line', start + 2, end - 6, ROW.lineArrow, { role: 'primary', width: 2 });
    if (g > 0) {
      draw += label('reflected copy', end - 4, ROW.reflText, 'end', 'reflected', { fill: color('primary') });
      draw += arrow('reflected', end - 2, end - 2 - g * full, ROW.reflArrow, { role: 'primary', width: 2, dash: '6 4' });
    } else draw += label('no reflected copy', end - 4, ROW.reflText, 'end', 'reflected', { fill: 'var(--muted)' });
    if (a > 0) {
      draw += label('load field', W - 4, ROW.loadText, 'end', 'load-field', { fill: color('secondary') });
      draw += arrow('load', loadMid, end - a * full, ROW.loadArrow, { role: 'secondary', width: 2.25, dash: '1.5 3.5', cap: 'round' });
    } else draw += label('no load field', W - 4, ROW.loadText, 'end', 'load-field', { fill: 'var(--muted)' });
    // The probe
    const px = X(p.distance), py = ROW.probe, dText = p.distance === 0 ? '*d* = 0' : `*d* = ${trimmed(p.distance, 3)} *λ*_{0}`, dWidth = textWidth(dText);
    const right = px + PROBE_R + 5 + dWidth <= W - 2;
    draw += `<g data-element="probe" data-d="${p.distance}" data-x="${r2(px)}">` +
      `<path d="M${r2(px)} ${cy + CABLE_HALF}V${py - PROBE_R}" stroke="var(--text)" stroke-width="1.5" fill="none"/>` +
      `<circle cx="${r2(px)}" cy="${cy + CABLE_HALF}" r="2.5" fill="var(--text)" stroke="none"/>` +
      `<circle cx="${r2(px)}" cy="${py}" r="${PROBE_R}" fill="var(--panel)" stroke="var(--text)" stroke-width="1.5"/>` +
      label('V', px, py + 4.5, 'middle', 'probe-symbol', { weight: '600' }) +
      label(dText, right ? px + PROBE_R + 5 : px - PROBE_R - 5, py + 4.5, right ? 'start' : 'end', 'probe-distance') + '</g>';
    draw += '</g>';

    // The density along the line
    const xTicks = [2, 1.5, 1, 0.5, 0].map(d => [X(d), tickText(d)]);
    const yTicks = axis.ticks.map(v => [Y(v), tickText(v)]);
    const line = rows.map(row => row.line), stack = rows.map(row => row.line + row.load), zero = rows.map(() => 0);
    let body = areaSeries('line-share', 'primary', areaPath(xs, zero, line, X, Y), null);
    body += areaSeries('load-share', 'secondary', areaPath(xs, line, stack, X, Y), `${uid}-hatch`);
    body += lineSeries('total', STYLE.total, linePath(xs, rows.map(row => row.total), X, Y));
    body += lineSeries('vacuum', STYLE.vacuum, linePath(xs, rows.map(row => row.vacuum), X, Y));
    body += lineSeries('classical', STYLE.classical, linePath(xs, rows.map(row => row.classical), X, Y));
    const probeLine = `<path d="M${r2(px)} ${py + PROBE_R}V${f.bottom}" stroke="var(--muted)" stroke-width="1" stroke-dasharray="3 3" fill="none" data-element="probe-line"/>`;
    const point = markers('probe-point', dotPath(px, Y(n.positive)));
    const hatch = `<pattern id="${uid}-hatch" width="6" height="6" patternUnits="userSpaceOnUse" patternTransform="rotate(45)"><path d="M0 0V6" stroke="var(--plot-secondary)" stroke-width="1.4" fill="none"/></pattern>`;
    const alt = `Drawing of the line with ${gammaText(g, phase).replace(/[\^{}]/g, '')} at its end, the load at ${temperatureText(p['load-temperature'])} and the probe at d = ${trimmed(p.distance, 3)} wavelengths; below it the density at +omega0 along the line over hbar omega0 Z0/2, ${n.positive.toPrecision(3)} at the probe.`;
    const svg = svgOpen(f, 'position', alt) + `<defs>${clipDef(f, uid)}${hatch}</defs>` + draw +
      axesMarkup(f, xTicks, yTicks, TITLES.position) + `<g clip-path="url(#${uid}-clip)">${body}</g>` + probeLine + point + '</svg>';
    return { svg, frame: f, X, Y };
  }

  // Panel 2: the two-sided spectrum at the probe
  function spectrumMarkup(width, r, n, uid) {
    const f = plotFrame(width, RIGHT, SPECTRUM_TOP, 0.5, 160, 240);
    const X = x => f.left + f.fw * (x + 3) / 6;
    const rows = n.spectrum, xs = rows.map(row => row.x);
    let peak = 0;
    for (const row of rows) peak = Math.max(peak, row.quantum, row.classical, row.vacuum);
    const axis = niceAxis(peak);
    f.yMax = axis.max;
    const Y = v => f.bottom - f.fh * v / axis.max;
    const xTicks = [-3, -2, -1, 0, 1, 2, 3].map(x => [X(x), tickText(x)]);
    const yTicks = axis.ticks.map(v => [Y(v), tickText(v)]);
    let body = `<path d="M${r2(X(0))} ${f.top}V${f.bottom}" stroke="var(--muted)" stroke-width="1" stroke-opacity="0.7" fill="none" data-element="zero-frequency"/>`;
    body += lineSeries('quantum', STYLE.quantum, linePath(xs, rows.map(row => row.quantum), X, Y));
    body += lineSeries('vacuum', STYLE.vacuum, linePath(xs, rows.map(row => row.vacuum), X, Y));
    body += lineSeries('classical', STYLE.classical, linePath(xs, rows.map(row => row.classical), X, Y));
    const sides = label('field emits', X(-1.5), f.top - 9, 'middle', 'emits', { fill: 'var(--muted)' }) +
      label('field absorbs', X(1.5), f.top - 9, 'middle', 'absorbs', { fill: 'var(--muted)' });
    const points = markers('carrier', diamondPath(X(-1), Y(n.negative)) + diamondPath(X(1), Y(n.positive)));
    const alt = `Two-sided spectrum at the probe over hbar omega0 Z0/2 from omega/omega0 = -3 to 3: ${n.positive.toPrecision(3)} at +omega0 and ${n.negative.toPrecision(3)} at -omega0.`;
    const svg = svgOpen(f, 'spectrum', alt) + `<defs>${clipDef(f, uid)}</defs>` + axesMarkup(f, xTicks, yTicks, TITLES.spectrum) +
      `<g style="font-family:var(--sans)">${sides}</g><g clip-path="url(#${uid}-clip)">${body}</g>` + points + '</svg>';
    return { svg, frame: f, X, Y };
  }

  // Panel 3: the band rms against the common temperature
  function temperatureMarkup(width, r, n, uid) {
    const f = plotFrame(width, RIGHT, TEMPERATURE_TOP, 0.5, 160, 240);
    const X = T => f.left + f.fw * (Math.log10(T) - LOG_T[0]) / (LOG_T[1] - LOG_T[0]);
    const Y = v => f.bottom - f.fh * (Math.log10(v) - LOG_V[0]) / (LOG_V[1] - LOG_V[0]);
    f.yMax = 10 ** LOG_V[1];
    const rows = r.temperature, xs = rows.map(row => row.x);
    const xTicks = T_LABELS.map((text, i) => [X(10 ** (LOG_T[0] + i)), text]);
    const yTicks = V_LABELS.map((text, i) => [Y(10 ** (LOG_V[0] + i)), text]);
    let body = lineSeries('quantum', STYLE.quantum, linePath(xs, rows.map(row => row.quantum), X, Y));
    body += lineSeries('vacuum', STYLE.vacuum, linePath(xs, rows.map(row => row.vacuum), X, Y));
    body += lineSeries('classical', STYLE.classical, linePath(xs, rows.map(row => row.classical), X, Y));
    const T = n.halfEnergyTemperature, tx = X(T), text = '*hf*_{0}/(2*k*_{B})', w = textWidth(text);
    const fits = tx + 5 + w <= f.right - 2;
    const marker = `<g data-element="half-energy" data-temperature="${T}"><path d="M${r2(tx)} ${f.top}V${f.bottom}" stroke="var(--muted)" stroke-width="1.25" stroke-dasharray="4 3" fill="none"/>` +
      label(text, fits ? tx + 5 : tx - 5, f.top + 16, fits ? 'start' : 'end', 'half-energy', { fill: 'var(--muted)' }) + '</g>';
    const T0 = r.params['line-temperature'], v0 = r.rms.quantum;
    const inside = r.equilibrium && v0 >= 10 ** LOG_V[0] && v0 <= 10 ** LOG_V[1];
    const point = inside ? markers('selected', diamondPath(X(T0), Y(v0))) : '';
    const alt = `Band rms in nV against the common temperature from 0.001 to 300 K, both axes logarithmic; the classical rms meets the vacuum floor at ${T.toPrecision(3)} K.`;
    const svg = svgOpen(f, 'temperature', alt) + `<defs>${clipDef(f, uid)}</defs>` +
      axesMarkup(f, xTicks, yTicks, TITLES.temperature) + `<g clip-path="url(#${uid}-clip)">${body}</g>` + marker + point + '</svg>';
    return { svg, frame: f, X, Y, selected: inside };
  }

  // Legends: a sample of each mark and its name
  function sample(kind, key) {
    if (kind === 'area') return `<rect x="1" y="2" width="26" height="10" fill="${color(key)}" fill-opacity="${SHADE}" stroke="none"/>`;
    if (kind === 'hatch') return `<rect x="1" y="2" width="26" height="10" fill="${color(key)}" fill-opacity="${HATCH_SHADE}" stroke="none"/>` +
      `<path d="M1 10L9 2M6 12L16 2M12 12L22 2M18 12L27 3" stroke="${color(key)}" stroke-width="1.2" fill="none"/>`;
    if (kind === 'diamond') return `<path d="${diamondPath(14, 7, 5)}" fill="${color(key)}" stroke="none"/>`;
    const s = STYLE[key], dash = (s.dash ? ` stroke-dasharray="${s.dash}"` : '') + (s.cap ? ` stroke-linecap="${s.cap}"` : '');
    return `<path d="M2 7H26" stroke="${color(s.role)}" stroke-width="${s.width}" fill="none"${dash}/>`;
  }
  function legendMarkup(entries) {
    return entries.map(([name, kind, key]) => `<span class="legend-item" data-legend="${esc(name.replace(/[*_{}^]/g, ''))}"><svg xmlns="${SVG_NS}" width="28" height="14" viewBox="0 0 28 14" aria-hidden="true" focusable="false">${sample(kind, key)}</svg><span>${htmlText(name)}</span></span>`).join('');
  }

  const CSS = `
    .line-noise-lab .lab-plots{display:grid;grid-template-columns:minmax(0,1fr);gap:0;padding:4px 0}
    .line-noise-lab .line-noise-panel{min-width:0;margin:0;padding:10px 0 12px;border-bottom:1px solid var(--line);overflow:visible}
    .line-noise-lab .line-noise-panel:last-child{border-bottom:0}
    .line-noise-lab .line-noise-panel .plot-title{font-size:13px;font-weight:600;padding:0 12px 4px;color:var(--text)}
    .line-noise-lab .plot-svg{overflow-x:auto;min-width:0}
    .line-noise-lab .plot-svg svg{display:block;width:100%;min-width:300px;height:auto}
    .line-noise-lab .line-noise-panel .plot-legend{display:flex;flex-wrap:wrap;gap:4px 16px;font-size:13px;line-height:1.5;padding:2px 12px 0;color:var(--text)}
    .line-noise-lab .line-noise-panel .plot-legend[hidden]{display:none}
    .line-noise-lab .line-noise-panel .legend-item{display:inline-flex;align-items:center;gap:6px;white-space:nowrap}
    .line-noise-lab .line-noise-panel .legend-item svg{width:28px;height:14px;flex:0 0 28px;display:inline-block}
    .line-noise-lab .plot-status{font-size:13px;margin:6px 12px 0;color:var(--muted)}
    .line-noise-lab .plot-status:empty{display:none}
    .line-noise-lab .presets{grid-column:1/-1}
    .line-noise-lab .control-label,.line-noise-lab .lab-control small,.line-noise-lab .readout>span{font-size:12px}
    .line-noise-lab .temperature-entry{width:100%;min-width:0;box-sizing:border-box;font-size:14px;padding:5px}
    .line-noise-lab .temperature-entry:focus-visible,.line-noise-lab input:focus-visible{outline:2px solid var(--focus);outline-offset:2px}
    .line-noise-lab .readout-items{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:18px}
    .line-noise-lab .readout strong{font-size:18px;overflow-wrap:anywhere}
    .line-noise-lab .model-details dl{display:block}
    .line-noise-lab .model-details dt{margin-top:10px}
    .line-noise-lab .model-card .equation{display:block;padding:8px 0;overflow:visible}
    .line-noise-lab .model-card .equation-body{min-width:0;width:100%;overflow:visible}
    .line-noise-lab .katex{font-size:17.2px}
    .line-noise-lab .math-row{margin:8px 0;font-size:24px;line-height:2.2}
    .line-noise-lab .math-row .katex{white-space:normal;font-size:1em}
    .line-noise-lab .math-row .katex .base{margin:2px 0}
    .line-noise-lab .model-card table{font-size:12px}
    @media(max-width:639px){
      .line-noise-lab .readout-items{grid-template-columns:minmax(0,1fr)}
      .line-noise-lab .model-card .table-wrap{overflow:visible}
      .line-noise-lab .model-card table,.line-noise-lab .model-card tbody,.line-noise-lab .model-card tr,.line-noise-lab .model-card td{display:block;width:auto}
      .line-noise-lab .model-card thead{display:none}
      .line-noise-lab .model-card tr{margin:12px 0;border-bottom:1px solid var(--line)}
    }
    @media print{.line-noise-lab .line-noise-panel{break-inside:avoid;page-break-inside:avoid}}
  `;

  StudyLab.register('line-vacuum-noise', function mount(root, ctx) {
    const model = ctx.model, doc = root.ownerDocument || document;
    const make = (tag, parent, className, text) => {
      const el = doc.createElement(tag);
      if (className) el.className = className;
      if (text) el.textContent = text;
      if (parent) parent.appendChild(el);
      return el;
    };
    const scope = root.closest ? root.closest('[data-kind="lab"]') || root : root;
    scope.classList.add('line-noise-lab');
    make('style', root).textContent = CSS;
    // Render each complete chain row of the card's displays as wrapping inline math. The card keeps its
    // complete display body; only alignment and optional line breaks change here.
    const bodies = scope.querySelectorAll ? scope.querySelectorAll('.model-equations .equation-body') : [];
    bodies.forEach((body, index) => {
      const entry = ctx.card.evaluates[index];
      if (!entry) return;
      const rows = entry.tex.replace(/^\\begin\{aligned\}\s*|\s*\\end\{aligned\}$/g, '').split(/\\\\/);
      body.innerHTML = rows.map(row => '<div class="math-row">' + ctx.tex(row.replace(/&/g, '').replace(/\\quad/g, '\\allowbreak\\quad')) + '</div>').join('');
    });

    const layout = ctx.layout(root);
    ctx.controls.fromCard(layout.controls);
    // The reflection phase prints a mathematical minus
    const phaseControl = layout.controls.querySelector('input[id="' + ctx.id + '-reflection-phase"]');
    const phaseOutput = phaseControl.parentNode.querySelector('output');
    function refreshPhase() {
      const text = String(ctx.state.get('reflection-phase')).replace(/-/g, MINUS);
      phaseOutput.textContent = text;
      phaseControl.setAttribute('aria-valuetext', text + ' degrees');
    }
    // Each temperature slider steps through the model's grid of 0.01 decade, with a numeric entry beside it
    const cleanups = [], adapters = {};
    for (const key of ['line-temperature', 'load-temperature']) {
      const old = layout.controls.querySelector('input[id="' + ctx.id + '-' + key + '"]');
      const holder = old.parentNode, grid = model.TEMPERATURE_GRID;
      const slider = make('input');
      slider.type = 'range'; slider.id = old.id;
      slider.min = '0'; slider.max = String(grid.length - 1); slider.step = '1';
      holder.replaceChild(slider, old);
      const numeric = make('input', holder, 'temperature-entry');
      numeric.type = 'number'; numeric.min = '0.001'; numeric.max = '300'; numeric.step = 'any';
      numeric.id = slider.id + '-entry';
      numeric.setAttribute('aria-label', key === 'line-temperature' ? 'Line temperature in K' : 'Load temperature in K');
      const nearest = v => grid.reduce((best, t, i) => Math.abs(Math.log(t / v)) < Math.abs(Math.log(grid[best] / v)) ? i : best, 0);
      function refresh() {
        const v = ctx.state.get(key);
        slider.value = String(nearest(v)); numeric.value = model.format(v);
        slider.setAttribute('aria-valuetext', model.format(v) + ' K');
      }
      const input = () => ctx.state.set(key, grid[Number(slider.value)]);
      const keyboard = event => {
        let index;
        const v = ctx.state.get(key);
        if (event.key === 'Home') index = 0;
        else if (event.key === 'End') index = grid.length - 1;
        else if (event.key === 'ArrowUp' || event.key === 'ArrowRight') {
          index = grid.findIndex(t => t > v * (1 + 1e-14));
          if (index < 0) index = grid.length - 1;
        } else if (event.key === 'ArrowDown' || event.key === 'ArrowLeft') {
          index = grid.length - 1;
          while (index > 0 && grid[index] >= v * (1 - 1e-14)) index--;
        } else return;
        event.preventDefault(); ctx.state.set(key, grid[index]);
      };
      const commit = () => {
        const v = Number(numeric.value);
        if (numeric.value.trim() && Number.isFinite(v) && v >= 0.001 && v <= 300) ctx.state.set(key, v);
        refresh();
      };
      const enter = event => { if (event.key === 'Enter') { event.preventDefault(); commit(); } };
      slider.addEventListener('input', input); slider.addEventListener('keydown', keyboard);
      numeric.addEventListener('change', commit); numeric.addEventListener('keydown', enter);
      cleanups.push(ctx.state.onChange(refresh), () => {
        slider.removeEventListener('input', input); slider.removeEventListener('keydown', keyboard);
        numeric.removeEventListener('change', commit); numeric.removeEventListener('keydown', enter);
      });
      adapters[key] = { slider, numeric }; refresh();
    }

    // The three panels, in the card's order
    const outputs = ctx.card.outputs || [];
    const builders = { position: positionMarkup, spectrum: spectrumMarkup, temperature: temperatureMarkup };
    const panels = {};
    for (const id of PANELS) {
      const figure = make('figure', layout.plots, 'study-plot line-noise-panel');
      figure.setAttribute('data-panel', id);
      make('figcaption', figure, 'plot-title', (outputs.find(o => o.id === id) || {}).title || id);
      const holder = make('div', figure, 'plot-svg');
      const legend = make('div', figure, 'plot-legend');
      const status = make('p', figure, 'plot-status');
      status.setAttribute('role', 'status');
      panels[id] = { id, figure, holder, legend, status, width: 0, svg: '', legendHTML: null, frame: null, uid: ctx.id + '-' + id };
    }
    const widthOf = node => (node && typeof node.getBoundingClientRect === 'function' ? node.getBoundingClientRect().width : 0) || 600;

    let stopped = false, last = null, normalized = null, updates = 0;
    function render(panel) {
      if (!last) return;
      panel.width = Math.max(MIN_WIDTH, Math.floor(widthOf(panel.figure) + 1e-6));
      let svg = '', entries = LEGENDS[panel.id], status = '';
      if (panel.id === 'temperature' && last.G + last.A === 0) {
        status = 'The probe sits at a voltage node (|Γ| = 1): the band rms estimate is zero at every temperature.';
        panel.frame = null;
      } else if (panel.id === 'temperature' && !last.temperature.some(row => row.quantum >= 10 ** LOG_V[0])) {
        status = 'Next to a voltage node: the band rms stays below 0.1 nV at every temperature.';
        panel.frame = null;
      } else {
        const out = builders[panel.id](panel.width, last, normalized, panel.uid);
        svg = out.svg;
        panel.frame = out.frame; panel.X = out.X; panel.Y = out.Y;
        if (panel.id === 'temperature' && !out.selected) entries = entries.filter(e => e[0] !== 'selected state');
      }
      if (svg !== panel.svg) { panel.holder.innerHTML = svg; panel.svg = svg; }
      const legend = svg ? legendMarkup(entries) : '';
      if (legend !== panel.legendHTML) { panel.legend.innerHTML = legend; panel.legendHTML = legend; }
      panel.legend.hidden = !legend;
      if (panel.status.textContent !== status) panel.status.textContent = status;
    }
    function draw() {
      if (stopped) return;
      refreshPhase();
      last = model.compute(ctx.state.all());
      normalized = model.normalized(last);
      for (const id of PANELS) render(panels[id]);
      ctx.readouts(layout.readouts, last.readouts);
      layout.readouts.querySelectorAll('.readout').forEach((node, i) => { node.id = last.readouts[i].id; });
      updates++;
    }
    // Redraw a panel only when the width of its figure changes
    const resize = () => {
      if (stopped) return;
      for (const id of PANELS) {
        const panel = panels[id];
        if (Math.max(MIN_WIDTH, Math.floor(widthOf(panel.figure) + 1e-6)) !== panel.width) render(panel);
      }
    };
    const host = typeof window !== 'undefined' ? window : null;
    const observer = typeof ResizeObserver === 'function' ? new ResizeObserver(resize) : null;
    if (observer) for (const id of PANELS) observer.observe(panels[id].figure);
    else if (host && typeof host.addEventListener === 'function') host.addEventListener('resize', resize);
    cleanups.push(ctx.state.onChange(draw));
    draw();
    return {
      panels, adapters, layout, ROW, LEFT, LINE_RIGHT, LOG_T, LOG_V, LEGENDS, STYLE,
      niceAxis, gammaText, temperatureText, textWidth, render: () => PANELS.forEach(id => render(panels[id])),
      get last() { return last; }, get normalized() { return normalized; }, get updates() { return updates; },
      destroy() {
        stopped = true;
        cleanups.forEach(fn => fn());
        if (observer) observer.disconnect();
        else if (host && typeof host.removeEventListener === 'function') host.removeEventListener('resize', resize);
      }
    };
  });
})();

}).call(window);
