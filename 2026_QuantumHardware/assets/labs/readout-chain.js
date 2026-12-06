/* readout-chain: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['readout-chain'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';
  const H = 6.62607015e-34, KB = 1.380649e-23;
  const SEED = 39140, NS = 1e-9, GHZ = 1e9, MHZ = 1e6;
  const FIELDS = ['type', 'loss', 'gain', 'temperature', 'added', 'nf'];
  const TYPES = ['Bypass', 'Loss', 'Amplifier', 'Noise figure'];
  const INACTIVE = Object.freeze({ type: 'Bypass', loss: 3, gain: 0, temperature: 0.01, added: 0.5, nf: 1 });
  const GLOBALS = Object.freeze({ frequency: 5, flux: 3 * (2 * Math.PI * 1e6), duration: 100,
    detector: 'IQ', stage: 1, samples: 4000, halfband: 200 });
  const RANGES = Object.freeze({ frequency: [4, 8], flux: [0, 1e8], duration: [10, 100000],
    stage: [1, 5], samples: [1000, 20000], halfband: [10, 200], loss: [0, 30],
    gain: [0, 60], temperature: [0, 300], added: [0, 100000], nf: [0, 10] });
  const warm = { type: 'Loss', loss: 10, temperature: 10 };
  const cold = { type: 'Loss', loss: 3, temperature: 0.01 };
  const room = { type: 'Noise figure', gain: 30, nf: 1 };
  const hemt = { type: 'Amplifier', gain: 40, added: 30 };
  const paramp = { type: 'Amplifier', gain: 25, added: 0.5 };
  function stateFor(stages, globals = {}) {
    const p = { ...GLOBALS, ...globals };
    for (let j = 1; j <= 5; j++) for (const field of FIELDS) {
      p['s' + j + '_' + field] = ({ ...INACTIVE, ...(stages[j - 1] || {}) })[field];
    }
    return p;
  }
  const PRESETS = Object.freeze({
    room: stateFor([warm, room]), hemt: stateFor([cold, hemt, warm, room]),
    paramp: stateFor([paramp, cold, hemt, warm, room]),
    'cold-loss': stateFor([{ type: 'Loss', loss: 20, temperature: 0.01 }]),
    'warm-loss': stateFor([{ type: 'Loss', loss: 20, temperature: 4 }]),
    'short-record': stateFor([paramp, cold, hemt, warm, room]),
    'long-record': stateFor([paramp, cold, hemt, warm, room], { duration: 400 }), ideal: stateFor([])
  });
  Object.values(PRESETS).forEach(Object.freeze);
  const DEFAULTS = PRESETS.paramp;
  function finite(value, name) {
    if (typeof value !== 'number' || !Number.isFinite(value)) throw new RangeError(name + ' must be finite');
    return value;
  }
  function parameters(input = {}) {
    if (!input || typeof input !== 'object' || Array.isArray(input)) throw new TypeError('Expected controls');
    const p = { ...DEFAULTS, ...input };
    for (const key of Object.keys(p)) {
      if (!Object.hasOwn(DEFAULTS, key)) throw new RangeError('Unknown control: ' + key);
      const field = key.replace(/^s[1-5]_/, '');
      if (field === 'type') {
        if (!TYPES.includes(p[key])) throw new RangeError('Unknown stage type');
      } else if (key === 'detector') {
        if (!['Homodyne', 'IQ'].includes(p[key])) throw new RangeError('Unknown terminal detector');
      } else {
        finite(p[key], key);
        const range = RANGES[field];
        if (p[key] < range[0] || p[key] > range[1]) throw new RangeError(key + ' outside its allowed range');
        if (['stage', 'samples'].includes(key) && !Number.isInteger(p[key])) throw new RangeError(key + ' must be an integer');
      }
    }
    return p;
  }
  function occupation(f, temperature) {
    finite(f, 'Frequency'); finite(temperature, 'Temperature');
    if (f <= 0 || temperature < 0) throw new RangeError('Frequency must be positive and temperature nonnegative');
    if (temperature === 0) return 0;
    const x = H * f / (KB * temperature);
    return x > 700 ? 0 : 1 / Math.expm1(x);
  }
  function loss(transmission, temperature, f) {
    finite(transmission, 'Transmission');
    const n = occupation(f, temperature);
    if (transmission < 0 || transmission > 1) throw new RangeError('Transmission must lie between zero and one');
    if (transmission === 0) return { defined: false, message: 'Input referral undefined', g: 0, A: null, n };
    return { defined: true, g: transmission, A: (1 / transmission - 1) * (n + 0.5), n };
  }
  function amplifier(g, A) {
    finite(g, 'Gain'); finite(A, 'Added noise');
    if (g < 1 || A < 0) throw new RangeError('Amplifier gain must be at least one and added noise nonnegative');
    const minimum = (1 - 1 / g) / 2;
    if (A < minimum - 1e-12) throw new RangeError('Amplifier added noise ' + format(A) +
      ' is below the bound ' + format(minimum) + ' symmetrized input photons at gain ' + format(g) + '.');
    return { defined: true, g, A, minimum, displacementVariance: g === 1 ? A / 2 : null };
  }
  function stageOf(p, j) {
    return Object.fromEntries(FIELDS.map(field => [field, p['s' + j + '_' + field]]));
  }
  function stageNoise(stage, f) {
    if (stage.type === 'Bypass') return { defined: true, g: 1, A: 0 };
    if (stage.type === 'Loss') return loss(10 ** (-stage.loss / 10), stage.temperature, f);
    const g = 10 ** (stage.gain / 10);
    const A = stage.type === 'Noise figure' ? (10 ** (stage.nf / 10) - 1) * (occupation(f, 300) + 0.5) : stage.added;
    return amplifier(g, A);
  }
  function cascade(stages) {
    let G = 1, A = 0;
    const rows = [];
    for (const [i, stage] of stages.entries()) {
      if (stage.g === 0) return { defined: false, message: 'Input referral undefined', G: 0, A: null, rows };
      finite(stage.g, 'Stage gain'); finite(stage.A, 'Stage noise');
      if (stage.g <= 0 || stage.A < 0) throw new RangeError('Stage gain must be positive and noise nonnegative');
      const contribution = stage.A / G;
      A += contribution; G *= stage.g;
      [G, A, contribution].forEach(value => finite(value, 'Accumulated noise budget'));
      rows.push({ slot: i + 1, ...stage, contribution, cumulativeA: A, cumulativeG: G });
    }
    return { defined: true, G, A, rows };
  }
  function detectorMoments(G, A, flux, time, d) {
    [G, A, flux, time, d].forEach(value => finite(value, 'Detector input'));
    if (G === 0) return { defined: false, message: 'Input referral undefined' };
    if (G < 0 || A < 0 || flux < 0 || time <= 0 || ![0, 1].includes(d)) throw new RangeError('Invalid detector input');
    const variance = (1 + 2 * A + d / G) / 4;
    const N = flux * time, mean = N >= 2 ** -1022 ? Math.sqrt(N) : Math.sqrt(flux) * Math.sqrt(time);
    const logN = Math.log10(flux) + Math.log10(time), logSNR = logN - Math.log10(variance);
    const snr = N >= 2 ** -1022 ? N / variance : 10 ** logSNR;
    [variance, N, mean, snr].forEach(value => finite(value, 'Detector moment'));
    if (variance <= 0) throw new RangeError('Detector variance must be positive');
    const quotient = variance / flux;
    // A positive-flux time outside binary range retains its finite logarithmic representation.
    const timeToOne = flux === 0 ? Infinity : Number.isFinite(quotient) ? quotient : null;
    const timeToOneLog10 = flux === 0 ? Infinity : Math.log10(variance) - Math.log10(flux);
    return { defined: true, variance, sigma: Math.sqrt(variance), N, logN, mean, snr, logSNR, timeToOne, timeToOneLog10 };
  }
  function bandDiagnostic(B, time, f) {
    [B, time, f].forEach(value => finite(value, 'Band diagnostic input'));
    if (Math.min(B, time, f) <= 0) throw new RangeError('Band, duration and frequency must be positive');
    const bound = Math.min(1, (2 / time) / (Math.PI ** 2 * B));
    return { bound, broad: bound > 0.02, ratio: B / f, BT: B * time };
  }
  function analytic(input = {}) {
    const params = parameters(input), f = params.frequency * GHZ, time = params.duration * NS;
    const chain = cascade(Array.from({ length: 5 }, (_, i) => ({
      ...stageNoise(stageOf(params, i + 1), f), type: params['s' + (i + 1) + '_type']
    })));
    const homodyne = detectorMoments(chain.G, chain.A, params.flux, time, 0);
    const iq = detectorMoments(chain.G, chain.A, params.flux, time, 1);
    const moments = params.detector === 'IQ' ? iq : homodyne;
    const times = Array.from({ length: 121 }, (_, k) => {
      const seconds = 1e-8 * 10 ** (4 * k / 120);
      const photons = params.flux * seconds;
      const logHomodyne = Math.log10(params.flux) + Math.log10(seconds) - Math.log10(homodyne.variance);
      const logIQ = Math.log10(params.flux) + Math.log10(seconds) - Math.log10(iq.variance);
      return { seconds, ns: seconds / NS, homodyne: photons >= 2 ** -1022 ? photons / homodyne.variance : 10 ** logHomodyne,
        iq: photons >= 2 ** -1022 ? photons / iq.variance : 10 ** logIQ, logHomodyne, logIQ };
    });
    return { params, f, time, ...chain, ...moments, homodyne, iq, times,
      band: bandDiagnostic(params.halfband * MHZ, time, f), power: H * f * params.flux };
  }
  function format(value) {
    if (!Number.isFinite(value)) throw new RangeError('Nonfinite numeric label');
    if (value === 0) return '0';
    if (value === 1) return '1';
    const magnitude = Math.abs(value);
    const text = magnitude < 1e-3 || magnitude >= 1e5
      ? value.toExponential(3).replace(/\.?0+e/, 'e').replace(/e\+/, 'e')
      : String(Number(value.toPrecision(4)));
    return text.replace(/-/g, '−');
  }
  function formatLog10(logarithm) {
    finite(logarithm, 'Numeric exponent');
    let exponent = Math.floor(logarithm), mantissa = Number((10 ** (logarithm - exponent)).toPrecision(4));
    if (mantissa === 10) { mantissa = 1; exponent++; }
    return (mantissa + 'e' + exponent).replace(/-/g, '−');
  }
  function formatRatio(numerator, denominator, decimalShift = 0) {
    [numerator, denominator, decimalShift].forEach(value => finite(value, 'Scaled numeric label'));
    if (numerator < 0 || denominator <= 0) throw new RangeError('Scaled label requires a nonnegative numerator and positive denominator');
    if (numerator === 0) return '0';
    const value = numerator / denominator * 10 ** decimalShift;
    return Number.isFinite(value) && value >= 2 ** -1022 ? format(value)
      : formatLog10(Math.log10(numerator) - Math.log10(denominator) + decimalShift);
  }
  function uncertainty(variance, count) {
    return { meanSE: Math.sqrt(variance / count), varianceRelativeSD: Math.sqrt(2 / (count - 1)), covarianceSD: variance / Math.sqrt(count - 1) };
  }
  function standardDensity(z) { return Math.exp(-z * z / 2) / Math.sqrt(2 * Math.PI); }
  let histogramCache = null;
  function histogramReference() {
    if (histogramCache) return histogramCache;
    const bins = 60, intervals = 200, width = 12 / bins, h = width / intervals;
    const density = Array.from({ length: bins * intervals + 1 }, (_, j) => standardDensity(-6 + j * h));
    const probabilities = Array.from({ length: bins }, (_, bin) => {
      const start = bin * intervals;
      let sum = density[start] + density[start + intervals];
      for (let j = 1; j < intervals; j++) sum += (j % 2 ? 4 : 2) * density[start + j];
      return sum * h / 3;
    });
    const fourthBound = (6 ** 4 + 6 * 6 ** 2 + 3) / Math.sqrt(2 * Math.PI);
    const binError = width / 180 * h ** 4 * fourthBound;
    let denominator = 0;
    for (let k = 200; k >= 1; k--) denominator = k / (6 + denominator);
    const squareTail = 4 * standardDensity(6) / (6 + denominator);
    histogramCache = Object.freeze({ probabilities: Object.freeze(probabilities), bins, intervals, width, h,
      evaluations: density.length, fourthBound, binError, totalError: bins * binError, squareTail });
    return histogramCache;
  }
  function frame(mean, sigma) {
    finite(mean, 'Frame mean'); finite(sigma, 'Frame width');
    if (sigma <= 0) throw new RangeError('Frame width must be positive');
    return { x: [mean - 6 * sigma, mean + 6 * sigma], y: [-6 * sigma, 6 * sigma] };
  }
  function offscreen(points, domain, detector = 'IQ') {
    for (const axis of [domain.x, domain.y]) {
      if (!Array.isArray(axis) || axis.length !== 2 || !axis.every(Number.isFinite) || axis[1] <= axis[0]) throw new RangeError('Frame must have finite increasing limits');
    }
    return points.reduce((count, point) => count + Number(point[0] < domain.x[0] || point[0] > domain.x[1] ||
      (detector === 'IQ' && (point[1] < domain.y[0] || point[1] > domain.y[1]))), 0);
  }
  const normalCache = [], randomStates = [];
  let randomState = SEED;
  function standardPoint(index) {
    while (normalCache.length <= index) {
      randomState = (Math.imul(1664525, randomState) + 1013904223) >>> 0;
      const u = (randomState + 0.5) / 4294967296;
      randomState = (Math.imul(1664525, randomState) + 1013904223) >>> 0;
      const v = (randomState + 0.5) / 4294967296;
      const r = Math.sqrt(-2 * Math.log(u)), theta = 2 * Math.PI * v;
      normalCache.push([r * Math.cos(theta), r * Math.sin(theta)]); randomStates.push(randomState);
    }
    return normalCache[index];
  }
  function createJob(input = {}) {
    const base = analytic(input), points = [], counts = new Array(60).fill(0);
    const domain = frame(base.mean, base.sigma), reference = histogramReference();
    let n = 0, mx = 0, my = 0, xx = 0, yy = 0, xy = 0, underflow = 0, overflow = 0;
    let result = null;
    return {
      step(batch = 1000) {
        if (!Number.isInteger(batch) || batch <= 0) throw new RangeError('Batch size must be a positive integer');
        const end = Math.min(base.params.samples, n + batch);
        while (n < end) {
          const z = standardPoint(n), x = base.mean + base.sigma * z[0], y = base.sigma * z[1];
          points.push([x, y]); n++;
          const dx = x - mx, dy = y - my;
          mx += dx / n; my += dy / n;
          xx += dx * (x - mx); yy += dy * (y - my); xy += dx * (y - my);
          if (z[0] < -6) underflow++;
          else if (z[0] >= 6) overflow++;
          else counts[Math.floor((z[0] + 6) / reference.width)]++;
        }
        if (n === base.params.samples && !result) {
          const stats = { count: n, meanX: mx, meanY: my, varianceX: xx / (n - 1), varianceY: yy / (n - 1), covariance: xy / (n - 1) };
          const physicalWidth = reference.width * base.sigma;
          const histogram = counts.map((count, i) => ({ count, probability: reference.probabilities[i],
            left: base.mean + base.sigma * (-6 + i * reference.width),
            right: base.mean + base.sigma * (-6 + (i + 1) * reference.width),
            observedDensity: count / n / physicalWidth, predictedDensity: reference.probabilities[i] / physicalWidth }));
          result = { ...base, points, stats, frame: domain, histogram, underflow, overflow,
            offscreen: offscreen(points, domain, base.params.detector), randomState: randomStates[n - 1],
            uncertainty: uncertainty(base.variance, n), reference };
        }
        return { done: Boolean(result), completed: n, result };
      }, get result() { return result; }
    };
  }
  function compute(input = {}) {
    const job = createJob(input);
    while (!job.step().done) { /* Bounded batches also serve the asynchronous view. */ }
    return job.result;
  }
  function changeType(input, slot, type) {
    if (!TYPES.includes(type) || !Number.isInteger(slot) || slot < 1 || slot > 5) throw new RangeError('Invalid stage edit');
    const p = { ...input }, prefix = 's' + slot + '_';
    p[prefix + 'type'] = type;
    const values = type === 'Loss' ? { loss: 3, temperature: 0.01 } : type === 'Amplifier' ? { gain: 20, added: 0.5 }
      : type === 'Noise figure' ? { gain: 30, nf: 1 } : {};
    for (const [key, value] of Object.entries(values)) p[prefix + key] = value;
    return p;
  }
  function moveStage(input, direction) {
    const p = { ...input }, from = p.stage, to = from + direction;
    if (![1, -1].includes(direction)) throw new RangeError('Stage moves one slot at a time');
    if (to < 1 || to > 5) return p;
    for (const field of FIELDS) [p['s' + from + '_' + field], p['s' + to + '_' + field]] =
      [p['s' + to + '_' + field], p['s' + from + '_' + field]];
    p.stage = to; return p;
  }
  function key(p) { return JSON.stringify(Object.keys(DEFAULTS).map(id => p[id])); }
  return { H, KB, SEED, NS, GHZ, MHZ, FIELDS, TYPES, INACTIVE, GLOBALS, RANGES, PRESETS, DEFAULTS,
    parameters, occupation, loss, amplifier, stageOf, stageNoise, cascade, detectorMoments, bandDiagnostic,
    analytic, format, formatLog10, formatRatio, uncertainty, standardDensity, histogramReference, frame, offscreen, createJob, compute,
    changeType, moveStage, key };
});

}).call(window);
(function(){
(function () {
  'use strict';
  const READOUTS = [
    ['total-gain', 'Total gain', 'power ratio'], ['added-photons', 'Added noise of the chain', 'photons'],
    ['signal-photons', 'Signal photons', 'photons'], ['analytic-variance', 'Predicted variance of X', ''],
    ['snr', 'SNR', ''], ['time-to-one', 'Time to reach SNR 1', 'ns'],
    ['sample-variance-x', 'Cloud variance of X', ''], ['sample-variance-y', 'Cloud variance of Y', ''],
    ['sample-covariance', 'Cloud XY covariance', ''], ['mean-uncertainty', 'Expected error of cloud mean', ''],
    ['variance-uncertainty', 'Relative error of cloud variance', ''], ['band-tail-bound', 'Mode weight outside ±B, at most', '']
  ];
  const CURVES = [
    { id: 'homodyne', label: 'Homodyne', role: 'primary', dash: '', marker: 'diamond' },
    { id: 'iq', label: 'IQ', role: 'secondary', dash: '6 4', marker: 'circle' }
  ];
  const SVG_NS = 'http://www.w3.org/2000/svg';
  // Chain drawing geometry in CSS pixels: one row of seven cells from 620 px, else rows of four.
  const CELL = { row: 164, gap: 16, wire: 40, line1: 74, line2: 89, base: 126, bar: 30, value: 142, gain: 157 };
  const CAPTION = 'Each bar and number is the noise a part adds, referred to the input, in photons; all bars share one scale. ' +
    'Hollow bars are vacuum: $1/2$ from the signal and $d/(2G_{\\mathrm{tot}})$ from the detector. ' +
    'Solid bars are the slots, $A_j/G_{j-1}$, and add up to $A_{\\mathrm{tot}}$. The $G$ under slot $j$ is the gain through it; ' +
    'its bar divides $A_j$ by the $G$ of the slot before. Press a slot to edit it.';
  StudyLab.register('readout-chain', function mount(root, ctx) {
    const doc = root.ownerDocument || document, model = ctx.model;
    const host = root.closest('[data-kind="lab"]') || root;
    const make = (tag, parent, className = '', text = '') => {
      const el = doc.createElement(tag); el.className = className; el.textContent = text;
      if (parent) parent.appendChild(el); return el;
    };
    const escape = value => String(value).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' })[c]);
    host.classList.add('readout-chain-lab');
    const css = make('style', root);
    css.textContent = `
      .readout-chain-lab{min-width:0}
      .readout-chain-lab .lab-plots{display:grid;grid-template-columns:minmax(0,1fr);gap:18px;padding:12px 0}
      .readout-chain-lab .chain-panel{min-width:0;border-bottom:1px solid var(--line);padding-bottom:12px}
      .readout-chain-lab .chain-panel .presets{display:flex;flex-wrap:wrap;gap:6px;margin:0 0 10px}
      .readout-chain-lab .chain-panel .lab-control-segmented{margin:0 0 6px}
      .readout-chain-lab .study-plot{margin:0;padding:0;overflow-x:auto}
      .readout-chain-lab .chain-figure{overflow:visible}
      .readout-chain-lab .chain-figure svg{display:block;width:100%;height:auto;font-family:var(--sans)}
      .readout-chain-lab .chain-slot{cursor:pointer}
      .readout-chain-lab .chain-slot:focus{outline:none}
      .readout-chain-lab .chain-slot:hover .slot-hit{fill:var(--line);fill-opacity:.35}
      .readout-chain-lab .chain-slot:focus-visible .slot-hit{stroke:var(--focus);stroke-width:2}
      .readout-chain-lab .plot-title,.readout-chain-lab .plot-legend{padding:8px 10px}
      .readout-chain-lab .chain-note{font-size:12px;overflow-wrap:anywhere;margin:8px 10px}
      .readout-chain-lab .chain-caption .lab-explanation{font-size:12px;margin:6px 0;padding:0 10px;box-sizing:border-box;max-width:100%}
      .readout-chain-lab .chain-status{font-weight:600;overflow-wrap:anywhere}
      .readout-chain-lab .stage-editor{border:1px solid var(--line);border-radius:6px;margin:10px 0 0;padding:10px;min-width:0;
        display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:12px 16px}
      .readout-chain-lab .stage-editor legend{font-size:12px;font-weight:600;padding:0 4px}
      .readout-chain-lab .stage-actions,.readout-chain-lab .stage-note{grid-column:1/-1}
      .readout-chain-lab .stage-actions{display:flex;flex-wrap:wrap;gap:8px}
      .readout-chain-lab .stage-note{font-size:12px;margin:0}
      .readout-chain-lab .lab-control[hidden]{display:none}
      .readout-chain-lab .numeric-entry{box-sizing:border-box;width:100%;min-width:0;padding:7px;font-size:14px}
      .readout-chain-lab .numeric-entry:focus-visible{outline:2px solid var(--focus);outline-offset:2px}
      .readout-chain-lab .control-label,.readout-chain-lab .lab-control small{font-size:12px}
      .readout-chain-lab .readout-items{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:16px}
      .readout-chain-lab .readout strong{font-size:18px;overflow-wrap:anywhere}
      .readout-chain-lab .readout>span,.readout-chain-lab .unit{font-size:12px;overflow-wrap:anywhere}
      .readout-chain-lab[data-computation="rejected"] .lab-plots svg{opacity:.45}
      .readout-chain-lab .model-equations,.readout-chain-lab .model-card,.readout-chain-lab .model-details{min-width:0;max-width:100%}
      .readout-chain-lab .model-equations .equation{display:block;min-width:0;max-width:100%}
      .readout-chain-lab .model-equations .equation-body{display:block;min-width:0;max-width:100%;overflow-x:auto;padding:8px 0}
      .readout-chain-lab .model-card .table-wrap{max-width:100%;overflow-x:auto}
      .readout-chain-lab .model-card .katex-display{margin:6px 0}
      .readout-chain-lab .equation-piece{display:block;break-inside:avoid}
      .readout-chain-lab .model-details dl{display:block}
      .readout-chain-lab .model-details dt{margin-top:12px}
      .readout-chain-lab .model-details dd{margin-left:0;overflow-wrap:anywhere}
      .readout-chain-lab .plot-legend svg{min-width:36px!important;width:36px!important;height:12px!important;flex:0 0 36px}
      @media(max-width:639px){.readout-chain-lab .stage-editor,.readout-chain-lab .readout-items{grid-template-columns:minmax(0,1fr)}}
      @media print{
        .readout-chain-lab .plot-legend path,.readout-chain-lab .curve-marker{stroke:black!important}
        .readout-chain-lab .curve-marker{fill:white!important}
        .readout-chain-lab .slot-hit{fill:none!important;stroke:none!important}
        .readout-chain-lab .model-equations .equation-body{overflow:visible}
        .readout-chain-lab .study-plot,.readout-chain-lab .readout{break-inside:avoid}
        .readout-chain-lab .study-plot>svg[data-output]{width:600px;max-width:100%}
      }
    `;
    const equations = ctx.card.evaluates.map(e => {
      let pieces = [e.tex];
      if (e.derived_at === 'eq-m40-add-chain-result') pieces = e.tex.split(',\\qquad ');
      if (e.derived_at === 'eq-m40-add-amplifier-result') {
        const parts = e.tex.split(',\\qquad ');
        pieces = [parts[0].replace('\\ge', '\\\\ &\\ge').replace('A=', 'A&=')];
        pieces[0] = '\\begin{aligned}' + pieces[0] + '\\end{aligned}';
        pieces.push(parts[1]);
      }
      const container = host.querySelector('[data-equation-ref="' + e.derived_at + '"]');
      const body = container?.querySelector('.equation-body');
      if (body && pieces.length > 1) body.innerHTML = pieces.map(tex => '<span class="equation-piece">' +
        katex.renderToString(tex, { displayMode: true, strict: 'error', throwOnError: true, trust: false }) + '</span>').join('');
      return { derived_at: e.derived_at, source: e.tex, pieces };
    });
    for (const el of host.querySelectorAll('.equation-body')) {
      el.tabIndex = 0; el.setAttribute('role', 'region');
      el.setAttribute('aria-label', 'Evaluated equation; scroll horizontally for the complete expression');
    }
    for (const el of host.querySelectorAll('.table-wrap')) {
      el.tabIndex = 0; el.setAttribute('role', 'region');
      el.setAttribute('aria-label', 'Model parameters; scroll horizontally for all columns');
    }
    const layout = ctx.layout(root), cleanups = [], charts = {}, panels = {};
    let revision = 0, acceptedRevision = -1, accepted = null, pendingTimer = null, frameId = null, chain = null;
    let destroyed = false, rawError = '', activeTiming = null, chartState = null, publicationReady = false, printing = false;
    const timings = { runs: [], redraws: [] }, clock = () => performance.now();
    const originalSet = ctx.state.set;
    function transaction(values) {
      if (model.key(values) === model.key(ctx.state.all())) return;
      const temporary = { id: '__complete_stage_update__', values };
      ctx.card.presets.push(temporary);
      try { ctx.state.applyPreset(temporary.id); }
      finally { ctx.card.presets.splice(ctx.card.presets.indexOf(temporary), 1); }
    }
    ctx.state.set = (id, value) => {
      const match = /^s([1-5])_type$/.exec(id);
      if (match && value !== ctx.state.get(id)) transaction(model.changeType(ctx.state.all(), Number(match[1]), value));
      else originalSet(id, value);
    };
    cleanups.push(() => { ctx.state.set = originalSet; });
    ctx.controls.fromCard(layout.controls);
    const entries = {};
    for (const p of ctx.card.parameters.filter(p => p.type === 'number' && p.id !== 'stage')) {
      const slider = layout.controls.querySelector('input[id="' + ctx.id + '-' + p.id + '"]');
      const holder = slider.parentNode, numeric = make('input', holder, 'numeric-entry');
      numeric.type = 'text'; numeric.inputMode = 'decimal'; numeric.min = String(p.range[0]); numeric.max = String(p.range[1]);
      numeric.step = ['stage', 'samples', 'duration'].includes(p.id) ? String(p.step) : 'any';
      numeric.id = slider.id + '-entry'; numeric.setAttribute('aria-label', p.label + ' in ' + p.units);
      const refresh = () => {
        numeric.value = String(ctx.state.get(p.id)).replace(/-/g, '−'); numeric.setAttribute('aria-invalid', 'false');
        const output = holder.querySelector('output');
        if (output) output.textContent = model.format(ctx.state.get(p.id));
        slider.setAttribute('aria-valuetext', model.format(ctx.state.get(p.id)) + ' ' + p.units);
      };
      const commit = () => {
        numeric.value = numeric.value.replace(/-/g, '−');
        const text = numeric.value.trim().replace(/−/g, '-'), value = Number(text), integer = ['stage', 'samples'].includes(p.id);
        if (!/^[+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?$/i.test(text) || !Number.isFinite(value) ||
          value === 0 && /[1-9]/.test(text.split(/e/i)[0]) ||
          value < p.range[0] || value > p.range[1] || (integer && !Number.isInteger(value))) {
          rawError = p.label + ' must be ' + (integer ? 'an integer' : 'a finite value') + ' from ' +
            model.format(p.range[0]) + ' to ' + model.format(p.range[1]) + ' ' + p.units + '.';
          numeric.setAttribute('aria-invalid', 'true'); invalidate(); return;
        }
        const wasInvalid = Boolean(rawError); rawError = '';
        if (Object.is(value, ctx.state.get(p.id))) { refresh(); if (wasInvalid) invalidate(); }
        else ctx.state.set(p.id, value);
      };
      const keydown = event => { if (event.key === 'Enter') { event.preventDefault(); commit(); } };
      const normalize = () => {
        const start = numeric.selectionStart, end = numeric.selectionEnd;
        numeric.value = numeric.value.replace(/-/g, '−');
        if (typeof numeric.setSelectionRange === 'function') numeric.setSelectionRange(start, end);
      };
      numeric.addEventListener('input', normalize); numeric.addEventListener('blur', commit);
      numeric.addEventListener('change', commit); numeric.addEventListener('keydown', keydown);
      cleanups.push(ctx.state.onChange(refresh), () => {
        numeric.removeEventListener('input', normalize); numeric.removeEventListener('blur', commit);
        numeric.removeEventListener('change', commit); numeric.removeEventListener('keydown', keydown);
      });
      entries[p.id] = { numeric, slider }; refresh();
    }
    const holderOf = id => layout.controls.querySelector('[id="' + ctx.id + '-' + id + '"]').parentNode;
    // The chain panel holds what chooses and edits the chain: presets, detector, drawing, slot editor.
    const chainPanel = make('section', layout.plots, 'chain-panel');
    chainPanel.dataset.output = 'stage-budget'; panels['stage-budget'] = chainPanel;
    const presetBar = layout.controls.querySelector('.presets');
    if (presetBar) chainPanel.appendChild(presetBar);
    chainPanel.appendChild(holderOf('detector'));
    const chainSpec = ctx.card.outputs.find(o => o.id === 'stage-budget');
    const chainFigure = make('figure', chainPanel, 'study-plot chain-figure');
    make('figcaption', chainFigure, 'plot-title', chainSpec.title);
    const chainSvg = doc.createElementNS(SVG_NS, 'svg');
    chainFigure.appendChild(chainSvg);
    chainSvg.dataset.output = 'stage-budget'; chainSvg.setAttribute('role', 'group');
    chainSvg.setAttribute('aria-label', 'The readout chain; each slot is a button that selects it for editing');
    const chainSummary = make('p', chainPanel, 'chain-note chain-summary');
    chainSummary.id = ctx.id + '-chain-summary';
    const caption = make('div', chainPanel, 'chain-caption');
    ctx.notes(caption, CAPTION);
    const editor = make('fieldset', chainPanel, 'stage-editor');
    make('legend', editor, '', 'Selected slot');
    editor.appendChild(holderOf('stage'));
    for (let j = 1; j <= 5; j++) for (const field of model.FIELDS) editor.appendChild(holderOf('s' + j + '_' + field));
    const actions = make('div', editor, 'stage-actions');
    const earlier = ctx.controls.button(actions, { label: 'Move earlier', onClick: () => transaction(model.moveStage(ctx.state.all(), -1)) });
    const later = ctx.controls.button(actions, { label: 'Move later', onClick: () => transaction(model.moveStage(ctx.state.all(), 1)) });
    const stageNote = make('p', editor, 'stage-note');
    stageNote.id = ctx.id + '-stage-note';
    function stageControls() {
      const selected = ctx.state.get('stage'); earlier.disabled = selected === 1; later.disabled = selected === 5;
      stageNote.textContent = ctx.state.get('s' + selected + '_type') === 'Bypass'
        ? 'Slot ' + selected + ' is a bypass: a plain wire with gain 1 and no added noise.'
        : 'Editing slot ' + selected + '. Moving it carries all its settings.';
    }
    stageControls();
    const status = make('p', layout.readouts, 'chain-status');
    status.id = ctx.id + '-status'; status.setAttribute('role', 'status'); status.setAttribute('aria-live', 'polite');
    const bandLabel = make('p', layout.notes, 'chain-note');
    bandLabel.id = ctx.id + '-band-diagnostic';
    const recordNote = ctx.notes(layout.notes, 'The record appears after the first calculation.');
    recordNote.classList.add('chain-note');
    recordNote.id = ctx.id + '-record-summary';
    for (const output of ctx.card.outputs.filter(o => o.id !== 'stage-budget')) {
      const panel = make('section', layout.plots, 'chain-panel'); panel.dataset.output = output.id; panels[output.id] = panel;
      const opts = { title: output.title, legend: false, x: { label: '', domain: [0, 1] }, y: { label: '', domain: [0, 1] } };
      const chart = ctx.plot(panel, opts); chart.destroy();
      const figure = chart.svg.parentNode, legend = figure.querySelector('.plot-legend');
      chart.svg.setAttribute('data-output', output.id);
      charts[output.id] = { chart, figure, legend, opts, series: [], annotations: [], size: null };
    }
    const matchesRequest = (data, token) => !destroyed && !rawError && data &&
      token === revision && model.key(data.params) === model.key(ctx.state.all());
    const freshness = (data = accepted, token = acceptedRevision) => publicationReady && matchesRequest(data, token);
    function readouts(current) {
      const r = accepted, iq = r?.params.detector === 'IQ';
      const values = r ? [r.G, r.A, model.formatRatio(r.params.flux, 1 / r.time), r.variance,
        model.formatRatio(r.params.flux, r.variance / r.time),
        r.params.flux === 0 ? 'No finite time' : model.formatRatio(r.variance, r.params.flux, 9),
        r.stats.varianceX, iq ? r.stats.varianceY : 'Not measured', iq ? r.stats.covariance : 'Not measured',
        r.uncertainty.meanSE, r.uncertainty.varianceRelativeSD, r.band.bound] : [];
      const items = READOUTS.map(([id, label, units], i) => {
        const value = current ? values[i] : (r ? 'Not current' : 'Unavailable');
        return { id, label, value: typeof value === 'number' ? model.format(value) : value,
          units: current && (typeof value === 'number' || [2, 4, 5].includes(i) && value !== 'No finite time') ? units : '' };
      });
      ctx.readouts(layout.readouts, items);
      layout.readouts.querySelectorAll('.readout').forEach((el, i) => { el.id = READOUTS[i][0]; el.dataset.quantity = READOUTS[i][0]; });
      return items;
    }
    function chainParts(r) {
      const p = r.params, d = p.detector === 'IQ' ? 1 : 0, f = model.format;
      const parts = [{ cell: 'signal', slot: null, type: null, label: 'signal', lines: ['tone', ''], value: 0.5, hollow: true, gain: '', selected: null }];
      for (const row of r.rows) {
        const s = model.stageOf(p, row.slot);
        const lines = s.type === 'Loss' ? [f(s.loss) + ' dB', f(s.temperature) + ' K']
          : s.type === 'Amplifier' ? [f(s.gain) + ' dB', 'A ' + f(s.added)]
          : s.type === 'Noise figure' ? [f(s.gain) + ' dB', 'NF ' + f(s.nf) + ' dB'] : ['bypass', ''];
        parts.push({ cell: 'slot', slot: row.slot, type: s.type, label: String(row.slot), lines, value: row.contribution,
          hollow: false, gain: 'G ' + f(row.cumulativeG), selected: row.slot === p.stage });
      }
      parts.push({ cell: 'detector', slot: null, type: null, label: 'detector', lines: [d ? 'IQ' : 'homodyne', 'd = ' + d],
        value: d / (2 * r.G), hollow: true, gain: '', selected: null });
      for (const part of parts) {
        part.text = f(part.value);
        part.aria = part.cell === 'slot' ? ['Slot ' + part.slot + ': ' + part.type, ...part.lines.filter(v => v && v !== 'bypass'),
          'adds ' + part.text + ' photons', part.gain].join(', ') + (part.selected ? ', selected' : '') : null;
      }
      return parts;
    }
    function symbol(part, x, y) {
      const heavy = part.selected ? 2.6 : 1.5, panel = 'fill="var(--panel)"';
      if (part.cell === 'signal') return '<circle cx="' + x + '" cy="' + y + '" r="12" ' + panel + ' stroke="var(--text)" stroke-width="1.5"/>' +
        '<path d="M' + (x - 7) + ' ' + y + 'q3.5 -7 7 0t7 0" fill="none" stroke="var(--text)" stroke-width="1.5"/>';
      if (part.cell === 'detector') return '<path d="M' + (x - 14) + ' ' + (y - 13) + 'H' + (x + 1) + 'A13 13 0 0 1 ' + (x + 1) + ' ' + (y + 13) +
        'H' + (x - 14) + 'Z" ' + panel + ' stroke="var(--text)" stroke-width="1.5"/><text x="' + (x - 4) + '" y="' + (y + 4) +
        '" text-anchor="middle" font-size="11" fill="var(--text)">' + (part.lines[0] === 'IQ' ? 'IQ' : 'X') + '</text>';
      if (part.type === 'Loss') return '<rect x="' + (x - 18) + '" y="' + (y - 11) + '" width="36" height="22" rx="3" ' + panel +
        ' stroke="var(--plot-secondary)" stroke-width="' + heavy + '"/><path d="M' + (x - 13) + ' ' + y +
        'l3 -5l4 10l4 -10l4 10l4 -10l4 10l3 -5" fill="none" stroke="var(--plot-secondary)" stroke-width="1.25"/>';
      if (part.type === 'Amplifier' || part.type === 'Noise figure') return '<path d="M' + (x - 14) + ' ' + (y - 14) + 'L' + (x + 15) + ' ' + y +
        'L' + (x - 14) + ' ' + (y + 14) + 'Z" ' + panel + ' stroke="var(--plot-' + (part.type === 'Amplifier' ? 'primary' : 'tertiary') +
        ')" stroke-width="' + heavy + '"' + (part.type === 'Noise figure' ? ' stroke-dasharray="4 2"' : '') + '/>';
      return '<circle cx="' + x + '" cy="' + y + '" r="2.5" fill="var(--text)"/>';
    }
    function chainMarkup(r, width) {
      const W = Math.max(300, Math.round(width)), parts = chainParts(r), perRow = W >= 620 ? 7 : 4;
      const cellW = W / perRow, rows = Math.ceil(parts.length / perRow), top = Math.max(...parts.map(p => p.value));
      const at = v => Math.round(v * 10) / 10, rowTop = i => Math.floor(i / perRow) * (CELL.row + CELL.gap);
      const text = (x, y, value, field, size, fill, weight = '') => '<text x="' + x + '" y="' + y + '" text-anchor="middle" font-size="' + size +
        '" fill="var(--' + fill + ')"' + (weight ? ' font-weight="' + weight + '"' : '') + ' data-field="' + field + '">' + escape(value) + '</text>';
      let wires = '', arrows = '', bases = '', cells = '';
      for (let row = 0; row < rows; row++) {
        const first = row * perRow, last = Math.min(parts.length, first + perRow) - 1, y0 = rowTop(first), cy = y0 + CELL.wire;
        const x0 = at(cellW * 0.5), x1 = at(cellW * (last - first + 0.5));
        wires += 'M' + x0 + ' ' + cy + 'H' + x1;
        bases += 'M' + at(x0 - cellW / 2 + 4) + ' ' + (y0 + CELL.base) + 'H' + at(x1 + cellW / 2 - 4);
        if (row < rows - 1) {
          const mid = y0 + CELL.row + CELL.gap / 2, next = cy + CELL.row + CELL.gap;
          wires += 'M' + x1 + ' ' + cy + 'H' + (W - 1) + 'V' + mid + 'H1V' + next + 'H' + x0;
          arrows += 'M' + (x0 - 30) + ' ' + (next - 4) + 'L' + (x0 - 23) + ' ' + next + 'L' + (x0 - 30) + ' ' + (next + 4) + 'Z';
        }
      }
      parts.forEach((part, i) => {
        const x = at(cellW * (i % perRow + 0.5)), y0 = rowTop(i), cy = y0 + CELL.wire, base = y0 + CELL.base;
        const height = part.value > 0 ? Math.max(1, CELL.bar * part.value / top) : 0;
        const bar = height ? '<rect x="' + (x - 8) + '" y="' + at(base - height) + '" width="16" height="' + at(height) + '"' +
          (part.hollow ? ' fill="none" stroke="var(--muted)" stroke-width="1.5"' : ' fill="var(--plot-primary)"') + ' data-field="bar"/>' : '';
        if (part.cell === 'detector' && i % perRow) arrows += 'M' + (x - 26) + ' ' + (cy - 4) + 'L' + (x - 19) + ' ' + cy + 'L' + (x - 26) + ' ' + (cy + 4) + 'Z';
        const body = symbol(part, x, cy) + text(x, y0 + 15, part.label, 'label', 11, part.selected ? 'text' : 'muted', part.selected ? '700' : '') +
          text(x, y0 + CELL.line1, part.lines[0], 'line1', 12, 'text') + (part.lines[1] ? text(x, y0 + CELL.line2, part.lines[1], 'line2', 11, 'muted') : '') +
          bar + text(x, y0 + CELL.value, part.text, 'value', 12, 'text', '600') + (part.gain ? text(x, y0 + CELL.gain, part.gain, 'gain', 11, 'muted') : '');
        if (part.cell !== 'slot') { cells += '<g class="chain-cell" data-cell="' + part.cell + '">' + body + '</g>'; return; }
        const box = 'x="' + at(x - cellW / 2 + 4) + '" y="' + (y0 + 2) + '" width="' + at(cellW - 8) + '" height="' + (CELL.row - 4) + '" rx="6"';
        cells += '<g class="chain-slot" data-cell="slot" data-slot="' + part.slot + '" data-type="' + escape(part.type) + '" data-selected="' +
          part.selected + '" role="button" tabindex="0" aria-pressed="' + part.selected + '" aria-label="' + escape(part.aria) + '">' +
          '<rect class="slot-hit" ' + box + ' fill="transparent"/>' +
          (part.selected ? '<rect ' + box + ' fill="none" stroke="var(--plot-accent)" stroke-width="2" stroke-dasharray="5 3" data-field="selected"/>' : '') +
          body + '</g>';
      });
      const height = rowTop(parts.length - 1) + CELL.row;
      const markup = '<path d="' + bases + '" fill="none" stroke="var(--line)" stroke-width="1"/>' +
        '<path d="' + wires + '" fill="none" stroke="var(--text)" stroke-width="1.25"/>' +
        (arrows ? '<path d="' + arrows + '" fill="var(--text)" stroke="none"/>' : '') + cells;
      return { markup, width: W, height, perRow, rows, cellW, top, parts,
        summary: 'Totals: <i>A</i><sub>tot</sub> = ' + model.format(r.A) + ' photons and <i>G</i><sub>tot</sub> = ' + model.format(r.G) + '.' };
    }
    function drawChain() {
      const printMedia = printing || (typeof window.matchMedia === 'function' && window.matchMedia('print').matches);
      const width = printMedia ? 600 : chainFigure.getBoundingClientRect().width || 300;
      const active = doc.activeElement, focused = active && typeof chainSvg.contains === 'function' && chainSvg.contains(active)
        ? active.getAttribute('data-slot') : null;
      chain = chainMarkup(accepted, width);
      chainSvg.setAttribute('viewBox', '0 0 ' + chain.width + ' ' + chain.height);
      chainSvg.innerHTML = chain.markup;
      chainSummary.innerHTML = chain.summary;
      if (focused) chainSvg.querySelector('[data-slot="' + focused + '"]')?.focus?.();
    }
    const pick = event => {
      const target = event.target && typeof event.target.closest === 'function' ? event.target.closest('[data-slot]') : null;
      const slot = target ? Number(target.getAttribute('data-slot')) : NaN;
      if (Number.isInteger(slot) && slot >= 1 && slot <= 5 && slot !== ctx.state.get('stage')) ctx.state.set('stage', slot);
    };
    const pickKey = event => { if (event.key === 'Enter' || event.key === ' ') { event.preventDefault(); pick(event); } };
    chainSvg.addEventListener('click', pick); chainSvg.addEventListener('keydown', pickKey);
    cleanups.push(() => { chainSvg.removeEventListener('click', pick); chainSvg.removeEventListener('keydown', pickKey); });
    function markerMarkup(s, x, y) {
      const attrs = ' class="curve-marker" fill="var(--panel)" stroke="var(--plot-' + s.role + ')" stroke-width="1.5" stroke-dasharray="none"';
      return s.marker === 'circle' ? '<circle cx="' + x + '" cy="' + y + '" r="3.5"' + attrs + '/>'
        : '<rect x="' + (x - 3) + '" y="' + (y - 3) + '" width="6" height="6" transform="rotate(45 ' + x + ' ' + y + ')"' + attrs + '/>';
    }
    function legendMarkup(series) {
      return series.filter(s => s.label).map(s => '<span class="legend-item"><svg viewBox="0 0 36 12" aria-hidden="true" focusable="false">' +
        (s.kind === 'scatter' ? '<circle cx="18" cy="6" r="2" fill="var(--plot-' + s.role + ')"/>'
          : '<path d="M0 6H36" fill="none" stroke="var(--plot-' + s.role + ')" stroke-width="' + s.width + '"' +
            (s.dash ? ' stroke-dasharray="' + escape(s.dash) + '"' : '') + '/>') +
        (s.marker ? markerMarkup(s, 18, 6) : '') + '</svg><span>' + escape(s.label) + '</span></span>').join('');
    }
    function drawChart(id, measuredLeft = 0) {
      const printMedia = printing || (typeof window.matchMedia === 'function' && window.matchMedia('print').matches);
      const item = charts[id], size = StudyLab.plotLayout(printMedia ? 600 : item.figure.getBoundingClientRect().width || 300, item.opts);
      size.left += 20; size.plotWidth -= 20;
      if (measuredLeft > size.left) { size.plotWidth -= measuredLeft - size.left; size.left = measuredLeft; }
      if (item.opts.aspect === 'equal') {
        // A square plot area keeps the isotropic cloud round with exactly the six-sigma frame.
        const side = Math.min(size.plotWidth, 320), extra = side - size.plotHeight;
        size.plotWidth = side; size.plotHeight = side; size.bottom += extra; size.height += extra;
      }
      item.size = size;
      const domain = StudyLab.domains(item.series, item.opts, size.plotWidth / size.plotHeight);
      let markup = StudyLab.plotSVG(item.series, item.opts, item.annotations, ctx.id + '-' + id, size);
      if (id === 'snr-time') for (const [index, series] of item.series.entries()) {
        const marks = series.points.filter((_, j) => j % 20 === (index ? 15 : 5)).map(([x, y]) =>
          markerMarkup(series, size.left + (x - domain.x[0]) / (domain.x[1] - domain.x[0]) * size.plotWidth,
            size.bottom - (y - domain.y[0]) / (domain.y[1] - domain.y[0]) * size.plotHeight)).join('');
        const group = new RegExp('(<g class="plot-series"[^>]*data-series="' + series.id + '"[^>]*>)([\\s\\S]*?)(</g>)');
        markup = markup.replace(group, (_, start, path, end) => start + path + marks + end);
      }
      markup = markup.replace(/(<g class="plot-series"[^>]*data-series="analytic-width"[^>]*>)([\s\S]*?)(<\/g>)/g,
        (_, start, paths, end) => start + paths.replace(/<path /g, '<path stroke="var(--panel)" stroke-width="6" ') + paths + end);
      markup = markup.replace(/<text[^>]*text-anchor="(?:middle|end)">([^<]+)<\/text>/g,
        (all, value) => Number.isFinite(Number(value)) ? '' : all);
      const middle = limits => (limits[0] + limits[1]) / 2;
      const xTicks = [domain.x[0], middle(domain.x), domain.x[1]];
      const yTicks = [domain.y[0], middle(domain.y), domain.y[1]];
      const label = (value, axis) => {
        if (id !== 'snr-time' || axis !== 'x' && accepted.params.flux === 0) return model.format(value);
        const linear = 10 ** value;
        return linear >= 2 ** -1022 && Number.isFinite(linear) ? model.format(linear) : model.formatLog10(value);
      };
      const tick = (x, y, value, anchor, axis) => '<text data-axis="' + axis + '" x="' + x + '" y="' + y +
        '" style="font-size:12px" text-anchor="' + anchor + '">' + value + '</text>';
      const xText = xTicks.map((value, i) => tick(size.left + size.plotWidth * (value - domain.x[0]) / (domain.x[1] - domain.x[0]),
        size.bottom + 20, label(value, 'x'), i === xTicks.length - 1 ? 'end' : i === 0 ? 'start' : 'middle', 'x')).join('');
      const yText = yTicks.map(value => tick(size.left - 10, size.bottom - size.plotHeight * (value - domain.y[0]) /
        (domain.y[1] - domain.y[0]) + 4, label(value, 'y'), 'end', 'y')).join('');
      markup = markup.replace('</g><g clip-path=', xText + yText + '</g><g clip-path=');
      item.chart.svg.setAttribute('viewBox', '0 0 ' + size.width + ' ' + size.height);
      item.chart.svg.innerHTML = markup;
      if (!measuredLeft) {
        const title = item.chart.svg.querySelector('text[transform]');
        const ticks = [...item.chart.svg.querySelectorAll('text[data-axis="y"]')];
        if (title && typeof title.getBBox === 'function' && ticks.length) {
          const titleBox = title.getBBox(), titleRight = 16 + titleBox.y + titleBox.height;
          const inkWidth = Math.max(...ticks.map(el => {
            const box = el.getBBox();
            return size.left - 10 - box.x;
          }));
          const required = Math.ceil(titleRight + 10 + inkWidth + 10);
          if (required > size.left) return drawChart(id, required);
        }
      }
      item.legend.innerHTML = legendMarkup(item.series); item.legend.style.flexDirection = size.narrow ? 'column' : 'row';
      item.figure.tabIndex = item.figure.getBoundingClientRect().width < 300 ? 0 : -1;
      return domain;
    }
    function prepareCharts(r) {
      const snr = charts['snr-time'], positive = r.params.flux > 0;
      snr.opts.x = { label: 'Integration time (ns)', domain: [1, 5] };
      snr.opts.y = { label: 'SNR', domain: positive
        ? [Math.floor(r.times[0].logIQ), Math.ceil(r.times[120].logHomodyne)] : [-0.1, 1] };
      snr.series = CURVES.map(s => ({ ...s, kind: 'line', width: r.params.detector.toLowerCase() === s.id ? 3 : 2,
        points: r.times.map(row => [Math.log10(row.ns), positive ? row[s.id === 'iq' ? 'logIQ' : 'logHomodyne'] : 0]) }));
      snr.annotations = [{ type: 'vline', x: Math.log10(r.params.duration) }, ...(positive ? [{ type: 'hline', y: 0 }] : [])];
      const record = charts['detector-record'], iq = r.params.detector === 'IQ';
      record.opts.title = iq ? 'IQ record' : 'Homodyne record';
      record.figure.querySelector('.plot-title').textContent = record.opts.title;
      record.chart.svg.setAttribute('aria-label', record.opts.title);
      record.opts.x = { label: 'X at the chain input', domain: r.frame.x.slice() };
      record.opts.y = { label: iq ? 'Y at the chain input' : 'Probability density of X',
        domain: iq ? r.frame.y.slice() : [0, 2 / (Math.sqrt(2 * Math.PI) * r.sigma)] };
      record.opts.aspect = iq ? 'equal' : 'auto';
      const rendered = Math.min(2000, r.points.length);
      if (iq) {
        const points = Array.from({ length: rendered }, (_, j) => r.points[Math.round(j * (r.points.length - 1) / (rendered - 1))]);
        const ring = Array.from({ length: 73 }, (_, k) => [r.mean + r.sigma * Math.cos(k * Math.PI / 36), r.sigma * Math.sin(k * Math.PI / 36)]);
        const arm = r.sigma / 4;
        record.series = [{ id: 'samples', label: 'Cloud points', role: 'secondary', kind: 'scatter', width: 0.35, points },
          { id: 'analytic-width', label: 'Predicted center, circle of radius σ', role: 'primary', kind: 'line', width: 2,
            points: [[r.mean - arm, 0], [r.mean + arm, 0], [NaN, NaN], [r.mean, -arm], [r.mean, arm], [NaN, NaN], ...ring] }];
      } else {
        record.series = [
          { id: 'histogram', label: 'Cloud histogram', role: 'secondary', kind: 'line', width: 2,
            points: r.histogram.flatMap(bin => [[bin.left, 0], [bin.left, bin.observedDensity], [bin.right, bin.observedDensity], [bin.right, 0], [NaN, NaN]]) },
          { id: 'gaussian-bins', label: 'Predicted Gaussian', role: 'primary', kind: 'line', width: 2, dash: '6 4',
            points: r.histogram.flatMap(bin => [[bin.left, bin.predictedDensity], [bin.right, bin.predictedDensity]]) }
        ];
      }
      record.annotations = [];
      chartState = { rendered: iq ? rendered : r.points.length };
    }
    function refreshStatus() {
      const current = freshness();
      if (!current) {
        readouts(false);
        bandLabel.textContent = accepted ? 'Not current: the plots show the previous settings.' : '';
        recordNote.textContent = accepted ? 'Not current.' : 'No record yet.';
      }
      return current;
    }
    function renderAccepted(candidate = false) {
      if (destroyed || !accepted) return;
      const start = clock();
      drawChain();
      drawChart('snr-time'); drawChart('detector-record');
      const current = candidate || refreshStatus();
      if (current) {
        const r = accepted, iq = r.params.detector === 'IQ', f = model.format;
        readouts(true);
        bandLabel.textContent = r.band.broad
          ? 'Broad mode: up to ' + f(r.band.bound) + ' of the record mode lies outside ±' + f(r.params.halfband) + ' MHz, where the chain is not modeled.'
          : 'The numbers assume flat gain and noise over ±' + f(r.params.halfband) + ' MHz.';
        recordNote.textContent = iq
          ? 'Predicted center (' + f(r.mean) + ', 0), σ = ' + f(r.sigma) + '. Cloud of ' + r.points.length + ' points: mean (' +
            f(r.stats.meanX) + ', ' + f(r.stats.meanY) + '); ' + chartState.rendered + ' drawn.'
          : 'Predicted center ' + f(r.mean) + ', σ = ' + f(r.sigma) + '. Cloud of ' + r.points.length + ' points: mean ' + f(r.stats.meanX) + '.';
      }
      host.getBoundingClientRect();
      timings.redraws.push({ revision, current: Boolean(current), duration: clock() - start });
    }
    function publish(result, token, timing) {
      if (!matchesRequest(result, token)) return;
      const previous = accepted, previousRevision = acceptedRevision, previousChain = chainSvg.innerHTML;
      const previousPlots = Object.values(charts).map(item => [item, item.chart.svg.innerHTML, item.legend.innerHTML]);
      publicationReady = false;
      try {
        accepted = result; prepareCharts(result);
        renderAccepted(true);
        acceptedRevision = token; publicationReady = true;
        refreshStatus(); ctx.warn(layout.notes, null);
        host.dataset.computation = 'complete'; status.textContent = 'Up to date.';
        timing.completed = clock() - timing.started;
        frameId = requestAnimationFrame(() => {
          if (!freshness(result, token)) return;
          timing.painted = clock() - timing.started; host.dataset.paintedRevision = String(token);
        });
      } catch (error) {
        accepted = previous; acceptedRevision = previousRevision; publicationReady = false; chainSvg.innerHTML = previousChain;
        if (previous) prepareCharts(previous);
        for (const [item, svg, legend] of previousPlots) { item.chart.svg.innerHTML = svg; item.legend.innerHTML = legend; }
        reject(error, token, timing);
      }
    }
    function reject(error, token, timing) {
      if (destroyed || token !== revision) return;
      publicationReady = false;
      host.dataset.computation = 'rejected';
      status.textContent = accepted ? 'Settings not allowed; the plots show the last allowed ones.' : 'Settings not allowed; nothing to show yet.';
      ctx.warn(layout.notes, error.message); refreshStatus(); timing.error = error.message;
      timing.completed = clock() - timing.started;
      frameId = requestAnimationFrame(() => { if (!destroyed && token === revision) timing.painted = clock() - timing.started; });
    }
    function invalidate() {
      if (destroyed) return;
      const started = clock(), token = ++revision, snapshot = ctx.state.all();
      publicationReady = false;
      if (pendingTimer !== null) clearTimeout(pendingTimer);
      if (frameId !== null) cancelAnimationFrame(frameId);
      host.dataset.computation = 'pending'; host.dataset.revision = String(token);
      status.textContent = accepted ? 'Updating; the plots still show the previous settings.' : 'Calculating.';
      ctx.warn(layout.notes, null); refreshStatus(); stageControls();
      const timing = { revision: token, started, ack: clock() - started, chunks: [], samples: snapshot.samples, detector: snapshot.detector };
      activeTiming = timing; timings.runs.push(timing);
      let job = null;
      function work() {
        if (destroyed || token !== revision || model.key(snapshot) !== model.key(ctx.state.all())) return;
        const start = clock();
        try {
          if (rawError) throw new RangeError(rawError);
          if (!job) job = model.createJob(snapshot);
          let state;
          do { state = job.step(1000); } while (!state.done && clock() - start < 8);
          if (state.done) {
            frameId = requestAnimationFrame(() => {
              if (destroyed || token !== revision || model.key(snapshot) !== model.key(ctx.state.all())) return;
              const paintStart = clock(); publish(state.result, token, timing); timing.chunks.push(clock() - paintStart);
            });
          } else pendingTimer = setTimeout(work, 0);
        } catch (error) { reject(error, token, timing); }
        timing.chunks.push(clock() - start);
      }
      pendingTimer = setTimeout(work, 0);
    }
    cleanups.push(ctx.state.onChange(() => { rawError = ''; invalidate(); }));
    let resizeFrame = null;
    const redraw = () => {
      if (destroyed) return;
      if (resizeFrame !== null) cancelAnimationFrame(resizeFrame);
      const token = revision;
      resizeFrame = requestAnimationFrame(() => {
        if (destroyed || token !== revision) return;
        try { renderAccepted(); }
        catch (error) { reject(error, token, activeTiming); }
      });
    };
    if (typeof ResizeObserver === 'function') {
      const observer = new ResizeObserver(redraw);
      [chainFigure, ...Object.values(charts).map(item => item.figure)].forEach(el => observer.observe(el)); cleanups.push(() => observer.disconnect());
    } else { window.addEventListener('resize', redraw); cleanups.push(() => window.removeEventListener('resize', redraw)); }
    cleanups.push(ctx.onThemeChange(redraw));
    const printLayout = value => {
      if (destroyed) return;
      printing = value;
      if (resizeFrame !== null) cancelAnimationFrame(resizeFrame);
      try { renderAccepted(); }
      catch (error) { reject(error, revision, activeTiming); }
    };
    const beforePrint = () => printLayout(true), afterPrint = () => printLayout(false);
    window.addEventListener('beforeprint', beforePrint); window.addEventListener('afterprint', afterPrint);
    cleanups.push(() => {
      window.removeEventListener('beforeprint', beforePrint); window.removeEventListener('afterprint', afterPrint);
    });
    invalidate();
    return {
      inspect: () => ({ revision, acceptedRevision, accepted, current: Boolean(freshness()), timings, charts, chain, entries, activeTiming, chartState, equations }),
      redraw, transaction,
      destroy() {
        destroyed = true; revision++;
        if (pendingTimer !== null) clearTimeout(pendingTimer);
        if (frameId !== null) cancelAnimationFrame(frameId);
        if (resizeFrame !== null) cancelAnimationFrame(resizeFrame);
        cleanups.forEach(off => off()); Object.values(charts).forEach(item => item.chart.destroy());
      }
    };
  });
})();

}).call(window);
