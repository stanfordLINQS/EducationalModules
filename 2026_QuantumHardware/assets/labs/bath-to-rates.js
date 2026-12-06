/* bath-to-rates: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  'use strict';
  var api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['bath-to-rates'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';
  // From a bath spectrum to decay rates. A weakly loaded LC mode of modal capacitance C_mode sees a passive bath
  // branch of input admittance Y_B(omega). Three branches are offered (a resistor, a capacitor to a line, a capacitor
  // to a lossy parallel resonator); each is matched to give the same energy damping kappa_0 to a mode at 5 GHz.
  // Everything below is closed form: the signed current spectrum from the spectral difference and detailed balance,
  // the golden-rule rates D and U as that spectrum at +Omega and -Omega times |phi_01|^2/hbar^2, and the exact
  // exponential solutions of the two population equations. No sampling, quadrature, cutoff or integration step.
  var h = 6.62607015e-34, kB = 1.380649e-23, hbar = h / (2 * Math.PI), TAU = 2 * Math.PI;
  var C_MODE = 100e-15, F_REF = 5e9, W_REF = TAU * F_REF, Z0 = 50, R_R = 500, Q_R = 10;
  var C_R = Q_R / (W_REF * R_R), L_R = 1 / (W_REF * W_REF * C_R);
  var F_PLOT = 11, N_SPECTRUM = 441, N_TIME = 241, DECAY_TIMES = 5;
  var BATHS = ['resistor', 'line', 'resonator'], STARTS = ['excited', 'ground'];
  var defaults = { bath: 'resistor', temperature: 0.1, frequency: 5, damping: 0.5, start: 'excited' };
  var ranges = { temperature: [0, 1], frequency: [1, 10], damping: [0.01, 1] };

  function validate(p) {
    if (!p || typeof p !== 'object' || Array.isArray(p)) throw new TypeError('Settings must be an object.');
    Object.keys(ranges).forEach(function (key) {
      if (typeof p[key] !== 'number' || !Number.isFinite(p[key])) throw new TypeError(key + ' must be a finite number.');
      if (p[key] < ranges[key][0] || p[key] > ranges[key][1]) throw new RangeError(key + ' is outside its allowed range.');
    });
    if (BATHS.indexOf(p.bath) < 0) throw new RangeError('Unknown bath.');
    if (STARTS.indexOf(p.start) < 0) throw new RangeError('Unknown initial state.');
    return { bath: p.bath, temperature: p.temperature, frequency: p.frequency, damping: p.damping, start: p.start };
  }
  function parameters(input) { return validate(Object.assign({}, defaults, input || {})); }

  // Coupling capacitance that makes Re Y_B(omega_ref) = C_mode kappa_0 for a branch C_c in series with a load that is
  // real at omega_ref (Z_0 for the line, R_r for the resonator at its resonance): omega^2 C^2 Z/(1+(omega C Z)^2) = G_0.
  function couplingCapacitance(bath, kappa0) {
    if (bath === 'resistor') return 0;
    var G0 = C_MODE * kappa0, Z = bath === 'line' ? Z0 : R_R;
    return Math.sqrt(G0 / (W_REF * W_REF * Z * (1 - G0 * Z)));
  }
  // Re Y_B(omega) of the branch, even in omega; the house convention gives a capacitor the impedance i/(omega C) and the
  // parallel resonator the admittance 1/R_r - i omega C_r + i/(omega L_r). For a load Z = R + iX the series branch has
  // Re Y = q^2 R/((1 + qX)^2 + (qR)^2) with q = omega C_c (eq-m43-19 written in real arithmetic).
  function admittanceReal(bath, omega, kappa0, cc) {
    var w = Math.abs(omega), G0 = C_MODE * kappa0;
    if (bath === 'resistor') return G0;
    if (w === 0) return 0;
    var R, X;
    if (bath === 'line') { R = Z0; X = 0; }
    else {
      var g = 1 / R_R, b = -w * C_R + 1 / (w * L_R), d = g * g + b * b;   // Z_r = 1/(g + i b) = (g - i b)/d
      R = g / d; X = -b / d;
    }
    var q = w * cc;
    return q * q * R / ((1 + q * X) * (1 + q * X) + (q * R) * (q * R));
  }
  // Ordered current spectrum S_II(omega) = 2 hbar omega Re Y_B(|omega|)/(1 - exp(-hbar omega/kB T)); at omega = 0 its
  // continuous value 2 kB T Re Y_B(0); at T = 0 the limit 2 hbar omega Re Y_B for omega > 0 and zero otherwise.
  function spectrum(bath, omega, T, kappa0, cc) {
    var reY = admittanceReal(bath, omega, kappa0, cc);
    if (T === 0) return omega > 0 ? 2 * hbar * omega * reY : 0;
    if (omega === 0) return 2 * kB * T * reY;
    var x = hbar * omega / (kB * T);
    return 2 * hbar * omega * reY / (-Math.expm1(-x));
  }
  function occupation(f, T) { return T === 0 ? 0 : 1 / Math.expm1(h * f / (kB * T)); }
  function compute(input) {
    var p = parameters(input), f = p.frequency * 1e9, Omega = TAU * f, kappa0 = TAU * p.damping * 1e6, T = p.temperature;
    var cc = couplingCapacitance(p.bath, kappa0);
    var reY = admittanceReal(p.bath, Omega, kappa0, cc), kappa = reY / C_MODE;
    var phi01Squared = hbar / (2 * C_MODE * Omega);
    var Splus = spectrum(p.bath, Omega, T, kappa0, cc), Sminus = spectrum(p.bath, -Omega, T, kappa0, cc);
    var D = phi01Squared * Splus / (hbar * hbar), U = phi01Squared * Sminus / (hbar * hbar);
    var nbar = occupation(f, T), x = T === 0 ? Infinity : h * f / (kB * T);
    var difference = kappa, sum = kappa * (2 * nbar + 1);        // the algebraic combinations, not D - U by subtraction
    var ratio = T === 0 ? 0 : Math.exp(-x);
    var pe = nbar / (2 * nbar + 1), p0 = p.start === 'excited' ? 1 : 0, N0 = p0;
    var tEnd = DECAY_TIMES / difference, ratioOfRates = sum / difference;
    var spectrumPts = [], zeroPts = [], dynTwo = [], dynOsc = [], bound = [], i, w, t, sMax = 0, yMax = 1;
    for (i = 0; i < N_SPECTRUM; i++) {
      var fg = -F_PLOT + 2 * F_PLOT * i / (N_SPECTRUM - 1);
      w = TAU * fg * 1e9;
      var s = spectrum(p.bath, w, T, kappa0, cc) * 1e30, s0 = spectrum(p.bath, w, 0, kappa0, cc) * 1e30;
      spectrumPts.push([fg, s]); zeroPts.push([fg, s0]); sMax = Math.max(sMax, s, s0);
    }
    // Time is plotted in units of the oscillator decay time 1/(D - U), so u = (D - U) t runs from 0 to 5 and the
    // two-level deviation decays as exp(-(2 nbar + 1) u).
    for (i = 0; i < N_TIME; i++) {
      t = DECAY_TIMES * i / (N_TIME - 1);
      var pt = pe + (p0 - pe) * Math.exp(-ratioOfRates * t), nt = nbar + (N0 - nbar) * Math.exp(-t);
      dynTwo.push([t, pt]); dynOsc.push([t, nt]);
      yMax = Math.max(yMax, pt, nt);
    }
    bound.push([0, 0.5], [DECAY_TIMES, 0.5]);
    var MHz = TAU * 1e6;
    var readouts = [
      { id: 'splus', label: 'Spectrum at +f', value: Splus * 1e30, units: 'fA²/Hz', format: 'sig', digits: 4 },
      { id: 'sminus', label: 'Spectrum at −f', value: Sminus * 1e30, units: 'fA²/Hz', format: 'sig', digits: 4 },
      { id: 'down', label: 'Downward rate D/2π', value: D / MHz, units: 'MHz', format: 'sig', digits: 4 },
      { id: 'up', label: 'Upward rate U/2π', value: U / MHz, units: 'MHz', format: 'sig', digits: 4 },
      { id: 'ratio', label: 'Ratio U/D', value: ratio, units: '', format: 'sig', digits: 4 },
      { id: 'difference', label: 'Oscillator decay (D−U)/2π', value: difference / MHz, units: 'MHz', format: 'sig', digits: 4 },
      { id: 'sum', label: 'Two-level decay (D+U)/2π', value: sum / MHz, units: 'MHz', format: 'sig', digits: 4 },
      { id: 'decaytime', label: 'Oscillator decay time 1/(D−U)', value: 1e6 / difference, units: 'µs', format: 'sig', digits: 4 },
      { id: 'mean', label: 'Mean occupation', value: nbar, units: '', format: 'sig', digits: 4 },
      { id: 'excited', label: 'Excited population', value: pe, units: '', format: 'sig', digits: 4 },
      { id: 'scale', label: 'Two-level decay / Ω', value: sum / Omega, units: '', format: 'sig', digits: 4 }
    ];
    // The circuit drawn above the plots: the mode inductance that puts a tank of C_mode at f, and the branch element
    // that sets kappa_0 at 5 GHz (the resistance 1/G_0, or the coupling capacitance to the line or the resonator).
    var circuit = { L: 1 / (Omega * Omega * C_MODE), C: C_MODE, R: p.bath === 'resistor' ? 1 / (C_MODE * kappa0) : null,
      Cc: p.bath === 'resistor' ? null : cc, T: T, bath: p.bath };
    return {
      params: p, f: f, Omega: Omega, kappa0: kappa0, couplingCapacitance: cc, admittance: reY, kappa: kappa, circuit: circuit,
      phi01Squared: phi01Squared, Splus: Splus, Sminus: Sminus, D: D, U: U, nbar: nbar, x: x, ratio: ratio,
      difference: difference, sum: sum, pe: pe, pg: 1 - pe, p0: p0, N0: N0, tEnd: tEnd, rateRatio: ratioOfRates,
      oscillatorRatio: kappa / Omega, twolevelRatio: sum / Omega,
      frames: { spectrumMax: sMax > 0 ? sMax * 1.1 : 1, dynamicsMax: yMax * 1.08, tEnd: DECAY_TIMES },
      series: {
        spectrum: [
          { id: 'thermal', label: 'At this temperature (solid)', role: 'primary', kind: 'line', width: 2.5, points: spectrumPts },
          { id: 'zero', label: 'At zero temperature (dashed)', role: 'reference', kind: 'line', width: 1.5, dash: '6 4', points: zeroPts },
          { id: 'downSample', label: 'Sample at +f sets D (dot)', role: 'secondary', kind: 'scatter', width: 4, points: [[p.frequency, Splus * 1e30]] },
          { id: 'upSample', label: 'Sample at −f sets U (dot)', role: 'accent', kind: 'scatter', width: 4, points: [[-p.frequency, Sminus * 1e30]] }
        ],
        dynamics: [
          { id: 'twolevel', label: 'Two-level excited population (solid)', role: 'primary', kind: 'line', width: 2.5, points: dynTwo },
          { id: 'oscillator', label: 'Oscillator mean occupation (dashed)', role: 'secondary', kind: 'line', width: 2.5, dash: '6 4', points: dynOsc },
          { id: 'bound', label: 'Two-level equilibrium bound 1/2 (long dash)', role: 'bound', kind: 'line', width: 1, dash: '12 5', points: bound }
        ]
      },
      annotations: { spectrum: [{ type: 'vline', x: p.frequency, role: 'secondary' }, { type: 'vline', x: -p.frequency, role: 'accent' }] },
      readouts: readouts
    };
  }
  function key(p) { return JSON.stringify(parameters(p)); }
  return {
    compute: compute, evaluate: compute, validate: validate, parameters: parameters, key: key,
    admittanceReal: admittanceReal, couplingCapacitance: couplingCapacitance, spectrum: spectrum, occupation: occupation,
    defaults: Object.freeze(defaults),
    constants: Object.freeze({ h: h, kB: kB, hbar: hbar, C_MODE: C_MODE, F_REF: F_REF, Z0: Z0, R_R: R_R, Q_R: Q_R,
      C_R: C_R, L_R: L_R, F_PLOT: F_PLOT, N_SPECTRUM: N_SPECTRUM, N_TIME: N_TIME, DECAY_TIMES: DECAY_TIMES,
      BATHS: BATHS.slice(), STARTS: STARTS.slice() })
  };
});

}).call(window);
(function(){
StudyLab.register('bath-to-rates', function mount(root, ctx) {
  'use strict';

  // A circuit drawing and two SDK plots. The first plot is the bath's ordered current spectrum against signed frequency, at the chosen temperature
  // (solid) and at zero temperature (dashed), with the two samples at +f and -f that set the downward and upward rates.
  // The second is the relaxation of a two-level system and of an oscillator from the same initial state in that bath,
  // with the two-level equilibrium bound of one half. The model returns every series, frame and readout in closed
  // form, so an update is one evaluation and two plot updates. Each curve differs in color, dash and width, and each
  // legend entry names its style, so color alone never separates two curves.

  const model = ctx.model;
  const layout = ctx.layout(root);
  ctx.controls.fromCard(layout.controls);

  // The circuit being solved, drawn above the plots: the mode (L and C_mode) and the chosen bath branch inside a
  // dashed box, with element symbols only, so that the drawing stays legible when it is scaled to a phone width. The
  // element values the model computes, and the bath temperature, are printed under it as text that wraps. Theme
  // variables only; the markup is rebuilt only when something it shows changes.
  const doc = root.ownerDocument || document;
  const W = 400, H = 156, TOP = 40, GND = 118, MID = 79, FONT = 16;
  const fmt = v => String(+v.toPrecision(4));
  const ink = 'fill="none" stroke="var(--text)" stroke-width="1.6" stroke-linecap="round" stroke-linejoin="round"';
  const wire = pts => `<path d="M${pts.map(q => q.join(' ')).join('L')}" ${ink}/>`;
  const dot = (x, y) => `<circle cx="${x}" cy="${y}" r="3" fill="var(--text)"/>`;
  const sym = (base, index) => base + (index ? `<tspan font-size="${FONT - 4}" dy="4">${index}</tspan>` : '');
  const label = (x, y, body, anchor = 'start', color = 'var(--text)') =>
    `<text x="${x}" y="${y}" text-anchor="${anchor}" fill="${color}" style="font:${FONT}px var(--sans)">${body}</text>`;
  const inductor = x => wire([[x, TOP], [x, MID - 20]]) +
    `<path d="M${x} ${MID - 20}${' a5 5 0 0 1 0 10'.repeat(4)}" ${ink}/>` + wire([[x, MID + 20], [x, GND]]);
  const capacitor = x => wire([[x, TOP], [x, MID - 5]]) + wire([[x - 14, MID - 5], [x + 14, MID - 5]]) +
    wire([[x - 14, MID + 5], [x + 14, MID + 5]]) + wire([[x, MID + 5], [x, GND]]);
  const resistor = x => wire([[x, TOP], [x, MID - 24], ...[0, 1, 2, 3, 4, 5].map(k => [x + (k % 2 ? -7 : 7), MID - 20 + 8 * k]),
    [x, MID + 24], [x, GND]]);
  const series = x => wire([[x - 4, TOP - 12], [x - 4, TOP + 12]]) + wire([[x + 4, TOP - 12], [x + 4, TOP + 12]]);
  // the line's input impedance, drawn as the impedance box of the module's circuit figures, not as a resistor
  const impedance = x => wire([[x, TOP], [x, MID - 14]]) +
    `<rect x="${x - 8}" y="${MID - 14}" width="16" height="28" ${ink}/>` + wire([[x, MID + 14], [x, GND]]);
  function schematicMarkup(c) {
    let bath, end;
    if (c.bath === 'resistor') {
      end = 300;
      bath = wire([[92, TOP], [end, TOP]]) + resistor(end) + label(end + 14, MID + 6, sym('R'));
    } else {
      bath = wire([[92, TOP], [196, TOP]]) + series(200) + label(200, TOP - 18, sym('C', 'κ'), 'middle');
      if (c.bath === 'line') {
        end = 300;
        bath += wire([[204, TOP], [end, TOP]]) + impedance(end) + label(end + 14, MID + 6, sym('Z', '0'));
      } else {
        end = 350;
        bath += wire([[204, TOP], [end, TOP]]) + resistor(244) + inductor(296) + capacitor(end) +
          dot(244, TOP) + dot(244, GND) + dot(296, TOP) + dot(296, GND) +
          label(256, MID + 6, sym('R', 'r')) + label(310, MID + 6, sym('L', 'r')) + label(370, MID + 6, sym('C', 'r'));
      }
    }
    const ground = wire([[58, GND], [58, GND + 8]]) + wire([[48, GND + 8], [68, GND + 8]]) +
      wire([[52, GND + 12], [64, GND + 12]]) + wire([[56, GND + 16], [60, GND + 16]]);
    return `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${W} ${H}" width="100%" role="img" ` +
      `aria-label="The circuit being solved" data-output="schematic" data-bath="${c.bath}" ` +
      `style="display:block;width:100%;max-width:440px;height:auto">` +
      `<rect x="168" y="4" width="${W - 172}" height="${H - 8}" rx="6" fill="none" stroke="var(--muted)" stroke-width="1" stroke-dasharray="5 4"/>` +
      wire([[24, TOP], [92, TOP]]) + wire([[24, GND], [end, GND]]) + inductor(24) + capacitor(92) + dot(92, TOP) + dot(92, GND) +
      ground + label(36, MID + 6, sym('L')) + label(114, MID + 6, sym('C', 'mode')) + bath +
      label(282, H - 12, 'bath', 'middle', 'var(--muted)') + '</svg>';
  }
  function valuesMarkup(c) {
    const head = `<i>L</i> = ${fmt(c.L * 1e9)} nH and <i>C</i><sub>mode</sub> = 100 fF; bath: `;
    const tail = ` at <i>T</i> = ${fmt(c.T)} K`;
    if (c.bath === 'resistor') return `${head}<i>R</i> = ${fmt(c.R * 1e-6)} MΩ${tail}`;
    const cc = `<i>C</i><sub>κ</sub> = ${fmt(c.Cc * 1e15)} fF`;
    if (c.bath === 'line') return `${head}${cc} to a line of <i>Z</i><sub>0</sub> = 50 Ω${tail}`;
    return `${head}${cc} to a resonator with <i>R</i><sub>r</sub> = 500 Ω and <i>Q</i><sub>r</sub> = 10, resonant at 5 GHz,${tail}`;
  }
  const scheme = doc.createElement('figure');
  scheme.className = 'lab-schematic';
  Object.assign(scheme.style, { margin: '15px 0', overflow: 'hidden' });
  const schemeTitle = doc.createElement('figcaption');
  schemeTitle.className = 'plot-title';
  const schemeOutput = ((ctx.card && ctx.card.outputs) || []).find(o => o.id === 'schematic');
  schemeTitle.textContent = schemeOutput ? schemeOutput.title : 'The circuit being solved';
  const schemeBody = doc.createElement('div');
  const schemeValues = doc.createElement('p');
  schemeValues.className = 'lab-schematic-values';
  Object.assign(schemeValues.style, { margin: '4px 0 0', fontSize: '13px', lineHeight: '1.6' });
  scheme.append(schemeTitle, schemeBody, schemeValues);
  layout.plots.appendChild(scheme);
  let schemeShown = null, valuesShown = null;

  const spectrumOpts = {
    title: 'Bath spectrum seen by the mode',
    x: { label: 'signed frequency ω/2π (GHz)', domain: [-model.constants.F_PLOT, model.constants.F_PLOT] },
    y: { label: 'ordered current spectrum (fA²/Hz)', domain: [0, 1] },
    legend: true
  };
  const dynamicsOpts = {
    title: 'Relaxation in this bath',
    x: { label: 'time (D−U)t, in oscillator decay times', domain: [0, model.constants.DECAY_TIMES] },
    y: { label: 'excited population or mean occupation', domain: [0, 1.08] },
    legend: true
  };
  const spectrumPlot = ctx.plot(layout.plots, spectrumOpts);
  const dynamicsPlot = ctx.plot(layout.plots, dynamicsOpts);
  ctx.notes(layout.notes, 'The dot at +f times |φ₀₁|²/ħ² is the downward rate D, and the dot at −f the upward rate U. ' +
    'The oscillator relaxes at D−U and the two-level system at D+U; at 5 GHz the three baths give the same rates.');

  function draw() {
    let r;
    try { r = model.compute(ctx.state.all()); }
    catch (error) { ctx.warn(layout.notes, error.message); return; }
    ctx.warn(layout.notes, null);
    spectrumOpts.y.domain = [0, r.frames.spectrumMax];
    dynamicsOpts.y.domain = [0, r.frames.dynamicsMax];
    const markup = schematicMarkup(r.circuit);
    if (markup !== schemeShown) { schemeBody.innerHTML = markup; schemeShown = markup; }
    const values = valuesMarkup(r.circuit);
    if (values !== valuesShown) { schemeValues.innerHTML = values; valuesShown = values; }
    spectrumPlot.update(r.series.spectrum, r.annotations.spectrum);
    dynamicsPlot.update(r.series.dynamics);
    ctx.readouts(layout.readouts, r.readouts);
  }
  const unsubscribe = ctx.state.onChange(draw);
  draw();
  return { destroy() { unsubscribe(); spectrumPlot.destroy(); dynamicsPlot.destroy(); scheme.remove(); } };
});

}).call(window);
