/* homodyne-snr: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['homodyne-snr'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // Homodyne detection with a real detector: the homodyne result of the page and the integrated records of the
  // panel on integrated records.
  //
  // The detector: wavelength lambda, quantum efficiency eta, responsivity R = eta e lambda/(h c) = eta e/(hbar omega_o)
  // with the photon energy hbar omega_o = h c/lambda. The load R_L at the temperature T adds the white current noise
  // of two-sided density S_II = 2 k_B T/R_L, which referred to optical power is S_N = S_II/R^2.
  //
  //   N_sig = P_sig T_int/(hbar omega_o)                    signal photons per record
  //   P_x   = 2 k_B T/(e R R_L)                             the crossover power
  //   SNR   = 4 eta N_sig P_LO/(P_LO + P_x)                 the homodyne result
  //   (h)   SNR ~ 4 P_LO P_sig T_int/S_N   for P_LO << P_x  (drawn dashed)
  //   (i)   SNR ~ 4 eta N_sig              for P_LO >> P_x  (drawn dotted)
  //
  // The records: K is the charge one record collects in T_int, in units of e: a photoelectron count plus the charge
  // of the load's noise. With a = eta P_LO T_int/(hbar omega_o), b = eta P_sig T_int/(hbar omega_o) and
  // q^2 = 2 k_B T T_int/(e^2 R_L), the count has the mean a with the signal off and a + 2 sqrt(a b) + b with it on
  // (the signal's own power kept), and the charge of the load is normal with mean 0 and variance q^2. Then
  //
  //   sigma_off = sqrt(a + q^2),   s_on = sqrt((a + 2 sqrt(a b) + b + q^2)/(a + q^2)),
  //   d_sim = (2 sqrt(a b) + b)/sigma_off,   SNR_sim = SNR (1 + sqrt(P_sig/P_LO)/2)^2 = d_sim^2,
  //
  // and the records are plotted as (K - a)/sigma_off. A count of mean mu is drawn from the exact Poisson law by the
  // multiplication of uniforms when mu <= 100, and otherwise as a normal draw of mean mu and variance mu, rounded to
  // an integer and clipped at 0. Uniforms come from mulberry32 restarted with the seed at every call of simulate();
  // normals by Box-Muller, two uniforms each. For each of the n records without the signal and then each of the n
  // records with it, the count is drawn first and then the charge of the load.
  //
  // Units at the controls: LO power in mW, signal power in pW, integration time in us, the load in ohm and K,
  // the wavelength in nm. Pure arithmetic apart from the seeded draws: no DOM, no storage, no clock.

  // The method's numbers, each a top-level constant
  const CURVE_POINTS = 241;
  const RECORDS = 4000;
  const POISSON_EXACT_MAX = 100;
  const SEED = 34;
  const CHARGE_E = 1.602176634e-19;
  const PLANCK_H = 6.62607015e-34;
  const BOLTZMANN_K = 1.380649e-23;
  const LIGHT_C = 299792458;
  const BIN_MIN = 0.25;
  const BIN_COUNT = 120;
  const FRAME_SPREADS = 5;
  const DENSITY_HEADROOM = 1.1;
  const HBAR = PLANCK_H / (2 * Math.PI);

  const MINUS = '−';
  const TWO_PI = 2 * Math.PI;
  const TWO_32 = 4294967296;
  // Units of the controls, in SI
  const NM = 1e-9, MW = 1e-3, PW = 1e-12, US = 1e-6;

  const IDS = Object.freeze(['wavelength', 'eta', 'plo', 'psig', 'tint', 'rload', 'tload', 'records']);
  const NUMERIC = Object.freeze(['eta', 'plo', 'psig', 'tint', 'rload', 'tload']);
  const WAVELENGTHS = Object.freeze([780, 1064, 1550]);                    // nm
  const RANGES = Object.freeze({
    eta: Object.freeze([0.05, 1]),
    plo: Object.freeze([1e-6, 1e3]),                                       // mW
    psig: Object.freeze([1e-3, 10]),                                       // pW
    tint: Object.freeze([1e-3, 1e3]),                                      // us
    rload: Object.freeze([10, 1e5]),                                       // ohm
    tload: Object.freeze([4, 400])                                         // K
  });
  const DEFAULTS = Object.freeze({ wavelength: 780, eta: 0.874, plo: 1, psig: 1, tint: 1, rload: 50, tload: 300, records: true });
  // The upper plot's abscissa in decades of mW: 1e-6 to 1e3
  const LO_DECADES = Object.freeze([-6, 3]);

  const READOUTS = Object.freeze([
    ['r-responsivity', 'Responsivity $\\mathcal R$'],
    ['r-photons', 'Signal photons per record $N_\\mathrm{sig}$'],
    ['r-snr', 'SNR'],
    ['r-snr-limit', 'Shot-noise limit $4\\eta N_\\mathrm{sig}$'],
    ['r-fraction', 'Share of the limit'],
    ['r-crossover', 'Crossover power $P_\\times$'],
    ['r-mc-mean', 'Simulated separation'],
    ['r-mc-spread', 'Simulated spread, signal off'],
    ['r-mc-snr', 'Simulated SNR']
  ]);
  const READOUT_IDS = Object.freeze(READOUTS.map(r => r[0]));
  const READOUT_LABELS = Object.freeze(Object.fromEntries(READOUTS));
  const READOUT_UNITS = Object.freeze({ 'r-responsivity': { units: 'A/W' }, 'r-crossover': { units: 'mW' },
    'r-mc-mean': { units_tex: '\\sigma_\\mathrm{off}' }, 'r-mc-spread': { units_tex: '\\sigma_\\mathrm{off}' } });
  const OFF_TEXT = 'off';
  // Readouts: four significant figures, in scientific form below 1e-2 and above 1e4
  const SCIENTIFIC_BELOW = 1e-2, SCIENTIFIC_ABOVE = 1e4, DIGITS = 4;

  // ---------------------------------------------------------------------------
  // Parameters
  // ---------------------------------------------------------------------------

  // Card values, checked: TypeError for a value of the wrong kind, RangeError outside the range or an unknown key
  function parameters(params) {
    if (params === null || typeof params !== 'object') throw new TypeError('parameters must be an object');
    for (const key of Object.keys(params)) if (!Object.hasOwn(DEFAULTS, key)) throw new RangeError(`Unknown parameter ${key}`);
    const p = { ...DEFAULTS, ...params };
    if (!WAVELENGTHS.includes(p.wavelength)) throw new RangeError(`wavelength must be 780, 1064 or 1550 nm, not ${p.wavelength}`);
    if (typeof p.records !== 'boolean') throw new TypeError('records must be true or false');
    for (const key of NUMERIC) {
      const v = p[key];
      if (typeof v !== 'number' || !Number.isFinite(v)) throw new TypeError(`${key} must be a finite number`);
      if (v < RANGES[key][0] || v > RANGES[key][1]) throw new RangeError(`${key} must lie in [${RANGES[key][0]}, ${RANGES[key][1]}], not ${v}`);
    }
    return { wavelength: p.wavelength, eta: p.eta, plo: p.plo, psig: p.psig, tint: p.tint, rload: p.rload, tload: p.tload, records: p.records };
  }
  // The key of the records: every parameter but the toggle, to the last bit
  const recordKey = s => [s.wavelength, s.eta, s.plo, s.psig, s.tint, s.rload, s.tload].map(String).join('|');

  // ---------------------------------------------------------------------------
  // The homodyne result and the predicted records
  // ---------------------------------------------------------------------------

  // The physics at checked parameters, in SI units unless named otherwise
  function physics(s) {
    const lambda = s.wavelength * NM, photon = PLANCK_H * LIGHT_C / lambda;   // hbar omega_o in J
    const pLO = s.plo * MW, pSig = s.psig * PW, tInt = s.tint * US;
    const responsivity = s.eta * CHARGE_E * lambda / (PLANCK_H * LIGHT_C); // A/W
    const nSig = pSig * tInt / photon;
    const limit = 4 * s.eta * nSig;
    const sII = 2 * BOLTZMANN_K * s.tload / s.rload;                        // A^2/Hz, two-sided
    const sN = sII / (responsivity * responsivity);                         // W^2/Hz, referred to optical power
    const crossover = sII / (CHARGE_E * responsivity);                      // W: 2 k_B T/(e R R_L)
    const fraction = pLO / (pLO + crossover);
    const snr = limit * fraction;
    // the panel on integrated records
    const a = s.eta * pLO * tInt / photon, b = s.eta * pSig * tInt / photon;
    const q2 = 2 * BOLTZMANN_K * s.tload * tInt / (CHARGE_E * CHARGE_E * s.rload);
    const cross = 2 * Math.sqrt(a * b);
    const muOff = a, muOn = a + cross + b;
    const varOff = a + q2, sigmaOff = Math.sqrt(varOff);
    const dSim = (cross + b) / sigmaOff;
    const sOn = Math.sqrt((muOn + q2) / varOff);
    const snrSimExpected = snr * (1 + 0.5 * Math.sqrt(pSig / pLO)) ** 2;
    return { lambda, photon, omega: photon / HBAR, pLO, pSig, tInt, responsivity, nSig, limit, sII, sN, crossover, crossoverMW: crossover / MW,
      fraction, snr, a, b, q2, q: Math.sqrt(q2), muOff, muOn, varOff, sigmaOff, dSim, sOn, snrSimExpected };
  }
  // The SNR at an LO power in mW, the other parameters fixed
  function snrAt(ph, ploMW) {
    const pLO = ploMW * MW;
    return ph.limit * pLO / (pLO + ph.crossover);
  }
  // The line (h), 4 P_LO P_sig T_int/S_N, at an LO power in mW
  function limitH(ph, ploMW) {
    return 4 * ploMW * MW * ph.pSig * ph.tInt / ph.sN;
  }
  // The LO powers of the curve, in mW: 241 points logarithmic from 1e-6 to 1e3 mW, the ends exactly the range's
  function curvePowers() {
    const out = new Float64Array(CURVE_POINTS), [lo, hi] = LO_DECADES;
    for (let k = 0; k < CURVE_POINTS; k++) out[k] = 10 ** (lo + (hi - lo) * k / (CURVE_POINTS - 1));
    out[0] = RANGES.plo[0]; out[CURVE_POINTS - 1] = RANGES.plo[1];
    return out;
  }
  const CURVE_POWERS = curvePowers();

  // The upper frame, in decades: the abscissa from 1e-6 to 1e3 mW; the ordinate from the decade at or below the
  // curve's value at the smallest LO power to one decade above the decade of the limit. Neither edge depends on
  // the LO power.
  function upperFrame(ph) {
    const snrMin = snrAt(ph, RANGES.plo[0]);
    return { x: LO_DECADES.slice(), y: [Math.floor(Math.log10(snrMin)), Math.ceil(Math.log10(ph.limit)) + 1], snrMin };
  }
  // The lower frame, in units of sigma_off: from -5 to the larger of 5 and the whole number at or above the
  // predicted on mean plus five predicted spreads; bins of width max(0.25, w/120)
  function lowerFrame(ph) {
    const x0 = -FRAME_SPREADS, x1 = Math.max(FRAME_SPREADS, Math.ceil(ph.dSim + FRAME_SPREADS * ph.sOn));
    const width = x1 - x0, bin = Math.max(BIN_MIN, width / BIN_COUNT), bins = Math.round(width / bin);
    return { x: [x0, x1], width, bin, bins };
  }

  // The update of the formulas: the readout values, the curve, the two limits, the mark at P_x, the dot and both frames
  function compute(params = {}) {
    const s = parameters(params), ph = physics(s);
    const upper = upperFrame(ph), top = 10 ** upper.y[1];
    const curve = Array.from(CURVE_POWERS, x => [x, snrAt(ph, x)]);
    // (h) is a straight line of slope one on the logarithmic axes; it is cut where it meets the top of the frame
    const x0 = RANGES.plo[0], cut = top * ph.crossoverMW / ph.limit;
    const h = cut < RANGES.plo[1] ? [[x0, limitH(ph, x0)], [cut, top]] : [[x0, limitH(ph, x0)], [RANGES.plo[1], limitH(ph, RANGES.plo[1])]];
    return {
      params: s, key: recordKey(s), physics: ph,
      values: { responsivity: ph.responsivity, nSig: ph.nSig, snr: ph.snr, limit: ph.limit, fraction: ph.fraction, crossoverMW: ph.crossoverMW,
        a: ph.a, b: ph.b, q2: ph.q2, sigmaOff: ph.sigmaOff, dSim: ph.dSim, sOn: ph.sOn, snrSimExpected: ph.snrSimExpected, muOff: ph.muOff, muOn: ph.muOn },
      plots: {
        upper: { frame: upper, curve, limitH: h, hCut: cut < RANGES.plo[1], limitI: ph.limit, mark: ph.crossoverMW, dot: [s.plo, ph.snr] },
        lower: { frame: lowerFrame(ph) }
      }
    };
  }

  // ---------------------------------------------------------------------------
  // Random draws
  // ---------------------------------------------------------------------------

  // mulberry32: a 32-bit state advanced by 0x6D2B79F5, mixed, returned in [0, 1)
  function mulberry32(seed) {
    let a = seed >>> 0;
    return function rand() {
      a = (a + 0x6D2B79F5) | 0;
      let t = Math.imul(a ^ (a >>> 15), 1 | a);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
      return ((t ^ (t >>> 14)) >>> 0) / TWO_32;
    };
  }
  // Box-Muller from two uniforms: u1 = 1 - rand() lies in (0, 1], so the logarithm is finite
  function normal(rand) {
    const u1 = 1 - rand(), u2 = rand();
    return Math.sqrt(-2 * Math.log(u1)) * Math.cos(TWO_PI * u2);
  }
  // The branch of a count of mean mu: the exact Poisson law up to a mean of 100, the rounded normal law above
  const countBranch = mu => (mu <= POISSON_EXACT_MAX ? 'poisson' : 'normal');
  // A count of mean mu: by the multiplication of uniforms up to the product's first fall to exp(-mu) or below,
  // or a normal draw of mean and variance mu rounded to an integer and clipped at 0 (never a negative zero)
  function drawCount(mu, rand) {
    if (!(mu >= 0) || !Number.isFinite(mu)) throw new RangeError('a count needs a finite mean at or above 0');
    if (mu <= POISSON_EXACT_MAX) {
      const floor = Math.exp(-mu);
      let k = 0, prod = rand();
      while (prod > floor) { k++; prod *= rand(); }
      return k;
    }
    const x = Math.round(mu + Math.sqrt(mu) * normal(rand));
    return x > 0 ? x : 0;
  }

  // ---------------------------------------------------------------------------
  // The records and their histograms
  // ---------------------------------------------------------------------------

  // Sample mean and variance (denominator n - 1) of an array
  function moments(xs) {
    let m = 0;
    for (let i = 0; i < xs.length; i++) m += xs[i];
    m /= xs.length;
    let v = 0;
    for (let i = 0; i < xs.length; i++) { const d = xs[i] - m; v += d * d; }
    return { mean: m, variance: v / (xs.length - 1) };
  }
  // The histograms of both populations on the lower frame: a record beyond an edge is counted in the outermost bin
  // on its side and in the number outside on that side; each histogram has unit area
  function histograms(off, on, frame) {
    const [x0, x1] = frame.x, bw = frame.bin, nb = frame.bins;
    const outside = { left: 0, right: 0 };
    const count = xs => {
      const c = new Float64Array(nb);
      for (let i = 0; i < xs.length; i++) {
        const x = xs[i];
        let j;
        if (x < x0) { j = 0; outside.left++; }
        else if (x > x1) { j = nb - 1; outside.right++; }
        else j = Math.min(nb - 1, Math.floor((x - x0) / bw));
        c[j]++;
      }
      return c;
    };
    const cOff = count(off), cOn = count(on);
    const dOff = Array.from(cOff, c => c / (off.length * bw)), dOn = Array.from(cOn, c => c / (on.length * bw));
    let tallest = 0;
    for (const d of [dOff, dOn]) for (const v of d) if (v > tallest) tallest = v;
    return { edges: Array.from({ length: nb + 1 }, (_, j) => (j === nb ? x1 : x0 + j * bw)), off: dOff, on: dOn, counts: { off: Array.from(cOff), on: Array.from(cOn) },
      outside, tallest, yMax: DENSITY_HEADROOM * tallest };
  }

  // n records without the signal and n with it, in units of sigma_off about the predicted off mean, with their
  // statistics and histograms; the view passes n = 4000 and the seed 34, the checks may pass others
  function simulate(params = {}, n = RECORDS, seed = SEED) {
    if (!Number.isInteger(n) || n < 2) throw new RangeError('n must be a whole number of at least 2');
    if (!Number.isInteger(seed)) throw new RangeError('the seed must be a whole number');
    const s = parameters(params), ph = physics(s), frame = lowerFrame(ph), rand = mulberry32(seed);
    const off = new Float64Array(n), on = new Float64Array(n);
    for (let i = 0; i < n; i++) { const k = drawCount(ph.muOff, rand); off[i] = ((k - ph.a) + ph.q * normal(rand)) / ph.sigmaOff; }
    for (let i = 0; i < n; i++) { const k = drawCount(ph.muOn, rand); on[i] = ((k - ph.a) + ph.q * normal(rand)) / ph.sigmaOff; }
    const mOff = moments(off), mOn = moments(on);
    const separation = mOn.mean - mOff.mean;
    return {
      key: recordKey(s), n, seed, off, on,
      branches: { off: countBranch(ph.muOff), on: countBranch(ph.muOn) },
      predicted: { a: ph.a, b: ph.b, q2: ph.q2, sigmaOff: ph.sigmaOff, dSim: ph.dSim, sOn: ph.sOn, muOff: ph.muOff, muOn: ph.muOn, snrSimExpected: ph.snrSimExpected },
      stats: { meanOff: mOff.mean, meanOn: mOn.mean, varOff: mOff.variance, varOn: mOn.variance, separation, spread: Math.sqrt(mOff.variance), snr: separation * separation / mOff.variance },
      frame, histograms: histograms(off, on, frame)
    };
  }

  // ---------------------------------------------------------------------------
  // Formats: U+2212 for negatives, never a negative zero; a value of exactly one prints "1"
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
  // A change: three significant figures, scientific below 1e-3 so that no change rounds to zero; a change below
  // the floor of 1e-12 is not resolved and prints as that bound
  const CHANGE_FLOOR = 1e-12;
  function formatChange(value) {
    if (!Number.isFinite(value) || value < 0) throw new RangeError('formatChange needs a finite nonnegative value');
    if (value < CHANGE_FLOOR) return `$<10^{${MINUS}12}$`;
    return value < 1e-3 ? formatScientific(value, 3) : formatSignificant(value, 3);
  }
  // A readout: four significant figures, scientific below 1e-2 and above 1e4 in magnitude
  function formatReadout(value) {
    if (!Number.isFinite(value)) throw new RangeError('a readout needs a finite value');
    if (value === 0) return '0';
    const m = Math.abs(value);
    return m < SCIENTIFIC_BELOW || m > SCIENTIFIC_ABOVE ? formatScientific(value, DIGITS) : formatSignificant(value, DIGITS);
  }

  // The nine readouts in their order; the three simulated ones read "off" without records
  function readouts(c, sim) {
    const v = c.values, st = sim ? sim.stats : null;
    const text = {
      'r-responsivity': formatReadout(v.responsivity), 'r-photons': formatReadout(v.nSig), 'r-snr': formatReadout(v.snr),
      'r-snr-limit': formatReadout(v.limit), 'r-fraction': formatReadout(v.fraction), 'r-crossover': formatReadout(v.crossoverMW),
      'r-mc-mean': st ? formatReadout(st.separation) : OFF_TEXT, 'r-mc-spread': st ? formatReadout(st.spread) : OFF_TEXT, 'r-mc-snr': st ? formatReadout(st.snr) : OFF_TEXT
    };
    return READOUT_IDS.map(id => {
      const item = { id, label: READOUT_LABELS[id], value: text[id] };
      if (READOUT_UNITS[id] && text[id] !== OFF_TEXT) Object.assign(item, READOUT_UNITS[id]);
      return item;
    });
  }

  // One complete update: the formulas, and the records when Simulate records is on, reused from `cache` (the
  // records of a previous update) when every parameter but the toggle is the same; the records of the result are
  // the cache for the next update, kept while the toggle is off
  function update(params = {}, cache = null) {
    const c = compute(params);
    let records = cache && cache.key === c.key ? cache : null;
    if (c.params.records && !records) records = simulate(c.params, RECORDS, SEED);
    const sim = c.params.records ? records : null;
    return { ...c, sim, cache: records, readouts: readouts(c, sim) };
  }

  return {
    CURVE_POINTS, RECORDS, POISSON_EXACT_MAX, SEED, CHARGE_E, PLANCK_H, BOLTZMANN_K, LIGHT_C, BIN_MIN, BIN_COUNT, FRAME_SPREADS, DENSITY_HEADROOM, HBAR,
    MINUS, NM, MW, PW, US, IDS, NUMERIC, WAVELENGTHS, RANGES, DEFAULTS, LO_DECADES, CURVE_POWERS,
    READOUTS, READOUT_IDS, READOUT_LABELS, READOUT_UNITS, OFF_TEXT, SCIENTIFIC_BELOW, SCIENTIFIC_ABOVE, DIGITS, CHANGE_FLOOR,
    parameters, recordKey, physics, snrAt, limitH, upperFrame, lowerFrame, compute,
    mulberry32, normal, countBranch, drawCount, moments, histograms, simulate,
    formatScientific, formatSignificant, formatDecimals, formatChange, formatReadout, readouts, update
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // Two plots, stacked, each its own SVG with its title, its legend between the title and the frame, the frame, the
  // ticks and the axis titles. The upper plot: the SNR against the LO power on logarithmic axes, the SNR plot-primary
  // solid 2 px, the low-power limit (h) plot-reference dashed (7 4), the shot-noise limit (i) plot-bound in round
  // dots (0 4, 2.5 px), a vertical mark at the crossover power in muted with its label at the top of the mark,
  // inside the frame on the side away from the nearer edge, and a plot-accent dot at the current setting with its
  // label. The lower plot: the histograms of the records as step outlines, the records without the signal
  // plot-secondary dashed (5 3) and those with it plot-primary solid, each with a vertical line at its sample mean
  // in its own paint and pattern, so that color alone never tells the two apart; the number of records beyond an
  // edge is written in that upper corner of the frame. With Simulate records off the lower frame holds a note.
  //
  // Geometry. Below a plot width of WIDE_FROM px each SVG is PLOT_WIDTH = 335 units wide, drawn at most 335 px
  // wide and scaled down to its cell (the 302 px of the 360 px page, where the 13.5-unit text, scripts included,
  // renders at 12.2 px),
  // with the legend in two rows; from WIDE_FROM px it is drawn one unit per pixel at the cell's width, at most
  // WIDE_MAX, with 12-unit text and the legend in one row. Fixed frames: the upper abscissa from 1e-6 to 1e3 mW,
  // its ordinate from the model's frame, which moves only by whole decades and never with the LO power; the lower
  // abscissa from the model's frame and its ordinate from 0 to 1.1 times the tallest bin.

  const PLOT_WIDTH = 335;                              // units: the SVG of a narrow layout
  const WIDE_FROM = 400;                               // px of plot width from which the wide layout applies
  const WIDE_MAX = 520;                                // units: the widest SVG
  const SVG_NS = 'http://www.w3.org/2000/svg';
  const MINUS = '\u2212';
  const SCRIPT = 1;                                    // scripts at the full text size: no plot text under 12 px
  const SUB = 0.3, SUP = 0.42;                         // the shift of a subscript and a superscript, in units of the text size
  const GAP = 3;                                       // units: the least clearance between two text boxes
  const DOT_R = 4.5;
  // units from the frame's left edge to the end of an ordinate numeral: the dot (DOT_R and its 0.75 stroke) at the
  // frame's lower left corner clears the lowest numeral by GAP
  const Y_TICK_GAP = 9;
  // The baseline of the abscissa's numerals below the frame, in units of the text size (plus GAP): low enough that a
  // raised exponent clears the ordinate's lowest numeral, which is centered on the frame's lower edge
  const TICK_DROP = 2.02;
  // The box of a rendered line of text, from the measured boxes of the page's sans-serif face: its top 1.0 and its
  // bottom 0.25 of the size from the baseline
  const ASCENT = 1.0, DESCENT = 0.25;
  const NARROW = Object.freeze({ font: 13.5, left: 77, right: 17, title: 16, rows: 2, frameHeight: 160 });
  const WIDE = Object.freeze({ font: 12, left: 71, right: 17, title: 15, rows: 1, frameHeight: 190 });

  const STYLES = Object.freeze({
    snr: Object.freeze({ role: 'primary', dash: null, width: 2, legend: 'SNR' }),
    limitH: Object.freeze({ role: 'reference', dash: '7 4', width: 2, legend: 'limit (h)' }),
    limitI: Object.freeze({ role: 'bound', dash: '0 4', width: 2.5, cap: 'round', legend: 'limit (i)' }),
    mark: Object.freeze({ paint: 'var(--muted)', dash: null, width: 1.25, legend: null }),
    off: Object.freeze({ role: 'secondary', dash: '5 3', width: 2, legend: 'signal off' }),
    on: Object.freeze({ role: 'primary', dash: null, width: 2, legend: 'signal on' }),
    meanOff: Object.freeze({ role: 'secondary', dash: '5 3', width: 1.5, legend: null }),
    meanOn: Object.freeze({ role: 'primary', dash: null, width: 1.5, legend: null })
  });
  const paintOf = s => s.paint || `var(--plot-${s.role})`;
  const PLOTS = Object.freeze([
    Object.freeze({ id: 'snr-against-lo', title: 'SNR against LO power', xTitle: 'LO power (mW)', yTitle: 'SNR', legend: Object.freeze([['snr', 'limitH'], ['limitI']]) }),
    Object.freeze({ id: 'simulated-records', title: 'Simulated records', xTitle: 'Record minus off mean, in units of {i:\u03c3}_{off}', yTitle: 'Probability density', legend: Object.freeze([['off'], ['on']]) })
  ]);
  const LABELS = Object.freeze({ crossover: '{i:P}_{\u00d7}', dot: 'current setting', outside: k => `${k} outside`, noRecords: 'Records not simulated' });

  const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
  const r2 = v => String(Math.round(v * 100) / 100 + 0);

  // Text with italic runs and scripts: "{i:P}_{x}" is an italic P with the subscript x, "10^{-6}" is 10 with the
  // superscript -6; scripts are set at SCRIPT of the size
  function runs(s) {
    const out = [], re = /\{i:([^}]*)\}|([_^])\{([^}]*)\}/g;
    let last = 0, m;
    while ((m = re.exec(s))) {
      if (m.index > last) out.push({ text: s.slice(last, m.index), shift: 0, italic: false, script: false });
      if (m[1] !== undefined) out.push({ text: m[1], shift: 0, italic: true, script: false });
      else out.push({ text: m[3], shift: m[2] === '_' ? SUB : -SUP, italic: false, script: true });
      last = re.lastIndex;
    }
    if (last < s.length) out.push({ text: s.slice(last), shift: 0, italic: false, script: false });
    return out;
  }
  const plainText = s => runs(s).map(r => r.text).join('');
  function svgText(s, size) {
    let shift = 0, out = '';
    for (const r of runs(s)) {
      const dy = r2((r.shift - shift) * size);
      shift = r.shift;
      const attrs = (dy !== '0' ? ` dy="${dy}"` : '') + (r.italic ? ' font-style="italic"' : '') + (r.script ? ` font-size="${r2(size * SCRIPT)}"` : '');
      out += attrs ? `<tspan${attrs}>${esc(r.text)}</tspan>` : esc(r.text);
    }
    return out;
  }
  // The advance of a text, an estimate from the widths of a sans-serif face with a 10 percent margin
  const ADVANCE = { ' ': 0.28, '.': 0.28, ',': 0.28, '(': 0.34, ')': 0.34, '\u2212': 0.59, '-': 0.34, '/': 0.28, '\u00d7': 0.59, '\u03c3': 0.59,
    i: 0.23, l: 0.23, f: 0.31, t: 0.31, r: 0.36, j: 0.23, m: 0.86, w: 0.75, I: 0.28, M: 0.86, W: 0.95 };
  const advance = c => (Object.hasOwn(ADVANCE, c) ? ADVANCE[c] : /[0-9]/.test(c) ? 0.6 : /[A-Z]/.test(c) ? 0.73 : 0.57);
  function textWidth(s, size, bold = false) {
    let w = 0;
    for (const r of runs(s)) for (const c of r.text) w += advance(c) * (r.script ? SCRIPT : 1);
    return w * size * 1.1 * (bold ? 1.06 : 1);
  }
  // The box of a text: ascent 0.8 and descent 0.25 of the size, widened by its scripts
  function textBox(s, x, y, anchor, size, kind, bold = false) {
    const w = textWidth(s, size, bold), x0 = anchor === 'end' ? x - w : anchor === 'middle' ? x - w / 2 : x;
    let y0 = y - ASCENT * size, y1 = y + DESCENT * size;
    for (const r of runs(s)) if (r.script) { y0 = Math.min(y0, y + r.shift * size - ASCENT * size * SCRIPT); y1 = Math.max(y1, y + r.shift * size + DESCENT * size * SCRIPT); }
    return { kind, text: plainText(s), x0, x1: x0 + w, y0, y1 };
  }
  function textMarkup(s, x, y, anchor, size, fill, extra = '') {
    return `<text x="${r2(x)}" y="${r2(y)}" text-anchor="${anchor}" font-size="${size}" fill="${fill}"${extra}>${svgText(s, size)}</text>`;
  }

  // Tick numerals: "0" for zero, U+2212 for negatives, the shortest decimal otherwise
  function tickText(v) {
    if (v === 0) return '0';
    const s = String(Number(Math.abs(v).toPrecision(12)));
    return v < 0 ? MINUS + s : s;
  }
  // A decade 10^p: "1" for p = 0, "10" for p = 1, otherwise 10 with the exponent raised
  const decadeText = p => (p === 0 ? '1' : p === 1 ? '10' : `10^{${p < 0 ? MINUS : ''}${Math.abs(p)}}`);
  // A step of 1, 2 or 5 times a power of ten with at most `most` steps across the span
  function niceStep(span, most) {
    const base = 10 ** Math.floor(Math.log10(span / most));
    for (const m of [1, 2, 5, 10]) if (span / (m * base) <= most + 1e-9) return m * base;
    return 10 * base;
  }
  const multiples = (lo, hi, step) => { const out = []; for (let k = Math.ceil(lo / step - 1e-9); k * step <= hi + 1e-9 * step; k++) out.push(Number((k * step).toPrecision(12)) + 0); return out; };

  // The axes of a plot for an update: domains in plotted coordinates (decades on the logarithmic axes), ticks with
  // their labels, and the grid
  function axesSpec(id, r) {
    if (id === 'snr-against-lo') {
      const f = r.plots.upper.frame, decades = f.y[1] - f.y[0], step = decades <= 6 ? 1 : 2;
      const yGrid = [], yTicks = [];
      for (let p = f.y[0]; p <= f.y[1]; p++) { yGrid.push(p); if (((p % step) + step) % step === 0) yTicks.push([p, decadeText(p)]); }
      const xGrid = [];
      for (let p = f.x[0]; p <= f.x[1]; p++) xGrid.push(p);
      return { x: f.x.slice(), y: f.y.slice(), xGrid, yGrid, xTicks: [-6, -3, 0, 3].map(p => [p, decadeText(p)]), yTicks };
    }
    const f = r.plots.lower.frame, step = niceStep(f.width, 6), xs = multiples(f.x[0], f.x[1], step);
    const yMax = r.sim ? r.sim.histograms.yMax : 1, ystep = niceStep(yMax, 5), ys = multiples(0, yMax, ystep);
    return { x: f.x.slice(), y: [0, yMax], xGrid: xs, yGrid: ys, xTicks: xs.map(v => [v, tickText(v)]), yTicks: ys.map(v => [v, tickText(v)]) };
  }

  // The geometry of a plot of width W units in a layout
  function geometryFor(W, L) {
    const F = L.font, legendTop = L.title + 1.6 * F, rowStep = 1.5 * F;
    // the frame below the last legend row by enough that the raised exponent of the top decade's numeral clears it
    const top = Math.round(legendTop + (L.rows - 1) * rowStep + 1.4 * F + GAP + 1);
    const left = L.left, right = W - L.right, fw = right - left, fh = L.frameHeight, bottom = top + fh;
    return { W, F, L, legendRows: Array.from({ length: L.rows }, (_, k) => legendTop + k * rowStep), left, right, top, bottom, fw, fh,
      xTickY: bottom + TICK_DROP * F + GAP, xTitleY: bottom + (TICK_DROP + 1.55) * F + GAP, height: Math.round(bottom + (TICK_DROP + 2.15) * F + GAP) };
  }
  function frameMap(g, axes) {
    const [x0, x1] = axes.x, [y0, y1] = axes.y;
    return { X: v => g.left + g.fw * (v - x0) / (x1 - x0), Y: v => g.bottom - g.fh * (v - y0) / (y1 - y0) };
  }

  // A label inside a frame stands on a halo of the panel's color, so that a line passing under it does not cross
  // its letters
  const HALO = ' stroke="var(--panel)" stroke-width="3" stroke-linejoin="round" paint-order="stroke"';
  const strokeAttrs = s => `stroke="${paintOf(s)}" stroke-width="${s.width}" fill="none"${s.dash ? ` stroke-dasharray="${s.dash}"` : ''}${s.cap ? ` stroke-linecap="${s.cap}"` : ''}`;
  const series = (id, d) => `<g class="plot-series" data-series="${id}" ${strokeAttrs(STYLES[id])}><path d="${d}"/></g>`;

  // The title, the legend, the frame, the grid, the ticks and the axis titles, with the box of every text
  function chrome(spec, g, axes, map, showAxes) {
    const F = g.F, boxes = [];
    let s = textMarkup(spec.title, 4, g.L.title, 'start', F, 'var(--text)', ' font-weight="600" data-text="title"');
    boxes.push(textBox(spec.title, 4, g.L.title, 'start', F, 'title', true));
    if (showAxes) {
      // the legend: each entry a sample of its line and its name; the rows of the layout between the title and the frame
      const rows = g.L.rows === 1 ? [spec.legend.flat()] : spec.legend;
      rows.forEach((row, k) => {
        const y = g.legendRows[k];
        let x = 4;
        for (const id of row) {
          const st = STYLES[id];
          s += `<g data-legend="${id}"><path d="M${r2(x)} ${r2(y - 0.3 * F)}H${r2(x + 22)}" ${strokeAttrs(st)}/>`;
          s += textMarkup(st.legend, x + 27, y, 'start', F, 'var(--text)') + '</g>';
          boxes.push(textBox(st.legend, x + 27, y, 'start', F, 'legend'));
          x += 27 + textWidth(st.legend, F) + 16;
        }
      });
      s += '<g class="plot-grid-lines">';
      for (const v of axes.xGrid) s += `<path d="M${r2(map.X(v))} ${g.top}V${g.bottom}" class="plot-grid" fill="none"/>`;
      for (const v of axes.yGrid) s += `<path d="M${g.left} ${r2(map.Y(v))}H${g.right}" class="plot-grid" fill="none"/>`;
      s += '</g>';
      for (const [v, text] of axes.xTicks) {
        const x = map.X(v);
        s += textMarkup(text, x, g.xTickY, 'middle', F, 'var(--muted)', ' data-tick="x"');
        boxes.push(textBox(text, x, g.xTickY, 'middle', F, 'tick'));
      }
      for (const [v, text] of axes.yTicks) {
        const y = map.Y(v) + 0.33 * F;
        s += textMarkup(text, g.left - Y_TICK_GAP, y, 'end', F, 'var(--muted)', ' data-tick="y"');
        boxes.push(textBox(text, g.left - Y_TICK_GAP, y, 'end', F, 'tick'));
      }
      // the x title centered under the frame, moved inward where it would leave the SVG
      const wx = textWidth(spec.xTitle, F), cx = Math.min(g.W - 4 - wx / 2, Math.max(4 + wx / 2, g.left + g.fw / 2));
      s += textMarkup(spec.xTitle, cx, g.xTitleY, 'middle', F, 'var(--muted)', ' data-axis="x"');
      boxes.push(textBox(spec.xTitle, cx, g.xTitleY, 'middle', F, 'axis'));
      const yx = Math.round(ASCENT * F + 2.5), mid = (g.top + g.bottom) / 2, wy = textWidth(spec.yTitle, F);
      s += `<text x="0" y="0" text-anchor="middle" font-size="${F}" fill="var(--muted)" data-axis="y" transform="translate(${yx} ${r2(mid)}) rotate(-90)">${svgText(spec.yTitle, F)}</text>`;
      // rotated by -90 degrees: the text runs upward, its ascent to the left of x = yx and its descent to the right
      boxes.push({ kind: 'axis', text: plainText(spec.yTitle), x0: yx - ASCENT * F, x1: yx + DESCENT * F, y0: mid - wy / 2, y1: mid + wy / 2 });
    }
    s += `<path d="M${g.left} ${g.top}V${g.bottom}H${g.right}V${g.top}Z" stroke="var(--muted)" stroke-width="1" fill="none" data-frame="${spec.id}"/>`;
    return { markup: s, boxes };
  }

  // The upper plot
  function upperMarkup(spec, g, r) {
    const P = r.plots.upper, axes = axesSpec(spec.id, r), map = frameMap(g, axes), F = g.F;
    const X = v => map.X(Math.log10(v)), Y = v => map.Y(Math.log10(v));
    const ch = chrome(spec, g, axes, map, true), boxes = ch.boxes;
    let body = '';
    body += series('limitI', `M${g.left} ${r2(Y(P.limitI))}H${g.right}`);
    body += series('limitH', P.limitH.map(([x, y], i) => `${i ? 'L' : 'M'}${r2(X(x))} ${r2(Y(y))}`).join(''));
    body += series('snr', P.curve.map(([x, y], i) => `${i ? 'L' : 'M'}${r2(X(x))} ${r2(Y(y))}`).join(''));
    const mx = X(P.mark), leftHalf = mx < g.left + g.fw / 2;
    body += `<g data-series="mark" ${strokeAttrs(STYLES.mark)}><path d="M${r2(mx)} ${g.top}V${g.bottom}"/></g>`;
    const lx = leftHalf ? mx + 4 : mx - 4, ly = g.top + ASCENT * F + 2, anchor = leftHalf ? 'start' : 'end';
    body += textMarkup(LABELS.crossover, lx, ly, anchor, F, 'var(--text)', `${HALO} data-label="crossover" data-anchor="${leftHalf ? 'right' : 'left'}"`);
    boxes.push(textBox(LABELS.crossover, lx, ly, anchor, F, 'label'));
    const [dxv, dyv] = P.dot, dx = X(dxv), dy = Y(dyv);
    body += `<circle cx="${r2(dx)}" cy="${r2(dy)}" r="${DOT_R}" fill="var(--plot-accent)" stroke="var(--panel)" stroke-width="1.5" data-series="dot"/>`;
    // the dot's label beside the dot on the side of the frame's middle: below the dot where it fits, else above it,
    // else below both the dot and the crossover label, else on the other side; a place that leaves the frame or
    // comes within GAP of the crossover label is passed over, and of the rest the first that no drawn line crosses
    // is taken, else the first
    const cross = boxes[boxes.length - 1], dotLeft = dx < g.left + g.fw / 2;
    const below = dy + ASCENT * F + 6, above = dy - DESCENT * F - 6, under = Math.max(below, cross.y1 + GAP + ASCENT * F + 0.5);
    const place = (right, ty) => {
      const tx = right ? dx + 7 : dx - 7, ta = right ? 'start' : 'end';
      return { tx, ty, ta, box: textBox(LABELS.dot, tx, ty, ta, F, 'label') };
    };
    const fits = c => c.box.x0 >= g.left + 2 && c.box.x1 <= g.right - 2 && c.box.y0 >= g.top + 2 && c.box.y1 <= g.bottom - 2;
    const clear = c => c.box.x1 + GAP <= cross.x0 || cross.x1 + GAP <= c.box.x0 || c.box.y1 + GAP <= cross.y0 || cross.y1 + GAP <= c.box.y0;
    const places = [place(dotLeft, below), place(dotLeft, above), place(dotLeft, under), place(!dotLeft, below), place(!dotLeft, above)];
    const lines = [P.curve, P.limitH, [[1e-6, P.limitI], [1e3, P.limitI]], [[P.mark, 10 ** axes.y[0]], [P.mark, 10 ** axes.y[1]]]]
      .map(pts => pts.map(([x, y]) => [X(x), Y(y)]));
    const crossed = c => lines.some(pts => pts.some((p, i) => {
      if (!i) return false;
      const q = pts[i - 1], n = Math.max(1, Math.ceil(Math.hypot(p[0] - q[0], p[1] - q[1])));
      for (let k = 0; k <= n; k++) {
        const x = q[0] + (p[0] - q[0]) * k / n, y = q[1] + (p[1] - q[1]) * k / n;
        if (x >= c.box.x0 - 1 && x <= c.box.x1 + 1 && y >= c.box.y0 - 1 && y <= c.box.y1 + 1) return true;
      }
      return false;
    }));
    const usable = places.filter(c => fits(c) && clear(c));
    const at = usable.find(c => !crossed(c)) || usable[0] || places.find(fits) || places[0];
    body += textMarkup(LABELS.dot, at.tx, at.ty, at.ta, F, 'var(--text)', `${HALO} data-label="dot"`);
    boxes.push(at.box);
    return { body: ch.markup + body, boxes, axes, map, crossoverAnchor: leftHalf ? 'right' : 'left', dot: [dx, dy] };
  }

  // The lower plot
  function lowerMarkup(spec, g, r) {
    const sim = r.sim, F = g.F;
    if (!sim) {
      const axes = { x: [0, 1], y: [0, 1], xGrid: [], yGrid: [], xTicks: [], yTicks: [] }, map = frameMap(g, axes);
      const ch = chrome(spec, g, axes, map, false), cx = g.left + g.fw / 2, cy = (g.top + g.bottom) / 2 + 0.3 * F;
      const body = textMarkup(LABELS.noRecords, cx, cy, 'middle', F, 'var(--muted)', ' data-label="no-records"');
      return { body: ch.markup + body, boxes: [...ch.boxes, textBox(LABELS.noRecords, cx, cy, 'middle', F, 'label')], axes, map, outside: null };
    }
    const axes = axesSpec(spec.id, r), map = frameMap(g, axes), ch = chrome(spec, g, axes, map, true), boxes = ch.boxes;
    const H = sim.histograms, step = d => {
      let s = `M${r2(map.X(H.edges[0]))} ${r2(map.Y(0))}`;
      d.forEach((v, j) => { s += `V${r2(map.Y(v))}H${r2(map.X(H.edges[j + 1]))}`; });
      return s + `V${r2(map.Y(0))}`;
    };
    let body = series('off', step(H.off)) + series('on', step(H.on));
    body += series('meanOff', `M${r2(map.X(sim.stats.meanOff))} ${g.top}V${g.bottom}`) + series('meanOn', `M${r2(map.X(sim.stats.meanOn))} ${g.top}V${g.bottom}`);
    for (const side of ['left', 'right']) {
      const k = H.outside[side];
      if (!(k > 0)) continue;
      const x = side === 'left' ? g.left + 5 : g.right - 5, y = g.top + F + 2, a = side === 'left' ? 'start' : 'end';
      body += textMarkup(LABELS.outside(k), x, y, a, F, 'var(--text)', `${HALO} data-label="outside-${side}"`);
      boxes.push(textBox(LABELS.outside(k), x, y, a, F, 'label'));
    }
    return { body: ch.markup + body, boxes, axes, map, outside: { ...H.outside } };
  }

  // The full SVG of one plot at the width of its cell
  function layoutFor(cellWidth) {
    const w = Math.floor(cellWidth + 1e-6);
    if (w >= WIDE_FROM) return { mode: 'wide', W: Math.min(w, WIDE_MAX), L: WIDE };
    return { mode: 'narrow', W: PLOT_WIDTH, L: NARROW };
  }
  function plotMarkup(spec, r, cellWidth) {
    const lay = layoutFor(cellWidth), g = geometryFor(lay.W, lay.L);
    const part = spec.id === 'snr-against-lo' ? upperMarkup(spec, g, r) : lowerMarkup(spec, g, r);
    const svg = `<svg xmlns="${SVG_NS}" viewBox="0 0 ${g.W} ${g.height}" width="100%" style="max-width:${g.W}px" font-family="var(--sans)" role="img" aria-label="${esc(spec.title)}" data-output="${spec.id}" data-layout="${lay.mode}">` +
      part.body + '</svg>';
    return { svg, layout: lay, geometry: g, ...part };
  }

  StudyLab.register('homodyne-snr', function mount(root, ctx) {
    const model = ctx.model;
    const doc = root.ownerDocument || document;
    const make = (tag, parent, className) => {
      const e = doc.createElement(tag);
      if (className) e.className = className;
      if (parent) parent.appendChild(e);
      return e;
    };
    // The content width of a node: its box less its padding and border
    const widthOf = node => {
      if (!node || typeof node.getBoundingClientRect !== 'function') return 0;
      let w = node.getBoundingClientRect().width;
      const view = doc.defaultView;
      if (view && typeof view.getComputedStyle === 'function') {
        const cs = view.getComputedStyle(node), px = k => parseFloat(cs[k]) || 0;
        w -= px('paddingLeft') + px('paddingRight') + px('borderLeftWidth') + px('borderRightWidth');
      }
      return w;
    };

    const layout = ctx.layout(root);
    ctx.controls.fromCard(layout.controls);
    // The SDK's Defaults button carries no tooltip; it restores the default receiver, so it takes that preset's
    const defaultPreset = (ctx.card.presets || []).find(p => p.id === 'default');
    if (defaultPreset && layout.controls && typeof layout.controls.querySelectorAll === 'function') {
      for (const button of layout.controls.querySelectorAll('.presets button')) if (button.textContent === 'Defaults') button.title = defaultPreset.shows;
    }

    // The two plots, stacked, each a cell holding a figure and its SVG
    const grid = make('div', layout.plots, 'lab-plot-row');
    Object.assign(grid.style, { display: 'flex', flexDirection: 'column', gap: '0', alignItems: 'stretch' });
    const plots = PLOTS.map(spec => {
      const cell = make('div', grid, 'lab-plot-cell');
      Object.assign(cell.style, { minWidth: '0', width: '100%' });
      const figure = make('figure', cell, 'study-plot');
      Object.assign(figure.style, { margin: '0 0 12px' });
      const holder = make('div', figure, 'plot-svg');
      return { spec, cell, figure, holder, markup: null, shownSvg: null };
    });

    let last = null, cache = null, destroyed = false, simulations = 0, cellWidth = 0;
    function render(p) {
      if (!last) return;
      p.markup = plotMarkup(p.spec, last, cellWidth || PLOT_WIDTH);
      if (p.markup.svg !== p.shownSvg) { p.holder.innerHTML = p.markup.svg; p.shownSvg = p.markup.svg; }
    }
    function draw() {
      if (destroyed) return;
      const next = model.update(ctx.state.all(), cache);
      if (next.cache && next.cache !== cache) simulations++;
      cache = next.cache;
      last = next;
      for (const p of plots) render(p);
      ctx.readouts(layout.readouts, last.readouts);
    }
    function applyLayout() {
      if (destroyed) return;
      const w = Math.floor(widthOf(layout.plots) + 1e-6) || PLOT_WIDTH;
      if (w !== cellWidth) { cellWidth = w; for (const p of plots) render(p); }
    }

    const host = typeof window !== 'undefined' ? window : null;
    const observer = typeof ResizeObserver === 'function' ? new ResizeObserver(() => { if (!destroyed) applyLayout(); }) : null;
    if (observer) observer.observe(layout.plots);
    else if (host && typeof host.addEventListener === 'function') host.addEventListener('resize', applyLayout);
    // Redraws on every state change, which the SDK's sliders send on each input event, without debouncing
    const unsubscribe = ctx.state.onChange(draw);
    applyLayout();
    draw();
    return {
      destroy() {
        destroyed = true;
        unsubscribe();
        if (observer) observer.disconnect();
        else if (host && typeof host.removeEventListener === 'function') host.removeEventListener('resize', applyLayout);
        last = null;
      },
      // For the checks: the plots, the drawing helpers, the layout and the last update
      plots, PLOTS, STYLES, LABELS, NARROW, WIDE, PLOT_WIDTH, WIDE_FROM, WIDE_MAX, GAP, SCRIPT,
      applyLayout, render: () => { for (const p of plots) render(p); }, update: draw, clearCache() { cache = null; },
      runs, plainText, svgText, textWidth, textBox, tickText, decadeText, niceStep, axesSpec, geometryFor, layoutFor, plotMarkup,
      get cellWidth() { return cellWidth; },
      get simulations() { return simulations; },
      get cache() { return cache; },
      get last() { return last; }
    };
  });
})();

}).call(window);
