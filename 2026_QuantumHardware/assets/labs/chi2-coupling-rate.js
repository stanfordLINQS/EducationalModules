/* chi2-coupling-rate: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['chi2-coupling-rate'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // The coupling rate g of H = hbar g a^dagger b^2 + h.c. for a fundamental mode b of a ring at 1550 nm and its
  // second harmonic a, from the rate with the poling factor (the closing display of the coupling-rate panel) at
  // m = n = b and k = a, which with f = 2/pi is equation 28.24:
  //
  //   g = f/(2 sqrt 2) sqrt(hbar omega_b^2 Omega_a / (epsilon_0 L nbar_a^2 nbar_b^4)) O / sqrt(A_b^2 A_a)
  //
  // with Omega_a = 2 omega_b and omega_b = 2 pi c_0/lambda_b. Each transverse pattern is a Gaussian of maximum
  // one, exp(-rho^2/w^2) with rho the distance from the center of the guide, scalar, one polarization, and the
  // crystal has the single element chi2 = 2 d33, so that
  //
  //   A_i = pi w_i^2/2,   O = chi2 pi/(1/w_a^2 + 2/w_b^2)            (equations 28.25 and 28.26)
  //
  // The average indices of equation 28.27 are fixed, nbar_b = 2.14 and nbar_a = 2.18, not computed from a
  // pattern. The lab imposes exact resonance and ideal poling at every length: f = 2/pi for first-order
  // quasi-phase matching and f = 1 for a uniform crystal taken as phase matched. The energy decay rate of the
  // fundamental is kappa_b = omega_b/Q. The first plot draws a cut through the center of the guide: the patterns
  // e_a = exp(-x^2/w_a^2) and e_b = exp(-x^2/w_b^2), the square e_b^2 (the shape of the polarization the fundamental
  // drives at 2 omega_b) and the overlap integrand e_a e_b^2, every 0.025 um from -X to X, with the half-width X the
  // first of 3, 4, 5 and 6 um at least twice the wider width, so that every pattern is at most e^{-4} at the edges.
  // The second plot draws g/2pi against L for both polings with the level kappa_b/2pi, all inside a fixed frame from
  // 10 kHz to 100 GHz, with the lengths 0.2 and 20 mm drawn a little inside its sides. The
  // relative rate of the third plot follows from O/sqrt(A_b^2 A_a) proportional to r/(w_b (1 + 2 r^2)) with
  // r = w_a/w_b, largest at r = 1/sqrt 2, where e_a = e_b^2:
  //
  //   g(r)/g(1/sqrt 2) = 2 sqrt 2 r/(1 + 2 r^2)
  //
  // The factor in front counts the orderings of the cube of equation 28.21 that multiply B_k^* A_m^2: three for
  // one lower mode, each with the epsilon_0/3 of that equation, so (1/3) x 3 = 1 times the closed form. The
  // test hook `variant` builds the same model with one change (the poling factor dropped, six orderings, or
  // kappa_b = 2 omega_b/Q) so that the checks can show each change fails them; nothing in the view reaches it.
  //
  // Pure arithmetic: no DOM, no storage, no clock, no randomness.

  // ---------------------------------------------------------------------------
  // Constants (SI unless the name says otherwise)
  // ---------------------------------------------------------------------------

  const LAMBDA_B_NM = 1550;                            // the fundamental's vacuum wavelength, nm
  const NBAR_B = 2.14;                                 // the fundamental's average index
  const NBAR_A = 2.18;                                 // the second harmonic's average index
  const D33_PM_PER_V = 25;                             // pm/V
  const HBAR = 1.054571817e-34;                        // J s
  const EPS0 = 8.8541878128e-12;                       // F/m
  const C0 = 299792458;                                // m/s
  const L_RANGE_MM = [0.2, 20];
  const L_STEP_MM = 0.1;
  const WB_RANGE_UM = [0.40, 3.00];
  const WA_RANGE_UM = [0.30, 3.00];
  const WIDTH_STEP_UM = 0.01;
  const Q_EXPONENTS = [4, 8];                          // Q from 10^4 to 10^8
  const Q_PER_DECADE = 20;                             // Q_j = 10^(4 + j/20), j = 0..80
  const LENGTH_STEPS = 1000;                           // the length knob's logarithmic travel, positions 0..1000
  const ORDERINGS_DEGENERATE = 3;                      // 3!/2! orderings of (B^*, A, A) in the cube
  const CUBE_PREFACTOR_DENOMINATOR = 3;                // the epsilon_0/3 of equation 28.21

  // The defaults of the five knobs
  const DEFAULT_L_MM = 1.0;
  const DEFAULT_WB_UM = 1.00;
  const DEFAULT_WA_UM = 0.70;
  const DEFAULT_POLING = 'qpm';
  const DEFAULT_Q = 1e6;

  // The frames, in the units of each plot: the patterns against x in um on linear axes, g/2pi and kappa_b/2pi in Hz
  // against L in mm on logarithmic axes, the relative rate against r = w_a/w_b on linear axes. Only the cut's
  // horizontal range moves with a knob: from -X to X, with X the first of X_HALF_UM at least X_HALF_PER_WIDTH times
  // the wider width, so that the wider pattern is at most exp(-X_HALF_PER_WIDTH^2) = e^{-4} at the edges. The rate
  // frame holds kappa_b/2pi over the whole Q knob (1.934 MHz to 19.34 GHz) and g/2pi over the whole knob grid
  // (13.68 kHz to 5.802 MHz)
  const PLOT_W = 335;                                  // SVG units
  const PLOT_H = 240;
  const X_HALF_UM = [3, 4, 5, 6];                      // the half-widths of the cut, um
  const X_HALF_PER_WIDTH = 2;                          // the half-width is at least this many times the wider width
  const PATTERN_FRAME = [0, 1.05];
  const G_FRAME_HZ = [1e4, 1e11];
  const R_FRAME = [0, 3];
  const REL_FRAME = [0, 1.05];
  const CROSS_PER_UM = 40;                             // positions of the cut per um, 0.025 um apart (12 per smallest width, 0.30 um)
  const LENGTH_POINTS = 200;                           // two curves of 200 lengths each
  const RATIO_POINTS = 300;                            // one curve of 300 ratios
  const PLOT0_X = [50, 325];                           // plot area of the cross section, SVG units (the tick "−3" clear of "0")
  const PLOT0_Y = [30, 196];
  const PLOT1_X = [60, 325];                           // plot area of the rate plot
  const PLOT1_INSET = 8;                               // the lengths 0.2 and 20 mm this far inside the area's sides, so that the circle and the connector stand clear of them
  const PLOT1_Y = [30, 196];
  const PLOT2_X = [44, 325];                           // plot area of the ratio plot
  const PLOT2_Y = [46, 196];
  const PLOT2_WRAP_SHIFT = 18;                         // the ratio plot's area starts this much lower if its equation wraps
  const TITLE_BASELINE = 16;
  const EQUATION_BASELINE = 34;
  const XLABEL_BASELINE = 232;
  const YLABEL_X = 12;
  const KEY_ENTRY_MAX = 110;                           // the widest key entry, SVG units

  for (const a of [L_RANGE_MM, WB_RANGE_UM, WA_RANGE_UM, Q_EXPONENTS, X_HALF_UM, PATTERN_FRAME, G_FRAME_HZ, R_FRAME, REL_FRAME, PLOT0_X, PLOT0_Y, PLOT1_X, PLOT1_Y, PLOT2_X, PLOT2_Y]) Object.freeze(a);

  // Derived constants
  const OMEGA_B = 2 * Math.PI * C0 / (LAMBDA_B_NM * 1e-9);   // rad/s
  const OMEGA_A = 2 * OMEGA_B;                               // Omega_a = 2 omega_b, rad/s
  const CHI2_PM_PER_V = 2 * D33_PM_PER_V;                    // chi2 = 2 d33 = 50 pm/V
  const CHI2 = CHI2_PM_PER_V * 1e-12;                        // m/V
  const F_QPM = 2 / Math.PI;                                 // first Fourier coefficient of square-wave poling
  const F_UNIFORM = 1;                                       // a uniform crystal taken as phase matched
  const POLING_PERIOD_UM = LAMBDA_B_NM * 1e-3 / (2 * (NBAR_A - NBAR_B));   // Lambda = lambda_b/(2(nbar_a - nbar_b)), um
  const Q_COUNT = (Q_EXPONENTS[1] - Q_EXPONENTS[0]) * Q_PER_DECADE + 1;   // 81 positions
  const L_COUNT = Math.round((L_RANGE_MM[1] - L_RANGE_MM[0]) / L_STEP_MM) + 1;   // 199 lengths
  const GRID_TOL = 1e-9;                                     // mm or um off the step grid, or relative for Q
  const MM = 1e-3, UM = 1e-6;

  const MINUS = '−';
  const IDS = Object.freeze(['L', 'wb', 'wa', 'poling', 'Q']);
  const POLINGS = Object.freeze(['qpm', 'uniform']);
  const DEFAULTS = Object.freeze({ L: DEFAULT_L_MM, wb: DEFAULT_WB_UM, wa: DEFAULT_WA_UM, poling: DEFAULT_POLING, Q: DEFAULT_Q });

  // The two messages under the plots, each shown exactly when its flag is set
  const NOTE_RATIO = 'The width ratio is past the right edge of “Rate against width ratio”.';
  const NOTE_STRONG = 'The coupling rate $g$ exceeds the decay rate $\\kappa_b$.';
  const NOTES = Object.freeze({ ratio: NOTE_RATIO, strong: NOTE_STRONG });

  // The readouts: id, label, units; the overlap's unit holds a no-break space, so that it never breaks in two
  const READOUTS = Object.freeze([
    Object.freeze(['ro-g', 'Coupling rate $g/2\\pi$', 'kHz']),
    Object.freeze(['ro-kappa', 'Decay rate $\\kappa_b/2\\pi$', 'MHz']),
    Object.freeze(['ro-ratio', 'Rate ratio $g/\\kappa_b$', '']),
    Object.freeze(['ro-overlap', 'Overlap $\\mathcal O$', 'pm/V µm²']),
    Object.freeze(['ro-area-b', 'Fundamental area $\\mathcal A_b$', 'µm²']),
    Object.freeze(['ro-area-a', 'Second-harmonic area $\\mathcal A_a$', 'µm²']),
    Object.freeze(['ro-prefactor', 'Prefactor $f/(2\\sqrt2)$', '']),
    Object.freeze(['ro-width-ratio', 'Width ratio $w_a/w_b$', ''])
  ]);
  const READOUT_IDS = Object.freeze(READOUTS.map(r => r[0]));
  const RATIO_SCIENTIFIC_BELOW = 0.1;                        // g/kappa_b in scientific form below 0.1
  const DECAY_WHOLE_FROM = 1e4;                              // MHz: kappa_b/2pi a whole number from here (19341 at Q = 10^4)

  // ---------------------------------------------------------------------------
  // The grids of the knobs
  // ---------------------------------------------------------------------------

  // Q_j = 10^(4 + j/20), exact at j = 0, 20, 40, 60, 80
  function qualityAt(j) {
    if (!Number.isInteger(j) || j < 0 || j >= Q_COUNT) throw new RangeError(`the quality position runs from 0 to ${Q_COUNT - 1}`);
    return 10 ** (Q_EXPONENTS[0] + j / Q_PER_DECADE);
  }
  const qualityPosition = Q => Math.min(Q_COUNT - 1, Math.max(0, Math.round(Q_PER_DECADE * (Math.log10(Q) - Q_EXPONENTS[0])))) + 0;

  // The length knob: position p = 0..1000 on a logarithmic travel over [0.2, 20] mm, snapped to the nearest
  // value of the 0.1 mm grid (a tie rounds up), so that every one of the 199 lengths is reachable
  function lengthAt(p) {
    if (!Number.isInteger(p) || p < 0 || p > LENGTH_STEPS) throw new RangeError(`the length position runs from 0 to ${LENGTH_STEPS}`);
    const raw = L_RANGE_MM[0] * (L_RANGE_MM[1] / L_RANGE_MM[0]) ** (p / LENGTH_STEPS);
    const k = Math.min(Math.round(L_RANGE_MM[1] / L_STEP_MM), Math.max(Math.round(L_RANGE_MM[0] / L_STEP_MM), Math.floor(raw / L_STEP_MM + 0.5)));
    return k / 10;
  }
  const lengthPosition = L => Math.min(LENGTH_STEPS, Math.max(0, Math.round(LENGTH_STEPS * Math.log(L / L_RANGE_MM[0]) / Math.log(L_RANGE_MM[1] / L_RANGE_MM[0])))) + 0;

  // ---------------------------------------------------------------------------
  // Parameters
  // ---------------------------------------------------------------------------

  // A value on a step grid of `per` steps per unit, within [lo, hi]: the grid value, or a RangeError
  function onGrid(name, value, [lo, hi], per, unit) {
    if (value < lo - GRID_TOL || value > hi + GRID_TOL) throw new RangeError(`${name} must lie in [${lo}, ${hi}] ${unit}`);
    const k = Math.round(value * per);
    if (Math.abs(value - k / per) > GRID_TOL) throw new RangeError(`${name} must lie on its ${1 / per} ${unit} grid`);
    return k / per;
  }
  // The checked setting: unknown keys and values off the knobs' grids are RangeErrors, wrong types TypeErrors
  function parameters(params) {
    if (params === null || typeof params !== 'object') throw new TypeError('parameters must be an object');
    for (const key of Object.keys(params)) if (!Object.hasOwn(DEFAULTS, key)) throw new RangeError(`Unknown parameter ${key}`);
    const p = { ...DEFAULTS, ...params };
    for (const key of ['L', 'wb', 'wa', 'Q']) if (typeof p[key] !== 'number' || !Number.isFinite(p[key])) throw new TypeError(`${key} must be a finite number`);
    if (typeof p.poling !== 'string') throw new TypeError('poling must be a string');
    if (!POLINGS.includes(p.poling)) throw new RangeError(`poling must be qpm or uniform, not ${p.poling}`);
    const L = onGrid('L', p.L, L_RANGE_MM, 10, 'mm');
    const wb = onGrid('wb', p.wb, WB_RANGE_UM, 100, 'um');
    const wa = onGrid('wa', p.wa, WA_RANGE_UM, 100, 'um');
    const j = Math.round(Q_PER_DECADE * (Math.log10(p.Q) - Q_EXPONENTS[0]));
    if (!(j >= 0 && j < Q_COUNT)) throw new RangeError(`Q must lie in [1e4, 1e8]`);
    const Q = qualityAt(j);
    if (Math.abs(p.Q - Q) > GRID_TOL * Q) throw new RangeError('Q must be one of the 81 values 10^(4 + j/20)');
    return { L, wb, wa, poling: p.poling, Q, j, p: lengthPosition(L) };
  }
  // The nearest setting on the knobs' grids, for any values a stored state may hold; the view draws with it
  function snap(values) {
    const v = values && typeof values === 'object' ? values : {};
    const num = (x, d) => (typeof x === 'number' && Number.isFinite(x) ? x : d);
    const clampTo = (x, [lo, hi]) => Math.min(hi, Math.max(lo, x));
    const L = Math.round(clampTo(num(v.L, DEFAULT_L_MM), L_RANGE_MM) * 10) / 10;
    const wb = Math.round(clampTo(num(v.wb, DEFAULT_WB_UM), WB_RANGE_UM) * 100) / 100;
    const wa = Math.round(clampTo(num(v.wa, DEFAULT_WA_UM), WA_RANGE_UM) * 100) / 100;
    const q = num(v.Q, DEFAULT_Q);
    const Q = qualityAt(q > 0 ? qualityPosition(q) : qualityPosition(DEFAULT_Q));
    const poling = POLINGS.includes(v.poling) ? v.poling : DEFAULT_POLING;
    return { L, wb, wa, poling, Q };
  }

  // ---------------------------------------------------------------------------
  // The model
  // ---------------------------------------------------------------------------

  const polingFactor = poling => (poling === 'uniform' ? F_UNIFORM : F_QPM);
  const otherPoling = poling => (poling === 'uniform' ? 'qpm' : 'uniform');
  // The area A = pi w^2/2 of a Gaussian pattern of maximum one, in um^2 for w in um
  const area = w => Math.PI * w * w / 2;
  // The overlap O = chi2 pi/(1/w_a^2 + 2/w_b^2) in pm/V um^2 for widths in um
  const overlap = (wb, wa) => CHI2_PM_PER_V * Math.PI / (1 / (wa * wa) + 2 / (wb * wb));
  // The scale N_i = sqrt(hbar omega_i/(2 epsilon_0 L nbar_i^2 A_i)) of a mode, in V/m, which fixes the energy
  // hbar omega_i |A_i|^2 of the mode with the amplitude A_i (L in mm, w in um)
  const modeScale = (omega, nbar, w, L) => Math.sqrt(HBAR * omega / (2 * EPS0 * L * MM * nbar * nbar * area(w) * UM * UM));

  // The rate in rad/s for L in mm and widths in um, with the poling factor f; `orderings` counts the orderings
  // of the cube that multiply B^* A^2 (three for one lower mode)
  function rateWith(L, wb, wa, f, orderings) {
    const Ab = area(wb) * UM * UM, Aa = area(wa) * UM * UM;
    const O = CHI2 * Math.PI / (1 / (wa * wa * UM * UM) + 2 / (wb * wb * UM * UM));
    const front = orderings / CUBE_PREFACTOR_DENOMINATOR;
    return front * f / (2 * Math.SQRT2) * Math.sqrt(HBAR * OMEGA_B * OMEGA_B * OMEGA_A / (EPS0 * L * MM * NBAR_A * NBAR_A * NBAR_B ** 4)) * O / Math.sqrt(Ab * Ab * Aa);
  }
  // The relative rate of the ratio plot, g(r)/g(1/sqrt 2)
  const relativeRate = r => 2 * Math.SQRT2 * r / (1 + 2 * r * r);

  // ---------------------------------------------------------------------------
  // Frames and flags
  // ---------------------------------------------------------------------------

  // the cut from -half to half um across the area
  const plot0X = (x, half) => PLOT0_X[0] + (PLOT0_X[1] - PLOT0_X[0]) * (x + half) / (2 * half);
  const plot0Y = v => PLOT0_Y[1] - (PLOT0_Y[1] - PLOT0_Y[0]) * (v - PATTERN_FRAME[0]) / (PATTERN_FRAME[1] - PATTERN_FRAME[0]);
  // the lengths 0.2 to 20 mm from PLOT1_INSET inside the left side to PLOT1_INSET inside the right
  const plot1X = L => PLOT1_X[0] + PLOT1_INSET + (PLOT1_X[1] - PLOT1_X[0] - 2 * PLOT1_INSET) * Math.log10(L / L_RANGE_MM[0]) / Math.log10(L_RANGE_MM[1] / L_RANGE_MM[0]);
  const plot1Y = gHz => PLOT1_Y[1] - (PLOT1_Y[1] - PLOT1_Y[0]) * (Math.log10(gHz) - Math.log10(G_FRAME_HZ[0])) / (Math.log10(G_FRAME_HZ[1]) - Math.log10(G_FRAME_HZ[0]));
  const plot2X = r => PLOT2_X[0] + (PLOT2_X[1] - PLOT2_X[0]) * (r - R_FRAME[0]) / (R_FRAME[1] - R_FRAME[0]);
  // the ratio plot's area starts at top (46, or 64 when its equation wraps)
  const plot2Y = (v, top = PLOT2_Y[0]) => PLOT2_Y[1] - (PLOT2_Y[1] - top) * (v - REL_FRAME[0]) / (REL_FRAME[1] - REL_FRAME[0]);

  // A rate inside the rate plot's frame (the level kappa_b/2pi is, at every Q of the knob)
  const kappaInFrame = kappaHz => kappaHz >= G_FRAME_HZ[0] && kappaHz <= G_FRAME_HZ[1];
  // The first note: the width ratio beyond the ratio plot's frame, r > 3. On the knob grid a ratio above 3 is
  // at least 3.01, while w_a/w_b of an exact ratio 3 can round to 3 + 4e-16 (0.70 and 2.10 um), so the
  // comparison allows GRID_TOL
  const ratioBeyondFrame = r => r > R_FRAME[1] + GRID_TOL;
  // The second note: g above kappa_b (both in rad/s, or both divided by 2 pi)
  const couplingExceedsDecay = (g, kappa) => g > kappa;

  // A polyline in data space cut where it leaves [lo, hi] in its second coordinate, at the crossing linear in
  // both coordinates; a list of finite polylines
  function clipPolyline(points, lo, hi) {
    const out = [];
    let line = [], prev = null;
    const flush = () => { if (line.length > 1) out.push(line); line = []; };
    const cross = (a, b, edge) => [a[0] + (edge - a[1]) / (b[1] - a[1]) * (b[0] - a[0]), edge];
    for (const cur of points) {
      const inside = cur[1] >= lo && cur[1] <= hi;
      if (prev) {
        const was = prev[1] >= lo && prev[1] <= hi;
        if (was && !inside) { line.push(cross(prev, cur, cur[1] > hi ? hi : lo)); flush(); }
        else if (!was && inside) line.push(cross(prev, cur, prev[1] > hi ? hi : lo));
        else if (!was && !inside && (prev[1] > hi) !== (cur[1] > hi)) out.push([cross(prev, cur, prev[1] > hi ? hi : lo), cross(prev, cur, cur[1] > hi ? hi : lo)]);
      }
      if (inside) line.push(cur);
      prev = cur;
    }
    flush();
    return out;
  }

  // The lengths of the rate plot: 200 values from 0.2 to 20 mm, equally spaced in log L
  const LENGTH_SAMPLES = Object.freeze(Array.from({ length: LENGTH_POINTS }, (_, i) => (i === LENGTH_POINTS - 1 ? L_RANGE_MM[1] : L_RANGE_MM[0] * (L_RANGE_MM[1] / L_RANGE_MM[0]) ** (i / (LENGTH_POINTS - 1)))));
  // The ratios of the ratio plot: 300 values from 0 to 3
  const RATIO_SAMPLES = Object.freeze(Array.from({ length: RATIO_POINTS }, (_, i) => R_FRAME[0] + (R_FRAME[1] - R_FRAME[0]) * i / (RATIO_POINTS - 1)));
  // The half-width of the cut, um: the first of X_HALF_UM at least X_HALF_PER_WIDTH times the wider width (on the
  // 0.01 um grid that product is a multiple of 0.02, compared within GRID_TOL)
  function crossHalf(wb, wa) {
    const need = X_HALF_PER_WIDTH * Math.max(wb, wa), half = X_HALF_UM.find(h => h >= need - GRID_TOL);
    if (half === undefined) throw new RangeError(`no half-width of the cut holds the widths ${wb} and ${wa} um`);
    return half;
  }
  // The positions of the cut at each half-width X: x = k/CROSS_PER_UM um from -X to X, x = 0 among them
  const X_SAMPLES = Object.freeze(Object.fromEntries(X_HALF_UM.map(h => [h, Object.freeze(Array.from({ length: 2 * h * CROSS_PER_UM + 1 }, (_, i) => (i - h * CROSS_PER_UM) / CROSS_PER_UM))])));
  // A pattern of maximum one on the cut through the center, exp(-x^2/w^2) for x and w in um
  const pattern = (x, w) => Math.exp(-x * x / (w * w));
  // The cut through the center of the guide at its half-width: e_a, e_b, the square e_b^2 and the overlap integrand e_a e_b^2
  function crossSection(wb, wa) {
    const half = crossHalf(wb, wa), ea = [], eb = [], eb2 = [], integrand = [];
    for (const x of X_SAMPLES[half]) {
      const a = pattern(x, wa), b = pattern(x, wb);
      ea.push([x, a]); eb.push([x, b]); eb2.push([x, b * b]); integrand.push([x, a * b * b]);
    }
    return { half, ea, eb, eb2, integrand };
  }
  // The ratio plot's curve depends on nothing a knob sets
  const RATIO_CURVE = Object.freeze(clipPolyline(RATIO_SAMPLES.map(r => [r, relativeRate(r)]), REL_FRAME[0], REL_FRAME[1]).map(l => Object.freeze(l.map(p => Object.freeze(p)))));

  // ---------------------------------------------------------------------------
  // Formats: U+2212 for negatives, never a negative zero; a value of exactly one prints "1"
  // ---------------------------------------------------------------------------

  // Scientific in TeX, digits significant: 3.422\times10^{-3} with U+2212 for the signs; 0 prints "0". A value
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
  // 10^digits up
  function formatSignificant(value, digits = 4) {
    if (!Number.isFinite(value)) throw new RangeError('formatSignificant needs a finite value');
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
  // g/kappa_b: four significant digits, in scientific form below 0.1
  const formatRatio = v => (Math.abs(v) < RATIO_SCIENTIFIC_BELOW ? formatScientific(v, 4) : formatSignificant(v, 4));
  // kappa_b/2pi in MHz: four significant digits, and a whole number from DECAY_WHOLE_FROM up (never above 10^5 MHz on the knob)
  const formatDecay = v => (Math.abs(v) >= DECAY_WHOLE_FROM ? String(Math.round(v)) : formatSignificant(v, 4));
  // The values printed beside the drawn knobs: the length with one decimal, Q in scientific form
  const formatLength = L => formatDecimals(L, 1);
  const formatQuality = Q => formatScientific(Q, 4);
  // The same value as plain text, for aria-valuetext
  const plainText = s => String(s).replace(/^\$|\$$/g, '').replace(/\\times10\^\{([^}]*)\}/, ' × 10^$1');

  function readouts(v) {
    const value = {
      'ro-g': formatSignificant(v.gHz / 1e3, 4),
      'ro-kappa': formatDecay(v.kappaHz / 1e6),
      'ro-ratio': formatRatio(v.ratio),
      'ro-overlap': formatSignificant(v.overlap, 4),
      'ro-area-b': formatSignificant(v.areaB, 4),
      'ro-area-a': formatSignificant(v.areaA, 4),
      'ro-prefactor': formatSignificant(v.prefactor, 4),
      'ro-width-ratio': formatDecimals(v.widthRatio, 3)
    };
    return READOUTS.map(([id, label, units]) => (units ? { id, label, value: value[id], units } : { id, label, value: value[id] }));
  }

  // ---------------------------------------------------------------------------
  // One update
  // ---------------------------------------------------------------------------

  function build(change) {
    const orderings = change === 'six-orderings' ? 2 * ORDERINGS_DEGENERATE : ORDERINGS_DEGENERATE;
    const factorOf = poling => (change === 'drop-poling' ? 1 : polingFactor(poling));
    const kappaOf = Q => (change === 'double-kappa' ? 2 * OMEGA_B / Q : OMEGA_B / Q);
    // g in rad/s at a checked setting
    const couplingRate = s => rateWith(s.L, s.wb, s.wa, factorOf(s.poling), orderings);
    const decayRate = Q => kappaOf(Q);
    function compute(params = {}) {
      const s = parameters(params);
      const f = factorOf(s.poling), fOther = factorOf(otherPoling(s.poling));
      const g = rateWith(s.L, s.wb, s.wa, f, orderings), kappa = kappaOf(s.Q);
      const gHz = g / (2 * Math.PI), kappaHz = kappa / (2 * Math.PI), r = s.wa / s.wb;
      const values = {
        g, gHz, kappa, kappaHz, ratio: g / kappa, overlap: overlap(s.wb, s.wa), areaB: area(s.wb), areaA: area(s.wa),
        prefactor: f / (2 * Math.SQRT2), f, widthRatio: r, relative: relativeRate(r)
      };
      const curve = factor => clipPolyline(LENGTH_SAMPLES.map(L => [L, rateWith(L, s.wb, s.wa, factor, orderings) / (2 * Math.PI)]), G_FRAME_HZ[0], G_FRAME_HZ[1]);
      const flags = { ratio: ratioBeyondFrame(r), strong: couplingExceedsDecay(g, kappa) };
      return {
        params: { L: s.L, wb: s.wb, wa: s.wa, poling: s.poling, Q: s.Q }, settings: s, values, readouts: readouts(values),
        knobs: { L: formatLength(s.L), Q: formatQuality(s.Q) },
        plots: {
          cross: crossSection(s.wb, s.wa),
          length: { current: curve(f), other: curve(fOther), marker: [s.L, gHz], level: kappaHz, gap: [s.L, gHz, kappaHz] },
          ratio: { curve: RATIO_CURVE, marker: ratioBeyondFrame(r) ? null : [r, relativeRate(r)] }
        },
        flags, notes: Object.fromEntries(Object.keys(flags).map(k => [k, flags[k] ? NOTES[k] : '']))
      };
    }
    return { compute, couplingRate, decayRate, orderings };
  }
  const base = build(null);
  // The test hook: the model with one change, for the checks only
  const VARIANTS = Object.freeze(['drop-poling', 'six-orderings', 'double-kappa']);
  function variant(change) {
    if (!VARIANTS.includes(change)) throw new RangeError(`no variant ${change}`);
    return build(change);
  }

  return {
    LAMBDA_B_NM, NBAR_B, NBAR_A, D33_PM_PER_V, HBAR, EPS0, C0, L_RANGE_MM, L_STEP_MM, WB_RANGE_UM, WA_RANGE_UM,
    WIDTH_STEP_UM, Q_EXPONENTS, Q_PER_DECADE, LENGTH_STEPS, ORDERINGS_DEGENERATE, CUBE_PREFACTOR_DENOMINATOR,
    DEFAULT_L_MM, DEFAULT_WB_UM, DEFAULT_WA_UM, DEFAULT_POLING, DEFAULT_Q,
    PLOT_W, PLOT_H, X_HALF_UM, X_HALF_PER_WIDTH, PATTERN_FRAME, G_FRAME_HZ, R_FRAME, REL_FRAME, CROSS_PER_UM, LENGTH_POINTS, RATIO_POINTS,
    PLOT0_X, PLOT0_Y, PLOT1_X, PLOT1_INSET, PLOT1_Y, PLOT2_X, PLOT2_Y,
    PLOT2_WRAP_SHIFT, TITLE_BASELINE, EQUATION_BASELINE, XLABEL_BASELINE, YLABEL_X, KEY_ENTRY_MAX,
    OMEGA_B, OMEGA_A, CHI2_PM_PER_V, CHI2, F_QPM, F_UNIFORM, POLING_PERIOD_UM, Q_COUNT, L_COUNT, GRID_TOL,
    MINUS, IDS, POLINGS, DEFAULTS, NOTES, READOUTS, READOUT_IDS, RATIO_SCIENTIFIC_BELOW, DECAY_WHOLE_FROM, VARIANTS,
    X_SAMPLES, LENGTH_SAMPLES, RATIO_SAMPLES, RATIO_CURVE,
    qualityAt, qualityPosition, lengthAt, lengthPosition, parameters, snap,
    polingFactor, otherPoling, pattern, crossHalf, crossSection, area, overlap, modeScale, rate: (L, wb, wa, f) => rateWith(L, wb, wa, f, ORDERINGS_DEGENERATE), relativeRate,
    plot0X, plot0Y, plot1X, plot1Y, plot2X, plot2Y, kappaInFrame, ratioBeyondFrame, couplingExceedsDecay, clipPolyline,
    formatScientific, formatSignificant, formatDecimals, formatRatio, formatDecay, formatLength, formatQuality, plainText, readouts,
    compute: base.compute, couplingRate: base.couplingRate, decayRate: base.decayRate, variant
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // Three plots in one column. The cross section ("Patterns across the guide"): a cut through the center of the
  // guide out to a half-width of 3, 4, 5 or 6 um, the first at least twice the wider width, with ticks every
  // micrometer, or every two where that would print more than eleven, the second-harmonic pattern e_a plot-primary
  // solid 2 px, the fundamental e_b
  // plot-secondary dashed 6 4, 2 px, its square e_b^2 (the shape of the polarization the fundamental drives at
  // 2 omega_b) plot-tertiary in round dots (0 4, 2 px, round caps), drawn over e_a so that the dots ride on the solid
  // curve where the two coincide, and the overlap integrand e_a e_b^2 as a light plot-accent area with a thin outline
  // (print keeps the outline). The rates ("Coupling and loss against ring length"): g/2pi at the current poling
  // plot-primary solid 2 px and at the other poling plot-secondary dashed 6 4, 2 px, the level kappa_b/2pi
  // plot-tertiary in round dots with its label inside the frame, an open circle of plot-accent at the current setting,
  // and a plot-reference connector of 1.5 px from the circle to the level, the gap whose length on the logarithmic
  // axis is log10(kappa_b/g) decades. The ratio plot: the relative rate plot-primary solid 2 px, the vertical at
  // r = 1/sqrt 2 plot-tertiary in round dots, and an open circle of plot-accent at the current ratio. The HTML legend
  // under each plot uses the same series styles.
  //
  // Each plot is its own SVG in a fixed frame of 335 by 240 units, drawn at the width of its figure up to
  // MAX_WIDTH px, one column at every width, with every text at 12 units: the title on its baseline at y = 16,
  // the axis labels outside the plot area (the horizontal one on its baseline at y = 232, the vertical one turned
  // a quarter turn and centered on x = 12), and the tick labels of the rate axis in two lines, the number over its
  // unit, every two decades, with an unlabeled grid line at each decade between. The ratio plot carries its equation
  // on its own line under the title, wrapped to a second line (and the plot area moved 18 units lower) if it were
  // wider than the frame. Nothing in a frame moves with a knob but the cut's horizontal range, one of four, with its
  // ticks. The rate plot draws the lengths 0.2 and 20 mm a few units inside its sides. Subscripts are set at the same
  // size, lowered.
  //
  // The controls: the ring length and the quality factor are drawn here, the length on a logarithmic travel of
  // 1000 positions snapped to the 0.1 mm grid (an arrow key steps it one grid value) and the quality factor on its
  // 81 positions, each printing the value in force; the two widths are the SDK's sliders and the poling its
  // select; then the presets and Defaults.

  const FONT = 12;                                    // SVG units, every text of the plots
  const ASCENT = FONT, DESCENT = 0.25 * FONT;         // the text box around a baseline
  const SUB = 3;                                      // units a subscript is lowered
  const MAX_WIDTH = 400;                              // px: a plot is never drawn wider
  const MARKER_R = 4;                                 // the open circles
  const YTICK_RIGHT = Object.freeze({ cross: 38, length: 48, ratio: 38 });   // the right edge of each plot's vertical tick labels
  const XTICK_BELOW = 16;                             // the x tick labels' baseline below the plot area
  const LINE2 = 12;                                   // the second line of a two-line text, units below the first
  // The level's label: 4 units in from the right edge of the frame (or the left, when the connector or the circle
  // would meet it there), its box 2 units clear of the dotted line, above the line when it fits inside the frame
  // with 2 units to spare, else below
  const LEVEL_LABEL = Object.freeze({ inset: 4, clear: 2, spare: 2 });
  const GAP_MIN = MARKER_R + 3;                       // the connector is drawn when the circle and the level are further apart
  const AREA_OPACITY = 0.16;                          // the integrand's fill
  const SVG_NS = 'http://www.w3.org/2000/svg';
  const MINUS = '−';
  const PLOT_IDS = Object.freeze(['plot-cross-section', 'plot-g-length', 'plot-width-ratio']);

  const STYLES = Object.freeze({
    ea: Object.freeze({ role: 'primary', dash: null, width: 2 }),
    eb: Object.freeze({ role: 'secondary', dash: '6 4', width: 2 }),
    eb2: Object.freeze({ role: 'tertiary', dash: '0 6', width: 3.5, cap: 'round' }),   // beads that stay visible on the solid line where the two meet, in print too
    integrand: Object.freeze({ role: 'accent', dash: null, width: 1 }),
    current: Object.freeze({ role: 'primary', dash: null, width: 2 }),
    other: Object.freeze({ role: 'secondary', dash: '6 4', width: 2 }),
    level: Object.freeze({ role: 'tertiary', dash: '0 4', width: 2, cap: 'round' }),
    gap: Object.freeze({ role: 'reference', dash: null, width: 1.5 }),
    relative: Object.freeze({ role: 'primary', dash: null, width: 2 }),
    optimum: Object.freeze({ role: 'tertiary', dash: '0 4', width: 2, cap: 'round' }),
    marker: Object.freeze({ role: 'accent', dash: null, width: 2 })
  });
  // Text in a small markup: *x* is italic, _{x} a subscript
  const TEXT = Object.freeze({
    crossTitle: 'Patterns across the guide',
    crossX: 'Position *x* across the guide (µm)',
    crossY: 'pattern',
    lengthTitle: 'Coupling and loss against ring length',
    lengthX: 'Ring length *L* (mm)',
    lengthY: '*g*/2π and *κ*_{*b*}/2π (Hz)',
    levelLabel: '*κ*_{*b*}/2π',
    ratioTitle: 'Rate against width ratio',
    ratioEquation: '*g*(*r*)/*g*(1/√2) = 2√2 *r*/(1 + 2*r*²)',
    ratioX: 'Width ratio *r* = *w*_{*a*}/*w*_{*b*}',
    ratioY: 'relative rate'
  });
  const KEYS = Object.freeze({
    'plot-cross-section': Object.freeze([['ea', 'second harmonic *e*_{*a*}', 'line'], ['eb', 'fundamental *e*_{*b*}', 'line'],
      ['eb2', '*e*_{*b*}², the driven polarization', 'line'], ['integrand', 'overlap integrand *e*_{*a*}*e*_{*b*}²', 'area']]),
    'plot-g-length': Object.freeze([['current', '*g*/2π, current poling', 'line'], ['other', '*g*/2π, other poling', 'line'],
      ['level', '*κ*_{*b*}/2π', 'line'], ['gap', 'gap, log_{10}(*κ*_{*b*}/*g*)', 'vertical'], ['marker', 'current setting', 'circle']]),
    'plot-width-ratio': Object.freeze([['relative', 'relative rate', 'line'], ['optimum', '*r* = 1/√2', 'vertical'], ['marker', 'current ratio', 'circle']])
  });
  // The ticks: values and labels; the rate axis in two lines every two decades, with grid lines at the decades between
  const TICKS = Object.freeze({
    crossY: Object.freeze([[0, '0'], [0.5, '0.5'], [1, '1']]),
    lengthX: Object.freeze([[0.2, '0.2'], [1, '1'], [10, '10'], [20, '20']]),
    lengthY: Object.freeze([[1e4, ['10', 'kHz']], [1e6, ['1', 'MHz']], [1e8, ['100', 'MHz']], [1e10, ['10', 'GHz']]]),
    lengthGrid: Object.freeze([1e5, 1e7, 1e9]),
    ratioX: Object.freeze([[0, '0'], [1, '1'], [2, '2'], [3, '3']]),
    ratioY: Object.freeze([[0, '0'], [0.5, '0.5'], [1, '1']])
  });
  // The cut's ticks at its half-width: every micrometer from -half to half, or every two when that would print more
  // than CROSS_TICKS_MAX labels (the half-widths are whole micrometers, the largest even)
  const CROSS_TICKS_MAX = 11;
  function crossTicks(half) {
    const step = 2 * half + 1 <= CROSS_TICKS_MAX ? 1 : 2, out = [];
    for (let v = -half; v <= half; v += step) out.push(Object.freeze([v, v < 0 ? MINUS + String(-v) : String(v)]));
    return Object.freeze(out);
  }
  // The Defaults button's tooltip, the default setting described as a preset's shows is
  const DEFAULT_SHOWS = 'A poled ring of 1.0 mm, widths of 1.00 and 0.70 µm and a quality factor of 10⁶.';

  const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
  const r2 = v => String(Math.round(v * 100) / 100 + 0);

  // The runs of a marked-up text: {text, italic, sub}
  function runs(s) {
    const out = [];
    let italic = false, sub = false, buf = '';
    const push = () => { if (buf) out.push({ text: buf, italic, sub }); buf = ''; };
    for (let i = 0; i < s.length; i++) {
      const c = s[i];
      if (c === '*') { push(); italic = !italic; }
      else if (c === '_' && s[i + 1] === '{') { push(); sub = true; i++; }
      else if (c === '}' && sub) { push(); sub = false; }
      else buf += c;
    }
    push();
    return out;
  }
  const plain = s => runs(s).map(r => r.text).join('');
  function svgText(s) {
    let shift = 0, out = '';
    for (const r of runs(s)) {
      const want = r.sub ? SUB : 0, dy = want - shift;
      shift = want;
      const attrs = (dy ? ` dy="${dy}"` : '') + (r.italic ? ' font-style="italic"' : '');
      out += attrs ? `<tspan${attrs}>${esc(r.text)}</tspan>` : esc(r.text);
    }
    return out;
  }
  // The advance of a text at FONT units: the widths of the page's sans-serif face at 12 px, with a margin of
  // 8 percent for other faces; used for the equation's wrap
  const ADVANCE = { ' ': 3.36, '.': 3.56, '/': 3.66, '(': 4.59, ')': 4.59, '=': 7.56, '+': 7.56, '−': 7.56, '²': 4.11, '√': 8.25, 'π': 8.05, 'κ': 6.89,
    f: 4.34, i: 2.97, j: 2.97, l: 3.05, r: 4.58, t: 4.36, m: 10.45, w: 9.3, I: 3.22, M: 10.5, W: 11.63, '1': 5.58 };
  const advance = c => (Object.hasOwn(ADVANCE, c) ? ADVANCE[c] : /[0-9]/.test(c) ? 7.6 : /[A-Z]/.test(c) ? 8.9 : 7.1);
  function textWidth(s) {
    let w = 0;
    for (const r of runs(s)) for (const c of r.text) w += advance(c);
    return w * FONT / 12 * 1.08;
  }

  // The geometry of the three plots: each text with its box, the plot areas
  function crossGeometry(model, half) {
    const [x0, x1] = model.PLOT0_X, [y0, y1] = model.PLOT0_Y, cx = (x0 + x1) / 2;
    return { id: 'plot-cross-section', area: { x0, x1, y0, y1 }, X: x => model.plot0X(x, half), Y: model.plot0Y, title: { x: model.PLOT_W / 2, y: model.TITLE_BASELINE },
      xLabel: { x: cx, y: model.XLABEL_BASELINE }, yLabel: { x: model.YLABEL_X, y: (y0 + y1) / 2 }, eqLines: null };
  }
  function lengthGeometry(model) {
    const [x0, x1] = model.PLOT1_X, [y0, y1] = model.PLOT1_Y, cx = (x0 + x1) / 2;
    return { id: 'plot-g-length', area: { x0, x1, y0, y1 }, X: model.plot1X, Y: model.plot1Y, title: { x: model.PLOT_W / 2, y: model.TITLE_BASELINE },
      xLabel: { x: cx, y: model.XLABEL_BASELINE }, yLabel: { x: model.YLABEL_X, y: (y0 + y1) / 2 }, eqLines: null };
  }
  function ratioGeometry(model) {
    const lines = equationLines(TEXT.ratioEquation, model.PLOT_W);
    const top = model.PLOT2_Y[0] + (lines.length > 1 ? model.PLOT2_WRAP_SHIFT : 0);
    const [x0, x1] = model.PLOT2_X, y1 = model.PLOT2_Y[1], cx = (x0 + x1) / 2;
    return { id: 'plot-width-ratio', area: { x0, x1, y0: top, y1 }, X: model.plot2X, Y: v => model.plot2Y(v, top), title: { x: model.PLOT_W / 2, y: model.TITLE_BASELINE },
      xLabel: { x: cx, y: model.XLABEL_BASELINE }, yLabel: { x: model.YLABEL_X, y: (top + y1) / 2 }, eqLines: lines.map((t, i) => ({ text: t, x: model.PLOT_W / 2, y: model.EQUATION_BASELINE + i * 18 })) };
  }
  // The equation on one line, or split after its "=" into two when wider than the frame
  function equationLines(eq, maxWidth, width = textWidth) {
    if (width(eq) <= maxWidth) return [eq];
    const at = eq.indexOf('= ');
    return at > 0 ? [eq.slice(0, at + 1).trim(), eq.slice(at + 2).trim()] : [eq];
  }

  // A box for a text at (x, y) with an anchor; the rotated vertical label has its own
  function box(kind, text, x, y, anchor, lines = 1) {
    const w = Math.max(...(Array.isArray(text) ? text : [text]).map(textWidth));
    const x0 = anchor === 'end' ? x - w : anchor === 'middle' ? x - w / 2 : x;
    const hasSub = (Array.isArray(text) ? text : [text]).some(t => runs(t).some(r => r.sub));
    return { kind, text: Array.isArray(text) ? text.join(' ') : plain(text), x0, x1: x0 + w, y0: y - ASCENT, y1: y + DESCENT + (lines - 1) * LINE2 + (hasSub ? SUB : 0) };
  }
  function rotatedBox(kind, text, x, y) {
    const w = textWidth(text);
    const hasSub = runs(text).some(r => r.sub);
    return { kind, text: plain(text), x0: x - ASCENT, x1: x + DESCENT + (hasSub ? SUB : 0), y0: y - w / 2, y1: y + w / 2 };
  }
  const meets = (a, b) => !(a.x1 <= b.x0 || b.x1 <= a.x0 || a.y1 <= b.y0 || b.y1 <= a.y0);

  function lineEl(id, style, d, extra = '') {
    const dash = style.dash ? ` stroke-dasharray="${style.dash}"` : '', cap = style.cap ? ` stroke-linecap="${style.cap}"` : '';
    return `<path data-series="${id}" data-role="${style.role}" d="${d}" fill="none" stroke="var(--plot-${style.role})" stroke-width="${style.width}"${dash}${cap}${extra}/>`;
  }
  // A light area with a thin outline of its own role, closed along the baseline at the value 0
  function areaEl(id, style, d) {
    return `<path data-series="${id}" data-role="${style.role}" d="${d}" fill="var(--plot-${style.role})" fill-opacity="${AREA_OPACITY}" stroke="var(--plot-${style.role})" stroke-width="${style.width}" stroke-linejoin="round"/>`;
  }
  const circleEl = (id, x, y) => `<circle data-series="${id}" data-role="${STYLES.marker.role}" cx="${r2(x)}" cy="${r2(y)}" r="${MARKER_R}" fill="none" stroke="var(--plot-${STYLES.marker.role})" stroke-width="${STYLES.marker.width}"/>`;
  function pathData(lines, X, Y) {
    let d = '';
    for (const line of lines) line.forEach(([x, y], i) => { d += `${i ? 'L' : 'M'}${r2(X(x))} ${r2(Y(y))}`; });
    return d;
  }
  function areaData(points, X, Y) {
    const base = r2(Y(0));
    let d = `M${r2(X(points[0][0]))} ${base}`;
    for (const [x, y] of points) d += `L${r2(X(x))} ${r2(Y(y))}`;
    return d + `L${r2(X(points[points.length - 1][0]))} ${base}Z`;
  }

  // The axes, titles and ticks of a plot, with the box of every text
  function frameMarkup(model, g, spec) {
    const boxes = [], a = g.area;
    let s = `<text class="plot-title" x="${r2(g.title.x)}" y="${g.title.y}" font-size="${FONT}" text-anchor="middle" fill="var(--text)" data-text="title">${svgText(spec.title)}</text>`;
    boxes.push(box('title', spec.title, g.title.x, g.title.y, 'middle'));
    for (const line of g.eqLines || []) {
      s += `<text x="${r2(line.x)}" y="${line.y}" font-size="${FONT}" text-anchor="middle" fill="var(--text)" data-text="equation">${svgText(line.text)}</text>`;
      boxes.push(box('equation', line.text, line.x, line.y, 'middle'));
    }
    s += '<g class="plot-axis">';
    for (const [v] of spec.xTicks) s += `<path class="plot-grid" d="M${r2(g.X(v))} ${a.y0}V${a.y1}" fill="none"/>`;
    for (const v of [...spec.yTicks.map(t => t[0]), ...(spec.yGrid || [])]) s += `<path class="plot-grid" d="M${a.x0} ${r2(g.Y(v))}H${a.x1}" fill="none"/>`;
    s += `<path d="M${a.x0} ${r2(a.y0)}V${a.y1}H${a.x1}V${r2(a.y0)}Z" fill="none"/>`;
    for (const [v, text] of spec.xTicks) {
      const x = g.X(v), y = a.y1 + XTICK_BELOW;
      s += `<text x="${r2(x)}" y="${y}" font-size="${FONT}" text-anchor="middle" data-tick="x">${svgText(text)}</text>`;
      boxes.push(box('tick', text, x, y, 'middle'));
    }
    for (const [v, text] of spec.yTicks) {
      const right = spec.yTickRight;
      if (Array.isArray(text)) {
        // two lines, the number over its unit, centered on the tick
        const y = g.Y(v) + (ASCENT - DESCENT - LINE2) / 2;
        s += `<text x="${right}" y="${r2(y)}" font-size="${FONT}" text-anchor="end" data-tick="y">${esc(text[0])}<tspan x="${right}" dy="${LINE2}">${esc(text[1])}</tspan></text>`;
        boxes.push(box('tick', text, right, y, 'end', 2));
      } else {
        const y = g.Y(v) + (ASCENT - DESCENT) / 2 - 0.5;
        s += `<text x="${right}" y="${r2(y)}" font-size="${FONT}" text-anchor="end" data-tick="y">${svgText(text)}</text>`;
        boxes.push(box('tick', text, right, y, 'end'));
      }
    }
    s += `<text x="${r2(g.xLabel.x)}" y="${g.xLabel.y}" font-size="${FONT}" text-anchor="middle" data-axis="x">${svgText(spec.xLabel)}</text>`;
    boxes.push(box('axis', spec.xLabel, g.xLabel.x, g.xLabel.y, 'middle'));
    s += `<text x="0" y="0" font-size="${FONT}" text-anchor="middle" data-axis="y" transform="translate(${r2(g.yLabel.x)} ${r2(g.yLabel.y)}) rotate(-90)">${svgText(spec.yLabel)}</text>`;
    boxes.push(rotatedBox('axis', spec.yLabel, g.yLabel.x, g.yLabel.y));
    return { markup: s + '</g>', boxes };
  }

  // The level's label: right of the frame's middle unless the circle or the connector would meet it there; above
  // the dotted line when it fits, else below. Returns its position, anchor and box.
  function levelLabel(g, levelY, avoid) {
    const a = g.area, w = textWidth(TEXT.levelLabel);
    const aboveBase = levelY - 1 - LEVEL_LABEL.clear - DESCENT - SUB;
    const above = aboveBase - ASCENT >= a.y0 + LEVEL_LABEL.spare;
    const y = above ? aboveBase : levelY + 1 + LEVEL_LABEL.clear + ASCENT;
    const place = (x, anchor) => ({ x, y, anchor, above, box: box('level', TEXT.levelLabel, x, y, anchor) });
    const right = place(a.x1 - LEVEL_LABEL.inset, 'end');
    return avoid.some(b => meets(b, right.box)) ? place(a.x0 + LEVEL_LABEL.inset, 'start') : right;
  }

  // The full SVG of one plot from one update
  function plotMarkup(model, id, r) {
    const W = model.PLOT_W, H = model.PLOT_H;
    let g, spec, body = '', top = '', label = null, gap = null;
    if (id === 'plot-cross-section') {
      const P = r.plots.cross;
      g = crossGeometry(model, P.half);
      spec = { title: TEXT.crossTitle, xLabel: TEXT.crossX, yLabel: TEXT.crossY, xTicks: crossTicks(P.half), yTicks: TICKS.crossY, yTickRight: YTICK_RIGHT.cross };
      // the integrand beneath, then e_b, then e_a, and the dots of e_b^2 over e_a
      body += areaEl('integrand', STYLES.integrand, areaData(P.integrand, g.X, g.Y));
      for (const key of ['eb', 'ea', 'eb2']) body += lineEl(key, STYLES[key], pathData([P[key]], g.X, g.Y));
    } else if (id === 'plot-g-length') {
      g = lengthGeometry(model);
      spec = { title: TEXT.lengthTitle, xLabel: TEXT.lengthX, yLabel: TEXT.lengthY, xTicks: TICKS.lengthX, yTicks: TICKS.lengthY, yGrid: TICKS.lengthGrid, yTickRight: YTICK_RIGHT.length };
      const P = r.plots.length, levelY = g.Y(P.level), x = g.X(P.marker[0]), y = g.Y(P.marker[1]);
      body += lineEl('level', STYLES.level, `M${g.area.x0} ${r2(levelY)}H${g.area.x1}`);
      body += lineEl('other', STYLES.other, pathData(P.other, g.X, g.Y)) + lineEl('current', STYLES.current, pathData(P.current, g.X, g.Y));
      // the connector from the circle's edge to the level, when they are apart; then the circle over it
      const avoid = [{ x0: x - MARKER_R - 1, x1: x + MARKER_R + 1, y0: y - MARKER_R - 1, y1: y + MARKER_R + 1 }];
      if (Math.abs(levelY - y) > GAP_MIN) {
        const from = y + Math.sign(levelY - y) * (MARKER_R + 1);
        gap = { x, y0: Math.min(from, levelY), y1: Math.max(from, levelY) };
        top += lineEl('gap', STYLES.gap, `M${r2(x)} ${r2(from)}V${r2(levelY)}`);
        avoid.push({ x0: x - 1, x1: x + 1, y0: gap.y0, y1: gap.y1 });
      }
      top += circleEl('marker', x, y);
      label = levelLabel(g, levelY, avoid);
      top += `<text x="${r2(label.x)}" y="${r2(label.y)}" font-size="${FONT}" text-anchor="${label.anchor}" fill="var(--plot-${STYLES.level.role})" data-text="level">${svgText(TEXT.levelLabel)}</text>`;
    } else {
      g = ratioGeometry(model);
      spec = { title: TEXT.ratioTitle, xLabel: TEXT.ratioX, yLabel: TEXT.ratioY, xTicks: TICKS.ratioX, yTicks: TICKS.ratioY, yTickRight: YTICK_RIGHT.ratio };
      const P = r.plots.ratio;
      body += lineEl('optimum', STYLES.optimum, `M${r2(g.X(Math.SQRT1_2))} ${r2(g.area.y0)}V${g.area.y1}`);
      body += lineEl('relative', STYLES.relative, pathData(P.curve, g.X, g.Y));
      if (P.marker) top = circleEl('marker', g.X(P.marker[0]), g.Y(P.marker[1]));
    }
    const frame = frameMarkup(model, g, spec);
    const svg = `<svg xmlns="${SVG_NS}" viewBox="0 0 ${W} ${H}" width="100%" role="img" aria-label="${esc(spec.title)}" data-output="${id}">` +
      frame.markup + `<g class="plot-series">${body}</g>` + (top ? `<g class="plot-series">${top}</g>` : '') + '</svg>';
    return { svg, geometry: g, boxes: frame.boxes, label, gap };
  }

  StudyLab.register('chi2-coupling-rate', function mount(root, ctx) {
    const model = ctx.model;
    const doc = root.ownerDocument || document;
    const make = (tag, parent, className) => {
      const e = doc.createElement(tag);
      if (className) e.className = className;
      if (parent) parent.appendChild(e);
      return e;
    };
    const param = id => ctx.card.parameters.find(p => p.id === id);
    const html = s => (/^\$.*\$$/.test(s) ? ctx.tex(s.slice(1, -1)) : esc(s));
    const layout = ctx.layout(root);
    // the plots take the full width of their container, so that the 335-unit frame is drawn as wide as it can be
    if (layout.plots && layout.plots.style) layout.plots.style.padding = '8px 0';

    // The values in force: a stored state off the knobs' grids is moved to the nearest grid value first
    const snapped = model.snap(ctx.state.all());
    for (const id of model.IDS) if (!Object.is(ctx.state.get(id), snapped[id])) ctx.state.set(id, snapped[id]);

    // A knob drawn here: integer positions, the value at each, and the value in force printed beside it
    const knobs = [];
    function drawnKnob(id, max, valueAt, positionOf, format, stepValue) {
      const spec = param(id), compiled = ctx.card.rendered && ctx.card.rendered.parameters && ctx.card.rendered.parameters[id];
      const holder = make('label', layout.controls, 'lab-control');
      const label = make('span', holder, 'control-label');
      label.innerHTML = ((compiled && compiled.symbol) || ctx.tex(spec.symbol)) + ' ' + esc(spec.label);
      if (spec.meaning) holder.title = String(spec.meaning).replace(/\$/g, '');
      if (spec.units && !/^(n\/a|none|dimensionless)$/i.test(spec.units)) make('small', holder).innerHTML = (compiled && compiled.units) || esc(spec.units);
      const input = make('input', holder);
      input.type = 'range';
      input.min = '0';
      input.max = String(max);
      input.step = '1';
      input.id = `${ctx.id}-${id}`;
      const output = make('output', holder);
      output.htmlFor = input.id;
      const onInput = () => ctx.state.set(id, valueAt(Number(input.value)));
      input.addEventListener('input', onInput);
      // an arrow key moves to the next value of the grid, not to the next of the travel's positions; the other
      // keys are left to the input
      const steps = { ArrowRight: 1, ArrowUp: 1, ArrowLeft: -1, ArrowDown: -1 };
      const onKey = event => {
        if (!stepValue || !Object.hasOwn(steps, event.key)) return;
        event.preventDefault();
        ctx.state.set(id, stepValue(ctx.state.get(id), steps[event.key]));
      };
      input.addEventListener('keydown', onKey);
      const knob = {
        id, holder, label, input, output, onInput, onKey,
        refresh() {
          const v = ctx.state.get(id), text = format(v);
          input.value = String(positionOf(v));
          input.setAttribute('aria-valuetext', model.plainText(text));
          output.innerHTML = html(text);
        }
      };
      knobs.push(knob);
      return knob;
    }
    const lengthKnob = drawnKnob('L', model.LENGTH_STEPS, model.lengthAt, model.lengthPosition, model.formatLength, (L, d) => model.snap({ L: L + d * model.L_STEP_MM }).L);
    ctx.controls.slider(layout.controls, param('wb'));
    ctx.controls.slider(layout.controls, param('wa'));
    ctx.controls.select(layout.controls, param('poling'));
    const qualityKnob = drawnKnob('Q', model.Q_COUNT - 1, model.qualityAt, model.qualityPosition, model.formatQuality);
    const bar = make('div', layout.controls, 'presets');
    const presetButtons = (ctx.card.presets || []).map(p => {
      const b = ctx.controls.button(bar, { label: p.label, onClick: () => ctx.state.applyPreset(p.id) });
      b.title = p.shows || '';
      return b;
    });
    const defaultsButton = ctx.controls.button(bar, { label: 'Defaults', onClick: () => ctx.state.reset() });
    defaultsButton.title = DEFAULT_SHOWS;

    // The plots, one column, each a figure with its SVG and its flagged messages below it
    const column = make('div', layout.plots, 'lab-plot-column');
    Object.assign(column.style, { display: 'flex', flexDirection: 'column', gap: '4px', minWidth: '0' });
    const outputs = ctx.card.outputs || [];
    const NOTE_FLAGS = { 'plot-cross-section': [], 'plot-g-length': ['strong'], 'plot-width-ratio': ['ratio'] };
    const plots = PLOT_IDS.map(id => {
      const figure = make('figure', column, 'study-plot');
      Object.assign(figure.style, { margin: '8px 0', maxWidth: `${MAX_WIDTH}px`, width: '100%', overflowX: 'hidden' });
      figure.setAttribute('aria-label', (outputs.find(o => o.id === id) || {}).title || id);
      const holder = make('div', figure, 'plot-svg');
      const legend = make('figcaption', figure, 'lab-plot-legend');
      Object.assign(legend.style, { display: 'flex', flexWrap: 'wrap', gap: '4px 12px' });
      for (const [series, label, kind] of KEYS[id]) {
        const entry = make('span', legend);
        entry.dataset.series = series;
        Object.assign(entry.style, { display: 'inline-flex', alignItems: 'center', gap: '4px' });
        const swatch = make('span', entry);
        swatch.setAttribute('aria-hidden', 'true');
        const glyph = kind === 'circle' ? circleEl(series, 10, 8)
          : kind === 'area' ? areaEl(series, STYLES[series], 'M1 14L5 10C8 3 12 3 15 10L19 14Z')
          : lineEl(series, STYLES[series], kind === 'vertical' ? 'M10 2V14' : 'M1 8H19');
        swatch.innerHTML = `<svg viewBox="0 0 20 16" width="20" height="16">${glyph}</svg>`;
        const labelNode = make('span', entry);
        for (const run of runs(label)) {
          const part = make(run.sub ? 'sub' : 'span', labelNode);
          if (run.italic) part.style.fontStyle = 'italic';
          part.textContent = run.text;
        }
      }
      const notes = NOTE_FLAGS[id].map(flag => {
        const el = make('div', column, 'lab-plot-note');
        el.dataset.note = flag;
        return { flag, el, text: null };
      });
      return { id, figure, holder, legend, notes, markup: null, shownSvg: null };
    });

    let destroyed = false, last = null;
    function render(p) {
      p.markup = plotMarkup(model, p.id, last);
      if (p.markup.svg !== p.shownSvg) { p.holder.innerHTML = p.markup.svg; p.shownSvg = p.markup.svg; }
      for (const n of p.notes) {
        const text = last.notes[n.flag];
        if (text !== n.text) { ctx.notes(n.el, text); n.text = text; }
      }
    }
    function labelReadouts() {
      const group = layout.readouts && typeof layout.readouts.querySelector === 'function' ? layout.readouts.querySelector(':scope > .readout-items') : null;
      if (group) [...group.children].forEach((node, i) => { if (last.readouts[i]) node.dataset.readout = last.readouts[i].id; });
    }
    function draw() {
      if (destroyed) return;
      last = model.compute(model.snap(ctx.state.all()));
      for (const k of knobs) k.refresh();
      for (const p of plots) render(p);
      ctx.readouts(layout.readouts, last.readouts.map(({ label, value, units }) => (units ? { label, value, units } : { label, value })));
      labelReadouts();
    }

    const unsubscribe = ctx.state.onChange(draw);
    draw();
    return {
      destroy() {
        destroyed = true;
        unsubscribe();
        for (const k of knobs) { k.input.removeEventListener('input', k.onInput); k.input.removeEventListener('keydown', k.onKey); }
        last = null;
      },
      // For the checks: the plots, the drawn knobs, the drawing helpers and the last update
      plots, knobs, lengthKnob, qualityKnob, presetButtons, defaultsButton,
      FONT, ASCENT, DESCENT, SUB, LINE2, MAX_WIDTH, MARKER_R, LEVEL_LABEL, GAP_MIN, AREA_OPACITY, PLOT_IDS, STYLES, TEXT, KEYS, TICKS, CROSS_TICKS_MAX, DEFAULT_SHOWS, YTICK_RIGHT, XTICK_BELOW,
      runs, plain, svgText, textWidth, equationLines, crossTicks, plotMarkup: (id, r) => plotMarkup(model, id, r),
      crossGeometry: (half = model.X_HALF_UM[0]) => crossGeometry(model, half), lengthGeometry: () => lengthGeometry(model), ratioGeometry: () => ratioGeometry(model),
      get last() { return last; }
    };
  });
})();

}).call(window);
