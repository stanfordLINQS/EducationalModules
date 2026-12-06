/* foster-line-resonator: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['foster-line-resonator'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // The exact admittance of a lossless section of line, open or shorted at its far end, against its Foster
  // circuit cut after N branches, with an optional remainder capacitor, in the course's sign: a signal varies
  // as e^{-i omega t}, a capacitor has Y_C = -i omega C and an inductor Y_L = i/(omega L).
  //
  // Reference line: Z0 = 50 ohm, v = c/sqrt(6.45) with c = 299792458 m/s, d0 = v/(24 GHz).
  // The length factor runs from 1 to 5: d = length d0 and tau = d/v. At factor 1 the section is
  // a quarter wavelength at 6 GHz, with tau = 1/(24 GHz). Its lumped totals are
  // L_tot = Z0 tau and C_tot = tau/Z0, and its electrical length is phi = omega tau.
  //
  //   exact:   Y_open = -i tan(phi)/Z0,   Y_short = i cot(phi)/Z0
  //   Foster:  branch n is an inductor L_n = L_tot/2 in series with C_n = 2 C_tot/a_n^2, resonant at
  //            omega_n = a_n/tau, with a_n = (n - 1/2) pi for the open end and b_n = n pi in its place for
  //            the shorted end; the shorted end adds the shunt inductor L_tot (its pole at omega = 0)
  //   cut:     the branches n = 1..N in parallel, each from the impedances of its two elements in series
  //   remainder: C_R = C_tot - sum_{n<=N} C_n (open) or C_tot/3 - sum_{n<=N} C_n (shorted), in parallel
  //
  // Samples: f_k = 0.03 GHz + k (span - 0.03 GHz)/2000, k = 0..2000. The largest error is the maximum of
  // |Y_N - Y| Z0 over the samples, leaving out a sample within 5 percent of any pole f_n > 0 of the exact
  // admittance of the chosen end, also a pole above the span whose window reaches into the band; the pole of
  // the shorted end at 0 has no window, since its shunt inductor is exact. The largest error against N
  // (N = 1..40, with and without the remainder) comes from one pass over the samples that adds the branches
  // one at a time; it depends only on the end, the span and the length, so a caller may keep it and pass it back.
  // Both sweeps add the branches as real susceptances, Im Y_n = -1/(1/(omega C_n) - omega L_n), the series
  // impedances of the two elements inverted; seriesBranch keeps the same term in complex form for the checks.
  //
  // The circuit drawn by the view comes from circuit(): the section with its length, impedance and delay, and
  // its Foster circuit cut after N branches, every element with its value at the knobs. The plots also carry
  // the kept branch frequencies, the first branch left out, the windows of the largest error and two guides
  // on the plot against N, through the values at N = 40: in proportion to 1/N without the remainder capacitor
  // and to 1/N^3 with it, the laws of the omitted-branch sum.
  //
  // Pure arithmetic: no DOM, no storage, no randomness. No NaN or infinite value leaves compute(): the traces
  // are lists of finite polylines, and a sample on a pole is flagged by its kind.

  const MINUS = '−';
  const IDS = Object.freeze(['end', 'N', 'rem', 'span', 'length']);
  const ENDS = Object.freeze(['open', 'shorted']);
  const DEFAULTS = Object.freeze({ end: 'open', N: 1, rem: false, span: 16, length: 1 });
  const N_RANGE = Object.freeze([1, 40]);
  const SPAN_RANGE = Object.freeze([4, 48]);           // GHz
  const SPAN_GRID = 10;                                // a span is k/10 GHz, k = round(10 span)

  const LENGTH_RANGE = Object.freeze([1, 5]);
  const LENGTH_GRID = 20;                             // a length factor is k/20

  // The reference line at length factor 1, in SI units
  const C_LIGHT = 299792458;                           // m/s, exact
  const PERMITTIVITY = 6.45;                           // v = c/sqrt(6.45)
  const Z0 = 50;                                       // ohm
  const F_LENGTH = 24e9;                               // Hz: d0 = v/(24 GHz)
  const V = C_LIGHT / Math.sqrt(PERMITTIVITY);
  const D = V / F_LENGTH;
  const TAU = D / V;
  const L_TOT = Z0 * TAU, C_TOT = TAU / Z0;
  const GHZ = 1e9, NH = 1e-9, FF = 1e-15, PS = 1e-12, MM = 1e-3;

  // The samples and the windows
  const SAMPLES = 2001, F_START = 0.03;                 // GHz
  const WINDOW = 0.05;                                 // the windows: |f - f_n| < 0.05 f_n
  const POLE_SAMPLE_TOL = 1e-9;                        // |f - f_n| <= 1e-9 f_n is a sample on the pole
  const EDGE_TOL = 1e-9;                               // a sample within 1e-9 f_n of a window edge lies outside it
  const N_CURVE = 40;                                  // the largest error for N = 1..40

  // Fixed frames: nothing rescales while a control moves; the frequency axes run from 0 to the span
  const IMY_AXIS = Object.freeze([-10, 10]);           // Im Y Z0
  const ERR_AXIS = Object.freeze([-7, 2]);             // log10 |Y_N - Y| Z0, that is 1e-7 to 1e2
  const ERRN_AXIS = Object.freeze([-8, 1]);            // log10 of the largest error, 1e-8 to 10
  const ERRN_X = Object.freeze([0, 41]);               // N from 1 to 40

  const GUIDE_AT = 40;                                 // the guides on the plot against N pass through N = 40

  const READOUTS = Object.freeze([
    ['r-err', 'Largest error'],
    ['r-cr', 'Remainder capacitance'],
    ['r-next', 'First branch left out'],
    ['r-branch', 'First branch'],
    ['r-d', 'Section length'],
    ['r-tau', 'Transit time']
  ]);
  const READOUT_IDS = Object.freeze(READOUTS.map(r => r[0]));
  const READOUT_LABELS = Object.freeze(Object.fromEntries(READOUTS));

  // ---------------------------------------------------------------------------
  // Complex arithmetic on [re, im]
  // ---------------------------------------------------------------------------

  const cadd = (a, b) => [a[0] + b[0], a[1] + b[1]];
  const csub = (a, b) => [a[0] - b[0], a[1] - b[1]];
  function cinv(b) {
    // Smith's algorithm for 1/b
    if (Math.abs(b[0]) >= Math.abs(b[1])) {
      const r = b[1] / b[0], d = b[0] + b[1] * r;
      return [1 / d, -r / d];
    }
    const r = b[0] / b[1], d = b[0] * r + b[1];
    return [r / d, -1 / d];
  }
  const cabs = a => Math.hypot(a[0], a[1]);

  // ---------------------------------------------------------------------------
  // The elements and the branches
  // ---------------------------------------------------------------------------

  // Element admittances at the angular frequency w (rad/s), in siemens
  const capacitor = (w, C) => [0, -w * C];              // Y_C = -i w C
  const inductor = (w, L) => [0, 1 / (w * L)];           // Y_L = i/(w L)
  // The term of the Foster sum: an inductor L in series with a capacitor C, from the impedances of its two
  // elements, which add in series; the element laws may be replaced (the checks build their mutants so)
  function seriesBranch(w, L, C, cap = capacitor, ind = inductor) {
    return cinv(cadd(cinv(ind(w, L)), cinv(cap(w, C))));
  }
  // The same term in real arithmetic, its imaginary part: the impedances -i w L and i/(w C) add to
  // i (1/(w C) - w L), whose inverse is -i/(1/(w C) - w L)
  const branchSusceptance = (w, L, C) => -1 / (1 / (w * C) - w * L);

  function checkEnd(end) {
    if (!ENDS.includes(end)) throw new RangeError(`end must be open or shorted, not ${end}`);
  }
  function checkCount(n, name) {
    if (typeof n !== 'number' || !Number.isInteger(n)) throw new TypeError(`${name} must be an integer`);
    if (n < 0) throw new RangeError(`${name} must not be negative`);
  }
  function checkLength(length) {
    if (typeof length !== 'number' || !Number.isFinite(length)) throw new TypeError('length must be a finite number');
    if (length < LENGTH_RANGE[0] || length > LENGTH_RANGE[1]) throw new RangeError('length must be in [1, 5]');
  }
  // The line at a length factor, in SI units; the exported constants remain the reference at factor 1
  function line(length = 1) {
    checkLength(length);
    return { d: D * length, tau: TAU * length, Ltot: L_TOT * length, Ctot: C_TOT * length };
  }
  // a_n = (n - 1/2) pi for the open end, b_n = n pi for the shorted end
  function poleNumber(end, n) {
    checkEnd(end); checkCount(n, 'n');
    if (n < 1) throw new RangeError('n starts at 1');
    return end === 'open' ? (n - 0.5) * Math.PI : n * Math.PI;
  }
  // Branch n: L_n = L_tot/2, C_n = 2 C_tot/a_n^2, omega_n = a_n/tau, f_n in GHz
  function branch(end, n, length = 1) {
    checkLength(length);
    const a = poleNumber(end, n), omega = a / (TAU * length);
    return { n, a, L: L_TOT * length / 2, C: 2 * C_TOT * length / (a * a), omega, f: omega / (2 * Math.PI) / GHZ };
  }
  function branches(end, N, length = 1) {
    checkLength(length); checkEnd(end); checkCount(N, 'N');
    const out = [];
    for (let n = 1; n <= N; n++) out.push(branch(end, n, length));
    return out;
  }
  // The capacitance at low frequency, C_tot (open) or C_tot/3 (shorted), less the kept branches
  function remainder(end, N, length = 1) {
    const list = branches(end, N, length);
    let sum = 0;
    for (const b of list) sum += b.C;
    return (end === 'open' ? C_TOT : C_TOT / 3) * length - sum;
  }

  // ---------------------------------------------------------------------------
  // The admittances
  // ---------------------------------------------------------------------------

  // The exact admittance at w (rad/s), in siemens
  function exactAdmittance(end, w, length = 1) {
    checkEnd(end); checkLength(length);
    const phi = w * TAU * length;
    return end === 'open' ? [0, -Math.tan(phi) / Z0] : [0, Math.cos(phi) / (Math.sin(phi) * Z0)];
  }
  // The circuit cut after N branches at w, with the remainder capacitor when rem is true; the element values
  // may be passed in (a list of branches and C_R) so that a sweep need not rebuild them
  function cutAdmittance(end, w, N, rem, elements, length = 1) {
    checkLength(length);
    const list = elements ? elements.branches : branches(end, N, length);
    let y = end === 'shorted' ? inductor(w, L_TOT * length) : [0, 0];
    for (const b of list) y = cadd(y, seriesBranch(w, b.L, b.C));
    if (rem) y = cadd(y, capacitor(w, elements ? elements.CR : remainder(end, N, length)));
    return y;
  }

  // ---------------------------------------------------------------------------
  // Samples, poles and windows
  // ---------------------------------------------------------------------------

  // f_k in GHz, k = 0..2000
  function sampleFrequencies(span) {
    const f = new Float64Array(SAMPLES);
    for (let k = 0; k < SAMPLES; k++) f[k] = F_START + k * (span - F_START) / (SAMPLES - 1);
    return f;
  }
  // The poles f_n of the exact admittance, in GHz, from 0 up to fmax: the shorted end has its pole at 0
  function exactPoles(end, fmax, length = 1) {
    checkEnd(end); checkLength(length);
    const out = end === 'shorted' ? [0] : [];
    for (let n = 1; ; n++) {
      const f = branch(end, n, length).f;
      if (f > fmax * (1 + POLE_SAMPLE_TOL)) break;
      out.push(f);
    }
    return out;
  }
  // The poles f_n > 0 whose windows |f - f_n| < 0.05 f_n reach into the band below the span
  function windowPoles(end, span, length = 1) {
    checkEnd(end); checkLength(length);
    const out = [];
    for (let n = 1; ; n++) {
      const f = branch(end, n, length).f;
      if ((1 - WINDOW) * f >= span) break;
      out.push(f);
    }
    return out;
  }
  // Strictly inside: a sample on an edge, to within EDGE_TOL f_n, is kept, so rounding never decides a tie
  const inWindow = (f, poles) => poles.some(p => Math.abs(f - p) < p * (WINDOW - EDGE_TOL));

  // ---------------------------------------------------------------------------
  // Parameters
  // ---------------------------------------------------------------------------

  // Card values, checked, clamped to their ranges and snapped to their step grids: N to an integer, the span
  // to k/10 GHz with k = round(10 span); length must be in [1, 5], then snaps to k/20
  function parameters(params) {
    if (params === null || typeof params !== 'object') throw new TypeError('parameters must be an object');
    for (const key of Object.keys(params)) if (!Object.hasOwn(DEFAULTS, key)) throw new RangeError(`Unknown parameter ${key}`);
    const p = { ...DEFAULTS, ...params };
    checkEnd(p.end); checkLength(p.length);
    if (typeof p.rem !== 'boolean') throw new TypeError('rem must be true or false');
    for (const key of ['N', 'span']) if (typeof p[key] !== 'number' || !Number.isFinite(p[key])) throw new TypeError(`${key} must be a finite number`);
    const N = Math.min(N_RANGE[1], Math.max(N_RANGE[0], Math.round(p.N))) + 0;
    const k = Math.min(SPAN_RANGE[1] * SPAN_GRID, Math.max(SPAN_RANGE[0] * SPAN_GRID, Math.round(p.span * SPAN_GRID))) + 0;
    return { end: p.end, N, rem: p.rem, span: k / SPAN_GRID, spanTenths: k, length: Math.round(p.length * LENGTH_GRID) / LENGTH_GRID };
  }
  const curveKey = (end, spanTenths, length = 1) => `${end}|${spanTenths}|${length}`;

  // ---------------------------------------------------------------------------
  // The largest error against N
  // ---------------------------------------------------------------------------

  // One pass over the samples: at each sample outside the windows the branches are added one at a time, and
  // after branch N the errors |Y_N - Y| Z0 without and with the remainder C_R(N) update their maxima
  function errorCurve(end, span, length = 1) {
    checkEnd(end); checkLength(length);
    if (typeof span !== 'number' || !Number.isFinite(span) || span <= F_START) throw new RangeError('span must be a finite number above 0.03 GHz');
    const list = branches(end, N_CURVE, length), target = (end === 'open' ? C_TOT : C_TOT / 3) * length, CR = [];
    let sum = 0;
    for (const b of list) { sum += b.C; CR.push(target - sum); }
    const f = sampleFrequencies(span), poles = windowPoles(end, span, length);
    const plain = new Float64Array(N_CURVE), withRemainder = new Float64Array(N_CURVE);
    let kept = 0;
    for (let k = 0; k < SAMPLES; k++) {
      if (inWindow(f[k], poles)) continue;
      kept++;
      // every admittance here is imaginary: b is Im Y of the cut circuit, the remainder adds -w C_R
      const w = 2 * Math.PI * f[k] * GHZ, exact = exactAdmittance(end, w, length)[1];
      let b = end === 'shorted' ? 1 / (w * L_TOT * length) : 0;
      for (let n = 0; n < N_CURVE; n++) {
        b += branchSusceptance(w, list[n].L, list[n].C);
        const e0 = Math.abs(b - exact) * Z0, e1 = Math.abs(b - w * CR[n] - exact) * Z0;
        if (e0 > plain[n]) plain[n] = e0;
        if (e1 > withRemainder[n]) withRemainder[n] = e1;
      }
    }
    return { key: curveKey(end, Math.round(span * SPAN_GRID), length), end, span, length, kept, plain: Array.from(plain), withRemainder: Array.from(withRemainder) };
  }
  // The largest error at one N, for the readout and for the checks
  function largestError(end, span, N, rem, length = 1) {
    const curve = errorCurve(end, span, length);
    return (rem ? curve.withRemainder : curve.plain)[N - 1];
  }

  // ---------------------------------------------------------------------------
  // The traces: finite polylines only
  // ---------------------------------------------------------------------------

  // Polylines of the samples (x_k, y_k) inside the frame [lo, hi]: a line ends where it leaves the frame,
  // at the crossing linear in x and y, and starts again where it comes back; an undefined sample (NaN) and
  // a break after sample k (cut(k) true, at a pole between samples k and k + 1) end the line
  function clipTrace(xs, ys, lo, hi, cut) {
    const out = [];
    let line = [], prev = null;
    const flush = () => { if (line.length > 1) out.push(line); line = []; };
    const cross = (a, b, edge) => [a[0] + (edge - a[1]) / (b[1] - a[1]) * (b[0] - a[0]), edge];
    for (let k = 0; k < xs.length; k++) {
      const y = ys[k];
      if (Number.isNaN(y)) { flush(); prev = null; continue; }
      const cur = [xs[k], Math.max(-1e300, Math.min(1e300, y))];
      const inside = cur[1] >= lo && cur[1] <= hi;
      if (prev) {
        const was = prev[1] >= lo && prev[1] <= hi;
        if (was && !inside) { line.push(cross(prev, cur, cur[1] > hi ? hi : lo)); flush(); }
        else if (!was && inside) line.push(cross(prev, cur, prev[1] > hi ? hi : lo));
        else if (!was && !inside && (prev[1] > hi) !== (cur[1] > hi)) out.push([cross(prev, cur, prev[1] > hi ? hi : lo), cross(prev, cur, cur[1] > hi ? hi : lo)]);
      }
      if (inside) line.push(cur);
      prev = cur;
      if (cut && cut(k)) { flush(); prev = null; }
    }
    flush();
    return out;
  }
  // The breaks between samples: cut(k) is true when a pole of the list lies strictly between f_k and f_k+1
  function straddles(f, poles) {
    return k => {
      if (k + 1 >= f.length) return false;
      for (const p of poles) if (f[k] < p && p < f[k + 1]) return true;
      return false;
    };
  }
  function onPole(x, poles) {
    for (const p of poles) if (Math.abs(x - p) <= POLE_SAMPLE_TOL * Math.max(p, 1e-300)) return true;
    return false;
  }

  // ---------------------------------------------------------------------------
  // Formats: U+2212 for negatives, never a negative zero; a value of exactly one prints "1"
  // ---------------------------------------------------------------------------

  // Scientific in TeX with digits significant, 1.18\times10^{-7}; an exponent of zero prints the bare digits
  function formatScientific(value, digits = 3) {
    if (!Number.isFinite(value)) throw new RangeError('formatScientific needs a finite value');
    if (value === 0) return '0';
    if (Math.abs(value) === 1) return value < 0 ? MINUS + '1' : '1';
    const [mantissa, exponent] = Math.abs(value).toExponential(digits - 1).split('e'), p = Number(exponent);
    if (p === 0) return (value < 0 ? MINUS : '') + mantissa;
    return `$${value < 0 ? MINUS : ''}${mantissa}\\times10^{${p < 0 ? MINUS : ''}${Math.abs(p)}}$`;
  }
  // digits significant, trailing zeros kept; scientific where toPrecision switches to it
  function formatSignificant(value, digits = 4) {
    if (!Number.isFinite(value)) throw new RangeError('formatSignificant needs a finite value');
    if (Math.abs(value) === 1) return value < 0 ? MINUS + '1' : '1';
    const s = Math.abs(value).toPrecision(digits);
    if (/e/.test(s)) return formatScientific(value, digits);
    if (Number(s) === 0) return s;
    return value < 0 ? MINUS + s : s;
  }
  // The largest error: three significant digits, as a decimal from 1e-4 and in scientific form below
  const ERROR_DECIMAL_FROM = 1e-4;
  const formatError = value => (Math.abs(value) < ERROR_DECIMAL_FROM && value !== 0 ? formatScientific(value, 3) : formatSignificant(value, 3));

  function readouts(values) {
    return [
      { id: 'r-err', label: READOUT_LABELS['r-err'], value: values.errText },
      { id: 'r-cr', label: READOUT_LABELS['r-cr'], value: values.crText, units: 'fF' },
      { id: 'r-next', label: READOUT_LABELS['r-next'], value: values.nextText, units: 'GHz' },
      { id: 'r-branch', label: READOUT_LABELS['r-branch'], value: values.branchText },
      { id: 'r-d', label: READOUT_LABELS['r-d'], value: values.dText, units: 'mm' },
      { id: 'r-tau', label: READOUT_LABELS['r-tau'], value: values.tauText, units: 'ps' }
    ];
  }

  // Three significant digits without an exponent, for the values printed on the drawing: 675, 75.1, 8.34,
  // 0.108, and the whole number from 1000 (3377)
  function format3(value) {
    if (!Number.isFinite(value)) throw new RangeError('format3 needs a finite value');
    const a = Math.abs(value);
    let s = a.toPrecision(3);
    if (/e/.test(s)) s = String(Math.round(a));
    return (value < 0 && Number(s) !== 0 ? MINUS : '') + s;
  }

  // ---------------------------------------------------------------------------
  // The circuit the view draws
  // ---------------------------------------------------------------------------

  // The section (Z0, its length d = (d/d0) d0, its delay tau) and its Foster circuit cut after N branches:
  // the shunt inductor L_tot of the shorted end, the N branches of L_n = L_tot/2 and C_n = 2 C_tot/a_n^2 with
  // their frequencies f_n, and the remainder capacitor C_R when it is switched on; values in nH, fF and GHz
  function circuit(s, elements, section) {
    return {
      end: s.end, N: s.N, rem: s.rem, length: s.length, poleSymbol: s.end === 'open' ? 'a' : 'b',
      line: {
        Z0, d: section.d, tau: section.tau, Ltot: section.Ltot, Ctot: section.Ctot,
        z0Text: `${Z0} Ω`, lengthText: String(s.length), dText: `${format3(section.d / MM)} mm`, tauText: `${format3(section.tau / PS)} ps`
      },
      shunt: s.end === 'shorted' ? { L: section.Ltot, text: `${format3(section.Ltot / NH)} nH` } : null,
      branchL: section.Ltot / 2, branchLText: `${format3(section.Ltot / 2 / NH)} nH`,
      branches: elements.branches.map(b => ({ n: b.n, L: b.L, C: b.C, f: b.f, cText: format3(b.C / FF), fText: format3(b.f) })),
      remainder: s.rem ? { C: elements.CR, cText: format3(elements.CR / FF), text: `${format3(elements.CR / FF)} fF` } : null,
      ctotText: `${format3(section.Ctot / FF)} fF`
    };
  }

  // ---------------------------------------------------------------------------
  // One update
  // ---------------------------------------------------------------------------

  // The update at the controls; `curve` is the largest error against N at this end, span and length when the caller
  // kept it, and is computed here otherwise
  function compute(params = {}, curve) {
    const s = parameters(params), key = curveKey(s.end, s.spanTenths, s.length), section = line(s.length);
    const C = curve && curve.key === key ? curve : errorCurve(s.end, s.span, s.length);
    const elements = { branches: branches(s.end, s.N, s.length), CR: remainder(s.end, s.N, s.length) };
    const f = sampleFrequencies(s.span), poles = exactPoles(s.end, s.span, s.length);
    const exactAll = exactPoles(s.end, s.span * (1 + WINDOW) + 1, s.length);
    const cutPoles = [...(s.end === 'shorted' ? [0] : []), ...elements.branches.map(b => b.f)];
    const exact = new Float64Array(SAMPLES), cut = new Float64Array(SAMPLES), err = new Float64Array(SAMPLES);
    const kind = new Uint8Array(SAMPLES);              // 0 defined, 1 a sample on a pole of the exact admittance
    const exactY = new Float64Array(SAMPLES), cutY = new Float64Array(SAMPLES), errY = new Float64Array(SAMPLES);
    for (let k = 0; k < SAMPLES; k++) {
      const w = 2 * Math.PI * f[k] * GHZ;
      const retainedPole = onPole(f[k], cutPoles);
      // Im Y of the cut circuit in real arithmetic, the sum of cutAdmittance term by term
      let bc = null;
      if (!retainedPole) {
        bc = s.end === 'shorted' ? 1 / (w * section.Ltot) : 0;
        for (const b of elements.branches) bc += branchSusceptance(w, b.L, b.C);
        if (s.rem) bc -= w * elements.CR;
        cut[k] = bc * Z0;
      }
      cutY[k] = bc === null ? NaN : cut[k];
      if (onPole(f[k], exactAll)) {
        kind[k] = 1;
        exactY[k] = NaN;
        errY[k] = NaN;
        continue;
      }
      const ye = exactAdmittance(s.end, w, s.length);
      exactY[k] = exact[k] = ye[1] * Z0;
      if (bc === null) { errY[k] = NaN; continue; }
      err[k] = Math.abs(bc - ye[1]) * Z0;
      errY[k] = err[k] > 0 ? Math.log10(err[k]) : -Infinity;
    }
    const xs = Array.from(f), breakExact = straddles(f, exactAll), breakCut = straddles(f, cutPoles);
    const plain = C.plain, withRemainder = C.withRemainder;
    const errNow = (s.rem ? withRemainder : plain)[s.N - 1];
    const first = branch(s.end, 1, s.length), next = branch(s.end, s.N + 1, s.length);
    const values = {
      err: errNow, errPlain: plain[s.N - 1], errWith: withRemainder[s.N - 1], CR: elements.CR,
      next: next.f, firstL: first.L, firstC: first.C, firstF: first.f,
      dText: (section.d / MM).toFixed(4), tauText: formatSignificant(section.tau / PS, 5),
      errText: formatError(errNow),
      crText: formatSignificant(elements.CR / FF, 5),
      nextText: formatSignificant(next.f, 4),
      // each relation braced with its unit inside the math, so that KaTeX does not break it after its = sign
      // and the browser cannot break between the number and its unit: a line breaks only after a comma
      branchText: `${'$'}{L_1=${formatSignificant(first.L / NH, 5)}\\ \\mathrm{nH}}$, ${'$'}{C_1=${formatSignificant(first.C / FF, 5)}\\ \\mathrm{fF}}$, ${'$'}{\\omega_1/2\\pi=${formatSignificant(first.f, 4)}\\ \\mathrm{GHz}}$`
    };
    const counts = plain.map((_, i) => i + 1);
    const errNLine = list => clipTrace(counts, list.map(e => (e > 0 ? Math.log10(e) : -Infinity)), ERRN_AXIS[0], ERRN_AXIS[1]);
    // the guides through the largest errors at N = 40: e_40 (40/N) without and e_40 (40/N)^3 with the remainder
    const guide = (e, power) => clipTrace(counts, counts.map(n => Math.log10(e * (GUIDE_AT / n) ** power)), ERRN_AXIS[0], ERRN_AXIS[1]);
    const at = e => { const y = e > 0 ? Math.log10(e) : -Infinity; return y >= ERRN_AXIS[0] && y <= ERRN_AXIS[1] ? [s.N, y] : null; };
    const windows = windowPoles(s.end, s.span, s.length).map(p => [Math.max(0, (1 - WINDOW) * p), Math.min(s.span, (1 + WINDOW) * p)]).filter(([a, b]) => b > a);
    return {
      params: { end: s.end, N: s.N, rem: s.rem, span: s.span, length: s.length }, settings: s, key, curve: C, elements, line: section,
      samples: { f, exact, cut, err, kind }, poles,
      values, readouts: readouts(values), circuit: circuit(s, elements, section),
      plots: {
        span: s.span,
        imY: {
          exact: clipTrace(xs, Array.from(exactY), IMY_AXIS[0], IMY_AXIS[1], breakExact),
          cut: clipTrace(xs, Array.from(cutY), IMY_AXIS[0], IMY_AXIS[1], breakCut),
          poles: poles.slice(),
          kept: elements.branches.filter(b => b.f <= s.span * (1 + POLE_SAMPLE_TOL)).map(b => b.f),
          next: next.f <= s.span * (1 + POLE_SAMPLE_TOL) ? next.f : null
        },
        err: clipTrace(xs, Array.from(errY), ERR_AXIS[0], ERR_AXIS[1], breakExact),
        windows,
        errN: {
          plain: errNLine(plain), withRemainder: errNLine(withRemainder), N: s.N,
          guides: { plain: guide(plain[GUIDE_AT - 1], 1), withRemainder: guide(withRemainder[GUIDE_AT - 1], 3) },
          points: { plain: at(plain[s.N - 1]), withRemainder: at(withRemainder[s.N - 1]) }
        }
      }
    };
  }

  return {
    MINUS, IDS, ENDS, DEFAULTS, N_RANGE, SPAN_RANGE, SPAN_GRID, LENGTH_RANGE, LENGTH_GRID,
    C_LIGHT, PERMITTIVITY, Z0, F_LENGTH, V, D, TAU, L_TOT, C_TOT, GHZ, NH, FF, PS, MM,
    SAMPLES, F_START, WINDOW, POLE_SAMPLE_TOL, EDGE_TOL, N_CURVE, IMY_AXIS, ERR_AXIS, ERRN_AXIS, ERRN_X,
    READOUTS, READOUT_IDS, READOUT_LABELS, ERROR_DECIMAL_FROM, GUIDE_AT,
    cadd, csub, cinv, cabs, capacitor, inductor, seriesBranch, branchSusceptance, format3, circuit, line, poleNumber, branch, branches, remainder,
    exactAdmittance, cutAdmittance, sampleFrequencies, exactPoles, windowPoles, inWindow, parameters, curveKey,
    errorCurve, largestError, clipTrace, straddles, formatScientific, formatSignificant, formatError, readouts, compute
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // Four panels. First, across the full width, the two circuits the lab compares: the section of line, open
  // or shorted at its far end, drawn with a length in proportion to d and labeled with Z0, d and tau, and
  // its Foster circuit cut after N branches (the shunt inductor L_tot of the shorted end, the branches of L_n
  // and C_n with C_n in fF and f_n in GHz under each, the remainder capacitor C_R when it is on). Side by side
  // from a drawing width of 600 px, one above the other below it. When the branches do not fit, the first
  // ones and branch N are drawn and the rest counted in a gap, so that the drawn and the counted branches
  // always add up to N. Then the three plots: the admittance, its error, and the largest error against N.
  //
  // Colors keep one meaning in every panel. plot-primary: the section and its exact admittance (solid).
  // plot-secondary: the cut circuit, its branches, its admittance (dashed), its error and the largest error
  // without C_R (solid), and a triangle at each kept branch frequency. plot-accent: the remainder capacitor
  // and the largest error with it (dashed). plot-warning: the first branch left out, a dash-dot vertical
  // where it lies in the band. plot-reference: the poles of the exact admittance (round dots) and the
  // current N (dash-dot). The muted color: the windows that the largest error leaves out (shaded) and the
  // guides in proportion to 1/N and 1/N^3 (fine dots). Line styles tell every pair apart without color, so
  // the print theme (black only) stays readable, and each mark is named in a legend under its panel.
  //
  // Each panel is its own SVG drawn at the measured width of its figure, one SVG unit per CSS pixel, every
  // text at 12 px (an element's symbol at 14 px): a 64 px left, 14 px right, 16 px top and 48 px bottom
  // margin around a plot frame, the frame height 0.55 of its width within 160 to 240 px. Fixed frames for a
  // given span: the frequency axes run from 0 to the span with ticks every 1, 2, 5, 10 or 20 GHz (the
  // smallest step with at most five steps), Im Y Z0 from -10 to 10, the errors on logarithmic axes with a
  // grid line at every decade and a label at every second one. Below a container width of 640 px the plots
  // stack at full width; from 640 px two share a row.

  const FONT = 12;                                     // px, every text of the plots and the legends
  const SYMBOL_FONT = 14;                              // px, the symbol of an element on the drawing
  const MARGIN = Object.freeze({ left: 64, right: 14, top: 16, bottom: 48 });
  const FRAME_RATIO = 0.55, FRAME_MIN = 160, FRAME_MAX = 240;
  const MIN_WIDTH = 240;                               // px: a plot is never drawn narrower
  const MIN_CIRCUIT_WIDTH = 300;                       // px: the drawing is never drawn narrower
  const SUB = 3, SUP = 5;                              // px a subscript is lowered and a superscript raised
  const NARROW_BELOW = 640;
  const MAX_PLOT_WIDTH = 720;
  const CELL_FLEX_WIDE = '1 1 max(300px, calc(50% - 8px))';
  const CELL_FLEX_NARROW = '1 1 100%';
  const SVG_NS = 'http://www.w3.org/2000/svg';
  const MINUS = '−';
  const F_STEPS = Object.freeze([1, 2, 5, 10, 20]);   // GHz
  const N_TICKS = Object.freeze([1, 10, 20, 30, 40]);
  const SHADE_OPACITY = 0.18;
  const MARK = 5;                                      // half size of a triangle and radius of a dot, px
  const STROKE = 1.5, PLATE = 2.5;

  const STYLES = Object.freeze({
    exact: Object.freeze({ role: 'primary', dash: null, width: 2, legend: 'exact section' }),
    cut: Object.freeze({ role: 'secondary', dash: '6 4', width: 2, legend: 'cut circuit' }),
    poles: Object.freeze({ role: 'reference', dash: '0 4', width: 2.5, cap: 'round', legend: 'pole of the section', sample: 'dots' }),
    kept: Object.freeze({ role: 'secondary', dash: null, width: 1.5, legend: 'kept branch', kind: 'marker', sample: 'triangle' }),
    next: Object.freeze({ role: 'warning', dash: '8 3 2 3', width: 2, legend: 'first branch left out' }),
    err: Object.freeze({ role: 'secondary', dash: null, width: 2, legend: 'error of the cut circuit' }),
    windows: Object.freeze({ role: 'muted', dash: null, width: 0, legend: 'window left out', kind: 'area', sample: 'shade' }),
    plain: Object.freeze({ role: 'secondary', dash: null, width: 2, legend: 'without C_{R}' }),
    withRemainder: Object.freeze({ role: 'accent', dash: '6 4', width: 2, legend: 'with C_{R}' }),
    guides: Object.freeze({ role: 'muted', dash: '1 3', width: 1.25, cap: 'round', legend: 'guides 1/N and 1/N^{3}' }),
    marker: Object.freeze({ role: 'reference', dash: '8 3 2 3', width: 1.5, legend: 'current N' }),
    points: Object.freeze({ role: 'reference', dash: null, width: 1.5, legend: null, kind: 'marker' })
  });
  const PLOTS = Object.freeze([
    Object.freeze({ id: 'im-y', title: 'The admittance, exact and cut', xTitle: 'f (GHz)', yTitle: 'Im Y Z_{0}', series: ['exact', 'cut', 'poles', 'kept', 'next'] }),
    Object.freeze({ id: 'err', title: 'Error of the cut circuit', xTitle: 'f (GHz)', yTitle: '|Y_{N} − Y| Z_{0}', series: ['err', 'windows', 'next'] }),
    Object.freeze({ id: 'err-n', title: 'Largest error against N', xTitle: 'N, branches kept', yTitle: 'largest error', series: ['plain', 'withRemainder', 'guides', 'marker'] })
  ]);
  const CIRCUIT_TITLE = 'The circuit being solved';
  const CIRCUIT_LEGEND = Object.freeze([['section of line', 'primary', 'line'], ['Foster circuit', 'secondary', 'coil'], ['remainder capacitor', 'accent', 'plates']]);
  // The Defaults button's tooltip: the default setting described, as a preset's shows is
  const DEFAULT_SHOWS = 'One branch';

  const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
  const r2 = v => String(Math.round(v * 100) / 100 + 0);

  // Text: "Z_{0}" is Z with the subscript 0, "10^{-6}" 10 with the superscript -6, "*C*" an italic C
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
  function svgText(s) {
    let shift = 0, out = '';
    for (const r of runs(s)) {
      const dy = r.shift - shift;
      shift = r.shift;
      const attrs = (dy ? ` dy="${dy}"` : '') + (r.shift ? ' font-size="0.8em"' : '') + (r.italic ? ' font-style="italic"' : '');
      out += attrs ? `<tspan${attrs}>${esc(r.text)}</tspan>` : esc(r.text);
    }
    return out;
  }
  function htmlText(s) {
    return runs(s).map(r => {
      const style = (r.shift ? `position:relative;top:${r.shift}px;font-size:0.8em;` : '') + (r.italic ? 'font-style:italic;' : '');
      return style ? `<span style="${style}">${esc(r.text)}</span>` : esc(r.text);
    }).join('');
  }
  // The advance of a text, an estimate from the widths of a sans-serif face with a 10 percent margin, and
  // its box: ascent 0.8 and descent 0.25 of the size, widened by its scripts
  const ADVANCE = { ' ': 0.28, '.': 0.28, ',': 0.28, '|': 0.26, '(': 0.34, ')': 0.34, '−': 0.59, '-': 0.34, '/': 0.28, '=': 0.58, '≈': 0.58, '⋯': 1,
    i: 0.23, l: 0.23, f: 0.29, t: 0.29, r: 0.34, j: 0.23, m: 0.84, w: 0.73, I: 0.28, M: 0.84, W: 0.95, 'Ω': 0.76, 'τ': 0.5 };
  const advance = c => (Object.hasOwn(ADVANCE, c) ? ADVANCE[c] : /[0-9]/.test(c) ? 0.56 : /[A-Z]/.test(c) ? 0.73 : 0.56);
  function textWidth(s, px = FONT) {
    let w = 0;
    for (const r of runs(s)) for (const c of r.text) w += advance(c) * (r.shift ? 0.85 : 1);
    return w * px * 1.1;
  }
  function textBox(s, x, y, anchor, kind, px = FONT) {
    const w = textWidth(s, px), shifts = runs(s).map(r => r.shift);
    const x0 = anchor === 'end' ? x - w : anchor === 'middle' ? x - w / 2 : x;
    return { kind, text: s, x0, x1: x0 + w, y0: y - 0.8 * px + Math.min(0, ...shifts), y1: y + 0.25 * px + Math.max(0, ...shifts) };
  }

  // Tick numerals: "0" for zero, U+2212 for negatives
  function tickText(v) {
    if (v === 0) return '0';
    const s = String(Number(Math.abs(v).toPrecision(12)));
    return v < 0 ? MINUS + s : s;
  }
  // A decade 10^p: "1" for p = 0, "10" for p = 1, otherwise 10 with the exponent raised
  const decadeText = p => (p === 0 ? '1' : p === 1 ? '10' : `10^{${p < 0 ? MINUS : ''}${Math.abs(p)}}`);
  // The frequency ticks of a span: the smallest step of F_STEPS with at most five steps
  function frequencyTicks(span) {
    const step = F_STEPS.find(s => span / s <= 5 + 1e-9) || F_STEPS[F_STEPS.length - 1];
    const out = [];
    for (let k = 0; k * step <= span + 1e-9; k++) out.push(k * step);
    return out;
  }

  // ---------------------------------------------------------------------------
  // The plots
  // ---------------------------------------------------------------------------

  // The axes of a plot at a span: domains, the ticks with their labels, and the decade grid of a log axis
  function axesSpec(id, model, span) {
    const fTicks = frequencyTicks(span).map(v => [v, tickText(v)]);
    const decades = ([a, b], labeled) => { const grid = [], ticks = []; for (let p = a; p <= b; p++) { grid.push(p); if (labeled(p)) ticks.push([p, decadeText(p)]); } return { grid, ticks }; };
    if (id === 'im-y') return { x: [0, span], y: model.IMY_AXIS.slice(), xTicks: fTicks, yTicks: [-10, -5, 0, 5, 10].map(v => [v, tickText(v)]), yGrid: [-10, -5, 0, 5, 10] };
    if (id === 'err') { const d = decades(model.ERR_AXIS, p => p % 2 === 0); return { x: [0, span], y: model.ERR_AXIS.slice(), xTicks: fTicks, yTicks: d.ticks, yGrid: d.grid }; }
    const d = decades(model.ERRN_AXIS, p => p % 2 === 0);
    return { x: model.ERRN_X.slice(), y: model.ERRN_AXIS.slice(), xTicks: N_TICKS.map(v => [v, tickText(v)]), yTicks: d.ticks, yGrid: d.grid };
  }

  // The frame of a plot at the width w
  function frameAt(axes, width) {
    const w = Math.max(MIN_WIDTH, Math.floor(width + 1e-6));     // whole pixels, never wider than the figure
    const fw = w - MARGIN.left - MARGIN.right;
    const fh = Math.round(Math.min(FRAME_MAX, Math.max(FRAME_MIN, fw * FRAME_RATIO)));
    const left = MARGIN.left, top = MARGIN.top, right = left + fw, bottom = top + fh;
    const [x0, x1] = axes.x, [y0, y1] = axes.y;
    return { width: w, height: bottom + MARGIN.bottom, left, top, right, bottom, fw, fh,
      X: x => left + fw * (x - x0) / (x1 - x0), Y: y => bottom - fh * (y - y0) / (y1 - y0) };
  }

  function pathData(lines, f) {
    let d = '';
    for (const line of lines) line.forEach(([x, y], i) => { d += `${i ? 'L' : 'M'}${r2(f.X(x))} ${r2(f.Y(y))}`; });
    return d;
  }
  const colorOf = role => (role === 'muted' ? 'var(--muted)' : `var(--plot-${role})`);
  function seriesMarkup(id, style, d) {
    const dash = (style.dash ? ` stroke-dasharray="${style.dash}"` : '') + (style.cap ? ` stroke-linecap="${style.cap}"` : '');
    return `<g class="plot-series" data-series="${id}" data-series-kind="${style.kind || 'line'}" data-role="${style.role}" stroke="${colorOf(style.role)}" stroke-width="${style.width}" fill="none"${dash}><path d="${d}" fill="none"/></g>`;
  }
  const triangle = (x, y) => `M${r2(x - MARK)} ${r2(y - MARK)}H${r2(x + MARK)}L${r2(x)} ${r2(y + MARK)}Z`;
  const dot = (x, y) => `M${r2(x - 3.5)} ${r2(y)}A3.5 3.5 0 1 0 ${r2(x + 3.5)} ${r2(y)}A3.5 3.5 0 1 0 ${r2(x - 3.5)} ${r2(y)}`;

  // The axes, ticks, grid and titles of a frame, with the box of every text
  function axesMarkup(spec, axes, f) {
    const boxes = [];
    let s = '<g class="plot-axis">';
    for (const [v, text] of axes.xTicks) {
      const x = f.X(v), y = f.bottom + 20;
      s += `<path d="M${r2(x)} ${f.top}V${f.bottom}" class="plot-grid" fill="none"/>`;
      s += `<text x="${r2(x)}" y="${y}" text-anchor="middle" font-size="${FONT}" data-tick="x">${svgText(text)}</text>`;
      boxes.push(textBox(text, x, y, 'middle', 'tick'));
    }
    for (const v of axes.yGrid) s += `<path d="M${f.left} ${r2(f.Y(v))}H${f.right}" class="plot-grid" fill="none"/>`;
    for (const [v, text] of axes.yTicks) {
      const y = f.Y(v) + 4.5;
      s += `<text x="${f.left - 6}" y="${r2(y)}" text-anchor="end" font-size="${FONT}" data-tick="y">${svgText(text)}</text>`;
      boxes.push(textBox(text, f.left - 6, y, 'end', 'tick'));
    }
    s += `<path d="M${f.left} ${f.top}V${f.bottom}H${f.right}V${f.top}H${f.left}" fill="none"/>`;
    const xt = f.bottom + 40, mid = (f.top + f.bottom) / 2, yx = 14;
    s += `<text x="${r2(f.left + f.fw / 2)}" y="${xt}" text-anchor="middle" font-size="${FONT}" data-axis="x">${svgText(spec.xTitle)}</text>`;
    boxes.push(textBox(spec.xTitle, f.left + f.fw / 2, xt, 'middle', 'axis'));
    s += `<text x="0" y="0" text-anchor="middle" font-size="${FONT}" data-axis="y" transform="translate(${yx} ${r2(mid)}) rotate(-90)">${svgText(spec.yTitle)}</text>`;
    // rotated by -90 degrees: the text runs upward, its ascent to the left of x = 14 and its descent to the right
    const w = textWidth(spec.yTitle), shifts = runs(spec.yTitle).map(r => r.shift);
    boxes.push({ kind: 'axis', text: spec.yTitle, x0: yx - 0.8 * FONT + Math.min(0, ...shifts), x1: yx + 0.25 * FONT + Math.max(0, ...shifts), y0: mid - w / 2, y1: mid + w / 2 });
    return { markup: s + '</g>', boxes };
  }

  // The full SVG of one plot at the width w
  function plotMarkup(spec, model, width, r, uid) {
    const axes = axesSpec(spec.id, model, r.plots.span), f = frameAt(axes, width), clip = `${uid}-clip`;
    const ax = axesMarkup(spec, axes, f);
    // under: marks drawn before the curves and outside the clip group; over: marks drawn after them
    let body = '', under = '', over = '';
    const vertical = x => `M${r2(f.X(x))} ${f.top}V${f.bottom}`;
    const next = r.plots.imY.next;
    if (spec.id === 'im-y') {
      const P = r.plots.imY;
      // the pole verticals lie inside the frame's x range and are drawn unclipped, so that a pole on an edge
      // (the shorted end's pole at 0, a pole at the span) shows its whole dots over the frame line
      under += seriesMarkup('poles', STYLES.poles, P.poles.map(vertical).join(''));
      if (next !== null) under += seriesMarkup('next', STYLES.next, vertical(next));
      body += seriesMarkup('exact', STYLES.exact, pathData(P.exact, f)) + seriesMarkup('cut', STYLES.cut, pathData(P.cut, f));
      // a triangle under the top edge at each kept branch frequency
      over += seriesMarkup('kept', STYLES.kept, P.kept.map(x => triangle(f.X(x), f.top + MARK + 2)).join(''));
    } else if (spec.id === 'err') {
      for (const [a, b] of r.plots.windows) {
        body += `<rect data-region="window" x="${r2(f.X(a))}" y="${f.top}" width="${r2(f.X(b) - f.X(a))}" height="${f.fh}" fill="var(--muted)" fill-opacity="${SHADE_OPACITY}" stroke="none"/>`;
      }
      body += seriesMarkup('err', STYLES.err, pathData(r.plots.err, f));
      if (next !== null) under += seriesMarkup('next', STYLES.next, vertical(next));
    } else {
      const P = r.plots.errN;
      body += seriesMarkup('guides', STYLES.guides, pathData([...P.guides.plain, ...P.guides.withRemainder], f));
      body += seriesMarkup('plain', STYLES.plain, pathData(P.plain, f)) + seriesMarkup('withRemainder', STYLES.withRemainder, pathData(P.withRemainder, f));
      body += seriesMarkup('marker', STYLES.marker, `M${r2(f.X(P.N))} ${f.top}V${f.bottom}`);
      const points = [P.points.plain, P.points.withRemainder].filter(Boolean);
      over += seriesMarkup('points', STYLES.points, points.map(([x, y]) => dot(f.X(x), f.Y(y))).join(''));
    }
    const svg = `<svg xmlns="${SVG_NS}" viewBox="0 0 ${f.width} ${f.height}" width="100%" role="img" aria-label="${esc(spec.title)}" data-output="${spec.id}">` +
      `<defs><clipPath id="${clip}"><rect x="${f.left}" y="${f.top}" width="${f.fw}" height="${f.fh}"/></clipPath></defs>` +
      ax.markup + under + `<g clip-path="url(#${clip})">${body}</g>` + over + '</svg>';
    return { svg, frame: f, axes, boxes: ax.boxes, axisMarkup: ax.markup };
  }

  // ---------------------------------------------------------------------------
  // The circuit
  // ---------------------------------------------------------------------------

  // The rows of the two blocks, from the top of each block (px)
  const LINE_ROW = Object.freeze({ title: 14, z0: 34, d: 52, bracket: 66, rail: 88, height: 122 });
  const LADDER_ROW = Object.freeze({ title: 14, lvalue: 30, rail: 46, coilA: 58, coilB: 94, cap: 120, shuntA: 66, shuntB: 114,
    ground: 144, cRow: 180, fRow: 198, gapDots: 92, gapCount: 112, gapMore: 126, height: 206 });
  const WIDE_FROM = 600;                               // px: the two blocks side by side from this drawing width
  const APPROX_GAP = 36;                               // px between the blocks, holding the sign ≈
  const APPROX_ROW = 20;                               // px: the row of the sign between the blocks, stacked
  const SLOT = 44, SLOT_MIN = 38, GAP_SLOT = 50, SHUNT_SLOT = 76, REMAINDER_SLOT = 74;
  const TERMINAL_R = 3.5, PLATE_HALF = 10, PLATE_GAP = 4, BUMP = 6, LINE_HALF = 4;

  // Which branches are drawn at a ladder width: all of them when they fit, else the first m, a gap that
  // counts the N - m - 1 left out of the drawing, and branch N
  function ladderPlan(c, room) {
    const N = c.N;
    if (N * SLOT <= room) return { slot: SLOT, shown: Array.from({ length: N }, (_, i) => i + 1), gap: null };
    let slot = SLOT, m = Math.floor((room - GAP_SLOT) / SLOT) - 1;
    if (m < 1) { m = 1; slot = Math.max(SLOT_MIN, Math.floor((room - GAP_SLOT) / 2)); }
    if (m + 1 >= N) return { slot: Math.max(SLOT_MIN, Math.floor(room / N)), shown: Array.from({ length: N }, (_, i) => i + 1), gap: null };
    return { slot, shown: [...Array.from({ length: m }, (_, i) => i + 1), N], gap: { after: m, count: N - m - 1 } };
  }

  function circuitLayout(width, c) {
    const w = Math.max(MIN_CIRCUIT_WIDTH, Math.floor(width + 1e-6)), wide = w >= WIDE_FROM;
    const lineW = wide ? Math.round(w * 0.36) : w;
    const line = { x: 0, y: 0, w: lineW, h: LINE_ROW.height };
    const ladder = wide ? { x: lineW + APPROX_GAP, y: 0, w: w - lineW - APPROX_GAP, h: LADDER_ROW.height }
      : { x: 0, y: LINE_ROW.height + APPROX_ROW, w, h: LADDER_ROW.height };
    const height = wide ? Math.max(LINE_ROW.height, LADDER_ROW.height) : ladder.y + LADDER_ROW.height;
    // the ladder: its terminal, then the shunt inductor, the branches and the remainder capacitor
    const terminal = ladder.x + 14, first = ladder.x + 30;
    const fixed = (c.shunt ? SHUNT_SLOT : 0) + (c.remainder ? REMAINDER_SLOT : 0);
    const room = ladder.x + ladder.w - 6 - first - fixed;
    return { width: w, height, wide, line, ladder, terminal, first, room, plan: ladderPlan(c, room) };
  }

  function circuitMarkup(width, c) {
    const L = circuitLayout(width, c), out = { boxes: [], bodies: [], branches: [] };
    const T = 'var(--text)', PRI = 'var(--plot-primary)', SEC = 'var(--plot-secondary)', ACC = 'var(--plot-accent)';
    let wires = '', parts = '', labels = '';
    const text = (s, x, y, anchor, id, { fill = T, px = FONT, kind = 'text', serif = false } = {}) => {
      out.boxes.push({ ...textBox(s, x, y, anchor, kind, px), id });
      return `<text x="${r2(x)}" y="${r2(y)}" text-anchor="${anchor}" font-size="${px}" fill="${fill}"${serif ? ' style="font-family:var(--serif)"' : ''} data-text="${id}">${svgText(s)}</text>`;
    };
    const ground = (x, y, id) => {
      out.bodies.push({ id, x0: x - 10, x1: x + 10, y0: y, y1: y + 19 });
      return `M${r2(x)} ${r2(y)}V${r2(y + 8)}M${r2(x - 10)} ${r2(y + 8)}H${r2(x + 10)}M${r2(x - 6)} ${r2(y + 13)}H${r2(x + 6)}M${r2(x - 2.5)} ${r2(y + 18)}H${r2(x + 2.5)}`;
    };
    const coil = (x, a, b, stroke, id) => {
      const step = (b - a) / 4;
      let d = `M${r2(x)} ${r2(a)}`;
      for (let k = 0; k < 4; k++) d += `A${BUMP} ${r2(step / 2)} 0 0 1 ${r2(x)} ${r2(a + step * (k + 1))}`;
      out.bodies.push({ id, x0: x - 1, x1: x + BUMP + 1, y0: a, y1: b });
      return `<path d="${d}" stroke="${stroke}" stroke-width="${STROKE}" fill="none" data-element="${id}"/>`;
    };
    const plates = (x, cy, stroke, id) => {
      out.bodies.push({ id, x0: x - PLATE_HALF, x1: x + PLATE_HALF, y0: cy - PLATE_GAP - 1, y1: cy + PLATE_GAP + 1 });
      return `<path d="M${r2(x - PLATE_HALF)} ${r2(cy - PLATE_GAP)}H${r2(x + PLATE_HALF)}M${r2(x - PLATE_HALF)} ${r2(cy + PLATE_GAP)}H${r2(x + PLATE_HALF)}" stroke="${stroke}" stroke-width="${PLATE}" fill="none" data-element="${id}"/>`;
    };
    const terminalAt = (x, y, id) => {
      out.bodies.push({ id: `terminal-${id}`, x0: x - TERMINAL_R, x1: x + TERMINAL_R, y0: y - TERMINAL_R, y1: y + TERMINAL_R });
      return `<circle cx="${r2(x)}" cy="${r2(y)}" r="${TERMINAL_R}" fill="var(--bg)" stroke="${T}" stroke-width="${STROKE}" data-terminal="${id}"/>`;
    };

    // The section: its terminal, the line drawn as a thin outlined bar of length in proportion to d, its far end
    const ly = L.line.y, lx = L.line.x, rail = ly + LINE_ROW.rail;
    const xs = lx + 30, avail = L.line.w - 30 - 44, xe = xs + avail * c.length / 5;
    labels += text(`Line section, ${c.end} end`, lx + 4, ly + LINE_ROW.title, 'start', 'line-title', { fill: 'var(--muted)' });
    labels += text(`*Z*_{0} = ${c.line.z0Text},  *τ* = ${c.line.tauText}`, xs, ly + LINE_ROW.z0, 'start', 'line-z0');
    labels += text(`*d* = ${c.line.lengthText} *d*_{0} = ${c.line.dText}`, xs, ly + LINE_ROW.d, 'start', 'line-d');
    const by = ly + LINE_ROW.bracket;
    wires += `M${r2(xs)} ${by - 4}V${by + 4}M${r2(xs)} ${by}H${r2(xe)}M${r2(xe)} ${by - 4}V${by + 4}`;
    out.bodies.push({ id: 'bracket', x0: xs, x1: xe, y0: by - 4, y1: by + 4 });
    parts += terminalAt(lx + 14, rail, 'line');
    wires += `M${r2(lx + 14 + TERMINAL_R)} ${rail}H${r2(xs)}`;
    parts += `<path d="M${r2(xs)} ${rail - LINE_HALF}H${r2(xe)}V${rail + LINE_HALF}H${r2(xs)}Z" stroke="${PRI}" stroke-width="2" fill="none" data-element="line" data-length="${c.length}"/>`;
    out.bodies.push({ id: 'line', x0: xs, x1: xe, y0: rail - LINE_HALF - 1, y1: rail + LINE_HALF + 1 });
    if (c.end === 'shorted') {
      wires += `M${r2(xe)} ${rail}H${r2(xe + 12)}V${rail + 14}` + ground(xe + 12, rail + 14, 'line-ground');
    } else {
      labels += text('open', xe + 6, rail + 4, 'start', 'line-open', { fill: 'var(--muted)' });
    }

    // The sign between the two circuits
    if (L.wide) labels += text('≈', L.line.w + APPROX_GAP / 2, L.ladder.y + (LADDER_ROW.rail + LADDER_ROW.ground) / 2 + 6, 'middle', 'approx', { px: 20 });
    else labels += text('≈', L.width / 2, LINE_ROW.height + APPROX_ROW - 2, 'middle', 'approx', { px: 20 });

    // The ladder
    const gy = L.ladder.y, top = gy + LADDER_ROW.rail, bottom = gy + LADDER_ROW.ground;
    const word = c.N === 1 ? 'branch' : 'branches';
    labels += text(`Foster circuit, *N* = ${c.N} ${word}`, L.ladder.x + 4, gy + LADDER_ROW.title, 'start', 'ladder-title', { fill: 'var(--muted)' });
    labels += text(`every *L*_{n} = ${c.branchLText}`, L.ladder.x + 4, gy + LADDER_ROW.lvalue, 'start', 'ladder-l');
    parts += terminalAt(L.terminal, top, 'ladder');
    labels += text('*C*_{n}', L.ladder.x + 4, gy + LADDER_ROW.cRow, 'start', 'row-c');
    labels += text('*f*_{n}', L.ladder.x + 4, gy + LADDER_ROW.fRow, 'start', 'row-f');
    let x = L.first;
    const columns = [];
    if (c.shunt) {
      const cx = x + 14;
      wires += `M${r2(cx)} ${top}V${gy + LADDER_ROW.shuntA}M${r2(cx)} ${gy + LADDER_ROW.shuntB}V${bottom}`;
      parts += coil(cx, gy + LADDER_ROW.shuntA, gy + LADDER_ROW.shuntB, SEC, 'shunt');
      labels += text('*L*_{tot}', cx + BUMP + 6, gy + 82, 'start', 'shunt-symbol', { px: SYMBOL_FONT, kind: 'symbol', serif: true });
      labels += text(c.shunt.text, cx + BUMP + 6, gy + 102, 'start', 'shunt-value');
      columns.push(cx);
      x += SHUNT_SLOT;
    }
    const plan = L.plan;
    for (const n of plan.shown) {
      const b = c.branches[n - 1], cx = x + plan.slot / 2;
      wires += `M${r2(cx)} ${top}V${gy + LADDER_ROW.coilA}M${r2(cx)} ${gy + LADDER_ROW.coilB}V${gy + LADDER_ROW.cap - PLATE_GAP}M${r2(cx)} ${gy + LADDER_ROW.cap + PLATE_GAP}V${bottom}`;
      parts += coil(cx, gy + LADDER_ROW.coilA, gy + LADDER_ROW.coilB, SEC, `L${n}`) + plates(cx, gy + LADDER_ROW.cap, SEC, `C${n}`);
      labels += text(b.cText, cx, gy + LADDER_ROW.cRow, 'middle', `c-${n}`, { kind: 'value' });
      labels += text(b.fText, cx, gy + LADDER_ROW.fRow, 'middle', `f-${n}`, { kind: 'value' });
      out.branches.push({ n, x: cx, cText: b.cText, fText: b.fText });
      columns.push(cx);
      x += plan.slot;
      if (plan.gap && n === plan.gap.after) {
        const mid = x + GAP_SLOT / 2;
        labels += text('⋯', mid, gy + LADDER_ROW.gapDots, 'middle', 'gap-dots', { px: 16 });
        labels += text(String(plan.gap.count), mid, gy + LADDER_ROW.gapCount, 'middle', 'gap-count');
        labels += text('more', mid, gy + LADDER_ROW.gapMore, 'middle', 'gap-more');
        labels += text('⋯', mid, gy + LADDER_ROW.cRow, 'middle', 'gap-c') + text('⋯', mid, gy + LADDER_ROW.fRow, 'middle', 'gap-f');
        out.gap = { count: plan.gap.count, x: mid };
        x += GAP_SLOT;
      }
    }
    if (c.remainder) {
      // set apart from the last branch, so that its value does not read as one more C_n
      const cx = x + 26, cy = (top + bottom) / 2;
      wires += `M${r2(cx)} ${top}V${r2(cy - PLATE_GAP)}M${r2(cx)} ${r2(cy + PLATE_GAP)}V${bottom}`;
      parts += plates(cx, cy, ACC, 'CR');
      labels += text('*C*_{R}', cx + PLATE_HALF + 4, cy - 6, 'start', 'remainder-symbol', { px: SYMBOL_FONT, kind: 'symbol', serif: true });
      labels += text(c.remainder.cText, cx, gy + LADDER_ROW.cRow, 'middle', 'remainder-value', { fill: ACC, kind: 'value' });
      columns.push(cx);
      x += REMAINDER_SLOT;
    }
    const last = columns.length ? columns[columns.length - 1] : L.terminal;
    wires += `M${r2(L.terminal + TERMINAL_R)} ${top}H${r2(last)}M${r2(L.terminal)} ${bottom}H${r2(last)}` + ground(L.terminal, bottom, 'ladder-ground');
    const dots = columns.flatMap(cx => [[cx, top], [cx, bottom]]).map(([px, py]) => `<circle cx="${r2(px)}" cy="${r2(py)}" r="2.5"/>`).join('');
    const svg = `<svg xmlns="${SVG_NS}" viewBox="0 0 ${L.width} ${L.height}" width="100%" role="img" aria-label="${esc(circuitAlt(c, L.plan))}" data-output="circuit" data-end="${c.end}" data-n="${c.N}">` +
      `<g fill="none" stroke="${T}" stroke-width="${STROKE}" stroke-linecap="round" data-wires="true"><path d="${wires}" fill="none"/></g>` +
      parts + `<g fill="${T}" stroke="none">${dots}</g>` + `<g stroke="none" style="font-family:var(--sans)">${labels}</g></svg>`;
    return { svg, layout: L, boxes: out.boxes, bodies: out.bodies, branches: out.branches, gap: out.gap || null };
  }

  // The drawing in words, for a reader who cannot see it
  function circuitAlt(c, plan) {
    const drawn = plan.gap ? `branches 1 to ${plan.gap.after} and branch ${c.N} drawn, ${plan.gap.count} more counted in a gap` : `all ${c.N} drawn`;
    return `Left: a section of line, ${c.end} at its far end, Z0 = ${c.line.z0Text}, d = ${c.line.lengthText} d0 = ${c.line.dText}. ` +
      `Right: its Foster circuit with ${c.N} ${c.N === 1 ? 'branch' : 'branches'} (${drawn}), each an inductor of ${c.branchLText} in series with a capacitor` +
      `${c.shunt ? `, with the shunt inductor L_tot = ${c.shunt.text}` : ''}${c.remainder ? `, and the remainder capacitor C_R = ${c.remainder.text}` : ''}.`;
  }

  // ---------------------------------------------------------------------------
  // Legends: a sample of each mark and its name
  // ---------------------------------------------------------------------------

  // The entries of a plot's legend; with an update r, only the marks the plot draws: the first branch left
  // out when it lies in the band, the kept branches and the windows when there are any
  function legendEntries(spec, r) {
    const present = id => !r || (id === 'next' ? r.plots.imY.next !== null : id === 'kept' ? r.plots.imY.kept.length > 0 : id === 'windows' ? r.plots.windows.length > 0 : true);
    return spec.series.filter(present).map(id => [STYLES[id].legend, STYLES[id].role, STYLES[id].dash, STYLES[id].width, STYLES[id].sample || 'line']);
  }
  function sampleMarkup(kind, role, dash, width) {
    const color = colorOf(role), d = dash ? ` stroke-dasharray="${dash}"` : '';
    if (kind === 'shade') return `<rect x="1" y="1" width="24" height="10" fill="${color}" fill-opacity="${SHADE_OPACITY}" stroke="none"/>`;
    if (kind === 'triangle') return `<path d="M8 2H18L13 11Z" stroke="${color}" stroke-width="${width}" fill="none"/>`;
    if (kind === 'dots') return `<path d="M3 6H25" stroke="${color}" stroke-width="${width}" stroke-linecap="round"${d} fill="none"/>`;
    if (kind === 'coil') return `<path d="M1 6H5A2 3 0 0 1 9 6A2 3 0 0 1 13 6A2 3 0 0 1 17 6A2 3 0 0 1 21 6H25" stroke="${color}" stroke-width="${STROKE}" fill="none"/>`;
    if (kind === 'plates') return `<path d="M1 6H11M15 6H25M11 1V11M15 1V11" stroke="${color}" stroke-width="${STROKE}" fill="none"/>`;
    if (kind === 'line') return `<path d="M1 6H25" stroke="${color}" stroke-width="${width}"${d} fill="none"/>`;
    return '';
  }
  function legendMarkup(entries) {
    return entries.filter(e => e[0]).map(([label, role, dash, width, kind]) => {
      const sample = sampleMarkup(kind, role, dash, width);
      return `<span class="legend-item" style="display:inline-flex;align-items:center;gap:6px;white-space:nowrap"><svg xmlns="${SVG_NS}" width="26" height="12" viewBox="0 0 26 12" style="width:26px;height:12px;flex:0 0 26px;display:inline-block" aria-hidden="true" focusable="false">${sample}</svg><span>${htmlText(label)}</span></span>`;
    }).join('');
  }
  // The circuit's legend, the remainder capacitor only when it is switched on
  const circuitLegendEntries = c => CIRCUIT_LEGEND.filter(e => e[1] !== 'accent' || (c && c.remainder)).map(([label, role, kind]) => [label, role, null, kind === 'line' ? 2 : STROKE, kind]);
  const circuitLegend = c => legendMarkup(circuitLegendEntries(c));
  // The width of a legend row: each entry's sample, gap and label, and the gaps between entries
  const LEGEND_GAP = 16;
  const legendWidth = entries => entries.filter(e => e[0]).reduce((a, [label]) => a + 26 + 6 + textWidth(label), 0) + LEGEND_GAP * Math.max(0, entries.filter(e => e[0]).length - 1);

  StudyLab.register('foster-line-resonator', function mount(root, ctx) {
    const model = ctx.model;
    const doc = root.ownerDocument || document;
    const make = (tag, parent, className) => {
      const e = doc.createElement(tag);
      if (className) e.className = className;
      if (parent) parent.appendChild(e);
      return e;
    };
    const widthOf = node => (node && typeof node.getBoundingClientRect === 'function' ? node.getBoundingClientRect().width : 0);
    // the whole pixels of a figure's width, rounded down, so that the SVG is never wider than its figure
    const figureWidth = p => Math.floor((widthOf(p.figure) || 600) + 1e-6);

    const layout = ctx.layout(root);
    ctx.controls.fromCard(layout.controls);
    // The SDK's Defaults button carries no tooltip; give it the default's description
    if (layout.controls && typeof layout.controls.querySelectorAll === 'function') {
      for (const button of layout.controls.querySelectorAll('.presets button')) {
        if (button.textContent === 'Defaults') button.title = DEFAULT_SHOWS;
      }
    }

    const grid = make('div', layout.plots, 'lab-plot-row');
    Object.assign(grid.style, { display: 'flex', flexWrap: 'wrap', gap: '0 16px', alignItems: 'flex-start' });
    const outputs = ctx.card.outputs || [];
    function panel(id, title, full) {
      const cell = make('div', grid, 'lab-plot-cell');
      Object.assign(cell.style, { flex: CELL_FLEX_NARROW, minWidth: '0', maxWidth: full ? 'none' : `${MAX_PLOT_WIDTH}px` });
      const figure = make('figure', cell, 'study-plot');
      Object.assign(figure.style, { overflowX: 'auto', margin: '0' });
      const caption = make('figcaption', figure, 'plot-title');
      caption.textContent = (outputs.find(o => o.id === id) || {}).title || title;
      Object.assign(caption.style, { display: 'block' });
      const holder = make('div', figure, 'plot-svg');
      const legend = make('div', figure, 'plot-legend');
      Object.assign(legend.style, { display: 'flex', flexDirection: 'row', flexWrap: 'wrap', gap: `4px ${LEGEND_GAP}px`, fontSize: `${FONT}px` });
      return { id, cell, figure, caption, holder, legend, width: 0, markup: null, shownSvg: null, shownLegend: null };
    }
    // The circuit across the full width, its legend, and a note under it outside the figure (the engine
    // sizes every svg of a plot figure to its width, which would stretch the radicals KaTeX draws as svg)
    const circuitPanel = panel('circuit', CIRCUIT_TITLE, true);
    const note = make('p', circuitPanel.cell, 'plot-note');
    Object.assign(note.style, { margin: '2px 0 10px', padding: '0 14px', fontSize: '13px' });
    let shownNote = null;
    const plots = PLOTS.map(spec => {
      const p = panel(spec.id, spec.title, false);
      p.spec = spec;
      return p;
    });
    const panels = [circuitPanel, ...plots];

    // The largest error against N, kept while the end, the span and the length stay
    let curve = null, misses = 0;
    let destroyed = false, last = null;
    function render(p) {
      if (!last) return;
      p.width = figureWidth(p);
      p.markup = p.id === 'circuit' ? circuitMarkup(p.width, last.circuit) : plotMarkup(p.spec, model, p.width, last, `${ctx.id}-${p.spec.id}`);
      if (p.markup.svg !== p.shownSvg) { p.holder.innerHTML = p.markup.svg; p.shownSvg = p.markup.svg; }
      p.entries = p.id === 'circuit' ? circuitLegendEntries(last.circuit) : legendEntries(p.spec, last);
      const legend = legendMarkup(p.entries);
      if (legend !== p.shownLegend) { p.legend.innerHTML = legend; p.shownLegend = legend; }
    }
    function drawNote(c) {
      const a = c.poleSymbol, an = a === 'a' ? 'a_n=(n-\\tfrac12)\\pi' : 'b_n=n\\pi';
      const text = `Under each branch, $C_n=2C_{\\mathrm{tot}}/${a}_n^2$ in fF and $f_n=${a}_n/2\\pi\\tau$ in GHz, with $${an}$ and $C_{\\mathrm{tot}}=${c.ctotText.replace(' fF', '\\ \\mathrm{fF}')}$; every branch has $L_n=L_{\\mathrm{tot}}/2$.`;
      if (text === shownNote) return;
      note.innerHTML = text.split(/(\$[^$]*\$)/).map(part => (part.startsWith('$') ? ctx.tex(part.slice(1, -1)) : esc(part))).join('');
      shownNote = text;
    }
    function draw() {
      if (destroyed) return;
      const values = ctx.state.all(), s = model.parameters(values);
      if (!curve || curve.key !== model.curveKey(s.end, s.spanTenths, s.length)) { curve = model.errorCurve(s.end, s.span, s.length); misses++; }
      last = model.compute(values, curve);
      for (const p of panels) render(p);
      drawNote(last.circuit);
      ctx.readouts(layout.readouts, last.readouts);
    }

    // The layout of the plots from the width of their container
    let narrow = null;
    function applyLayout() {
      const next = !(widthOf(layout.plots) >= NARROW_BELOW);
      if (next !== narrow) {
        narrow = next;
        for (const p of plots) p.cell.style.flex = narrow ? CELL_FLEX_NARROW : CELL_FLEX_WIDE;
      }
      for (const p of panels) if (figureWidth(p) !== p.width) render(p);
    }

    const host = typeof window !== 'undefined' ? window : null;
    const observer = typeof ResizeObserver === 'function' ? new ResizeObserver(() => { if (!destroyed) applyLayout(); }) : null;
    if (observer) { observer.observe(root); for (const p of panels) observer.observe(p.figure); }
    else if (host && typeof host.addEventListener === 'function') host.addEventListener('resize', applyLayout);
    // Redraws on every state change, which the SDK's sliders send on each input event, without debouncing
    const unsubscribe = ctx.state.onChange(draw);
    draw();
    applyLayout();
    return {
      destroy() {
        destroyed = true;
        unsubscribe();
        if (observer) observer.disconnect();
        else if (host && typeof host.removeEventListener === 'function') host.removeEventListener('resize', applyLayout);
        last = null;
      },
      // For the checks: the panels, the drawing helpers, the layout and the last update
      plots, panels, circuitPanel, note, PLOTS, STYLES, FONT, SYMBOL_FONT, MARGIN, NARROW_BELOW, MIN_WIDTH, MIN_CIRCUIT_WIDTH, DEFAULT_SHOWS, LEGEND_GAP,
      WIDE_FROM, SLOT, SLOT_MIN, GAP_SLOT, CIRCUIT_LEGEND,
      applyLayout, render: () => { for (const p of panels) render(p); },
      runs, svgText, textWidth, textBox, tickText, decadeText, frequencyTicks, axesSpec, frameAt, plotMarkup, legendEntries, legendWidth,
      ladderPlan, circuitLayout, circuitMarkup, circuitAlt, circuitLegendEntries, LADDER_ROW, LINE_ROW,
      get narrow() { return narrow; },
      get misses() { return misses; },
      get curve() { return curve; },
      get last() { return last; }
    };
  });
})();

}).call(window);
