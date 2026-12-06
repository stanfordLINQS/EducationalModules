/* level-continuum: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['level-continuum'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // One level |e> coupled with the same real g to 2N + 1 levels |k> at k Delta, k = -N..N, in the
  // frame turning at the frequency of |e> (hbar = 1, times in tau, frequencies in 1/tau):
  //   i A' = g sum_k c_k,   i c_k' = k Delta c_k + g A,   A(0) = 1, c_k(0) = 0.
  // Exact solution: the 2N + 2 roots lambda_m of F(lambda) = lambda - g^2 sum_k 1/(lambda - k Delta),
  // one in each gap between neighboring levels and one beyond each end level; the overlaps
  // P_m = |<e|chi_m>|^2 = 1/F'(lambda_m); the survival amplitude A(t) = sum_m P_m e^{-i lambda_m t}
  // and the level amplitudes c_k(t) = sum_m g P_m e^{-i lambda_m t}/(lambda_m - k Delta).
  // The spectrum is drawn twice: zoomed on |lambda| <= X, a window that grows with kappa, and in full on
  // |lambda| <= L, a frame set by the band alone, with the zoomed window shaded.
  // Pure arithmetic: no DOM, no storage, no randomness.

  const PI = Math.PI;
  const TWO_PI = 2 * PI;
  const LOG10E = Math.LOG10E;
  const IDS = Object.freeze(['g', 'delta', 'n', 'tmax', 'yscale']);
  const NUMERIC = Object.freeze(['g', 'delta', 'n', 'tmax']);
  const RANGES = Object.freeze({
    g: Object.freeze([0.05, 4]), delta: Object.freeze([0.1, 4]), n: Object.freeze([0, 400]), tmax: Object.freeze([0.01, 30])
  });
  const SCALES = Object.freeze(['linear', 'log']);
  const DEFAULTS = Object.freeze({ g: 2, delta: 1, n: 400, tmax: 0.25, yscale: 'log' });

  // Time grids: a uniform grid on [0, tmax] and a uniform refinement near t = 0
  const BASE_POINTS = 2000;
  const REFINE_POINTS = 200;
  const REFINE_SPAN = 4;          // the refinement covers [0, min(tmax, 4/max(G, N Delta))]

  // Frames
  const LOG_FLOOR = 1e-4;         // the log axis shows log10 P on [-4, 0]
  const LOG_AXIS = Object.freeze([-4, 0]);
  const LINEAR_AXIS = Object.freeze([0, 1.05]);
  const WEIGHT_FRACTION = 0.1;    // stems at least this fraction of the largest overlap stay in the frame
  const FRAME_MARGIN = 1.05;
  const ONE_LEVEL_FRAME = 1.5;    // N = 0: half-width 1.5 g
  const SPECTRUM_HEADROOM = 1.1;  // vertical frame [0, 1.1 max P_m]
  const LORENTZ_POINTS = 401;     // per family: a tangent grid that resolves the peak and a uniform one
  const OUTER_POINTS = 200;       // full spectrum: uniform Lorentzian samples on each side beyond the zoomed window
  const LABELED_REPHASINGS = 3;   // multiples of T_rec beyond the third are drawn without a label

  const NOTE_CENTRAL = 'The zoomed spectrum shows only the central interval. The full spectrum below it shows every dressed state and both band edges at $\\pm W/2$, with that interval shaded.';

  const READOUT_LABELS = Object.freeze({
    kappa: 'Decay rate',
    trec: 'Rephasing time',
    bandMemory: 'Band memory scale',
    levelsPerLinewidth: 'Levels per linewidth',
    linewidthsInBand: 'Linewidths in band',
    firstOrderEscape: 'First-order escape',
    rabiPeriod: 'Rabi population period'
  });
  const READOUT_UNITS = Object.freeze({ kappa: '\\tau^{-1}', trec: '\\tau', bandMemory: '\\tau', rabiPeriod: '\\tau' });
  const CONTINUUM_ORDER = Object.freeze(['kappa', 'trec', 'bandMemory', 'levelsPerLinewidth', 'linewidthsInBand', 'firstOrderEscape']);
  const ONE_LEVEL_ORDER = Object.freeze(['rabiPeriod', 'firstOrderEscape']);
  const FORMATS = Object.freeze({
    kappa: x => x.toFixed(3),
    trec: x => x.toFixed(4),
    bandMemory: x => x.toPrecision(5),
    levelsPerLinewidth: x => x.toFixed(2),
    linewidthsInBand: x => x.toFixed(2),
    firstOrderEscape: x => x.toFixed(3),
    rabiPeriod: x => x.toFixed(4)
  });

  // ---------------------------------------------------------------------------
  // Parameters
  // ---------------------------------------------------------------------------

  function parameters(raw = {}) {
    if (raw === null || typeof raw !== 'object') throw new TypeError('parameters must be an object');
    const p = { ...DEFAULTS };
    for (const key of Object.keys(raw)) {
      if (!IDS.includes(key)) throw new RangeError(`Unknown parameter ${key}`);
      const value = raw[key];
      if (value === undefined) continue;
      if (key === 'yscale') {
        if (!SCALES.includes(value)) throw new RangeError('yscale must be linear or log');
        p.yscale = value;
        continue;
      }
      if (typeof value !== 'number' || !Number.isFinite(value)) throw new RangeError(`${key} must be a finite number`);
      const [lo, hi] = RANGES[key];
      p[key] = Math.min(hi, Math.max(lo, value));
    }
    p.n = Math.round(p.n);
    return p;
  }

  // ---------------------------------------------------------------------------
  // The secular equation and its roots
  // ---------------------------------------------------------------------------

  // F about the level j (an integer in -N..N) at offset d, lambda = j Delta + d:
  //   F = phi(d) - g^2/d,   phi(d) = j Delta + d - g^2 sum_{k != j} 1/(d + (j - k) Delta),
  //   phi'(d) = 1 + g^2 sum_{k != j} (d + (j - k) Delta)^-2.
  // The pole term g^2/d is kept exact; phi is smooth on the half gaps next to level j.
  function smoothPart(N, delta, g2, j, d) {
    let s = 0, s2 = 0;
    for (let k = -N; k <= N; k++) {
      if (k === j) continue;
      const r = 1 / (d + (j - k) * delta);
      s += r; s2 += r * r;
    }
    return { phi: j * delta + d - g2 * s, dphi: 1 + g2 * s2 };
  }

  // One root as an offset d from level j, on the side +1 (d > 0) or -1 (d < 0), inside the
  // bracket (lo, hi) on which F increases from negative to positive. Each step replaces phi by its
  // tangent at the current offset and solves phi(d_n) + phi'(d_n)(d - d_n) = g^2/d exactly (the root
  // of the quadratic on the bracket's side, written without cancellation); a step that leaves the
  // bracket is replaced by bisection.
  function rootNearPole(N, delta, g2, j, side, lo, hi, start) {
    let d = start, iterations = 0;
    for (; iterations < 200; iterations++) {
      const { phi, dphi } = smoothPart(N, delta, g2, j, d);
      const f = phi - g2 / d;
      if (f === 0) break;
      if (f < 0) lo = d; else hi = d;
      const B = phi - dphi * d, D = Math.sqrt(B * B + 4 * dphi * g2);
      let next = side > 0
        ? (B >= 0 ? 2 * g2 / (B + D) : (D - B) / (2 * dphi))
        : (B <= 0 ? 2 * g2 / (B - D) : (-B - D) / (2 * dphi));
      if (Math.abs(next - d) <= 4e-16 * Math.abs(d)) break;
      if (!(next > lo && next < hi)) next = 0.5 * (lo + hi);
      d = next;
      if (hi - lo <= 4e-16 * Math.max(Math.abs(lo), Math.abs(hi))) break;
    }
    const { dphi } = smoothPart(N, delta, g2, j, d);
    return { pole: j, offset: d, lambda: j * delta + d, P: 1 / (dphi + g2 / (d * d)), iterations: iterations + 1 };
  }

  // The 2N + 2 roots in increasing order: one below -N Delta, one in each gap (k Delta, (k + 1) Delta)
  // written from the nearer level (chosen by the sign of F at the middle of the gap), one above N Delta.
  // Beyond the end levels a root satisfies |lambda| - N Delta <= G = g sqrt(2N + 1), so the outer
  // brackets end at N Delta + G + Delta.
  function solve(g, delta, n) {
    if (!(g > 0) || !Number.isFinite(g)) throw new RangeError('g must be positive');
    if (!(delta > 0) || !Number.isFinite(delta)) throw new RangeError('delta must be positive');
    if (!Number.isInteger(n) || n < 0) throw new RangeError('n must be a nonnegative integer');
    const N = n, g2 = g * g, G = g * Math.sqrt(2 * N + 1), M = 2 * N + 2;
    const lambda = new Float64Array(M), P = new Float64Array(M), offset = new Float64Array(M), pole = new Int32Array(M);
    let iterations = 0;
    if (N === 0) {
      // F = lambda - g^2/lambda: lambda = -g, g with P = 1/2 each
      lambda[0] = -g; lambda[1] = g; P[0] = 0.5; P[1] = 0.5; offset[0] = -g; offset[1] = g;
      return { g, delta, N, G, lambda, P, offset, pole, iterations };
    }
    const far = G + delta;
    const found = [rootNearPole(N, delta, g2, -N, -1, -far, 0, -far)];
    for (let k = -N; k < N; k++) {
      const { phi } = smoothPart(N, delta, g2, k, delta / 2);
      const fMid = phi - g2 / (delta / 2);
      found.push(fMid > 0
        ? rootNearPole(N, delta, g2, k, 1, 0, delta / 2, delta / 2)
        : rootNearPole(N, delta, g2, k + 1, -1, -delta / 2, 0, -delta / 2));
    }
    found.push(rootNearPole(N, delta, g2, N, 1, 0, far, far));
    found.forEach((r, m) => { lambda[m] = r.lambda; P[m] = r.P; offset[m] = r.offset; pole[m] = r.pole; iterations += r.iterations; });
    return { g, delta, N, G, lambda, P, offset, pole, iterations };
  }

  // A(t) = sum_m P_m e^{-i lambda_m t}, summed directly
  function amplitude(sol, t) {
    let re = 0, im = 0;
    for (let m = 0; m < sol.lambda.length; m++) {
      const a = sol.lambda[m] * t;
      re += sol.P[m] * Math.cos(a);
      im -= sol.P[m] * Math.sin(a);
    }
    return [re, im];
  }

  // Every amplitude at time t, with lambda_m - k Delta = offset_m + (pole_m - k) Delta written from
  // the stored offsets. The solution of the same g, Delta and N may be passed to avoid solving again.
  function state(params, t, solution = null) {
    const p = parameters(params);
    if (typeof t !== 'number' || !Number.isFinite(t)) throw new RangeError('t must be a finite number');
    const sol = solution && solution.g === p.g && solution.delta === p.delta && solution.N === p.n ? solution : solve(p.g, p.delta, p.n);
    const M = sol.lambda.length, N = sol.N, delta = sol.delta, g = sol.g;
    const er = new Float64Array(M), ei = new Float64Array(M);
    let ar = 0, ai = 0;
    for (let m = 0; m < M; m++) {
      const a = sol.lambda[m] * t;
      er[m] = sol.P[m] * Math.cos(a); ei[m] = -sol.P[m] * Math.sin(a);
      ar += er[m]; ai += ei[m];
    }
    const c = new Array(2 * N + 1), k = new Array(2 * N + 1);
    for (let j = 0; j <= 2 * N; j++) {
      const q = j - N;
      let re = 0, im = 0;
      for (let m = 0; m < M; m++) {
        const r = 1 / (sol.offset[m] + (sol.pole[m] - q) * delta);
        re += er[m] * r; im += ei[m] * r;
      }
      c[j] = [g * re, g * im];
      k[j] = q;
    }
    return { A: [ar, ai], c, k };
  }

  // ---------------------------------------------------------------------------
  // Scales and readouts
  // ---------------------------------------------------------------------------

  function sinc(x) { return x === 0 ? 1 : Math.sin(x) / x; }

  // L_1(t) = g^2 t^2 sum_k sinc^2(k Delta t/2)
  function firstOrderEscape(g, delta, n, t) {
    let s = 0;
    for (let k = -n; k <= n; k++) { const v = sinc(k * delta * t / 2); s += v * v; }
    return g * g * t * t * s;
  }

  function scales(g, delta, n) {
    const W = (2 * n + 1) * delta, kappa = TWO_PI * g * g / delta;
    return { W, kappa, G: g * Math.sqrt(2 * n + 1), trec: TWO_PI / delta, bandMemory: TWO_PI / W, rabiPeriod: PI / g };
  }

  function readoutValues(p, sc) {
    const L1 = firstOrderEscape(p.g, p.delta, p.n, p.tmax);
    if (p.n === 0) {
      return { kappa: null, trec: null, bandMemory: null, levelsPerLinewidth: null, linewidthsInBand: null, firstOrderEscape: L1, rabiPeriod: sc.rabiPeriod };
    }
    return {
      kappa: sc.kappa, trec: sc.trec, bandMemory: sc.bandMemory,
      levelsPerLinewidth: sc.kappa / p.delta, linewidthsInBand: sc.W / sc.kappa,
      firstOrderEscape: L1, rabiPeriod: null
    };
  }

  function readoutItems(n, values) {
    return (n === 0 ? ONE_LEVEL_ORDER : CONTINUUM_ORDER).map(id => {
      const item = { id, label: READOUT_LABELS[id], value: FORMATS[id](values[id]) };
      if (READOUT_UNITS[id]) item.units_tex = READOUT_UNITS[id];
      return item;
    });
  }

  // ---------------------------------------------------------------------------
  // The spectrum frame
  // ---------------------------------------------------------------------------

  // X = max(min(W/2 + g, max(2.5 kappa, 6 Delta)), 1.05 max{|lambda_m| : P_m >= 0.1 max P}); X = 1.5 g for N = 0
  function spectrumFrame(sol, sc) {
    let pMax = 0;
    for (const w of sol.P) pMax = Math.max(pMax, w);
    const top = SPECTRUM_HEADROOM * pMax;
    if (sol.N === 0) return { spectrumHalfWidth: ONE_LEVEL_FRAME * sol.g, centralOnly: false, top, pMax, central: null, weighted: null };
    let reach = 0;
    for (let m = 0; m < sol.P.length; m++) if (sol.P[m] >= WEIGHT_FRACTION * pMax) reach = Math.max(reach, Math.abs(sol.lambda[m]));
    const central = Math.min(sc.W / 2 + sol.g, Math.max(2.5 * sc.kappa, 6 * sol.delta));
    const weighted = FRAME_MARGIN * reach;
    const X = Math.max(central, weighted);
    const edge = sc.W / 2; // the band edge W/2 = (N + 1/2) Delta
    return { spectrumHalfWidth: X, centralOnly: reach > X || edge > X, top, pMax, central, weighted };
  }

  // (Delta/2 pi) kappa/(lambda^2 + kappa^2/4), in the units of the overlaps
  function lorentzian(lambda, g, delta) {
    const kappa = TWO_PI * g * g / delta;
    return delta / TWO_PI * kappa / (lambda * lambda + kappa * kappa / 4);
  }

  // The tick step of the SDK's axis on [-L, L] with three ticks, its narrow layout: the first of 1, 2, 5
  // and 10 times a power of ten at or above 2L/3 (lab-sdk.js ticks())
  function narrowTickStep(L) {
    const raw = 2 * L / 3, pow = 10 ** Math.floor(Math.log10(raw)), f = raw / pow;
    return (f <= 1 ? 1 : f <= 2 ? 2 : f <= 5 ? 5 : 10) * pow;
  }

  // The full frame's half-width. First L0 = max(X, 1.05 max(max_m |lambda_m|, W/2)) for N >= 1 and L0 = X = 1.5 g
  // for N = 0, which holds every dressed frequency and both band edges and contains the zoomed interval
  // [-X, X]. Then L = max(L0, s) with s the narrow tick step on [-L0, L0]: when s exceeds L0 a phone-width
  // axis would label only zero, so the frame widens to +-s, where the ticks -s, 0 and s fall on it.
  function fullHalfWidth(sol, sc, X) {
    let L0 = X;
    if (sol.N > 0) {
      let reach = 0;
      for (const x of sol.lambda) reach = Math.max(reach, Math.abs(x));
      L0 = Math.max(X, FRAME_MARGIN * Math.max(reach, sc.W / 2));
    }
    return Math.max(L0, narrowTickStep(L0));
  }

  // ---------------------------------------------------------------------------
  // The survival trajectory
  // ---------------------------------------------------------------------------

  // A on count uniform times of [0, span] by the rotation recurrence: each root's term is multiplied
  // by e^{-i lambda_m h} per step h
  function amplitudeOnGrid(sol, span, count) {
    const h = span / (count - 1), re = new Float64Array(count), im = new Float64Array(count), times = new Float64Array(count);
    for (let j = 0; j < count; j++) times[j] = span * j / (count - 1);
    times[count - 1] = span;
    for (let m = 0; m < sol.lambda.length; m++) {
      const zr = Math.cos(sol.lambda[m] * h), zi = -Math.sin(sol.lambda[m] * h);
      let ar = sol.P[m], ai = 0;
      for (let j = 0; j < count; j++) {
        re[j] += ar; im[j] += ai;
        const nr = ar * zr - ai * zi;
        ai = ar * zi + ai * zr; ar = nr;
      }
    }
    return { times, re, im };
  }

  // One level: A(t) = cos(g t) in closed form
  function oneLevelOnGrid(g, span, count) {
    const re = new Float64Array(count), im = new Float64Array(count), times = new Float64Array(count);
    for (let j = 0; j < count; j++) { times[j] = span * j / (count - 1); re[j] = Math.cos(g * times[j]); }
    times[count - 1] = span; re[count - 1] = Math.cos(g * span);
    return { times, re, im };
  }

  function refineSpan(sol, tmax) {
    return Math.min(tmax, REFINE_SPAN / Math.max(sol.G, sol.N * sol.delta));
  }

  // The two grids merged in time order, a time on both kept once
  function trajectory(sol, tmax) {
    const grid = sol.N === 0 ? (span, count) => oneLevelOnGrid(sol.g, span, count) : (span, count) => amplitudeOnGrid(sol, span, count);
    const base = grid(tmax, BASE_POINTS), fine = grid(refineSpan(sol, tmax), REFINE_POINTS);
    const total = BASE_POINTS + REFINE_POINTS;
    const times = new Float64Array(total), re = new Float64Array(total), im = new Float64Array(total);
    let i = 0, j = 0, out = 0;
    const take = (src, at) => { times[out] = src.times[at]; re[out] = src.re[at]; im[out] = src.im[at]; out++; };
    while (i < BASE_POINTS || j < REFINE_POINTS) {
      if (j >= REFINE_POINTS || (i < BASE_POINTS && base.times[i] < fine.times[j])) take(base, i++);
      else if (i >= BASE_POINTS || fine.times[j] < base.times[i]) take(fine, j++);
      else { take(base, i++); j++; }
    }
    const survival = new Float64Array(out);
    for (let q = 0; q < out; q++) survival[q] = re[q] * re[q] + im[q] * im[q];
    const sc = scales(sol.g, sol.delta, sol.N);
    const T = times.slice(0, out);
    const exponential = sol.N === 0 ? null : T.map(t => Math.exp(-sc.kappa * t));
    const quadratic = T.map(t => 1 - sc.G * sc.G * t * t);
    return { tmax, times: T, re: re.slice(0, out), im: im.slice(0, out), survival, overlays: { exponential, quadratic } };
  }

  // ---------------------------------------------------------------------------
  // Plot data
  // ---------------------------------------------------------------------------

  // A curve cut at the top of the frame: the crossing is interpolated, the part above it left out
  function cutAtTop(points, top) {
    const out = [];
    for (let q = 0; q < points.length; q++) {
      const [x, y] = points[q];
      const inside = y <= top;
      if (q > 0) {
        const [x0, y0] = points[q - 1];
        const was = y0 <= top;
        if (was !== inside) {
          const xc = x0 + (x - x0) * (top - y0) / (y - y0);
          if (was) out.push([xc, top], [NaN, NaN]);
          else out.push([xc, top]);
        }
      }
      if (inside) out.push([x, y]);
    }
    while (out.length && !Number.isFinite(out[out.length - 1][0])) out.pop();
    return out;
  }

  // The stems (lambda_m, 0)-(lambda_m, P_m) with |lambda_m| <= X, a NaN gap between neighbors
  function stemsWithin(sol, X) {
    const stems = [];
    for (let m = 0; m < sol.lambda.length; m++) {
      const x = sol.lambda[m];
      if (Math.abs(x) > X) continue;
      if (stems.length) stems.push([NaN, NaN]);
      stems.push([x, 0], [x, sol.P[m]]);
    }
    return stems;
  }

  // The dense Lorentzian on [-X, X]: a tangent grid lambda = (kappa/2) tan(theta), which resolves the
  // peak, merged with a uniform grid
  function lorentzCurve(sol, sc, X) {
    const half = sc.kappa / 2, thetaMax = Math.atan(X / half), xs = [];
    for (let q = 0; q < LORENTZ_POINTS; q++) {
      const s = -1 + 2 * q / (LORENTZ_POINTS - 1);
      xs.push(s === 0 ? 0 : half * Math.tan(s * thetaMax), s * X);
    }
    xs[xs.length - 1] = X; xs.sort((a, b) => a - b);
    const curve = [];
    for (const x of xs) if (!curve.length || x !== curve[curve.length - 1][0]) curve.push([Math.max(-X, Math.min(X, x)), lorentzian(x, sol.g, sol.delta)]);
    return curve;
  }

  function spectrumPlot(sol, sc, frame) {
    const X = frame.spectrumHalfWidth, top = frame.top, N = sol.N;
    const stems = stemsWithin(sol, X);
    const out = { domain: { x: [-X, X], y: [0, top] }, stems, lorentzian: null, clipped: false, edges: [], annotations: [] };
    if (N === 0) return out;
    const half = sc.kappa / 2, curve = lorentzCurve(sol, sc, X);
    const peak = lorentzian(0, sol.g, sol.delta);
    out.clipped = peak > top;
    out.lorentzian = out.clipped ? cutAtTop(curve, top) : curve;
    const edge = sc.W / 2; // the band edges at +-W/2 = +-(N + 1/2) Delta, as in the module's figures
    if (edge <= X) out.edges = [[-edge, 0], [-edge, top], [NaN, NaN], [edge, 0], [edge, top]];
    if (half <= X) out.annotations = [{ type: 'vline', x: -half, label: '−κ/2', role: 'accent' }, { type: 'vline', x: half, label: '+κ/2', role: 'accent' }];
    return out;
  }

  // The full spectrum on [-L, L] at the zoomed panel's height: every stem, the Lorentzian on the zoomed
  // panel's own samples inside [-X, X] and on OUTER_POINTS uniform samples on each side beyond them, both
  // band edges, and the zoomed interval [-X, X] as a shaded rectangle from 0 to the top (shade, an area
  // series). No marks: at +-kappa/2 they would crowd the center of a wide frame.
  function fullSpectrumPlot(sol, sc, frame) {
    const X = frame.spectrumHalfWidth, top = frame.top, N = sol.N, L = fullHalfWidth(sol, sc, X);
    const out = {
      domain: { x: [-L, L], y: [0, top] }, zoom: [-X, X], shade: [[-X, top], [X, top]],
      stems: stemsWithin(sol, Infinity), lorentzian: null, clipped: false, edges: [], annotations: []
    };
    if (N === 0) return out;
    const left = [], right = [];
    if (L > X) {
      for (let q = 1; q <= OUTER_POINTS; q++) {
        const x = q === OUTER_POINTS ? L : X + (L - X) * q / OUTER_POINTS, y = lorentzian(x, sol.g, sol.delta);
        right.push([x, y]); left.unshift([-x, y]);
      }
    }
    const curve = left.concat(lorentzCurve(sol, sc, X), right);
    out.clipped = lorentzian(0, sol.g, sol.delta) > top;
    out.lorentzian = out.clipped ? cutAtTop(curve, top) : curve;
    const edge = sc.W / 2; // inside the frame, since L >= 1.05 W/2
    out.edges = [[-edge, 0], [-edge, top], [NaN, NaN], [edge, 0], [edge, top]];
    return out;
  }

  function survivalPlot(traj, sc, n, yscale) {
    const log = yscale === 'log', axis = log ? LOG_AXIS : LINEAR_AXIS, floor = log ? LOG_FLOOR : 0;
    const map = log ? v => (v >= LOG_FLOOR ? Math.log10(v) : NaN) : v => v;
    const T = traj.times, count = T.length;
    const exact = new Array(count);
    for (let q = 0; q < count; q++) exact[q] = [T[q], map(traj.survival[q])];
    let exponential = null;
    if (traj.overlays.exponential) {
      exponential = new Array(count);
      for (let q = 0; q < count; q++) exponential[q] = [T[q], log ? (sc.kappa * T[q] * LOG10E <= 4 ? -sc.kappa * T[q] * LOG10E : NaN) : traj.overlays.exponential[q]];
    }
    // the parabola 1 - G^2 t^2 up to the floor of the axis, ending exactly on it
    const cut = Math.sqrt((1 - floor) / (sc.G * sc.G));
    const quadratic = [];
    for (let q = 0; q < count && T[q] < cut; q++) quadratic.push([T[q], log ? Math.log10(traj.overlays.quadratic[q]) : traj.overlays.quadratic[q]]);
    if (cut <= traj.tmax) quadratic.push([cut, log ? LOG_AXIS[0] : 0]);
    const marks = [];
    if (n > 0) {
      marks.push({ x: sc.bandMemory, label: '2π/W' }, { x: 1 / sc.kappa, label: '1/κ' });
      for (let k = 1; k * sc.trec <= traj.tmax; k++) marks.push({ x: k * sc.trec, label: k > LABELED_REPHASINGS ? '' : k === 1 ? 'T_rec' : `${k}T_rec` });
    }
    const span = axis[1] - axis[0];
    const annotations = marks.filter(m => m.x > 0 && m.x <= traj.tmax).sort((a, b) => a.x - b.x)
      .map((m, i) => (m.label ? { type: 'vline', x: m.x, y: axis[1] - (i % 3) * 0.09 * span, label: m.label, role: 'accent' } : { type: 'vline', x: m.x, role: 'accent' }));
    return {
      domain: { x: [0, traj.tmax], y: axis.slice() },
      yLabel: log ? 'Log10 of survival probability' : 'Survival probability',
      exact, exponential, quadratic, annotations
    };
  }

  // ---------------------------------------------------------------------------
  // The equation display with the current values
  // ---------------------------------------------------------------------------

  function texValue(x) { return String(Number(x.toFixed(3))); }
  function definition(p) {
    const title = 'The Hamiltonian with the current values';
    const g = texValue(p.g), N = p.n;
    if (N === 0) {
      return {
        title,
        tex: `\\begin{gathered}\\frac{\\hat H}{\\hbar}=(${g}\\,\\tau^{-1})\\big(|0\\rangle\\langle e|+|e\\rangle\\langle 0|\\big)\\\\` +
          '|\\psi(0)\\rangle=|e\\rangle,\\qquad 2\\ \\text{states}\\end{gathered}'
      };
    }
    const d = texValue(p.delta), sum = `\\sum_{k=-${N}}^{${N}}`;
    return {
      title,
      tex: `\\begin{gathered}\\frac{\\hat H}{\\hbar}=${sum}k\\,(${d}\\,\\tau^{-1})\\,|k\\rangle\\langle k|+(${g}\\,\\tau^{-1})${sum}\\big(|k\\rangle\\langle e|+|e\\rangle\\langle k|\\big)\\\\` +
        `|\\psi(0)\\rangle=|e\\rangle,\\qquad ${2 * N + 2}\\ \\text{states}\\end{gathered}`
    };
  }

  // ---------------------------------------------------------------------------
  // One update. A previous result with the same g, Delta and N lends its roots; with the same tmax
  // as well, its trajectory. The vertical scale changes only the plot data.
  // ---------------------------------------------------------------------------

  function compute(params = {}, previous = null) {
    const p = parameters(params);
    const key = `${p.g}|${p.delta}|${p.n}`;
    let solution = null, traj = null;
    if (previous && previous.key === key && previous.solution) {
      solution = previous.solution;
      if (previous.trajectory && previous.trajectory.tmax === p.tmax) traj = previous.trajectory;
    }
    if (!solution) solution = solve(p.g, p.delta, p.n);
    if (!traj) traj = trajectory(solution, p.tmax);
    const sc = scales(p.g, p.delta, p.n);
    const readouts = readoutValues(p, sc);
    const frame = spectrumFrame(solution, sc);
    const spectrum = spectrumPlot(solution, sc, frame);
    const fullSpectrum = fullSpectrumPlot(solution, sc, frame);
    return {
      params: p, key, solution, trajectory: traj,
      times: traj.times, survival: traj.survival, overlays: traj.overlays,
      scales: sc, readouts, readoutItems: readoutItems(p.n, readouts),
      frame: { spectrumHalfWidth: frame.spectrumHalfWidth, fullHalfWidth: fullSpectrum.domain.x[1], centralOnly: frame.centralOnly, top: frame.top, lorentzianPeak: p.n > 0 ? lorentzian(0, p.g, p.delta) : null, clipped: spectrum.clipped },
      note: frame.centralOnly ? NOTE_CENTRAL : '',
      definition: definition(p),
      plots: { spectrum, fullSpectrum, survival: survivalPlot(traj, sc, p.n, p.yscale) }
    };
  }

  return {
    PI, IDS, NUMERIC, RANGES, SCALES, DEFAULTS, BASE_POINTS, REFINE_POINTS, REFINE_SPAN, LOG_FLOOR, LOG_AXIS, LINEAR_AXIS,
    WEIGHT_FRACTION, FRAME_MARGIN, ONE_LEVEL_FRAME, SPECTRUM_HEADROOM, LORENTZ_POINTS, OUTER_POINTS, LABELED_REPHASINGS, NOTE_CENTRAL, READOUT_LABELS, READOUT_UNITS,
    CONTINUUM_ORDER, ONE_LEVEL_ORDER,
    parameters, smoothPart, rootNearPole, solve, amplitude, state, sinc, firstOrderEscape, scales, readoutValues,
    readoutItems, spectrumFrame, lorentzian, narrowTickStep, fullHalfWidth, stemsWithin, lorentzCurve, amplitudeOnGrid, refineSpan, trajectory, cutAtTop,
    spectrumPlot, fullSpectrumPlot, survivalPlot,
    texValue, definition, compute
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // Roles and line styles: the exact results plot-primary, solid (the overlaps as stems, each stem
  // its own path); the Lorentzian and the exponential plot-reference, dashed 6 4; the parabola and
  // the band edges plot-bound, long dashes 12 5; the marks at +-kappa/2, 2 pi/W, 1/kappa and the
  // multiples of T_rec are labeled vertical annotations in plot-accent. Three panels: the zoomed
  // spectrum, the full spectrum with the zoomed window as a light plot-reference area (the muted
  // token) behind its stems, and the survival. The SDK keeps a plot's axis options for its lifetime,
  // so when a frame changes the view destroys that plot and makes a new one in the same slot;
  // otherwise it only updates the series.
  const DASHED = '6 4';
  const LONG_DASHES = '12 5';
  const SPECTRUM_TITLE = 'Overlap spectrum, zoomed';
  const FULL_TITLE = 'Full overlap spectrum';
  const SURVIVAL_TITLE = 'Survival probability';
  const SPECTRUM_X = 'Dressed frequency λₘ (1/τ)';
  const SPECTRUM_Y = 'Overlap Pₘ';
  const SURVIVAL_X = 'Time (τ)';
  // The zoomed half-width in the legend of the full panel, to four significant digits
  const short = x => String(Number(x.toPrecision(4)));
  // The shaded window's legend swatch as a light block, like the fill, instead of the SDK's thin bar
  const SHADE_SWATCH = Object.freeze({ width: '14px', height: '10px', opacity: '0.35' });

  StudyLab.register('level-continuum', function mount(root, ctx) {
    const model = ctx.model;
    const doc = root.ownerDocument || document;
    const make = (tag, parent, className) => {
      const e = doc.createElement(tag);
      if (className) e.className = className;
      if (parent) parent.appendChild(e);
      return e;
    };

    // The equation display stays at the top of the interactive area
    const definition = make('section', root, 'lab-state-definition');
    Object.assign(definition.style, { padding: '16px 20px', minWidth: '0', fontSize: '14px' });
    definition.setAttribute('aria-label', 'The Hamiltonian with the current values');
    definition.setAttribute('aria-live', 'polite');
    const definitionTitle = make('strong', definition);
    const definitionEquation = make('div', definition);
    Object.assign(definitionEquation.style, { maxWidth: '100%', overflowX: 'auto' });
    definitionEquation.setAttribute('tabindex', '0');
    definitionEquation.setAttribute('role', 'group');
    definitionEquation.setAttribute('aria-label', 'Equation with the current values');
    let definitionTex = null;

    const layout = ctx.layout(root);
    ctx.controls.fromCard(layout.controls);

    // One slot per panel: the zoomed spectrum, the full spectrum, the survival; a slot holds the current plot of its panel
    const slots = { spectrum: make('div', layout.plots, 'lab-plot-slot'), full: make('div', layout.plots, 'lab-plot-slot'), survival: make('div', layout.plots, 'lab-plot-slot') };
    const outputs = { spectrum: 'spectrum-panel', full: 'full-spectrum-panel', survival: 'survival-panel' };
    const panels = { spectrum: null, full: null, survival: null };
    function panel(name, options) {
      const signature = JSON.stringify(options);
      const current = panels[name];
      if (current && current.signature === signature) return current.chart;
      if (current) {
        current.chart.destroy();
        slots[name].replaceChildren();
      }
      const chart = ctx.plot(slots[name], options);
      if (chart.svg && chart.svg.setAttribute) chart.svg.setAttribute('data-output', outputs[name]);
      panels[name] = { chart, signature };
      return chart;
    }

    function spectrumOptions(r) {
      const d = r.plots.spectrum.domain;
      return { title: SPECTRUM_TITLE, x: { label: SPECTRUM_X, domain: d.x.slice() }, y: { label: SPECTRUM_Y, domain: d.y.slice() }, legend: true };
    }
    function fullOptions(r) {
      const d = r.plots.fullSpectrum.domain;
      return { title: FULL_TITLE, x: { label: SPECTRUM_X, domain: d.x.slice() }, y: { label: SPECTRUM_Y, domain: d.y.slice() }, legend: true };
    }
    function survivalOptions(r) {
      const s = r.plots.survival;
      return { title: SURVIVAL_TITLE, x: { label: SURVIVAL_X, domain: s.domain.x.slice() }, y: { label: s.yLabel, domain: s.domain.y.slice() }, legend: true };
    }
    function spectrumSeries(r) {
      const s = r.plots.spectrum;
      const out = [{ id: 'stems', label: 'overlaps Pₘ (stems)', role: 'primary', kind: 'line', width: 1.5, points: s.stems }];
      // For one level no Lorentzian and no band edges are drawn
      if (s.lorentzian) out.push({ id: 'lorentzian', label: s.clipped ? 'Lorentzian (clipped)' : 'Lorentzian (dashed)', role: 'reference', kind: 'line', width: 2, dash: DASHED, points: s.lorentzian });
      if (s.edges.length) out.push({ id: 'band-edges', label: 'band edge ±W/2 (long dashes)', role: 'bound', kind: 'line', width: 1, dash: LONG_DASHES, points: s.edges });
      return out;
    }
    // The shaded window first, so that the stems and curves are drawn over it
    function fullSeries(r) {
      const s = r.plots.fullSpectrum;
      const out = [
        { id: 'zoom-window', label: `zoomed window |λₘ| ≤ ${short(s.zoom[1])} (shaded)`, role: 'reference', kind: 'area', width: 1, points: s.shade },
        { id: 'stems', label: 'overlaps Pₘ (stems)', role: 'primary', kind: 'line', width: 1, points: s.stems }];
      if (s.lorentzian) out.push({ id: 'lorentzian', label: s.clipped ? 'Lorentzian (clipped)' : 'Lorentzian (dashed)', role: 'reference', kind: 'line', width: 2, dash: DASHED, points: s.lorentzian });
      if (s.edges.length) out.push({ id: 'band-edges', label: 'band edge ±W/2 (long dashes)', role: 'bound', kind: 'line', width: 1, dash: LONG_DASHES, points: s.edges });
      return out;
    }
    function survivalSeries(r) {
      const s = r.plots.survival;
      const out = [{ id: 'exact', label: 'exact P(t) (solid)', role: 'primary', kind: 'line', width: 2, points: s.exact }];
      if (s.exponential) out.push({ id: 'exponential', label: 'e^(−κt) (dashed)', role: 'reference', kind: 'line', width: 2, dash: DASHED, points: s.exponential });
      out.push({ id: 'quadratic', label: '1 − G²t² (long dashes)', role: 'bound', kind: 'line', width: 1.5, dash: LONG_DASHES, points: s.quadratic });
      return out;
    }

    let destroyed = false, last = null;
    function draw() {
      if (destroyed) return;
      // The previous result lends its roots, and its trajectory when the time window is unchanged
      const r = model.compute(ctx.state.all(), last);
      last = r;
      if (r.definition.tex !== definitionTex) {
        definitionTitle.textContent = r.definition.title;
        definitionEquation.innerHTML = ctx.tex(r.definition.tex, { display: true });
        definitionTex = r.definition.tex;
      }
      panel('spectrum', spectrumOptions(r)).update(spectrumSeries(r), r.plots.spectrum.annotations);
      const fullChart = panel('full', fullOptions(r));
      fullChart.update(fullSeries(r), r.plots.fullSpectrum.annotations);
      const figure = fullChart.svg && fullChart.svg.parentNode, legend = figure && figure.querySelector ? figure.querySelector('.plot-legend') : null;
      const swatch = legend && legend.firstElementChild && legend.firstElementChild.firstElementChild;
      if (swatch && swatch.style) Object.assign(swatch.style, SHADE_SWATCH);
      panel('survival', survivalOptions(r)).update(survivalSeries(r), r.plots.survival.annotations);
      ctx.readouts(layout.readouts, r.readoutItems);
      ctx.notes(layout.notes, r.note);
    }

    const unsubscribe = ctx.state.onChange(draw);
    draw();
    return {
      destroy() {
        destroyed = true;
        unsubscribe();
        for (const name of Object.keys(panels)) if (panels[name]) panels[name].chart.destroy();
        last = null;
      },
      // For the checks: the current plots and the equation display
      plots: () => ({ spectrum: panels.spectrum && panels.spectrum.chart, full: panels.full && panels.full.chart, survival: panels.survival && panels.survival.chart }),
      slots,
      definition: { section: definition, title: definitionTitle, equation: definitionEquation }
    };
  });
})();

}).call(window);
