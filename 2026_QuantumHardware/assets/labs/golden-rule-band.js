/* golden-rule-band: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['golden-rule-band'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // Module 11's lab: one state |i> coupled
  // with the same real matrix element V to N final states |k> spaced evenly by dw = W/N across a
  // band of width W centered on w_i (equation 11.20), N odd so that the middle state sits at w_i.
  // In the frame turning at w_i (the band panel, step 2): i c_i' = v sum_k c_k and
  // i c_k' = x_k c_k + v c_i, with v = V/hbar and x_k = w_k - w_i = (k - (N - 1)/2) dw.
  // Exact solution (equation 11.21): the N + 1 roots lambda_m of lambda = v^2 sum_k 1/(lambda - x_k),
  // the weights w_m = [1 + v^2 sum_k (lambda_m - x_k)^-2]^-1, and
  //   c_i(t) = sum_m w_m e^{-i lambda_m t},   c_k(t) = v sum_m w_m e^{-i lambda_m t}/(lambda_m - x_k).
  // First order (equation 11.18 with |V_fi| = V): P1(t) = sum_k 4 v^2 sin^2(x_k t/2)/x_k^2, whose
  // middle term is (v t)^2. Golden rule (equation 11.19): Gamma = 2 pi v^2 rho, rho = N/W.
  // Rates are in 1/tau and times in tau, one arbitrary unit. Pure arithmetic: no DOM, no storage,
  // no randomness.

  const PI = Math.PI;
  const TWO_PI = 2 * PI;
  const MINUS = '−';
  const IDS = Object.freeze(['v', 'w', 'n', 't']);
  const RANGES = Object.freeze({
    v: Object.freeze([0.005, 0.5]), w: Object.freeze([1, 16]), n: Object.freeze([1, 401]), t: Object.freeze([0.5, 20])
  });
  const DEFAULTS = Object.freeze({ v: 0.03, w: 8, n: 201, t: 2 });

  // Fixed frames and sampling (card display conventions and method)
  const TIME_AXIS = Object.freeze([0, 20]);
  const P_AXIS = Object.freeze([0, 1.05]);
  const FREQ_AXIS = Object.freeze([-9, 9]);
  const DIST_AXIS = Object.freeze([0, 1.05]);
  const TIME_POINTS = 1001;
  const WINDOW_POINTS = 721;

  // Thresholds of the notes
  const DEPLETION = 0.3;      // Gamma T <= 0.3: weakly depleted; above it, note (f)
  const RATE_MIN_STATES = 11; // the rate sentence needs at least 11 states inside the first zeros
  const RATE_LOBES = 3;       // ... and a band at least three central lobes (4 pi / T) wide
  const AGREE = 0.0005;       // |P1 - P| below this prints as agreement to three decimals

  const NOTES = Object.freeze({
    a: 'One final state at the same frequency: the exact probability is the Rabi oscillation $\\sin^2(Vt/\\hbar)$, and first order is $(Vt/\\hbar)^2$, right only while it is small. The band width plays no part, and no rate exists.',
    b: 'The duration is shorter than $2\\pi/W$: the window\'s central lobe, $4\\pi/T$ wide, is more than twice the band\'s width, and all {N} final states lie inside its first zeros.',
    c: 'The duration lies between $2\\pi/W$ and the recurrence time $2\\pi/\\delta\\omega$, the rephasing time of the free bath.',
    'c-outside': 'The window\'s first zeros $\\pm2\\pi/T$ lie outside the band edges $\\pm W/2$, and all {N} final states lie inside them.',
    'c-inside': 'The window\'s first zeros $\\pm2\\pi/T$ lie within the band, and {n_in} of the {N} final states lie inside them.',
    'c-rate': 'The state is still weakly depleted, the window holds many final states, and the band is at least three times as wide as the window\'s central lobe: the first-order sum grows at close to the constant rate $\\Gamma$.',
    d: 'The duration is past the recurrence time $2\\pi/\\delta\\omega$, the rephasing time of the free bath, at which every phase $e^{-i(\\omega_k-\\omega_i)t}$ returns to 1: the off-resonant part of the first-order sum repeats with this period, and only the final state at $\\omega_i$ lies inside the first zeros $\\pm2\\pi/T$.',
    e: '$\\Gamma$ exceeds $W/2\\pi$, so the condition $\\Gamma\\ll W/2\\pi$ for a constant rate fails; neither the line nor the exponential is expected to describe the exact curve.',
    f: 'The golden-rule estimate $\\Gamma T$ exceeds 0.3. At this duration the first-order sum {ending}.'
  });
  const F_ENDINGS = Object.freeze({
    above: 'exceeds the exact probability by {d}',
    below: 'falls below the exact probability by {d}',
    agree: 'agrees with the exact probability to three decimals'
  });

  const READOUT_IDS = Object.freeze(['rate', 'density', 'recurrence', 'resolve', 'p-exact', 'p-first', 'p-golden']);
  const READOUT_LABELS = Object.freeze({
    rate: 'Golden-rule rate $\\Gamma$',
    density: 'Density of final states $\\rho$',
    recurrence: 'Recurrence time $2\\pi/\\delta\\omega$',
    resolve: 'Time $2\\pi/W$',
    'p-exact': 'Exact $P(T)$',
    'p-first': 'First-order $P(T)$',
    'p-golden': 'Golden-rule $\\Gamma T$'
  });
  const READOUT_UNITS = Object.freeze({ rate: '\\tau^{-1}', density: '\\tau', recurrence: '\\tau', resolve: '\\tau' });
  const NOT_APPLICABLE = 'n/a';

  // ---------------------------------------------------------------------------
  // Parameters
  // ---------------------------------------------------------------------------

  function parameters(params) {
    if (params === null || typeof params !== 'object') throw new TypeError('parameters must be an object');
    for (const key of Object.keys(params)) if (!IDS.includes(key)) throw new RangeError(`Unknown parameter ${key}`);
    const p = { ...DEFAULTS };
    for (const id of IDS) {
      if (params[id] === undefined) continue;
      const value = params[id];
      if (typeof value !== 'number' || !Number.isFinite(value)) throw new TypeError(`${id} must be a finite number`);
      const [lo, hi] = RANGES[id];
      p[id] = Math.min(hi, Math.max(lo, value));
    }
    // N is odd: the nearest odd integer, so that one final state sits at w_i
    p.n = Math.min(RANGES.n[1], Math.max(RANGES.n[0], 2 * Math.round((p.n - 1) / 2) + 1));
    return p;
  }

  // ---------------------------------------------------------------------------
  // The band and the exact solution
  // ---------------------------------------------------------------------------

  // x_k = (k - c) h with c = (N - 1)/2 and h = W/N; a difference x_j - x_k is the exact (j - k) h
  function grid(N, W) {
    if (!Number.isInteger(N) || N < 1 || N % 2 !== 1) throw new RangeError('N must be an odd positive integer');
    if (!(W > 0)) throw new RangeError('W must be positive');
    const h = W / N, c = (N - 1) / 2, x = new Float64Array(N);
    for (let k = 0; k < N; k++) x[k] = (k - c) * h;
    return { N, W, h, c, x };
  }

  // The secular function about pole j at offset d (lambda = x_j + d):
  //   f(d) = phi(d) - v^2/d,   phi(d) = x_j + d - v^2 sum_{k != j} 1/(d + (j - k) h),
  // with phi'(d) = 1 + v^2 sum_{k != j} (d + (j - k) h)^-2. phi is smooth on the half gap next to
  // pole j; the pole term v^2/d is kept exact.
  function smoothPart(g, v2, j, d) {
    const N = g.N, h = g.h;
    let s = 0, s2 = 0;
    for (let k = 0; k < N; k++) {
      if (k === j) continue;
      const r = 1 / (d + (j - k) * h);
      s += r; s2 += r * r;
    }
    return { phi: g.x[j] + d - v2 * s, dphi: 1 + v2 * s2 };
  }

  // One root as an offset d from pole j, side +1 (d > 0) or -1 (d < 0), inside the bracket
  // (lo, hi) on which f increases from negative to positive. Each step replaces phi by its
  // tangent at the current offset and solves phi(d_n) + phi'(d_n)(d - d_n) = v^2/d exactly (the
  // root of the quadratic on the bracket's side, in a form without cancellation); a step that
  // leaves the bracket is replaced by bisection.
  function rootNearPole(g, v2, j, side, lo, hi, start) {
    let d = start, iterations = 0;
    for (; iterations < 200; iterations++) {
      const { phi, dphi } = smoothPart(g, v2, j, d);
      const f = phi - v2 / d;
      if (f === 0) break;
      if (f < 0) lo = d; else hi = d;
      const B = phi - dphi * d, D = Math.sqrt(B * B + 4 * dphi * v2);
      let next = side > 0
        ? (B >= 0 ? 2 * v2 / (B + D) : (D - B) / (2 * dphi))
        : (B <= 0 ? 2 * v2 / (B - D) : (-B - D) / (2 * dphi));
      // converged: the step is at the level of rounding (the current offset is itself a bracket end)
      if (Math.abs(next - d) <= 4e-16 * Math.abs(d)) break;
      if (!(next > lo && next < hi)) next = 0.5 * (lo + hi);
      d = next;
      if (hi - lo <= 4e-16 * Math.max(Math.abs(lo), Math.abs(hi))) break;
    }
    const { dphi } = smoothPart(g, v2, j, d);
    const weight = 1 / (dphi + v2 / (d * d));
    return { pole: j, offset: d, lambda: g.x[j] + d, weight, iterations: iterations + 1 };
  }

  // The N + 1 roots in increasing order: one below the lowest band frequency, one in each gap
  // between neighboring band frequencies (offset from the nearer pole, chosen by the sign of f
  // at the middle of the gap), and one above the highest band frequency.
  function solve(N, W, v) {
    if (!(v > 0) || !Number.isFinite(v)) throw new RangeError('v must be positive');
    const g = grid(N, W), v2 = v * v, h = g.h;
    // Beyond the outermost band frequency f > 0 once d > sqrt(N) v, since x_{N-1} >= 0
    const far = 2 * Math.sqrt(N) * v;
    const found = [rootNearPole(g, v2, 0, -1, -far, 0, -far)];
    for (let k = 0; k + 1 < N; k++) {
      const { phi } = smoothPart(g, v2, k, h / 2);
      const fMid = phi - v2 / (h / 2);
      found.push(fMid > 0 ? rootNearPole(g, v2, k, 1, 0, h / 2, h / 2) : rootNearPole(g, v2, k + 1, -1, -h / 2, 0, -h / 2));
    }
    found.push(rootNearPole(g, v2, N - 1, 1, 0, far, far));
    const M = found.length;
    const lambda = new Float64Array(M), weight = new Float64Array(M), offset = new Float64Array(M), pole = new Int32Array(M);
    let iterations = 0;
    found.forEach((r, m) => { lambda[m] = r.lambda; weight[m] = r.weight; offset[m] = r.offset; pole[m] = r.pole; iterations += r.iterations; });
    return { N, W, v, grid: g, lambda, weight, offset, pole, iterations };
  }

  // c_i(t) = sum_m w_m e^{-i lambda_m t}
  function survivalAmplitude(sol, t) {
    let re = 0, im = 0;
    for (let m = 0; m < sol.lambda.length; m++) {
      const a = sol.lambda[m] * t;
      re += sol.weight[m] * Math.cos(a);
      im -= sol.weight[m] * Math.sin(a);
    }
    return [re, im];
  }

  // Every amplitude at time t: c_i and c_k = v sum_m w_m e^{-i lambda_m t}/(lambda_m - x_k), with
  // lambda_m - x_k = d_m + (j_m - k) h written from the root's offset to keep its digits
  function amplitudes(sol, t) {
    const M = sol.lambda.length, N = sol.N, h = sol.grid.h, v = sol.v;
    const cr = new Float64Array(M), ci = new Float64Array(M);
    let sr = 0, si = 0;
    for (let m = 0; m < M; m++) {
      const a = sol.lambda[m] * t, w = sol.weight[m];
      cr[m] = w * Math.cos(a); ci[m] = -w * Math.sin(a);
      sr += cr[m]; si += ci[m];
    }
    const ck = new Array(N);
    for (let k = 0; k < N; k++) {
      let re = 0, im = 0;
      for (let m = 0; m < M; m++) {
        const r = 1 / (sol.offset[m] + (sol.pole[m] - k) * h);
        re += cr[m] * r; im += ci[m] * r;
      }
      ck[k] = [v * re, v * im];
    }
    return { ci: [sr, si], ck };
  }

  function exactProbability(sol, t) {
    const [re, im] = survivalAmplitude(sol, t);
    return 1 - (re * re + im * im);
  }

  // First order (equation 11.18): the middle state's (v t)^2 and the sum R(t) over the others
  function firstOrderParts(g, v, t) {
    let rest = 0, middle = 0;
    for (let k = 0; k < g.N; k++) {
      const x = g.x[k];
      if (x === 0) { middle = v * v * t * t; continue; }
      const s = Math.sin(x * t / 2) / x;
      rest += 4 * v * v * s * s;
    }
    return { middle, rest, total: middle + rest };
  }
  function firstOrder(N, W, v, t) { return firstOrderParts(grid(N, W), v, t).total; }

  // The first-order window of one final state over its value (V T/hbar)^2 at x = 0
  function windowShape(x, T) {
    const u = x * T / 2;
    if (u === 0) return 1;
    const s = Math.sin(u) / u;
    return s * s;
  }

  function scales(N, W, v) {
    const rho = N / W;
    return { rho, gamma: TWO_PI * v * v * rho, recurrence: TWO_PI * rho, resolve: TWO_PI / W, spacing: W / N };
  }

  // #{k : |x_k| < 2 pi/T}, counted from the integer offsets |j| = |k - c| with x = j h
  function statesInside(N, W, T) {
    const h = W / N, z = TWO_PI / T, M = (N - 1) / 2;
    let J = Math.min(M, Math.max(0, Math.ceil(z / h) - 1));
    while (J > 0 && J * h >= z) J--;
    while (J < M && (J + 1) * h < z) J++;
    return 2 * J + 1;
  }

  // ---------------------------------------------------------------------------
  // Notes: each true of the displayed state
  // ---------------------------------------------------------------------------

  // The note keys from N, W, v and T alone; (f) also needs the live difference P1 - P
  function noteKeys(N, W, v, T) {
    if (N === 1) return ['a'];
    const { gamma, recurrence, resolve } = scales(N, W, v);
    const e = gamma > W / TWO_PI;
    const keys = [];
    if (T < resolve) keys.push('b');
    else if (T < recurrence) {
      keys.push('c', T < 2 * resolve ? 'c-outside' : 'c-inside');
      if (gamma * T <= DEPLETION && !e && statesInside(N, W, T) >= RATE_MIN_STATES && T >= 2 * RATE_LOBES * resolve) keys.push('c-rate');
    } else keys.push('d');
    if (e) keys.push('e');
    if (gamma * T > DEPLETION && T < recurrence && !e) keys.push('f');
    return keys;
  }

  // Fixed decimals; negatives with U+2212; a value that rounds to zero prints without a sign
  function formatFixed(value, digits = 3) {
    if (typeof value === 'string') return value;
    if (!Number.isFinite(value)) return '—';
    const s = Math.abs(value).toFixed(digits);
    if (Number(s) === 0) return s;
    return value < 0 ? MINUS + s : s;
  }

  function fEnding(difference) {
    if (Math.abs(difference) < AGREE) return F_ENDINGS.agree;
    return (difference > 0 ? F_ENDINGS.above : F_ENDINGS.below).replace('{d}', formatFixed(Math.abs(difference)));
  }

  function noteText(keys, live) {
    return keys.map(key => {
      let s = NOTES[key];
      if (key === 'f') s = s.replace('{ending}', fEnding(live.difference));
      return s.replace('{n_in}', String(live.inside)).replace('{N}', String(live.N));
    }).join(' ');
  }

  // ---------------------------------------------------------------------------
  // The equation display (the stateDefinition pattern of Modules 9 and 10, through ctx.tex)
  // ---------------------------------------------------------------------------

  // A control value on its grid, without trailing zeros (TeX: no negative value can occur)
  function texValue(x) { return String(Number(x.toFixed(3))); }
  function definition(p) {
    const N = p.n, v = texValue(p.v);
    const title = 'The Hamiltonian with the current values';
    if (N === 1) {
      return {
        title,
        tex: `\\begin{gathered}\\frac{\\hat H}{\\hbar}=\\omega_i|i\\rangle\\langle i|+\\omega_0|0\\rangle\\langle0|+(${v}\\,\\tau^{-1})(|0\\rangle\\langle i|+|i\\rangle\\langle0|)\\\\` +
          '\\omega_0=\\omega_i,\\qquad|\\psi(0)\\rangle=|i\\rangle\\end{gathered}'
      };
    }
    const c = (N - 1) / 2, spacing = (p.w / N).toPrecision(4);
    const range = N === 3 ? 'k=0,1,2' : `k=0,\\dots,${N - 1}`;
    return {
      title,
      tex: `\\begin{gathered}\\frac{\\hat H}{\\hbar}=\\omega_i|i\\rangle\\langle i|+\\sum_k\\omega_k|k\\rangle\\langle k|+(${v}\\,\\tau^{-1})\\sum_k(|k\\rangle\\langle i|+|i\\rangle\\langle k|)\\\\` +
        `\\omega_k-\\omega_i=(k-${c})\\times${spacing}\\,\\tau^{-1},\\quad ${range},\\qquad|\\psi(0)\\rangle=|i\\rangle\\end{gathered}`
    };
  }

  // ---------------------------------------------------------------------------
  // Plot data
  // ---------------------------------------------------------------------------

  const TIMES = Object.freeze(Array.from({ length: TIME_POINTS }, (_, n) => TIME_AXIS[0] + (TIME_AXIS[1] - TIME_AXIS[0]) * n / (TIME_POINTS - 1)));
  const FREQUENCIES = Object.freeze(Array.from({ length: WINDOW_POINTS }, (_, n) => FREQ_AXIS[0] + (FREQ_AXIS[1] - FREQ_AXIS[0]) * n / (WINDOW_POINTS - 1)));

  // A curve cut at the top of the frame: the crossing of y = top is interpolated, the part above
  // it is left out (a non-finite point breaks the line), and the curve resumes where it returns
  function cutAtTop(points, top) {
    const out = [];
    for (let n = 0; n < points.length; n++) {
      const [x, y] = points[n];
      const inside = y <= top;
      if (n > 0) {
        const [x0, y0] = points[n - 1];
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

  // The curves of the time panel, which depend on N, W and v only
  function timeCurves(sol, g, gamma) {
    const exact = new Array(TIME_POINTS), first = new Array(TIME_POINTS);
    const M = sol.lambda.length;
    for (let n = 0; n < TIME_POINTS; n++) {
      const t = TIMES[n];
      let re = 0, im = 0;
      for (let m = 0; m < M; m++) {
        const a = sol.lambda[m] * t;
        re += sol.weight[m] * Math.cos(a);
        im -= sol.weight[m] * Math.sin(a);
      }
      exact[n] = [t, 1 - (re * re + im * im)];
      first[n] = [t, firstOrderParts(g, sol.v, t).total];
    }
    const top = P_AXIS[1];
    const curves = { exact, first: cutAtTop(first, top), golden: null, exponential: null };
    if (g.N > 1) {
      const end = Math.min(TIME_AXIS[1], top / gamma);
      curves.golden = [[0, 0], [end, gamma * end]];
      curves.exponential = TIMES.map(t => [t, 1 - Math.exp(-gamma * t)]);
    }
    return curves;
  }

  function marks(at, inside) {
    const top = DIST_AXIS[1], out = [];
    for (const x of at) {
      if (!inside(x)) continue;
      if (out.length) out.push([NaN, NaN]);
      out.push([x, 0], [x, top]);
    }
    return out;
  }

  // The distribution panel at the duration T
  function distribution(sol, g, T) {
    const scale = (sol.v * T) ** 2, amps = amplitudes(sol, T);
    const exact = new Array(g.N);
    for (let k = 0; k < g.N; k++) {
      const [re, im] = amps.ck[k];
      exact[k] = [g.x[k], (re * re + im * im) / scale];
    }
    const window = FREQUENCIES.map(x => [x, windowShape(x, T)]);
    const z = TWO_PI / T;
    const zeros = marks([-z, z], x => x >= FREQ_AXIS[0] && x <= FREQ_AXIS[1]);
    const edges = g.N > 1 ? marks([-g.W / 2, g.W / 2], x => x >= FREQ_AXIS[0] && x <= FREQ_AXIS[1]) : [];
    return { exact, window, zeros, edges, amplitudes: amps };
  }

  // ---------------------------------------------------------------------------
  // One update. A previous result with the same N, W and v lends its roots and its time curves,
  // so that a change of T alone costs only the distribution and the readouts.
  // ---------------------------------------------------------------------------

  function compute(params = {}, previous = null) {
    const p = parameters(params);
    const N = p.n, W = p.w, v = p.v, T = p.t;
    const key = `${N}|${W}|${v}`;
    const sc = scales(N, W, v);
    let sol, g, curves;
    if (previous && previous.key === key && previous.solution && previous.curves) {
      sol = previous.solution; g = sol.grid; curves = previous.curves;
    } else {
      sol = solve(N, W, v); g = sol.grid;
      curves = timeCurves(sol, g, sc.gamma);
    }
    const pExact = exactProbability(sol, T);
    const firstParts = firstOrderParts(g, v, T);
    const pFirst = firstParts.total;
    const dist = distribution(sol, g, T);
    const inside = statesInside(N, W, T);
    const values = {
      rate: N > 1 ? sc.gamma : NOT_APPLICABLE,
      density: N > 1 ? sc.rho : NOT_APPLICABLE,
      recurrence: N > 1 ? sc.recurrence : NOT_APPLICABLE,
      resolve: N > 1 ? sc.resolve : NOT_APPLICABLE,
      'p-exact': pExact,
      'p-first': pFirst,
      'p-golden': N > 1 ? sc.gamma * T : NOT_APPLICABLE
    };
    const readouts = READOUT_IDS.map(id => {
      const item = { id, label: READOUT_LABELS[id], value: formatFixed(values[id], 3) };
      if (READOUT_UNITS[id] && typeof values[id] === 'number') item.units_tex = READOUT_UNITS[id];
      return item;
    });
    const keys = noteKeys(N, W, v, T);
    const live = { N, inside, difference: pFirst - pExact };
    return {
      params: p, key, solution: sol, curves,
      scales: sc, values, readouts,
      notes: keys, live, note: noteText(keys, live),
      definition: definition(p),
      plots: {
        time: {
          exact: curves.exact, first: curves.first, golden: curves.golden, exponential: curves.exponential,
          duration: [[T, 0], [T, P_AXIS[1]]],
          // the two time scales of the band, as thin marks when inside the frame: the time 2 pi/W
          // after which the window resolves the band, and the rephasing time 2 pi/delta omega
          memory: N > 1 && sc.resolve <= TIME_AXIS[1] ? [[sc.resolve, 0], [sc.resolve, P_AXIS[1]]] : null,
          rephasing: N > 1 && sc.recurrence <= TIME_AXIS[1] ? [[sc.recurrence, 0], [sc.recurrence, P_AXIS[1]]] : null
        },
        distribution: { exact: dist.exact, window: dist.window, zeros: dist.zeros, edges: dist.edges }
      },
      amplitudes: dist.amplitudes,
      firstParts
    };
  }

  return {
    PI, IDS, RANGES, DEFAULTS, TIME_AXIS, P_AXIS, FREQ_AXIS, DIST_AXIS, TIME_POINTS, WINDOW_POINTS, TIMES, FREQUENCIES,
    DEPLETION, RATE_MIN_STATES, RATE_LOBES, AGREE, NOTES, F_ENDINGS, READOUT_IDS, READOUT_LABELS, READOUT_UNITS, NOT_APPLICABLE,
    parameters, grid, smoothPart, rootNearPole, solve, survivalAmplitude, amplitudes, exactProbability,
    firstOrderParts, firstOrder, windowShape, scales, statesInside, noteKeys, formatFixed, fEnding, noteText,
    texValue, definition, cutAtTop, timeCurves, distribution, compute
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // Roles and line styles, the same as in Module 11's figures:
  // the exact result plot-primary, solid; first order plot-secondary, dashed 6 4; the golden-rule
  // line plot-bound, long dashes 12 5, 1.5 px; the exponential plot-reference, round dots (dash
  // 0 5, round caps, 3 px) drawn after the exact curve, so on top of it, as in the figure
  // m11-first-order-limits (b); the duration mark
  // plot-accent, solid, 1 px; the time 2pi/W plot-tertiary, dotted 2 3, 1.5 px, and the rephasing
  // time 2pi/delta omega plot-tertiary, dash-dot 8 3 2 3, 1.5 px, each only inside the frame; the first zeros plot-accent, dotted 2 3, 1 px; the band edges
  // plot-bound, long dashes 12 5, 1 px. Every mark is a line series with one legend entry (no
  // vline annotation), drawn inside the plot's clip region. Both frames are fixed: the plots are
  // made once with explicit domains and only updated.
  const DASHED = '6 4';
  const LONG_DASHES = '12 5';
  const DOTTED = '2 3';
  const ROUND_DOTS = '0 5';
  const DASH_DOT = '8 3 2 3';
  const TIME_TITLE = 'Probability of leaving |i⟩';
  const DIST_TITLE = 'Final states at the duration T';

  StudyLab.register('golden-rule-band', function mount(root, ctx) {
    const model = ctx.model;
    const doc = root.ownerDocument || document;
    const make = (tag, parent, className) => {
      const e = doc.createElement(tag);
      if (className) e.className = className;
      if (parent) parent.appendChild(e);
      return e;
    };

    // The equation display stays at the top of the interactive area (the labs of Modules 9 and 10)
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

    const timePlot = ctx.plot(layout.plots, {
      title: TIME_TITLE,
      x: { label: 't (τ)', domain: model.TIME_AXIS.slice() },
      y: { label: 'P', domain: model.P_AXIS.slice() },
      legend: true
    });
    if (timePlot.svg && timePlot.svg.setAttribute) timePlot.svg.setAttribute('data-output', 'time-panel');
    const distPlot = ctx.plot(layout.plots, {
      title: DIST_TITLE,
      x: { label: 'ωₖ − ωᵢ (τ⁻¹)', domain: model.FREQ_AXIS.slice() },
      y: { label: 'pₖ(T)/(VT/ℏ)²', domain: model.DIST_AXIS.slice() },
      legend: true
    });
    if (distPlot.svg && distPlot.svg.setAttribute) distPlot.svg.setAttribute('data-output', 'distribution-panel');
    // The SDK writes only stroke, width and dash on a series group and rewrites the SVG on every
    // update and resize, so a rule scoped to this lab gives the exponential its round caps; without
    // them the zero-length dashes of '0 5' would not show
    const roundCaps = make('style', root);
    roundCaps.textContent = `${ctx.id ? `[id="${String(ctx.id).replace(/["\\]/g, '\\$&')}"] ` : ''}svg[data-output="time-panel"] g[data-series="exponential"]{stroke-linecap:round}`;

    function timeSeries(r) {
      const d = r.plots.time, out = [
        { id: 'exact', label: 'exact (solid)', role: 'primary', kind: 'line', width: 2, points: d.exact },
        { id: 'first-order', label: 'first order (dashed)', role: 'secondary', kind: 'line', width: 2, dash: DASHED, points: d.first }
      ];
      // For one final state no rate exists: neither the line nor the exponential is drawn
      if (d.golden) out.push({ id: 'golden-rule', label: 'golden rule Γt (long dashes)', role: 'bound', kind: 'line', width: 1.5, dash: LONG_DASHES, points: d.golden });
      if (d.exponential) out.push({ id: 'exponential', label: '1 − e^(−Γt) (round dots)', role: 'reference', kind: 'line', width: 3, dash: ROUND_DOTS, points: d.exponential });
      if (d.memory) out.push({ id: 'memory-time', label: 'time 2π/W (dotted)', role: 'tertiary', kind: 'line', width: 1.5, dash: DOTTED, points: d.memory });
      if (d.rephasing) out.push({ id: 'rephasing-time', label: 'rephasing 2π/δω (dash-dot)', role: 'tertiary', kind: 'line', width: 1.5, dash: DASH_DOT, points: d.rephasing });
      out.push({ id: 'duration', label: 'duration T (solid)', role: 'accent', kind: 'line', width: 1, points: d.duration });
      return out;
    }
    function distributionSeries(r) {
      const d = r.plots.distribution, few = r.params.n <= 101;
      // a scatter circle has radius width + 1: 2.5 px up to 101 states, 1.8 px above
      const out = [
        { id: 'exact', label: 'exact (points)', role: 'primary', kind: 'scatter', width: few ? 1.5 : 0.8, points: d.exact },
        { id: 'first-order', label: 'first order (dashed)', role: 'secondary', kind: 'line', width: 2, dash: DASHED, points: d.window }
      ];
      if (d.zeros.length) out.push({ id: 'first-zeros', label: 'first zeros ±2π/T (dotted)', role: 'accent', kind: 'line', width: 1, dash: DOTTED, points: d.zeros });
      if (d.edges.length) out.push({ id: 'band-edges', label: 'band edges (long dashes)', role: 'bound', kind: 'line', width: 1, dash: LONG_DASHES, points: d.edges });
      return out;
    }

    let destroyed = false, last = null;
    function draw() {
      if (destroyed) return;
      // The previous result lends its roots and time curves when only the duration changed
      const r = model.compute(ctx.state.all(), last);
      last = r;
      if (r.definition.tex !== definitionTex) {
        definitionTitle.textContent = r.definition.title;
        definitionEquation.innerHTML = ctx.tex(r.definition.tex, { display: true });
        definitionTex = r.definition.tex;
      }
      timePlot.update(timeSeries(r));
      distPlot.update(distributionSeries(r));
      ctx.readouts(layout.readouts, r.readouts);
      ctx.notes(layout.notes, r.note);
    }

    const unsubscribe = ctx.state.onChange(draw);
    draw();
    return {
      destroy() {
        destroyed = true;
        unsubscribe();
        roundCaps.remove();
        last = null;
      },
      // For the checks: the plots and the equation display
      plots: { time: timePlot, distribution: distPlot },
      definition: { section: definition, title: definitionTitle, equation: definitionEquation }
    };
  });
})();

}).call(window);
