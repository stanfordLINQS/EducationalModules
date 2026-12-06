/* quadrature-wavefunctions: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['quadrature-wavefunctions'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // Wavefunctions in the quadrature basis (m8, plan section 7 as amended by sections 13 and 14).
  // The text's quadratures: X = (a + a^dag)/2, Y = (a - a^dag)/2i, X_theta = Re[a e^{-i theta}].
  // A state is a vector of number-state coefficients c_n, n = 0..12 (the cutoff), normalized.
  //   The text's psi_n (eq-m8-03 and the recursion after it):
  //     psi_n(x) = (2/pi)^{1/4} (n!)^{-1/2} f_n(x) e^{-x^2},  f_0 = 1,  f_n = 2x f_{n-1} - (1/2) f_{n-1}',
  //     with f_n built as integer coefficient arrays and evaluated by Horner's rule.
  //   Equation 8.4 (eq-m8-add-rotated-wavefunction): psi_theta(x) = sum_n c_n e^{-i n theta} psi_n(x).
  //   Equation 8.5 (eq-m8-add-quadrature-moments), from the coefficients (exact for the truncated state):
  //     <a> = sum sqrt(n) c_{n-1}^* c_n,  <a^2> = sum sqrt(n(n-1)) c_{n-2}^* c_n,  <a^dag a> = sum n |c_n|^2,
  //     <X_theta> = Re[<a> e^{-i theta}],
  //     Var(X_theta) = (1/4)(1 + 2<a^dag a> + 2 Re[<a^2> e^{-2i theta}]) - <X_theta>^2.
  //   Equation 8.1 (eq-m8-chharmonic-ytranslates): the distribution of X for e^{iwY}|psi> is
  //     |psi_{theta=0}(x + w/2)|^2, evaluated at shifted points (no interpolation).
  // States: number c_n = delta_nk; coherent c_n = e^{-|alpha|^2/2} alpha^n / sqrt(n!); even cat
  // N(|alpha> + |-alpha>), N = [2(1 + e^{-2|alpha|^2})]^{-1/2}, c_n = 2 N e^{-|alpha|^2/2} alpha^n / sqrt(n!)
  // for even n and 0 for odd n; two-term (|n> + e^{i phi}|m>)/sqrt 2 with m != n (m = n is refused:
  // (1 + e^{i phi})|n>/sqrt 2 is not generally normalized). Coherent and cat coefficients are truncated at
  // n = 12 and renormalized; the dropped weight is computed from the tail of the exact series.
  // Zeros (plan section 7): the sign changes of Re[e^{-i chi} psi_theta] on 1601 points of [-4, 4],
  // chi = (1/2) arg sum_n d_n^2 (d_n = c_n e^{-i n theta}), which maximizes int (Re[e^{-i chi} psi])^2,
  // located by bisection on the polynomial e^{x^2} psi_theta / (2/pi)^{1/4}, and kept where
  // |psi_theta| < 1e-8 max|psi_theta| and where |psi_theta|^2 reaches 1e-3 of its maximum within
  // 0.5 of the zero. Pure functions only: no DOM, no storage, no randomness.

  const TWO_PI = 2 * Math.PI;
  const NMAX = 12, LEVELS = NMAX + 1;
  const C0 = Math.pow(2 / Math.PI, 0.25);          // (2/pi)^{1/4}
  // Fixed frames (Amir, 2026-11-14): nothing rescales while a control is dragged.
  const X_AXIS = Object.freeze([-4, 4]);            // the main window (section 13 item 5)
  const X_POINTS = 801;                             // step 0.01
  const T_AXIS = Object.freeze([-5.5, 5.5]);        // the small frame's own window (section 14 item 2)
  const T_POINTS = 1101;                            // step 0.01
  const ZERO_POINTS = 1601;                         // step 0.005 for the zero search
  // The density and probability axes extend slightly below 0 so that markers at 0 (counted
  // zeros, empty number states) are drawn whole inside the plot's clip region, as in m4's lab.
  const RE_IM_AXIS = Object.freeze([-1.3, 1.3]);
  const DENSITY_AXIS = Object.freeze([-0.04, 1.65]);
  const N_AXIS = Object.freeze([-0.5, 12.5]);
  const P_AXIS = Object.freeze([-0.02, 1.02]);
  const PLANE_AXIS = Object.freeze([-4, 4]);
  const PLANE_ANGLES = 72;
  const VACUUM_RADIUS = 0.5;
  // The distribution of X_theta drawn on its own axis in the amplitude plane: the point
  // x u + kappa |psi_theta(x)|^2 v, u = (cos theta, sin theta), v = (-sin theta, cos theta), with
  // kappa = 1 (one unit of length per unit of density; densities stay below 1.65). Its flat tails,
  // where the curve lies within DISTRIBUTION_FLOOR of the axis (a fraction of a pixel), are left
  // undrawn (NaN), so that the long-dashed axis stays visible outside the state's weight.
  const DISTRIBUTION_SCALE = 1;
  const DISTRIBUTION_FLOOR = 0.005;
  // The label 'state': its footprint in plane units at the narrowest plot rectangle (206 px):
  // 38 px of width (text plus the SDK's 5 px offset) and 18 px of height below its anchor.
  const LABEL_WIDTH = 1.5, LABEL_HEIGHT = 0.7;
  const ZERO_RESIDUAL = 1e-8;                       // |psi(x0)| / max|psi| below this
  const ZERO_LOBE = 1e-3;                           // |psi|^2 within ZERO_REACH reaches this fraction of its maximum
  const ZERO_REACH = 0.5;
  const DROPPED_NOTE = 1e-5;                        // note (a) above this dropped weight
  const COMPLEX_TOLERANCE = 1e-10;                  // psi_theta real up to a phase: |sum d^2| = sum |d|^2 to this
  const MINUS = '−';
  const STATES = Object.freeze(['number', 'coherent', 'two-term', 'cat']);
  const VIEWS = Object.freeze(['re-im', 'density']);
  const RANGES = Object.freeze({
    n: Object.freeze([0, NMAX]),
    'alpha-re': Object.freeze([-1.5, 1.5]),
    'alpha-im': Object.freeze([-1.5, 1.5]),
    n1: Object.freeze([0, NMAX]),
    n2: Object.freeze([0, NMAX]),
    phi: Object.freeze([0, TWO_PI]),
    theta: Object.freeze([0, TWO_PI]),
    w: Object.freeze([-3, 3])
  });
  const INTEGER_IDS = Object.freeze(['n', 'n1', 'n2']);
  const DEFAULTS = Object.freeze({
    state: 'coherent', n: 0, 'alpha-re': 1.5, 'alpha-im': 0, n1: 0, n2: 1, phi: 0,
    theta: 0, w: 0, view: 're-im', turning: false
  });
  const NOTES = Object.freeze({
    dropped: value => `The cutoff $n\\le12$ drops a fraction ${value} of this state's weight; the plots and readouts show the renormalized truncated state.`,
    bound: 'To the four decimals shown, the uncertainty product equals its lower bound $\\frac1{16}$.',
    complex: '$\\psi_\\theta$ is complex at this angle: a zero needs its real and imaginary parts to vanish together.',
    turning: 'The dashed lines mark $\\pm\\sqrt{\\langle\\hat a^\\dagger\\hat a\\rangle_\\psi+1/2}$, where a classical oscillator with the state\'s mean energy would turn around.',
    // The rule m != n (plan section 7): shown with ctx.warn when the view puts a control back.
    refused: '$m$ must differ from $n$: $(|n\\rangle+e^{i\\varphi}|n\\rangle)/\\sqrt2$ is not generally normalized, and it is the zero vector at $\\varphi=\\pi$. For $|n\\rangle$ alone, choose the number state.'
  });
  // The second number state that replaces a stored m = n: n + 1, or n - 1 for n = 12.
  const partner = n => (Math.round(n) < NMAX ? Math.round(n) + 1 : NMAX - 1);

  // ---------------------------------------------------------------------------
  // The text's psi_n: integer coefficients of f_n by f_n = 2x f_{n-1} - (1/2) f_{n-1}'
  // ---------------------------------------------------------------------------

  // Ascending powers: F[n][k] is the coefficient of x^k in f_n. Every coefficient of f_n is an
  // integer (f_n(x) = He_n(2x)), and k a_k is even for k >= 1, so the halving is exact.
  function hermiteF(nMax = NMAX) {
    const F = [[1]];
    for (let n = 1; n <= nMax; n++) {
      const prev = F[n - 1], next = new Array(n + 1).fill(0);
      for (let k = 0; k < prev.length; k++) next[k + 1] += 2 * prev[k];       // 2x f_{n-1}
      for (let k = 1; k < prev.length; k++) next[k - 1] -= (k * prev[k]) / 2;  // -(1/2) f_{n-1}'
      F.push(next);
    }
    return F;
  }
  const F = Object.freeze(hermiteF().map(c => Object.freeze(c)));
  const SQRT_FACTORIAL = Object.freeze(Array.from({ length: LEVELS }, (_, n) => {
    let f = 1;
    for (let k = 2; k <= n; k++) f *= k;
    return Math.sqrt(f);
  }));

  const horner = (coefficients, x) => {
    let s = 0;
    for (let k = coefficients.length - 1; k >= 0; k--) s = s * x + coefficients[k];
    return s;
  };
  // psi_n(x) = (2/pi)^{1/4} (n!)^{-1/2} f_n(x) e^{-x^2}
  function psiN(n, x) {
    if (!Number.isInteger(n) || n < 0 || n > NMAX) throw new RangeError('n must be a whole number from 0 to 12.');
    return C0 / SQRT_FACTORIAL[n] * horner(F[n], x) * Math.exp(-x * x);
  }

  // Equally spaced points with exact ends, an exact 0 in the middle and x_{N-1-k} = -x_k.
  function grid(axis, points) {
    const [a, b] = axis, m = points - 1, out = new Float64Array(points);
    for (let k = 0; k < points; k++) out[k] = (a * (m - k) + b * k) / m;
    return out;
  }
  function table(xs) {
    const t = [];
    for (let n = 0; n <= NMAX; n++) {
      const row = new Float64Array(xs.length);
      for (let k = 0; k < xs.length; k++) row[k] = psiN(n, xs[k]);
      t.push(row);
    }
    return t;
  }
  // Cached once: they do not depend on any control.
  const XS = grid(X_AXIS, X_POINTS);
  const TS = grid(T_AXIS, T_POINTS);
  const ZS = grid(X_AXIS, ZERO_POINTS);
  const PSI_MAIN = table(XS);
  const PSI_BEFORE = table(TS);

  // ---------------------------------------------------------------------------
  // Parameters
  // ---------------------------------------------------------------------------

  function parameters(params = {}) {
    if (params === null || typeof params !== 'object' || Array.isArray(params)) throw new TypeError('Parameters must be an object.');
    for (const id of Object.keys(params))
      if (!Object.prototype.hasOwnProperty.call(DEFAULTS, id)) throw new RangeError('Unknown parameter: ' + id);
    const p = Object.assign({}, DEFAULTS, params);
    const out = {};
    for (const id of Object.keys(RANGES)) {
      const v = p[id];
      if (typeof v !== 'number' || !Number.isFinite(v)) throw new TypeError(id + ' must be a finite number.');
      out[id] = Math.min(RANGES[id][1], Math.max(RANGES[id][0], v));
    }
    for (const id of INTEGER_IDS) out[id] = Math.round(out[id]);
    if (!STATES.includes(p.state)) throw new RangeError('state must be one of ' + STATES.join(', ') + '.');
    if (!VIEWS.includes(p.view)) throw new RangeError('view must be "re-im" or "density".');
    if (typeof p.turning !== 'boolean') throw new TypeError('turning must be a boolean.');
    out.state = p.state; out.view = p.view; out.turning = p.turning;
    return out;
  }

  // ---------------------------------------------------------------------------
  // The state's coefficients
  // ---------------------------------------------------------------------------

  // e^{-|alpha|^2} sum_{n > 12} |alpha|^{2n}/n!, the weight above the cutoff, summed directly.
  function coherentTail(r2) {
    let term = Math.exp(-r2), sum = 0;
    for (let n = 1; n <= 200; n++) {
      term *= r2 / n;
      if (n > NMAX) { sum += term; if (term < 1e-18 * sum) break; }
    }
    return sum;
  }
  // The even cat's weight above the cutoff: 4 N^2 e^{-|alpha|^2} sum_{even n > 12} |alpha|^{2n}/n!.
  function catTail(r2, norm2) {
    let term = Math.exp(-r2), sum = 0;
    for (let n = 1; n <= 200; n++) {
      term *= r2 / n;
      if (n > NMAX && n % 2 === 0) { sum += term; if (term < 1e-18 * sum) break; }
    }
    return 4 * norm2 * sum;
  }

  const stateKey = p => p.state === 'number' ? `number|${p.n}`
    : p.state === 'two-term' ? `two-term|${p.n1}|${p.n2}|${p.phi}`
    : `${p.state}|${p['alpha-re']}|${p['alpha-im']}`;

  // Coefficients c_n (real and imaginary parts), the weight the cutoff dropped, and the exact
  // normalization of the untruncated state. Returns null for the refused superposition m = n.
  function coefficients(p) {
    const re = new Float64Array(LEVELS), im = new Float64Array(LEVELS);
    let dropped = 0;
    if (p.state === 'number') {
      re[p.n] = 1;
    } else if (p.state === 'two-term') {
      if (p.n1 === p.n2) return null;
      re[p.n1] = Math.SQRT1_2;
      re[p.n2] = Math.SQRT1_2 * Math.cos(p.phi);
      im[p.n2] = Math.SQRT1_2 * Math.sin(p.phi);
    } else {
      const ar = p['alpha-re'], ai = p['alpha-im'], r2 = ar * ar + ai * ai;
      const cat = p.state === 'cat';
      const norm2 = cat ? 1 / (2 * (1 + Math.exp(-2 * r2))) : 1;   // N^2 of the even cat
      const scale = (cat ? 2 * Math.sqrt(norm2) : 1) * Math.exp(-r2 / 2);
      // alpha^n / sqrt(n!) by repeated multiplication
      let pr = 1, pi = 0;
      for (let n = 0; n <= NMAX; n++) {
        if (n > 0) { const t = pr * ar - pi * ai; pi = pr * ai + pi * ar; pr = t; }
        if (!cat || n % 2 === 0) { re[n] = scale * pr / SQRT_FACTORIAL[n]; im[n] = scale * pi / SQRT_FACTORIAL[n]; }
      }
      dropped = cat ? catTail(r2, norm2) : coherentTail(r2);
      let kept = 0;
      for (let n = 0; n <= NMAX; n++) kept += re[n] * re[n] + im[n] * im[n];
      const s = 1 / Math.sqrt(kept);
      for (let n = 0; n <= NMAX; n++) { re[n] *= s; im[n] *= s; }
    }
    return { re, im, dropped, key: stateKey(p) };
  }

  // <a>, <a^2> and <a^dag a> of the (truncated, normalized) state, exactly from its coefficients.
  function ladderMoments(c) {
    let ar = 0, ai = 0, a2r = 0, a2i = 0, nbar = 0, norm = 0;
    for (let n = 0; n <= NMAX; n++) {
      const w = c.re[n] * c.re[n] + c.im[n] * c.im[n];
      norm += w; nbar += n * w;
      if (n >= 1) {   // conj(c_{n-1}) c_n sqrt(n)
        const s = Math.sqrt(n);
        ar += s * (c.re[n - 1] * c.re[n] + c.im[n - 1] * c.im[n]);
        ai += s * (c.re[n - 1] * c.im[n] - c.im[n - 1] * c.re[n]);
      }
      if (n >= 2) {   // conj(c_{n-2}) c_n sqrt(n(n-1))
        const s = Math.sqrt(n * (n - 1));
        a2r += s * (c.re[n - 2] * c.re[n] + c.im[n - 2] * c.im[n]);
        a2i += s * (c.re[n - 2] * c.im[n] - c.im[n - 2] * c.re[n]);
      }
    }
    return { a: [ar, ai], a2: [a2r, a2i], nbar, norm };
  }

  // Equation 8.5 at the angle theta, and the uncertainty product with theta + pi/2.
  function quadratureMoments(m, theta) {
    const c = Math.cos(theta), s = Math.sin(theta), c2 = Math.cos(2 * theta), s2 = Math.sin(2 * theta);
    const [ar, ai] = m.a, [a2r, a2i] = m.a2;
    const mean = ar * c + ai * s;                    // Re[<a> e^{-i theta}]
    const meanPerp = ai * c - ar * s;                // Re[<a> e^{-i(theta + pi/2)}] = Im[<a> e^{-i theta}]
    const rot2 = a2r * c2 + a2i * s2;                // Re[<a^2> e^{-2i theta}]
    const variance = 0.25 * (1 + 2 * m.nbar + 2 * rot2) - mean * mean;
    const variancePerp = 0.25 * (1 + 2 * m.nbar - 2 * rot2) - meanPerp * meanPerp;
    return { mean, variance, meanPerp, variancePerp, product: variance * variancePerp };
  }

  // d_n = c_n e^{-i n theta}
  function rotate(c, theta) {
    const re = new Float64Array(LEVELS), im = new Float64Array(LEVELS);
    for (let n = 0; n <= NMAX; n++) {
      const cs = Math.cos(n * theta), sn = Math.sin(n * theta);
      re[n] = c.re[n] * cs + c.im[n] * sn;
      im[n] = c.im[n] * cs - c.re[n] * sn;
    }
    return { re, im };
  }

  // sum_n d_n psi_n(x_k) on a cached table.
  function combine(d, t) {
    const points = t[0].length, re = new Float64Array(points), im = new Float64Array(points);
    for (let n = 0; n <= NMAX; n++) {
      const dr = d.re[n], di = d.im[n];
      if (dr === 0 && di === 0) continue;
      const row = t[n];
      for (let k = 0; k < points; k++) { re[k] += dr * row[k]; im[k] += di * row[k]; }
    }
    return { re, im };
  }

  // psi_theta at any x, by the polynomial: (2/pi)^{1/4} e^{-x^2} sum_n d_n f_n(x)/sqrt(n!).
  function polynomial(d) {
    const pr = new Float64Array(LEVELS), pi = new Float64Array(LEVELS);
    for (let n = 0; n <= NMAX; n++) {
      const dr = d.re[n] / SQRT_FACTORIAL[n], di = d.im[n] / SQRT_FACTORIAL[n];
      if (dr === 0 && di === 0) continue;
      for (let k = 0; k < F[n].length; k++) { pr[k] += dr * F[n][k]; pi[k] += di * F[n][k]; }
    }
    return { re: pr, im: pi };
  }
  function psiTheta(d, x) {
    const P = polynomial(d), g = C0 * Math.exp(-x * x);
    return [g * horner(P.re, x), g * horner(P.im, x)];
  }

  // psi_theta is real up to a global phase exactly when all d_n share one phase modulo pi,
  // that is when |sum d_n^2| = sum |d_n|^2 (the psi_n are real and linearly independent).
  function phaseOf(d) {
    let sr = 0, si = 0, total = 0;
    for (let n = 0; n <= NMAX; n++) {
      sr += d.re[n] * d.re[n] - d.im[n] * d.im[n];
      si += 2 * d.re[n] * d.im[n];
      total += d.re[n] * d.re[n] + d.im[n] * d.im[n];
    }
    const size = Math.hypot(sr, si);
    return { chi: size > 0 ? Math.atan2(si, sr) / 2 : 0, real: total - size <= COMPLEX_TOLERANCE * total };
  }

  // ---------------------------------------------------------------------------
  // Zeros in the window (plan section 7, item 10 of the checks)
  // ---------------------------------------------------------------------------

  // All sign changes of R(x) = Re[e^{-i chi} P(x)] on the zero grid, each located by bisection
  // on R; a grid point where R is exactly 0 between opposite signs is itself the zero.
  function signChanges(R) {
    const out = [];
    let lastSign = 0, lastX = NaN, zeroAt = NaN;
    for (let k = 0; k < ZERO_POINTS; k++) {
      const x = ZS[k], v = horner(R, x);
      if (v === 0) { if (Number.isNaN(zeroAt)) zeroAt = x; continue; }
      const sign = v > 0 ? 1 : -1;
      if (lastSign !== 0 && sign !== lastSign) {
        if (!Number.isNaN(zeroAt)) out.push(zeroAt);
        else {
          let lo = lastX, hi = x, flo = lastSign;
          for (let it = 0; it < 80; it++) {
            const mid = 0.5 * (lo + hi);
            if (mid <= lo || mid >= hi) break;
            const fm = horner(R, mid);
            if (fm === 0) { lo = hi = mid; break; }
            if ((fm > 0 ? 1 : -1) === flo) lo = mid; else hi = mid;
          }
          out.push(0.5 * (lo + hi));
        }
      }
      lastSign = sign; lastX = x; zeroAt = NaN;
    }
    return out;
  }

  // The resolved zeros: sign changes of the real part along chi where |psi_theta| is also below
  // 1e-8 of its maximum, and whose neighborhood (within 0.5) carries at least 1e-3 of the peak density.
  function zeros(d, density, phase) {
    const P = polynomial(d), cs = Math.cos(phase.chi), sn = Math.sin(phase.chi);
    const R = new Float64Array(LEVELS);
    for (let k = 0; k < LEVELS; k++) R[k] = cs * P.re[k] + sn * P.im[k];   // Re[e^{-i chi} p_k]
    let peak = 0;
    for (let k = 0; k < X_POINTS; k++) if (density[k] > peak) peak = density[k];
    const maxAbs = Math.sqrt(peak);
    const candidates = signChanges(R), kept = [];
    for (const x0 of candidates) {
      const g = C0 * Math.exp(-x0 * x0);
      const residual = g * Math.hypot(horner(P.re, x0), horner(P.im, x0));
      let lobe = 0;
      const lo = Math.max(0, Math.ceil((x0 - ZERO_REACH - X_AXIS[0]) * 100 - 1e-9));
      const hi = Math.min(X_POINTS - 1, Math.floor((x0 + ZERO_REACH - X_AXIS[0]) * 100 + 1e-9));
      for (let k = lo; k <= hi; k++) if (density[k] > lobe) lobe = density[k];
      if (residual < ZERO_RESIDUAL * maxAbs && lobe >= ZERO_LOBE * peak) kept.push(x0);
    }
    return { candidates, kept };
  }

  // ---------------------------------------------------------------------------
  // Formatting (plan section 4: three decimals in lab readouts, four for the product)
  // ---------------------------------------------------------------------------

  // Fixed decimals with a true minus sign (U+2212); a value that rounds to zero prints
  // without a sign, so no readout shows "−0.000".
  function formatFixed(value, digits) {
    if (!Number.isFinite(value)) return '—';
    const s = Math.abs(value).toFixed(digits);
    if (Number(s) === 0) return s;
    return value < 0 ? MINUS + s : s;
  }
  // Two significant figures in TeX, for note (a): 8.1\times10^{-4}.
  function formatSmall(value) {
    const [mantissa, exponent] = value.toExponential(1).split('e');
    const e = Number(exponent);
    return `$${mantissa}\\times10^{${e < 0 ? '-' : ''}${Math.abs(e)}}$`;
  }

  const READOUT_LABELS = Object.freeze([
    ['mean-x-theta', 'Mean of the quadrature, $\\langle\\hat X_\\theta\\rangle_\\psi$'],
    ['var-x-theta', 'Variance of the quadrature, $\\mathrm{Var}_\\psi(\\hat X_\\theta)$'],
    ['nodes', 'Zeros of $\\psi_\\theta$ in the window'],
    ['mean-n', 'Mean number of quanta, $\\langle\\hat a^\\dagger\\hat a\\rangle_\\psi$'],
    ['uncertainty-product', 'Uncertainty product $\\mathrm{Var}_\\psi(\\hat X_\\theta)\\,\\mathrm{Var}_\\psi(\\hat X_{\\theta+\\pi/2})$, bound $\\frac1{16}=0.0625$']
  ]);
  function readouts(r) {
    const values = r.refused ? ['—', '—', '—', '—', '—'] : [
      formatFixed(r.moments.mean, 3),
      formatFixed(r.moments.variance, 3),
      String(r.zeros.length),
      formatFixed(r.nbar, 3),
      formatFixed(r.moments.product, 4)
    ];
    return READOUT_LABELS.map(([id, label], i) => ({ id, label, value: values[i] }));
  }

  // Each sentence is true of the displayed state; order (a), (b), (c), (e); no other messages.
  function notes(r) {
    if (r.refused) return [];
    const parts = [];
    const p = r.params;
    if ((p.state === 'coherent' || p.state === 'cat') && r.dropped > DROPPED_NOTE) parts.push(NOTES.dropped(formatSmall(r.dropped)));
    if (formatFixed(r.moments.product, 4) === '0.0625') parts.push(NOTES.bound);
    if (!r.real) parts.push(NOTES.complex);
    if (p.turning && p.state !== 'number') parts.push(NOTES.turning);
    return parts;
  }

  // ---------------------------------------------------------------------------
  // Plot data
  // ---------------------------------------------------------------------------

  const pairs = (xs, ys) => Array.from(xs, (x, k) => [x, ys[k]]);
  function vlines(xs, axis) {
    const out = [];
    xs.forEach((x, i) => { if (i) out.push([NaN, NaN]); out.push([x, axis[0]], [x, axis[1]]); });
    return out;
  }

  // The distribution of X_theta along its axis: x_k u + kappa rho_k v at the 801 points of the
  // main window, rho = |psi_theta|^2 (the main plot's density); [NaN, NaN] in the two flat tails
  // outside the first and last point where kappa rho reaches DISTRIBUTION_FLOOR.
  function distributionOnAxis(density, theta) {
    if (!density) return [];
    const c = Math.cos(theta), s = Math.sin(theta), out = new Array(X_POINTS);
    let first = -1, last = -1;
    for (let k = 0; k < X_POINTS; k++) if (DISTRIBUTION_SCALE * density[k] >= DISTRIBUTION_FLOOR) { if (first < 0) first = k; last = k; }
    for (let k = 0; k < X_POINTS; k++) {
      if (k < first || k > last || first < 0) { out[k] = [NaN, NaN]; continue; }
      const x = XS[k], h = DISTRIBUTION_SCALE * density[k];
      out[k] = [x * c - h * s, x * s + h * c];
    }
    return out;
  }

  // The label 'state' sits beside both the vacuum disk and the spread curve, so that it clears
  // both: on the side where the spread curve reaches farther out (the right as in m4, unless the
  // state lies left of the disk or near the right edge), level with the top of the spread curve,
  // else level with its bottom, then on the other side. Of these corners inside the window it
  // takes the first whose footprint is clear of the distribution and of the axis, else the first
  // clear of the distribution.
  function stateLabel(vacuum, spread, distribution, direction) {
    const xs = vacuum.concat(spread).map(p => p[0]), ys = spread.map(p => p[1]);
    const right = Math.max(...xs), left = Math.min(...xs), top = Math.max(...ys), bottom = Math.min(...ys);
    const lo = PLANE_AXIS[0], hi = PLANE_AXIS[1];
    const spreadRight = Math.max(...spread.map(p => p[0])), spreadLeft = Math.min(...spread.map(p => p[0]));
    const rightFirst = right + LABEL_WIDTH <= hi && (spreadRight >= right || spreadLeft > left || left - LABEL_WIDTH < lo);
    const sides = rightFirst ? [right, left - LABEL_WIDTH] : [left - LABEL_WIDTH, right];
    const corners = [[sides[0], top], [sides[0], bottom], [sides[1], top], [sides[1], bottom]]
      .filter(([x, y]) => x >= lo && x + LABEL_WIDTH <= hi && y - LABEL_HEIGHT >= lo && y <= hi);
    const inBox = ([x, y]) => p => p[0] >= x && p[0] <= x + LABEL_WIDTH && p[1] >= y - LABEL_HEIGHT && p[1] <= y;
    const offDistribution = c => !distribution.some(inBox(c));
    // The axis is the line through the origin along `direction`; it crosses the box when the
    // box's corners lie on both sides of it.
    const offAxis = ([x, y]) => {
      const side = [[x, y], [x + LABEL_WIDTH, y], [x, y - LABEL_HEIGHT], [x + LABEL_WIDTH, y - LABEL_HEIGHT]]
        .map(([a, b]) => Math.sign(a * direction[1] - b * direction[0]));
      return side.every(v => v === side[0]) && side[0] !== 0;
    };
    return corners.find(c => offDistribution(c) && offAxis(c)) || corners.find(offDistribution)
      || [right + LABEL_WIDTH <= hi ? right : left - LABEL_WIDTH, top];
  }

  // A radial display of the quadrature standard deviations, not a probability contour.
  // These are the same truncated-state moments as the readouts. Turning theta changes
  // the measurement axis, the projection and the distribution on the axis; the state stays
  // fixed in the Re/Im plane. `density` is |psi_theta|^2 on the main grid (null: none drawn).
  function amplitudePlane(ladder, theta, density = null) {
    const mean = ladder ? ladder.a.slice() : [0, 0];
    const vacuum = [], spread = [];
    for (let k = 0; k < PLANE_ANGLES; k++) {
      const phi = TWO_PI * k / PLANE_ANGLES, c = Math.cos(phi), s = Math.sin(phi);
      vacuum.push([VACUUM_RADIUS * c, VACUUM_RADIUS * s]);
      if (ladder) {
        const radius = Math.sqrt(quadratureMoments(ladder, phi).variance);
        spread.push([mean[0] + radius * c, mean[1] + radius * s]);
      }
    }
    vacuum.push(vacuum[0].slice());
    if (spread.length) spread.push(spread[0].slice());
    const direction = [Math.cos(theta), Math.sin(theta)];
    const reach = PLANE_AXIS[1] / Math.max(...direction.map(Math.abs));
    const end = direction.map(v => reach * v);
    const projection = ladder ? quadratureMoments(ladder, theta).mean : 0;
    const foot = direction.map(v => projection * v);
    const nonzero = ladder && Math.hypot(...mean) > 0;
    const distribution = ladder ? distributionOnAxis(density, theta) : [];
    // M4 anchors its label at the disk's upper-right corner (mean + [1/2, 1/2]). Here it
    // clears a noncircular spread and the origin disk too, and moves to another corner when
    // the distribution or the axis would cross it.
    const label = nonzero ? stateLabel(vacuum, spread, distribution, direction) : null;
    return {
      xDomain: PLANE_AXIS.slice(), yDomain: PLANE_AXIS.slice(), mean, direction, foot,
      vacuum, spread, distribution, axis: [end.map(v => -v), [0, 0], end],
      position: nonzero ? [mean] : [], projection: ladder ? [foot] : [],
      labels: nonzero ? [{ type: 'label', x: label[0], y: label[1], text: 'state', role: 'accent' }] : []
    };
  }

  // The translated frame: |psi_0(x + w/2)|^2 at the 1101 points of [-5.5, 5.5] (theta = 0),
  // with psi_0 = sum_n c_n psi_n evaluated by its polynomial at the shifted points (no
  // interpolation, no translated table); it depends on the state and w only.
  function translated(c, w, meanX) {
    const before = combine(c, PSI_BEFORE), P = polynomial(c);
    const b = new Float64Array(T_POINTS), a = new Float64Array(T_POINTS);
    for (let k = 0; k < T_POINTS; k++) {
      b[k] = before.re[k] * before.re[k] + before.im[k] * before.im[k];
      const u = TS[k] + w / 2, g = C0 * Math.exp(-u * u), pr = horner(P.re, u), pi = horner(P.im, u);
      a[k] = g * g * (pr * pr + pi * pi);
    }
    const meanAfter = meanX - w / 2;
    return {
      key: `${c.key}|${w}`, before: b, after: a, meanAfter,
      plots: { before: pairs(TS, b), after: pairs(TS, a), mean: vlines([meanAfter], DENSITY_AXIS), origin: vlines([0], DENSITY_AXIS) }
    };
  }

  function numbersPlot(c) {
    const weights = Array.from({ length: LEVELS }, (_, n) => c.re[n] * c.re[n] + c.im[n] * c.im[n]);
    return {
      key: c.key, weights,
      plots: { stems: weights.map((wgt, n) => [n, 0, n, wgt]), tops: weights.map((wgt, n) => [n, wgt]) }
    };
  }

  function refusedResult(p) {
    const result = {
      params: p, refused: true, warning: NOTES.refused, coefficients: null, zeros: [], candidates: [],
      plane: amplitudePlane(null, p.theta),
      plots: {
        wavefunction: { re: [], im: [], density: [], turning: [], zeros: [], origin: vlines([0], p.view === 'density' ? DENSITY_AXIS : RE_IM_AXIS), yDomain: (p.view === 'density' ? DENSITY_AXIS : RE_IM_AXIS).slice() },
        numbers: { stems: [], tops: [] },
        translated: { before: [], after: [], mean: [], origin: vlines([0], DENSITY_AXIS) },
        xDomain: X_AXIS, tDomain: T_AXIS, nDomain: N_AXIS, pDomain: P_AXIS, densityDomain: DENSITY_AXIS
      }
    };
    result.readouts = readouts(result);
    result.notes = [];
    result.note = '';
    return result;
  }

  // ---------------------------------------------------------------------------
  // One update. `previous` (an earlier result of compute) lends its number distribution and
  // translated frame when the state (and w) are unchanged, so turning theta recomputes only
  // the wavefunction, the moments and the zeros; the result is the same.
  // ---------------------------------------------------------------------------

  function compute(params = {}, previous = null) {
    const p = parameters(params);
    const key = stateKey(p);
    const sameState = previous && !previous.refused && previous.coefficients && previous.coefficients.key === key;
    const c = sameState ? previous.coefficients : coefficients(p);
    if (!c) return refusedResult(p);
    const ladder = sameState ? previous.ladder : ladderMoments(c);
    const moments = quadratureMoments(ladder, p.theta);
    const d = rotate(c, p.theta);
    const psi = combine(d, PSI_MAIN);
    const density = new Float64Array(X_POINTS);
    for (let k = 0; k < X_POINTS; k++) density[k] = psi.re[k] * psi.re[k] + psi.im[k] * psi.im[k];
    const phase = phaseOf(d);
    const z = zeros(d, density, phase);
    const numbers = sameState && previous.numbers ? previous.numbers : numbersPlot(c);
    const shift = sameState && previous.translated && previous.translated.key === `${key}|${p.w}`
      ? previous.translated : translated(c, p.w, ladder.a[0]);
    const turningX = Math.sqrt(ladder.nbar + 0.5);
    const yDomain = p.view === 'density' ? DENSITY_AXIS : RE_IM_AXIS;

    const result = {
      params: p, refused: false, coefficients: c, ladder, moments, nbar: ladder.nbar,
      dropped: c.dropped, rotated: d, psi, density, real: phase.real, chi: phase.chi,
      zeros: z.kept, candidates: z.candidates, turningX, numbers, translated: shift,
      plane: amplitudePlane(ladder, p.theta, density),
      plots: {
        wavefunction: {
          re: pairs(XS, psi.re), im: pairs(XS, psi.im), density: pairs(XS, density),
          turning: p.turning ? vlines([-turningX, turningX], yDomain) : [],
          zeros: z.kept.map(x => [x, 0]),
          origin: vlines([0], yDomain),
          yDomain: yDomain.slice()
        },
        numbers: numbers.plots,
        translated: shift.plots,
        xDomain: X_AXIS, tDomain: T_AXIS, nDomain: N_AXIS, pDomain: P_AXIS, densityDomain: DENSITY_AXIS
      }
    };
    result.readouts = readouts(result);
    result.notes = notes(result);
    result.note = result.notes.join(' ');
    return result;
  }

  return {
    DEFAULTS, RANGES, STATES, VIEWS, NMAX, LEVELS, C0, X_AXIS, X_POINTS, T_AXIS, T_POINTS, ZERO_POINTS,
    RE_IM_AXIS, DENSITY_AXIS, N_AXIS, P_AXIS, PLANE_AXIS, PLANE_ANGLES, DISTRIBUTION_SCALE, DISTRIBUTION_FLOOR, ZERO_RESIDUAL, ZERO_LOBE, ZERO_REACH, DROPPED_NOTE,
    NOTES, READOUT_LABELS, F, SQRT_FACTORIAL, XS, TS, ZS,
    hermiteF, horner, psiN, grid, parameters, coefficients, coherentTail, catTail, ladderMoments,
    quadratureMoments, rotate, combine, polynomial, psiTheta, phaseOf, signChanges, zeros,
    formatFixed, formatSmall, readouts, notes, translated, amplitudePlane, distributionOnAxis, stateKey, partner, compute
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // Roles as in the module's figures (plan/figures-m8.md, shared contract) and plan section 7:
  // the state's wavefunction, density or distribution is primary and solid; the imaginary part
  // is secondary, long dashes 12 5; the distribution before the translation is the input role,
  // dotted 2 3; the classical turning points are the bound role, dashed vertical lines 6 4;
  // the counted zeros and the mean after the translation are the accent role. In the amplitude
  // plane the distribution of X_theta along its axis is the secondary role, dashed 6 4 (so that it
  // differs from the solid spread curve in print too); the translated frame's mean after is dashed 6 4
  // for the same reason, against the solid origin line. Legend labels
  // name the line style, since the legend swatch shows only color.
  const DASHED = '6 4';
  const LONG_DASHES = '12 5';
  const DOTTED = '2 3';
  const PLOTS = Object.freeze([['plane', 'plane'], ['wavefunction', 'wavefunction'], ['numbers', 'numbers'], ['translated', 'translated']]);
  // The player turns theta once around, 0 to 2 pi, in TURN_MS and loops; no autoplay.
  // Turning theta is free evolution for the time theta/omega.
  const TWO_PI = 2 * Math.PI;
  const TURN_MS = 12000;

  // The SDK's default rectangular plot expands one domain for equal aspect. Reuse its
  // SVG renderer in a square plot rectangle so BOTH amplitude axes stay exactly [-4, 4].
  // ctx.plot still supplies the figure, accessible title and wrapping role-based legend.
  function squarePlot(ctx, box, options, host) {
    const chart = ctx.plot(box, options), svg = chart.svg, figure = svg.parentElement;
    chart.destroy(); // replace its rectangular resize observer with the square one below
    let series = [], annotations = [], stopped = false;
    function render() {
      if (stopped) return;
      const measured = figure.getBoundingClientRect().width || box.getBoundingClientRect().width || 600;
      const size = StudyLab.plotLayout(measured, options);
      size.height += size.plotWidth - size.plotHeight;
      size.plotHeight = size.plotWidth;
      size.bottom = size.top + size.plotHeight;
      svg.setAttribute('viewBox', `0 0 ${size.width} ${size.height}`);
      svg.innerHTML = StudyLab.plotSVG(series, options, annotations, ctx.id + '-plane', size);
      figure.tabIndex = measured < size.minWidth ? 0 : -1;
      figure.setAttribute('aria-label', measured < size.minWidth ? 'Plot; scroll horizontally to see all labels' : options.title);
      figure.querySelector('.plot-legend').style.flexDirection = size.narrow ? 'column' : 'row';
    }
    const observer = host.ResizeObserver ? new host.ResizeObserver(render) : null;
    if (observer) observer.observe(figure);
    else host.addEventListener?.('resize', render);
    return {
      svg,
      update(nextSeries, nextAnnotations = []) {
        series = nextSeries; annotations = nextAnnotations;
        chart.update(series, annotations);
        render();
      },
      destroy() { stopped = true; observer?.disconnect(); host.removeEventListener?.('resize', render); }
    };
  }

  StudyLab.register('quadrature-wavefunctions', function mount(root, ctx) {
    const layout = ctx.layout(root);
    const doc = root.ownerDocument || document;
    ctx.controls.fromCard(layout.controls);
    const model = ctx.model;

    // The player drives theta. Any change the learner makes (a knob, a preset, Defaults) pauses the
    // player and moves it to the new theta, so a preset or a set angle holds until Play is pressed.
    let fromPlayer = false, syncing = false;
    const animation = ctx.animate({
      duration: TURN_MS, loop: true,
      onFrame(t01) {
        if (syncing) return;                  // a seek that follows the state changes nothing
        fromPlayer = true;
        try { ctx.state.set('theta', TWO_PI * t01); } finally { fromPlayer = false; }
      }
    });
    ctx.controls.player(layout.controls, animation);
    function seekToState() {
      const theta = ctx.state.get('theta');
      if (!Number.isFinite(theta)) return;
      syncing = true;
      try { animation.seek(Math.max(0, Math.min(1, theta / TWO_PI))); } finally { syncing = false; }
    }

    // One holder per plot, so that the main plot can be rebuilt alone when the view choice
    // changes its vertical axis; every other change only updates the existing plots.
    const boxes = {};
    for (const [id] of PLOTS) { boxes[id] = doc.createElement('div'); layout.plots.appendChild(boxes[id]); }
    // No SDK role resolves to --text, and vline annotations are dashed and drawn on top.
    // Reserve the otherwise unused tertiary role in these two holders for the origin line;
    // the series AND its legend swatch then follow the page's text color on every theme.
    for (const id of ['wavefunction', 'translated']) boxes[id].style.setProperty('--plot-tertiary', 'var(--text)');
    const tag = (chart, id) => { if (chart.svg && chart.svg.setAttribute) chart.svg.setAttribute('data-output', id); return chart; };

    const plane = tag(squarePlot(ctx, boxes.plane, {
      title: 'Amplitude plane with the axis of X_θ',
      x: { label: 'Re α', domain: model.PLANE_AXIS.slice() },
      y: { label: 'Im α', domain: model.PLANE_AXIS.slice() },
      aspect: 'equal', legend: true
    }, doc.defaultView || globalThis), 'plane');
    const numbers = tag(ctx.plot(boxes.numbers, {
      title: 'Number distribution',
      x: { label: 'number of quanta n', domain: model.N_AXIS.slice() },
      y: { label: '|c_n|²', domain: model.P_AXIS.slice() },
      legend: false
    }), 'numbers');
    const translated = tag(ctx.plot(boxes.translated, {
      title: 'Distribution of X before and after exp(iwY)',
      x: { label: 'x, eigenvalue of X', domain: model.T_AXIS.slice() },
      y: { label: '|ψ(x)|²', domain: model.DENSITY_AXIS.slice() },
      legend: true
    }), 'translated');
    let wave = null, waveView = '';
    function ensureWave(view) {
      if (wave && view === waveView) return;
      if (wave && wave.destroy) wave.destroy();
      boxes.wavefunction.replaceChildren();
      const density = view === 'density';
      wave = tag(ctx.plot(boxes.wavefunction, {
        title: 'Wavefunction along the quadrature X_θ',
        x: { label: 'x, eigenvalue of X_θ', domain: model.X_AXIS.slice() },
        y: { label: density ? '|ψ_θ(x)|²' : 'ψ_θ(x)', domain: (density ? model.DENSITY_AXIS : model.RE_IM_AXIS).slice() },
        legend: true
      }), 'wavefunction');
      waveView = view;
    }

    function drawPlane(r) {
      const p = r.plane;
      plane.update([
        { id: 'spread', label: 'standard deviation (solid)', role: 'primary', kind: 'line', width: 1.5, points: p.spread },
        { id: 'vacuum', label: 'vacuum disk (dotted)', role: 'reference', kind: 'line', width: 1.25, dash: DOTTED, points: p.vacuum },
        { id: 'axis', label: 'axis of X_θ (long dashes)', role: 'accent', kind: 'line', width: 1.5, dash: LONG_DASHES, points: p.axis },
        { id: 'distribution', label: 'distribution of X_θ (dashes)', role: 'secondary', kind: 'line', width: 1.75, dash: DASHED, points: p.distribution },
        { id: 'position', label: 'mean amplitude (dot)', role: 'accent', kind: 'scatter', width: 3, points: p.position },
        { id: 'projection', label: 'mean of X_θ (small dot)', role: 'accent', kind: 'scatter', width: 1, points: p.projection }
      ], p.labels);
    }
    function drawWave(r) {
      const d = r.plots.wavefunction, series = r.params.view === 'density'
        ? [{ id: 'density', label: 'probability density (solid)', role: 'primary', kind: 'line', width: 2, points: d.density }]
        : [{ id: 'real', label: 'real part (solid)', role: 'primary', kind: 'line', width: 2, points: d.re },
          { id: 'imaginary', label: 'imaginary part (long dashes)', role: 'secondary', kind: 'line', width: 2, dash: LONG_DASHES, points: d.im }];
      series.unshift({ id: 'origin', label: 'x = 0', role: 'tertiary', kind: 'line', width: 1, points: d.origin });
      if (r.params.turning) series.push({ id: 'turning', label: 'turning points (dashed)', role: 'bound', kind: 'line', width: 1.5, dash: DASHED, points: d.turning });
      series.push({ id: 'zeros', label: 'zeros (dots)', role: 'accent', kind: 'scatter', width: 3, points: d.zeros });
      wave.update(series);
    }
    function drawNumbers(r) {
      numbers.update([
        { id: 'stems', label: 'probability of n quanta (stems)', role: 'primary', kind: 'arrows', head: 0, width: 2, points: r.plots.numbers.stems },
        { id: 'tops', label: 'probability of n quanta (dots)', role: 'primary', kind: 'scatter', width: 2, points: r.plots.numbers.tops }
      ]);
    }
    function drawTranslated(r) {
      const t = r.plots.translated;
      // The dotted curve is drawn over the solid one, so that it stays visible at w = 0.
      translated.update([
        { id: 'origin', label: 'x = 0', role: 'tertiary', kind: 'line', width: 1, points: t.origin },
        { id: 'after', label: 'after exp(iwY) (solid)', role: 'primary', kind: 'line', width: 2, points: t.after },
        { id: 'before', label: 'before (dotted)', role: 'input', kind: 'line', width: 2, dash: DOTTED, points: t.before },
        { id: 'mean-after', label: 'mean after (dashed line)', role: 'accent', kind: 'line', width: 1.5, dash: DASHED, points: t.mean }
      ]);
    }

    // The rule m != n (plan section 7): when a change of n or m makes them equal, the changed
    // control is put back to its previous value; a stored state with m = n (nothing to put
    // back) has m moved to n + 1, or n - 1 for n = 12. Either way the warning says why until
    // the next change. The last valid result lends its coefficients, number distribution and
    // translated frame to the next update, so turning theta recomputes only the wavefunction,
    // the moments and the zeros.
    let destroyed = false, last = null, lastValid = null, reverting = false;
    function draw(message = null, repaired = false) {
      if (destroyed || reverting) return;
      const values = ctx.state.all();
      const r = model.compute(values, last);
      if (r.refused && !repaired) {
        const undo = lastValid ? ['n1', 'n2'].filter(id => values[id] !== lastValid[id]) : [];
        const fix = undo.length ? undo.map(id => [id, lastValid[id]]) : [['n2', model.partner(r.params.n1)]];
        reverting = true;   // the sets below notify; the one redraw follows them
        try { for (const [id, value] of fix) ctx.state.set(id, value); }
        finally { reverting = false; }
        draw(r.warning, true);
        return;
      }
      last = r;
      if (!r.refused) lastValid = values;
      ensureWave(r.params.view);
      drawPlane(r);
      drawWave(r);
      drawNumbers(r);
      drawTranslated(r);
      ctx.readouts(layout.readouts, r.readouts);
      ctx.notes(layout.notes, r.note);
      ctx.warn(layout.notes, r.refused ? r.warning : message);
    }

    const unsubscribe = ctx.state.onChange(() => {
      if (destroyed) return;
      if (!fromPlayer) {
        if (animation.playing) animation.pause();
        seekToState();
      }
      draw();
    });
    seekToState();
    draw();
    return {
      destroy() {
        destroyed = true;
        unsubscribe();
        animation.pause();
        last = null; lastValid = null;   // nothing to lend after destroy
        for (const chart of [plane, wave, numbers, translated]) if (chart && chart.destroy) chart.destroy();
        for (const [id] of PLOTS) if (boxes[id].remove) boxes[id].remove();
      }
    };
  });
})();

}).call(window);
