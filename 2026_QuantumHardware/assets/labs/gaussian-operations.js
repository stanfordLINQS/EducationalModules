/* gaussian-operations: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['gaussian-operations'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // Module 10's lab (plan/m10.md section 7 as amended by sections 13 and 14, and section 22 for
  // Amir's request of 2026-12-02): Gaussian states carried by their means and covariance matrix
  // only (equations 10.22 to 10.28), in the module's quadrature units, X = (a + a^dagger)/2 and
  // Y = (a - a^dagger)/2i, vacuum variance 1/4.
  // Operations (the panel that opens first): the learner's sequence of presses, each one map of
  // equation 10.25 (rotation e^{-i varphi a^dagger a}, displacement D(beta), squeeze
  // S(|xi| e^{2i chi})) applied to the current means and covariance, composed by equation 10.26.
  // The sequence is an argument of compute(); the view keeps it (the SDK restores card parameters
  // only).
  // Flow (one mode): H/hbar = delta a^dagger a + (f^* a + f a^dagger) + (i/2) g (a^2 - a^dagger^2), real
  // delta and g, so that d(X, Y)/dt = M (X, Y) + c with M = [[-g, delta], [-delta, g]] and
  // c = (Im f, -Re f). Two modes: mode a holds the input and mode b the vacuum; the two-mode
  // squeezer R(zeta) with real zeta = r acts first, then the beam splitter R(theta, phi), both as
  // Heisenberg maps (R^dagger . R) written as real 4 by 4 matrices on (X_a, Y_a, X_b, Y_b).
  // Pure arithmetic: no DOM, no storage, no randomness.

  const PI = Math.PI;
  const MINUS = '−';
  const PANELS = Object.freeze(['ops', 'single', 'two']);
  const STATES = Object.freeze(['vacuum', 'coherent', 'thermal', 'squeezed']);
  const RANGES = Object.freeze({
    'alpha-re': Object.freeze([-1.5, 1.5]), 'alpha-im': Object.freeze([-1.5, 1.5]),
    nbar: Object.freeze([0, 1]), s: Object.freeze([0, 0.8]),
    xi: Object.freeze([0, 1]), chi: Object.freeze([0, PI]),
    'beta-re': Object.freeze([-1.5, 1.5]), 'beta-im': Object.freeze([-1.5, 1.5]), varphi: Object.freeze([-PI, PI]),
    delta: Object.freeze([-2, 2]), 'f-re': Object.freeze([-0.5, 0.5]), 'f-im': Object.freeze([-0.5, 0.5]),
    g: Object.freeze([-0.5, 0.5]), t: Object.freeze([0, 4]),
    r: Object.freeze([0, 0.8]), theta: Object.freeze([0, PI]), phi: Object.freeze([0, PI])
  });
  const DEFAULTS = Object.freeze({
    panel: 'ops', state: 'coherent', 'alpha-re': 1, 'alpha-im': 0, nbar: 0.5, s: 0.4,
    xi: 0.5, chi: 0, 'beta-re': 1, 'beta-im': 0, varphi: PI / 4,
    delta: 0, 'f-re': 0, 'f-im': 0, g: 0.35, t: 2, r: 0, theta: PI / 2, phi: 0
  });

  // Fixed frames and drawing resolution (section 13 item 6; card method)
  const FRAME = Object.freeze([-4, 4]);
  const ELLIPSE_POINTS = 181;
  const PATH_POINTS = 201;
  const ARROW_GRID = Object.freeze([-3.2, -2.4, -1.6, -0.8, 0, 0.8, 1.6, 2.4, 3.2]);
  const ARROW_LONGEST = 0.6;
  const VACUUM_VARIANCE = 0.25;
  const VACUUM_RADIUS = 0.5;
  const THRESHOLD = 1e-12;   // |g^2 - delta^2| at or below this: the threshold forms
  const GUARD = 1e-9;        // the notes' rounding guard
  const EN_GUARD = 1e-6;     // E_N at or below this counts as zero in the notes (plan section 7, Notes)
  // Operations (plan section 22): the list's length, the points of each operation's path, the
  // buttons and their labels (at most five words), and the relative tolerance of the swap notes
  const MAX_OPS = 12;
  const OP_PATH_POINTS = 41;
  const OP_KINDS = Object.freeze(['squeeze', 'displace', 'rotate']);
  const OP_BUTTONS = Object.freeze([['squeeze', 'Squeeze'], ['displace', 'Displace'], ['rotate', 'Rotate']]);
  const START_BUTTONS = Object.freeze([['vacuum', 'Vacuum'], ['squeezed', 'Squeezed vacuum'], ['coherent', 'Coherent state'], ['thermal', 'Thermal state']]);
  const SAME = 1e-9;

  const NOTES = Object.freeze({
    a: 'The squeezing outruns the rotation ($|g|>|\\delta|$): one principal variance grows, at long times as $e^{2\\kappa t}$ with $\\kappa=\\sqrt{g^2-\\delta^2}$, and the other shrinks.',
    b: 'The rotation outruns the squeezing ($0<|g|<|\\delta|$): the ellipse breathes with period $\\pi/\\omega$, $\\omega=\\sqrt{\\delta^2-g^2}$, and stays bounded.',
    c: 'At the threshold $|g|=|\\delta|$ the largest variance grows as $t^2$, not exponentially; the area is unchanged.',
    d: 'With $g=0$ the flow is a rotation, clockwise for $\\delta>0$: the ellipse turns without changing shape.',
    e: 'The smallest variance is below the vacuum\'s $\\frac14$: the state is squeezed.',
    f: 'The state or the path of its mean has left the frame and is clipped; the readouts still hold.',
    g: 'The modes are entangled: $E_N>0$ (equation 10.28).',
    h: 'The EPR sum is below 1, which no separable state allows.',
    i: 'Mode $a$ alone is mixed, yet the modes are not entangled: the mixedness comes from the thermal input.',
    j: 'The squeezer made photon pairs and the splitter has separated them again: each output mode is in a pure squeezed state.',
    k: 'The two modes together are in a pure state, so the purity of mode $a$ measures their entanglement: one minus it is Module 2\'s $\\mathcal E$.',
    l: 'The list is empty, so the state is the input. Each press of Squeeze, Displace or Rotate applies one map to the current state: $\\mathbf r\\mapsto S\\mathbf r+\\mathbf d$ and $\\Sigma\\mapsto S\\Sigma S^{\\mathsf T}$.',
    m: 'Swapped, the last two operations would give the same covariance but another mean: an operation that follows a displacement acts on the displaced mean too.',
    n: 'Swapped, the last two operations would give another covariance: their matrices $S$ do not commute.',
    o: 'Swapped, the last two operations would give the same state: the two maps commute.',
    p: 'A mixed state can be squeezed: the smallest variance is below the vacuum\'s $\\frac14$, yet the purity is the thermal input\'s $1/(2\\bar n+1)$.',
    q: 'The list is full at 12 operations; Undo or Reset makes room.'
  });

  // ---------------------------------------------------------------------------
  // Parameters
  // ---------------------------------------------------------------------------

  function parameters(params) {
    if (params === null || typeof params !== 'object') throw new TypeError('parameters must be an object');
    for (const key of Object.keys(params)) if (!Object.hasOwn(DEFAULTS, key)) throw new RangeError(`Unknown parameter ${key}`);
    const p = { ...DEFAULTS, ...params };
    if (!PANELS.includes(p.panel)) throw new RangeError(`Unknown panel ${p.panel}`);
    if (!STATES.includes(p.state)) throw new RangeError(`Unknown state ${p.state}`);
    for (const [key, [lo, hi]] of Object.entries(RANGES)) {
      const v = p[key];
      if (typeof v !== 'number' || !Number.isFinite(v)) throw new TypeError(`${key} must be a finite number`);
      p[key] = Math.min(hi, Math.max(lo, v));
    }
    return p;
  }

  // ---------------------------------------------------------------------------
  // Small matrix helpers (dense, row-major arrays of arrays)
  // ---------------------------------------------------------------------------

  function matmul(A, B) {
    const n = A.length, m = B[0].length, k = B.length, C = [];
    for (let i = 0; i < n; i++) {
      const row = new Array(m).fill(0);
      for (let j = 0; j < m; j++) { let s = 0; for (let l = 0; l < k; l++) s += A[i][l] * B[l][j]; row[j] = s; }
      C.push(row);
    }
    return C;
  }
  const transpose = A => A[0].map((_, j) => A.map(row => row[j]));
  const matvec = (A, x) => A.map(row => row.reduce((s, a, j) => s + a * x[j], 0));
  // S Sigma S^T, symmetrized against rounding
  function congruence(S, Sigma) {
    const C = matmul(matmul(S, Sigma), transpose(S));
    for (let i = 0; i < C.length; i++) for (let j = 0; j < i; j++) { const v = 0.5 * (C[i][j] + C[j][i]); C[i][j] = v; C[j][i] = v; }
    return C;
  }

  // The eigen-decomposition of a symmetric 2 by 2 matrix [[a, b], [b, c]]: the larger eigenvalue,
  // the smaller one from the determinant (no cancellation), and the angle of the major axis.
  function principal(S2) {
    const a = S2[0][0], b = S2[0][1], c = S2[1][1];
    const half = 0.5 * (a - c), root = Math.hypot(half, b);
    const det = a * c - b * b;
    const major = 0.5 * (a + c) + root;
    const minor = det / major;
    return { major, minor, det, angle: 0.5 * Math.atan2(2 * b, a - c) };
  }

  // ---------------------------------------------------------------------------
  // One mode: equations 10.23 and 10.24 in closed form
  // ---------------------------------------------------------------------------

  function flowMatrix(delta, g) { return [[-g, delta], [-delta, g]]; }
  function driveVector(fRe, fIm) { return [fIm, -fRe]; }
  function regimeOf(delta, g) {
    const q = g * g - delta * delta;
    return q > THRESHOLD ? 'squeeze' : q < -THRESHOLD ? 'rotate' : 'threshold';
  }

  // S = e^{Mt} and V = int_0^t e^{Ms} ds, with M^2 = (g^2 - delta^2) I (A37 step 5); the forms
  // 2 sinh^2(x/2) and 2 sin^2(x/2) replace cosh x - 1 and 1 - cos x.
  function propagator(delta, g, t) {
    const M = flowMatrix(delta, g), q = g * g - delta * delta;
    let a, b, cI, cM, regime, rate;
    if (q > THRESHOLD) {
      const k = Math.sqrt(q), x = k * t, h = Math.sinh(0.5 * x);
      a = Math.cosh(x); b = Math.sinh(x) / k; cI = b; cM = 2 * h * h / (k * k); regime = 'squeeze'; rate = k;
    } else if (q < -THRESHOLD) {
      const w = Math.sqrt(-q), x = w * t, h = Math.sin(0.5 * x);
      a = Math.cos(x); b = Math.sin(x) / w; cI = b; cM = 2 * h * h / (w * w); regime = 'rotate'; rate = w;
    } else {
      a = 1; b = t; cI = t; cM = 0.5 * t * t; regime = 'threshold'; rate = 0;
    }
    const S = [[a + b * M[0][0], b * M[0][1]], [b * M[1][0], a + b * M[1][1]]];
    const V = [[cI + cM * M[0][0], cM * M[0][1]], [cM * M[1][0], cI + cM * M[1][1]]];
    return { S, V, regime, rate };
  }

  // The input of mode a at t = 0: its means and covariance (A37 step 2)
  function singleInput(p) {
    const v = VACUUM_VARIANCE;
    switch (p.state) {
      case 'vacuum': return { mean: [0, 0], sigma: [[v, 0], [0, v]] };
      case 'coherent': return { mean: [p['alpha-re'], p['alpha-im']], sigma: [[v, 0], [0, v]] };
      case 'thermal': { const w = v * (2 * p.nbar + 1); return { mean: [0, 0], sigma: [[w, 0], [0, w]] }; }
      default: return { mean: [0, 0], sigma: [[v * Math.exp(-2 * p.s), 0], [0, v * Math.exp(2 * p.s)]] };
    }
  }
  const inputIsPure = p => p.state !== 'thermal' || p.nbar === 0;

  function evolveSingle(p, input, t) {
    const { S, V, regime, rate } = propagator(p.delta, p.g, t);
    const c = driveVector(p['f-re'], p['f-im']);
    const sm = matvec(S, input.mean), vc = matvec(V, c);
    return { S, V, regime, rate, mean: [sm[0] + vc[0], sm[1] + vc[1]], sigma: congruence(S, input.sigma) };
  }

  // The ellipse (x - r)^T Sigma^{-1} (x - r) = 1, closed, ELLIPSE_POINTS points
  function ellipse(mean, sigma) {
    const pr = principal(sigma), A = Math.sqrt(pr.major), B = Math.sqrt(pr.minor);
    const cu = Math.cos(pr.angle), su = Math.sin(pr.angle), pts = [];
    for (let k = 0; k < ELLIPSE_POINTS - 1; k++) {
      const u = 2 * PI * k / (ELLIPSE_POINTS - 1), x = A * Math.cos(u), y = B * Math.sin(u);
      pts.push([mean[0] + x * cu - y * su, mean[1] + x * su + y * cu]);
    }
    pts.push(pts[0].slice());
    return pts;
  }
  // The analytic extremum of an ellipse along the axes: |mu_j| + sqrt(Sigma_jj) (section 14 item 1)
  function ellipseReach(mean, sigma) {
    return Math.max(Math.abs(mean[0]) + Math.sqrt(sigma[0][0]), Math.abs(mean[1]) + Math.sqrt(sigma[1][1]));
  }
  function vacuumCircle() { return ellipse([0, 0], [[VACUUM_VARIANCE, 0], [0, VACUUM_VARIANCE]]); }
  const VACUUM_CIRCLE = Object.freeze(vacuumCircle().map(q => Object.freeze(q)));

  // The flow arrows: velocity M x + c at the 81 grid points, scaled so that the longest is 0.6
  function flowArrows(delta, g, fRe, fIm) {
    const M = flowMatrix(delta, g), c = driveVector(fRe, fIm), field = [];
    let longest = 0;
    for (const y of ARROW_GRID) for (const x of ARROW_GRID) {
      const vx = M[0][0] * x + M[0][1] * y + c[0], vy = M[1][0] * x + M[1][1] * y + c[1];
      field.push([x, y, vx, vy]);
      longest = Math.max(longest, Math.hypot(vx, vy));
    }
    if (!(longest > 1e-12)) return { arrows: [], longest: 0, scale: 0 };
    const scale = ARROW_LONGEST / longest;
    return { arrows: field.map(([x, y, vx, vy]) => [x, y, x + scale * vx, y + scale * vy]), longest, scale };
  }

  function computeSingle(p) {
    const input = singleInput(p), now = evolveSingle(p, input, p.t);
    const path = [];
    for (let k = 0; k < PATH_POINTS; k++) {
      const tk = k === PATH_POINTS - 1 ? p.t : p.t * k / (PATH_POINTS - 1);
      path.push(k === PATH_POINTS - 1 ? now.mean.slice() : evolveSingle(p, input, tk).mean);
    }
    const pr = principal(now.sigma);
    const values = {
      meanX: now.mean[0], meanY: now.mean[1], varX: now.sigma[0][0], varY: now.sigma[1][1],
      covXY: now.sigma[0][1], varMin: pr.minor, varMax: pr.major,
      squeezeDb: 10 * Math.log10(4 * pr.minor), area: 4 * Math.sqrt(pr.det),
      meanN: now.sigma[0][0] + now.sigma[1][1] + now.mean[0] ** 2 + now.mean[1] ** 2 - 0.5
    };
    const reach = Math.max(ellipseReach(now.mean, now.sigma), ellipseReach(input.mean, input.sigma));
    const pathReach = path.reduce((m, q) => Math.max(m, Math.abs(q[0]), Math.abs(q[1])), 0);
    const flow = flowArrows(p.delta, p.g, p['f-re'], p['f-im']);
    return {
      input, now, values, regime: now.regime, rate: now.rate,
      frame: { reach, pathReach, outside: reach > FRAME[1] + GUARD || pathReach > FRAME[1] + GUARD },
      plots: {
        'phase-plane': {
          arrows: flow.arrows, arrowScale: flow.scale, path,
          now: ellipse(now.mean, now.sigma), start: ellipse(input.mean, input.sigma), vacuum: VACUUM_CIRCLE
        }
      }
    };
  }

  // ---------------------------------------------------------------------------
  // Two modes: equation 10.27 and the logarithmic negativity of equation 10.28
  // ---------------------------------------------------------------------------

  // Heisenberg map of the beam splitter, R^dagger(theta, phi) (a, b) R(theta, phi) =
  // [[c, -e^{i phi} s], [e^{-i phi} s, c]] (a, b), c = cos(theta/2), s = sin(theta/2) (A38 step 2),
  // on (X_a, Y_a, X_b, Y_b) with a = X_a + i Y_a, b = X_b + i Y_b, u = cos phi, v = sin phi.
  function splitterMap(theta, phi) {
    const c = Math.cos(theta / 2), s = Math.sin(theta / 2), u = Math.cos(phi), v = Math.sin(phi);
    return [[c, 0, -s * u, s * v], [0, c, -s * v, -s * u], [s * u, s * v, c, 0], [-s * v, s * u, 0, c]];
  }
  // Heisenberg map of the two-mode squeezer with real zeta = r (equation 10.19 at phi = 0):
  // a -> cosh(r) a - sinh(r) b^dagger, b -> cosh(r) b - sinh(r) a^dagger.
  function squeezerMap(r) {
    const ch = Math.cosh(r), sh = Math.sinh(r);
    return [[ch, 0, -sh, 0], [0, ch, 0, sh], [-sh, 0, ch, 0], [0, sh, 0, ch]];
  }
  function twoModeMap(r, theta, phi) { return matmul(splitterMap(theta, phi), squeezerMap(r)); }

  function twoInput(p) {
    const a = singleInput(p), v = VACUUM_VARIANCE;
    return {
      mean: [a.mean[0], a.mean[1], 0, 0],
      sigma: [[a.sigma[0][0], a.sigma[0][1], 0, 0], [a.sigma[1][0], a.sigma[1][1], 0, 0], [0, 0, v, 0], [0, 0, 0, v]],
      // det Sigma = det Sigma(0), since det S = 1 for a symplectic S (A38 step 2)
      det: (a.sigma[0][0] * a.sigma[1][1] - a.sigma[0][1] * a.sigma[1][0]) * v * v
    };
  }

  // The logarithmic negativity by equation 10.28. Partial transposition flips Y_b, which changes
  // the sign of det Sigma_ab. The radicand D^2 - 4 det Sigma, with D = det A + det B - 2 det C
  // (A = Sigma_a, B = Sigma_b, C = Sigma_ab), is evaluated in its equal form
  //   (det A - det B)^2 + 4 [T - det C (det A + det B)],  T = tr(A J C J B J C^T J),
  // from det Sigma = det A det B + (det C)^2 - T, and clipped at 0. Written as D^2 - 4 det Sigma it
  // cancels two numbers near 1/64 for every pure product state (the 50-50 splitter after the
  // squeezer, a split coherent state), and its square root turns the rounding into an error of
  // about 1e-9 in nu_-^2 and 2e-8 in E_N; in this form the radicand of a product state is of the
  // order of the rounding squared. Then nu_-^2 = 2 det Sigma / (D + sqrt(radicand)), which equals
  // (1/2)[D - sqrt(radicand)] without its cancellation where nu_- is small; det Sigma is det Sigma(0)
  // (det S = 1).
  const J2 = Object.freeze([Object.freeze([0, 1]), Object.freeze([-1, 0])]);
  function logNegativity(sigma, det) {
    const d2 = (i, j, k, l) => sigma[i][k] * sigma[j][l] - sigma[i][l] * sigma[j][k];
    const detA = d2(0, 1, 0, 1), detB = d2(2, 3, 2, 3), detAB = d2(0, 1, 2, 3);
    const A = [[sigma[0][0], sigma[0][1]], [sigma[1][0], sigma[1][1]]];
    const B = [[sigma[2][2], sigma[2][3]], [sigma[3][2], sigma[3][3]]];
    const C = [[sigma[0][2], sigma[0][3]], [sigma[1][2], sigma[1][3]]];
    const P = matmul(matmul(matmul(matmul(matmul(matmul(matmul(A, J2), C), J2), B), J2), transpose(C)), J2);
    const T = P[0][0] + P[1][1];
    const D = detA + detB - 2 * detAB;
    const radicand = Math.max(0, (detA - detB) ** 2 + 4 * (T - detAB * (detA + detB)));
    const nu = Math.sqrt(2 * det / (D + Math.sqrt(radicand)));
    return { nuMinus: nu, tildeDelta: D, radicand, invariantT: T, detA, detB, detAB, value: Math.max(0, -Math.log2(4 * nu)) };
  }

  const block = (sigma, i, j) => [[sigma[i][i], sigma[i][j]], [sigma[j][i], sigma[j][j]]];

  function computeTwo(p) {
    const input = twoInput(p);
    const SB = splitterMap(p.theta, p.phi), ST = squeezerMap(p.r), S = matmul(SB, ST);
    const mean = matvec(S, input.mean), sigma = congruence(S, input.sigma);
    const en = logNegativity(sigma, input.det);
    const varXp = 0.5 * (sigma[0][0] + sigma[2][2] + 2 * sigma[0][2]);
    const varXm = 0.5 * (sigma[0][0] + sigma[2][2] - 2 * sigma[0][2]);
    const varYp = 0.5 * (sigma[1][1] + sigma[3][3] + 2 * sigma[1][3]);
    const varYm = 0.5 * (sigma[1][1] + sigma[3][3] - 2 * sigma[1][3]);
    const values = {
      nA: sigma[0][0] + sigma[1][1] + mean[0] ** 2 + mean[1] ** 2 - 0.5,
      nB: sigma[2][2] + sigma[3][3] + mean[2] ** 2 + mean[3] ** 2 - 0.5,
      varXp, varXm, varYp, varYm, epr: 2 * varXp + 2 * varYm,
      purityA: 1 / (4 * Math.sqrt(en.detA)), logNeg: en.value, nuMinus: en.nuMinus
    };
    const planes = {
      'x-plane': { mean: [mean[0], mean[2]], sigma: block(sigma, 0, 2), inMean: [input.mean[0], input.mean[2]], inSigma: block(input.sigma, 0, 2) },
      'y-plane': { mean: [mean[1], mean[3]], sigma: block(sigma, 1, 3), inMean: [input.mean[1], input.mean[3]], inSigma: block(input.sigma, 1, 3) }
    };
    let reach = 0;
    for (const q of Object.values(planes)) reach = Math.max(reach, ellipseReach(q.mean, q.sigma), ellipseReach(q.inMean, q.inSigma));
    const plots = {};
    for (const [id, q] of Object.entries(planes)) {
      plots[id] = { now: ellipse(q.mean, q.sigma), start: ellipse(q.inMean, q.inSigma), vacuum: VACUUM_CIRCLE, diagonals: DIAGONALS };
    }
    return { input, S, SB, ST, mean, sigma, logNegativity: en, values, planes, frame: { reach, pathReach: 0, outside: reach > FRAME[1] + GUARD }, plots };
  }
  const DIAGONALS = Object.freeze([Object.freeze([[FRAME[0], FRAME[0]], [FRAME[1], FRAME[1]]]), Object.freeze([[FRAME[0], FRAME[1]], [FRAME[1], FRAME[0]]])]);

  // ---------------------------------------------------------------------------
  // Operations, one press at a time: the maps of equation 10.25 composed by equation 10.26
  // (plan section 22, Amir's request of 2026-12-02)
  // ---------------------------------------------------------------------------

  // The rotation e^{-i varphi a^dagger a}: equation 10.6 at delta t = varphi, clockwise for varphi > 0
  function rotationMatrix(varphi) {
    const c = Math.cos(varphi), s = Math.sin(varphi);
    return [[c, s], [-s, c]];
  }
  // The squeeze S(|xi| e^{2i chi}): S_rot(-chi) diag(e^{-|xi|}, e^{|xi|}) S_rot(chi) multiplied out;
  // it compresses X_chi = X cos chi + Y sin chi by e^{-|xi|}
  function squeezeMatrix(xi, chi) {
    const ch = Math.cosh(xi), sh = Math.sinh(xi), c2 = Math.cos(2 * chi), s2 = Math.sin(2 * chi);
    return [[ch - sh * c2, -sh * s2], [-sh * s2, ch + sh * c2]];
  }
  const OP_FIELDS = Object.freeze({
    squeeze: Object.freeze({ xi: 'xi', chi: 'chi' }),
    displace: Object.freeze({ re: 'beta-re', im: 'beta-im' }),
    rotate: Object.freeze({ varphi: 'varphi' })
  });
  // One press: the operation with the amounts on its knobs now
  function operation(kind, values = {}) {
    if (!OP_KINDS.includes(kind)) throw new RangeError(`Unknown operation ${kind}`);
    const p = parameters(values), op = { kind };
    for (const [field, id] of Object.entries(OP_FIELDS[kind])) op[field] = p[id];
    return Object.freeze(op);
  }
  // A list of presses, checked and clamped like the knobs
  function checkOps(ops) {
    if (!Array.isArray(ops)) throw new TypeError('ops must be an array');
    if (ops.length > MAX_OPS) throw new RangeError(`At most ${MAX_OPS} operations`);
    return ops.map(op => {
      if (op === null || typeof op !== 'object' || !OP_KINDS.includes(op.kind)) throw new RangeError(`Unknown operation ${op && op.kind}`);
      const out = { kind: op.kind };
      for (const [field, id] of Object.entries(OP_FIELDS[op.kind])) {
        const v = op[field];
        if (typeof v !== 'number' || !Number.isFinite(v)) throw new TypeError(`${op.kind} ${field} must be a finite number`);
        const [lo, hi] = RANGES[id];
        out[field] = Math.min(hi, Math.max(lo, v));
      }
      return out;
    });
  }
  // Equation 10.25: the matrix S and the vector d of one press
  function opMap(op) {
    if (op.kind === 'squeeze') return { S: squeezeMatrix(op.xi, op.chi), d: [0, 0] };
    if (op.kind === 'displace') return { S: [[1, 0], [0, 1]], d: [op.re, op.im] };
    return { S: rotationMatrix(op.varphi), d: [0, 0] };
  }
  function applyOp(state, op) {
    const { S, d } = opMap(op), m = matvec(S, state.mean);
    return { mean: [m[0] + d[0], m[1] + d[1]], sigma: congruence(S, state.sigma) };
  }
  // The input and the state after each press
  function runSequence(input, ops) {
    const steps = [{ mean: input.mean.slice(), sigma: input.sigma.map(row => row.slice()) }];
    for (const op of ops) steps.push(applyOp(steps[steps.length - 1], op));
    return steps;
  }
  // Equation 10.26: S = S_n ... S_1 and d = sum_k S_n ... S_{k+1} d_k
  function composeOps(ops) {
    let S = [[1, 0], [0, 1]], d = [0, 0];
    for (const op of ops) {
      const step = opMap(op), moved = matvec(step.S, d);
      S = matmul(step.S, S);
      d = [moved[0] + step.d[0], moved[1] + step.d[1]];
    }
    return { S, d };
  }
  // The path of the mean during one press: that operation's own flow, its amount run from 0 to 1
  function opPath(mean, op) {
    const pts = [];
    for (let k = 0; k < OP_PATH_POINTS; k++) {
      const u = k / (OP_PATH_POINTS - 1);
      const part = op.kind === 'squeeze' ? { kind: op.kind, xi: u * op.xi, chi: op.chi }
        : op.kind === 'displace' ? { kind: op.kind, re: u * op.re, im: u * op.im } : { kind: op.kind, varphi: u * op.varphi };
      const { S, d } = opMap(part), m = matvec(S, mean);
      pts.push([m[0] + d[0], m[1] + d[1]]);
    }
    return pts;
  }
  const largest = values => values.reduce((m, v) => Math.max(m, Math.abs(v)), 0);
  const close = (a, b) => {
    const fa = a.flat ? a.flat() : a, fb = b.flat ? b.flat() : b;
    let worst = 0;
    for (let k = 0; k < fa.length; k++) worst = Math.max(worst, Math.abs(fa[k] - fb[k]));
    return worst <= SAME * (1 + Math.max(largest(fa), largest(fb)));
  };
  // The last two presses in the other order: the state they give and whether the two maps commute
  function swapLastTwo(input, ops, now) {
    if (ops.length < 2) return null;
    const a = ops[ops.length - 2], b = ops[ops.length - 1];
    const other = runSequence(input, ops.slice(0, -2).concat([b, a])).pop();
    const A = opMap(a), B = opMap(b);
    const AB = matmul(A.S, B.S), BA = matmul(B.S, A.S);
    const ad = matvec(A.S, B.d), bd = matvec(B.S, A.d);
    const commute = close(AB, BA) && close([ad[0] + A.d[0], ad[1] + A.d[1]], [bd[0] + B.d[0], bd[1] + B.d[1]]);
    return {
      mean: other.mean, sigma: other.sigma, commute,
      sameMean: close(now.mean, other.mean), sameSigma: close(now.sigma, other.sigma),
      displacement: (a.kind === 'displace') !== (b.kind === 'displace')
    };
  }

  function computeOps(p, opsIn) {
    const ops = checkOps(opsIn), input = singleInput(p), steps = runSequence(input, ops), n = ops.length;
    const now = steps[n], before = n ? steps[n - 1] : null;
    const pr = principal(now.sigma);
    const values = {
      meanX: now.mean[0], meanY: now.mean[1], varX: now.sigma[0][0], varY: now.sigma[1][1],
      covXY: now.sigma[0][1], varMin: pr.minor, varMax: pr.major,
      squeezeDb: 10 * Math.log10(4 * pr.minor), purity: 1 / (4 * Math.sqrt(pr.det)),
      meanN: now.sigma[0][0] + now.sigma[1][1] + now.mean[0] ** 2 + now.mean[1] ** 2 - 0.5, count: n
    };
    const paths = ops.map((op, k) => opPath(steps[k].mean, op));
    const drawn = [now, input].concat(n >= 2 ? [before] : []);
    const reach = drawn.reduce((m, q) => Math.max(m, ellipseReach(q.mean, q.sigma)), 0);
    const pathReach = paths.reduce((m, path) => path.reduce((mm, q) => Math.max(mm, Math.abs(q[0]), Math.abs(q[1])), m), 0);
    // the axis X_chi of the next squeeze through the current mean, long enough to cross the frame
    const u = [Math.cos(p.chi), Math.sin(p.chi)], L = 2 * (FRAME[1] - FRAME[0]);
    const axis = [[now.mean[0] - L * u[0], now.mean[1] - L * u[1]], [now.mean[0] + L * u[0], now.mean[1] + L * u[1]]];
    return {
      input, ops, steps, now, before, values, composed: composeOps(ops), swap: swapLastTwo(input, ops, now),
      last: n ? opMap(ops[n - 1]) : null,
      frame: { reach, pathReach, outside: reach > FRAME[1] + GUARD || pathReach > FRAME[1] + GUARD },
      plots: {
        'ops-plane': {
          vacuum: VACUUM_CIRCLE, now: ellipse(now.mean, now.sigma),
          input: n ? ellipse(input.mean, input.sigma) : null,
          previous: n >= 2 ? ellipse(before.mean, before.sigma) : null,
          paths, dots: steps.slice(1).map(q => q.mean.slice()), axis
        }
      }
    };
  }

  // ---------------------------------------------------------------------------
  // Readouts and notes
  // ---------------------------------------------------------------------------

  // Fixed decimals; negatives with U+2212; a value that rounds to zero prints without a sign
  function formatFixed(value, digits) {
    if (!Number.isFinite(value)) return '—';
    const s = Math.abs(value).toFixed(digits);
    if (Number(s) === 0) return s;
    return value < 0 ? MINUS + s : s;
  }

  const READOUT_LABELS = Object.freeze({
    'mean-x': 'Mean of $\\hat X$', 'mean-y': 'Mean of $\\hat Y$',
    'var-x': 'Variance of $\\hat X$', 'var-y': 'Variance of $\\hat Y$',
    'cov-xy': 'Covariance of $\\hat X$ and $\\hat Y$',
    'var-min': 'Smallest variance of any quadrature',
    'squeeze-db': 'Smallest variance against the vacuum\'s, in dB',
    area: 'Ellipse area over the vacuum\'s', 'mean-n': 'Mean number of quanta',
    purity: 'Purity $1/(4\\sqrt{\\det\\Sigma})$',
    'n-a': 'Mean number in mode $a$', 'n-b': 'Mean number in mode $b$',
    'var-xp': 'Variance of $(\\hat X_a+\\hat X_b)/\\sqrt2$', 'var-xm': 'Variance of $(\\hat X_a-\\hat X_b)/\\sqrt2$',
    'var-yp': 'Variance of $(\\hat Y_a+\\hat Y_b)/\\sqrt2$', 'var-ym': 'Variance of $(\\hat Y_a-\\hat Y_b)/\\sqrt2$',
    epr: 'EPR sum $\\mathrm{Var}(\\hat X_a+\\hat X_b)+\\mathrm{Var}(\\hat Y_a-\\hat Y_b)$',
    'purity-a': 'Purity of mode $a$', 'log-neg': 'Logarithmic negativity $E_N$'
  });
  const SINGLE_READOUTS = Object.freeze([
    ['mean-x', 'meanX', 3], ['mean-y', 'meanY', 3], ['var-x', 'varX', 3], ['var-y', 'varY', 3],
    ['var-min', 'varMin', 3], ['squeeze-db', 'squeezeDb', 2], ['area', 'area', 3], ['mean-n', 'meanN', 3]
  ]);
  const OPS_READOUTS = Object.freeze([
    ['mean-x', 'meanX', 3], ['mean-y', 'meanY', 3], ['var-x', 'varX', 3], ['var-y', 'varY', 3], ['cov-xy', 'covXY', 3],
    ['var-min', 'varMin', 3], ['squeeze-db', 'squeezeDb', 2], ['purity', 'purity', 3], ['mean-n', 'meanN', 3]
  ]);
  const TWO_READOUTS = Object.freeze([
    ['n-a', 'nA', 3], ['n-b', 'nB', 3], ['var-xp', 'varXp', 3], ['var-xm', 'varXm', 3], ['var-yp', 'varYp', 3],
    ['var-ym', 'varYm', 3], ['epr', 'epr', 3], ['purity-a', 'purityA', 3], ['log-neg', 'logNeg', 3]
  ]);
  function readouts(panel, values) {
    return (panel === 'ops' ? OPS_READOUTS : panel === 'single' ? SINGLE_READOUTS : TWO_READOUTS).map(([id, key, digits]) =>
      ({ id, label: READOUT_LABELS[id], value: formatFixed(values[key], digits) }));
  }

  // Each note is true of the displayed state (thresholds 1e-9 guard rounding)
  function notes(p, result) {
    const out = [];
    if (p.panel === 'ops') {
      const v = result.values, swap = result.swap;
      if (!v.count) out.push('l');
      if (v.varMin < VACUUM_VARIANCE - GUARD) out.push(inputIsPure(p) ? 'e' : 'p');
      // the swap notes, each exact: two maps that commute give the same state in either order; a
      // displacement that does not commute with the other map, S beta != beta, leaves the same
      // covariance and moves the mean; two linear maps that do not commute are named only when
      // their covariances differ
      if (swap) {
        if (swap.commute) out.push('o');
        else if (swap.displacement) out.push('m');
        else if (!swap.sameSigma) out.push('n');
      }
      if (v.count >= MAX_OPS) out.push('q');
    } else if (p.panel === 'single') {
      const g = Math.abs(p.g), d = Math.abs(p.delta), regime = result.regime;
      if (regime === 'squeeze') out.push('a');
      else if (regime === 'rotate' && g > 0) out.push('b');
      else if (regime === 'threshold' && g > 0) out.push('c');
      if (g === 0 && d > 0) out.push('d');
      if (result.values.varMin < VACUUM_VARIANCE - GUARD) out.push('e');
    } else {
      const v = result.values, pure = inputIsPure(p), entangled = v.logNeg > EN_GUARD;
      if (entangled) out.push('g');
      if (v.epr < 1 - GUARD) out.push('h');
      if (v.purityA < 1 - GUARD && !entangled) out.push('i');
      if (pure && p.r > 0 && !entangled) out.push('j');
      if (pure && entangled) out.push('k');
    }
    if (result.frame.outside) out.splice(p.panel === 'two' ? 0 : out.length, 0, 'f');
    return out;
  }

  // ---------------------------------------------------------------------------
  // The equation display (section 13 item 15): the m9 stateDefinition pattern, through ctx.tex
  // ---------------------------------------------------------------------------

  const round2 = v => Math.round(Math.abs(v) * 100) / 100;
  // At most two decimals, no trailing zeros, no negative zero (TeX's "-" renders a minus sign)
  function texNumber(v) {
    const m = round2(v);
    return m === 0 ? '0' : (v < 0 ? '-' : '') + String(m);
  }
  function texComplex(re, im) {
    const R = round2(re), I = round2(im);
    const imag = I === 1 ? 'i' : String(I) + 'i';
    if (!R && !I) return '0';
    if (!I) return (re < 0 ? '-' : '') + String(R);
    if (!R) return (im < 0 ? '-' : '') + imag;
    return (re < 0 ? '-' : '') + String(R) + (im < 0 ? '-' : '+') + imag;
  }
  // A reduced fraction of pi on the control's grid (pi/den), else two decimals
  function texPi(x, den) {
    const k = Math.round(x * den / PI);
    if (Math.abs(x - k * PI / den) > 1e-9) return texNumber(x);
    if (k === 0) return '0';
    const gcd = (a, b) => (b ? gcd(b, a % b) : a), q = gcd(k, den), num = k / q, d = den / q;
    if (d === 1) return num === 1 ? '\\pi' : `${num}\\pi`;
    return `\\tfrac{${num === 1 ? '' : num}\\pi}{${d}}`;
  }
  function texEquals(value) {
    const shown = texNumber(value);
    return (Math.abs(Number(shown) - value) <= 1e-12 ? '=' : '\\approx') + shown;
  }
  // The terms of H/hbar with the current values; zero terms omitted, signs at the joins
  function hamiltonianTex(p) {
    const terms = [];
    const d = round2(p.delta);
    if (d) terms.push([p.delta < 0, (d === 1 ? '' : `${d}\\,`) + '\\hat a^\\dagger\\hat a']);
    const fr = round2(p['f-re']), fi = round2(p['f-im']);
    if (fr && fi) {
      terms.push([false, `(${texComplex(p['f-re'], -p['f-im'])})\\,\\hat a`]);
      terms.push([false, `(${texComplex(p['f-re'], p['f-im'])})\\,\\hat a^\\dagger`]);
    } else if (fr) {
      terms.push([p['f-re'] < 0, `${fr}\\,\\hat a`]);
      terms.push([p['f-re'] < 0, `${fr}\\,\\hat a^\\dagger`]);
    } else if (fi) {
      const m = fi === 1 ? 'i' : `${fi}i`;
      terms.push([p['f-im'] > 0, `${m}\\,\\hat a`]);          // f^* = -i Im f
      terms.push([p['f-im'] < 0, `${m}\\,\\hat a^\\dagger`]);
    }
    const g = round2(p.g);
    if (g) terms.push([p.g < 0, `\\tfrac{i}{2}\\,(${g})\\,(\\hat a^2-\\hat a^{\\dagger2})`]);
    if (!terms.length) return '0';
    return terms.map(([negative, body], k) => (negative ? '-' : k ? '+' : '') + body).join('');
  }
  function inputTex(p, two, rhoName, sigName) {
    const rho = rhoName || (two ? '\\hat\\rho_a' : '\\hat\\rho(0)'), sig = sigName || (two ? '\\Sigma_a(0)' : '\\Sigma(0)');
    switch (p.state) {
      case 'vacuum': return `${rho}=|0\\rangle\\langle0|`;
      case 'coherent': return `${rho}=|\\alpha\\rangle\\langle\\alpha|,\\quad\\alpha=${texComplex(p['alpha-re'], p['alpha-im'])}`;
      case 'thermal': return `${rho}=\\sum_n\\frac{\\bar n^n}{(\\bar n+1)^{n+1}}|n\\rangle\\langle n|,\\quad\\bar n=${texNumber(p.nbar)}`;
      default: return `${sig}=\\tfrac14\\,\\mathrm{diag}(e^{-2s},e^{2s}),\\quad s=${texNumber(p.s)}`;
    }
  }
  // Operations: a multiple of pi on the grid pi/den written with a slash (for exponents and
  // subscripts), else two decimals; the sign kept apart for the caller
  function piSlash(x, den) {
    const k = Math.round(Math.abs(x) * den / PI);
    if (Math.abs(Math.abs(x) - k * PI / den) > 1e-9) return String(round2(x));
    if (k === 0) return '0';
    const gcd = (a, b) => (b ? gcd(b, a % b) : a), q = gcd(k, den), num = k / q, d = den / q;
    const top = num === 1 ? '\\pi' : `${num}\\pi`;
    return d === 1 ? top : `${top}/${d}`;
  }
  // The quadrature X_chi of the module's definition, chi taken modulo pi (X_{chi + pi} = -X_chi)
  function quadratureTex(chi) {
    let c = chi % PI; if (c < 0) c += PI;
    if (Math.abs(c) < 1e-9 || Math.abs(c - PI) < 1e-9) return '\\hat X';
    if (Math.abs(c - PI / 2) < 1e-9) return '\\hat Y';
    return `\\hat X_{${piSlash(c, 12)}}`;
  }
  // Three decimals, a TeX minus, no negative zero (matrices and vectors of the display)
  function tex3(v) {
    const s = Math.abs(v).toFixed(3);
    return Number(s) === 0 ? s : (v < 0 ? '-' : '') + s;
  }
  const vecTex = r => `(${tex3(r[0])},\\,${tex3(r[1])})`;
  const matTex = A => `\\begin{pmatrix}${tex3(A[0][0])}&${tex3(A[0][1])}\\\\${tex3(A[1][0])}&${tex3(A[1][1])}\\end{pmatrix}`;
  // The operator of one press, in the module's notation: S(xi) with xi = |xi| e^{2 i chi}, D(beta),
  // e^{-i varphi a^dagger a}
  function opTex(op) {
    if (op.kind === 'squeeze') {
      let two = (2 * op.chi) % (2 * PI); if (Math.abs(two - 2 * PI) < 1e-9) two = 0;
      const phase = piSlash(two, 12);
      return `\\hat S(${texNumber(op.xi)}${phase === '0' || !round2(op.xi) ? '' : `\\,e^{i${phase}}`})`;
    }
    if (op.kind === 'displace') return `\\hat D(${texComplex(op.re, op.im)})`;
    const mag = piSlash(op.varphi, 12), neg = op.varphi < 0 && mag !== '0';
    const body = mag === '0' ? '0' : mag === '\\pi' ? '\\pi' : `(${mag})`;
    return `e^{${neg ? '' : '-'}i${body}\\,\\hat a^\\dagger\\hat a}`;
  }
  // What the press does, in words with inline TeX (the Heisenberg action of equation 10.25)
  function opEffect(op) {
    if (op.kind === 'squeeze' ? !round2(op.xi) : op.kind === 'displace' ? !round2(op.re) && !round2(op.im) : false) return 'leaves the state as it is';
    if (op.kind === 'squeeze') {
      const X = quadratureTex(op.chi), Y = quadratureTex(op.chi + PI / 2), r = texNumber(op.xi);
      return `compresses $${X}$ by $e^{-${r}}$ and stretches $${Y}$ by $e^{${r}}$`;
    }
    if (op.kind === 'displace') return `shifts the mean by $${'(' + texNumber(op.re) + ',\\,' + texNumber(op.im) + ')'}$`;
    const mag = piSlash(op.varphi, 12);
    if (mag === '0') return 'leaves the plane as it is';
    return `turns the plane ${op.varphi > 0 ? 'clockwise' : 'counterclockwise'} by $${mag}$`;
  }
  const OP_NAMES = Object.freeze({ squeeze: 'Squeeze', displace: 'Displace', rotate: 'Rotate' });
  const STATE_NAMES = Object.freeze({ vacuum: 'Vacuum', coherent: 'Coherent state', thermal: 'Thermal state', squeezed: 'Squeezed vacuum' });
  // The list the view prints: the input, then each press with its operator and its action
  function sequenceItems(p, ops) {
    const list = [{ kind: 'input', name: STATE_NAMES[p.state], tex: inputTex(p, false, '\\hat\\rho_0', '\\Sigma_0'), effect: '' }];
    for (const op of ops) list.push({ kind: op.kind, name: OP_NAMES[op.kind], tex: opTex(op), effect: opEffect(op) });
    return list;
  }
  function opsDefinition(p, result) {
    const ops = result.ops, n = ops.length, lines = [inputTex(p, false, '\\hat\\rho_0', '\\Sigma_0')];
    if (!n) lines.push('\\hat\\rho=\\hat\\rho_0');
    else {
      // short lines (measured in Chrome at the display's 14 px: at most about 270 px for three-digit
      // values), so that the display fits the 278 px of a 360 px phone: the product of at most two
      // presses, the last press's map as in equation 10.25, then the means and the covariance
      // before the last press and, on the next line, after it
      const last = ops[n - 1], map = result.last;
      lines.push('\\hat\\rho=\\hat U\\hat\\rho_0\\hat U^\\dagger');
      if (n <= 2) lines.push(`\\hat U=${ops.map(opTex).reverse().join('\\,')}`);
      else lines.push(`\\hat U=\\hat U_{${n}}\\cdots\\hat U_{1}`, `\\hat U_{${n}}=${opTex(last)}`);
      lines.push(last.kind === 'displace'
        ? `S_{${n}}=I,\\quad\\mathbf d_{${n}}=(${texNumber(map.d[0])},\\,${texNumber(map.d[1])})`
        : `S_{${n}}=${matTex(map.S)},\\quad\\mathbf d_{${n}}=0`);
      lines.push(`\\mathbf r:\\ ${vecTex(result.before.mean)}`, `\\mapsto${vecTex(result.now.mean)}`);
      lines.push(`\\Sigma:\\ ${matTex(result.before.sigma)}`, `\\mapsto${matTex(result.now.sigma)}`);
    }
    return {
      panel: 'ops', title: n ? `Operations: the input, the ${n === 1 ? 'press' : `${n} presses`} and the last step` : 'Operations: the input',
      tex: `\\begin{gathered}${lines.join('\\\\')}\\end{gathered}`
    };
  }
  function definition(p, result) {
    if (p.panel === 'ops') return opsDefinition(p, result || computeOps(p, []));
    if (p.panel === 'single') {
      const regime = regimeOf(p.delta, p.g), q = p.g * p.g - p.delta * p.delta;
      let tail = '';
      if (regime === 'squeeze') tail = ',\\qquad\\kappa=\\sqrt{g^2-\\delta^2}' + texEquals(Math.sqrt(q));
      else if (regime === 'rotate') tail = ',\\qquad\\omega=\\sqrt{\\delta^2-g^2}' + texEquals(Math.sqrt(-q));
      else if (p.g !== 0) tail = ',\\qquad|g|=|\\delta|\\ \\text{(threshold)}';
      return {
        panel: 'single', title: 'One mode: the Hamiltonian, the input and the time',
        tex: `\\begin{gathered}\\hat H/\\hbar=${hamiltonianTex(p)}\\\\${inputTex(p, false)}\\\\t=${texNumber(p.t)}${tail}\\end{gathered}`
      };
    }
    return {
      panel: 'two', title: 'Two modes: the squeezer, then the splitter',
      tex: '\\begin{gathered}\\hat\\rho_{\\mathrm{out}}=\\hat R(\\theta,\\phi)\\,\\hat R(\\zeta)\\,(\\hat\\rho_a\\otimes|0\\rangle\\langle0|)\\,\\hat R^\\dagger(\\zeta)\\,\\hat R^\\dagger(\\theta,\\phi)\\\\' +
        `${inputTex(p, true)}\\\\\\zeta=r=${texNumber(p.r)},\\qquad\\theta=${texPi(p.theta, 24)},\\qquad\\phi=${texPi(p.phi, 12)}\\end{gathered}`
    };
  }

  // ---------------------------------------------------------------------------
  // One update
  // ---------------------------------------------------------------------------

  // ops: the presses of the operations panel, in order (ignored by the other two panels)
  function compute(params = {}, ops = []) {
    const p = parameters(params);
    const result = p.panel === 'ops' ? computeOps(p, ops) : p.panel === 'single' ? computeSingle(p) : computeTwo(p);
    result.params = p;
    result.panel = p.panel;
    result.pure = inputIsPure(p);
    result.readouts = readouts(p.panel, result.values);
    result.notes = notes(p, result);
    result.note = result.notes.map(id => NOTES[id]).join(' ');
    result.definition = definition(p, result);
    if (p.panel === 'ops') result.sequence = sequenceItems(p, result.ops);
    result.domain = FRAME;
    return result;
  }

  return {
    PI, PANELS, STATES, RANGES, DEFAULTS, FRAME, ELLIPSE_POINTS, PATH_POINTS, ARROW_GRID, ARROW_LONGEST,
    VACUUM_VARIANCE, VACUUM_RADIUS, THRESHOLD, GUARD, EN_GUARD, NOTES, READOUT_LABELS,
    MAX_OPS, OP_PATH_POINTS, OP_KINDS, OP_BUTTONS, START_BUTTONS, SAME,
    rotationMatrix, squeezeMatrix, operation, checkOps, opMap, applyOp, runSequence, composeOps, opPath, swapLastTwo,
    computeOps, opTex, opEffect, sequenceItems, opsDefinition, quadratureTex, piSlash,
    parameters, flowMatrix, driveVector, regimeOf, propagator, singleInput, inputIsPure, evolveSingle,
    principal, ellipse, ellipseReach, flowArrows, computeSingle,
    splitterMap, squeezerMap, twoModeMap, twoInput, logNegativity, computeTwo,
    formatFixed, readouts, notes, texNumber, texComplex, texPi, hamiltonianTex, inputTex, definition, compute
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // Roles (plan/m10.md section 7 and the shared contract of plan/figures-m10.md, as Module 4's lab
  // coherent-phase-space): the state at time t plot-primary, solid, 2 px; the state at the start
  // plot-input, dashed 6 4; the vacuum's circle plot-reference, dotted 2 3, 1.5 px; the path of the
  // mean plot-accent, solid, 1.5 px; the flow arrows plot-tertiary, 1 px, heads at most 5 px; the
  // diagonals plot-bound, long dashes 12 5, 1 px. The engine's plots widen one axis to keep equal
  // scales in a wide rectangle, so the three frames are this view's own square SVG, drawn in CSS
  // pixels at the measured width (text stays 12 px), on the fixed domain [-4, 4]^2 (section 13
  // item 6) and clipped at the frame (section 14 item 1).
  // Operations panel (plan section 22, Amir's request of 2026-12-02): the buttons under Start from
  // set the input and clear the list; Squeeze, Displace and Rotate append one press with the
  // amounts on their knobs; Undo drops the last press and Reset all of them. The list is this
  // view's own state: the SDK's state restores card parameters only, so the list is not kept
  // across a reload. Its frame adds the state before the last press (plot-primary, faint,
  // dash-dot 8 3 2 3), the path of the mean through each press with a dot after it (plot-accent)
  // and the axis of the next squeeze through the mean (plot-bound, long dashes 12 5, 1 px).
  const SVG_NS = 'http://www.w3.org/2000/svg';
  const MINUS = '−';
  const PAINT = Object.freeze({
    primary: 'var(--plot-primary)', input: 'var(--plot-input)', reference: 'var(--plot-reference)',
    accent: 'var(--plot-accent)', tertiary: 'var(--plot-tertiary)', bound: 'var(--plot-bound)',
    muted: 'var(--muted)', text: 'var(--text)'
  });
  const STYLE = Object.freeze({
    flow: { paint: PAINT.tertiary, width: 1, dash: null },
    path: { paint: PAINT.accent, width: 1.5, dash: null },
    now: { paint: PAINT.primary, width: 2, dash: null },
    start: { paint: PAINT.input, width: 1.5, dash: '6 4' },
    vacuum: { paint: PAINT.reference, width: 1.5, dash: '2 3' },
    diagonal: { paint: PAINT.bound, width: 1, dash: '12 5' },
    previous: { paint: PAINT.primary, width: 1.5, dash: '8 3 2 3', opacity: 0.5 },
    steps: { paint: PAINT.accent, width: 1.5, dash: null },
    axis: { paint: PAINT.bound, width: 1, dash: '12 5' }
  });
  const DOT_RADIUS = 3;
  const HEAD = 5, HEAD_ANGLE = 0.45;
  const TICKS = [-4, -2, 0, 2, 4];
  const DEFAULT_WIDTH = 320, MIN_WIDTH = 240, MAX_WIDTH = 460;
  const CELL_FLEX = '1 1 max(300px, calc(50% - 9px))';
  // The frames of each panel, in DOM order, with their legends (each label names its line style)
  const FRAMES = Object.freeze({
    'ops-plane': {
      panel: 'ops', title: 'Phase space after the operations', axes: [['x', ''], ['y', '']],
      keys: [['now', 'state now (solid)'], ['previous', 'before the last press (faint dash-dot)'], ['start', 'input (dashed)'],
        ['steps', 'path of the mean, a dot per press'], ['axis', 'next squeeze axis (long dashes)'], ['vacuum', 'vacuum (dotted)']]
    },
    'phase-plane': {
      panel: 'single', title: 'Phase space of one mode', axes: [['x', ''], ['y', '']],
      keys: [['flow', 'flow (arrows)'], ['path', 'path of the mean (thin solid)'], ['now', 'state at t (solid)'],
        ['start', 'state at 0 (dashed)'], ['vacuum', 'vacuum (dotted)']]
    },
    'x-plane': {
      panel: 'two', title: 'X quadratures of the two modes', axes: [['x', 'a'], ['x', 'b']],
      keys: [['diagonal', 'diagonals (long dashes)'], ['now', 'output (solid)'], ['start', 'input (dashed)'], ['vacuum', 'vacuum (dotted)']]
    },
    'y-plane': {
      panel: 'two', title: 'Y quadratures of the two modes', axes: [['y', 'a'], ['y', 'b']],
      keys: [['diagonal', 'diagonals (long dashes)'], ['now', 'output (solid)'], ['start', 'input (dashed)'], ['vacuum', 'vacuum (dotted)']]
    }
  });
  const PANEL_FRAMES = Object.freeze({ ops: ['ops-plane'], single: ['phase-plane'], two: ['x-plane', 'y-plane'] });
  // The operations panel's own rules: plain class names, buttons at the engine's size, the
  // chosen input marked as the segmented controls mark theirs, and no toolbar in print
  const OPS_CSS = '.gops-toolbar{flex:1 1 100%;min-width:0;display:flex;flex-direction:column;gap:8px;padding:6px 6px 2px}'
    + '.gops-row{display:flex;flex-wrap:wrap;align-items:center;gap:6px}'
    + '.gops-row-label{font-size:12px;color:var(--muted);min-width:72px}'
    + '.gops-toolbar button{font-size:13px;padding:5px 11px}'
    + '.gops-toolbar button[aria-pressed=true]{background:var(--teal);border-color:var(--teal);color:var(--panel);font-weight:600}'
    + '.gops-next{margin:0;font-size:12px;line-height:1.7;color:var(--muted);overflow-wrap:anywhere}'
    + '.gops-list{font-size:13px;line-height:1.6;padding:12px 6px 0;min-width:0}'
    + '.gops-list strong{display:block;font-size:12px;font-weight:500;color:var(--muted);margin-bottom:4px}'
    + '.gops-list ol{margin:0;padding-left:26px}'
    + '.gops-list li{margin:3px 0;overflow-wrap:anywhere}'
    + '.gops-list li.gops-last{font-weight:600}'
    + '.gops-op{font-weight:600}'
    + '@media print{.gops-toolbar{display:none}}';

  const fmt = v => String(Math.round(v * 10) / 10);
  const tick = v => (v < 0 ? MINUS + String(-v) : String(v));
  const dashAttr = style => (style.dash ? ` stroke-dasharray="${style.dash}"` : '');
  const strokeAttrs = style => `fill="none" stroke="${style.paint}" stroke-width="${style.width}"${dashAttr(style)}${style.opacity ? ` stroke-opacity="${style.opacity}"` : ''}`;

  // A square frame in CSS pixels for a measured width, with room for the ticks and axis labels
  function frameLayout(width) {
    const w = Math.max(MIN_WIDTH, Math.min(MAX_WIDTH, Math.round(Number(width) || DEFAULT_WIDTH)));
    const left = 44, right = 14, top = 10, side = w - left - right;
    return { width: w, height: top + side + 46, left, right, top, side, bottom: top + side };
  }
  function scales(domain, L) {
    const [lo, hi] = domain, span = hi - lo;
    return { X: x => L.left + (x - lo) / span * L.side, Y: y => L.top + (hi - y) / span * L.side, span };
  }
  // An italic letter with an optional lowered subscript
  function axisLabel([letter, sub], x, y, anchor) {
    const subscript = sub ? `<tspan dy="4" style="font-size:12px">${sub}</tspan>` : '';
    return `<text x="${fmt(x)}" y="${fmt(y)}" text-anchor="${anchor}" style="font-size:14px"><tspan font-style="italic">${letter}</tspan>${subscript}</text>`;
  }

  // The static part of a frame: clip region, grid, ticks, axis labels and the frame's border
  function frameStatic(id, domain, L, uid) {
    const { X, Y } = scales(domain, L), spec = FRAMES[id];
    let s = `<defs><clipPath id="${uid}-clip"><rect x="${L.left}" y="${L.top}" width="${L.side}" height="${L.side}"/></clipPath></defs>`;
    s += '<g class="plot-axis">';
    for (const t of TICKS) {
      const x = fmt(X(t)), y = fmt(Y(t));
      s += `<path d="M${x} ${L.top}V${L.bottom}" class="plot-grid" fill="none"/><path d="M${L.left} ${y}H${L.left + L.side}" class="plot-grid" fill="none"/>`;
      s += `<text x="${x}" y="${L.bottom + 18}" text-anchor="middle" style="font-size:12px">${tick(t)}</text>`;
      s += `<text x="${L.left - 8}" y="${fmt(Y(t) + 4)}" text-anchor="end" style="font-size:12px">${tick(t)}</text>`;
    }
    s += axisLabel(spec.axes[0], L.left + L.side / 2, L.bottom + 38, 'middle');
    s += axisLabel(spec.axes[1], 12, L.top + L.side / 2 + 4, 'middle');
    s += '</g>';
    return s;
  }
  function border(L) {
    return `<rect x="${L.left}" y="${L.top}" width="${L.side}" height="${L.side}" fill="none" stroke="${PAINT.muted}" stroke-width="1"/>`;
  }
  const polyline = (pts, X, Y) => 'M' + pts.map(p => fmt(X(p[0])) + ' ' + fmt(Y(p[1]))).join('L');

  // The operations frame, back to front: vacuum, input, the state before the last press, the next
  // squeeze's axis, the path of the mean with a dot after each press, the state now
  function opsData(data, X, Y) {
    let s = `<path data-series="vacuum" d="${polyline(data.vacuum, X, Y)}Z" ${strokeAttrs(STYLE.vacuum)}/>`;
    if (data.input) s += `<path data-series="start" d="${polyline(data.input, X, Y)}Z" ${strokeAttrs(STYLE.start)}/>`;
    if (data.previous) s += `<path data-series="previous" d="${polyline(data.previous, X, Y)}Z" ${strokeAttrs(STYLE.previous)}/>`;
    s += `<path data-series="axis" d="${polyline(data.axis, X, Y)}" ${strokeAttrs(STYLE.axis)}/>`;
    if (data.paths.length) s += `<path data-series="steps" d="${data.paths.map(path => polyline(path, X, Y)).join('')}" ${strokeAttrs(STYLE.steps)}/>`;
    if (data.dots.length) s += `<g data-series="dots" fill="${STYLE.steps.paint}" stroke="none">${data.dots.map(([x, y]) => `<circle cx="${fmt(X(x))}" cy="${fmt(Y(y))}" r="${DOT_RADIUS}"/>`).join('')}</g>`;
    s += `<path data-series="now" d="${polyline(data.now, X, Y)}Z" ${strokeAttrs(STYLE.now)}/>`;
    return s;
  }

  // The data of one frame, inside the clip region, back to front
  function frameData(id, data, domain, L, uid) {
    const { X, Y } = scales(domain, L);
    let s = `<g class="plot-series" clip-path="url(#${uid}-clip)" data-layer="data">`;   // plot-series: the harness's marker for drawn model curves
    if (id === 'ops-plane') return s + opsData(data, X, Y) + '</g>';
    if (data.arrows && data.arrows.length) {
      let d = '';
      for (const [x0, y0, x1, y1] of data.arrows) {
        const a = X(x0), b = Y(y0), c = X(x1), e = Y(y1), len = Math.hypot(c - a, e - b);
        if (!(len > 0.5)) continue;
        const h = Math.min(HEAD, 0.35 * len), ang = Math.atan2(e - b, c - a);
        d += `M${fmt(a)} ${fmt(b)}L${fmt(c)} ${fmt(e)}M${fmt(c - h * Math.cos(ang - HEAD_ANGLE))} ${fmt(e - h * Math.sin(ang - HEAD_ANGLE))}L${fmt(c)} ${fmt(e)}L${fmt(c - h * Math.cos(ang + HEAD_ANGLE))} ${fmt(e - h * Math.sin(ang + HEAD_ANGLE))}`;
      }
      if (d) s += `<path data-series="flow" d="${d}" ${strokeAttrs(STYLE.flow)}/>`;
    }
    if (data.diagonals) s += `<path data-series="diagonals" d="${data.diagonals.map(seg => polyline(seg, X, Y)).join('')}" ${strokeAttrs(STYLE.diagonal)}/>`;
    s += `<path data-series="vacuum" d="${polyline(data.vacuum, X, Y)}Z" ${strokeAttrs(STYLE.vacuum)}/>`;
    s += `<path data-series="start" d="${polyline(data.start, X, Y)}Z" ${strokeAttrs(STYLE.start)}/>`;
    if (data.path) s += `<path data-series="path" d="${polyline(data.path, X, Y)}" ${strokeAttrs(STYLE.path)}/>`;
    s += `<path data-series="now" d="${polyline(data.now, X, Y)}Z" ${strokeAttrs(STYLE.now)}/>`;
    s += '</g>';
    return s;
  }

  // Legend swatches: fixed pixel size (the engine's .study-plot svg rule would stretch them), 28 units for the
  // long-dashed diagonals so that two dashes show (page read M10-P02).
  function swatchWidth(kind) { return kind === 'diagonal' || kind === 'axis' || kind === 'previous' ? 28 : 18; }
  function swatch(kind) {
    const st = STYLE[kind];
    if (kind === 'flow') return `<path d="M1 6H15M11 3L15 6L11 9" ${strokeAttrs(st)}/>`;
    if (kind === 'steps') return `<path d="M1 6H17" ${strokeAttrs(st)}/><circle cx="9" cy="6" r="${DOT_RADIUS}" fill="${st.paint}" stroke="none"/>`;
    return `<path d="M1 6H${swatchWidth(kind) - 1}" ${strokeAttrs(st)}/>`;
  }

  StudyLab.register('gaussian-operations', function mount(root, ctx) {
    const model = ctx.model;
    const doc = root.ownerDocument || document;
    const make = (tag, parent, className) => {
      const e = doc.createElement(tag);
      if (className) e.className = className;
      if (parent) parent.appendChild(e);
      return e;
    };

    // The equation display stays at the top of the interactive area (Module 9's lab pattern)
    const definition = make('section', root, 'lab-state-definition');
    Object.assign(definition.style, { padding: '16px 20px', minWidth: '0', fontSize: '14px' });
    definition.setAttribute('aria-label', 'Operations with the current values');
    definition.setAttribute('aria-live', 'polite');
    const definitionTitle = make('strong', definition);
    const definitionEquation = make('div', definition);
    Object.assign(definitionEquation.style, { maxWidth: '100%', overflowX: 'auto' });
    definitionEquation.setAttribute('tabindex', '0');
    definitionEquation.setAttribute('role', 'group');
    definitionEquation.setAttribute('aria-label', 'Equations with the current values');
    let definitionTex = null;

    const layout = ctx.layout(root);
    ctx.controls.fromCard(layout.controls);
    const css = make('style', root);
    css.textContent = OPS_CSS;

    // One row per panel; a row holds its frames side by side on a wide screen, stacked in DOM
    // order on a narrow one. Only the chosen panel's row is shown and drawn.
    const rows = {};
    for (const panel of model.PANELS) {
      const row = make('div', layout.plots);
      Object.assign(row.style, { display: 'flex', flexWrap: 'wrap', gap: '0 16px', alignItems: 'flex-start' });
      row.setAttribute('data-panel', panel);
      rows[panel] = row;
    }

    // The operations panel's buttons, above its frame: the inputs, then the three operations, Undo and Reset
    const escapeText = value => String(value).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' })[c]);
    const texCache = new Map();
    const tex = str => {
      if (!texCache.has(str)) { if (texCache.size > 400) texCache.clear(); texCache.set(str, ctx.tex(str)); }
      return texCache.get(str);
    };
    const rich = text => String(text).split(/(\$[^$]+\$)/).map(part => (/^\$[^$]+\$$/.test(part) ? tex(part.slice(1, -1)) : escapeText(part))).join('');
    const toolbar = make('div', rows.ops, 'gops-toolbar');
    toolbar.setAttribute('role', 'group');
    toolbar.setAttribute('aria-label', 'Operations: choose an input, then press operations in any order');
    const buttonRow = (label) => {
      const row = make('div', toolbar, 'gops-row'), name = make('span', row, 'gops-row-label');
      name.textContent = label;
      return row;
    };
    let ops = [];
    const startRow = buttonRow('Start from');
    const startButtons = {};
    for (const [value, label] of model.START_BUTTONS) {
      startButtons[value] = ctx.controls.button(startRow, { label, onClick: () => start(value) });
      startButtons[value].setAttribute('aria-pressed', 'false');
    }
    const applyRow = buttonRow('Apply');
    const opButtons = {};
    for (const [kind, label] of model.OP_BUTTONS) opButtons[kind] = ctx.controls.button(applyRow, { label, onClick: () => press(kind) });
    const undoButton = ctx.controls.button(applyRow, { label: 'Undo', onClick: () => { ops = ops.slice(0, -1); draw(); } });
    const resetButton = ctx.controls.button(applyRow, { label: 'Reset', onClick: () => { ops = []; draw(); } });
    const nextLine = make('p', toolbar, 'gops-next');
    nextLine.setAttribute('aria-live', 'polite');
    let nextMarkup = '';

    let serial = 0;
    function frameFigure(id) {
      const spec = FRAMES[id], cell = make('div', rows[spec.panel]);
      Object.assign(cell.style, { flex: CELL_FLEX, minWidth: '0' });
      const figure = make('figure', cell, 'study-plot');
      const caption = make('figcaption', figure, 'plot-title');
      caption.textContent = spec.title;
      const svg = doc.createElementNS(SVG_NS, 'svg');
      figure.appendChild(svg);
      svg.setAttribute('role', 'img');
      svg.setAttribute('aria-label', spec.title + ', on a fixed square from −4 to 4');
      svg.setAttribute('data-output', id);
      if (svg.style) { svg.style.width = '100%'; svg.style.height = 'auto'; svg.style.display = 'block'; }
      const key = make('div', figure, 'plot-legend');
      key.innerHTML = spec.keys.map(([kind, text]) =>
        `<span class="legend-item" data-key="${kind}"><svg width="${swatchWidth(kind)}" height="12" viewBox="0 0 ${swatchWidth(kind)} 12" style="width:${swatchWidth(kind)}px;height:12px;flex:none;display:inline-block" aria-hidden="true">${swatch(kind)}</svg><span>${text}</span></span>`).join('');
      const frame = { id, panel: spec.panel, cell, figure, svg, key, uid: `${ctx.id}-${id}-${++serial}`, layout: null, staticKey: '', staticMarkup: '', markup: '', draws: 0 };
      frame.measure = () => {
        const box = figure.getBoundingClientRect ? figure.getBoundingClientRect() : null;
        return box && box.width ? box.width : DEFAULT_WIDTH;
      };
      return frame;
    }
    const frames = {};
    for (const id of Object.keys(FRAMES)) frames[id] = frameFigure(id);

    // The list of presses beside the operations frame (below it on a narrow screen)
    const listCell = make('div', rows.ops, 'gops-list');
    Object.assign(listCell.style, { flex: CELL_FLEX, minWidth: '0' });
    const listTitle = make('strong', listCell);
    listTitle.textContent = 'Operations applied, in order';
    const list = make('ol', listCell);
    list.setAttribute('start', '0');
    list.setAttribute('aria-label', 'The input and the operations applied, in order');
    let listMarkup = '';

    function start(value) {
      ops = [];
      if (ctx.state.get('state') === value) draw();
      else ctx.state.set('state', value);
    }
    function press(kind) {
      if (ops.length >= model.MAX_OPS) return;
      ops = ops.concat([model.operation(kind, ctx.state.all())]);
      draw();
    }
    // The SDK's Defaults button resets the knobs; the list goes with them (a capture listener runs
    // before the button's own handler, which redraws)
    const onDefaults = event => {
      const target = event.target;
      if (target && target.tagName === 'BUTTON' && layout.controls.contains && layout.controls.contains(target) && String(target.textContent).trim() === 'Defaults') ops = [];
    };
    if (root.addEventListener) root.addEventListener('click', onDefaults, true);

    const zeroAmount = (kind, p) => (kind === 'squeeze' ? p.xi === 0 : kind === 'displace' ? p['beta-re'] === 0 && p['beta-im'] === 0 : p.varphi === 0);
    function syncOps(r) {
      const p = r.params, full = ops.length >= model.MAX_OPS;
      for (const [value, b] of Object.entries(startButtons)) b.setAttribute('aria-pressed', String(p.state === value));
      for (const [kind, b] of Object.entries(opButtons)) {
        b.disabled = full || zeroAmount(kind, p);
        b.title = full ? 'The list is full: Undo or Reset makes room.' : zeroAmount(kind, p) ? 'The amount is zero: set its knob first.' : '';
      }
      undoButton.disabled = !ops.length; resetButton.disabled = !ops.length;
      const next = 'Next press: ' + model.OP_BUTTONS.map(([kind, label]) => `${label} $${model.opTex(model.operation(kind, p))}$`).join(', ');
      const nm = rich(next);
      if (nm !== nextMarkup) { nextLine.innerHTML = nm; nextMarkup = nm; }
      const n = r.sequence.length - 1;
      const lm = r.sequence.map((item, k) => {
        const head = k === 0 ? `<span class="gops-op">Input</span>, ${escapeText(item.name.toLowerCase())}: ${tex(item.tex)}`
          : `<span class="gops-op">${escapeText(item.name)}</span> ${tex(item.tex)}: ${rich(item.effect)}`;
        return `<li${k === n && k > 0 ? ' class="gops-last"' : ''}>${head}</li>`;
      }).join('');
      if (lm !== listMarkup) { list.innerHTML = lm; listMarkup = lm; }
    }

    function drawFrame(frame, r) {
      const L = frameLayout(frame.measure()), domain = r.domain;
      const staticKey = L.width + '|' + domain.join(',');
      if (staticKey !== frame.staticKey) {
        frame.staticMarkup = frameStatic(frame.id, domain, L, frame.uid);
        frame.staticKey = staticKey;
      }
      const markup = frame.staticMarkup + frameData(frame.id, r.plots[frame.id], domain, L, frame.uid) + border(L);
      if (markup === frame.markup) return;
      frame.layout = L;
      frame.svg.setAttribute('viewBox', `0 0 ${L.width} ${L.height}`);
      frame.svg.setAttribute('width', String(L.width));
      frame.svg.setAttribute('height', String(L.height));
      frame.svg.innerHTML = markup;
      frame.markup = markup;
      frame.draws++;
    }
    // The other panel's frames are hidden and emptied, so that only the chosen panel is drawn
    function showPanel(panel) {
      for (const p of model.PANELS) {
        const on = p === panel;
        rows[p].hidden = !on;
        rows[p].style.display = on ? 'flex' : 'none';
        if (!on) for (const id of PANEL_FRAMES[p]) {
          const f = frames[id];
          if (f.markup) { f.svg.innerHTML = ''; f.markup = ''; }
        }
      }
    }

    let destroyed = false, last = null, shownPanel = null;
    function draw() {
      if (destroyed) return;
      const r = model.compute(ctx.state.all(), ops);
      last = r;
      if (r.definition.tex !== definitionTex) {
        definitionTitle.textContent = r.definition.title;
        definitionEquation.innerHTML = ctx.tex(r.definition.tex, { display: true });
        definition.setAttribute('data-panel', r.panel);
        definitionTex = r.definition.tex;
      }
      if (r.panel !== shownPanel) { showPanel(r.panel); shownPanel = r.panel; }
      for (const id of PANEL_FRAMES[r.panel]) drawFrame(frames[id], r);
      if (r.panel === 'ops') syncOps(r);
      ctx.readouts(layout.readouts, r.readouts);
      ctx.notes(layout.notes, r.note);
    }

    // The frames follow their measured width (CSS pixels), as the engine's plots do
    const observers = [];
    if (typeof ResizeObserver === 'function') {
      for (const frame of Object.values(frames)) {
        const observer = new ResizeObserver(() => { if (!destroyed && last && last.panel === frame.panel) drawFrame(frame, last); });
        observer.observe(frame.figure);
        observers.push(observer);
      }
    }

    const unsubscribe = ctx.state.onChange(draw);
    draw();
    return {
      destroy() {
        destroyed = true;
        unsubscribe();
        for (const o of observers) o.disconnect();
        if (root.removeEventListener) root.removeEventListener('click', onDefaults, true);
        last = null;
      },
      // For the checks: the frames' records and the equation display
      frames, rows, definition: { section: definition, title: definitionTitle, equation: definitionEquation },
      toolbar: { section: toolbar, start: startButtons, ops: opButtons, undo: undoButton, reset: resetButton, next: nextLine },
      list, ops: () => ops.slice(), onDefaults
    };
  });
})();

}).call(window);
