/* bloch-states: pure model, then SDK view; separate scopes for file://. */
(function(){
/* bloch-states: where a qubit state sits in the Bloch ball and what a measurement reads from it.

   Conventions of the module: sigma_z|0> = +|0>, so |0> is the north pole (0, 0, 1).
   |psi> = e^{i gamma}(cos(theta/2)|0> + e^{i phi} sin(theta/2)|1>) sits at m = (sin t cos p, sin t sin p, cos t);
   rho = (I + m.sigma)/2 and m = Tr[rho sigma] (equation 5.8); P0 = (1 + m_z)/2, P1 = (1 - m_z)/2;
   purity Tr rho^2 = (1 + |m|^2)/2 and eigenvalues (1 +- |m|)/2.
   A mixture p rho_A + (1 - p) rho_B has m = p m_A + (1 - p) m_B, on the chord from A to B.
   A measurement along the unit axis n has outcomes +-1 with P(+-n) = (1 +- m.n)/2.
   Card angles are in degrees; every function below takes radians unless its name says otherwise.
   Complex numbers are [re, im], kets [c0, c1], 2 by 2 matrices [[a, b], [c, d]], Bloch vectors [x, y, z]. */
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['bloch-states'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';
  const PI = Math.PI, TAU = 2 * PI, DEG = PI / 180;
  const clamp = (x, a, b) => Math.min(b, Math.max(a, x));

  /* ---------- complex numbers and 2 by 2 matrices ---------- */
  const C = (re, im = 0) => [re, im];
  const cadd = (a, b) => [a[0] + b[0], a[1] + b[1]];
  const csub = (a, b) => [a[0] - b[0], a[1] - b[1]];
  const cmul = (a, b) => [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]];
  const cconj = (a) => [a[0], -a[1]];
  const cscale = (a, s) => [a[0] * s, a[1] * s];
  const cabs2 = (a) => a[0] * a[0] + a[1] * a[1];
  const cabs = (a) => Math.hypot(a[0], a[1]);
  const carg = (a) => Math.atan2(a[1], a[0]);
  const cexpi = (t) => [Math.cos(t), Math.sin(t)];
  const mmul = (A, B) => [0, 1].map((i) => [0, 1].map((j) => cadd(cmul(A[i][0], B[0][j]), cmul(A[i][1], B[1][j]))));
  const madd = (A, B) => A.map((row, i) => row.map((x, j) => cadd(x, B[i][j])));
  const mscale = (A, s) => A.map((row) => row.map((x) => cscale(x, s)));
  const trace = (A) => cadd(A[0][0], A[1][1]);
  const mapply = (A, v) => [cadd(cmul(A[0][0], v[0]), cmul(A[0][1], v[1])), cadd(cmul(A[1][0], v[0]), cmul(A[1][1], v[1]))];
  const I2 = [[C(1), C(0)], [C(0), C(1)]];
  const SX = [[C(0), C(1)], [C(1), C(0)]];
  const SY = [[C(0), C(0, -1)], [C(0, 1), C(0)]];
  const SZ = [[C(1), C(0)], [C(0), C(-1)]];
  const PAULI = [SX, SY, SZ];

  /* ---------- real 3-vectors ---------- */
  const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  const norm = (a) => Math.sqrt(dot(a, a));
  const add3 = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
  const sub3 = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
  const scale3 = (a, s) => [a[0] * s, a[1] * s, a[2] * s];
  const unit = (a) => { const n = norm(a); return n > 0 ? scale3(a, 1 / n) : [0, 0, 1]; };

  /* ---------- states ---------- */
  function ketFromAngles(theta, phi, gamma = 0) {
    return [cscale(cexpi(gamma), Math.cos(theta / 2)), cscale(cexpi(gamma + phi), Math.sin(theta / 2))];
  }
  function normalizeKet(psi) {
    const n = Math.sqrt(cabs2(psi[0]) + cabs2(psi[1]));
    if (!(n > 0)) return [C(1), C(0)];
    return [cscale(psi[0], 1 / n), cscale(psi[1], 1 / n)];
  }
  /* Typed amplitudes: alpha0 real and nonnegative, alpha1 = mod1 e^{i arg1}; the result is normalized. */
  function ketFromAmplitudes(a0, mod1, arg1) {
    return normalizeKet([C(Math.max(0, a0)), cscale(cexpi(arg1), Math.max(0, mod1))]);
  }
  /* Equation 5.6: m = (2 Re[a0* a1], 2 Im[a0* a1], |a0|^2 - |a1|^2). */
  function blochFromKet(psi) {
    const [a0, a1] = normalizeKet(psi);
    const c = cmul(cconj(a0), a1);
    return [2 * c[0], 2 * c[1], cabs2(a0) - cabs2(a1)];
  }
  const blochFromAngles = (theta, phi, r = 1) => [r * Math.sin(theta) * Math.cos(phi), r * Math.sin(theta) * Math.sin(phi), r * Math.cos(theta)];
  /* Polar angle, azimuth in [0, 2 pi) and length; at a pole or the center the azimuth is undefined (atPole). */
  function anglesFromBloch(m) {
    const r = norm(m);
    if (r < 1e-12) return { r: 0, theta: 0, phi: 0, atPole: true };
    const theta = Math.acos(clamp(m[2] / r, -1, 1));
    let phi = Math.atan2(m[1], m[0]);
    if (phi < 0) phi += TAU;
    if (phi >= TAU) phi -= TAU;
    return { r, theta, phi, atPole: Math.hypot(m[0], m[1]) < 1e-9 * Math.max(1, r) };
  }
  function ketFromBloch(m) { const a = anglesFromBloch(m); return ketFromAngles(a.theta, a.phi); }
  const rhoFromBloch = (m) => [[C((1 + m[2]) / 2), C(m[0] / 2, -m[1] / 2)], [C(m[0] / 2, m[1] / 2), C((1 - m[2]) / 2)]];
  /* Equation 5.8: m = Tr[rho sigma]. */
  const blochFromRho = (rho) => PAULI.map((s) => trace(mmul(rho, s))[0]);
  function rhoFromKet(psi) {
    const v = normalizeKet(psi);
    return [0, 1].map((i) => [0, 1].map((j) => cmul(v[i], cconj(v[j]))));
  }
  const purity = (m) => (1 + dot(m, m)) / 2;
  /* rho = lambdaPlus |n><n| + lambdaMinus |-n><-n| with n = m/r. */
  function eigen(m) {
    const r = norm(m);
    const dir = r > 1e-12 ? scale3(m, 1 / r) : null;
    return { r, lambdaPlus: (1 + r) / 2, lambdaMinus: (1 - r) / 2, dir };
  }
  /* The ket orthogonal to a pure ket: its antipode on the sphere. */
  const orthogonalKet = (psi) => { const v = normalizeKet(psi); return [cconj(v[1]), cscale(cconj(v[0]), -1)]; };
  const innerProduct = (a, b) => cadd(cmul(cconj(a[0]), b[0]), cmul(cconj(a[1]), b[1]));

  /* ---------- mixtures of two pure states ---------- */
  const mixBloch = (mA, mB, p) => add3(scale3(mA, p), scale3(mB, 1 - p));
  /* The chord through the point m along the direction u: its ends A, B on the sphere and the weight p of A. */
  function chordThrough(m, u) {
    const w = unit(u), mu = dot(m, w), disc = Math.max(0, mu * mu - dot(m, m) + 1), sq = Math.sqrt(disc);
    const s1 = -mu + sq, s2 = -mu - sq;
    const A = add3(m, scale3(w, s1)), B = add3(m, scale3(w, s2));
    const p = s1 - s2 > 1e-15 ? -s2 / (s1 - s2) : 0.5;
    return { A: unit(A), B: unit(B), p };
  }
  function randomUnit(rand) {
    const z = 2 * rand() - 1, t = TAU * rand(), s = Math.sqrt(Math.max(0, 1 - z * z));
    return [s * Math.cos(t), s * Math.sin(t), z];
  }
  const randomChordThrough = (m, rand) => chordThrough(m, randomUnit(rand));
  /* The diameter through m: the eigenstates, with the weight (1 + r)/2 on m/r. */
  function eigenChord(m) {
    const r = norm(m);
    return chordThrough(m, r > 1e-12 ? m : [0, 0, 1]);
  }

  /* ---------- measurement along a unit axis ---------- */
  function measure(m, n) {
    const u = unit(n), mn = clamp(dot(m, u), -1, 1);
    return { plus: (1 + mn) / 2, minus: (1 - mn) / 2, mn, n: u };
  }
  /* The measurement axis of the card: x, y, z or n at (n_theta, n_phi). The tilt family of the plot runs from +z to
     -z along the meridian of the axis' azimuth (0 for x and z, 90 degrees for y). */
  function axisOf(axis, nThetaDeg, nPhiDeg) {
    if (axis === 'x') return { n: [1, 0, 0], tiltDeg: 90, azimuthDeg: 0 };
    if (axis === 'y') return { n: [0, 1, 0], tiltDeg: 90, azimuthDeg: 90 };
    if (axis === 'z') return { n: [0, 0, 1], tiltDeg: 0, azimuthDeg: 0 };
    return { n: blochFromAngles(nThetaDeg * DEG, nPhiDeg * DEG), tiltDeg: nThetaDeg, azimuthDeg: nPhiDeg };
  }
  const TILT_SAMPLES = 181;
  function tiltCurve(m, azimuthDeg) {
    const out = [];
    for (let i = 0; i < TILT_SAMPLES; i++) {
      const t = 180 * i / (TILT_SAMPLES - 1);
      out.push([t, measure(m, blochFromAngles(t * DEG, azimuthDeg * DEG)).plus]);
    }
    return out;
  }

  /* ---------- seeded random numbers and shots ---------- */
  function rng(seed) {
    let a = seed >>> 0;
    return function () {
      a = (a + 0x6D2B79F5) >>> 0;
      let t = a;
      t = Math.imul(t ^ (t >>> 15), t | 1);
      t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }
  function gaussian(rand) {
    let u1 = rand(); const u2 = rand();
    if (u1 < 1e-300) u1 = 1e-300;
    return Math.sqrt(-2 * Math.log(u1)) * Math.cos(TAU * u2);
  }
  /* Counts of outcome + in n independent shots with probability p: exact Bernoulli trials up to 5000 shots, the
     normal approximation with continuity rounding above. */
  function binomial(n, p, rand) {
    if (p <= 0) return 0;
    if (p >= 1) return n;
    if (n <= 5000) { let k = 0; for (let i = 0; i < n; i++) if (rand() < p) k++; return k; }
    const k = Math.round(n * p + gaussian(rand) * Math.sqrt(n * p * (1 - p)));
    return Math.min(n, Math.max(0, k));
  }
  /* Run number `run` (1, 2, ...) draws its counts from its own seed, so a run can be repeated exactly. */
  function shots(N, plus, run) {
    const k = binomial(N, plus, rng(run * 7919 + 13));
    return { N, k, estimate: (2 * k - N) / N };
  }

  /* ---------- the card's state ---------- */
  const DEFAULTS = Object.freeze({
    theta: 0, phi: 0, gamma: 0, r: 1, mix: false,
    theta_a: 60, phi_a: 0, theta_b: 120, phi_b: 180, p: 0.5,
    axis: 'z', n_theta: 90, n_phi: 45, shots: 100,
  });
  const RANGES = {
    theta: [0, 180], phi: [0, 360], gamma: [0, 360], r: [0, 1],
    theta_a: [0, 180], phi_a: [0, 360], theta_b: [0, 180], phi_b: [0, 360], p: [0, 1],
    n_theta: [0, 180], n_phi: [0, 360],
  };
  const AXES = ['x', 'y', 'z', 'n'];
  const SHOTS = [1, 10, 100, 1000, 10000];
  function parameters(values = {}) {
    if (!values || typeof values !== 'object') throw new TypeError('parameters must be an object');
    const out = Object.assign({}, DEFAULTS);
    for (const [k, v] of Object.entries(values)) {
      if (!(k in DEFAULTS)) throw new Error('Unknown parameter ' + k);
      if (k in RANGES) {
        if (typeof v !== 'number' || !Number.isFinite(v)) throw new TypeError(k + ' must be a finite number');
        out[k] = clamp(v, RANGES[k][0], RANGES[k][1]);
      } else if (k === 'mix') out[k] = !!v;
      else if (k === 'axis') { if (!AXES.includes(v)) throw new RangeError('axis must be x, y, z or n'); out[k] = v; }
      else if (k === 'shots') { if (!SHOTS.includes(v)) throw new RangeError('shots must be 1, 10, 100, 1000 or 10000'); out[k] = v; }
    }
    return out;
  }

  /* Everything the view shows for one setting of the card. */
  function compute(values) {
    const q = parameters(values);
    let m, ket = null, mode;
    let mixture = null;
    if (q.mix) {
      const mA = blochFromAngles(q.theta_a * DEG, q.phi_a * DEG), mB = blochFromAngles(q.theta_b * DEG, q.phi_b * DEG);
      m = mixBloch(mA, mB, q.p);
      mixture = { mA, mB, p: q.p };
      mode = 'mixture';
      if (norm(m) > 1 - 1e-9) { ket = ketFromBloch(m); m = blochFromKet(ket); }
    } else if (q.r >= 1 - 1e-12) {
      ket = ketFromAngles(q.theta * DEG, q.phi * DEG, q.gamma * DEG);
      m = blochFromKet(ket);
      mode = 'pure';
    } else {
      m = blochFromAngles(q.theta * DEG, q.phi * DEG, q.r);
      mode = 'mixed';
    }
    const r = norm(m), e = eigen(m);
    const ax = axisOf(q.axis, q.n_theta, q.n_phi);
    const meas = measure(m, ax.n);
    return {
      params: q, mode, m, r, ket,
      rho: rhoFromBloch(m),
      P0: (1 + m[2]) / 2, P1: (1 - m[2]) / 2,
      purity: purity(m),
      lambdaPlus: e.lambdaPlus, lambdaMinus: e.lambdaMinus, eigDir: e.dir,
      orth: ket ? orthogonalKet(ket) : null,
      mixture,
      axis: Object.assign({ key: q.axis }, ax, meas),
      curve: tiltCurve(m, ax.azimuthDeg),
    };
  }

  /* ---------- TeX strings for the readouts (strict KaTeX) ---------- */
  const zero = (x, d) => Math.abs(x) < 0.5 * Math.pow(10, -d);
  function num(x, d = 3) { if (zero(x, d)) x = 0; return x.toFixed(d); }
  function cTex(z, d = 3) {
    const re = zero(z[0], d) ? 0 : z[0], im = zero(z[1], d) ? 0 : z[1];
    if (im === 0) return num(re, d);
    if (re === 0) return (im < 0 ? '-' : '') + num(Math.abs(im), d) + 'i';
    return num(re, d) + (im < 0 ? '-' : '+') + num(Math.abs(im), d) + 'i';
  }
  const matTex = (M, d = 3) => '\\begin{pmatrix}' + M.map((row) => row.map((z) => cTex(z, d)).join('&')).join('\\\\') + '\\end{pmatrix}';
  const vecTex = (v, d = 3) => '(' + v.map((x) => num(x, d)).join(',\\,') + ')';
  /* An angle as a fraction of pi with a small denominator when it is one, else as a decimal multiple of pi. */
  function piTex(a, d = 3) {
    const t = a / PI;
    if (Math.abs(t) < 1e-9) return '0';
    for (const den of [1, 2, 3, 4, 6, 8, 12]) {
      const k = Math.round(t * den);
      if (k !== 0 && Math.abs(t * den - k) < 1e-7) {
        const sign = k < 0 ? '-' : '', kk = Math.abs(k);
        if (den === 1) return sign + (kk === 1 ? '' : kk) + '\\pi';
        return sign + (kk === 1 ? '' : kk) + '\\pi/' + den;
      }
    }
    return num(t, d) + '\\pi';
  }
  /* A ket as alpha0|0> + alpha1|1>, each amplitude as a modulus times e^{i phase}. */
  function ketTex(psi, d = 3) {
    const out = [];
    [0, 1].forEach((k) => {
      const z = psi[k], r = cabs(z);
      if (r < 5e-4) return;
      const ph = carg(z);
      const near = (a) => Math.abs(Math.atan2(Math.sin(ph - a), Math.cos(ph - a))) < 5e-4;
      let sign = '+', body;
      if (near(0)) body = num(r, d);
      else if (near(PI)) { sign = '-'; body = num(r, d); }
      else if (near(PI / 2)) body = 'i\\,' + num(r, d);
      else if (near(-PI / 2)) { sign = '-'; body = 'i\\,' + num(r, d); }
      else body = num(r, d) + '\\,e^{i\\,' + piTex(ph) + '}';
      out.push({ sign, s: body + '|' + k + '\\rangle' });
    });
    return out.map((t, i) => (i === 0 ? (t.sign === '-' ? '-' : '') : t.sign) + t.s).join('');
  }
  const colTex = (psi) => '\\begin{pmatrix}' + cTex(psi[0]) + '\\\\' + cTex(psi[1]) + '\\end{pmatrix}';

  return {
    PI, TAU, DEG, clamp,
    C, cadd, csub, cmul, cconj, cscale, cabs, cabs2, carg, cexpi, mmul, madd, mscale, trace, mapply,
    I2, SX, SY, SZ, PAULI,
    dot, cross, norm, add3, sub3, scale3, unit,
    ketFromAngles, normalizeKet, ketFromAmplitudes, blochFromKet, blochFromAngles, anglesFromBloch, ketFromBloch,
    rhoFromBloch, blochFromRho, rhoFromKet, purity, eigen, orthogonalKet, innerProduct,
    mixBloch, chordThrough, randomUnit, randomChordThrough, eigenChord,
    measure, axisOf, tiltCurve, TILT_SAMPLES,
    rng, gaussian, binomial, shots,
    DEFAULTS, parameters, compute,
    num, cTex, matTex, vecTex, piTex, ketTex, colTex,
  };
});

}).call(window);
(function(){
/* bloch-states view: the sphere (an SVG of our own, drawn below) beside the readouts of the point, a mixture builder,
   a measurement along any axis with seeded shots, and the probability plot of the measurement as the axis tilts.
   Every state control of the card and every handle on the sphere writes the card's state; one render reads it. */
(function () {
  'use strict';
  /* ---------- the sphere: an orthographic SVG drawing of the unit ball that turns when its background is dragged ----------
     Screen basis u (right), v (up), c (toward the viewer) with u x v = c, so the drawing is never mirrored. A point on or
     outside the sphere that lies behind it is hidden: hidden parts of lines are dashed and fainter, and markers fade with
     depth. Points inside the ball are seen through the translucent front surface. Colours are the lab's tokens. */
  const SVG_NS = 'http://www.w3.org/2000/svg';
  const D2R = Math.PI / 180;
  const vdot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const vadd = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
  const vsc = (a, s) => [a[0] * s, a[1] * s, a[2] * s];
  const vcross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  const vnorm = (a) => Math.sqrt(vdot(a, a));
  const vunit = (a) => { const n = vnorm(a); return n > 1e-12 ? vsc(a, 1 / n) : [0, 0, 1]; };
  const f1 = (x) => (Math.round(x * 10) / 10).toString();
  const vclamp = (x, a, b) => Math.min(b, Math.max(a, x));
  const escapeText = (s) => String(s).replace(/[&<>"']/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', '\'': '&#39;' }[c]));
  function perp(n) {
    const a = Math.abs(n[0]) < 0.8 ? [1, 0, 0] : [0, 1, 0];
    return vunit(vcross(n, a));
  }
  const CAMERA = { az: 30, el: 20 };

  function createSphere(svg, opts = {}) {
    const id = opts.idPrefix || 'bloch';
    const W = 520, H = 520, cx = 260, cy = 262, R = 170;
    svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
    svg.innerHTML = `<defs>
<radialGradient id="${id}-shade" cx="0.37" cy="0.31" r="0.8">
  <stop offset="0" style="stop-color:var(--sph-hi);stop-opacity:0.78"/>
  <stop offset="0.6" style="stop-color:var(--sph-mid);stop-opacity:0.66"/>
  <stop offset="1" style="stop-color:var(--sph-lo);stop-opacity:0.82"/>
</radialGradient>
<radialGradient id="${id}-glint" cx="0.34" cy="0.27" r="0.3">
  <stop offset="0" style="stop-color:var(--sph-glint);stop-opacity:0.5"/>
  <stop offset="1" style="stop-color:var(--sph-glint);stop-opacity:0"/>
</radialGradient>
<radialGradient id="${id}-floor" cx="0.5" cy="0.5" r="0.5">
  <stop offset="0" style="stop-color:var(--bl-shadow);stop-opacity:0.22"/>
  <stop offset="1" style="stop-color:var(--bl-shadow);stop-opacity:0"/>
</radialGradient>
</defs><g class="bl-scene"></g>`;
    const sceneG = svg.querySelector('.bl-scene');
    const cam = { az: CAMERA.az, el: CAMERA.el };
    let u, v, c;
    function basis() {
      const a = cam.az * D2R, e = cam.el * D2R;
      c = [Math.cos(e) * Math.cos(a), Math.cos(e) * Math.sin(a), Math.sin(e)];
      u = [-Math.sin(a), Math.cos(a), 0];
      v = [-Math.sin(e) * Math.cos(a), -Math.sin(e) * Math.sin(a), Math.cos(e)];
    }
    basis();
    const P = (p) => ({ x: cx + R * vdot(p, u), y: cy - R * vdot(p, v), d: vdot(p, c) });
    function hidden(p) {
      if (vdot(p, p) < 0.997) return false;
      if (vdot(p, c) >= 0) return false;
      const X = vdot(p, u), Y = vdot(p, v);
      return X * X + Y * Y < 1;
    }
    const depthOpacity = (p) => 0.42 + 0.58 * (vclamp(vdot(vunit(p), c), -1, 1) + 1) / 2;
    function split(pts, isHidden) {
      const runs = [];
      let cur = null, prev = null;
      for (const p of pts) {
        const q = P(p), h = isHidden(p), s = f1(q.x) + ',' + f1(q.y);
        if (!cur || cur.h !== h) { cur = { h, pts: prev ? [prev, s] : [s] }; runs.push(cur); }
        else cur.pts.push(s);
        prev = s;
      }
      return runs.filter((r) => r.pts.length > 1);
    }
    function line(pts, st, layers, isHidden = hidden) {
      const w = st.width || 1, col = st.color || 'var(--bl-grid)', op = st.opacity == null ? 1 : st.opacity;
      for (const run of split(pts, isHidden)) {
        const attrs = `points="${run.pts.join(' ')}" fill="none" stroke="${col}" stroke-linecap="round" stroke-linejoin="round"`;
        if (run.h) layers.back.push(`<polyline ${attrs} stroke-width="${w * 0.9}" stroke-dasharray="${st.backDash || '3 4'}" stroke-opacity="${(op * 0.6).toFixed(2)}"/>`);
        else layers[st.layer || 'front'].push(`<polyline ${attrs} stroke-width="${w}"${st.dash ? ` stroke-dasharray="${st.dash}"` : ''} stroke-opacity="${op}"/>`);
      }
    }
    const circle3 = (center, a, b, r, t0 = 0, t1 = 2 * Math.PI, n = 120) => {
      const out = [];
      for (let i = 0; i <= n; i++) {
        const t = t0 + (t1 - t0) * i / n;
        out.push(vadd(center, vadd(vsc(a, r * Math.cos(t)), vsc(b, r * Math.sin(t)))));
      }
      return out;
    };
    const seg3 = (a, b, n = 48) => { const out = []; for (let i = 0; i <= n; i++) out.push(vadd(vsc(a, 1 - i / n), vsc(b, i / n))); return out; };
    function label(p, text, cls, opt = {}) {
      const q = P(p);
      let dx = q.x - cx, dy = q.y - cy;
      const len = Math.hypot(dx, dy);
      let x, y, anchor = 'middle';
      if (opt.at) { x = q.x + opt.at[0]; y = q.y + opt.at[1]; anchor = opt.anchor || 'start'; }
      else if (len < 0.18 * R || opt.radial) {
        const k = len < 1e-6 ? 0 : 1 / len;
        x = q.x + (len < 0.18 * R ? 9 : dx * k * (opt.off || 14));
        y = q.y + (len < 0.18 * R ? -10 : dy * k * (opt.off || 14));
        anchor = len < 0.18 * R ? 'start' : (dx * k > 0.35 ? 'start' : dx * k < -0.35 ? 'end' : 'middle');
      } else {
        dx /= len; dy /= len;
        let px = -dy, py = dx;
        const left = opt.side === 'left';
        if ((left ? px > 0 : px < 0) || (Math.abs(px) < 1e-6 && py > 0)) { px = -px; py = -py; }
        x = q.x + px * 13 + dx * 4; y = q.y + py * 13 + dy * 4;
        anchor = px > 0.3 ? 'start' : px < -0.3 ? 'end' : 'middle';
      }
      const op = opt.opacity != null ? opt.opacity : (hidden(p) ? 0.55 : 1);
      return `<text x="${f1(x)}" y="${f1(y)}" class="${cls}" text-anchor="${anchor}" dominant-baseline="middle" opacity="${op.toFixed(2)}"${opt.fill ? ` fill="${opt.fill}"` : ''}>${escapeText(text)}</text>`;
    }
    function head(pa, pb, col, size, op) {
      const qa = P(pa), qb = P(pb);
      let dx = qb.x - qa.x, dy = qb.y - qa.y;
      const L = Math.hypot(dx, dy);
      if (L < 0.5) return '';
      dx /= L; dy /= L;
      const s = size, w = size * 0.55;
      const p1 = [qb.x, qb.y], p2 = [qb.x - dx * s - dy * w, qb.y - dy * s + dx * w], p3 = [qb.x - dx * s + dy * w, qb.y - dy * s - dx * w];
      return `<polygon points="${[p1, p2, p3].map((p) => f1(p[0]) + ',' + f1(p[1])).join(' ')}" fill="${col}" fill-opacity="${op}"/>`;
    }
    /* The image of the unit ball under m -> A m + b: its outline is the projected ellipse; a wireframe of the image of
       latitude and longitude circles shows its shape, dashed where the image surface faces away. */
    function ellipsoid(E, layers) {
      const A = E.A, b = E.b, col = E.color || 'var(--bl-blue)';
      const uA = [0, 1, 2].map((k) => u[0] * A[0][k] + u[1] * A[1][k] + u[2] * A[2][k]);
      const vA = [0, 1, 2].map((k) => v[0] * A[0][k] + v[1] * A[1][k] + v[2] * A[2][k]);
      const g11 = vdot(uA, uA), g12 = vdot(uA, vA), g22 = vdot(vA, vA);
      const tr = g11 + g22, det = g11 * g22 - g12 * g12, disc = Math.sqrt(Math.max(0, tr * tr / 4 - det));
      const l1 = tr / 2 + disc, l2 = Math.max(0, tr / 2 - disc);
      let e1 = Math.abs(g12) > 1e-12 ? [l1 - g22, g12] : (g11 >= g22 ? [1, 0] : [0, 1]);
      const el = Math.hypot(e1[0], e1[1]); e1 = [e1[0] / el, e1[1] / el];
      const e2 = [-e1[1], e1[0]];
      const a1 = Math.sqrt(l1), a2 = Math.sqrt(l2);
      const q0 = P(b);
      const pts = [];
      for (let i = 0; i < 96; i++) {
        const t = 2 * Math.PI * i / 96;
        const X = e1[0] * a1 * Math.cos(t) + e2[0] * a2 * Math.sin(t), Y = e1[1] * a1 * Math.cos(t) + e2[1] * a2 * Math.sin(t);
        pts.push(f1(q0.x + R * X) + ',' + f1(q0.y - R * Y));
      }
      const cof = [vcross(A[1], A[2]), vcross(A[2], A[0]), vcross(A[0], A[1])];
      const detA = vdot(A[0], cof[0]);
      const degenerate = Math.abs(detA) < 1e-5;
      const facingBack = (s) => {
        if (degenerate) return false;
        const nrmv = [vdot(cof[0], s), vdot(cof[1], s), vdot(cof[2], s)];
        return Math.sign(detA) * vdot(nrmv, c) < 0;
      };
      const img = (s) => vadd([vdot(A[0], s), vdot(A[1], s), vdot(A[2], s)], b);
      const wire = [];
      for (const lat of [-60, -30, 0, 30, 60]) {
        const z = Math.sin(lat * D2R), rr = Math.cos(lat * D2R);
        wire.push(circle3([0, 0, z], [1, 0, 0], [0, 1, 0], rr, 0, 2 * Math.PI, 72));
      }
      for (const lon of [0, 30, 60, 90, 120, 150]) {
        const a = [Math.cos(lon * D2R), Math.sin(lon * D2R), 0];
        wire.push(circle3([0, 0, 0], a, [0, 0, 1], 1, 0, 2 * Math.PI, 72));
      }
      const back = [], front = [];
      for (const ss of wire) {
        const ims = ss.map(img);
        let cur = null;
        for (let i = 0; i < ss.length; i++) {
          const h = facingBack(ss[i]);
          const q = P(ims[i]);
          const s = f1(q.x) + ',' + f1(q.y);
          if (!cur || cur.h !== h) {
            const prev = cur ? cur.pts[cur.pts.length - 1] : null;
            cur = { h, pts: prev ? [prev, s] : [s] };
            (h ? back : front).push(cur);
          } else cur.pts.push(s);
        }
      }
      const pl = (run, attrs) => run.pts.length > 1 ? `<polyline points="${run.pts.join(' ')}" fill="none" stroke="${col}" ${attrs}/>` : '';
      layers.mid.push(back.map((r) => pl(r, 'stroke-width="0.7" stroke-dasharray="2 3" stroke-opacity="0.45"')).join(''));
      layers.mid.push(`<polygon points="${pts.join(' ')}" fill="${col}" fill-opacity="${E.fillOpacity || 0.16}" stroke="${col}" stroke-width="1.1" stroke-opacity="0.85"/>`);
      layers.mid.push(front.map((r) => pl(r, 'stroke-width="0.8" stroke-opacity="0.75"')).join(''));
    }

    let handles = {};
    let lastScene = {};
    function render(scene = lastScene) {
      lastScene = scene;
      handles = {};
      const L = { back: [], mid: [], front: [], top: [] };
      L.back.push(`<ellipse cx="${cx}" cy="${cy + R * 1.08}" rx="${R * 0.78}" ry="${R * 0.12}" fill="url(#${id}-floor)"/>`);
      line(circle3([0, 0, 0], [1, 0, 0], [0, 1, 0], 1, 0, 2 * Math.PI, 160), { color: 'var(--bl-grid)', width: 1.1, opacity: 0.85 }, L);
      line(circle3([0, 0, 0], [1, 0, 0], [0, 0, 1], 1, 0, 2 * Math.PI, 160), { color: 'var(--bl-grid)', width: 0.9, opacity: 0.6 }, L);
      const axes = [[[1, 0, 0], 'x'], [[0, 1, 0], 'y'], [[0, 0, 1], 'z']];
      for (const [e] of axes) {
        line(seg3(vsc(e, -1), e, 40), { color: 'var(--bl-axis)', width: 0.9, opacity: 0.7, layer: 'mid' }, L);
        line(seg3(e, vsc(e, 1.3), 16), { color: 'var(--bl-axis)', width: 1.1, opacity: 0.9 }, L);
        L.front.push(head(vsc(e, 1.2), vsc(e, 1.31), 'var(--bl-axis)', 7, hidden(vsc(e, 1.3)) ? 0.4 : 0.9));
      }
      const disc = `<circle cx="${cx}" cy="${cy}" r="${R}" fill="url(#${id}-shade)"/><circle cx="${cx}" cy="${cy}" r="${R}" fill="url(#${id}-glint)"/><circle cx="${cx}" cy="${cy}" r="${R}" fill="none" stroke="var(--sph-rim)" stroke-width="1.3"/>`;
      if (scene.ellipsoid) ellipsoid(scene.ellipsoid, L);
      if (scene.angles) {
        const m = scene.angles.m, r = vnorm(m);
        if (r > 1e-6) {
          const n = vsc(m, 1 / r);
          const rho = Math.hypot(n[0], n[1]);
          const theta = Math.acos(vclamp(n[2], -1, 1));
          if (rho > 1e-4) {
            const e = [n[0] / rho, n[1] / rho, 0];
            let phi = Math.atan2(n[1], n[0]); if (phi < 0) phi += 2 * Math.PI;
            const foot = vsc(e, r * rho);
            line(seg3([0, 0, 0], foot, 12), { color: 'var(--muted)', width: 0.9, dash: '2 3', opacity: 0.8, layer: 'mid' }, L);
            line(seg3(foot, m, 12), { color: 'var(--muted)', width: 0.9, dash: '2 3', opacity: 0.8, layer: 'mid' }, L);
            const rp = 0.24;
            line(circle3([0, 0, 0], [1, 0, 0], [0, 1, 0], rp, 0, phi, Math.max(6, Math.ceil(phi / 0.05))), { color: 'var(--bl-gold)', width: 1.4, layer: 'mid' }, L);
            L.top.push(label(vsc([Math.cos(phi / 2), Math.sin(phi / 2), 0], rp + 0.1), 'φ', 'bl-ang', { at: [0, 0], anchor: 'middle', opacity: 1, fill: 'var(--bl-gold)' }));
            const rt = 0.34;
            line(circle3([0, 0, 0], [0, 0, 1], e, rt, 0, theta, Math.max(6, Math.ceil(theta / 0.05))), { color: 'var(--bl-gold)', width: 1.4, layer: 'mid' }, L);
            const mid = vadd(vsc([0, 0, 1], Math.cos(theta / 2)), vsc(e, Math.sin(theta / 2)));
            L.top.push(label(vsc(mid, rt + 0.1), 'θ', 'bl-ang', { at: [0, 0], anchor: 'middle', opacity: 1, fill: 'var(--bl-gold)' }));
          }
        }
      }
      for (const cv of scene.curves || []) line(cv.pts, Object.assign({ layer: 'front' }, cv), L);
      if (scene.axisLine) {
        const a = scene.axisLine, n = vunit(a.n), col = a.color || 'var(--bl-gold)';
        line(seg3(vsc(n, -1.25), vsc(n, 1.25), 60), { color: col, width: 1.3, opacity: 0.95, layer: 'mid' }, L);
        if (a.sense) {
          const e1 = perp(n), e2 = vcross(n, e1);
          const arc = circle3(vsc(n, 1.16), e1, e2, 0.11, 0.3, 1.75 * Math.PI, 40);
          line(arc, { color: col, width: 1.3 }, L);
          L.front.push(head(arc[arc.length - 4], arc[arc.length - 1], col, 7, hidden(arc[arc.length - 1]) ? 0.5 : 1));
        }
        if (a.ends) {
          for (const [s, txt] of [[1, a.ends[0]], [-1, a.ends[1]]]) {
            const p = vsc(n, s);
            const q = P(p), op = depthOpacity(p);
            L.top.push(`<rect x="${f1(q.x - 5)}" y="${f1(q.y - 5)}" width="10" height="10" rx="1.5" fill="${col}" fill-opacity="${op.toFixed(2)}" stroke="var(--panel)" stroke-width="1"/>`);
            if (txt) L.top.push(label(p, txt, 'bl-small', { radial: true, off: 15, fill: col, opacity: Math.max(0.6, op) }));
          }
        }
      }
      for (const d of scene.dots || []) {
        const q = P(d.p);
        L.front.push(`<circle cx="${f1(q.x)}" cy="${f1(q.y)}" r="${d.r || 2.2}" fill="${d.color || 'var(--bl-violet)'}" fill-opacity="${((d.opacity || 0.8) * depthOpacity(d.p)).toFixed(2)}"/>`);
      }
      for (const ar of scene.arrows || []) {
        const m = ar.m, r = vnorm(m);
        if (r < 1e-6) continue;
        const col = ar.color || 'var(--bl-state)', w = ar.width || 2.6, op = ar.opacity == null ? 1 : ar.opacity;
        const q0 = P([0, 0, 0]), q1 = P(m);
        const layer = ar.layer || 'front';
        L[layer].push(`<line x1="${f1(q0.x)}" y1="${f1(q0.y)}" x2="${f1(q1.x)}" y2="${f1(q1.y)}" stroke="${col}" stroke-width="${w}" stroke-linecap="round" stroke-opacity="${op}"${ar.dash ? ` stroke-dasharray="${ar.dash}"` : ''}/>`);
        if (ar.tip !== false) {
          const dop = depthOpacity(m) * op;
          L.top.push(`<circle cx="${f1(q1.x)}" cy="${f1(q1.y)}" r="${ar.tipR || 6.5}" fill="${col}" fill-opacity="${dop.toFixed(2)}" stroke="var(--panel)" stroke-width="1.6"/>`);
        }
        if (ar.handle) {
          handles[ar.handle] = { p: m, radius: r };
          L.top.push(`<circle cx="${f1(q1.x)}" cy="${f1(q1.y)}" r="18" fill="transparent" class="bl-handle" data-h="${ar.handle}"><title>Drag to move the state</title></circle>`);
        }
        if (ar.label) L.top.push(label(m, ar.label, 'bl-small', { radial: true, off: 16, fill: col }));
      }
      for (const pt of scene.points || []) {
        const q = P(pt.p), op = (pt.opacity == null ? 1 : pt.opacity) * depthOpacity(pt.p);
        const col = pt.color || 'var(--bl-state)', r = pt.r || 5;
        if (pt.hollow) L.top.push(`<circle cx="${f1(q.x)}" cy="${f1(q.y)}" r="${r}" fill="var(--panel)" fill-opacity="${(0.85 * op).toFixed(2)}" stroke="${col}" stroke-width="1.8" stroke-opacity="${op.toFixed(2)}"/>`);
        else L.top.push(`<circle cx="${f1(q.x)}" cy="${f1(q.y)}" r="${r}" fill="${col}" fill-opacity="${op.toFixed(2)}" stroke="var(--panel)" stroke-width="1.4"/>`);
        if (pt.label) L.top.push(label(pt.p, pt.label, pt.labelClass || 'bl-small', { side: 'left', radial: !!pt.radial, off: pt.labelOff || 15, fill: col, opacity: Math.max(0.6, op) }));
        if (pt.handle) {
          handles[pt.handle] = { p: pt.p, radius: vnorm(pt.p) };
          L.top.push(`<circle cx="${f1(q.x)}" cy="${f1(q.y)}" r="17" fill="transparent" class="bl-handle" data-h="${pt.handle}"><title>Drag</title></circle>`);
        }
      }
      const cards = [[[0, 0, 1], '|0⟩'], [[0, 0, -1], '|1⟩'], [[1, 0, 0], '|+⟩'], [[-1, 0, 0], '|−⟩'], [[0, 1, 0], '|+i⟩'], [[0, -1, 0], '|−i⟩']];
      const cardLabels = [];
      for (const [p, t] of cards) {
        const q = P(p), h = hidden(p);
        L.front.push(`<circle cx="${f1(q.x)}" cy="${f1(q.y)}" r="2.6" fill="var(--bl-axis)" fill-opacity="${h ? 0.45 : 0.95}"/>`);
        cardLabels.push(label(p, t, 'bl-ket'));
      }
      for (const [e, t] of axes) cardLabels.push(label(vsc(e, 1.42), t, 'bl-axis', { at: [0, 0], anchor: 'middle', opacity: hidden(vsc(e, 1.42)) ? 0.5 : 1 }));
      sceneG.innerHTML = L.back.join('') + disc + L.mid.join('') + L.front.join('') + cardLabels.join('') + L.top.join('');
    }

    /* Pointer: drag a handle along its sphere of constant length, or drag the background to turn the view. */
    let drag = null;
    function local(e) {
      const rect = svg.getBoundingClientRect();
      const k = rect.width > 0 ? W / rect.width : 1;
      const x = (e.clientX - rect.left) * k, y = (e.clientY - rect.top) * (rect.height > 0 ? H / rect.height : 1);
      return { X: (x - cx) / R, Y: (cy - y) / R };
    }
    function onDown(e) {
      if (e.button !== undefined && e.button !== 0) return;
      const t = e.target.closest ? e.target.closest('[data-h]') : null;
      if (t && handles[t.dataset.h]) {
        const h = handles[t.dataset.h];
        drag = { kind: 'handle', id: t.dataset.h, radius: Math.max(h.radius, 1e-3), sign: vdot(h.p, c) >= -1e-9 ? 1 : -1 };
        svg.classList.add('is-dragging');
      } else {
        drag = { kind: 'cam', x: e.clientX, y: e.clientY, az: cam.az, el: cam.el };
        svg.classList.add('is-turning');
      }
      try { svg.setPointerCapture(e.pointerId); } catch (err) { /* capture is optional */ }
      e.preventDefault();
    }
    function onMove(e) {
      if (!drag) return;
      if (drag.kind === 'cam') {
        const rect = svg.getBoundingClientRect();
        const k = 360 / Math.max(240, rect.width) * 0.75;
        let az = drag.az - (e.clientX - drag.x) * k;
        az = ((az + 180) % 360 + 360) % 360 - 180;
        cam.az = az;
        cam.el = vclamp(drag.el + (e.clientY - drag.y) * k, -90, 90);
        basis();
        if (opts.onCamera) opts.onCamera({ az: cam.az, el: cam.el });
      } else {
        let { X, Y } = local(e);
        const rr = drag.radius, q = X * X + Y * Y;
        let d;
        if (q >= rr * rr) { const s = rr / Math.sqrt(q); X *= s; Y *= s; d = 0; }
        else d = drag.sign * Math.sqrt(rr * rr - q);
        const p = vadd(vadd(vsc(u, X), vsc(v, Y)), vsc(c, d));
        if (opts.onHandle) opts.onHandle(drag.id, p);
      }
    }
    function onEnd(e) {
      if (!drag) return;
      drag = null;
      svg.classList.remove('is-dragging', 'is-turning');
      try { svg.releasePointerCapture(e.pointerId); } catch (err) { /* capture is optional */ }
      if (opts.onDragEnd) opts.onDragEnd();
    }
    svg.addEventListener('pointerdown', onDown);
    svg.addEventListener('pointermove', onMove);
    svg.addEventListener('pointerup', onEnd);
    svg.addEventListener('pointercancel', onEnd);
    return {
      render,
      setCamera(cm) { cam.az = cm.az; cam.el = vclamp(cm.el, -90, 90); basis(); },
      getCamera: () => ({ az: cam.az, el: cam.el }),
      project: P,
      destroy() {
        svg.removeEventListener('pointerdown', onDown);
        svg.removeEventListener('pointermove', onMove);
        svg.removeEventListener('pointerup', onEnd);
        svg.removeEventListener('pointercancel', onEnd);
      },
    };
  }

  /* Colours: the course theme tokens. The sphere's shading is lighter toward the upper left in light themes and a
     lifted navy in dark ones; both are mixed from the theme's own surface colours. */
  const SPHERE_STYLE = `
.ROOT{--bl-state:var(--plot-primary);--bl-gold:var(--plot-secondary);--bl-violet:var(--plot-tertiary);--bl-blue:var(--plot-input);--bl-axis:var(--muted);--bl-grid:var(--plot-reference);--bl-shadow:#000;
--sph-hi:color-mix(in srgb,var(--panel) 55%,#fff);--sph-mid:color-mix(in srgb,var(--raised) 35%,var(--panel));--sph-lo:color-mix(in srgb,var(--raised) 70%,var(--muted));--sph-rim:color-mix(in srgb,var(--muted) 60%,var(--panel));--sph-glint:#fff}
body:is([data-theme=black],[data-theme=midnight],[data-theme=plum]) .ROOT{--sph-hi:color-mix(in srgb,var(--raised) 78%,var(--plot-input));--sph-mid:color-mix(in srgb,var(--raised) 60%,var(--panel));--sph-lo:color-mix(in srgb,var(--bg) 80%,#000);--sph-rim:color-mix(in srgb,var(--muted) 55%,var(--panel));--sph-glint:color-mix(in srgb,var(--plot-input) 70%,#fff)}
.ROOT svg.bl-sphere{display:block;width:100%;height:auto;max-width:500px;margin:0 auto;touch-action:none;cursor:grab;user-select:none;-webkit-user-select:none}
.ROOT svg.bl-sphere.is-turning{cursor:grabbing}
.ROOT svg.bl-sphere .bl-handle{cursor:grab}
.ROOT svg.bl-sphere.is-dragging,.ROOT svg.bl-sphere.is-dragging .bl-handle{cursor:grabbing}
.ROOT .bl-ket{font:17px KaTeX_Main,'Times New Roman',serif;fill:var(--text)}
.ROOT .bl-axis{font:italic 19px KaTeX_Math,'Times New Roman',serif;fill:var(--bl-axis)}
.ROOT .bl-ang{font:italic 17px KaTeX_Math,'Times New Roman',serif}
.ROOT .bl-small{font:600 15px var(--sans);fill:var(--text)}
.ROOT .bl-grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(340px,100%),1fr));gap:6px 22px;align-items:start}
.ROOT .bl-stage,.ROOT .bl-info{min-width:0}
.ROOT .bl-viewrow{display:grid;grid-template-columns:minmax(0,1fr) minmax(0,1fr) auto;gap:2px 14px;align-items:end;margin:0 4px 4px;font-size:12px}
.ROOT .bl-viewrow label{font-size:12px;display:flex;justify-content:space-between;gap:6px;flex-wrap:wrap}
.ROOT .bl-viewrow output{color:var(--teal);font-variant-numeric:tabular-nums}
.ROOT .bl-viewrow input[type=range]{min-height:24px;flex-basis:100%}
.ROOT .bl-viewrow button,.ROOT .bl-info button{font-size:12px;padding:4px 10px;min-height:32px}
.ROOT .bl-legend{display:flex;flex-wrap:wrap;gap:4px 14px;font-size:12px;color:var(--muted);margin:4px 4px 8px;line-height:1.4}
.ROOT .bl-legend span{display:inline-flex;align-items:center;gap:5px}
.ROOT .bl-legend svg{width:22px;height:12px;flex:none}
.ROOT .bl-check{display:flex;gap:8px;align-items:center;font-size:13px;margin:4px 4px}
.ROOT .bl-check input{min-height:auto}
.ROOT .bl-card{border:1px solid var(--line);border-radius:6px;padding:10px 14px 8px;margin:0 0 12px;min-width:0;background:var(--panel)}
.ROOT h4.bl-h{font:15px/1.3 var(--serif);margin:0 0 6px}
.ROOT .bl-note{font-size:12.5px;line-height:1.5;color:var(--muted);margin:4px 0 6px}
.ROOT .bl-note .katex{font-size:1em}
.ROOT .bl-ro{display:grid;grid-template-columns:7.6em minmax(0,1fr);gap:7px 10px;align-items:center;font-size:14px;line-height:1.4}
.ROOT .bl-ro>.k{color:var(--muted);font-size:12px;line-height:1.35}
.ROOT .bl-ro>.v{min-width:0;display:flex;flex-wrap:wrap;gap:4px 14px;align-items:center;overflow-x:auto}
.ROOT .bl-ro>.v>span{min-width:0;max-width:100%}
.ROOT .bl-row{display:flex;flex-wrap:wrap;gap:6px;align-items:center;margin:6px 0}
.ROOT .bl-bars{display:grid;grid-template-columns:auto minmax(0,1fr) auto;gap:4px 8px;align-items:center;font-size:13px;margin:6px 0}
.ROOT .bl-bar{height:9px;background:var(--raised);border-radius:5px;overflow:hidden}
.ROOT .bl-bar>span{display:block;height:100%;background:var(--bl-gold);border-radius:5px}
.ROOT .bl-bar.minus>span{background:var(--bl-violet)}
.ROOT .bl-num{font-variant-numeric:tabular-nums}
@media (max-width:520px){.ROOT .bl-ro{grid-template-columns:minmax(0,1fr);gap:2px}.ROOT .bl-ro>.k{margin-top:6px}.ROOT .bl-viewrow{grid-template-columns:minmax(0,1fr) minmax(0,1fr)}.ROOT .bl-viewrow button{grid-column:1/-1;justify-self:start}}
`;

  const LOCAL_STYLE = `
.bl-root .bl-amps{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:6px 10px;margin:4px 0}
.bl-root .bl-amps>div{display:flex;flex-direction:column;justify-content:flex-end}
.bl-root .bl-amps label{display:block;font-size:12px;color:var(--muted);margin-bottom:2px}
.bl-root .bl-amps input{width:100%;box-sizing:border-box;font:14px var(--sans);padding:4px 6px;min-height:32px;background:var(--bg);color:var(--text);border:1px solid var(--line);border-radius:4px}
`;

  StudyLab.register('bloch-states', function mount(root, ctx) {
    const M = ctx.model, state = ctx.state;
    const doc = root.ownerDocument || document;
    const PI = Math.PI, DEG = PI / 180;
    root.classList.add('bl-root');
    const style = doc.createElement('style');
    style.textContent = SPHERE_STYLE.replace(/\.ROOT/g, '.bl-root') + LOCAL_STYLE;
    root.appendChild(style);
    const layout = ctx.layout(root, { readouts: 'below' });
    // Rounding residue such as 2e-16 reads as 0 in the readouts.
    const tidy = (x) => (Math.abs(x) < 5e-13 ? 0 : x);
    ctx.controls.fromCard(layout.controls);

    const el = (tag, cls, parent, text) => {
      const node = doc.createElement(tag);
      if (cls) node.className = cls;
      if (text !== undefined) node.textContent = text;
      if (parent) parent.appendChild(node);
      return node;
    };
    const tx = (node, tex) => { node.innerHTML = ctx.tex(tex); return node; };
    const texText = (s) => String(s).split(/(\$[^$]+\$)/).map((part) =>
      (part.length > 1 && part.startsWith('$') && part.endsWith('$') ? ctx.tex(part.slice(1, -1)) : escapeText(part))).join('');
    const html = (node, s) => { node.innerHTML = texText(s); return node; };
    const num = M.num;

    /* ---------- the stage: sphere, view controls, legend ---------- */
    const grid = el('div', 'bl-grid', layout.plots);
    const stage = el('div', 'bl-stage', grid);
    const svg = doc.createElementNS(SVG_NS, 'svg');
    svg.setAttribute('class', 'bl-sphere');
    svg.setAttribute('role', 'img');
    svg.setAttribute('aria-label', 'Bloch sphere with the state as an arrow from the center. Drag the background to turn the view; drag the end of the arrow to move the state.');
    stage.appendChild(svg);
    const viewRow = el('div', 'bl-viewrow', stage);
    const viewKnob = (name, min, max, value) => {
      const lab = el('label', '', viewRow);
      el('span', '', lab, name);
      const out = el('output', '', lab);
      const input = el('input', '', lab);
      input.type = 'range'; input.min = min; input.max = max; input.step = 1; input.value = value;
      return { input, out };
    };
    const elKnob = viewKnob('View elevation', -90, 90, CAMERA.el);
    const azKnob = viewKnob('View azimuth', -180, 180, CAMERA.az);
    const resetView = el('button', '', viewRow, 'Reset view');
    resetView.type = 'button';
    const anglesBox = el('label', 'bl-check', stage);
    const anglesCheck = el('input', '', anglesBox); anglesCheck.type = 'checkbox'; anglesCheck.checked = true;
    html(el('span', '', anglesBox), 'Mark $\\theta$ and $\\phi$ on the sphere');
    const measBox = el('label', 'bl-check', stage);
    const measCheck = el('input', '', measBox); measCheck.type = 'checkbox'; measCheck.checked = false;
    el('span', '', measBox, 'Show the measurement axis and its two outcome states');
    const legend = el('div', 'bl-legend', stage);
    legend.setAttribute('aria-hidden', 'true');
    legend.innerHTML = [
      '<span><svg viewBox="0 0 22 12"><line x1="1" y1="6" x2="15" y2="6" stroke="var(--bl-state)" stroke-width="2.4"/><circle cx="16" cy="6" r="4.5" fill="var(--bl-state)"/></svg>state</span>',
      '<span><svg viewBox="0 0 22 12"><circle cx="11" cy="6" r="4.2" fill="var(--panel)" stroke="var(--bl-state)" stroke-width="1.6"/></svg>orthogonal state or eigenstates</span>',
      '<span><svg viewBox="0 0 22 12"><rect x="6" y="1" width="10" height="10" rx="1.5" fill="var(--bl-gold)"/></svg>outcome states</span>',
      '<span><svg viewBox="0 0 22 12"><line x1="1" y1="6" x2="21" y2="6" stroke="var(--bl-violet)" stroke-width="1.6"/></svg>mixture chord</span>',
      '<span><svg viewBox="0 0 22 12"><line x1="1" y1="6" x2="21" y2="6" stroke="var(--bl-grid)" stroke-width="1.2" stroke-dasharray="3 3"/></svg>behind the sphere</span>',
    ].join('');

    /* ---------- the information column ---------- */
    const info = el('div', 'bl-info', grid);
    const card = (title, question) => {
      const c = el('div', 'bl-card', info);
      el('h4', 'bl-h', c, title);
      if (question) html(el('p', 'bl-note', c), question);
      return c;
    };
    const roGrid = (parent) => el('div', 'bl-ro', parent);
    const roRow = (g, key) => {
      const k = el('div', 'k', g);
      html(k, key);
      const v = el('div', 'v', g);
      return { k, v };
    };

    const setCard = card('Set the state', 'Two angles fix a pure state. Drag the end of the arrow, use the knobs or type amplitudes; all of them follow each other.');
    const amps = el('div', 'bl-amps', setCard);
    const ampInput = (labelTex, suffix, step) => {
      const box = el('div', '', amps);
      const lab = el('label', '', box);
      lab.innerHTML = ctx.tex(labelTex) + escapeText(suffix);
      const input = el('input', '', box);
      input.type = 'number'; input.step = step;
      input.id = ctx.id + '-amp-' + amps.children.length;
      lab.htmlFor = input.id;
      return input;
    };
    const a0In = ampInput('\\alpha_0', ' (real, at least 0)', '0.01');
    const a1In = ampInput('|\\alpha_1|', '', '0.01');
    const argIn = ampInput('\\arg\\alpha_1/\\pi', '', '0.05');
    a0In.min = '0'; a1In.min = '0';
    html(el('p', 'bl-note', setCard), 'The state uses the normalized amplitudes; the ket below shows them.');
    html(el('p', 'bl-note', setCard), 'The global phase $e^{i\\gamma}$ multiplies both amplitudes, so the written ket changes; $\\hat\\rho$ does not, so the point stays.');
    html(el('p', 'bl-note', setCard), 'A length below 1 puts the point inside the ball: a mixed state, which no ket describes.');

    const readCard = card('What the point encodes', 'What can you read off the point about the state and its measurements?');
    const rg = roGrid(readCard);
    const rKet = roRow(rg, 'Ket');
    const ketSpan = el('span', '', rKet.v), colSpan = el('span', '', rKet.v);
    const noKet = el('span', 'bl-note', rKet.v, 'None: a point inside the ball is a mixed state.');
    const rM = roRow(rg, 'Bloch vector');
    const mSpan = el('span', '', rM.v);
    const rRho = roRow(rg, 'Density matrix');
    const rhoSpan = el('span', '', rRho.v);
    tx(el('span', '', rRho.v), '=\\tfrac12\\begin{pmatrix}1+m_z&m_x-im_y\\\\m_x+im_y&1-m_z\\end{pmatrix}');
    const rPop = roRow(rg, 'Populations');
    const p0Span = el('span', '', rPop.v), p1Span = el('span', '', rPop.v);
    const rPur = roRow(rg, 'Purity');
    const purSpan = el('span', '', rPur.v);
    const rEig = roRow(rg, 'Eigenvalues of $\\hat\\rho$');
    const eigSpan = el('span', '', rEig.v), eigDirSpan = el('span', '', rEig.v);
    const rOrth = roRow(rg, 'Orthogonal state');
    const orthSpan = el('span', '', rOrth.v), orthNote = el('span', 'bl-note', rOrth.v);

    const mixCard = card('Mix two pure states', 'If a source sends the state $A$ with probability $p$ and the state $B$ otherwise, can the result tell you which pair it was?');
    const mixBox = el('label', 'bl-check', mixCard);
    const mixCheck = el('input', '', mixBox); mixCheck.type = 'checkbox';
    html(el('span', '', mixBox), 'Build the state from $A$ and $B$');
    const mixBody = el('div', '', mixCard);
    const pairRow = el('div', 'bl-row', mixBody);
    const pairBtn = el('button', '', pairRow); pairBtn.type = 'button';
    html(pairBtn, 'Another pair with the same $\\hat\\rho$');
    const eigBtn = el('button', '', pairRow, 'The eigenstate pair'); eigBtn.type = 'button';
    const mg = roGrid(mixBody);
    const mixRho = el('span', '', roRow(mg, 'Mixture').v);
    const mixM = el('span', '', roRow(mg, 'Its point').v);
    const pairNote = el('p', 'bl-note', mixBody);
    html(el('p', 'bl-note', mixBody), 'The point lies on the chord from $A$ to $B$. Every chord through it gives the same $\\hat\\rho$, so no measurement can tell the pairs apart.');

    const measCard = card('Measure along an axis', 'What does a measurement along a unit axis $\\mathbf n$ give, and how well do $N$ shots pin it down?');
    const ng = roGrid(measCard);
    const nSpan = el('span', '', roRow(ng, 'Axis').v);
    const bars = el('div', 'bl-bars', measCard);
    const bar = (tex, minus) => {
      tx(el('span', '', bars), tex);
      const b = el('div', 'bl-bar' + (minus ? ' minus' : ''), bars);
      const fill = el('span', '', b);
      const v = el('span', 'bl-num', bars);
      return { fill, v };
    };
    const barPlus = bar('P(+\\mathbf n)=\\tfrac{1+\\mathbf m\\cdot\\mathbf n}{2}', false);
    const barMinus = bar('P(-\\mathbf n)=\\tfrac{1-\\mathbf m\\cdot\\mathbf n}{2}', true);
    html(el('p', 'bl-note', measCard), 'Outcome $+1$ leaves the qubit in the state at $+\\mathbf n$, outcome $-1$ in the state at $-\\mathbf n$: the two squares on the sphere.');
    const runRow = el('div', 'bl-row', measCard);
    const runBtn = el('button', '', runRow); runBtn.type = 'button';
    const shotBars = el('div', 'bl-bars', measCard);
    const shotBar = (sign, minus) => {
      el('span', '', shotBars, sign);
      const b = el('div', 'bl-bar' + (minus ? ' minus' : ''), shotBars);
      const fill = el('span', '', b);
      const v = el('span', 'bl-num', shotBars);
      return { fill, v };
    };
    const shotPlus = shotBar('+1', false), shotMinus = shotBar('−1', true);
    const shotText = el('p', 'bl-note', measCard);

    /* ---------- the probability plot ---------- */
    const plotBox = el('div', '', layout.plots);
    const tilt = ctx.plot(plotBox, {
      title: 'Outcome probability as the axis tilts',
      x: { label: 'Tilt of the axis from +z, along the meridian of the chosen axis (degrees)', domain: [0, 180] },
      y: { label: 'Probability of outcome +1', domain: [0, 1] },
      legend: true,
    });

    /* ---------- the sphere ---------- */
    let showAngles = true, showMeas = false;
    let busy = false;
    const setMany = (obj) => {
      busy = true;
      try { for (const [k, v] of Object.entries(obj)) state.set(k, v); } finally { busy = false; }
      render();
    };
    const deg = (rad) => rad / DEG;
    const wrapDeg = (d) => { let x = d % 360; if (x < 0) x += 360; return x >= 360 ? 0 : x; };
    const sphere = createSphere(svg, {
      idPrefix: ctx.id,
      onCamera: (cm) => { syncCamera(cm); drawSphere(); },
      onHandle: (id, p) => {
        const a = M.anglesFromBloch(p);
        const v = state.all();
        if (id === 'tip') {
          const next = { theta: deg(a.theta) };
          if (!a.atPole) next.phi = wrapDeg(deg(a.phi));
          setMany(next);
        } else if (id === 'A' || id === 'B') {
          const s = id === 'A' ? '_a' : '_b';
          const next = { ['theta' + s]: deg(a.theta) };
          if (!a.atPole) next['phi' + s] = wrapDeg(deg(a.phi));
          else next['phi' + s] = v['phi' + s];
          pairCount = 0;
          setMany(next);
        }
      },
    });
    function syncCamera(cm) {
      elKnob.input.value = String(Math.round(cm.el)); elKnob.out.textContent = Math.round(cm.el) + '°';
      azKnob.input.value = String(Math.round(cm.az)); azKnob.out.textContent = Math.round(cm.az) + '°';
    }
    syncCamera(CAMERA);
    const onView = () => {
      sphere.setCamera({ el: Number(elKnob.input.value), az: Number(azKnob.input.value) });
      syncCamera(sphere.getCamera());
      drawSphere();
    };
    elKnob.input.addEventListener('input', onView);
    azKnob.input.addEventListener('input', onView);
    resetView.addEventListener('click', () => { sphere.setCamera(CAMERA); syncCamera(CAMERA); drawSphere(); });
    anglesCheck.addEventListener('change', () => { showAngles = anglesCheck.checked; drawSphere(); });
    measCheck.addEventListener('change', () => { showMeas = measCheck.checked; drawSphere(); });

    /* ---------- amplitudes ---------- */
    let ampsTyped = false, typedNow = false;
    function fromAmplitudes() {
      const a0 = Math.max(0, Number(a0In.value) || 0), a1 = Math.max(0, Number(a1In.value) || 0), ph = (Number(argIn.value) || 0) * PI;
      if (a0 + a1 <= 0) return;
      ampsTyped = true; typedNow = true;
      try { setMany({ mix: false, theta: deg(2 * Math.atan2(a1, a0)), phi: wrapDeg(deg(ph)), r: 1, gamma: 0 }); } finally { typedNow = false; }
    }
    for (const input of [a0In, a1In, argIn]) input.addEventListener('change', fromAmplitudes);
    function refreshAmplitudes(res) {
      if (ampsTyped) return;
      const pure = res.mode === 'pure' || (res.mode === 'mixture' && res.ket);
      const a = M.anglesFromBloch(res.m);
      const set = (input, v) => {
        input.placeholder = pure ? '' : 'mixed';
        if (doc.activeElement !== input) input.value = pure ? v : '';
      };
      const a0 = Math.cos(a.theta / 2), a1 = Math.sin(a.theta / 2);
      set(a0In, num(a0, 3)); set(a1In, num(a1, 3)); set(argIn, num(a1 > 1e-9 && !a.atPole ? a.phi / PI : 0, 3));
    }

    /* ---------- mixture ---------- */
    let lastPointM = [0, 0, 1], lastMixM = null, pairCount = 0, pairKind = '', pairSeed = 101, pairing = false;
    function enterMix() {
      const m = lastPointM, r = M.norm(m);
      let next;
      if (r < 0.999) {
        next = chordValues(M.randomChordThrough(m, M.rng(pairSeed++)));
        pairCount = 1; pairKind = 'random';
      } else {
        next = { theta_a: 60, phi_a: 0, theta_b: 120, phi_b: 180, p: 0.5 };
        pairCount = 0;
      }
      pairing = true;
      setMany(next);
      pairing = false;
    }
    function leaveMix() {
      if (!lastMixM) return;
      const a = M.anglesFromBloch(lastMixM);
      const next = { r: Math.min(1, a.r), gamma: 0 };
      if (a.r > 1e-9) { next.theta = deg(a.theta); if (!a.atPole) next.phi = wrapDeg(deg(a.phi)); }
      setMany(next);
    }
    function chordValues(ch) {
      const v = state.all();
      const a = M.anglesFromBloch(ch.A), b = M.anglesFromBloch(ch.B);
      return {
        theta_a: deg(a.theta), phi_a: a.atPole ? v.phi_a : wrapDeg(deg(a.phi)),
        theta_b: deg(b.theta), phi_b: b.atPole ? v.phi_b : wrapDeg(deg(b.phi)),
        p: ch.p,
      };
    }
    const mixToggle = layout.controls.querySelector ? layout.controls.querySelector(`[id="${ctx.id}-mix"]`) : null;
    if (mixToggle) mixToggle.addEventListener('change', () => { if (mixToggle.checked) enterMix(); else leaveMix(); });
    mixCheck.addEventListener('change', () => {
      const on = mixCheck.checked;
      state.set('mix', on);
      if (on) enterMix(); else leaveMix();
    });
    pairBtn.addEventListener('click', () => {
      const m = M.compute(state.all()).m;
      pairing = true;
      setMany(chordValues(M.randomChordThrough(m, M.rng(pairSeed++))));
      pairing = false;
      pairCount += 1; pairKind = 'random';
      renderMix(M.compute(state.all()));
    });
    eigBtn.addEventListener('click', () => {
      const m = M.compute(state.all()).m;
      pairing = true;
      setMany(chordValues(M.eigenChord(m)));
      pairing = false;
      pairCount += 1; pairKind = 'eigen';
      renderMix(M.compute(state.all()));
    });

    /* ---------- shots ---------- */
    let run = 0, lastRun = null;
    const signature = (v) => JSON.stringify(Object.assign({}, v, { shots: 0 }));
    runBtn.addEventListener('click', () => {
      const v = state.all(), res = M.compute(v);
      run += 1;
      const s = M.shots(v.shots, res.axis.plus, run);
      lastRun = Object.assign({ run, sig: signature(v), mn: res.axis.mn, plus: res.axis.plus, tiltDeg: res.axis.tiltDeg }, s);
      if (!showMeas) { showMeas = true; measCheck.checked = true; }
      render();
    });

    /* ---------- rendering ---------- */
    let prevAxis = null;
    function renderInfo(res) {
      const { m, ket, r } = res;
      if (ket) {
        tx(ketSpan, '|\\psi\\rangle=' + M.ketTex(ket));
        tx(colSpan, '=' + M.colTex(ket));
        ketSpan.hidden = false; colSpan.hidden = false; noKet.hidden = true;
      } else { ketSpan.hidden = true; colSpan.hidden = true; noKet.hidden = false; }
      tx(mSpan, '\\mathbf m=(\\langle\\hat\\sigma_x\\rangle,\\langle\\hat\\sigma_y\\rangle,\\langle\\hat\\sigma_z\\rangle)=' + M.vecTex(m));
      tx(rhoSpan, '\\hat\\rho=' + M.matTex(res.rho));
      tx(p0Span, 'P_0=\\tfrac{1+m_z}{2}=' + num(res.P0));
      tx(p1Span, 'P_1=\\tfrac{1-m_z}{2}=' + num(res.P1));
      tx(purSpan, 'r=|\\mathbf m|=' + num(r) + ',\\quad\\mathrm{Tr}\\,\\hat\\rho^2=\\tfrac{1+r^2}{2}=' + num(res.purity));
      tx(eigSpan, '\\lambda_\\pm=\\tfrac{1\\pm r}{2}=' + num(res.lambdaPlus) + ',\\ ' + num(res.lambdaMinus));
      if (res.eigDir) {
        const a = M.anglesFromBloch(res.eigDir);
        tx(eigDirSpan, '\\lambda_+\\text{ belongs to the pure state at }\\mathbf m/r:\\ \\theta=' + M.piTex(a.theta) + (a.atPole ? '' : ',\\ \\phi=' + M.piTex(a.phi)));
      } else tx(eigDirSpan, '\\hat\\rho=\\hat I/2:\\ \\text{every direction is an eigenstate}');
      if (ket) {
        html(rOrth.k, 'Orthogonal state');
        tx(orthSpan, '|\\psi^\\perp\\rangle=' + M.ketTex(res.orth));
        html(orthNote, 'The antipode, at $-\\mathbf m$ (the open circle): $\\langle\\psi^\\perp|\\psi\\rangle=0$.');
      } else if (res.eigDir) {
        html(rOrth.k, 'Spectral form');
        tx(orthSpan, '\\hat\\rho=' + num(res.lambdaPlus) + '\\,|{+\\mathbf n}\\rangle\\langle{+\\mathbf n}|+' + num(res.lambdaMinus) + '\\,|{-\\mathbf n}\\rangle\\langle{-\\mathbf n}|');
        html(orthNote, 'Here $\\mathbf n=\\mathbf m/r$; the two eigenstates are the open circles where the line through the point meets the sphere.');
      } else {
        html(rOrth.k, 'Spectral form');
        tx(orthSpan, '\\hat\\rho=\\tfrac12|0\\rangle\\langle0|+\\tfrac12|1\\rangle\\langle1|=\\tfrac12|+\\rangle\\langle+|+\\tfrac12|-\\rangle\\langle-|');
        html(orthNote, 'At the center every pair of opposite points is an eigenbasis.');
      }
    }
    function renderMix(res) {
      const on = res.params.mix;
      mixCheck.checked = on;
      mixBody.hidden = !on;
      if (!on) return;
      const p = res.params.p;
      tx(mixRho, '\\hat\\rho=' + num(p) + '\\,|A\\rangle\\langle A|+' + num(1 - p) + '\\,|B\\rangle\\langle B|');
      tx(mixM, '\\mathbf m=p\\,\\mathbf m_A+(1-p)\\,\\mathbf m_B=' + M.vecTex(res.m));
      if (pairCount > 1 && pairKind === 'eigen') html(pairNote, `Pair ${pairCount}: the eigenstates, on the diameter through the point, with weights $(1\\pm r)/2$. Same point, same $\\hat\\rho$.`);
      else if (pairCount > 1) html(pairNote, `Pair ${pairCount}: a new chord through the same point. $A$, $B$ and $p$ all changed; $\\mathbf m$ and $\\hat\\rho$ did not.`);
      else pairNote.textContent = '';
    }
    function renderMeasure(res, v) {
      const ax = res.axis;
      tx(nSpan, '\\mathbf n=' + M.vecTex(ax.n) + ',\\quad\\mathbf m\\cdot\\mathbf n=' + num(ax.mn));
      barPlus.fill.style.width = (100 * ax.plus).toFixed(1) + '%';
      barMinus.fill.style.width = (100 * ax.minus).toFixed(1) + '%';
      barPlus.v.textContent = num(ax.plus); barMinus.v.textContent = num(ax.minus);
      runBtn.textContent = `Run ${v.shots} ${v.shots === 1 ? 'shot' : 'shots'}`;
      const s = lastRun && lastRun.sig === signature(v) ? lastRun : null;
      shotBars.hidden = !s;
      if (!s) { shotText.textContent = 'Each run draws new counts from the exact probabilities.'; return null; }
      shotPlus.fill.style.width = (100 * s.k / s.N).toFixed(1) + '%';
      shotMinus.fill.style.width = (100 * (s.N - s.k) / s.N).toFixed(1) + '%';
      shotPlus.v.textContent = String(s.k); shotMinus.v.textContent = String(s.N - s.k);
      const sd = Math.sqrt(Math.max(0, 1 - s.mn * s.mn) / s.N);
      html(shotText, `Run ${s.run}: $N_+=${s.k}$, $N_-=${s.N - s.k}$. The estimate $(N_+-N_-)/N=${num(s.estimate)}$ scatters about $\\mathbf m\\cdot\\mathbf n=${num(s.mn)}$ with standard deviation ${num(sd)} for this $N$.`);
      return s;
    }
    function renderPlot(res, s) {
      const ax = res.axis;
      const series = [
        { id: 'curve', label: 'P(+n) along the meridian', role: 'primary', points: res.curve },
        { id: 'axis', label: 'the chosen axis', role: 'secondary', kind: 'scatter', width: 3, points: [[ax.tiltDeg, ax.plus]] },
      ];
      if (s) {
        const f = s.k / s.N, sd = Math.sqrt(Math.max(0, s.plus * (1 - s.plus)) / s.N);
        series.push({ id: 'shots', label: 'fraction N+/N of the last run', role: 'tertiary', kind: 'scatter', width: 3, points: [[s.tiltDeg, f]] });
        series.push({ id: 'spread', label: 'one standard deviation', role: 'tertiary', width: 2, points: [[s.tiltDeg, Math.max(0, f - sd)], [s.tiltDeg, Math.min(1, f + sd)]] });
      }
      tilt.update(series, [{ type: 'hline', y: 0.5, role: 'reference' }]);
    }
    function renderReadouts(res, s) {
      ctx.readouts(layout.readouts, [
        { tex: 'P_0', value: tidy(res.P0), digits: 3 },
        { tex: 'P_1', value: tidy(res.P1), digits: 3 },
        { tex: '|\\mathbf m|', value: tidy(res.r), digits: 3 },
        { tex: '\\mathrm{Tr}\\,\\hat\\rho^2', value: tidy(res.purity), digits: 3 },
        { tex: 'P(+\\mathbf n)', value: tidy(res.axis.plus), digits: 3 },
        { label: 'Last run, outcomes $+1$', value: s ? `${s.k} of ${s.N}` : 'none yet' },
      ]);
    }
    function drawSphere(res = M.compute(state.all())) {
      const m = res.m, r = res.r, mixOn = res.params.mix;
      const scene = { arrows: [], points: [], curves: [] };
      if (showAngles && r > 1e-6 && !mixOn) scene.angles = { m };
      if (showMeas) scene.axisLine = { n: res.axis.n, color: 'var(--bl-gold)', ends: ['+', '−'] };
      if (mixOn) {
        const a = res.mixture.mA, b = res.mixture.mB, N = 40, chord = [];
        for (let i = 0; i <= N; i++) chord.push(M.add3(M.scale3(a, 1 - i / N), M.scale3(b, i / N)));
        scene.curves.push({ pts: chord, color: 'var(--bl-violet)', width: 1.6, layer: 'mid' });
        scene.arrows.push({ m: a, color: 'var(--bl-violet)', width: 1.2, dash: '4 3', tip: false, layer: 'mid' });
        scene.arrows.push({ m: b, color: 'var(--bl-violet)', width: 1.2, dash: '4 3', tip: false, layer: 'mid' });
        scene.points.push({ p: a, color: 'var(--bl-violet)', r: 6.5, handle: 'A', label: 'A' });
        scene.points.push({ p: b, color: 'var(--bl-violet)', r: 6.5, handle: 'B', label: 'B' });
      }
      if (r > 1e-6) {
        const n = M.scale3(m, 1 / r);
        if (r < 0.999) {
          const ext = [], back = [];
          for (let i = 0; i <= 20; i++) ext.push(M.scale3(n, r + (1 - r) * i / 20));
          for (let i = 0; i <= 30; i++) back.push(M.scale3(n, -i / 30));
          scene.curves.push({ pts: ext, color: 'var(--bl-state)', width: 1.1, dash: '2 3', opacity: 0.8, layer: 'mid' });
          scene.curves.push({ pts: back, color: 'var(--bl-state)', width: 1.1, dash: '2 3', opacity: 0.6, layer: 'mid' });
          scene.points.push({ p: n, color: 'var(--bl-state)', r: 4.5, hollow: true, label: 'λ₊' });
          scene.points.push({ p: M.scale3(n, -1), color: 'var(--bl-state)', r: 4.5, hollow: true, label: 'λ₋' });
        } else {
          scene.points.push({ p: M.scale3(n, -1), color: 'var(--bl-state)', r: 5, hollow: true, label: '⊥' });
        }
        scene.arrows.push({ m, color: 'var(--bl-state)', width: 2.8, handle: mixOn ? null : 'tip' });
      } else {
        scene.points.push({ p: [0, 0, 0], color: 'var(--bl-state)', r: 6, label: 'Î/2' });
      }
      sphere.render(scene);
    }
    function render() {
      const v = state.all();
      const res = M.compute(v);
      if (v.mix) lastMixM = res.m; else lastPointM = res.m;
      if (!pairing && v.mix && prevValues && ['theta_a', 'phi_a', 'theta_b', 'phi_b', 'p'].some((k) => prevValues[k] !== v[k])) pairCount = 0;
      const axisKey = [v.axis, v.n_theta, v.n_phi].join();
      if (prevAxis !== null && axisKey !== prevAxis && !showMeas) { showMeas = true; measCheck.checked = true; }
      prevAxis = axisKey;
      if (prevValues && !typedNow && ['theta', 'phi', 'gamma', 'r', 'mix'].some((k) => prevValues[k] !== v[k])) ampsTyped = false;
      prevValues = v;
      renderInfo(res);
      refreshAmplitudes(res);
      renderMix(res);
      const s = renderMeasure(res, v);
      renderPlot(res, s);
      renderReadouts(res, s);
      drawSphere(res);
    }
    let prevValues = null;
    const off = state.onChange(() => { if (!busy) render(); });
    render();
    return {
      destroy() {
        off();
        sphere.destroy();
      },
    };
  });
})();

}).call(window);
