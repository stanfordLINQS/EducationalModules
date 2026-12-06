/* one-bin-at-a-time: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['one-bin-at-a-time'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // Units: kappa = 1, so time is kappa t (energy lifetimes) and x = kappa Delta t. Photon numbers are in photons and
  // amplitudes in square roots of photons. Everything is in the drive frame.
  // c = cos sqrt(x), s = sin sqrt(x), theta = detuning * x (the free rotation per bin), q = e^{i theta} c.
  //
  // Unconditioned state (closed form): rho_k = D(mu_k) sigma_k D(mu_k)^dagger, where sigma_k is the initial centered
  // state after thermal loss with transmissivity c^{2k} and environment nbar (the bins compose to one such channel;
  // the rotations commute with it; the drive only displaces).
  // Count record (exact sampling): the mode is D(nu_k)|phi_k>, |phi_k> a number-state vector kept in 0..MODE_CUTOFF.
  // A bin D(beta)|m> meets it; U D_a(nu) D_b(beta) U^dagger = D_a(c nu - s beta) D_b(c beta + s nu), so the branch of
  // count j is e^{i theta N} D(c nu - s beta) sum_l d_{jl}(c beta + s nu) K_{lm}|phi>, K_{lm} = <l|_b U |m>_b.

  const MODE_CUTOFF = 30, MODE_DIM = MODE_CUTOFF + 1, T_MAX = 8;
  const INPUT_TAIL = 1e-9, COUNT_TAIL = 1e-9, STATE_TAIL = 1e-12, LOSS_WARN = 1e-3;
  const CONTINUUM_SAMPLES = 601, MAX_COUNT = 5000;
  const DEFAULTS = Object.freeze({initial: 'vacuum', initialN: 1, initialThermal: 1,
    initialPhase: 0, x: 0.05, nbar: 0.2, driveN: 2, detuning: 0.4, seed: 36});
  const RANGES = Object.freeze({initialN: [0, 10], initialThermal: [0, 3], initialPhase: [0, 2 * Math.PI], x: [0.01, 0.2],
    nbar: [0, 0.5], driveN: [0, 10], detuning: [-5, 5], seed: [1, 2147483646]});
  const NOTES = Object.freeze({
    follows: 'This record also follows the state of the mode after each count: the thin line in the photons plot and the dots under the bars.',
    hidden: 'Warm bins or a thermal start add photon numbers the counter never sees, so this record shows counts only, not a conditioned state.',
    drive: 'The counts include drive reflected straight from the port.',
    lost: 'This record has more than 0.001 of its probability above 30 photons; its later counts are approximate.'
  });

  const LOGFAC = new Float64Array(2048);
  for (let i = 1; i < LOGFAC.length; i++) LOGFAC[i] = LOGFAC[i - 1] + Math.log(i);
  const abs2 = (r, i) => r * r + i * i;

  function format(value) {
    if (!Number.isFinite(value)) return 'Unavailable';
    if (value === 0) return '0';
    return Number(value.toPrecision(4)).toString().replace(/-/g, '−');
  }
  function parameters(values = {}) {
    const p = {...DEFAULTS, ...values};
    if (!['vacuum', 'Fock', 'coherent', 'thermal'].includes(p.initial)) throw new RangeError('Unknown initial state');
    for (const [key, [lo, hi]] of Object.entries(RANGES)) {
      if (typeof p[key] !== 'number' || !Number.isFinite(p[key])) throw new TypeError(key + ' must be finite');
      if (p[key] < lo - 1e-12 || p[key] > hi + 1e-12) throw new RangeError(key + ' outside range');
    }
    if (!Number.isInteger(p.seed)) throw new RangeError('Record number must be an integer');
    p.x = Math.round(p.x * 100) / 100;
    if (p.initial === 'Fock') p.initialN = Math.floor(p.initialN + 0.5);
    return p;
  }
  function nextSeed(seed) {
    const [lo, hi] = RANGES.seed;
    return seed >= hi ? lo : seed + 1;
  }
  function bins(x) { return Math.floor(T_MAX * 100 / Math.round(x * 100) + 1e-9); }
  function constants(values) {
    const p = parameters(values);
    const c = Math.cos(Math.sqrt(p.x)), s = Math.sin(Math.sqrt(p.x)), theta = p.detuning * p.x;
    const rot = [Math.cos(theta), Math.sin(theta)], q = [c * rot[0], c * rot[1]];
    // beta = -(1 - q) sqrt(N_d) / (e^{i theta} s) = sqrt(N_d) (c - e^{-i theta}) / s, so that mu_inf = sqrt(N_d) is real.
    const root = Math.sqrt(p.driveN);
    const beta = p.driveN === 0 ? [0, 0] : [root * (c - rot[0]) / s, root * rot[1] / s];
    return {x: p.x, c, s, theta, rot, q, beta, K: bins(p.x), steady: [root, 0]};
  }
  function initialMoments(p) {
    const mu = p.initial === 'coherent' ? [Math.sqrt(p.initialN) * Math.cos(p.initialPhase), Math.sqrt(p.initialN) * Math.sin(p.initialPhase)] : [0, 0];
    const v = p.initial === 'Fock' ? p.initialN : p.initial === 'thermal' ? p.initialThermal : 0;
    return {mu, v, n: abs2(mu[0], mu[1]) + v};
  }
  // Closed forms: mu_k = mu_inf + q^k (mu_0 - mu_inf), v_k = nbar + c^{2k} (v_0 - nbar).
  function moments(values, k) {
    const p = parameters(values), f = constants(p), a = initialMoments(p);
    const ck = f.c ** k, ang = k * f.theta, qr = ck * Math.cos(ang), qi = ck * Math.sin(ang);
    const dr = a.mu[0] - f.steady[0], di = a.mu[1] - f.steady[1];
    const mu = [f.steady[0] + qr * dr - qi * di, f.steady[1] + qr * di + qi * dr];
    const v = p.nbar + ck * ck * (a.v - p.nbar);
    return {k, t: k * p.x, mu, v, n: abs2(mu[0], mu[1]) + v};
  }
  // Same physical input alpha_in0 = beta / sqrt(x): d mu/dt = -(1/2 - i delta) mu - alpha_in0; v(t) = nbar + e^{-t}(v_0 - nbar).
  function continuum(values, t) {
    const p = parameters(values), f = constants(p), a = initialMoments(p), d = p.detuning;
    const ar = f.beta[0] / Math.sqrt(p.x), ai = f.beta[1] / Math.sqrt(p.x), den = 0.25 + d * d;
    const target = [-(ar * 0.5 - ai * d) / den, -(ai * 0.5 + ar * d) / den];
    const e = Math.exp(-t / 2), er = e * Math.cos(d * t), ei = e * Math.sin(d * t);
    const dr = a.mu[0] - target[0], di = a.mu[1] - target[1];
    const mu = [target[0] + er * dr - ei * di, target[1] + er * di + ei * dr];
    const v = p.nbar + (a.v - p.nbar) * Math.exp(-t);
    return {t, mu, v, n: abs2(mu[0], mu[1]) + v, target};
  }
  // Mean count in the bin that leaves during encounter k (mode state k before it):
  // c^2 (|beta|^2 + nbar) + s^2 n_k + 2 c s Re(beta^* mu_k).
  function expectedCount(values, k) {
    const p = parameters(values), f = constants(p), m = moments(p, k);
    return f.c * f.c * (abs2(f.beta[0], f.beta[1]) + p.nbar) + f.s * f.s * m.n + 2 * f.c * f.s * (f.beta[0] * m.mu[0] + f.beta[1] * m.mu[1]);
  }

  // Geometric (thermal) number distribution of mean v, stopped where the omitted tail r^{M+1} is below tail.
  function thermalWeights(v, tail = STATE_TAIL) {
    if (!(v > 0)) return {weights: Float64Array.of(1), omitted: 0};
    const r = v / (1 + v), last = Math.max(0, Math.ceil(Math.log(tail) / Math.log(r)) - 1);
    const w = new Float64Array(last + 1);
    for (let m = 0; m <= last; m++) w[m] = (1 - r) * r ** m;
    return {weights: w, omitted: r ** (last + 1)};
  }
  // Thermal loss of transmissivity eta and environment nbar acting on |N0>: pure loss eta/G (binomial), then the
  // quantum-limited amplifier of gain G = 1 + (1 - eta) nbar, P(n|m) = C(n,m) G^{-(m+1)} (1 - 1/G)^{n-m}.
  function lossAmplifier(N0, eta, nbar, tail = STATE_TAIL) {
    const G = 1 + (1 - eta) * nbar, e = eta / G, g = 1 - 1 / G;
    const binom = new Float64Array(N0 + 1);
    for (let r = 0; r <= N0; r++) binom[r] = Math.exp(LOGFAC[N0] - LOGFAC[r] - LOGFAC[N0 - r]) * (e ** r) * ((1 - e) ** (N0 - r));
    if (g === 0) return binom;
    const out = [];
    let total = 0;
    for (let n = 0; n < LOGFAC.length - 1; n++) {
      let w = 0;
      for (let r = 0; r <= Math.min(n, N0); r++) {
        if (!binom[r]) continue;
        w += binom[r] * Math.exp(LOGFAC[n] - LOGFAC[r] - LOGFAC[n - r] - (r + 1) * Math.log(G) + (n - r) * Math.log(g));
      }
      out.push(w); total += w;
      // Past the binomial support the terms fall at least geometrically with ratio near g, so the omitted
      // remainder is below w g / (1 - g).
      if (n >= N0 && (1 - total < tail || w * g / (1 - g) < tail * 1e-3)) break;
    }
    return Float64Array.from(out);
  }
  // Diagonal of sigma_k in the number basis.
  function centeredWeights(values, k, tail = STATE_TAIL) {
    const p = parameters(values), f = constants(p), m = moments(p, k);
    if (p.initial === 'Fock') return lossAmplifier(p.initialN, f.c ** (2 * k), p.nbar, tail);
    return thermalWeights(m.v, tail).weights;
  }

  // <n|D(z)|m> by the associated Laguerre recurrence (exact on the infinite space).
  function displacementElement(zr, zi, n, m) {
    const A = abs2(zr, zi);
    if (A === 0) return n === m ? [1, 0] : [0, 0];
    const lo = Math.min(n, m), hi = Math.max(n, m), d = hi - lo;
    let older = 1, L = lo === 0 ? 1 : 1 + d - A;
    for (let k = 2; k <= lo; k++) { const next = ((2 * k - 1 + d - A) * L - (k - 1 + d) * older) / k; older = L; L = next; }
    const value = Math.exp(-A / 2 + (LOGFAC[lo] - LOGFAC[hi] + d * Math.log(A)) / 2) * L * (m > n && d % 2 ? -1 : 1);
    const angle = (n - m) * Math.atan2(zi, zr);
    return [value * Math.cos(angle), value * Math.sin(angle)];
  }
  // Row <j|D(z)|l> for l = 0..L-1 (same recurrence, phases from one angle).
  function displacementRow(zr, zi, j, L, outR, outI) {
    const A = abs2(zr, zi);
    if (A === 0) { outR.fill(0); outI.fill(0); if (j < L) outR[j] = 1; return; }
    const logA = Math.log(A), arg = Math.atan2(zi, zr);
    for (let l = 0; l < L; l++) {
      const lo = Math.min(j, l), hi = Math.max(j, l), d = hi - lo;
      let older = 1, Lg = lo === 0 ? 1 : 1 + d - A;
      for (let k = 2; k <= lo; k++) { const next = ((2 * k - 1 + d - A) * Lg - (k - 1 + d) * older) / k; older = Lg; Lg = next; }
      const value = Math.exp(-A / 2 + (LOGFAC[lo] - LOGFAC[hi] + d * logA) / 2) * Lg * (l > j && d % 2 ? -1 : 1);
      const angle = (j - l) * arg;
      outR[l] = value * Math.cos(angle); outI[l] = value * Math.sin(angle);
    }
  }
  // |<n|D(z)|m>|^2 without the phase.
  function displacementWeight(A, n, m) {
    if (A === 0) return n === m ? 1 : 0;
    const lo = Math.min(n, m), hi = Math.max(n, m), d = hi - lo;
    let older = 1, L = lo === 0 ? 1 : 1 + d - A;
    for (let k = 2; k <= lo; k++) { const next = ((2 * k - 1 + d - A) * L - (k - 1 + d) * older) / k; older = L; L = next; }
    return Math.exp(-A + LOGFAC[lo] - LOGFAC[hi] + d * Math.log(A)) * L * L;
  }
  // Number distribution of a displaced thermal state (|mu|^2 = A, centered mean v): positive finite sum.
  function displacedThermal(A, v, n) {
    const r = v / (1 + v), b = A / ((1 + v) * (1 + v));
    let sum = 0;
    for (let j = 0; j <= n; j++) {
      const lr = n - j === 0 ? 0 : r === 0 ? -Infinity : (n - j) * Math.log(r);
      const lb = j === 0 ? 0 : b === 0 ? -Infinity : j * Math.log(b);
      sum += Math.exp(LOGFAC[n] - LOGFAC[j] - LOGFAC[n - j] - LOGFAC[j] + lr + lb);
    }
    return Math.exp(-A / (1 + v)) / (1 + v) * sum;
  }
  // P_k(n) = sum_m w_k(m) |<n|D(mu_k)|m>|^2, from n = 0 until the omitted probability is below tail.
  function numberDistribution(values, k, tail = STATE_TAIL) {
    const p = parameters(values), mo = moments(p, k), A = abs2(mo.mu[0], mo.mu[1]);
    const w = p.initial === 'Fock' ? centeredWeights(p, k, tail * 1e-3) : null;
    const out = [];
    let total = 0;
    for (let n = 0; n < LOGFAC.length / 2; n++) {
      let P;
      if (!w) P = displacedThermal(A, mo.v, n);
      else { P = 0; for (let m = 0; m < w.length; m++) if (w[m] > 1e-300) P += w[m] * displacementWeight(A, n, m); }
      out.push(P); total += P;
      if (n >= mo.n && 1 - total < tail) break;
    }
    return Float64Array.from(out);
  }

  // Beam-splitter amplitudes: U|n>_a|m>_b = sum_l S[l] |n+m-l>_a |l>_b, with U a^dagger U^dagger = c a^dagger + s b^dagger
  // and U b^dagger U^dagger = -s a^dagger + c b^dagger (creation-operator recurrence, total number conserved).
  const sectorCache = new Map();
  function sectorAmplitudes(x, n, m) {
    const key = x + ':' + n + ':' + m;
    let a = sectorCache.get(key);
    if (a) return a;
    const c = Math.cos(Math.sqrt(x)), s = Math.sin(Math.sqrt(x));
    a = new Float64Array([1]);
    for (let j = 0; j < n + m; j++) {
      const fromMode = j < n, occupation = fromMode ? j + 1 : j - n + 1, b = new Float64Array(j + 2);
      for (let l = 0; l < a.length; l++) {
        if (!a[l]) continue;
        b[l] += a[l] * (fromMode ? c : -s) * Math.sqrt((j - l + 1) / occupation);
        b[l + 1] += a[l] * (fromMode ? s : c) * Math.sqrt((l + 1) / occupation);
      }
      a = b;
    }
    if (sectorCache.size > 20000) sectorCache.clear();
    sectorCache.set(key, a);
    return a;
  }

  function mulberry32(seed) {
    let a = seed >>> 0;
    return function () {
      a = (a + 0x6D2B79F5) >>> 0;
      let t = Math.imul(a ^ (a >>> 15), 1 | a);
      t ^= t + Math.imul(t ^ (t >>> 7), 61 | t);
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }
  function pick(cdf, u) {
    for (let j = 0; j < cdf.length; j++) if (u < cdf[j]) return j;
    return cdf.length - 1;
  }

  // One encounter of the state D(nu)|phi> with the bin D(beta)|m>. Returns a function giving the unnormalized
  // amplitude vector of count j (indices 0..top+m) and the total probability (1 up to rounding).
  function encounter(f, state, m) {
    const top = state.top, I = top + m + 1, L = top + m + 1;
    const gr = f.c * f.beta[0] + f.s * state.nu[0], gi = f.c * f.beta[1] + f.s * state.nu[1];
    const psiR = new Float64Array(L * I), psiI = new Float64Array(L * I);
    for (let n = 0; n <= top; n++) {
      const pr = state.re[n], pi = state.im[n];
      if (pr === 0 && pi === 0) continue;
      const S = sectorAmplitudes(f.x, n, m);
      for (let l = 0; l <= n + m; l++) { const at = l * I + n + m - l; psiR[at] += S[l] * pr; psiI[at] += S[l] * pi; }
    }
    let total = 0;
    for (let i = 0; i < psiR.length; i++) total += abs2(psiR[i], psiI[i]);
    const dr = new Float64Array(L), di = new Float64Array(L);
    function amplitude(j) {
      displacementRow(gr, gi, j, L, dr, di);
      const ar = new Float64Array(I), ai = new Float64Array(I);
      for (let l = 0; l < L; l++) {
        const xr = dr[l], xi = di[l];
        if (xr === 0 && xi === 0) continue;
        const row = l * I;
        for (let i = 0; i < I; i++) {
          const yr = psiR[row + i], yi = psiI[row + i];
          if (yr === 0 && yi === 0) continue;
          ar[i] += xr * yr - xi * yi; ai[i] += xr * yi + xi * yr;
        }
      }
      let pr = 0;
      for (let i = 0; i < I; i++) pr += abs2(ar[i], ai[i]);
      return {re: ar, im: ai, probability: pr};
    }
    return {amplitude, total, gamma: [gr, gi]};
  }
  // Pr(j | m) for j = 0, 1, ... until the remaining probability is below tail.
  function countProbabilities(values, state, m, tail = COUNT_TAIL) {
    const f = constants(values), e = encounter(f, normalizeState(state), m), out = [];
    let cum = 0;
    for (let j = 0; j < MAX_COUNT && e.total - cum >= tail * e.total; j++) { const a = e.amplitude(j); out.push(a.probability); cum += a.probability; }
    return Float64Array.from(out);
  }
  // The normalized state after count j: nu' = e^{i theta}(c nu - s beta), phi' ~ e^{i theta N} sum_l d_{jl} K_{lm} phi.
  function branch(values, state, m, j) {
    const f = constants(values), st = normalizeState(state), e = encounter(f, st, m), a = e.amplitude(j);
    const next = collapse(f, st, a);
    return {probability: a.probability / e.total, state: next.state, lost: next.lost};
  }
  function normalizeState(state) {
    const re = Float64Array.from(state.re), im = Float64Array.from(state.im || new Float64Array(re.length));
    let top = re.length - 1;
    while (top > 0 && re[top] === 0 && im[top] === 0) top--;
    return {nu: state.nu ? state.nu.slice() : [0, 0], re: re.subarray(0, top + 1), im: im.subarray(0, top + 1), top};
  }
  function collapse(f, state, a) {
    const n = Math.sqrt(a.probability), I = a.re.length;
    let top = Math.min(I - 1, MODE_CUTOFF), lost = 0;
    for (let i = MODE_CUTOFF + 1; i < I; i++) lost += abs2(a.re[i], a.im[i]) / a.probability;
    while (top > 0 && abs2(a.re[top], a.im[top]) / a.probability < 1e-32) { lost += abs2(a.re[top], a.im[top]) / a.probability; top--; }
    const re = new Float64Array(top + 1), im = new Float64Array(top + 1);
    for (let i = 0; i <= top; i++) {
      const c = Math.cos(i * f.theta), s = Math.sin(i * f.theta);
      re[i] = (a.re[i] * c - a.im[i] * s) / n; im[i] = (a.re[i] * s + a.im[i] * c) / n;
    }
    const ur = f.c * state.nu[0] - f.s * f.beta[0], ui = f.c * state.nu[1] - f.s * f.beta[1];
    const nu = [f.rot[0] * ur - f.rot[1] * ui, f.rot[0] * ui + f.rot[1] * ur];
    return {state: {nu, re, im, top}, lost};
  }
  // <a^dagger a> of D(nu)|phi>.
  function stateOccupation(state) {
    let N = 0, ar = 0, ai = 0;
    for (let i = 0; i <= state.top; i++) {
      N += i * abs2(state.re[i], state.im[i]);
      if (i) { // <phi|a|phi> = sum sqrt(i) conj(phi_{i-1}) phi_i
        const s = Math.sqrt(i);
        ar += s * (state.re[i - 1] * state.re[i] + state.im[i - 1] * state.im[i]);
        ai += s * (state.re[i - 1] * state.im[i] - state.im[i - 1] * state.re[i]);
      }
    }
    return abs2(state.nu[0], state.nu[1]) + 2 * (state.nu[0] * ar + state.nu[1] * ai) + N;
  }
  // |<n|D(nu)|phi>|^2 for n = 0.. until the omitted probability is below tail.
  function stateDistribution(state, tail = COUNT_TAIL) {
    const out = [];
    let total = 0;
    const mean = stateOccupation(state);
    for (let n = 0; n < LOGFAC.length / 2; n++) {
      let re = 0, im = 0;
      for (let m = 0; m <= state.top; m++) {
        const pr = state.re[m], pi = state.im[m];
        if (pr === 0 && pi === 0) continue;
        const d = displacementElement(state.nu[0], state.nu[1], n, m);
        re += d[0] * pr - d[1] * pi; im += d[0] * pi + d[1] * pr;
      }
      const P = abs2(re, im);
      out.push(P); total += P;
      if (n >= mean && 1 - total < tail) break;
    }
    return Float64Array.from(out);
  }

  // One count per bin, sampled from the exact count channel with a seeded mulberry32 generator. Draw order: the hidden
  // initial number (thermal start), then for each bin the hidden input number (nbar > 0) and the count.
  function record(values) {
    const p = parameters(values), f = constants(p), K = f.K, random = mulberry32(p.seed);
    const hiddenStart = p.initial === 'thermal' && p.initialThermal > 0;
    const follows = p.nbar === 0 && !hiddenStart;
    let lost = 0, initialNumber = null;
    const input = thermalWeights(p.nbar, INPUT_TAIL), inputCdf = new Float64Array(input.weights.length);
    let acc = 0;
    input.weights.forEach((w, m) => { acc += w; inputCdf[m] = acc; });
    for (let m = 0; m < inputCdf.length; m++) inputCdf[m] /= acc;
    let start = 0;
    if (p.initial === 'Fock') start = p.initialN;
    if (hiddenStart) {
      const r = p.initialThermal / (1 + p.initialThermal), cdf = new Float64Array(MODE_DIM);
      let sum = 0;
      for (let n = 0; n <= MODE_CUTOFF; n++) { sum += (1 - r) * r ** n; cdf[n] = sum; }
      for (let n = 0; n <= MODE_CUTOFF; n++) cdf[n] /= sum;
      start = initialNumber = pick(cdf, random());
      lost += r ** MODE_DIM;
    }
    let state = {nu: initialMoments(p).mu.slice(), re: new Float64Array(start + 1), im: new Float64Array(start + 1), top: start};
    state.re[start] = 1;
    const counts = new Int32Array(K), cumulative = new Float64Array(K + 1), inputs = p.nbar > 0 ? new Int16Array(K) : null;
    const states = follows ? [state] : null, occupation = follows ? new Float64Array(K + 1) : null;
    if (follows) occupation[0] = stateOccupation(state);
    for (let k = 0; k < K; k++) {
      const m = inputs ? pick(inputCdf, random()) : 0;
      if (inputs) inputs[k] = m;
      const e = encounter(f, state, m), u = random() * e.total;
      let cum = 0, j = 0, a;
      for (;; j++) {
        a = e.amplitude(j); cum += a.probability;
        if ((u < cum && a.probability > 0) || e.total - cum < COUNT_TAIL * e.total || j >= MAX_COUNT) break;
      }
      while (a.probability === 0 && j > 0) a = e.amplitude(--j);
      counts[k] = j; cumulative[k + 1] = cumulative[k] + j;
      const next = collapse(f, state, a);
      lost += next.lost; state = next.state;
      if (follows) { states.push(state); occupation[k + 1] = stateOccupation(state); }
    }
    return {seed: p.seed, follows, counts, cumulative, inputs, initialNumber, states, occupation, lost,
      inputOmitted: input.omitted, final: state};
  }

  function compute(values = {}) {
    const p = parameters(values), f = constants(p), K = f.K;
    const points = [], expected = new Float64Array(K), expectedCumulative = new Float64Array(K + 1);
    for (let k = 0; k <= K; k++) points.push(moments(p, k));
    for (let k = 0; k < K; k++) {
      const m = points[k];
      expected[k] = f.c * f.c * (abs2(f.beta[0], f.beta[1]) + p.nbar) + f.s * f.s * m.n + 2 * f.c * f.s * (f.beta[0] * m.mu[0] + f.beta[1] * m.mu[1]);
      expectedCumulative[k + 1] = expectedCumulative[k] + expected[k];
    }
    const continuous = [];
    for (let i = 0; i < CONTINUUM_SAMPLES; i++) continuous.push(continuum(p, T_MAX * i / (CONTINUUM_SAMPLES - 1)));
    const rec = record(p), notes = [rec.follows ? NOTES.follows : NOTES.hidden];
    if (p.driveN > 0) notes.push(NOTES.drive);
    return {params: p, constants: f, K, points, continuous, expected, expectedCumulative, record: rec,
      steady: {finite: f.steady, continuum: continuous[0].target}, notes,
      warning: rec.lost > LOSS_WARN ? NOTES.lost : null};
  }

  return {MODE_CUTOFF, MODE_DIM, T_MAX, INPUT_TAIL, COUNT_TAIL, STATE_TAIL, LOSS_WARN, CONTINUUM_SAMPLES, MAX_COUNT,
    DEFAULTS, RANGES, NOTES, format, parameters, nextSeed, bins, constants, initialMoments, moments, continuum,
    expectedCount, thermalWeights, lossAmplifier, centeredWeights, displacementElement, displacementRow, displacementWeight,
    displacedThermal, numberDistribution, sectorAmplitudes, mulberry32, encounter, countProbabilities, branch,
    stateOccupation, stateDistribution, record, compute};
});

}).call(window);
(function(){
(function () {
  'use strict';

  // Four panels drawn with ctx.plot, stacked on narrow widths and two across when the lab is wide:
  //   amplitude: the mean amplitude <a> in the drive frame (equal scales): finite-bin points, the continuum curve, the
  //     steady value and the cursor arrow.
  //   occupation: total and centered photons against kappa t, their continuum curves, and (when the record follows
  //     the state) the record's conditioned photons; a vertical cursor line.
  //   distribution: P_k(n) of the unconditioned state at the cursor as bars, the record's conditioned state as dots.
  //   counts: the record's counts so far (steps) against the expected counts so far (dashed), a tick at every bin
  //     with clicks (height = clicks in that bin); a vertical cursor line.
  // Colours by role: primary = unconditioned finite bins, tertiary = centered photons, reference = continuum,
  // accent = this record, secondary = cursor, bound = steady value. Every series also differs by dash or marker so
  // the black print theme stays readable.

  const NS = 'http://www.w3.org/2000/svg';
  const MAX_DOTS = 120;

  StudyLab.register('one-bin-at-a-time', function mount(root, ctx) {
    const model = ctx.model, T = model.T_MAX, layout = ctx.layout(root), doc = root.ownerDocument;
    const make = (tag, parent, text, className) => {
      const el = doc.createElement(tag);
      if (className) el.className = className;
      if (text !== undefined) el.textContent = text;
      parent.appendChild(el);
      return el;
    };

    ctx.controls.fromCard(layout.controls);
    // The record number is not a knob: New record steps it. Its card entry and state value remain.
    layout.controls.querySelector('#' + ctx.id + '-seed')?.closest('.lab-control')?.remove();

    // The player is for the screen; print keeps the record number and the plots.
    const style = make('style', layout.plots, '@media print{.m36-lab-bar .lab-player{display:none!important}}');
    style.setAttribute('media', 'print');
    const bar = make('div', layout.plots, undefined, 'm36-lab-bar');
    Object.assign(bar.style, {display: 'flex', flexWrap: 'wrap', alignItems: 'center', gap: '8px 16px', padding: '4px 8px 0'});
    const anim = ctx.animate({duration: 8000, loop: false, onFrame: t01 => setCursor(t01 * T)});
    const player = ctx.controls.player(bar, anim);
    // The SDK scrubber pauses before it seeks, and the pause notification writes the old position back into the
    // range input; read the requested position first.
    const scrubber = player.querySelector('input[type="range"]');
    const scrub = event => { const requested = Number(scrubber.value); event.stopImmediatePropagation(); anim.pause(); anim.seek(requested); };
    scrubber.addEventListener('input', scrub, true);
    Object.assign(player.style, {marginTop: '0', display: 'flex', flexWrap: 'wrap', alignItems: 'center', gap: '6px 12px'});
    const playerLabel = player.querySelector('label');
    if (playerLabel) playerLabel.style.fontSize = '12px';
    const recordBox = make('div', bar);
    Object.assign(recordBox.style, {display: 'flex', alignItems: 'center', gap: '8px', fontSize: '12px'});
    ctx.controls.button(recordBox, {label: 'New record', onClick: () => ctx.state.set('seed', model.nextSeed(ctx.state.get('seed')))});
    const recordLabel = make('span', recordBox, '');
    recordLabel.setAttribute('aria-live', 'polite');

    const grid = make('div', layout.plots);
    Object.assign(grid.style, {display: 'grid', gridTemplateColumns: 'repeat(auto-fit,minmax(min(100%,360px),1fr))', columnGap: '16px'});
    const axes = {
      amplitude: {title: 'Mean amplitude in the drive frame', legend: true, aspect: 'equal',
        x: {label: 'Re ⟨a⟩ (√photons)', domain: [-1, 1]}, y: {label: 'Im ⟨a⟩ (√photons)', domain: [-1, 1]}},
      occupation: {title: 'Photons in the mode', legend: true,
        x: {label: 'Time κt (energy lifetimes)', domain: [0, T]}, y: {label: 'Photons', domain: [0, 1]}},
      distribution: {title: 'Photon number at the cursor', legend: true,
        x: {label: 'Photon number n', domain: [-0.6, 5.6]}, y: {label: 'Probability', domain: [0, 1]}},
      counts: {title: 'Counts in the outgoing bins', legend: true,
        x: {label: 'Time κt (energy lifetimes)', domain: [0, T]}, y: {label: 'Counts so far (photons)', domain: [0, 1]}}
    };
    const plots = {};
    for (const [id, opts] of Object.entries(axes)) {
      plots[id] = ctx.plot(grid, opts);
      plots[id].svg.closest('figure').dataset.output = id;
    }
    const distributionTitle = plots.distribution.svg.closest('figure').querySelector('.plot-title');

    // Legend swatches drawn in the series' own style (dash, dot, bar or arrow) instead of a colour bar.
    function swatch(series) {
      const svg = doc.createElementNS(NS, 'svg'), color = 'var(--plot-' + series.role + ')';
      svg.setAttribute('viewBox', '0 0 30 12'); svg.setAttribute('aria-hidden', 'true'); svg.setAttribute('focusable', 'false');
      Object.assign(svg.style, {width: '30px', height: '12px', minWidth: '30px', flex: '0 0 30px'});
      const add = (tag, attrs) => { const el = doc.createElementNS(NS, tag); for (const [k, v] of Object.entries(attrs)) el.setAttribute(k, v); svg.appendChild(el); };
      if (series.kind === 'scatter') {
        const r = Math.min(4.5, (series.width || 2) + 1);
        if (series.legendDots === 1) add('circle', {cx: 15, cy: 6, r, fill: color});
        else for (const cx of [5, 15, 25]) add('circle', {cx, cy: 6, r: Math.min(r, 3), fill: color});
      } else if (series.kind === 'area') {
        add('rect', {x: 4, y: 2, width: 9, height: 10, fill: color, 'fill-opacity': '0.18', stroke: color, 'stroke-width': 1.5});
        add('rect', {x: 17, y: 5, width: 9, height: 7, fill: color, 'fill-opacity': '0.18', stroke: color, 'stroke-width': 1.5});
      } else if (series.kind === 'arrows' && series.stems) {
        for (const x of [6, 13, 24]) add('path', {d: 'M' + x + ' 12V' + (x === 13 ? 2 : 6), stroke: color, 'stroke-width': 1.5, fill: 'none'});
      } else if (series.kind === 'arrows') {
        add('path', {d: 'M2 6H26M21 2L27 6L21 10', stroke: color, 'stroke-width': 2, fill: 'none'});
      } else {
        const attrs = {d: 'M1 6H29', stroke: color, 'stroke-width': series.width || 2, fill: 'none'};
        if (series.dash) attrs['stroke-dasharray'] = series.dash;
        add('path', attrs);
      }
      return svg;
    }
    function draw(id, series, annotations = []) {
      const plot = plots[id];
      plot.update(series, annotations);
      for (const text of plot.svg.querySelectorAll('.plot-axis text')) if (text.textContent.includes('-')) text.textContent = text.textContent.replace(/-/g, '−');
      const items = plot.svg.closest('figure').querySelectorAll('.legend-item');
      items.forEach((item, i) => { const old = item.querySelector('i'); if (old && series[i]) old.replaceWith(swatch(series[i])); });
    }
    const line = (id, label, role, points, width, dash) => ({id, label, role, kind: 'line', points, width, ...(dash ? {dash} : {})});

    let last = null, tCur = 1, normalizing = false, destroyed = false;
    const timings = {updates: [], frames: []};

    function niceMax(v) { return v > 0 ? v * 1.08 : 1; }
    function planeDomains(data) {
      const xs = [0, data.steady.finite[0], data.steady.continuum[0]], ys = [0, data.steady.finite[1], data.steady.continuum[1]];
      for (const a of data.points) { xs.push(a.mu[0]); ys.push(a.mu[1]); }
      for (const a of data.continuous) { xs.push(a.mu[0]); ys.push(a.mu[1]); }
      let x0 = Math.min(...xs), x1 = Math.max(...xs), y0 = Math.min(...ys), y1 = Math.max(...ys);
      const pad = 0.08 * Math.max(x1 - x0, y1 - y0, 1);
      const grow = (lo, hi) => { const mid = (lo + hi) / 2, half = Math.max((hi - lo) / 2 + pad, 0.6); return [mid - half, mid + half]; };
      axes.amplitude.x.domain = grow(x0, x1); axes.amplitude.y.domain = grow(y0, y1);
    }
    function compute() {
      const started = performance.now();
      const p = ctx.state.all();
      const input = root.querySelector('#' + ctx.id + '-initialN');
      if (input) input.step = p.initial === 'Fock' ? '1' : '0.1';
      try {
        last = model.compute(p);
      } catch (error) {
        ctx.warn(layout.notes, 'This setting cannot be computed: ' + error.message);
        return;
      }
      const d = last, K = d.K, x = d.params.x, rec = d.record;
      planeDomains(d);
      let top = 0;
      for (const a of d.points) top = Math.max(top, a.n);
      for (const a of d.continuous) top = Math.max(top, a.n);
      if (rec.occupation) for (const v of rec.occupation) top = Math.max(top, v);
      axes.occupation.y.domain = [0, niceMax(top)];
      axes.counts.y.domain = [0, niceMax(Math.max(rec.cumulative[K], d.expectedCumulative[K]))];
      const stride = Math.max(1, Math.ceil((K + 1) / MAX_DOTS));
      d.view = {
        still: d.points.every(a => a.mu[0] === 0 && a.mu[1] === 0),
        dots: d.points.filter((a, k) => k % stride === 0 || k === K).map(a => a.mu),
        continuumPlane: d.continuous.map(a => a.mu),
        total: d.points.map(a => [a.t, a.n]), centered: d.points.map(a => [a.t, a.v]),
        continuumTotal: d.continuous.map(a => [a.t, a.n]), continuumCentered: d.continuous.map(a => [a.t, a.v]),
        conditioned: rec.occupation ? Array.from(rec.occupation, (v, k) => [k * x, v]) : null,
        expected: Array.from(d.expectedCumulative, (v, k) => [k * x, v]),
        steps: (() => {
          const s = [[0, 0]];
          for (let k = 0; k < K; k++) if (rec.counts[k]) s.push([(k + 1) * x, rec.cumulative[k]], [(k + 1) * x, rec.cumulative[k + 1]]);
          s.push([K * x, rec.cumulative[K]]);
          return s;
        })(),
        stems: (() => { const s = []; for (let k = 0; k < K; k++) if (rec.counts[k]) s.push([(k + 1) * x, 0, (k + 1) * x, rec.counts[k]]); return s; })()
      };
      recordLabel.textContent = 'Record ' + rec.seed + ': ' + rec.cumulative[K] + ' clicks';
      ctx.notes(layout.notes, d.notes.join(' '));
      ctx.warn(layout.notes, d.warning);
      setCursor(tCur, true);
      timings.updates.push(performance.now() - started);
      if (timings.updates.length > 200) timings.updates.shift();
    }
    function setCursor(t, full) {
      if (!last || destroyed) return;
      const started = performance.now();
      const d = last, K = d.K, x = d.params.x, rec = d.record, v = d.view;
      tCur = Math.max(0, Math.min(T, t));
      const k = Math.max(0, Math.min(K, Math.round(tCur / x))), now = k * x, a = d.points[k];
      const cursor = [{type: 'vline', x: now, role: 'secondary'}];

      draw('amplitude', [
        line('continuum', 'Continuum', 'reference', v.continuumPlane, 2, '6 4'),
        {id: 'finite', label: 'Finite bins', role: 'primary', kind: 'scatter', width: 1.5, points: v.dots},
        {id: 'steady', label: 'Steady value μ∞', role: 'bound', kind: 'scatter', width: 3.5, legendDots: 1, points: [d.steady.finite]},
        {id: 'cursor', label: 'Cursor', role: 'secondary', kind: 'arrows', width: 2.5, points: [[0, 0, a.mu[0], a.mu[1]]]}
      ], v.still ? [{type: 'label', x: axes.amplitude.x.domain[0], y: axes.amplitude.y.domain[1], text: '⟨a⟩ = 0 at all times', role: 'reference'}] : []);
      const photonSeries = [
        line('continuum-total', 'Total, continuum', 'reference', v.continuumTotal, 1.5, '7 4'),
        line('continuum-centered', 'Centered, continuum', 'reference', v.continuumCentered, 1.5, '1 3 6 3'),
        line('total', 'Total, finite bins', 'primary', v.total, 2.5),
        line('centered', 'Centered, finite bins', 'tertiary', v.centered, 2, '2 3')
      ];
      if (v.conditioned) photonSeries.push(line('conditioned', 'This record', 'accent', v.conditioned, 1.75));
      draw('occupation', photonSeries, cursor);

      const P = model.numberDistribution(d.params, k);
      const Q = rec.states ? model.stateDistribution(rec.states[k]) : null;
      let nHi = 3, pMax = 0;
      const scan = arr => arr.forEach((value, n) => { pMax = Math.max(pMax, value); if (value > 2e-4) nHi = Math.max(nHi, n); });
      scan(P); if (Q) scan(Q);
      const bars = [];
      for (let n = 0; n <= Math.min(nHi, P.length - 1); n++) bars.push([n - 0.4, 0], [n - 0.4, P[n]], [n + 0.4, P[n]], [n + 0.4, 0]);
      axes.distribution.x.domain = [-0.6, nHi + 0.6];
      axes.distribution.y.domain = [0, Math.min(1.05, pMax * 1.1) || 1];
      const distSeries = [{id: 'unconditioned', label: 'Unconditioned state', role: 'primary', kind: 'area', width: 1.5, points: bars}];
      if (Q) distSeries.push({id: 'record', label: 'This record', role: 'accent', kind: 'scatter', width: 2.5, legendDots: 1,
        points: Array.from(Q.subarray(0, nHi + 1), (value, n) => [n, value])});
      distributionTitle.textContent = 'Photon number at κt = ' + model.format(now);
      draw('distribution', distSeries);

      draw('counts', [
        line('expected', 'Expected so far', 'primary', v.expected, 2, '7 4'),
        line('record', 'This record', 'accent', v.steps, 2),
        {id: 'clicks', label: 'Clicks in a bin', role: 'accent', kind: 'arrows', head: 0, width: 1.5, stems: true, points: v.stems}
      ], cursor);

      const values = [
        ['time', 'Time κt', model.format(now), ''],
        ['total', 'Photons in the mode', model.format(a.n), 'photons'],
        ['continuum', 'Photons, continuum', model.format(model.continuum(d.params, now).n), 'photons'],
        ['centered', 'Centered photons', model.format(a.v), 'photons'],
        ['mean-real', 'Re ⟨a⟩', model.format(a.mu[0]), '√photons'],
        ['mean-imag', 'Im ⟨a⟩', model.format(a.mu[1]), '√photons'],
        ['count', 'Counts so far', String(rec.cumulative[k]), 'photons'],
        ['expected', 'Expected so far', model.format(d.expectedCumulative[k]), 'photons']
      ];
      ctx.readouts(layout.readouts, values.map(([, label, value, units]) => ({label, value, units})));
      layout.readouts.querySelectorAll('.readout').forEach((el, i) => { el.id = 'm36-ro-' + values[i][0]; });
      if (!full) { timings.frames.push(performance.now() - started); if (timings.frames.length > 400) timings.frames.shift(); }
    }
    function onChange() {
      if (destroyed || normalizing) return;
      const p = ctx.state.all();
      if (p.initial === 'Fock' && !Number.isInteger(p.initialN)) {
        normalizing = true;
        ctx.state.set('initialN', Math.floor(p.initialN + 0.5));
        normalizing = false;
      }
      compute();
    }
    const unsubscribe = ctx.state.onChange(onChange);
    compute();
    anim.seek(tCur / T);
    return {
      get last() { return last; }, get cursor() { return tCur; }, setCursor, timings, player: anim,
      destroy() { destroyed = true; unsubscribe(); anim.pause(); scrubber.removeEventListener('input', scrub, true); }
    };
  });
})();

}).call(window);
