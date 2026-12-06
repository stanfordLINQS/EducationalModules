/* light-cooling-balance: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else ((root.StudyLabModels = root.StudyLabModels || {})['light-cooling-balance'] = api);
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // Cooling with light (Module 46). One mechanical mode of frequency omega_m, which is the unit of every rate, with
  // intrinsic energy damping eps = gamma_i/omega_m and a thermal bath of occupation n_th, coupled to one optical mode
  // of energy decay rate k = kappa/omega_m through the enhanced coupling q = |g_lin|/omega_m, held fixed. Two
  // exclusive methods, never added together:
  //
  // The detuning control is the effective detuning d = Delta_eff/omega_m = (omega_c,eff - omega_L)/omega_m, measured from
  // the resonance already shifted by the mirror's static radiation-pressure displacement (red is positive). Every
  // formula below uses d. The bare detuning from the undisplaced resonance, d_0 = Delta_0/omega_m = d - s with
  //     s = g_0 (beta_0 + beta_0^*)/omega_m = -2 q^2/(1 + eps^2/4)        (panel P5 (c), (d)),
  // is reported only, as the laser setting that holds d at this q; no formula reads it, so no second shift is applied.
  //
  //   feedback (probe on the shifted resonance, d = 0; the record drives a velocity force of damping v):
  //     rho = 4 q^2/k,  n + 1/2 = [eps (n_th + 1/2) + rho + v^2/(16 eta rho)]/(eps + v)              (panel P2)
  //     v_* = -eps + sqrt(eps^2 + A/B), n_* = 2 B v_* - 1/2, A = eps (n_th + 1/2) + rho, B = 1/(16 eta rho)   (P3)
  //   autonomous (no controller, v = 0; the cavity's delayed force acts on the mirror):
  //     a_-+ = q^2 k/[(k/2)^2 + (d -+ 1)^2],  gamma = eps + a_- - a_+,  n = (eps n_th + a_+)/gamma       (P7)
  //     delta omega_m/omega_m = -q^2 [(d - 1)/D_- + (d + 1)/D_+]                                       (P4)
  //     sigma_c(z) = q^2 {[k/2 + i(d - z)]^-1 - [k/2 - i(d + z)]^-1},  d sigma_c/dz = i q^2 (chi^2 - chi_+*^2)
  //     d_* = sqrt(1 + (k/2)^2), the detuning of the lowest optical floor a_+/(a_- - a_+)              (P8)
  //
  // Steady analytic responses only: no time integration, initial condition or random number. A setting outside the
  // admitted domain keeps its raw input values; its occupation is withheld (null) with the failed condition named,
  // never clamped. Collection efficiency eta is loss after the cavity: it enters only the feedback imprecision.

  const EPS = 1e-5;                         // gamma_i/omega_m, fixed

  const METHODS = Object.freeze(['feedback', 'autonomous']);
  const PARAMS = Object.freeze({
    method: Object.freeze({ choices: METHODS, default: 'autonomous' }),
    coupling: Object.freeze({ range: Object.freeze([0, 0.1]), step: 0.001, default: 0.015 }),
    detuning: Object.freeze({ range: Object.freeze([-12, 12]), step: 0.01, default: 1 }),      // effective d
    linewidth: Object.freeze({ range: Object.freeze([0.1, 40]), step: 0.1, default: 0.2 }),
    feedback: Object.freeze({ range: Object.freeze([0, 0.02]), step: 0.0001, default: 0 }),
    efficiency: Object.freeze({ range: Object.freeze([0.1, 1]), step: 0.01, default: 0.8 }),
    bath: Object.freeze({ range: Object.freeze([0, 100]), step: 0.1, default: 5 })
  });
  const IDS = Object.freeze(Object.keys(PARAMS));

  // Teaching admission thresholds (plan section 7.1), not proven error bounds
  const LIMITS = Object.freeze({
    feedbackMinLinewidth: 20,          // k >= 20
    feedbackMaxRatio: 0.01,            // q/k <= 0.01
    feedbackMaxDamping: 0.02,          // 0 < eps + v <= 0.02
    weakCoupling: 0.1,                 // q/min(k, 1) <= 0.1
    netDampingFraction: 0.05,          // 0 < gamma <= 0.05 min(k, 1)
    selfEnergy: 0.05,                  // |sigma_c(1)| <= 0.05
    slope: 0.1,                        // |d sigma_c/dz| <= 0.1 over the shifted line and five half-widths
    slopeHalfWidths: 5,
    slopeSamples: 41
  });
  // The largest admitted feedback damping: eps + v <= 0.02
  const V_ADMITTED = LIMITS.feedbackMaxDamping - EPS;

  const GRID = Object.freeze({
    gain: 601, detuning: 601, spectrum: 801,
    refineAbs: 1e-8, refineRel: 1e-3, refineDepth: 14, maxPoints: 40000,
    spectralPad: 1.5, spectralWidths: 4, bisect: 60
  });
  // The detuning window of the optical-cooling scans, [-W, W]: W is max(3, |d| + 1, 2 + 4k) rounded up to a whole
  // number and capped at the knob range, so narrow sidebands stay resolved and the current d stays in view
  const WINDOW = Object.freeze({ min: 3, margin: 1, base: 2, perLinewidth: 4 });
  function scanWindow(d, k) {
    const need = Math.max(WINDOW.min, Math.abs(d) + WINDOW.margin, WINDOW.base + WINDOW.perLinewidth * k);
    return Math.min(PARAMS.detuning.range[1], Math.ceil(need - 1e-9));
  }

  // Knob values, defaults filled in and clamped to the card ranges (the SDK clamps too)
  function parameters(p) {
    const out = {};
    for (const id of IDS) {
      const spec = PARAMS[id], raw = p && p[id] !== undefined ? p[id] : spec.default;
      if (id === 'method') { out.method = METHODS.includes(raw) ? raw : spec.default; continue; }
      const v = Number(raw);
      out[id] = Number.isFinite(v) ? Math.min(spec.range[1], Math.max(spec.range[0], v)) : spec.default;
    }
    return out;
  }

  // ---- Detunings (P5) -------------------------------------------------------------------------------------------
  // The static shift of the resonance from the mean displacement beta_0 = -i g_0 |alpha_0|^2/(gamma_i/2 + i omega_m),
  // with q = |g_0 alpha_0|/omega_m; + 0 turns -0 into 0
  function staticShift(q, eps = EPS) { return -2 * q * q / (1 + eps * eps / 4) + 0; }
  // The bare detuning that holds the effective detuning d at coupling q: reported, never used by the optics
  function bareDetuning(d, q, eps = EPS) { return d - staticShift(q, eps) + 0; }

  // The values the selected method uses: d = 0 in feedback, v = 0 in optical cooling; d0 and shift are reported only
  function used(p) {
    const s = parameters(p), q = s.coupling, d = s.method === 'feedback' ? 0 : s.detuning;
    return {
      method: s.method, q, k: s.linewidth, eta: s.efficiency, nth: s.bath, eps: EPS,
      d, shift: staticShift(q), d0: bareDetuning(d, q),
      v: s.method === 'autonomous' ? 0 : s.feedback
    };
  }

  // ---- Measurement (P1) ----------------------------------------------------------------------------------------
  // Normalized two-sided densities: S_imp in units of x_zpf^2/omega_m, S_rp in units of hbar^2 omega_m/x_zpf^2
  function measurement(q, k, eta) {
    const rho = 4 * q * q / k;
    if (!(rho > 0)) return { rho, imprecision: null, backAction: rho, product: null };
    const imprecision = 1 / (4 * eta * rho);
    return { rho, imprecision, backAction: rho, product: imprecision * rho };
  }

  // ---- Feedback energy (P2) and optimum (P3) -------------------------------------------------------------------
  // The three positive energy contributions in quanta at feedback damping v; they sum to n + 1/2
  function feedbackEnergy(nth, rho, eta, v, eps = EPS) {
    const g = eps + v;
    const bath = eps * (nth + 0.5) / g;
    const radiation = rho / g;
    const error = v * v / (16 * eta * rho) / g;
    return { bath, radiation, error, total: bath + radiation + error };
  }
  // The unconstrained optimum and the minimum over the admitted interval [0, vMax]
  function feedbackOptimum(nth, rho, eta, vMax = V_ADMITTED, eps = EPS) {
    if (!(rho > 0)) return null;
    const A = eps * (nth + 0.5) + rho, B = 1 / (16 * eta * rho), r = A / B;
    const vStar = r / (eps + Math.sqrt(eps * eps + r));          // = -eps + sqrt(eps^2 + A/B), without cancellation
    const nStar = 2 * B * vStar - 0.5;
    const inside = vStar <= vMax;
    const vMin = inside ? vStar : vMax;
    const nMin = inside ? nStar : (A + B * vMax * vMax) / (eps + vMax) - 0.5;
    return { A, B, vStar, nStar, inside, constrained: !inside, vMin, nMin, vMax };
  }

  // ---- Optical rates, spring and self-energy (P4, P7) ----------------------------------------------------------
  function rates(q, k, d) {
    const h = k / 2, Dm = h * h + (d - 1) * (d - 1), Dp = h * h + (d + 1) * (d + 1), c = q * q * k;
    return { Dm, Dp, aMinus: c / Dm, aPlus: c / Dp };
  }
  function springShift(q, k, d) {
    const r = rates(q, k, d);
    return -q * q * ((d - 1) / r.Dm + (d + 1) / r.Dp);
  }
  // q^2 L(z): the optical force spectrum in rate units at the scattered-photon offset z = (omega - omega_L)/omega_m
  function filter(q, k, d, z) {
    const h = k / 2;
    return q * q * k / (h * h + (d - z) * (d - z));
  }
  // sigma_c(z) as [re, im]
  function selfEnergy(q, k, d, z) {
    const h = k / 2, u = d - z, w = d + z, A = h * h + u * u, C = h * h + w * w, q2 = q * q;
    return [q2 * (h / A - h / C), q2 * (-u / A - w / C)];
  }
  // d sigma_c/dz = i q^2 (chi(z)^2 - c(z)^2), chi = [h + i(d - z)]^-1, c = [h - i(d + z)]^-1, as [re, im]
  function selfEnergySlope(q, k, d, z) {
    const h = k / 2, u = d - z, w = d + z, A = h * h + u * u, C = h * h + w * w, q2 = q * q;
    const chi2 = [(h * h - u * u) / (A * A), (-2 * h * u) / (A * A)];
    const c2 = [(h * h - w * w) / (C * C), (2 * h * w) / (C * C)];
    const diff = [chi2[0] - c2[0], chi2[1] - c2[1]];
    return [-q2 * diff[1], q2 * diff[0]];
  }
  // The largest |d sigma_c/dz| over [z0 - 5 hw, z0 + 5 hw], z0 = 1 + shift, hw = |gamma|/2: 41 samples plus the two
  // Lorentzian centers z = d and z = -d when they fall inside, where |chi|^2 and |c|^2 peak
  function slopeMax(q, k, d, shift, gamma) {
    const hw = Math.abs(gamma) / 2, z0 = 1 + shift, lo = z0 - LIMITS.slopeHalfWidths * hw, hi = z0 + LIMITS.slopeHalfWidths * hw;
    const zs = [];
    for (let j = 0; j < LIMITS.slopeSamples; j++) zs.push(lo + (hi - lo) * j / (LIMITS.slopeSamples - 1));
    if (d >= lo && d <= hi) zs.push(d);
    if (-d >= lo && -d <= hi) zs.push(-d);
    let best = 0;
    for (const z of zs) { const s = selfEnergySlope(q, k, d, z); best = Math.max(best, Math.hypot(s[0], s[1])); }
    return { value: best, lo, hi };
  }
  // The detuning of the lowest optical floor a_+/(a_- - a_+) and that floor (P8 (e), (f))
  function floorOptimum(k) {
    const h = k / 2, dStar = Math.sqrt(1 + h * h);
    return { dStar, floor: (dStar - 1) / 2 };
  }

  // ---- Admission ---------------------------------------------------------------------------------------------
  const fmtT = v => {
    if (v === 0) return '0';
    const a = Math.abs(v);
    if (a >= 1e-3 && a < 1e5) return String(Number(v.toPrecision(4)));
    const e = Math.floor(Math.log10(a));
    let m = Number((v / 10 ** e).toPrecision(4));
    if (Math.abs(m) >= 10) return fmtT(Number(v.toPrecision(4)));
    return `${m}\\times10^{${e}}`;
  };
  function feedbackChecks(u) {
    const fails = [];
    if (u.q === 0) {
      if (u.v > 0) fails.push({ id: 'no-probe', text: `no measurement record: $q=0$ with $v=${fmtT(u.v)}>0$` });
      return fails;
    }
    if (!(u.k >= LIMITS.feedbackMinLinewidth)) fails.push({ id: 'slow-cavity', text: `cavity too slow for the feedback model: $k=${fmtT(u.k)}<20$` });
    if (!(u.q / u.k <= LIMITS.feedbackMaxRatio)) fails.push({ id: 'coupling-ratio', text: `$q/k=${fmtT(u.q / u.k)}>0.01$` });
    const g = u.eps + u.v;
    if (!(g > 0 && g <= LIMITS.feedbackMaxDamping)) fails.push({ id: 'broad-line', text: `mechanical line too broad: $\\epsilon+v=${fmtT(g)}>0.02$` });
    return fails;
  }
  function autonomousChecks(q, k, d) {
    const fails = [], m = Math.min(k, 1);
    const r = rates(q, k, d), gamma = EPS + r.aMinus - r.aPlus;
    const sigma = selfEnergy(q, k, d, 1), sigmaAbs = Math.hypot(sigma[0], sigma[1]);
    const slope = slopeMax(q, k, d, sigma[1], gamma);
    if (!(q / m <= LIMITS.weakCoupling)) fails.push({ id: 'strong-coupling', text: `coupling too strong for the rate model: $q/\\min(k,1)=${fmtT(q / m)}>0.1$` });
    if (!(gamma > 0)) fails.push({ id: 'unstable', text: `net damping $\\gamma_{\\rm eff}/\\omega_m=${fmtT(gamma)}\\le0$: no steady state` });
    else if (!(gamma <= LIMITS.netDampingFraction * m)) fails.push({ id: 'over-damped', text: `net damping $${fmtT(gamma)}>0.05\\min(k,1)=${fmtT(LIMITS.netDampingFraction * m)}$` });
    if (!(sigmaAbs <= LIMITS.selfEnergy)) fails.push({ id: 'self-energy', text: `self-energy too large: $|\\sigma_c(1)|=${fmtT(sigmaAbs)}>0.05$` });
    if (!(slope.value <= LIMITS.slope)) fails.push({ id: 'slope', text: `self-energy not smooth across the line: $|\\partial_z\\sigma_c|=${fmtT(slope.value)}>0.1$` });
    return { fails, rates: r, gamma, sigma, sigmaAbs, slope };
  }
  const admittedAt = (q, k, d) => autonomousChecks(q, k, d).fails.length === 0;

  // ---- The state at the current setting ------------------------------------------------------------------------
  function feedbackState(u) {
    const meas = measurement(u.q, u.k, u.eta);
    const fails = feedbackChecks(u);
    const gamma = u.eps + u.v;
    if (u.q === 0) {
      if (u.v === 0) {
        // no light, no feedback: the bath alone
        const parts = { bath: u.nth + 0.5, radiation: 0, error: 0, total: u.nth + 0.5 };
        return { branch: 'bath-only', admitted: true, fails, gamma, meas, parts, occupation: u.nth, optimum: null };
      }
      return { branch: 'no-probe', admitted: false, fails, gamma, meas, parts: null, occupation: null, optimum: null };
    }
    const parts = feedbackEnergy(u.nth, meas.rho, u.eta, u.v, u.eps);
    const curveAdmitted = fails.every(f => f.id === 'broad-line');
    const optimum = curveAdmitted ? feedbackOptimum(u.nth, meas.rho, u.eta, V_ADMITTED, u.eps) : null;
    const admitted = fails.length === 0;
    return {
      branch: 'feedback', admitted, curveAdmitted, fails, gamma, meas, parts: admitted ? parts : null, rawParts: parts,
      occupation: admitted ? parts.total - 0.5 : null, optimum
    };
  }
  function autonomousState(u) {
    const meas = measurement(u.q, u.k, u.eta);
    const c = autonomousChecks(u.q, u.k, u.d);
    const r = c.rates, gamma = c.gamma, spring = springShift(u.q, u.k, u.d);
    const admitted = c.fails.length === 0;
    const parts = admitted ? { bath: u.eps * u.nth / gamma, optical: r.aPlus / gamma } : null;
    return {
      branch: u.q === 0 ? 'bath-only' : 'autonomous', admitted, fails: c.fails, gamma, meas,
      aMinus: r.aMinus, aPlus: r.aPlus, damping: r.aMinus - r.aPlus, spring, Dm: r.Dm, Dp: r.Dp,
      sigma: c.sigma, sigmaAbs: c.sigmaAbs, slope: c.slope,
      parts, occupation: admitted ? (u.eps * u.nth + r.aPlus) / gamma : null,
      floor: floorOptimum(u.k)
    };
  }

  // ---- Sampling with refinement --------------------------------------------------------------------------------
  // Insert midpoints until the linear interpolation of every plotted ordinate is within refineAbs + refineRel |y|.
  // f(x) returns an array of physical ordinates (null where not drawn); plot[i] maps a physical value to the plotted
  // one and back (identity, or log10 for the occupation). Segments with an undrawn end are not refined. A segment
  // still outside tolerance after refineDepth halvings is reported as unresolved and becomes a gap.
  function refine(xs, f, opts = {}) {
    const fwd = opts.forward || [], inv = opts.inverse || [], skip = opts.skip || (() => false);
    const xsOut = [], ysOut = [];
    let unresolved = 0, count = 0;
    const tolOK = (a, b, m) => {
      for (let i = 0; i < m.length; i++) {
        if (a[i] === null || b[i] === null || m[i] === null) continue;
        if (skip(i, a[i], b[i], m[i])) continue;
        const F = fwd[i] || (y => y), G = inv[i] || (y => y);
        const interp = G((F(a[i]) + F(b[i])) / 2);
        if (!(Math.abs(m[i] - interp) <= GRID.refineAbs + GRID.refineRel * Math.abs(m[i]))) return false;
      }
      return true;
    };
    const push = (x, y) => { xsOut.push(x); ysOut.push(y); count++; };
    // Points are pushed in order; an unresolved piece is a NaN row between its two ends, so the line breaks there
    function segment(x0, y0, x1, y1, depth) {
      const xm = (x0 + x1) / 2, ym = f(xm);
      if (tolOK(y0, y1, ym)) return;
      if (depth >= GRID.refineDepth || count >= GRID.maxPoints) { unresolved++; xsOut.push(NaN); ysOut.push(ym.map(() => NaN)); return; }
      segment(x0, y0, xm, ym, depth + 1);
      push(xm, ym);
      segment(xm, ym, x1, y1, depth + 1);
    }
    let prev = null;
    for (const x of xs) {
      const y = f(x);
      if (prev) segment(prev.x, prev.y, x, y, 0);
      push(x, y);
      prev = { x, y };
    }
    return { x: xsOut, y: ysOut, unresolved };
  }
  const sortedUnique = arr => [...new Set(arr.filter(Number.isFinite))].sort((a, b) => a - b);
  const column = (ys, i) => ys.map(y => (y[i] === null || y[i] === undefined ? NaN : y[i]));

  // Bisection between x0 (predicate true) and x1 (false): the last true point
  function boundary(pred, x0, x1) {
    let a = x0, b = x1;
    for (let j = 0; j < GRID.bisect && Math.abs(b - a) > 1e-13; j++) { const m = (a + b) / 2; if (pred(m)) a = m; else b = m; }
    return a;
  }

  // Feedback: the three energies and their sum against v on [0, 0.02], drawn up to the admitted edge
  function energyScan(u, st) {
    const N = GRID.gain, vHi = PARAMS.feedback.range[1], rho = st.meas.rho;
    const base = [];
    for (let j = 0; j < N; j++) base.push(vHi * j / (N - 1));
    const extra = [u.v, V_ADMITTED];
    if (st.optimum) extra.push(st.optimum.vStar);
    const xs = sortedUnique([...base, ...extra]).filter(v => v <= V_ADMITTED);
    const f = v => { const e = feedbackEnergy(u.nth, rho, u.eta, v, u.eps); return [e.bath, e.radiation, e.error, e.total]; };
    const r = refine(xs, f);
    return {
      v: r.x, bath: column(r.y, 0), radiation: column(r.y, 1), error: column(r.y, 2), total: column(r.y, 3),
      unresolved: r.unresolved, edge: V_ADMITTED, range: [0, vHi], baseCount: N
    };
  }

  // Autonomous: the optical filter over the scattered-photon offset
  function filterScan(u) {
    const lo = Math.min(-GRID.spectralPad, u.d - GRID.spectralWidths * u.k);
    const hi = Math.max(GRID.spectralPad, u.d + GRID.spectralWidths * u.k);
    const N = GRID.spectrum, base = [];
    for (let j = 0; j < N; j++) base.push(lo + (hi - lo) * j / (N - 1));
    const xs = sortedUnique([...base, -1, 0, 1, u.d]);
    const r = refine(xs, z => [filter(u.q, u.k, u.d, z)]);
    return { z: r.x, y: column(r.y, 0), unresolved: r.unresolved, range: [lo, hi], peak: 4 * u.q * u.q / u.k, baseCount: N };
  }

  // Autonomous: rates, spring and occupation against the effective detuning d at fixed q, k, n_th (independent of the
  // current d), over the knob range
  function detuningScan(q, k, nth, W = PARAMS.detuning.range[1]) {
    const N = GRID.detuning, dLo = Math.max(PARAMS.detuning.range[0], -W), dHi = Math.min(PARAMS.detuning.range[1], W);
    const base = [];
    for (let j = 0; j < N; j++) base.push(dLo + (dHi - dLo) * j / (N - 1));
    const fl = floorOptimum(k);
    const exact = [0, -1, 1, fl.dStar].filter(d => d >= dLo && d <= dHi);
    // rates and spring everywhere, refined
    const fr = d => { const r = rates(q, k, d); return [r.aMinus, r.aPlus, r.aMinus - r.aPlus, springShift(q, k, d), EPS + r.aMinus - r.aPlus]; };
    let xs = sortedUnique([...base, ...exact]);
    const rr = refine(xs, fr);
    // zeros of gamma: bisection on every sign change of the refined samples
    const roots = [];
    const gam = d => EPS + rates(q, k, d).aMinus - rates(q, k, d).aPlus;
    for (let j = 1; j < rr.x.length; j++) {
      const x0 = rr.x[j - 1], x1 = rr.x[j];
      if (!Number.isFinite(x0) || !Number.isFinite(x1)) continue;
      const g0 = gam(x0), g1 = gam(x1);
      if ((g0 > 0) !== (g1 > 0)) roots.push(g0 > 0 ? boundary(d => gam(d) > 0, x0, x1) : boundary(d => gam(d) > 0, x1, x0));
    }
    // the unstable intervals, gamma <= 0, as [from, to] pairs
    const unstable = [];
    {
      const pts = sortedUnique([dLo, ...roots, dHi]);
      for (let j = 1; j < pts.length; j++) { const mid = (pts[j - 1] + pts[j]) / 2; if (!(gam(mid) > 0)) unstable.push([pts[j - 1], pts[j]]); }
    }
    // the occupation and its parts where admitted; the edges of the admitted region by bisection on the predicate
    const ok = d => admittedAt(q, k, d);
    const occAt = d => {
      if (!ok(d)) return [null, null, null];
      const r = rates(q, k, d), g = EPS + r.aMinus - r.aPlus;
      return [(EPS * nth + r.aPlus) / g, EPS * nth / g, r.aPlus / g];
    };
    let pts = sortedUnique([...base, ...exact, ...roots]);
    const edges = [];
    for (let j = 1; j < pts.length; j++) {
      const a = ok(pts[j - 1]), b = ok(pts[j]);
      if (a && !b) edges.push(boundary(ok, pts[j - 1], pts[j]));
      else if (!a && b) edges.push(boundary(ok, pts[j], pts[j - 1]));
    }
    pts = sortedUnique([...pts, ...edges]);
    // the frame: decades from the smallest drawn value to 100 times the larger of n_th and 1
    const top = Math.max(2, Math.ceil(Math.log10(Math.max(nth, 1))) + 2);
    const topN = 10 ** top;
    const log = y => Math.log10(y), exp = y => 10 ** y;
    const ro = refine(pts, occAt, {
      forward: [log, log, log], inverse: [exp, exp, exp],
      skip: (i, a, b, m) => !(a > 0 && b > 0 && m > 0) || (a > topN && b > topN && m > topN)
    });
    // break the occupation lines wherever a sample is not admitted
    const n = column(ro.y, 0), bath = column(ro.y, 1), optical = column(ro.y, 2);
    let lowest = Infinity;
    for (const arr of [n, bath, optical]) for (const y of arr) if (y > 0 && Number.isFinite(y)) lowest = Math.min(lowest, y);
    const bottom = Number.isFinite(lowest) ? Math.max(-8, Math.min(top - 2, Math.floor(Math.log10(lowest)))) : top - 4;
    return {
      d: rr.x, aMinus: column(rr.y, 0), aPlus: column(rr.y, 1), damping: column(rr.y, 2), spring: column(rr.y, 3),
      gamma: column(rr.y, 4), roots, unstable, edges,
      occ: { d: ro.x, n, bath, optical, logTop: top, logBottom: bottom },
      unresolved: rr.unresolved + ro.unresolved, floor: fl, range: [dLo, dHi], baseCount: N
    };
  }

  // A small cache: the detuning scan depends on the current detuning only through its whole-number window
  let scanCache = { key: null, value: null };
  function detuningScanCached(q, k, nth, W) {
    const key = `${q}|${k}|${nth}|${W}`;
    if (scanCache.key !== key) scanCache = { key, value: detuningScan(q, k, nth, W) };
    return scanCache.value;
  }

  // ---- Everything the view draws, at one setting ----------------------------------------------------------------
  function compute(p, { scans = true } = {}) {
    const params = parameters(p), u = used(params);
    const st = u.method === 'feedback' ? feedbackState(u) : autonomousState(u);
    const out = { params, used: u, state: st, admitted: st.admitted, fails: st.fails, branch: st.branch };
    const detuning = { effective: u.d, shift: u.shift, bare: u.d0 };      // reported; the optics use u.d only
    if (u.method === 'feedback') {
      const o = st.optimum;
      out.readouts = {
        'm46-lc-occupation': st.occupation,
        'm46-lc-total-damping': st.gamma,
        'm46-lc-measurement': st.meas.rho,
        'm46-lc-feedback-optimum': o ? o.vStar : null,
        'm46-lc-feedback-minimum': o ? o.nMin : null,
        'm46-lc-bath-part': st.parts ? st.parts.bath : null,
        'm46-lc-rp-part': st.parts ? st.parts.radiation : null,
        'm46-lc-error-part': st.parts ? st.parts.error : null,
        'm46-lc-detuning': detuning
      };
      if (scans && st.branch === 'feedback' && st.curveAdmitted) {
        out.energy = energyScan(u, st);
        // the frame: three times the admitted minimum energy, and at least 1.5 quanta
        out.energy.top = Math.max(1.5, 3 * (o.nMin + 0.5));
      } else out.energy = null;
    } else {
      out.readouts = {
        'm46-lc-occupation': st.occupation,
        'm46-lc-total-damping': st.gamma,
        'm46-lc-measurement': st.meas.rho,
        'm46-lc-downward': st.aMinus,
        'm46-lc-upward': st.aPlus,
        'm46-lc-optical-damping': st.damping,
        'm46-lc-spring': st.spring,
        'm46-lc-bath-part': st.parts ? st.parts.bath : null,
        'm46-lc-detuning': detuning
      };
      if (scans) {
        out.filter = filterScan(u);
        out.scan = detuningScanCached(u.q, u.k, u.nth, scanWindow(u.d, u.k));
      }
    }
    return out;
  }

  return {
    EPS, METHODS, PARAMS, IDS, LIMITS, GRID, WINDOW, V_ADMITTED, scanWindow,
    staticShift, bareDetuning,
    parameters, used, measurement, feedbackEnergy, feedbackOptimum, rates, springShift, filter, selfEnergy,
    selfEnergySlope, slopeMax, floorOptimum, feedbackChecks, autonomousChecks, admittedAt, feedbackState,
    autonomousState, refine, energyScan, filterScan, detuningScan, compute, fmtT
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // Cooling with light: one lab, two exclusive methods. Above the plots: a sentence naming the method and whether
  // the setting is admitted, a drawing of the active physical path, and two evaluated-equation strips with the
  // current values substituted. Measurement feedback draws the three energy contributions, their sum and the half
  // quantum against feedback damping. Optical cooling draws the cavity filter with both sidebands, then rates and
  // spring against detuning, then the occupation and its two parts against detuning (log scale). Every legend entry
  // names its line style, so color is never the only cue. Each method keeps its own settings: switching restores
  // that method's last settings; Defaults resets both. Knob events are coalesced into one draw per animation frame.

  const SVG_NS = 'http://www.w3.org/2000/svg';
  const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));

  // Numbers. sig: four significant figures as TeX, a power of ten below 1e-3 or from 1e4 (where toPrecision would
  // print exponent notation, 1e4 itself after rounding included). inp: a knob value, at most
  // four significant figures without padded zeros.
  function sig(v) {
    if (v === 0) return '0';
    const a = Math.abs(v), t = v.toPrecision(4);
    if (a >= 1e-3 && !/e/.test(t)) return t;
    let e = Math.floor(Math.log10(a)), m = (v / 10 ** e).toPrecision(4);
    if (Math.abs(Number(m)) >= 10) { e += 1; m = (v / 10 ** e).toPrecision(4); }
    return `${m}\\times10^{${e}}`;
  }
  function inp(v) {
    if (v === 0) return '0';
    const a = Math.abs(v);
    if (a >= 1e-3 && a < 1e5) return String(Number(v.toPrecision(4)));
    const e = Math.floor(Math.log10(a));
    return `${Number((v / 10 ** e).toPrecision(4))}\\times10^{${e}}`;
  }
  const par = v => (v < 0 ? `(${inp(v)})` : inp(v));      // a value raised to a power
  // A number as plain text for the drawing: four significant figures, a power of ten with superscript digits below
  // 1e-3 or from 1e5, and a true minus sign
  const SUP = Object.freeze({ '-': '⁻', 0: '⁰', 1: '¹', 2: '²', 3: '³', 4: '⁴', 5: '⁵', 6: '⁶', 7: '⁷', 8: '⁸', 9: '⁹' });
  function plainNum(v) {
    if (v === 0) return '0';
    const a = Math.abs(v);
    if (a >= 1e-3 && a < 1e5) return String(Number(v.toPrecision(4))).replace('-', '−');
    let e = Math.floor(Math.log10(a)), m = Number((v / 10 ** e).toPrecision(4));
    if (Math.abs(m) >= 10) { e += 1; m = Number((v / 10 ** e).toPrecision(4)); }
    return `${String(m).replace('-', '−')}×10${[...String(e)].map(c => SUP[c]).join('')}`;
  }
  // A detuning as plain text for the drawing, six significant figures like fine(), so the static shift stays visible
  function plainFine(v) {
    if (v === 0) return '0';
    const a = Math.abs(v);
    if (a >= 1e-3 && a < 1e5) return String(Number(v.toPrecision(6))).replace('-', '−');
    let e = Math.floor(Math.log10(a)), m = Number((v / 10 ** e).toPrecision(6));
    if (Math.abs(m) >= 10) { e += 1; m = Number((v / 10 ** e).toPrecision(6)); }
    return `${String(m).replace('-', '−')}×10${[...String(e)].map(c => SUP[c]).join('')}`;
  }
  // Card TeX as plain text for tooltips, which cannot hold rendered mathematics
  const GREEK = Object.freeze({ alpha: 'α', beta: 'β', gamma: 'γ', Gamma: 'Γ', delta: 'δ', Delta: 'Δ', epsilon: 'ε', eta: 'η',
    kappa: 'κ', omega: 'ω', Omega: 'Ω', rho: 'ρ', sigma: 'σ', chi: 'χ', partial: '∂', min: 'min', max: 'max', cdot: '·', pm: '±', mp: '∓' });
  const SUBS = Object.freeze({ '-': '₋', '+': '₊', 0: '₀', 1: '₁', 2: '₂', m: 'ₘ', '*': '*' });
  function plainTex(t) {
    return String(t).replace(/\$([^$]+)\$/g, (_, m) => m
      .replace(/\\mathcal\s*L/g, '𝓛').replace(/\\(?:rm|mathrm|text)\s*/g, '')
      .replace(/\\sqrt\{([^{}]*)\}/g, '√($1)')
      .replace(/\\le(?![A-Za-z])/g, '≤').replace(/\\ge(?![A-Za-z])/g, '≥')
      .replace(/\\(?:left|right|,|;|!|\s)/g, '')
      .replace(/\\([A-Za-z]+)/g, (w, name) => GREEK[name] || name)
      .replace(/\^\{?2\}?/g, '²').replace(/\^\{?\*\}?/g, '*')
      .replace(/_\{?([-+0-2m*])\}?(?![A-Za-z0-9{])/g, (w, c) => SUBS[c])
      .replace(/[{}]/g, '').replace(/-/g, '−'));
  }
  // a detuning, to six significant figures without padded zeros, so the static shift stays visible
  function fine(v) {
    if (v === 0) return '0';
    const a = Math.abs(v);
    if (a >= 1e-3 && a < 1e5) return String(Number(v.toPrecision(6)));
    const e = Math.floor(Math.log10(a));
    return `${Number((v / 10 ** e).toPrecision(6))}\\times10^{${e}}`;
  }

  // Inline mathematics with the punctuation that follows it, kept on one line so a full stop never wraps alone
  const NOWRAP = '<span class="lab-nowrap" style="white-space:nowrap">';
  function sentenceHTMLWith(tex, text) {
    const parts = String(text).split(/(\$[^$]+\$)/);
    let html = '';
    for (let i = 0; i < parts.length; i++) {
      const part = parts[i];
      if (!/^\$.*\$$/.test(part)) { html += esc(part); continue; }
      const next = parts[i + 1] || '', punct = (next.match(/^[.,;:)]+/) || [''])[0];
      html += NOWRAP + tex(part.slice(1, -1)) + esc(punct) + '</span>';
      if (punct) parts[i + 1] = next.slice(punct.length);
    }
    return html;
  }
  const METHOD_TEXT = Object.freeze({
    feedback: 'Measurement feedback: a probe on the shifted cavity resonance ($d=0$) records the mirror position and a controller returns a velocity force of damping $v$.',
    autonomous: 'Optical cooling: no record is used and no controller acts; the cavity responds to the motion with a delay, and that delayed light force damps or amplifies it.'
  });
  const DOMAIN_TEXT = Object.freeze({
    feedback: 'Admitted for $k\\ge20$, $q/k\\le0.01$ and $0<\\epsilon+v\\le0.02$.',
    autonomous: 'Admitted for $q/\\min(k,1)\\le0.1$, $0<\\gamma_{\\rm eff}/\\omega_m\\le0.05\\min(k,1)$ and a smooth self-energy across the line.'
  });
  const DETUNING_NOTES = Object.freeze({
    feedback: 'Fixed at the shifted resonance, $d=0$, in Measurement feedback.',
    autonomous: 'Measured from the shifted resonance. The laser itself sits at the bare $d_0=d-s$, with $s=-2q^2/(1+\\epsilon^2/4)$.'
  });
  const KNOB_NOTES = Object.freeze({
    detuning: DETUNING_NOTES.autonomous,
    feedback: 'Zero in Optical cooling: no controller.',
    efficiency: 'Optical cooling uses no record, so this loss after the cavity leaves its mechanics unchanged.'
  });
  const LEGEND = Object.freeze({
    total: 'total, n + 1/2 (solid)', bath: 'bath (dashed)', radiation: 'radiation pressure (dotted)',
    error: 'returned detector error (dash-dot)', half: 'half quantum, n = 0 (thin dashed)',
    optimum: 'admitted minimum (vertical)', constrained: 'constrained minimum at the edge (vertical)',
    current: 'current setting (dot)', above: 'current setting, above the frame (arrow)',
    filter: 'cavity filter q²𝓛(z) (solid)', stemMinus: 'z = +1: removes a phonon, a₋ (thick)',
    stemPlus: 'z = −1: adds a phonon, a₊ (thick)', laser: 'laser, z = 0 (thin dashed)', center: 'cavity center, z = d (dotted)',
    damping: 'optical damping a₋ − a₊ (solid)', aMinus: 'a₋ (dashed)', aPlus: 'a₊ (dotted)', spring: 'spring shift δωₘ/ωₘ (dash-dot)',
    unstable: 'γ_eff ≤ 0, no steady state (thick bar)', dnow: 'current detuning d (vertical)',
    occupation: 'occupation n (solid)', bathPart: 'bath part εn_th/γ_eff (dashed)', opticalPart: 'optical part a₊/γ_eff (dotted)',
    dstar: 'd* = √(1 + (k/2)²), lowest optical floor (vertical)'
  });
  const STYLE = Object.freeze({
    total: { role: 'primary', width: 2.6 }, bath: { role: 'secondary', width: 2, dash: '7 4' },
    radiation: { role: 'tertiary', width: 2.2, dash: '2 3' }, error: { role: 'accent', width: 2, dash: '9 3 2 3' },
    half: { role: 'reference', width: 1.2, dash: '4 4' }, optimum: { role: 'bound', width: 1.5 }, constrained: { role: 'warning', width: 1.5 },
    current: { role: 'input', width: 3 }, above: { role: 'input', width: 2.4 },
    filter: { role: 'primary', width: 2.4 }, stemMinus: { role: 'accent', width: 4 }, stemPlus: { role: 'secondary', width: 4 },
    laser: { role: 'reference', width: 1.2, dash: '4 4' }, center: { role: 'bound', width: 1.6, dash: '1 3' },
    damping: { role: 'primary', width: 2.6 }, aMinus: { role: 'accent', width: 2, dash: '7 4' }, aPlus: { role: 'secondary', width: 2.2, dash: '2 3' },
    spring: { role: 'tertiary', width: 2, dash: '9 3 2 3' }, unstable: { role: 'warning', width: 6 }, dnow: { role: 'input', width: 1.4 },
    occupation: { role: 'primary', width: 2.6 }, bathPart: { role: 'secondary', width: 2, dash: '7 4' },
    opticalPart: { role: 'accent', width: 2.2, dash: '2 3' }, dstar: { role: 'bound', width: 1.4, dash: '6 3' }
  });
  const PLOT_IDS = Object.freeze(['plot-energy', 'plot-filter', 'plot-rates', 'plot-occupation']);
  const MODE_PLOTS = Object.freeze({ feedback: ['plot-energy'], autonomous: ['plot-filter', 'plot-rates', 'plot-occupation'] });

  // ---- The drawing of the active path ------------------------------------------------------------------------
  // Subscripts keep the full text size: at a 360 px screen the drawing is 302 px wide, and 14 units render at 12.4 px
  const DW = 340, DH = 250, FONT = 14, SUBF = 14;
  const C = Object.freeze({ ink: 'var(--text)', muted: 'var(--muted)', light: 'var(--plot-primary)', bath: 'var(--plot-secondary)',
    loop: 'var(--plot-tertiary)', force: 'var(--plot-accent)' });
  // A text in a small markup: *x* italic, _{x} subscript
  function rich(s) {
    let out = '', italic = false, sub = false, buf = '', dy = 0;
    const push = () => {
      if (!buf) return;
      const attrs = (dy ? ` dy="${dy}"` : '') + (italic ? ' font-style="italic"' : '') + (sub ? ` font-size="${SUBF}"` : '');
      out += attrs ? `<tspan${attrs}>${esc(buf)}</tspan>` : esc(buf);
      buf = ''; dy = 0;
    };
    for (let i = 0; i < s.length; i++) {
      const c = s[i];
      if (c === '*') { push(); italic = !italic; }
      else if (c === '_' && s[i + 1] === '{') { push(); sub = true; dy += 4; i++; }
      else if (c === '}' && sub) { push(); sub = false; dy -= 4; }
      else buf += c;
    }
    push();
    return out;
  }
  const r2 = v => Math.round(v * 100) / 100;
  const text = (x, y, body, anchor, color, extra = '') =>
    `<text x="${x}" y="${y}" text-anchor="${anchor}" fill="${color}" font-size="${FONT}" style="font-family:var(--sans)"${extra}>${rich(body)}</text>`;
  const line = (pts, color, width, dash) =>
    `<path d="M${pts.map(p => p.map(r2).join(' ')).join('L')}" fill="none" stroke="${color}" stroke-width="${width}" stroke-linecap="round" stroke-linejoin="round"${dash ? ` stroke-dasharray="${dash}"` : ''}/>`;
  function arrow(x1, y1, x2, y2, color, width, dash) {
    const a = Math.atan2(y2 - y1, x2 - x1), L = 7 + 1.2 * width, hw = 3.5 + 0.8 * width;
    const bx = x2 - L * Math.cos(a), by = y2 - L * Math.sin(a);
    const p1 = [bx + hw * Math.sin(a), by - hw * Math.cos(a)], p2 = [bx - hw * Math.sin(a), by + hw * Math.cos(a)];
    return line([[x1, y1], [bx, by]], color, width, dash) +
      `<path d="M${r2(x2)} ${r2(y2)}L${r2(p1[0])} ${r2(p1[1])}L${r2(p2[0])} ${r2(p2[1])}Z" fill="${color}" stroke="none"/>`;
  }
  function drawingMarkup(r, title) {
    const u = r.used, fb = u.method === 'feedback', lit = u.q > 0, st = r.state;
    const effect = !lit ? 'none' : fb || st.damping === 0 ? 'noise' : st.damping > 0 ? 'damps' : 'anti-damps';
    const lightColor = lit ? C.light : C.muted;
    const y0 = 80;
    let s = `<svg xmlns="${SVG_NS}" viewBox="0 0 ${DW} ${DH}" width="100%" role="img" aria-label="${esc(title)}" data-output="drawing" ` +
      `data-method="${u.method}" data-controller="${fb ? 'on' : 'off'}" data-light="${lit ? 'on' : 'off'}" data-effect="${effect}" ` +
      `data-effective="${u.d}" data-bare="${u.d0}" ` +
      `style="display:block;width:100%;max-width:440px;height:auto">`;
    // laser and its detuning
    s += `<rect x="4" y="66" width="54" height="28" rx="4" fill="none" stroke="${lightColor}" stroke-width="2"/>` +
      text(31, 85, lit ? 'laser' : 'off', 'middle', lightColor) +
      text(4, 30, `*d* = ${plainFine(u.d)}`, 'start', C.ink) +
      text(4, 50, `*d*_{0} = ${plainFine(u.d0)}`, 'start', C.muted);
    s += arrow(58, y0, 80, y0, lightColor, 2);
    // circulator
    s += `<circle cx="92" cy="${y0}" r="11" fill="none" stroke="${C.ink}" stroke-width="1.6"/>` +
      `<path d="M86 ${y0 - 5}A7 7 0 1 1 86 ${y0 + 5}" fill="none" stroke="${C.ink}" stroke-width="1.3"/>` +
      `<path d="M83 ${y0 + 2}L86 ${y0 + 6}L90 ${y0 + 3}Z" fill="${C.ink}"/>`;
    s += line([[103, y0], [150, y0]], lightColor, 2);
    // cavity: input mirror, intracavity light, moving mirror on its spring
    s += `<rect x="150" y="56" width="5" height="48" fill="${C.ink}"/>`;
    if (lit) s += `<rect x="155" y="70" width="67" height="20" fill="${C.light}" fill-opacity="0.22"/>`;
    s += text(188, 52, `*k* = ${plainNum(u.k)}`, 'middle', C.ink) + text(188, 85, `*q* = ${plainNum(u.q)}`, 'middle', C.ink);
    s += `<rect x="222" y="44" width="10" height="84" rx="2" fill="none" stroke="${C.ink}" stroke-width="2"/>`;
    const zig = [[232, y0], [238, y0]];
    for (let j = 0; j < 6; j++) zig.push([242 + 6 * j, j % 2 ? y0 + 7 : y0 - 7]);
    zig.push([278, y0]);
    s += line(zig, C.ink, 1.6) + line([[280, y0 - 22], [280, y0 + 22]], C.ink, 2);
    for (const y of [y0 - 18, y0 - 6, y0 + 6, y0 + 18]) s += line([[280, y], [288, y - 8]], C.ink, 1.1);
    // the thermal bath
    const wave = [];
    for (let j = 0; j <= 16; j++) wave.push([227 + 4 * Math.sin(j * Math.PI / 4), 4 + 2.2 * j]);
    s += line(wave, C.bath, 1.6) + arrow(227, 38, 227, 43, C.bath, 1.6);
    s += text(235, 22, `bath, *n*_{th} = ${plainNum(u.nth)}`, 'start', C.bath);
    // the light force on the mirror and what it does
    if (lit) {
      s += arrow(176, 116, 220, 116, fb ? C.light : C.force, fb ? 2 : 3);
      s += text(176, 138, fb ? 'light force' : 'delayed light force', 'middle', fb ? C.light : C.force);
      s += text(176, 156, effect === 'noise' ? 'noise, no damping' : effect === 'damps' ? 'damps the motion' : 'amplifies the motion', 'middle', fb ? C.light : C.force);
    }
    // output: collection loss, detector, record
    const recColor = fb && lit ? C.loop : C.muted;
    s += arrow(92, 91, 92, 150, lightColor, 1.8);
    s += line([[80, 148], [104, 172]], C.ink, 2);                              // the loss beam splitter
    s += arrow(86, 160, 44, 160, C.muted, 1.4) + text(24, 156, 'loss', 'middle', C.muted);
    s += text(4, 180, `*η* = ${plainNum(u.eta)}`, 'start', C.ink);
    s += arrow(92, 172, 92, 190, lightColor, 1.8);
    s += `<path d="M80 190H104V198A12 12 0 0 1 80 198Z" fill="none" stroke="${C.ink}" stroke-width="2"/>`;
    s += text(92, 228, 'detector', 'middle', C.ink);
    if (fb) {
      s += arrow(106, 200, 160, 200, recColor, 2) + text(134, 189, '*x*_{obs}', 'middle', recColor);
      s += `<rect x="162" y="184" width="104" height="40" rx="4" fill="none" stroke="${recColor}" stroke-width="2"/>` +
        text(214, 200, 'controller', 'middle', recColor) + text(214, 218, `*v* = ${plainNum(u.v)}`, 'middle', recColor);
      s += line([[266, 204], [314, 204], [314, 116]], recColor, 2) + arrow(314, 116, 236, 116, recColor, 2);
      s += text(308, 150, 'feedback', 'end', recColor);
    } else {
      s += line([[106, 200], [150, 200]], C.muted, 1.6, '4 4') + text(158, 205, 'record unused', 'start', C.muted);
    }
    return s + '</svg>';
  }

  // ---- Equation strips -----------------------------------------------------------------------------------------
  // Every row is short enough for a 302 px strip at 360 px: results that would widen a row sit on their own row,
  // and the feedback energy is evaluated term by term before the sum
  function strips(r) {
    const u = r.used, st = r.state, out = [];
    const env = rows => `\\begin{aligned}${rows.join('\\\\')}\\end{aligned}`;
    if (u.method === 'feedback') {
      if (st.branch === 'bath-only') {
        out.push({ id: 'model', tex: env(['q&=0,\\quad v=0:\\ \\text{no light, no feedback}', `n&=n_{\\rm th}=${sig(u.nth)}`]) });
        return out;
      }
      const rho = st.meas.rho, P = st.rawParts, g = u.eps + u.v;
      const rows = [
        `s&=-\\frac{2q^2}{1+\\epsilon^2/4}=${sig(u.shift)}`,
        'd&=0',
        `d_0&=d-s=${fine(u.d0)}`,
        `\\rho&=\\frac{4q^2}{k}=\\frac{4\\cdot${par(u.q)}^2}{${inp(u.k)}}`,
        `&=${sig(rho)}`
      ];
      if (P) {
        rows.push(`n+\\tfrac12&=\\frac{\\epsilon(n_{\\rm th}+\\frac12)+\\rho+v^2/(16\\eta\\rho)}{\\epsilon+v}`,
          `&=\\frac{${sig(u.eps * (u.nth + 0.5))}}{${sig(g)}}\\ (\\text{bath})`,
          `&{}+\\frac{${sig(rho)}}{${sig(g)}}\\ (\\text{radiation})`,
          `&{}+\\frac{${sig(u.v * u.v / (16 * u.eta * rho))}}{${sig(g)}}\\ (\\text{returned error})`,
          ...([P.bath, P.radiation, P.error].some(x => /times/.test(sig(x)))
            ? [`&=${sig(P.bath)}+${sig(P.radiation)}`, `&{}+${sig(P.error)}`]
            : [`&=${sig(P.bath)}+${sig(P.radiation)}+${sig(P.error)}`]),
          `&=${sig(P.total)}`,
          st.admitted ? `n&=${sig(P.total - 0.5)}` : 'n&:\\ \\text{withheld}');
      } else rows.push('n&:\\ \\text{withheld}');
      out.push({ id: 'model', tex: env(rows) });
      const o = st.optimum;
      if (o) {
        const opt = [`A&=\\epsilon(n_{\\rm th}+\\tfrac12)+\\rho=${sig(o.A)}`, `B&=\\frac1{16\\eta\\rho}=${sig(o.B)}`,
          `v_*&=-\\epsilon+\\sqrt{\\epsilon^2+A/B}`, `&=${sig(o.vStar)}`, `n_*&=2Bv_*-\\tfrac12=${sig(o.nStar)}`];
        if (o.constrained) opt.push(`&v_*>${sig(o.vMax)}:`, `n_{\\min}&=${sig(o.nMin)}\\ \\text{at the edge}`);
        out.push({ id: 'optimum', tex: env(opt) });
      }
      return out;
    }
    const dm = u.d - 1, dp = u.d + 1, h = u.k / 2;
    const rows = [
      `s&=-\\frac{2q^2}{1+\\epsilon^2/4}=${sig(u.shift)}`,
      `d_0&=d-s=${fine(u.d0)}`,
      `a_\\mp&=\\frac{q^2k}{(k/2)^2+(d\\mp1)^2}`,
      `a_-&=\\frac{${par(u.q)}^2\\cdot${inp(u.k)}}{${par(h)}^2+${par(dm)}^2}`,
      `&=${sig(st.aMinus)}`,
      `a_+&=\\frac{${par(u.q)}^2\\cdot${inp(u.k)}}{${par(h)}^2+${par(dp)}^2}`,
      `&=${sig(st.aPlus)}`,
      `n&=\\frac{\\epsilon n_{\\rm th}+a_+}{\\epsilon+a_--a_+}`
    ];
    if (st.admitted) rows.push(`&=\\frac{${sig(u.eps * u.nth)}+${sig(st.aPlus)}}{${sig(st.gamma)}}`, `&=${sig(st.occupation)}`);
    else rows.push('&:\\ \\text{withheld}');
    out.push({ id: 'model', tex: env(rows) });
    out.push({ id: 'spring', tex: env([`\\frac{\\delta\\omega_m}{\\omega_m}&=-q^2\\left[\\frac{d-1}{D_-}+\\frac{d+1}{D_+}\\right]`,
      `&=-${par(u.q)}^2\\left[\\frac{${inp(dm)}}{${inp(st.Dm)}}+\\frac{${inp(dp)}}{${inp(st.Dp)}}\\right]`,
      `&=${sig(st.spring)}`]) });
    return out;
  }

  // ---- Readouts ----------------------------------------------------------------------------------------------
  const tex = v => `$${sig(v)}$`;
  function readoutItems(r) {
    const R = r.readouts, u = r.used, st = r.state, items = [];
    const add = (id, label, value) => items.push({ id, label, value });
    const reason = st.fails.length ? st.fails[0].text : '';
    add('m46-lc-occupation', 'Occupation $n$', R['m46-lc-occupation'] === null ? 'withheld' : tex(R['m46-lc-occupation']));
    add('m46-lc-total-damping', 'Total damping $\\gamma_{\\rm eff}/\\omega_m$', tex(R['m46-lc-total-damping']));
    if (u.method === 'feedback') {
      add('m46-lc-measurement', 'Measurement rate $\\rho=4q^2/k$', u.q === 0 ? '0, no record' : tex(R['m46-lc-measurement']));
      const o = st.optimum;
      add('m46-lc-feedback-optimum', 'Optimal damping $v_*$', !o ? 'unavailable' : o.inside ? tex(o.vStar) : `${tex(o.vStar)}, beyond the admitted $v\\le${sig(o.vMax)}$`);
      add('m46-lc-feedback-minimum', 'Minimum occupation $n_*$', !o ? 'unavailable' : o.inside ? `${tex(o.nMin)} (unconstrained)` : `${tex(o.nMin)} (constrained, at $v=${sig(o.vMax)}$)`);
      add('m46-lc-bath-part', 'Bath energy', R['m46-lc-bath-part'] === null ? 'withheld' : tex(R['m46-lc-bath-part']));
      add('m46-lc-rp-part', 'Radiation energy', R['m46-lc-rp-part'] === null ? 'withheld' : tex(R['m46-lc-rp-part']));
      add('m46-lc-error-part', 'Returned-error energy', R['m46-lc-error-part'] === null ? 'withheld' : tex(R['m46-lc-error-part']));
    } else {
      add('m46-lc-measurement', 'Calibration scale $4q^2/k$', tex(R['m46-lc-measurement']));
      add('m46-lc-downward', 'Downward rate $a_-$', tex(R['m46-lc-downward']));
      add('m46-lc-upward', 'Upward rate $a_+$', tex(R['m46-lc-upward']));
      add('m46-lc-optical-damping', 'Optical damping $a_--a_+$', tex(R['m46-lc-optical-damping']));
      add('m46-lc-spring', 'Spring shift $\\delta\\omega_m/\\omega_m$', tex(R['m46-lc-spring']));
      add('m46-lc-bath-part', 'Bath part $\\epsilon n_{\\rm th}/\\gamma_{\\rm eff}$', R['m46-lc-bath-part'] === null ? 'withheld' : tex(R['m46-lc-bath-part']));
    }
    add('m46-lc-detuning', 'Detunings $d$, $s$, $d_0$', u.method === 'feedback'
      ? `$d=0$, fixed at the shifted resonance; the laser sits at $d_0=d-s=${fine(u.d0)}$, with $s=${sig(u.shift)}$.`
      : `$d=${fine(u.d)}$ from the shifted resonance; the laser sits at $d_0=d-s=${fine(u.d0)}$, with $s=${sig(u.shift)}$.`);
    const name = u.method === 'feedback' ? 'Measurement feedback' : 'Optical cooling';
    const what = st.branch === 'bath-only' ? ', no light: the bath alone' : '';
    add('m46-lc-validity', 'Model state', st.admitted ? `${name}${what}, admitted.` : `${name}, withheld: ${reason}.`);
    return items;
  }

  // ---- Plots -------------------------------------------------------------------------------------------------
  const zip = (xs, ys, map = y => y) => { const out = new Array(xs.length); for (let j = 0; j < xs.length; j++) out[j] = [xs[j], map(ys[j])]; return out; };
  const series = (id, points, kind = 'line', label = LEGEND[id]) => Object.assign({ id, label, kind, points }, STYLE[id]);
  const log10 = y => (y > 0 && Number.isFinite(y) ? Math.log10(y) : NaN);
  const bars = (intervals, y) => { const pts = []; intervals.forEach(([a, b], j) => { if (j) pts.push([NaN, NaN]); pts.push([a, y], [b, y]); }); return pts; };

  StudyLab.register('light-cooling-balance', function mount(root, ctx) {
    const model = ctx.model, doc = root.ownerDocument || document;
    const card = ctx.card || {}, outputs = card.outputs || [];
    const titleOf = (id, fallback) => (outputs.find(o => o.id === id) || {}).title || fallback;
    const param = id => (card.parameters || []).find(p => p.id === id);
    const make = (tag, parent, className) => {
      const e = doc.createElement(tag);
      if (className) e.className = className;
      if (parent) parent.appendChild(e);
      return e;
    };
    // Text at least 12 CSS px: the engine sets readout labels, knob notes, legends and preset buttons smaller
    const host = (typeof root.closest === 'function' && root.closest('[data-kind="lab"]')) || root;
    if (host.classList) host.classList.add('light-cooling-lab');
    if (typeof root.appendChild === 'function') {
      make('style', root).textContent = '.light-cooling-lab .readout>span,.light-cooling-lab .lab-control small,' +
        '.light-cooling-lab .plot-legend,.light-cooling-lab .presets button{font-size:12px}';
    }
    const layout = ctx.layout(root);
    const sentenceHTML = text => sentenceHTMLWith(ctx.tex, text);

    // ---- the per-method settings ----
    const presetValues = id => Object.assign({}, ((card.presets || []).find(p => p.id === id) || {}).values || {});
    const defaults = () => Object.fromEntries((card.parameters || []).map(p => [p.id, p.default]));
    const reference = () => ({ autonomous: defaults(), feedback: Object.assign(defaults(), presetValues('feedback-reference')) });
    let memory = reference();
    let bulk = false, switching = false;
    // Each method's fixed knob: the detuning is 0 in feedback and the feedback damping is 0 in optical cooling. Applied
    // on mount (a stored state) and after every change, before anything is drawn.
    function normalize() {
      const s = ctx.state.all();
      if (s.method === 'feedback' && s.detuning !== 0) ctx.state.set('detuning', 0);
      if (s.method === 'autonomous' && s.feedback !== 0) ctx.state.set('feedback', 0);
    }
    // The SDK saves the current values; the other method's settings are saved beside them in the lab's record, as
    // `memory`, which the SDK's own writes preserve. Without a store the memory lasts for the page.
    const store = globalThis.StudyStore && typeof globalThis.StudyStore.get === 'function' ? globalThis.StudyStore : null;
    const OTHER = Object.freeze({ feedback: 'autonomous', autonomous: 'feedback' });
    const FIXED = Object.freeze({ feedback: { detuning: 0 }, autonomous: { feedback: 0 } });
    {
      let saved = null;
      try { saved = store ? store.get(['labs', ctx.id, 'memory']) : null; } catch (e) { saved = null; }
      for (const m of model.METHODS) {
        const v = saved && typeof saved === 'object' ? saved[m] : null;
        if (!v || typeof v !== 'object') continue;
        const clean = {};
        for (const id of model.IDS) if (id !== 'method' && Number.isFinite(Number(v[id]))) clean[id] = Number(v[id]);
        memory[m] = Object.assign(model.parameters(Object.assign({}, memory[m], clean, { method: m })), FIXED[m]);
      }
    }
    switching = true; normalize(); switching = false;
    let last = ctx.state.all();
    memory[last.method] = Object.assign({}, last);
    const memoryKey = () => JSON.stringify({ [OTHER[last.method]]: memory[OTHER[last.method]] });
    let savedMemory = memoryKey();
    function saveMemory() {
      if (!store || typeof store.set !== 'function') return;
      const key = memoryKey();
      if (key === savedMemory) return;
      savedMemory = key;
      try { store.set(['labs', ctx.id, 'memory'], JSON.parse(key)); } catch (e) { /* storage unavailable: the memory lasts for the page */ }
    }
    function onState() {
      if (switching) return;
      const now = ctx.state.all();
      const pureSwitch = !bulk && now.method !== last.method && model.IDS.every(id => id === 'method' || Object.is(now[id], last[id]));
      switching = true;
      try {
        if (pureSwitch) {
          memory[last.method] = Object.assign({}, last);
          const target = Object.assign({}, memory[now.method], { method: now.method });
          for (const id of model.IDS) if (id !== 'method' && !Object.is(ctx.state.get(id), target[id])) ctx.state.set(id, target[id]);
        }
        normalize();
      } finally { switching = false; }
      last = ctx.state.all();
      memory[last.method] = Object.assign({}, last);
      saveMemory();
    }
    const baseApply = ctx.state.applyPreset, baseReset = ctx.state.reset;
    function applyPreset(id) { bulk = true; try { baseApply(id); } finally { bulk = false; } onState(); }
    function reset() { memory = reference(); bulk = true; try { baseReset(); } finally { bulk = false; } onState(); }
    ctx.state.applyPreset = applyPreset;
    ctx.state.reset = reset;
    const offMemory = ctx.state.onChange(onState);

    // ---- controls ----
    const controls = layout.controls, knobs = {};
    // the method, a segmented choice
    {
      const spec = param('method');
      const holder = make('div', controls, 'lab-control lab-control-segmented');
      const label = make('span', holder, 'control-label');
      label.id = `${ctx.id}-method-label`;
      label.textContent = spec.label;
      holder.setAttribute('role', 'radiogroup');
      holder.setAttribute('aria-labelledby', label.id);
      if (spec.meaning) holder.title = plainTex(spec.meaning);
      const row = make('div', holder, 'lab-segments');
      const buttons = spec.choices.map((c, index) => {
        const b = make('button', row);
        b.type = 'button';
        b.textContent = c.label;
        b.id = `${ctx.id}-method-${c.value}`;
        b.dataset.value = c.value;
        b.setAttribute('role', 'radio');
        b.addEventListener('click', () => ctx.state.set('method', c.value));
        b.addEventListener('keydown', event => {
          const n = spec.choices.length;
          const next = { ArrowRight: 1, ArrowDown: 1, ArrowLeft: -1, ArrowUp: -1 }[event.key];
          let j = null;
          if (next) j = (index + next + n) % n; else if (event.key === 'Home') j = 0; else if (event.key === 'End') j = n - 1;
          if (j === null) return;
          event.preventDefault();
          if (buttons[j].focus) buttons[j].focus();
          ctx.state.set('method', spec.choices[j].value);
        });
        return b;
      });
      knobs.method = { holder, buttons, refresh() {
        const m = ctx.state.get('method');
        buttons.forEach(b => { const on = b.dataset.value === m; b.setAttribute('aria-checked', String(on)); b.tabIndex = on ? 0 : -1; });
      } };
    }
    // a slider of the SDK, with a note shown when the method fixes or ignores it
    function slider(id) {
      const input = ctx.controls.slider(controls, param(id));
      const holder = input.parentNode;
      let note = null;
      if (KNOB_NOTES[id] && holder) {
        note = make('small', holder, 'knob-note');
        Object.assign(note.style, { display: 'block', fontSize: '12px', lineHeight: '1.4', marginTop: '2px' });
        note.innerHTML = ctx.tex ? KNOB_NOTES[id].replace(/\$([^$]+)\$/g, (_, t) => ctx.tex(t)) : KNOB_NOTES[id];
      }
      knobs[id] = { input, holder, note };
      return knobs[id];
    }
    slider('coupling');
    // the exact entry for the coupling
    {
      const k = knobs.coupling, box = make('input', k.holder, 'exact-entry');
      box.type = 'number'; box.min = '0'; box.max = '0.1'; box.step = '0.001';
      box.id = `${ctx.id}-coupling-exact`;
      box.setAttribute('aria-label', 'Intracavity coupling q, exact value');
      Object.assign(box.style, { width: '100%', marginTop: '4px', fontSize: '12px' });
      const onChange = () => { const v = Number(box.value); if (box.value !== '' && Number.isFinite(v)) ctx.state.set('coupling', v); };
      box.addEventListener('change', onChange);
      k.exact = box;
    }
    slider('detuning');
    // the cavity linewidth on a logarithmic travel over its 0.1 grid
    {
      const spec = param('linewidth'), N = 1000, [lo, hi] = spec.range, step = spec.step;
      const snap = v => Math.min(hi, Math.max(lo, Math.round(v / step) * step));
      const clean = v => Number(snap(v).toFixed(1));
      const valueAt = p => clean(lo * (hi / lo) ** (p / N));
      const positionOf = v => Math.round(N * Math.log(v / lo) / Math.log(hi / lo));
      const holder = make('label', controls, 'lab-control');
      const label = make('span', holder, 'control-label');
      label.innerHTML = (ctx.tex ? ctx.tex(spec.symbol) : spec.symbol) + ' ' + esc(spec.label);
      if (spec.meaning) holder.title = plainTex(spec.meaning);
      const input = make('input', holder);
      input.type = 'range'; input.min = '0'; input.max = String(N); input.step = '1';
      input.id = `${ctx.id}-linewidth`;
      const output = make('output', holder);
      output.htmlFor = input.id;
      input.addEventListener('input', () => ctx.state.set('linewidth', valueAt(Number(input.value))));
      input.addEventListener('keydown', event => {
        const d = { ArrowRight: 1, ArrowUp: 1, ArrowLeft: -1, ArrowDown: -1 }[event.key];
        if (!d) return;
        event.preventDefault();
        ctx.state.set('linewidth', clean(ctx.state.get('linewidth') + d * step));
      });
      knobs.linewidth = { input, holder, output, valueAt, positionOf, refresh() {
        const v = ctx.state.get('linewidth');
        input.value = String(positionOf(v));
        input.setAttribute('aria-valuetext', String(v));
        output.textContent = String(Number(v.toPrecision(4)));
      } };
    }
    slider('feedback');
    slider('efficiency');
    slider('bath');
    // presets and Defaults
    const bar = make('div', controls, 'presets');
    const presetButtons = (card.presets || []).map(p => {
      const b = ctx.controls.button(bar, { label: p.label, onClick: () => ctx.state.applyPreset(p.id) });
      b.title = plainTex(p.shows || '');
      if (b.dataset) b.dataset.preset = p.id;
      return b;
    });
    const defaultsButton = ctx.controls.button(bar, { label: 'Defaults', onClick: () => ctx.state.reset() });
    defaultsButton.title = 'Optical cooling on the resolved red sideband; both methods return to their reference settings.';

    function refreshControls() {
      const m = ctx.state.get('method');
      knobs.method.refresh();
      knobs.linewidth.refresh();
      const fixD = m === 'feedback', fixV = m === 'autonomous';
      knobs.detuning.input.disabled = fixD;
      knobs.feedback.input.disabled = fixV;
      if (knobs.detuning.note) {
        const t = DETUNING_NOTES[m];
        if (knobs.detuning.note.dataset.text !== t) {
          knobs.detuning.note.dataset.text = t;
          knobs.detuning.note.innerHTML = ctx.tex ? t.replace(/\$([^$]+)\$/g, (_, x) => ctx.tex(x)) : t;
        }
        knobs.detuning.note.hidden = false;
      }
      if (knobs.feedback.note) knobs.feedback.note.hidden = !fixV;
      if (knobs.efficiency.note) knobs.efficiency.note.hidden = m !== 'autonomous';
      const q = ctx.state.get('coupling');
      if (knobs.coupling.exact && doc.activeElement !== knobs.coupling.exact) knobs.coupling.exact.value = String(q);
    }

    // ---- the plots column ----
    const plotsEl = layout.plots;
    const sentence = make('p', plotsEl, 'lab-mode-sentence');
    Object.assign(sentence.style, { margin: '4px 6px 10px', fontSize: '14px', lineHeight: '1.6' });
    const drawing = make('figure', plotsEl, 'lab-schematic');
    Object.assign(drawing.style, { margin: '8px 0 12px', overflow: 'hidden' });
    const drawingTitle = make('figcaption', drawing, 'plot-title');
    drawingTitle.textContent = titleOf('drawing', 'The active cooling path');
    const drawingBody = make('div', drawing);
    let drawingShown = null;
    const stripBox = make('div', plotsEl, 'lab-equation-strips');
    Object.assign(stripBox.style, { margin: '4px 0 8px' });
    const stripCaption = make('p', stripBox, 'lab-strip-caption');
    Object.assign(stripCaption.style, { margin: '0 6px', fontSize: '12px', color: 'var(--muted)' });
    const stripEls = {}, stripShown = {}, stripCues = {};
    for (const id of ['model', 'optimum', 'spring']) {
      const el = make('div', stripBox, 'lab-strip');
      el.dataset.strip = id;
      Object.assign(el.style, { overflowX: 'auto', overflowY: 'hidden', fontSize: '0.9em', padding: '2px 6px' });
      el.tabIndex = 0;
      if (el.setAttribute) el.setAttribute('aria-label', 'Evaluated equations at the current values');
      const cue = make('div', stripBox, 'lab-strip-cue');
      cue.textContent = 'Scroll →';
      Object.assign(cue.style, { fontSize: '12px', color: 'var(--teal)', textAlign: 'right', margin: '0 6px 6px', lineHeight: '1.5' });
      cue.hidden = true;
      cue.dataset.strip = id;
      if (el.addEventListener) el.addEventListener('scroll', () => updateCue(id));
      stripEls[id] = el; stripShown[id] = null; stripCues[id] = cue;
    }
    // A strip that still overflows shows the cue and a shadow on the side that hides content
    function updateCue(id) {
      const el = stripEls[id], cue = stripCues[id];
      const sw = Number(el.scrollWidth) || 0, cw = Number(el.clientWidth) || 0;
      const over = !el.hidden && sw > cw + 1;
      cue.hidden = !over;
      const atEnd = over && (Number(el.scrollLeft) || 0) + cw >= sw - 1;
      el.style.boxShadow = !over ? '' : atEnd ? 'inset 16px 0 12px -16px var(--muted)' : 'inset -16px 0 12px -16px var(--muted)';
    }
    const updateCues = () => { for (const id of Object.keys(stripEls)) updateCue(id); };
    const resizeWatch = typeof ResizeObserver === 'function' ? new ResizeObserver(updateCues) : null;
    if (resizeWatch) resizeWatch.observe(stripBox);
    const plotWraps = {}, plots = {}, plotOpts = {};
    const OPTS = {
      'plot-energy': { x: { label: 'feedback damping v = Γ_fb/ωₘ', domain: [-0.0004, 0.0204] }, y: { label: 'energy in quanta, n + 1/2', domain: [0, 1] } },
      'plot-filter': { x: { label: 'scattered-photon offset z = (ω − ω_L)/ωₘ', domain: [-1.5, 1.5] }, y: { label: 'rate q²𝓛(z), units of ωₘ', domain: [0, 1] } },
      'plot-rates': { x: { label: 'effective detuning d = Δ_eff/ωₘ', domain: [-3.15, 3.15] }, y: { label: 'rate or shift, units of ωₘ', domain: [-1, 1] } },
      'plot-occupation': { x: { label: 'effective detuning d = Δ_eff/ωₘ', domain: [-3.15, 3.15] }, y: { label: 'occupation, log₁₀ n', domain: [-3, 2] } }
    };
    const FALLBACK_TITLES = { 'plot-energy': 'Energy against feedback damping', 'plot-filter': 'Cavity filter and the two sidebands',
      'plot-rates': 'Rates and spring against detuning', 'plot-occupation': 'Occupation against detuning' };
    for (const id of PLOT_IDS) {
      const wrap = make('div', plotsEl, 'lab-plot-wrap');
      wrap.dataset.output = id;
      plotWraps[id] = wrap;
      plotOpts[id] = Object.assign({ title: titleOf(id, FALLBACK_TITLES[id]), legend: true }, OPTS[id]);
      plots[id] = ctx.plot(wrap, plotOpts[id]);
    }

    // ---- drawing everything ----
    let destroyed = false, lastResult = null;
    function drawEnergy(r) {
      const o = plotOpts['plot-energy'], st = r.state, u = r.used, S = [];
      if (r.energy) {
        const E = r.energy, top = E.top;
        o.y.domain = [0, top];
        S.push(series('total', zip(E.v, E.total)), series('bath', zip(E.v, E.bath)), series('radiation', zip(E.v, E.radiation)),
          series('error', zip(E.v, E.error)), series('half', [[0, 0.5], [0.02, 0.5]]));
        const opt = st.optimum;
        S.push(series(opt.inside ? 'optimum' : 'constrained', [[opt.vMin, 0], [opt.vMin, top]]));
        if (st.admitted) {
          const Ev = st.parts.total;
          if (Ev <= top) S.push(series('current', [[u.v, Ev]], 'scatter'));
          else S.push(series('above', [[u.v, 0.8 * top, u.v, 0.98 * top]], 'arrows'));
        }
      } else {
        const Ev = st.branch === 'bath-only' ? st.parts.total : null;
        const top = Ev ? Math.max(1.5, 1.2 * Ev) : 1.5;
        o.y.domain = [0, top];
        S.push(series('half', [[0, 0.5], [0.02, 0.5]]));
        if (Ev) S.push(series('current', [[0, Ev]], 'scatter'));
      }
      plots['plot-energy'].update(S);
    }
    function drawAutonomous(r) {
      const u = r.used, st = r.state, F = r.filter, D = r.scan;
      // the filter
      const fo = plotOpts['plot-filter'], top = F.peak > 0 ? 1.15 * F.peak : 1;
      fo.x.domain = [F.range[0], F.range[1]];
      fo.y.domain = [0, top];
      plots['plot-filter'].update([
        series('filter', zip(F.z, F.y)),
        series('stemMinus', [[1, 0], [1, st.aMinus]]),
        series('stemPlus', [[-1, 0], [-1, st.aPlus]]),
        series('laser', [[0, 0], [0, top]]),
        series('center', [[u.d, 0], [u.d, top]])
      ]);
      // rates and spring
      const ro = plotOpts['plot-rates'], oo = plotOpts['plot-occupation'];
      const xPad = 0.025 * (D.range[1] - D.range[0]);
      ro.x.domain = [D.range[0] - xPad, D.range[1] + xPad];
      oo.x.domain = [D.range[0] - xPad, D.range[1] + xPad];
      let lo = 0, hi = 0;
      for (const arr of [D.aMinus, D.aPlus, D.damping, D.spring]) for (const y of arr) if (Number.isFinite(y)) { lo = Math.min(lo, y); hi = Math.max(hi, y); }
      if (hi - lo <= 0) { lo = -1e-3; hi = 1e-3; }
      const pad = 0.08 * (hi - lo);
      ro.y.domain = [lo - pad, hi + pad];
      const S = [
        series('damping', zip(D.d, D.damping)), series('aMinus', zip(D.d, D.aMinus)), series('aPlus', zip(D.d, D.aPlus)),
        series('spring', zip(D.d, D.spring)), series('dnow', [[u.d, lo - pad], [u.d, hi + pad]])
      ];
      if (D.unstable.length) S.push(series('unstable', bars(D.unstable, 0)));
      plots['plot-rates'].update(S);
      // occupation
      const O = D.occ;
      oo.y.domain = [O.logBottom, O.logTop];
      const T = [
        series('occupation', zip(O.d, O.n, log10)), series('bathPart', zip(O.d, O.bath, log10)), series('opticalPart', zip(O.d, O.optical, log10)),
        series('dnow', [[u.d, O.logBottom], [u.d, O.logTop]])
      ];
      if (D.floor.dStar <= D.range[1]) T.push(series('dstar', [[D.floor.dStar, O.logBottom], [D.floor.dStar, O.logTop]]));
      if (D.unstable.length) T.push(series('unstable', bars(D.unstable, O.logBottom)));
      if (st.admitted) {
        const y = log10(st.occupation);
        if (y <= O.logTop && y >= O.logBottom) T.push(series('current', [[u.d, y]], 'scatter'));
        else if (y > O.logTop) T.push(series('above', [[u.d, O.logTop - 0.2 * (O.logTop - O.logBottom), u.d, O.logTop - 0.02 * (O.logTop - O.logBottom)]], 'arrows'));
      }
      plots['plot-occupation'].update(T);
    }
    function labelReadouts(items) {
      const group = layout.readouts && typeof layout.readouts.querySelector === 'function' ? layout.readouts.querySelector(':scope > .readout-items') : null;
      if (group) [...group.children].forEach((node, i) => { if (items[i]) node.dataset.readout = items[i].id; });
    }
    function draw() {
      if (destroyed) return;
      const r = model.compute(ctx.state.all());
      lastResult = r;
      const m = r.used.method, st = r.state;
      refreshControls();
      // the sentence: method, validity
      const status = st.admitted ? (st.branch === 'bath-only' ? ' No light: the bath alone sets the occupation.' : ' This setting is admitted.')
        : ` This setting is withheld: ${st.fails[0].text}.`;
      const sentenceText = `${METHOD_TEXT[m]} ${DOMAIN_TEXT[m]}${status}`;
      if (sentence.dataset.text !== sentenceText) {
        sentence.dataset.text = sentenceText;
        sentence.innerHTML = ctx.tex ? sentenceHTML(sentenceText) : esc(sentenceText);
      }
      sentence.dataset.method = m;
      sentence.dataset.admitted = String(st.admitted);
      // the drawing
      const markup = drawingMarkup(r, drawingTitle.textContent);
      if (markup !== drawingShown) { drawingBody.innerHTML = markup; drawingShown = markup; }
      // the strips
      const list = strips(r), shownIds = new Set(list.map(s => s.id));
      stripCaption.textContent = 'With the current values: rates in units of ωₘ, occupations and energies in quanta.';
      for (const id of Object.keys(stripEls)) {
        const el = stripEls[id], s = list.find(x => x.id === id);
        el.hidden = !shownIds.has(id);
        if (s && s.tex !== stripShown[id]) { el.innerHTML = ctx.tex ? ctx.tex(s.tex, { display: true }) : esc(s.tex); el.dataset.tex = s.tex; stripShown[id] = s.tex; }
      }
      updateCues();
      // the plots of this method
      for (const id of PLOT_IDS) plotWraps[id].hidden = !MODE_PLOTS[m].includes(id);
      if (m === 'feedback') drawEnergy(r); else drawAutonomous(r);
      const items = readoutItems(r);
      ctx.readouts(layout.readouts, items.map(({ label, value }) => ({ label, value })));
      labelReadouts(items);
      // notes and warnings
      const unresolved = m === 'feedback' ? (r.energy ? r.energy.unresolved : 0) : r.filter.unresolved + r.scan.unresolved;
      const notes = [];
      if (m === 'autonomous') {
        notes.push('The occupation plot has a logarithmic axis: a tick $m$ means $n=10^m$. Gaps mark detunings where the occupation is withheld.');
        if (!r.scan.occ.n.some(Number.isFinite)) notes.push('No detuning is admitted at this coupling and linewidth, so no occupation is drawn.');
      } else if (r.energy) notes.push('Each energy contribution is drawn separately; the occupation is the total minus the half quantum.');
      if (unresolved) notes.push(`${unresolved} plotted segment${unresolved === 1 ? '' : 's'} could not be resolved to the drawing tolerance and ${unresolved === 1 ? 'is' : 'are'} left as gaps.`);
      ctx.notes(layout.notes, notes.join(' '));
      ctx.warn(layout.notes, st.admitted ? null : `Withheld: ${st.fails.map(f => f.text).join('; ')}.`);
    }

    const raf = typeof requestAnimationFrame === 'function' ? requestAnimationFrame : null;
    const caf = typeof cancelAnimationFrame === 'function' ? cancelAnimationFrame : null;
    let pending = 0;
    function schedule() {
      if (switching) return;
      if (!raf) { draw(); return; }
      if (pending) return;
      pending = raf(() => { pending = 0; draw(); });
    }
    const offDraw = ctx.state.onChange(schedule);
    draw();
    return {
      destroy() {
        destroyed = true;
        offMemory(); offDraw();
        if (resizeWatch) resizeWatch.disconnect();
        if (pending && caf) caf(pending);
        if (ctx.state.applyPreset === applyPreset) ctx.state.applyPreset = baseApply;
        if (ctx.state.reset === reset) ctx.state.reset = baseReset;
        for (const id of PLOT_IDS) if (plots[id] && plots[id].destroy) plots[id].destroy();
      },
      // For the checks
      get last() { return lastResult; }, get memory() { return memory; }, knobs, presetButtons, defaultsButton, plots, plotOpts, plotWraps,
      stripEls, sentence, drawingBody, readoutItems, strips, drawingMarkup, sig, inp, fine, LEGEND, STYLE, METHOD_TEXT, KNOB_NOTES,
      DETUNING_NOTES, DW, DH, FONT, SUBF, plainNum, plainFine, plainTex, stripCues, updateCues, sentenceHTML,
      flushDraw: draw
    };
  });
})();

}).call(window);
