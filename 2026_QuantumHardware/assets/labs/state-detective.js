/* state-detective: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['state-detective'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  /* State detective: the physics of the Module 1 polarization lab. Pure functions; the only randomness is a seeded
     generator whose seed the caller passes.
     Basis |H> = (1, 0), |V> = (0, 1); linear |theta> = cos(theta)|H> + sin(theta)|V>, angles in degrees from H toward V;
     |+i> = (|H> + i|V>)/sqrt2 and |-i> = (|H> - i|V>)/sqrt2.
     Coordinates: u = rho_HH - rho_VV, v = 2 Re rho_HV, w = 2 Im rho_VH, so rho = (1/2)[[1 + u, v - i w], [v + i w, 1 - u]]
     and |+i> sits at (u, v, w) = (0, 0, 1).
     The rail: source -> slot 1 -> slot 2 -> slot 3 -> polarizing beam splitter (the cube) -> D1 (transmitted, |theta>)
     and D2 (reflected, |theta + 90>). Each slot holds nothing, a quarter-wave plate, a half-wave plate or an absorptive
     linear polarizer. The beam meets slot 1 first, so the combined Jones matrix is J = J3 J2 J1. */
  const d2r = Math.PI / 180;
  const TOL = 1e-9;

  // Complex numbers as [re, im]; 2x2 matrices as [[a, b], [c, d]] of complex numbers.
  const C = (re, im = 0) => [re, im];
  const add = (x, y) => [x[0] + y[0], x[1] + y[1]];
  const sub = (x, y) => [x[0] - y[0], x[1] - y[1]];
  const mul = (x, y) => [x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0]];
  const conj = (x) => [x[0], -x[1]];
  const scale = (x, s) => [x[0] * s, x[1] * s];
  const abs2 = (x) => x[0] * x[0] + x[1] * x[1];
  const expi = (deg) => [Math.cos(deg * d2r), Math.sin(deg * d2r)];

  function mmul(A, B) {
    const R = [[C(0), C(0)], [C(0), C(0)]];
    for (let i = 0; i < 2; i++) for (let j = 0; j < 2; j++) {
      let s = C(0);
      for (let k = 0; k < 2; k++) s = add(s, mul(A[i][k], B[k][j]));
      R[i][j] = s;
    }
    return R;
  }
  const dagger = (A) => [[conj(A[0][0]), conj(A[1][0])], [conj(A[0][1]), conj(A[1][1])]];
  const madd = (A, B) => A.map((row, i) => row.map((x, j) => add(x, B[i][j])));
  const msub = (A, B) => A.map((row, i) => row.map((x, j) => sub(x, B[i][j])));
  const mscale = (A, s) => A.map((row) => row.map((x) => scale(x, s)));
  const trace = (A) => add(A[0][0], A[1][1]);
  const identity = [[C(1), C(0)], [C(0), C(1)]];
  const zero = [[C(0), C(0)], [C(0), C(0)]];
  const mapply = (A, v) => [add(mul(A[0][0], v[0]), mul(A[0][1], v[1])), add(mul(A[1][0], v[0]), mul(A[1][1], v[1]))];
  const sandwich = (J, rho) => mmul(mmul(J, rho), dagger(J));
  const mclose = (A, B, tol = 1e-9) => A.every((row, i) => row.every((x, j) =>
    Math.abs(x[0] - B[i][j][0]) < tol && Math.abs(x[1] - B[i][j][1]) < tol));

  // Jones vectors. normalize() also fixes the global phase so that the first nonzero component is real and positive.
  function normalize(v) {
    const n = Math.sqrt(abs2(v[0]) + abs2(v[1]));
    if (n < 1e-15) return [C(1), C(0)];
    let a = scale(v[0], 1 / n), b = scale(v[1], 1 / n);
    const ref = abs2(a) > 1e-12 ? a : b;
    const m = Math.sqrt(abs2(ref));
    const ph = scale(conj(ref), 1 / m); // multiply by e^{-i arg(ref)}
    a = mul(a, ph); b = mul(b, ph);
    if (Math.abs(a[1]) < 1e-15) a[1] = 0;
    return [a, b];
  }
  const outer = (v) => [[mul(v[0], conj(v[0])), mul(v[0], conj(v[1]))], [mul(v[1], conj(v[0])), mul(v[1], conj(v[1]))]];
  const pure = (v) => outer(normalize(v));
  const linearKet = (deg) => [C(Math.cos(deg * d2r)), C(Math.sin(deg * d2r))];
  const linear = (deg) => outer(linearKet(deg)); // |deg><deg|, also an absorptive polarizer's Jones matrix
  const H = linear(0), V = linear(90), P = linear(45), M = linear(135);
  const RI = pure([C(1), C(0, 1)]);  // |+i>
  const LI = pure([C(1), C(0, -1)]); // |-i>
  const mix = (terms) => terms.reduce((acc, [p, rho]) => madd(acc, mscale(rho, p)), zero);

  // Rotation R(a) = [[cos a, -sin a], [sin a, cos a]], a in degrees.
  function rot(deg) {
    const c = Math.cos(deg * d2r), s = Math.sin(deg * d2r);
    return [[C(c), C(-s)], [C(s), C(c)]];
  }
  // Wave plate, fast axis at a: J(a) = R(a) diag(1, e^{i delta}) R(-a); quarter-wave delta = 90 deg, half-wave 180 deg.
  function plate(deg, deltaDeg) {
    const D = [[C(1), C(0)], [C(0), expi(deltaDeg)]];
    return mmul(mmul(rot(deg), D), rot(-deg));
  }
  const polarizer = (deg) => linear(deg);

  /* Density-matrix coordinates and purity. A matrix of trace t is described after division by t. */
  function describe(rho) {
    const tr = rho[0][0][0] + rho[1][1][0];
    const s = tr > 1e-15 ? 1 / tr : 0;
    const u = (rho[0][0][0] - rho[1][1][0]) * s;
    const v = 2 * rho[0][1][0] * s;
    const w = -2 * rho[0][1][1] * s; // = 2 Im rho_VH
    const r = Math.sqrt(u * u + v * v + w * w);
    const purity = 0.5 * (1 + u * u + v * v + w * w);
    return { u, v, w, r, purity, trace: tr, rhoHH: rho[0][0][0] * s, rhoVV: rho[1][1][0] * s, rhoHV: scale(rho[0][1], s) };
  }
  const fromUVW = (u, v, w) => [[C((1 + u) / 2), C(v / 2, -w / 2)], [C(v / 2, w / 2), C((1 - u) / 2)]];
  function sameState(a, b) {
    const x = describe(a), y = describe(b);
    return Math.abs(x.u - y.u) < TOL && Math.abs(x.v - y.v) < TOL && Math.abs(x.w - y.w) < TOL;
  }
  function uvwOfKet(k) {
    const n = abs2(k[0]) + abs2(k[1]);
    const ab = mul(k[0], conj(k[1])); // a b*
    return { u: (abs2(k[0]) - abs2(k[1])) / n, v: 2 * ab[0] / n, w: -2 * ab[1] / n };
  }
  // The pure state at the unit vector (u, v, w): cos(beta)|H> + e^{i gamma} sin(beta)|V> with cos 2beta = u.
  function ketOfUVW(u, v, w) {
    const r = Math.sqrt(u * u + v * v + w * w) || 1;
    const beta = 0.5 * Math.acos(Math.max(-1, Math.min(1, u / r)));
    const gamma = Math.atan2(w, v);
    return normalize([C(Math.cos(beta)), scale([Math.cos(gamma), Math.sin(gamma)], Math.sin(beta))]);
  }

  // The name of a Jones vector when it is a named state or a linear polarization; null otherwise.
  function nameKet(k) {
    const [a, b] = normalize(k);
    const near = (x, y) => Math.abs(x - y) < 5e-4;
    if (near(abs2(b), 0)) return { id: 'H', text: '|H⟩', tex: '|H\\rangle' };
    if (near(abs2(a), 0)) return { id: 'V', text: '|V⟩', tex: '|V\\rangle' };
    if (near(b[1], 0)) {
      let deg = Math.atan2(b[0], a[0]) / d2r;
      deg = ((deg % 180) + 180) % 180;
      const r1 = Math.round(deg * 10) / 10;
      if (near(r1, 45)) return { id: 'P', text: '|+⟩', tex: '|{+}\\rangle', deg: 45 };
      if (near(r1, 135)) return { id: 'M', text: '|−⟩', tex: '|{-}\\rangle', deg: 135 };
      const s = r1.toFixed(1).replace(/\.0$/, '');
      return { id: 'lin', text: '|' + s + '°⟩', tex: '|' + s + '^\\circ\\rangle', deg: r1 };
    }
    if (near(a[0], Math.SQRT1_2) && near(b[0], 0) && near(Math.abs(b[1]), Math.SQRT1_2)) {
      return b[1] > 0 ? { id: 'RI', text: '|+i⟩', tex: '|{+i}\\rangle' } : { id: 'LI', text: '|−i⟩', tex: '|{-i}\\rangle' };
    }
    return null;
  }

  /* Elements and imperfections. */
  const ELEMENTS = {
    qwp: { id: 'qwp', name: 'Quarter-wave plate', short: 'λ/4', delta: 90 },
    hwp: { id: 'hwp', name: 'Half-wave plate', short: 'λ/2', delta: 180 },
    pol: { id: 'pol', name: 'Polarizer', short: 'Pol' },
  };
  // eta: detector efficiency (both detectors); eps: fraction of the wrong polarization that leaks into each cube port;
  // dark: mean dark counts per detector per 1000 photons sent; dRet: retardance error of every wave plate, in degrees.
  const IDEAL = Object.freeze({ eta: 1, eps: 0, dark: 0, dRet: 0 });
  const normImp = (imp) => Object.assign({}, IDEAL, imp || {});
  const isIdeal = (imp) => { const i = normImp(imp); return i.eta === 1 && i.eps === 0 && i.dark === 0 && i.dRet === 0; };

  // An apparatus {slots: [el|null, el|null, el|null], theta}; el = {type, angle}.
  function normApp(app) {
    const slots = [0, 1, 2].map((i) => {
      const s = app && Array.isArray(app.slots) ? app.slots[i] : null;
      return s && ELEMENTS[s.type] ? { type: s.type, angle: Number(s.angle) || 0 } : null;
    });
    return { slots, theta: Number(app && app.theta) || 0 };
  }

  // The lab card's parameters to an apparatus and an imperfection set.
  function appFromState(s) {
    const slot = (k) => {
      const type = s['s' + k];
      return ELEMENTS[type] ? { type, angle: Number(s['a' + k]) || 0 } : null;
    };
    return { slots: [slot(1), slot(2), slot(3)], theta: Number(s.theta) || 0 };
  }
  function impFromState(s) {
    if (!s.imp) return Object.assign({}, IDEAL);
    return { eta: Number(s.eta), eps: Number(s.eps), dark: Number(s.dark), dRet: Number(s.dret) };
  }

  function elementMatrix(el, imp) {
    if (!el) return identity;
    const i = normImp(imp);
    if (el.type === 'qwp') return plate(el.angle, 90 + i.dRet);
    if (el.type === 'hwp') return plate(el.angle, 180 + i.dRet);
    if (el.type === 'pol') return polarizer(el.angle);
    return identity;
  }
  function apparatusMatrix(app, imp) {
    const a = normApp(app);
    let J = identity;
    for (const el of a.slots) if (el) J = mmul(elementMatrix(el, imp), J);
    return J;
  }
  const portProjectors = (theta) => [linear(theta), linear(theta + 90)];

  // rho after the source and after every mounted element (unnormalized: its trace is the surviving fraction), then
  // the two cube outputs.
  function stages(rho, app, imp) {
    const a = normApp(app);
    const out = [{ slot: -1, el: null, rho, tr: trace(rho)[0] }];
    let r = rho;
    a.slots.forEach((el, k) => {
      if (!el) return;
      r = sandwich(elementMatrix(el, imp), r);
      out.push({ slot: k, el, rho: r, tr: trace(r)[0] });
    });
    const [P1, P2] = portProjectors(a.theta);
    out.push({ slot: 'D1', el: null, rho: sandwich(P1, r), tr: trace(mmul(P1, r))[0] });
    out.push({ slot: 'D2', el: null, rho: sandwich(P2, r), tr: trace(mmul(P2, r))[0] });
    return out;
  }

  /* Probabilities for one photon. p = Tr[P_theta J rho J^dag], q = Tr[P_theta_perp J rho J^dag]; t = p + q reaches the
     cube. A leaky cube sends (1 - eps) p + eps q to port 1; with detector efficiency eta, D1 clicks with
     p1 = eta [(1 - eps) p + eps q] and D2 with p2 = eta [(1 - eps) q + eps p]. Without a polarizer q = 1 - p.
     Dark counts add, whatever the source, a Poisson number with mean n * dark / 1000 to each detector. */
  function probabilities(rho, app, imp) {
    const a = normApp(app), i = normImp(imp);
    const J = apparatusMatrix(a, i);
    const out = sandwich(J, rho);
    const [P1, P2] = portProjectors(a.theta);
    const clamp01 = (x) => Math.min(1, Math.max(0, x));
    const p = clamp01(trace(mmul(P1, out))[0]);
    const q = clamp01(trace(mmul(P2, out))[0]);
    const t = clamp01(trace(out)[0]);
    const a1 = (1 - i.eps) * p + i.eps * q, a2 = (1 - i.eps) * q + i.eps * p;
    const p1 = i.eta * a1, p2 = i.eta * a2;
    return { p, q, t, a1, a2, p1, p2, absorbed: 1 - t, missed: (1 - i.eta) * t, loss: Math.max(0, 1 - p1 - p2), darkPerPhoton: i.dark / 1000 };
  }
  const probD1 = (rho, app, imp) => probabilities(rho, app, imp).p1;
  const probD2 = (rho, app, imp) => probabilities(rho, app, imp).p2;

  /* The measurement operators pulled back to the source: E_D1 = J^dag P_theta J and E_D2 = J^dag P_theta_perp J, so
     that p = Tr[E_D1 rho]. With imperfections, E~_D1 = eta [(1 - eps) E_D1 + eps E_D2] and likewise for D2. */
  function operators(app, imp) {
    const a = normApp(app), i = normImp(imp);
    const J = apparatusMatrix(a, i);
    const [P1, P2] = portProjectors(a.theta);
    const Jd = dagger(J);
    const E1 = mmul(mmul(Jd, P1), J), E2 = mmul(mmul(Jd, P2), J);
    const sum = madd(E1, E2);
    const E1eff = mscale(madd(mscale(E1, 1 - i.eps), mscale(E2, i.eps)), i.eta);
    const E2eff = mscale(madd(mscale(E2, 1 - i.eps), mscale(E1, i.eps)), i.eta);
    return { J, P1, P2, E1, E2, sum, E1eff, E2eff, complete: mclose(sum, identity, 1e-9), completeEff: mclose(madd(E1eff, E2eff), identity, 1e-9) };
  }

  // Eigen-decomposition of a 2x2 Hermitian matrix; vectors normalized with the global phase fixed.
  function eigHermitian(Mx) {
    const a = Mx[0][0][0], d = Mx[1][1][0], b = Mx[0][1];
    const m = (a + d) / 2, r = Math.sqrt(((a - d) / 2) ** 2 + abs2(b));
    const lmax = m + r, lmin = m - r;
    let vmax;
    if (Math.sqrt(abs2(b)) < 1e-12) vmax = a >= d ? [C(1), C(0)] : [C(0), C(1)];
    else vmax = [b, C(lmax - a)];
    vmax = normalize(vmax);
    const vmin = normalize([scale(conj(vmax[1]), -1), conj(vmax[0])]);
    return { lmax, lmin, vmax, vmin };
  }

  /* The question an operator E asks: the state chi that clicks most often, its click probability lmax, and lmin for
     the orthogonal state. kind: 'projector' (chi always clicks, chi-perp never), 'scaled' (only chi can click, with
     probability lmax < 1), 'blurred' (both can click), 'never'. With E = (1/2)(e0 + e1 Z + e2 X + e3 Y) in the
     coordinates of rho, Tr[E rho] = (1/2)(e0 + e1 u + e2 v + e3 w). */
  function question(E) {
    const e = eigHermitian(E);
    const r = uvwOfKet(e.vmax);
    let kind = 'blurred';
    if (e.lmax < 1e-9) kind = 'never';
    else if (Math.abs(e.lmin) < 1e-9 && Math.abs(e.lmax - 1) < 1e-9) kind = 'projector';
    else if (Math.abs(e.lmin) < 1e-9) kind = 'scaled';
    const e0 = E[0][0][0] + E[1][1][0], e1 = E[0][0][0] - E[1][1][0], e2 = 2 * E[0][1][0], e3 = -2 * E[0][1][1];
    return { chi: e.vmax, chiPerp: e.vmin, lmax: e.lmax, lmin: e.lmin, uvw: r, kind, name: nameKet(e.vmax), coeffs: { e0, e1, e2, e3 } };
  }

  /* The candidate sources. level: the first level whose list contains it. Labels are plain text for selects; tex and
     prep (with inline TeX) are for the page. */
  const S = Math.SQRT1_2;
  const CANDIDATES = Object.freeze([
    { id: 'H', label: '|H⟩', tex: '|H\\rangle', prep: 'horizontal, pure', rho: H, level: 1 },
    { id: 'V', label: '|V⟩', tex: '|V\\rangle', prep: 'vertical, pure', rho: V, level: 1 },
    { id: 'P', label: '|+⟩', tex: '|{+}\\rangle', prep: 'linear at $45^\\circ$, pure', rho: P, level: 1 },
    { id: 'M', label: '|−⟩', tex: '|{-}\\rangle', prep: 'linear at $135^\\circ$, pure', rho: M, level: 1 },
    { id: 'L30', label: '|30°⟩', tex: '|30^\\circ\\rangle', prep: 'linear at $30^\\circ$, pure', rho: linear(30), level: 1 },
    { id: 'UHV', label: 'H or V, 50:50', tex: '\\tfrac12|H\\rangle\\langle H|+\\tfrac12|V\\rangle\\langle V|', prep: 'mixture $\\tfrac12|H\\rangle\\langle H|+\\tfrac12|V\\rangle\\langle V|$', rho: mix([[0.5, H], [0.5, V]]), level: 1 },
    { id: 'UPM', label: '+ or −, 50:50', tex: '\\tfrac12|{+}\\rangle\\langle{+}|+\\tfrac12|{-}\\rangle\\langle{-}|', prep: 'mixture $\\tfrac12|{+}\\rangle\\langle{+}|+\\tfrac12|{-}\\rangle\\langle{-}|$', rho: mix([[0.5, P], [0.5, M]]), level: 1 },
    { id: 'RI', label: '|+i⟩', tex: '|{+i}\\rangle', prep: 'circular $(|H\\rangle+i|V\\rangle)/\\sqrt2$, pure', rho: RI, level: 2 },
    { id: 'LI', label: '|−i⟩', tex: '|{-i}\\rangle', prep: 'circular $(|H\\rangle-i|V\\rangle)/\\sqrt2$, pure', rho: LI, level: 2 },
    { id: 'ELL', label: '|e⟩', tex: '|e\\rangle', prep: 'elliptical $(|H\\rangle+e^{i\\pi/4}|V\\rangle)/\\sqrt2$, pure', rho: pure([C(1), C(S, S)]), level: 2 },
    { id: 'H90', label: 'H or V, 90:10', tex: '0.9|H\\rangle\\langle H|+0.1|V\\rangle\\langle V|', prep: 'mixture $0.9|H\\rangle\\langle H|+0.1|V\\rangle\\langle V|$', rho: mix([[0.9, H], [0.1, V]]), level: 3 },
    { id: 'H90C', label: '√0.9 |H⟩ + √0.1 |V⟩', tex: '\\sqrt{0.9}\\,|H\\rangle+\\sqrt{0.1}\\,|V\\rangle', prep: 'linear at $18.43^\\circ$, pure; the populations of H or V, 90:10', rho: pure([C(Math.sqrt(0.9)), C(Math.sqrt(0.1))]), level: 3 },
    { id: 'HP', label: 'H or +, 50:50', tex: '\\tfrac12|H\\rangle\\langle H|+\\tfrac12|{+}\\rangle\\langle{+}|', prep: 'mixture $\\tfrac12|H\\rangle\\langle H|+\\tfrac12|{+}\\rangle\\langle{+}|$', rho: mix([[0.5, H], [0.5, P]]), level: 3 },
    { id: 'HRI', label: 'H or +i, 50:50', tex: '\\tfrac12|H\\rangle\\langle H|+\\tfrac12|{+i}\\rangle\\langle{+i}|', prep: 'mixture $\\tfrac12|H\\rangle\\langle H|+\\tfrac12|{+i}\\rangle\\langle{+i}|$', rho: mix([[0.5, H], [0.5, RI]]), level: 3 },
    { id: 'C75', label: '+i or −i, 75:25', tex: '\\tfrac34|{+i}\\rangle\\langle{+i}|+\\tfrac14|{-i}\\rangle\\langle{-i}|', prep: 'mixture $\\tfrac34|{+i}\\rangle\\langle{+i}|+\\tfrac14|{-i}\\rangle\\langle{-i}|$', rho: mix([[0.75, RI], [0.25, LI]]), level: 3 },
    { id: 'UCC', label: '+i or −i, 50:50', tex: '\\tfrac12|{+i}\\rangle\\langle{+i}|+\\tfrac12|{-i}\\rangle\\langle{-i}|', prep: 'mixture $\\tfrac12|{+i}\\rangle\\langle{+i}|+\\tfrac12|{-i}\\rangle\\langle{-i}|$', rho: mix([[0.5, RI], [0.5, LI]]), level: 3 },
  ].map((c) => Object.freeze(c)));
  const LEVELS = Object.freeze([
    { id: 1, name: 'Linear', goal: 'Name a linear polarization or a 50:50 mixture. The H/V and $\\pm45^\\circ$ analyzers are enough.' },
    { id: 2, name: 'Circular', goal: 'Circular and elliptical states join. A circular state passes every linear analyzer half the time, as a 50:50 mixture does; a quarter-wave plate before the cube measures the third number, $w$.' },
    { id: 3, name: 'Mixed', goal: 'Partly mixed states sit inside the disk. Measure $u$, $v$ and $w$ with three analyzers, then decide whether the purity $\\tfrac12(1+u^2+v^2+w^2)$ equals one.' },
  ]);
  const candidate = (id) => CANDIDATES.find((c) => c.id === id) || null;
  const poolFor = (level) => CANDIDATES.filter((c) => c.level <= level);
  const twinsOf = (cand, pool) => (pool || CANDIDATES).filter((c) => c.id !== cand.id && sameState(c.rho, cand.rho));

  /* Randomness: seeded generator (mulberry32), seed mixing, binomial, Poisson, and one run of n photons. */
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
  function mixSeed(a, b) {
    let h = (a ^ Math.imul((b + 0x9E3779B9) >>> 0, 0x85EBCA6B)) >>> 0;
    h = Math.imul(h ^ (h >>> 16), 0x7FEB352D) >>> 0;
    h = Math.imul(h ^ (h >>> 15), 0x846CA68B) >>> 0;
    return (h ^ (h >>> 16)) >>> 0;
  }
  function normal(random) {
    let u1 = random(), u2 = random();
    if (u1 < 1e-12) u1 = 1e-12;
    return Math.sqrt(-2 * Math.log(u1)) * Math.cos(2 * Math.PI * u2);
  }
  function binomial(n, p, random) {
    if (n <= 0 || p <= 0) return 0;
    if (p >= 1) return n;
    if (n <= 2000) {
      let k = 0;
      for (let i = 0; i < n; i++) if (random() < p) k++;
      return k;
    }
    // Normal approximation, rounded and clamped to [0, n], for the largest runs.
    const k = Math.round(n * p + normal(random) * Math.sqrt(n * p * (1 - p)));
    return Math.min(n, Math.max(0, k));
  }
  function poisson(lambda, random) {
    if (lambda <= 0) return 0;
    if (lambda < 30) {
      const L = Math.exp(-lambda);
      let k = 0, p = 1;
      do { k++; p *= random(); } while (p > L);
      return k - 1;
    }
    return Math.max(0, Math.round(lambda + normal(random) * Math.sqrt(lambda)));
  }

  /* One run of n photons. Each photon ends in exactly one of: a click at D1, a click at D2, absorbed in a polarizer, or
     missed by a detector (efficiency eta). Dark counts are added afterwards. For n <= 20 the photons are drawn one by one
     and their fates returned (the page animates them); otherwise the counts are drawn as a multinomial. */
  function sampleRun(rho, app, imp, n, random) {
    const a = normApp(app), i = normImp(imp);
    const pr = probabilities(rho, a, i);
    let c1 = 0, c2 = 0, absorbed = 0, missed = 0;
    let fates = null;
    if (n <= 20) {
      const st = stages(rho, a, i).filter((s) => typeof s.slot === 'number');
      const cats = [];
      for (let k = 1; k < st.length; k++) {
        const w = st[k - 1].tr - st[k].tr;
        if (w > 1e-12) cats.push({ fate: 'absorbed', slot: st[k].slot, w });
      }
      cats.push({ fate: 'D1', w: pr.p1 }, { fate: 'D2', w: pr.p2 },
        { fate: 'missed', port: 1, w: (1 - i.eta) * pr.a1 }, { fate: 'missed', port: 2, w: (1 - i.eta) * pr.a2 });
      const tot = cats.reduce((s, c) => s + Math.max(0, c.w), 0);
      fates = [];
      for (let j = 0; j < n; j++) {
        let x = random() * tot, pick = cats[cats.length - 1];
        for (const c of cats) { x -= Math.max(0, c.w); if (x < 0) { pick = c; break; } }
        fates.push(pick);
        if (pick.fate === 'D1') c1++; else if (pick.fate === 'D2') c2++; else if (pick.fate === 'absorbed') absorbed++; else missed++;
      }
    } else {
      c1 = binomial(n, pr.p1, random);
      const rest = 1 - pr.p1;
      c2 = rest > 1e-12 ? binomial(n - c1, Math.min(1, pr.p2 / rest), random) : 0;
      const lost = n - c1 - c2;
      const pa = pr.absorbed, pm = pr.missed;
      absorbed = pa + pm > 1e-12 ? binomial(lost, pa / (pa + pm), random) : 0;
      missed = lost - absorbed;
    }
    const lam = n * i.dark / 1000;
    const dark1 = poisson(lam, random), dark2 = poisson(lam, random);
    return { n, k1: c1 + dark1, k2: c2 + dark2, photonClicks1: c1, photonClicks2: c2, dark1, dark2, absorbed, missed, fates };
  }

  // Expected D1 fraction of a run, dark counts included, and its standard deviation for n photons.
  function expectedFraction(rho, app, imp, n) {
    const pr = probabilities(rho, app, imp), d = normImp(imp).dark / 1000;
    return { p: pr.p1 + d, sigma: Math.sqrt(Math.max(pr.p1 * (1 - pr.p1) + d, 1e-12) / n) };
  }
  // The spread of an observed fraction k/n, from the observed counts (with a half-count correction at 0 and n).
  function sigmaObserved(k, n) {
    const f = (Math.min(k, n) + 0.5) / (n + 1);
    return Math.sqrt(f * (1 - f) / n);
  }

  /* Log-likelihood of runs {app, imp, n, k1, k2} for a candidate density matrix: a multinomial over D1, D2 and no
     click, convolved with the Poisson dark counts when they are on. */
  let lfTable = new Float64Array([0, 0]);
  function logFact(k) {
    if (k < lfTable.length) return lfTable[k];
    const size = Math.max(k + 1, lfTable.length * 2);
    const t = new Float64Array(size);
    t.set(lfTable);
    for (let j = lfTable.length; j < size; j++) t[j] = t[j - 1] + Math.log(j);
    lfTable = t;
    return t[k];
  }
  function logLikelihood(rho, experiments) {
    let ll = 0;
    for (const e of experiments) {
      const n = e.n, k1 = e.k1, k2 = e.k2;
      const i = normImp(e.imp);
      const pr = probabilities(rho, e.app, i);
      const f = (x) => Math.log(Math.min(1, Math.max(1e-12, x)));
      const l1 = f(pr.p1), l2 = f(pr.p2), l0 = f(1 - pr.p1 - pr.p2);
      const lmult = (a, b) => {
        const c = n - a - b;
        if (a < 0 || b < 0 || c < 0) return -Infinity;
        return logFact(n) - logFact(a) - logFact(b) - logFact(c) + a * l1 + b * l2 + c * l0;
      };
      const lam = n * i.dark / 1000;
      if (lam <= 0) { ll += lmult(k1, k2); continue; }
      const span = Math.ceil(lam + 8 * Math.sqrt(lam) + 10);
      const llam = Math.log(lam);
      const lpois = (j) => j * llam - lam - logFact(j);
      let best = -Infinity;
      const terms = [];
      for (let j1 = 0; j1 <= Math.min(k1, span); j1++) {
        const pj1 = lpois(j1);
        for (let j2 = 0; j2 <= Math.min(k2, span); j2++) {
          const t = lmult(k1 - j1, k2 - j2) + pj1 + lpois(j2);
          if (t > -Infinity) { terms.push(t); if (t > best) best = t; }
        }
      }
      if (best === -Infinity) { ll += -1e12; continue; }
      let s = 0;
      for (const t of terms) s += Math.exp(t - best);
      ll += best + Math.log(s);
    }
    return ll;
  }

  /* Photon budget for telling two states apart. The best projective question asks about the pure state chi along
     (u_A - u_B, v_A - v_B, w_A - w_B); the D1 probabilities then differ by D = R/2, the largest possible. With n photons
     the D1 fraction has variance p(1 - p)/n; n is the smallest count for which D is three standard deviations, using the
     average of the two variances. */
  function photonBudget(rhoA, rhoB) {
    const a = describe(rhoA), b = describe(rhoB);
    const du = a.u - b.u, dv = a.v - b.v, dw = a.w - b.w;
    const R = Math.sqrt(du * du + dv * dv + dw * dw);
    if (R < 1e-9) return null;
    const nu = du / R, nv = dv / R, nw = dw / R;
    const pA = 0.5 * (1 + a.u * nu + a.v * nv + a.w * nw), pB = 0.5 * (1 + b.u * nu + b.v * nv + b.w * nw);
    const D = R / 2;
    const varAvg = (pA * (1 - pA) + pB * (1 - pB)) / 2;
    const n = Math.max(1, Math.ceil(9 * varAvg / (D * D) - 1e-9));
    return { n, D, R, pA, pB, chi: ketOfUVW(nu, nv, nw), uvw: { u: nu, v: nv, w: nw } };
  }
  function nearestRival(cand, pool) {
    let best = null;
    for (const c of pool) {
      if (c.id === cand.id || sameState(c.rho, cand.rho)) continue;
      const b = photonBudget(cand.rho, c.rho);
      if (b && (!best || b.R < best.budget.R - 1e-12 || (Math.abs(b.R - best.budget.R) < 1e-12 && b.n > best.budget.n))) best = { cand: c, budget: b };
    }
    return best;
  }

  return Object.freeze({
    C, add, sub, mul, conj, scale, abs2, mmul, dagger, madd, msub, mscale, trace, identity, zero, mapply, sandwich, mclose,
    normalize, outer, pure, linearKet, linear, mix, rot, plate, polarizer, STATES: Object.freeze({ H, V, P, M, RI, LI }),
    describe, fromUVW, sameState, uvwOfKet, ketOfUVW, nameKet,
    ELEMENTS, IDEAL, normImp, isIdeal, normApp, appFromState, impFromState, elementMatrix, apparatusMatrix, portProjectors,
    stages, probabilities, probD1, probD2, operators, eigHermitian, question,
    CANDIDATES, LEVELS, candidate, poolFor, twinsOf,
    rng, mixSeed, binomial, poisson, sampleRun, expectedFraction, sigmaObserved, logLikelihood, photonBudget, nearestRival,
  });
});

}).call(window);
(function(){
(function () {
  'use strict';
  const NS = 'http://www.w3.org/2000/svg';
  const esc = (s) => String(s).replace(/[&<>"']/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));

  /* Number and angle formatting. */
  const r1 = (x) => Math.round(x * 10) / 10;
  const degStr = (x) => { const r = r1(x); return Number.isInteger(r) ? r.toFixed(0) : r.toFixed(1); };
  const fmtDeg = (x) => degStr(x) + '°';
  const texDeg = (x) => degStr(x) + '^\\circ';
  const fixed = (x, d) => { const s = x.toFixed(d); return /^-0\.?0*$/.test(s) ? s.slice(1) : s; };
  const n3 = (x) => fixed(x, 3);
  const n4 = (x) => fixed(x, 4);
  const f1 = (x) => (Math.round(x * 10) / 10).toString();
  const count = (n) => n.toLocaleString('en-US');

  /* Colours come only from the page's theme variables (study.css); the plots use series roles. */
  const CSS = `
.sd-goal{margin:6px 6px 10px;padding:6px 10px;border-left:2px solid var(--teal);background:var(--raised);border-radius:0 6px 6px 0;font-size:13px;line-height:1.55}
.sd-table-wrap{overflow-x:auto;overflow-y:hidden;margin:0 2px}
.sd-table{display:block;width:100%;min-width:600px;height:auto;user-select:none;-webkit-user-select:none;touch-action:pan-x pan-y}
.sd-table [data-target]{cursor:pointer;touch-action:none;outline:none}
.sd-table [data-target]:focus-visible .sd-hit{stroke:var(--focus);stroke-width:2.5}
.sd-table .bb{fill:var(--raised);stroke:var(--line);stroke-width:1.5}
.sd-table .hole{fill:color-mix(in srgb,var(--text) 16%,var(--raised))}
.sd-table .sd-rail{fill:color-mix(in srgb,var(--muted) 45%,var(--raised))}
.sd-table .sd-rail-top{fill:color-mix(in srgb,var(--muted) 22%,var(--raised))}
.sd-table .carrier{fill:color-mix(in srgb,var(--muted) 62%,var(--raised))}
.sd-table .screw{fill:var(--raised)}
.sd-table .src-box{fill:var(--panel);stroke:var(--text);stroke-width:1.6}
.sd-table .src-txt{font:600 12px var(--sans);letter-spacing:.14em;fill:var(--muted)}
.sd-table .state-txt{font:600 19px var(--serif);fill:var(--text)}
.sd-table .led{fill:var(--red)}
.sd-table .shutter{fill:var(--muted)}
.sd-table .beam-core{stroke:var(--red);stroke-width:2.6;stroke-linecap:round;fill:none}
.sd-table .beam-glow{stroke:var(--red);stroke-width:9;stroke-linecap:round;fill:none;opacity:.2;transition:opacity .5s}
.sd-table .beam-faint{stroke:var(--red);stroke-width:1;stroke-dasharray:2 5;opacity:.5}
.sd-table .pulse .beam-glow{opacity:.6!important;transition:opacity .12s}
.sd-table .mount{fill:var(--panel);stroke:var(--muted);stroke-width:1.5}
.sd-table .tick{stroke:var(--muted);stroke-width:1}
.sd-table .tick.major{stroke-width:2}
.sd-table .optic-qwp{fill:color-mix(in srgb,var(--plot-input) 55%,var(--panel))}
.sd-table .optic-hwp{fill:color-mix(in srgb,var(--plot-tertiary) 55%,var(--panel))}
.sd-table .optic-pol{fill:color-mix(in srgb,var(--muted) 70%,var(--panel))}
.sd-table .hatch{stroke:var(--panel);stroke-width:1.2;opacity:.6}
.sd-table .axis-halo{stroke:var(--panel);stroke-width:6;stroke-linecap:round}
.sd-table .axis{stroke:var(--gold);stroke-width:2.6;stroke-linecap:round}
.sd-table .axis-tip{fill:var(--gold);stroke:var(--panel);stroke-width:1}
.sd-table .el-lbl{font:600 15px var(--sans);fill:var(--text)}
.sd-table .el-sub{font:13px var(--sans);fill:var(--muted)}
.sd-table .empty-slot{fill:none;stroke:var(--muted);stroke-width:1.4;stroke-dasharray:4 4}
.sd-table .plus{stroke:var(--muted);stroke-width:1.6}
.sd-table .sd-hit{fill:transparent;stroke:none}
.sd-table .selring{fill:none;stroke:var(--teal);stroke-width:2.2;stroke-dasharray:6 4}
.sd-table .cube-glass{fill:color-mix(in srgb,var(--plot-input) 22%,transparent);stroke:var(--plot-input);stroke-width:1.4}
.sd-table .cube-diag{stroke:var(--plot-input);stroke-width:1.4}
.sd-table .det{fill:var(--panel);stroke:var(--text);stroke-width:1.4}
.sd-table .det-lens{fill:var(--muted)}
.sd-table .band-1{fill:var(--plot-primary)}
.sd-table .band-2{fill:var(--plot-secondary)}
.sd-table .det-lbl{font:700 15px var(--sans);fill:var(--text)}
.sd-table .flash{pointer-events:none;transition:opacity .25s}
.sd-table .cable{fill:none;stroke:var(--muted);stroke-width:3;stroke-linecap:round}
.sd-table .box{fill:var(--panel);stroke:var(--line);stroke-width:1.4}
.sd-table .box-txt{font:600 10px var(--sans);letter-spacing:.16em;fill:var(--muted)}
.sd-table .glass{fill:var(--bg);stroke:var(--line)}
.sd-table .digits{font:600 27px ui-monospace,'SF Mono',Menlo,Consolas,monospace;fill:var(--teal)}
.sd-table .ch-lbl{font:700 12px var(--sans);fill:var(--text)}
.sd-table .ch-sub{font:11px var(--sans);fill:var(--muted)}
.sd-table .lamp{fill:var(--line)}
.sd-table .lamp-1.lit{fill:var(--plot-primary)}
.sd-table .lamp-2.lit{fill:var(--plot-secondary)}
.sd-table .glyph-bg{fill:var(--panel);stroke:var(--line)}
.sd-table .glyph{fill:none;stroke:var(--text);stroke-width:1.8}
.sd-table .glyph-unpol{fill:var(--text)}
.sd-table .leader{stroke:var(--muted);stroke-width:1;stroke-dasharray:2 3}
.sd-table .glyph-txt{font:12px var(--sans);fill:var(--text)}
.sd-table .photon{fill:var(--gold);stroke:var(--red);stroke-width:2}
.sd-table .absorb{fill:none;stroke:var(--red);stroke-width:2;stroke-dasharray:3 2}
.sd-runbar{display:flex;flex-wrap:wrap;gap:8px 16px;align-items:center;margin:10px 6px 2px}
.sd-runbar .sd-buttons{display:flex;flex-wrap:wrap;gap:8px}
.sd-primary{background:var(--teal)!important;color:var(--panel)!important;border-color:var(--teal)!important;font-weight:600}
.sd-primary:disabled,.sd-guess button:disabled{opacity:.45;cursor:default}
.sd-status{display:flex;flex-wrap:wrap;gap:2px 16px;font-size:12px;color:var(--muted)}
.sd-status b{color:var(--text);font-weight:600;font-variant-numeric:tabular-nums}
.sd-ask{display:flex;flex-wrap:wrap;gap:4px 18px;align-items:center;margin:12px 6px 0;padding:10px 12px;border:1px solid var(--line);border-radius:8px;background:var(--panel)}
.sd-ask-text{flex:1 1 260px;min-width:0}
.sd-ask-text p{margin:4px 0;font-size:13px;line-height:1.6;color:var(--muted)}
.sd-ask-text p.sd-q{font:17px/1.5 var(--serif);color:var(--text)}
.sd-ask-fig{flex:0 1 380px;display:flex;flex-wrap:wrap;align-items:center;gap:0 4px;min-width:0;max-width:100%}
.sd-disk{flex:0 1 300px;width:300px;max-width:100%;min-width:0}
.sd-disk .study-plot{margin:6px 0}
.sd-gauge{flex:0 0 66px;width:66px;height:220px}
.sd-gauge text{font:12px var(--sans);fill:var(--muted)}
.sd-gauge .g-axis{stroke:var(--muted);stroke-width:1.5}
.sd-h{font:600 14px var(--sans);margin:16px 6px 6px;color:var(--text)}
.sd-small{font-size:12px;line-height:1.55}
.sd-muted{color:var(--muted)}
.sd-log{margin:0 6px}
.sd-log table,.sd-guess table,.sd-compute table{font-size:12px}
.sd-log th,.sd-log td,.sd-guess th,.sd-guess td,.sd-compute th,.sd-compute td{padding:6px 7px;vertical-align:middle;font-variant-numeric:tabular-nums}
.sd-sub{display:block;font-size:11px;color:var(--muted)}
.sd-log td:not(:nth-child(2)),.sd-result td:not(:nth-child(2)){white-space:nowrap}
.sd-guess{margin:14px 6px 0;padding:10px 12px 12px;border:1px solid var(--line);border-radius:8px;background:var(--panel)}
.sd-guess .sd-h{margin:2px 0 6px}
.sd-choices{display:grid;grid-template-columns:repeat(auto-fill,minmax(min(100%,200px),1fr));gap:2px 10px;margin:6px 0}
.sd-choices label{display:flex;gap:8px;align-items:baseline;padding:4px 6px;border-radius:6px;font-size:13px;line-height:1.45;cursor:pointer}
.sd-choices label:hover{background:var(--raised)}
.sd-choices input{min-height:auto;flex:none}
.sd-row{display:flex;flex-wrap:wrap;gap:8px 12px;align-items:center;margin:8px 0}
.sd-row input[type=checkbox]{min-height:auto}
.sd-result{margin-top:10px;padding:10px 12px;border-radius:8px;border:1px solid var(--line);background:var(--raised)}
.sd-result.ok{border-color:var(--teal)}.sd-result.warn{border-color:var(--gold)}.sd-result.bad{border-color:var(--red)}
.sd-result h5{margin:0 0 6px;font:600 16px var(--serif)}
.sd-result p{margin:6px 0;font-size:13px;line-height:1.6}
.sd-budget{border-left:2px solid var(--teal);padding:4px 10px;background:var(--panel)}
.sd-ok{color:var(--teal)}.sd-bad{color:var(--red)}
.sd-compute{margin:14px 6px 4px;border:1px solid var(--line);border-radius:8px;background:var(--panel);padding:4px 12px 10px}
.sd-compute>summary{font:600 14px var(--sans);padding:6px 0;cursor:pointer}
.sd-compute h5{font:600 13px var(--sans);margin:12px 0 4px}
.sd-compute p{font-size:13px;line-height:1.6;margin:6px 0}
.sd-beamline{display:grid;gap:6px;margin:6px 0}
.sd-el{border:1px solid var(--line);border-radius:8px;padding:6px 10px;min-width:0}
.sd-el-hd{display:flex;flex-wrap:wrap;align-items:baseline;gap:4px 8px;font-size:12px;color:var(--muted);margin-bottom:2px}
.sd-el-hd b{color:var(--text);font-weight:600}
.sd-tag{font:600 10px/1 var(--sans);letter-spacing:.08em;text-transform:uppercase;padding:3px 5px;border-radius:4px;background:var(--raised);color:var(--muted)}
.sd-eq{display:flex;flex-wrap:wrap;align-items:center;gap:2px 8px;min-width:0}
.sd-eq>span{max-width:100%;overflow-x:auto;overflow-y:hidden}
.sd-sep{text-align:center;color:var(--muted);font-size:12px;line-height:1}
.sd-note{font-size:12px;padding:5px 10px;border-left:2px solid var(--muted);margin:8px 0;color:var(--muted)}
.sd-note.loss{border-color:var(--gold);color:var(--text)}
.sd-note.imp{border-color:var(--red);color:var(--text)}
.sd-probs{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:8px;margin:8px 0}
.sd-probs div{border:1px solid var(--line);border-radius:8px;padding:5px 8px}
.sd-probs span{display:block;font-size:11px;color:var(--muted)}
.sd-probs strong{font:19px/1.3 var(--serif);color:var(--teal);font-variant-numeric:tabular-nums}
.sd-seed{margin:8px 6px 2px;font-size:11px;color:var(--muted)}
.sd-tex-fallback{font:12px ui-monospace,Menlo,monospace;white-space:pre-wrap}
`;

  /* The optical table, in SVG user units. */
  const G = { by: 150, src: 172, slotX: [262, 382, 502], cubeX: 642, d1X: 744, d2Y: 242, mountR: 42, opticR: 29 };
  const pt = (cx, cy, r, deg) => [cx + r * Math.cos(deg * Math.PI / 180), cy - r * Math.sin(deg * Math.PI / 180)];
  const ELN = {
    qwp: { short: 'λ/4', long: 'quarter-wave plate', tex: '\\lambda/4' },
    hwp: { short: 'λ/2', long: 'half-wave plate', tex: '\\lambda/2' },
    pol: { short: 'Pol', long: 'polarizer', tex: '\\text{pol}' },
  };
  const CIRCLE = Array.from({ length: 181 }, (_, j) => [Math.cos(j * Math.PI / 90), Math.sin(j * Math.PI / 90)]);
  const ring = (u, v, r) => Array.from({ length: 41 }, (_, j) => [u + r * Math.cos(j * Math.PI / 20), v + r * Math.sin(j * Math.PI / 20)]);

  StudyLab.register('state-detective', function mount(root, ctx) {
    const M = ctx.model, doc = root.ownerDocument || document, uid = ctx.id;
    const layout = ctx.layout(root);
    ctx.controls.fromCard(layout.controls);
    const style = doc.createElement('style');
    style.textContent = CSS;
    layout.plots.appendChild(style);

    /* TeX through the SDK's strict KaTeX; a failure shows the source instead of breaking the lab. */
    function T(s, display) {
      try { return ctx.tex(s, { display: !!display }); } catch (err) {
        console.error('state-detective TeX', s, err);
        return '<code class="sd-tex-fallback">' + esc(s) + '</code>';
      }
    }
    const S$ = (s) => '<span>' + T(s) + '</span>';
    function textHTML(s) {
      return String(s).split(/(\$[^$]+\$)/g).map((part) => (/^\$[^$]+\$$/.test(part) ? T(part.slice(1, -1)) : esc(part))).join('');
    }
    function cxTex(z) {
      const re = Math.abs(z[0]) < 5e-4 ? 0 : z[0], im = Math.abs(z[1]) < 5e-4 ? 0 : z[1];
      if (im === 0) return n3(re);
      if (re === 0) return n3(im) + 'i';
      return n3(re) + (im < 0 ? '-' : '+') + n3(Math.abs(im)) + 'i';
    }
    const matTex = (A) => `\\begin{pmatrix}${cxTex(A[0][0])}&${cxTex(A[0][1])}\\\\${cxTex(A[1][0])}&${cxTex(A[1][1])}\\end{pmatrix}`;
    // A Jones vector as a ket: its name when it has one, else a|H> + b|V> with a real.
    function ketTex(k) {
      const nm = M.nameKet(k);
      if (nm) return nm.tex;
      const [a, b] = M.normalize(k);
      const re = Math.abs(b[0]) < 5e-4 ? 0 : b[0], im = Math.abs(b[1]) < 5e-4 ? 0 : b[1];
      let bs;
      if (im === 0) bs = (re < 0 ? '-' : '+') + n3(Math.abs(re));
      else if (re === 0) bs = (im < 0 ? '-' : '+') + n3(Math.abs(im)) + 'i';
      else bs = '+(' + cxTex(b) + ')';
      return n3(a[0]) + '\\,|H\\rangle' + bs + '\\,|V\\rangle';
    }
    const uvwText = (r) => `(${n3(r.u)}, ${n3(r.v)}, ${n3(r.w)})`;
    const uvwTex = (r) => `(u,v,w)=(${n3(r.u)},\\,${n3(r.v)},\\,${n3(r.w)})`;
    function appText(app) {
      const a = M.normApp(app);
      const parts = a.slots.filter(Boolean).map((el) => ELN[el.type].short + ' ' + fmtDeg(el.angle));
      parts.push('cube ' + fmtDeg(a.theta));
      return parts.join(' → ');
    }
    function impText(imp) {
      if (M.isIdeal(imp)) return '';
      const i = M.normImp(imp), out = [];
      if (i.eta !== 1) out.push('η ' + i.eta.toFixed(2));
      if (i.eps !== 0) out.push('ε ' + i.eps.toFixed(3));
      if (i.dark !== 0) out.push('dark ' + i.dark.toFixed(1) + ' per 1000');
      if (i.dRet !== 0) out.push('Δδ ' + fmtDeg(i.dRet));
      return out.join(', ');
    }
    const clone = (x) => JSON.parse(JSON.stringify(x));

    /* The page skeleton inside the plots column. */
    const host = doc.createElement('div');
    host.className = 'sd-host';
    host.innerHTML = `
<p class="sd-goal" data-sd="goal"></p>
<div class="sd-table-wrap" data-sd="table-wrap">
<svg class="sd-table" data-sd="table" data-output="table" viewBox="0 0 1000 380" role="group" aria-label="Optical table: the source, three slots, the polarizing beam splitter cube and two detectors with their counter">
<defs>
<pattern id="${uid}-holes" width="25" height="25" patternUnits="userSpaceOnUse" x="6" y="6"><circle cx="12.5" cy="12.5" r="3.2" class="hole"/></pattern>
<radialGradient id="${uid}-flash1"><stop offset="0" style="stop-color:var(--plot-primary)" stop-opacity=".9"/><stop offset="1" style="stop-color:var(--plot-primary)" stop-opacity="0"/></radialGradient>
<radialGradient id="${uid}-flash2"><stop offset="0" style="stop-color:var(--plot-secondary)" stop-opacity=".9"/><stop offset="1" style="stop-color:var(--plot-secondary)" stop-opacity="0"/></radialGradient>
</defs>
<rect class="bb" x="6" y="6" width="988" height="368" rx="16"/>
<rect x="18" y="18" width="964" height="344" rx="8" fill="url(#${uid}-holes)"/>
<g data-layer="rail"></g><g data-layer="beam"></g><g data-layer="fixed"></g><g data-layer="elements"></g><g data-layer="glyphs"></g><g data-layer="photons"></g>
</svg>
</div>
<div class="sd-runbar"><div class="sd-buttons" data-sd="buttons"></div><div class="sd-status" data-sd="status" aria-live="polite"></div></div>
<div class="sd-ask" data-sd="ask"><div class="sd-ask-text" data-sd="ask-text"></div><div class="sd-ask-fig"><div class="sd-disk" data-sd="disk"></div><svg class="sd-gauge" data-sd="gauge" viewBox="0 0 66 220" role="img" aria-label="The third number w of each state on the disk"></svg></div></div>
<h4 class="sd-h">Runs</h4>
<div data-sd="runs"></div>
<div class="sd-log table-wrap" data-sd="log"></div>
<section class="sd-guess" data-sd="guess" aria-label="Your guess">
<h4 class="sd-h">Your guess</h4>
<p class="sd-small sd-muted" data-sd="pool-note"></p>
<div class="sd-choices" data-sd="choices" role="radiogroup" aria-label="Candidate sources"></div>
<div class="sd-row" data-sd="guess-row"><label class="sd-small"><input type="checkbox" data-sd="show-analysis"> Show which candidates fit the data</label></div>
<p class="sd-small sd-muted" data-sd="hint"></p>
<div data-sd="result" aria-live="polite"></div>
<div data-sd="analysis"></div>
</section>
<details class="sd-compute" data-sd="compute" open><summary>What the apparatus computes</summary><div data-sd="compute-body"></div></details>
<p class="sd-seed" data-sd="seed"></p>`;
    layout.plots.appendChild(host);
    const q = (name) => host.querySelector('[data-sd="' + name + '"]');
    const svg = q('table');
    const layer = (name) => svg.querySelector('[data-layer="' + name + '"]');
    const runButton = ctx.controls.button(q('buttons'), { label: 'Send photons', onClick: runExperiment });
    runButton.classList.add('sd-primary');
    const newRoundButton = ctx.controls.button(q('buttons'), { label: 'New hidden source', onClick: () => { newRound(); renderAll(); } });
    const submitButton = ctx.controls.button(q('guess-row'), { label: 'Submit guess', onClick: submitGuess });
    submitButton.classList.add('sd-primary');
    q('guess-row').insertBefore(submitButton, q('guess-row').firstChild);

    const disk = ctx.plot(q('disk'), {
      title: 'The question on the (u, v) disk',
      x: { label: 'u = ρHH − ρVV', domain: [-1.25, 1.25] },
      y: { label: 'v = 2 Re ρHV', domain: [-1.25, 1.25] },
      aspect: 'equal',
      legend: true,
    });
    disk.svg.setAttribute('data-output', 'disk');
    const runsPlot = ctx.plot(q('runs'), {
      title: 'Fraction of photons per run',
      x: { label: 'Run number', domain: 'auto' },
      y: { label: 'Clicks divided by photons sent', domain: [-0.04, 1.04] },
      legend: true,
    });
    runsPlot.svg.setAttribute('data-output', 'runs');

    /* Game state that is not a card parameter. */
    const baseSeed = (Date.now() ^ Math.floor(Math.random() * 4294967296)) >>> 0;
    const g = { round: 0, seed: 0, random: null, hidden: null, experiments: [], guessed: false, guess: null };
    const known = { experiments: [], random: null };
    const score = { rounds: 0, correct: 0 };
    let selected = 'cube';
    let values = ctx.state.all();
    const isKnown = () => values.mode === 'known';
    const level = () => Number(values.level) || 1;
    const app = () => M.appFromState(values);
    const imp = () => M.impFromState(values);
    const knownCand = () => M.candidate(values.source) || M.CANDIDATES[0];
    const pool = () => M.poolFor(level());
    const exps = () => (isKnown() ? known.experiments : g.experiments);
    const angleParam = (target) => (target === 'cube' ? 'theta' : 'a' + (Number(target.slice(4)) + 1));

    function newRound() {
      finishAnimation();
      g.round += 1;
      g.seed = M.mixSeed(baseSeed, g.round);
      g.random = M.rng(g.seed);
      const p = pool();
      g.hidden = p[Math.floor(g.random() * p.length)];
      g.experiments = [];
      g.guessed = false;
      g.guess = null;
      known.random = M.rng(M.mixSeed(g.seed, 0xC0FFEE));
      q('result').innerHTML = '';
      q('analysis').innerHTML = '';
      buildChoices();
      resetCounters();
    }

    /* ---------- The table ---------- */
    function buildStatic() {
      const by = G.by;
      let s = `<rect class="sd-rail" x="198" y="${by - 12}" width="392" height="24" rx="3"/><rect class="sd-rail-top" x="198" y="${by - 12}" width="392" height="5" rx="2"/>`;
      G.slotX.forEach((x) => { s += `<rect class="carrier" x="${x - 27}" y="${by - 17}" width="54" height="34" rx="3"/><circle class="screw" cx="${x - 19}" cy="${by - 9}" r="2.6"/><circle class="screw" cx="${x + 19}" cy="${by + 9}" r="2.6"/>`; });
      layer('rail').innerHTML = s;
      s = `<g aria-hidden="true">
        <rect class="src-box" x="22" y="${by - 33}" width="134" height="66" rx="7"/>
        <text class="src-txt" x="34" y="${by - 14}">SOURCE</text>
        <circle class="led" cx="142" cy="${by - 18}" r="3.5"/>
        <text data-sd="src-state" class="state-txt" x="89" y="${by + 20}" text-anchor="middle">?</text>
        <rect class="shutter" x="156" y="${by - 16}" width="12" height="32" rx="2"/>
        <path class="cable" d="M830 ${by} C 868 ${by}, 860 ${by + 40}, 860 222"/>
        <path class="cable" d="M${G.cubeX} 330 C ${G.cubeX} 354, 704 352, 744 340"/>
        <rect class="det" x="748" y="${by - 22}" width="74" height="44" rx="5"/>
        <rect class="det-lens" x="744" y="${by - 15}" width="6" height="30" rx="2"/>
        <rect class="band-1" x="800" y="${by - 22}" width="7" height="44"/>
        <text class="det-lbl" x="785" y="${by - 30}" text-anchor="middle">D1</text>
        <circle data-sd="flash1" class="flash" cx="746" cy="${by}" r="30" fill="url(#${uid}-flash1)" opacity="0"/>
        <rect class="det" x="${G.cubeX - 22}" y="246" width="44" height="74" rx="5"/>
        <rect class="det-lens" x="${G.cubeX - 15}" y="242" width="30" height="6" rx="2"/>
        <rect class="band-2" x="${G.cubeX - 22}" y="296" width="44" height="7"/>
        <text class="det-lbl" x="${G.cubeX - 30}" y="292" text-anchor="end">D2</text>
        <circle data-sd="flash2" class="flash" cx="${G.cubeX}" cy="244" r="30" fill="url(#${uid}-flash2)" opacity="0"/>
        <rect class="box" x="744" y="222" width="244" height="144" rx="8"/>
        <text class="box-txt" x="756" y="240">PHOTON COUNTER</text>
        ${[1, 2].map((ch) => {
          const x = ch === 1 ? 756 : 876;
          return `<rect class="glass" x="${x}" y="248" width="108" height="50" rx="5"/>
          <text data-sd="cnt${ch}" class="digits" x="${x + 100}" y="283" text-anchor="end">0</text>
          <rect class="band-${ch}" x="${x}" y="303" width="108" height="3" rx="1.5"/>
          <text class="ch-lbl" x="${x}" y="321">D${ch}</text><text class="ch-sub" x="${x + 22}" y="321">last run</text>
          <circle data-sd="lamp${ch}" class="lamp lamp-${ch}" cx="${x + 102}" cy="317" r="4"/>`;
        }).join('')}
        <text data-sd="cnt-info" class="ch-sub" x="756" y="352">no run yet</text>
      </g>`;
      layer('fixed').innerHTML = s;
    }
    const sq = (name) => svg.querySelector('[data-sd="' + name + '"]');
    function scaleTicks(cx, cy, rIn, rOut) {
      let s = '';
      for (let a = 0; a < 360; a += 10) {
        const major = a % 90 === 0, mid = a % 45 === 0;
        const ri = major ? rIn - 3 : mid ? rIn - 1.5 : rIn;
        const [x1, y1] = pt(cx, cy, ri, a), [x2, y2] = pt(cx, cy, rOut, a);
        s += `<line class="tick${major ? ' major' : ''}" x1="${f1(x1)}" y1="${f1(y1)}" x2="${f1(x2)}" y2="${f1(y2)}"/>`;
      }
      return s;
    }
    function axisLine(cx, cy, r, deg, tipR) {
      const [x1, y1] = pt(cx, cy, r, deg), [x2, y2] = pt(cx, cy, r, deg + 180);
      const [tx, ty] = pt(cx, cy, tipR, deg), [lx, ly] = pt(cx, cy, tipR - 8, deg - 8), [rx, ry] = pt(cx, cy, tipR - 8, deg + 8);
      const line = `x1="${f1(x1)}" y1="${f1(y1)}" x2="${f1(x2)}" y2="${f1(y2)}"`;
      return `<line class="axis-halo" ${line}/><line class="axis" ${line}/><path class="axis-tip" d="M${f1(tx)} ${f1(ty)} L${f1(lx)} ${f1(ly)} L${f1(rx)} ${f1(ry)} Z"/>`;
    }
    function renderTable() {
      const by = G.by, a = app(), kn = isKnown(), ip = imp();
      let s = '';
      a.slots.forEach((el, k) => {
        const x = G.slotX[k], sel = selected === 'slot' + k;
        const label = el ? `Slot ${k + 1}: ${ELN[el.type].long}, axis at ${fmtDeg(el.angle)}. Drag or use the arrow keys to turn it.` : `Slot ${k + 1}: empty. Press Enter to choose an element.`;
        s += `<g class="slot" data-target="slot${k}" tabindex="0" role="button" aria-label="${esc(label)}">`;
        if (!el) {
          s += `<circle class="empty-slot" cx="${x}" cy="${by}" r="24"/><line class="plus" x1="${x - 7}" y1="${by}" x2="${x + 7}" y2="${by}"/><line class="plus" x1="${x}" y1="${by - 7}" x2="${x}" y2="${by + 7}"/>`;
          s += `<text class="el-lbl" x="${x}" y="${by + 62}" text-anchor="middle" style="font-weight:400">empty</text>`;
        } else {
          s += `<circle class="mount" cx="${x}" cy="${by}" r="${G.mountR}"/>${scaleTicks(x, by, 34, 40)}`;
          s += `<clipPath id="${uid}-clip${k}"><circle cx="${x}" cy="${by}" r="${G.opticR}"/></clipPath>`;
          s += `<circle class="optic-${el.type}" cx="${x}" cy="${by}" r="${G.opticR}"/>`;
          if (el.type === 'pol') {
            let h = '';
            for (let o = -28; o <= 28; o += 5) {
              const [ox, oy] = pt(0, 0, o, el.angle + 90);
              const [p1x, p1y] = pt(x + ox, by + oy, 40, el.angle), [p2x, p2y] = pt(x + ox, by + oy, 40, el.angle + 180);
              h += `<line class="hatch" x1="${f1(p1x)}" y1="${f1(p1y)}" x2="${f1(p2x)}" y2="${f1(p2y)}"/>`;
            }
            s += `<g clip-path="url(#${uid}-clip${k})">${h}</g>`;
          }
          s += axisLine(x, by, G.opticR - 1, el.angle, 41);
          s += `<text class="el-lbl" x="${x}" y="${by + 62}" text-anchor="middle">${ELN[el.type].short}  ${fmtDeg(el.angle)}</text>`;
        }
        s += `<text class="el-sub" x="${x}" y="${by + 82}" text-anchor="middle">slot ${k + 1}</text>`;
        if (sel) s += `<circle class="selring" cx="${x}" cy="${by}" r="${G.mountR + 6}"/>`;
        s += `<circle class="sd-hit" cx="${x}" cy="${by}" r="${G.mountR + 6}"/></g>`;
      });
      {
        const x = G.cubeX, sel = selected === 'cube';
        s += `<g class="slot" data-target="cube" tabindex="0" role="button" aria-label="${esc('Polarizing beam splitter cube at ' + fmtDeg(a.theta) + ': D1 receives ' + fmtDeg(a.theta) + ', D2 receives ' + fmtDeg(a.theta + 90) + '. Drag or use the arrow keys to turn it.')}">`;
        s += `<circle class="mount" cx="${x}" cy="${by}" r="44"/>${scaleTicks(x, by, 37, 42)}`;
        s += `<rect class="cube-glass" x="${x - 27}" y="${by - 27}" width="54" height="54" rx="2"/><line class="cube-diag" x1="${x - 27}" y1="${by - 27}" x2="${x + 27}" y2="${by + 27}"/>`;
        s += axisLine(x, by, 36, a.theta, 43);
        s += `<text class="el-lbl" x="${x}" y="${by - 60}" text-anchor="middle">cube  θ ${fmtDeg(a.theta)}</text>`;
        if (sel) s += `<circle class="selring" cx="${x}" cy="${by}" r="50"/>`;
        s += `<circle class="sd-hit" cx="${x}" cy="${by}" r="50"/></g>`;
      }
      layer('elements').innerHTML = s;

      // Beam. With a hidden source every segment is drawn at full strength, so the picture gives no clue.
      const src = kn ? knownCand() : null;
      const stg = kn ? M.stages(src.rho, a, ip) : null;
      const pr = kn ? M.probabilities(src.rho, a, ip) : null;
      const mounted = a.slots.map((el, k) => (el ? k : -1)).filter((k) => k >= 0);
      const xs = [G.src].concat(mounted.map((k) => G.slotX[k]), [G.cubeX]);
      const inten = [1].concat(mounted.map((k) => (kn ? stg.find((st) => st.slot === k).tr : 1)));
      const seg = (x1, y1, x2, y2, I) => {
        if (I < 0.005) return `<line class="beam-faint" x1="${x1}" y1="${y1}" x2="${x2}" y2="${y2}"/>`;
        return `<line class="beam-glow" x1="${x1}" y1="${y1}" x2="${x2}" y2="${y2}" style="opacity:${(0.08 + 0.22 * I).toFixed(3)}"/><line class="beam-core" x1="${x1}" y1="${y1}" x2="${x2}" y2="${y2}" style="opacity:${(0.3 + 0.7 * I).toFixed(3)}"/>`;
      };
      let b = '';
      for (let i = 0; i + 1 < xs.length; i++) b += seg(xs[i], by, xs[i + 1], by, inten[i]);
      b += seg(G.cubeX, by, G.d1X, by, kn ? pr.a1 : 1);
      b += seg(G.cubeX, by, G.cubeX, G.d2Y, kn ? pr.a2 : 1);
      layer('beam').innerHTML = b;

      const stateTxt = sq('src-state');
      stateTxt.textContent = kn ? src.label : '?';
      stateTxt.style.fontSize = kn && src.label.length > 5 ? '11px' : '';

      // Known source: the polarization after each element, as an ellipse traced by the field, with the surviving fraction.
      let gl = '';
      if (kn) {
        const glyphAt = (x, y, rho, from, to) => {
          const d = M.describe(rho), tr = d.trace;
          let h = `<line class="leader" x1="${from[0]}" y1="${from[1]}" x2="${to[0]}" y2="${to[1]}"/><circle class="glyph-bg" cx="${x}" cy="${y}" r="18"/>`;
          if (tr < 0.003) return h + `<text class="glyph-txt" x="${x}" y="${y + 4}" text-anchor="middle">0</text>`;
          const A = 13 * Math.sqrt(Math.min(1, tr));
          if (d.r < 0.999) h += `<circle class="glyph-unpol" cx="${x}" cy="${y}" r="${f1(A)}" style="opacity:${(0.22 * (1 - d.r) + 0.04).toFixed(3)}"/>`;
          if (d.r > 1e-3) {
            const k = M.ketOfUVW(d.u, d.v, d.w);
            const P = [];
            for (let j = 0; j <= 48; j++) {
              const t = 2 * Math.PI * j / 48, e = [Math.cos(t), -Math.sin(t)];
              const ex = M.mul(k[0], e)[0], ey = M.mul(k[1], e)[0];
              P.push(f1(x + A * ex) + ',' + f1(y - A * ey));
            }
            h += `<polyline class="glyph" points="${P.join(' ')}" style="opacity:${(0.3 + 0.7 * d.r).toFixed(3)}"/>`;
          }
          if (tr < 0.999) h += `<text class="glyph-txt" x="${x}" y="${y - 23}" text-anchor="middle">×${tr.toFixed(2)}</text>`;
          return h;
        };
        const gy = by - 78;
        gl += glyphAt(208, gy, stg[0].rho, [208, gy + 18], [208, by - 4]);
        stg.forEach((st) => {
          if (typeof st.slot !== 'number' || st.slot < 0) return;
          const x = G.slotX[st.slot] + 60;
          gl += glyphAt(x, gy, st.rho, [x, gy + 18], [x, by - 4]);
        });
        const p1 = stg.find((st) => st.slot === 'D1'), p2 = stg.find((st) => st.slot === 'D2');
        gl += glyphAt(700, gy, p1.rho, [700, gy + 18], [700, by - 4]);
        gl += glyphAt(594, 212, p2.rho, [612, 212], [G.cubeX - 4, 212]);
      }
      layer('glyphs').innerHTML = gl;
    }

    /* ---------- The question: text, disk and w bar ---------- */
    function eTermsTex(qq) {
      const c = qq.coeffs, terms = [];
      [[c.e0, ''], [c.e1, 'u'], [c.e2, 'v'], [c.e3, 'w']].forEach(([x, sym]) => {
        if (Math.abs(x) < 5e-4) return;
        const mag = sym && Math.abs(Math.abs(x) - 1) < 5e-4 ? '' : n3(Math.abs(x));
        terms.push({ neg: x < 0, s: mag + (sym ? (mag ? '\\,' : '') + sym : '') });
      });
      if (!terms.length) return '0';
      return '\\tfrac12\\left(' + terms.map((t, i) => (i === 0 ? (t.neg ? '-' : '') : (t.neg ? '-' : '+')) + t.s).join('') + '\\right)';
    }
    function questionHtml(qq, det) {
      if (qq.kind === 'never') return `${det} never clicks: ${T('\\hat E_{\\mathrm{' + det + '}}=0')}.`;
      const chi = T(ketTex(qq.chi));
      if (qq.kind === 'projector') return `${det} asks: is the photon ${chi}?`;
      if (qq.kind === 'scaled') return `${det} asks: is the photon ${chi}? It clicks for that state with probability ${n4(qq.lmax)} and never for the orthogonal one.`;
      return `${det} clicks most often for ${chi} (probability ${n4(qq.lmax)}) and sometimes for the orthogonal state (${n4(qq.lmin)}).`;
    }
    function gaugeSvg(points) {
      const x = 22, top = 22, bot = 198, Y = (w) => (top + bot) / 2 - (bot - top) / 2 * w;
      let s = `<line class="g-axis" x1="${x}" y1="${top}" x2="${x}" y2="${bot}"/>`;
      for (const w of [1, 0, -1]) s += `<line class="g-axis" x1="${x - 5}" y1="${Y(w)}" x2="${x + 5}" y2="${Y(w)}"/>`;
      s += `<text x="${x + 10}" y="${Y(1) + 4}">+i</text><text x="${x + 10}" y="${Y(0) + 4}">0</text><text x="${x + 10}" y="${Y(-1) + 4}">−i</text><text x="${x - 4}" y="12">w</text>`;
      for (const p of points) {
        const y = f1(Y(p.w));
        if (p.kind === 'src') s += `<circle cx="${x}" cy="${y}" r="5" style="fill:var(--plot-accent)"><title>${esc(p.title)}</title></circle>`;
        else s += `<circle cx="${x}" cy="${y}" r="7" style="fill:none;stroke:var(--plot-${p.kind === 'd1' ? 'primary' : 'secondary'});stroke-width:2.4${p.kind === 'd2' ? ';stroke-dasharray:3 2' : ''}"><title>${esc(p.title)}</title></circle>`;
      }
      return s;
    }
    function renderAsk() {
      const a = M.normApp(app()), ip = M.normImp(imp()), kn = isKnown();
      const ops = M.operators(a, ip);
      const q1 = M.question(ops.E1), q2 = M.question(ops.E2);
      const src = kn ? knownCand() : null;
      const detIdeal = ip.eta === 1 && ip.eps === 0;
      const mounted = a.slots.filter(Boolean);
      const hasPol = mounted.some((el) => el.type === 'pol'), hasPlate = mounted.some((el) => el.type !== 'pol');
      let h = '';
      if (q1.kind === 'projector' && q2.kind === 'projector') h += `<p class="sd-q">This apparatus asks: is the photon ${T(ketTex(q1.chi))}?</p><p>D1 answers yes and D2 answers no.</p>`;
      else h += `<p class="sd-q">${questionHtml(q1, 'D1')}</p><p>${questionHtml(q2, 'D2')}</p>`;
      if (q1.kind !== 'never') h += `<p>${T(uvwTex(q1.uvw))} for the state D1 asks about.</p>`;
      const pIdeal = kn ? M.probabilities(src.rho, a, Object.assign({}, ip, { eta: 1, eps: 0 })).p : null;
      h += `<p>${T('p(\\mathrm{D1})=\\mathrm{Tr}[\\hat E_{\\mathrm{D1}}\\hat\\rho]=' + eTermsTex(q1) + (kn ? '=' + n4(pIdeal) : ''))}</p>`;
      if (!detIdeal) {
        const chi = q1.kind === 'never' ? M.question(ops.E1eff).chi : q1.chi, rc = M.outer(chi);
        const c1 = M.trace(M.mmul(ops.E1eff, rc))[0], c2 = M.trace(M.mmul(ops.E2eff, rc))[0];
        h += `<p>With the detector imperfections, ${T(ketTex(chi))} clicks D1 with probability ${n4(c1)} and D2 with probability ${n4(c2)}.</p>`;
      }
      if (hasPlate && !hasPol) h += `<p>Wave plates are unitary, ${T('J^\\dagger J=\\hat 1')}: they lose no photons and change only which state the cube asks about.</p>`;
      if (!kn) h += `<p>The source stays hidden. Each run estimates one number, ${T('\\mathrm{Tr}[\\hat E_{\\mathrm{D1}}\\hat\\rho]')}; three well-chosen questions fix ${T('u')}, ${T('v')} and ${T('w')}.</p>`;
      q('ask-text').innerHTML = h;

      const series = [
        { id: 'axes', label: 'Axes through the center', role: 'reference', kind: 'line', width: 1, dash: '2 4', points: [[-1, 0], [1, 0], [NaN, NaN], [0, -1], [0, 1]] },
        { id: 'circle', label: 'Pure states: the unit circle', role: 'reference', kind: 'line', width: 1.5, points: CIRCLE },
      ];
      const gauge = [];
      if (q1.kind !== 'never') {
        series.push({ id: 'd1', label: 'D1 asks about this state', role: 'primary', kind: 'line', width: 2.5, points: ring(q1.uvw.u, q1.uvw.v, 0.09) });
        gauge.push({ kind: 'd1', w: q1.uvw.w, title: 'D1 asks about this state' });
      }
      if (q2.kind !== 'never') {
        series.push({ id: 'd2', label: 'D2 asks about this state (dashed)', role: 'secondary', kind: 'line', width: 2.5, dash: '4 3', points: ring(q2.uvw.u, q2.uvw.v, 0.09) });
        gauge.push({ kind: 'd2', w: q2.uvw.w, title: 'D2 asks about this state' });
      }
      if (kn) {
        const d = M.describe(src.rho);
        series.push({ id: 'source', label: 'The source', role: 'accent', kind: 'scatter', width: 3.5, points: [[d.u, d.v]] });
        gauge.push({ kind: 'src', w: d.w, title: 'The source' });
      }
      disk.update(series, [
        { type: 'label', x: 1.04, y: 0.12, text: 'H', role: 'reference' },
        { type: 'label', x: -1.22, y: 0.12, text: 'V', role: 'reference' },
        { type: 'label', x: 0.03, y: 1.2, text: '+', role: 'reference' },
        { type: 'label', x: 0.03, y: -0.98, text: '−', role: 'reference' },
      ]);
      const gEl = q('gauge');
      gEl.innerHTML = gaugeSvg(gauge);
      gEl.setAttribute('aria-label', 'The third number w: ' + gauge.map((p) => p.title + ' ' + n3(p.w)).join('; '));
      return { ops, q1, q2 };
    }

    /* ---------- Runs: chart and log ---------- */
    function renderRuns() {
      const ex = exps(), N = ex.length, last = Math.max(6, N);
      const d1 = [], d2 = [], w1 = [], w2 = [], exact = [], guess = [];
      const cap = 0.07, off = 0.13;
      const whisker = (arr, x, f, sg) => {
        const lo = Math.max(0, f - sg), hi = Math.min(1, f + sg);
        arr.push([x, lo], [x, hi], [NaN, NaN], [x - cap, lo], [x + cap, lo], [NaN, NaN], [x - cap, hi], [x + cap, hi], [NaN, NaN]);
      };
      const revealed = !isKnown() && g.guessed;
      const wrong = revealed && g.guess && g.guess.id !== g.hidden.id && !M.sameState(g.guess.rho, g.hidden.rho);
      ex.forEach((e, i) => {
        const x = i + 1, f1v = Math.min(1, e.k1 / e.n), f2v = Math.min(1, e.k2 / e.n);
        d1.push([x - off, f1v]); d2.push([x + off, f2v]);
        whisker(w1, x - off, f1v, M.sigmaObserved(e.k1, e.n));
        whisker(w2, x + off, f2v, M.sigmaObserved(e.k2, e.n));
        if (revealed) {
          const ph = M.expectedFraction(g.hidden.rho, e.app, e.imp, e.n).p;
          exact.push([x - 0.36, ph], [x + 0.1, ph], [NaN, NaN]);
          if (wrong) { const pg = M.expectedFraction(g.guess.rho, e.app, e.imp, e.n).p; guess.push([x - 0.36, pg], [x + 0.1, pg], [NaN, NaN]); }
        }
      });
      const series = [{ id: 'half', label: 'One half', role: 'reference', kind: 'line', width: 1, dash: '3 5', points: [[0.5, 0.5], [last + 0.5, 0.5]] }];
      if (N) {
        series.push(
          { id: 'd1', label: 'D1 fraction', role: 'primary', kind: 'scatter', width: 3, points: d1 },
          { id: 'd1-spread', label: 'D1, one standard deviation', role: 'primary', kind: 'line', width: 1.5, points: w1 },
          { id: 'd2', label: 'D2 fraction', role: 'secondary', kind: 'scatter', width: 3, points: d2 },
          { id: 'd2-spread', label: 'D2, one standard deviation', role: 'secondary', kind: 'line', width: 1.5, points: w2 });
      }
      if (exact.length) series.push({ id: 'exact', label: 'Exact D1 fraction of the hidden source', role: 'accent', kind: 'line', width: 3, points: exact });
      if (guess.length) series.push({ id: 'guess', label: 'D1 fraction your guess predicts (dashed)', role: 'warning', kind: 'line', width: 2.5, dash: '4 3', points: guess });
      runsPlot.update(series, N ? [] : [{ type: 'label', x: 1, y: 0.62, text: 'No runs yet: press Send photons', role: 'reference' }]);

      if (!N) { q('log').innerHTML = ''; return; }
      const dec = (n) => (n >= 1000 ? 4 : n >= 100 ? 3 : 2);
      const rows = ex.map((e, i) => {
        const it = impText(e.imp);
        return `<tr><td>${i + 1}</td><td>${esc(appText(e.app))}${it ? `<span class="sd-sub">${esc(it)}</span>` : ''}${e.sourceId ? `<span class="sd-sub">source ${esc(M.candidate(e.sourceId).label)}</span>` : ''}</td><td>${count(e.n)}</td><td>${count(e.k1)}<span class="sd-sub">${(e.k1 / e.n).toFixed(dec(e.n))}</span></td><td>${count(e.k2)}<span class="sd-sub">${(e.k2 / e.n).toFixed(dec(e.n))}</span></td></tr>`;
      }).join('');
      q('log').innerHTML = `<table><thead><tr><th scope="col">Run</th><th scope="col">Apparatus</th><th scope="col">Sent</th><th scope="col">D1 clicks</th><th scope="col">D2 clicks</th></tr></thead><tbody>${rows}</tbody></table>`;
    }

    /* ---------- Guess, reveal and analysis ---------- */
    function buildChoices() {
      const p = pool();
      q('pool-note').textContent = `The hidden source is one of these ${p.length} candidates. Run at least one experiment, then pick one.`;
      q('choices').innerHTML = p.map((c) => `<label><input type="radio" name="${uid}-cand" value="${c.id}"><span>${T(c.tex)}<span class="sd-sub">${textHTML(c.prep)}</span></span></label>`).join('');
    }
    const picked = () => q('choices').querySelector('input:checked');
    function renderGuess() {
      const kn = isKnown();
      q('guess').hidden = kn;
      newRoundButton.hidden = kn;
      runButton.disabled = !kn && g.guessed;
      const pk = picked();
      submitButton.disabled = g.guessed || g.experiments.length === 0 || !pk;
      q('hint').textContent = g.guessed ? 'Press New hidden source for the next round.' : g.experiments.length === 0 ? 'Send photons at least once before you guess.' : pk ? '' : 'Pick a candidate when you are ready, or keep measuring.';
      q('choices').querySelectorAll('input').forEach((r) => { r.disabled = g.guessed; });
    }
    function submitGuess() {
      const pk = picked();
      if (!pk || g.guessed || !g.experiments.length) return;
      g.guessed = true;
      const guess = M.candidate(pk.value), hidden = g.hidden;
      g.guess = guess;
      const exact = guess.id === hidden.id, twin = !exact && M.sameState(guess.rho, hidden.rho);
      score.rounds += 1;
      if (exact || twin) score.correct += 1;
      const d = M.describe(hidden.rho);
      const twins = M.twinsOf(hidden, pool());
      const cls = exact ? 'ok' : twin ? 'warn' : 'bad';
      const head = exact ? 'Correct.' : twin ? 'Correct, with a twist.' : 'Not this one.';
      let body = `The source was ${T(hidden.tex)} (${textHTML(hidden.prep)}).`;
      if (twin) body += ` You named ${T(guess.tex)}. The two preparations have the same density matrix, so no apparatus can tell them apart, and either answer is right.`;
      if (!exact && !twin) body += ` You named ${T(guess.tex)}. The run chart and the table below show where its predictions part from the data.`;
      if (exact && twins.length) body += ` ${twins.map((t) => T(t.tex)).join(' and ')} ${twins.length > 1 ? 'have' : 'has'} the same density matrix and would have been equally right.`;
      const used = g.experiments.reduce((s, e) => s + e.n, 0);
      const near = M.nearestRival(hidden, pool());
      let budget = `Photons used: <b>${count(used)}</b>.`;
      if (near) budget += ` To tell ${T(hidden.tex)} from its closest rival here, ${T(near.cand.tex)}, the best single question is “is the photon ${T(ketTex(near.budget.chi))}?”. About <b>${count(near.budget.n)}</b> photon${near.budget.n === 1 ? '' : 's'} on that question separate their D1 fractions by three standard deviations.`;
      const rows = g.experiments.map((e, i) => {
        const hx = M.expectedFraction(hidden.rho, e.app, e.imp, e.n), gp = exact ? null : M.expectedFraction(guess.rho, e.app, e.imp, e.n).p, fo = e.k1 / e.n;
        return `<tr><td>${i + 1}</td><td>${esc(appText(e.app))}${impText(e.imp) ? `<span class="sd-sub">${esc(impText(e.imp))}</span>` : ''}</td><td>${count(e.n)}</td><td>${n4(fo)}</td><td>${n4(hx.p)}<span class="sd-sub">± ${n4(hx.sigma)}</span></td>${exact ? '' : `<td class="${Math.abs(gp - hx.p) > 1e-9 ? 'sd-bad' : ''}">${n4(gp)}</td>`}</tr>`;
      }).join('');
      q('result').innerHTML = `<div class="sd-result ${cls}"><h5>${head}</h5><p>${body}</p>
        <div class="sd-eq">${S$('\\hat\\rho=' + matTex(hidden.rho))}<span class="sd-small">${T(uvwTex(d))}, purity ${T('\\mathrm{Tr}\\,\\hat\\rho^2=\\tfrac12(1+u^2+v^2+w^2)=' + n4(d.purity))} (${d.purity > 0.9995 ? 'pure' : 'mixed'})</span></div>
        <p class="sd-budget">${budget}</p>
        <div class="table-wrap"><table><thead><tr><th scope="col">Run</th><th scope="col">Apparatus</th><th scope="col">Sent</th><th scope="col">Observed D1 fraction</th><th scope="col">Exact, with its spread</th>${exact ? '' : '<th scope="col">Your guess predicts</th>'}</tr></thead><tbody>${rows}</tbody></table></div></div>`;
      renderAnalysis(true);
      renderAll();
    }
    function renderAnalysis(force) {
      const box = q('show-analysis');
      if (!box.checked && !force) { q('analysis').innerHTML = ''; return; }
      if (!g.experiments.length) { q('analysis').innerHTML = '<p class="sd-small sd-muted">The list appears after the first run.</p>'; return; }
      const cands = pool().map((c) => ({ c, ll: M.logLikelihood(c.rho, g.experiments) }));
      const best = Math.max(...cands.map((x) => x.ll));
      cands.sort((x, y) => y.ll - x.ll);
      const rows = cands.map(({ c, ll }) => {
        const gap = best - ll;
        const verdict = gap < 2 ? '<span class="sd-ok">fits</span>' : gap < 6 ? 'unlikely' : '<span class="sd-bad">ruled out</span>';
        return `<tr><td>${T(c.tex)}</td><td class="sd-small sd-muted">${textHTML(c.prep)}</td><td>${gap < 0.05 ? '0' : '−' + gap.toFixed(1)}</td><td>${verdict}</td></tr>`;
      }).join('');
      q('analysis').innerHTML = `<h4 class="sd-h" style="margin-left:0">Which candidates fit the data so far</h4>
        <div class="table-wrap"><table><thead><tr><th scope="col">Candidate</th><th scope="col">Preparation</th><th scope="col">Log-likelihood minus the best</th><th scope="col">Verdict</th></tr></thead><tbody>${rows}</tbody></table></div>
        <p class="sd-small sd-muted">Each run is a multinomial draw over D1, D2 and no click. A gap of 2 in log-likelihood is a likelihood ratio of about 7; a gap of 6, about 400. Candidates with the same density matrix always tie.</p>`;
    }

    /* ---------- What the apparatus computes ---------- */
    function renderCompute(ops) {
      const a = M.normApp(app()), ip = M.normImp(imp()), kn = isKnown(), src = kn ? knownCand() : null;
      const detIdeal = ip.eta === 1 && ip.eps === 0;
      const mounted = a.slots.map((el, k) => ({ el, k })).filter((x) => x.el);
      const hasPol = mounted.some((x) => x.el.type === 'pol');
      let h = '<h5>Along the beam</h5><div class="sd-beamline">';
      h += `<div class="sd-el"><div class="sd-el-hd"><span class="sd-tag">source</span><b>${kn ? T(src.tex) : 'hidden'}</b></div><div class="sd-eq">${kn ? S$('\\hat\\rho=' + matTex(src.rho)) : S$('\\hat\\rho=\\tfrac12\\begin{pmatrix}1+u&v-iw\\\\v+iw&1-u\\end{pmatrix}') + '<span class="sd-small sd-muted">with ' + T('u') + ', ' + T('v') + ' and ' + T('w') + ' unknown</span>'}</div></div>`;
      mounted.forEach(({ el, k }) => {
        const J = M.elementMatrix(el, ip), sub = 'J_{' + (k + 1) + '}';
        let sym;
        if (el.type === 'pol') sym = `${sub}=|${texDeg(el.angle)}\\rangle\\langle ${texDeg(el.angle)}|`;
        else {
          const base = el.type === 'qwp' ? 90 : 180;
          const ph = ip.dRet !== 0 ? `e^{i\\,${degStr(base + ip.dRet)}^\\circ}` : (el.type === 'qwp' ? 'e^{i\\pi/2}' : 'e^{i\\pi}');
          sym = `${sub}=R(${texDeg(el.angle)})\\begin{pmatrix}1&0\\\\0&${ph}\\end{pmatrix}R(-${texDeg(el.angle)})`;
        }
        const what = el.type === 'pol' ? 'pass axis' : 'fast axis';
        h += `<div class="sd-sep" aria-hidden="true">↓</div><div class="sd-el"><div class="sd-el-hd"><span class="sd-tag">slot ${k + 1}</span><b>${ELN[el.type].long}</b>${what} ${fmtDeg(el.angle)}</div><div class="sd-eq">${S$(sym)}${S$('=' + matTex(J))}</div></div>`;
      });
      h += `<div class="sd-sep" aria-hidden="true">↓</div><div class="sd-el"><div class="sd-el-hd"><span class="sd-tag">cube</span><b>polarizing beam splitter</b>${T('\\theta=' + texDeg(a.theta))}</div>
        <div class="sd-eq">${S$('\\hat P_\\theta=|' + texDeg(a.theta) + '\\rangle\\langle ' + texDeg(a.theta) + '|=' + matTex(ops.P1))}<span class="sd-small sd-muted">to D1</span></div>
        <div class="sd-eq">${S$('\\hat P_\\theta^{\\perp}=|' + texDeg(a.theta + 90) + '\\rangle\\langle ' + texDeg(a.theta + 90) + '|=' + matTex(ops.P2))}<span class="sd-small sd-muted">to D2</span></div></div></div>`;
      h += '<h5>Combined</h5>';
      if (mounted.length) {
        const prod = mounted.slice().reverse().map(({ k }) => 'J_{' + (k + 1) + '}').join('');
        h += `<div class="sd-eq">${S$('J=' + prod + '=' + matTex(ops.J))}</div>`;
        if (mounted.length > 1) h += `<p class="sd-small sd-muted">The beam meets slot ${mounted[0].k + 1} first, so its matrix stands on the right.</p>`;
      } else h += `<div class="sd-eq">${S$('J=\\hat 1')}<span class="sd-small sd-muted">no optics before the cube</span></div>`;
      h += `<div class="sd-eq">${S$('p(\\mathrm{D1})=\\mathrm{Tr}[\\hat P_\\theta J\\hat\\rho J^\\dagger]=\\mathrm{Tr}[\\hat E_{\\mathrm{D1}}\\hat\\rho]')}</div>`;
      h += `<div class="sd-eq">${S$('\\hat E_{\\mathrm{D1}}=J^\\dagger\\hat P_\\theta J=' + matTex(ops.E1))}</div>`;
      h += `<div class="sd-eq">${S$('\\hat E_{\\mathrm{D2}}=J^\\dagger\\hat P_\\theta^{\\perp}J=' + matTex(ops.E2))}</div>`;
      if (ops.complete) h += `<p class="sd-note">${T('\\hat E_{\\mathrm{D1}}+\\hat E_{\\mathrm{D2}}=\\hat 1')}: every photon reaches one of the two detectors.</p>`;
      else {
        const loss = kn ? M.probabilities(src.rho, a, Object.assign({}, ip, { eta: 1, eps: 0 })).absorbed : null;
        h += `<div class="sd-note loss">${T('\\hat E_{\\mathrm{D1}}+\\hat E_{\\mathrm{D2}}=J^\\dagger J=' + matTex(ops.sum) + '\\neq\\hat 1')}. The polarizer absorbs photons, so the D1 and D2 counts fall short of the photons sent. The photon is lost with probability ${T('\\mathrm{Tr}[(\\hat 1-J^\\dagger J)\\hat\\rho]')}${kn ? ', ' + n4(loss) + ' for this source.' : ', which depends on the source.'}</div>`;
      }
      if (!M.isIdeal(ip)) {
        let t = '<b>Imperfect hardware.</b> ';
        if (!detIdeal) {
          t += `Detector efficiency ${T('\\eta=' + ip.eta.toFixed(2))} and cube leakage ${T('\\varepsilon=' + ip.eps.toFixed(3))} replace the two operators by`;
          t += `<div class="sd-eq">${S$('\\tilde E_{\\mathrm{D1}}=\\eta[(1-\\varepsilon)\\hat E_{\\mathrm{D1}}+\\varepsilon\\hat E_{\\mathrm{D2}}]=' + matTex(ops.E1eff))}</div>`;
          t += `<div class="sd-eq">${S$('\\tilde E_{\\mathrm{D2}}=\\eta[(1-\\varepsilon)\\hat E_{\\mathrm{D2}}+\\varepsilon\\hat E_{\\mathrm{D1}}]=' + matTex(ops.E2eff))}</div>`;
          t += `so ${T('p_1=\\eta[(1-\\varepsilon)p+\\varepsilon q]')} and ${T('p_2=\\eta[(1-\\varepsilon)q+\\varepsilon p]')}, with ${T('p=\\mathrm{Tr}[\\hat E_{\\mathrm{D1}}\\hat\\rho]')} and ${T('q=\\mathrm{Tr}[\\hat E_{\\mathrm{D2}}\\hat\\rho]')}${hasPol ? '' : ' (here ' + T('q=1-p') + ')'}. `;
        }
        if (ip.dark !== 0) t += `Dark counts add to each detector a Poisson number with mean ${T((ip.dark / 1000).toFixed(4) + '\\,n')} for ${T('n')} photons sent, whatever the source. `;
        if (ip.dRet !== 0) t += `Every wave plate's phase delay is off by ${fmtDeg(ip.dRet)}; the matrices above include it.`;
        h += `<div class="sd-note imp">${t}</div>`;
      }
      if (kn) {
        const stg = M.stages(src.rho, a, ip), pr = M.probabilities(src.rho, a, ip);
        h += `<h5>The state along the beam</h5><div class="table-wrap"><table><thead><tr><th scope="col">After</th><th scope="col">${T('\\hat\\rho')}, not renormalized</th><th scope="col">Trace</th><th scope="col">${T('(u,v,w)')} of ${T('\\hat\\rho')} over its trace</th></tr></thead><tbody>`;
        stg.forEach((st) => {
          const where = st.slot === -1 ? 'the source' : st.slot === 'D1' ? 'the cube, to D1' : st.slot === 'D2' ? 'the cube, to D2' : `slot ${st.slot + 1} (${ELN[st.el.type].short})`;
          const dd = M.describe(st.rho);
          h += `<tr><td class="sd-small">${where}</td><td>${T(matTex(st.rho))}</td><td>${n3(st.tr)}</td><td class="sd-small">${st.tr < 1e-6 ? 'no light' : uvwText(dd)}</td></tr>`;
        });
        h += '</tbody></table></div>';
        const dk = ip.dark / 1000;
        h += `<div class="sd-probs"><div><span>${T('p(\\mathrm{D1})')}</span><strong>${n4(pr.p1)}</strong></div><div><span>${T('p(\\mathrm{D2})')}</span><strong>${n4(pr.p2)}</strong></div><div><span>lost</span><strong>${n4(pr.loss)}</strong></div></div>`;
        if (dk > 0) h += `<p class="sd-small sd-muted">Expected clicks per photon sent, dark counts included: D1 ${n4(pr.p1 + dk)}, D2 ${n4(pr.p2 + dk)}.</p>`;
      }
      q('compute-body').innerHTML = h;
    }

    /* ---------- Status, goal, readouts ---------- */
    function renderGoal() {
      q('goal').innerHTML = isKnown()
        ? textHTML('Known source: choose a source and watch each element act on it, with $\\hat\\rho$ after every element and the exact probabilities at the detectors.')
        : textHTML('Level ' + level() + ', ' + M.LEVELS[level() - 1].name.toLowerCase() + '. ' + M.LEVELS[level() - 1].goal);
    }
    function renderStatus() {
      const ex = exps(), used = ex.reduce((s, e) => s + e.n, 0);
      const parts = isKnown()
        ? [['Known source', knownCand().label], ['Runs', ex.length], ['Photons used', count(used)]]
        : [['Round', g.round], ['Runs', ex.length], ['Photons used', count(used)], ['Score', score.correct + ' of ' + score.rounds]];
      q('status').innerHTML = parts.map(([k, v]) => `<span>${k} <b>${esc(v)}</b></span>`).join('');
      q('seed').textContent = 'Round seed ' + g.seed;
      return used;
    }
    function renderReadouts(info) {
      const kn = isKnown(), used = exps().reduce((s, e) => s + e.n, 0);
      const items = [];
      if (info.q1.kind === 'never') items.push({ label: 'D1 asks about', value: 'nothing: D1 never clicks' });
      else {
        items.push({ label: 'D1 asks about $|\\chi\\rangle$', value: '$' + ketTex(info.q1.chi) + '$' });
        items.push({ label: '$(u,v,w)$ of $|\\chi\\rangle$', value: uvwText(info.q1.uvw) });
      }
      if (kn) {
        const pr = M.probabilities(knownCand().rho, app(), imp());
        items.push({ label: '$p(\\mathrm{D1})$', value: pr.p1, format: 'fixed', digits: 4 });
        items.push({ label: '$p(\\mathrm{D2})$', value: pr.p2, format: 'fixed', digits: 4 });
      }
      items.push({ label: 'Photons used', value: count(used) });
      if (!kn) items.push({ label: 'Score', value: score.correct + ' of ' + score.rounds });
      ctx.readouts(layout.readouts, items);
    }
    function renderAll() {
      renderGoal();
      renderTable();
      const info = renderAsk();
      renderRuns();
      renderGuess();
      renderCompute(info.ops);
      renderStatus();
      renderReadouts(info);
    }

    /* ---------- Photons: counters and animation ---------- */
    const anim = { timer: 0, tick: 0, finish: null };
    const reduceMotion = () => { try { return !!(doc.defaultView && doc.defaultView.matchMedia && doc.defaultView.matchMedia('(prefers-reduced-motion: reduce)').matches); } catch (err) { return false; } };
    const later = (fn) => setTimeout(() => fn(performance.now()), 16);
    function setCounter(ch, v) { sq('cnt' + ch).textContent = String(v); }
    function finishAnimation() { if (anim.finish) anim.finish(); }
    function resetCounters() {
      finishAnimation();
      setCounter(1, 0); setCounter(2, 0);
      sq('lamp1').classList.remove('lit'); sq('lamp2').classList.remove('lit');
      sq('flash1').setAttribute('opacity', '0'); sq('flash2').setAttribute('opacity', '0');
      sq('cnt-info').textContent = 'no run yet';
      layer('photons').innerHTML = '';
      layer('beam').classList.remove('pulse');
    }
    const litLevel = (k, kmax) => (k > 0 ? (0.35 + 0.65 * k / Math.max(1, kmax)).toFixed(3) : '0');
    function finalDisplay(e) {
      setCounter(1, e.k1); setCounter(2, e.k2);
      sq('lamp1').classList.toggle('lit', e.k1 > 0); sq('lamp2').classList.toggle('lit', e.k2 > 0);
      const km = Math.max(e.k1, e.k2);
      sq('flash1').setAttribute('opacity', litLevel(e.k1, km)); sq('flash2').setAttribute('opacity', litLevel(e.k2, km));
      layer('beam').classList.remove('pulse');
    }
    function photonPath(f) {
      const by = G.by;
      if (f.fate === 'absorbed') return [[G.src, by], [G.slotX[f.slot], by]];
      if (f.fate === 'D1' || (f.fate === 'missed' && f.port === 1)) return [[G.src, by], [G.cubeX, by], [G.d1X, by]];
      return [[G.src, by], [G.cubeX, by], [G.cubeX, G.d2Y]];
    }
    function animateRun(e) {
      finishAnimation();
      const r = e.run, n = e.n;
      sq('cnt-info').textContent = 'sent ' + count(n) + (M.normImp(e.imp).dark === 0 ? ', no click ' + count(n - e.k1 - e.k2) : '');
      let done = false;
      const finish = () => { if (done) return; done = true; clearTimeout(anim.tick); clearTimeout(anim.timer); anim.finish = null; finalDisplay(e); };
      anim.finish = finish;
      layer('photons').innerHTML = '';
      if (reduceMotion()) { finish(); return; }
      setCounter(1, 0); setCounter(2, 0);
      sq('lamp1').classList.remove('lit'); sq('lamp2').classList.remove('lit');
      sq('flash1').setAttribute('opacity', '0'); sq('flash2').setAttribute('opacity', '0');
      const t0 = performance.now();
      if (r.fates && n <= 10) {
        // Single photons: each dot flies to where that photon ended.
        const stagger = 70, speed = 1.15; // ms between photons; table units per ms
        const dots = r.fates.map((f, i) => {
          const P = photonPath(f);
          const lens = P.slice(1).map((p, j) => Math.hypot(p[0] - P[j][0], p[1] - P[j][1]));
          const total = lens.reduce((s, x) => s + x, 0);
          const c = doc.createElementNS(NS, 'circle');
          c.setAttribute('r', '5'); c.setAttribute('class', 'photon'); c.setAttribute('opacity', '0');
          layer('photons').appendChild(c);
          return { f, P, lens, total, c, start: i * stagger, dur: total / speed, arrived: false };
        });
        anim.timer = setTimeout(finish, Math.max(...dots.map((d) => d.start + d.dur)) + 700);
        let c1 = 0, c2 = 0;
        const step = (now) => {
          const t = now - t0;
          let alive = false;
          for (const d of dots) {
            const tt = t - d.start;
            if (tt < 0) { alive = true; continue; }
            if (tt < d.dur) {
              alive = true;
              let s = tt * speed, j = 0;
              while (j < d.lens.length - 1 && s > d.lens[j]) { s -= d.lens[j]; j++; }
              const fr = Math.min(1, s / d.lens[j]);
              d.c.setAttribute('cx', f1(d.P[j][0] + (d.P[j + 1][0] - d.P[j][0]) * fr));
              d.c.setAttribute('cy', f1(d.P[j][1] + (d.P[j + 1][1] - d.P[j][1]) * fr));
              d.c.setAttribute('opacity', '1');
            } else if (!d.arrived) {
              d.arrived = true;
              const end = d.P[d.P.length - 1];
              if (d.f.fate === 'D1') { c1++; setCounter(1, c1); sq('flash1').setAttribute('opacity', '1'); sq('lamp1').classList.add('lit'); }
              else if (d.f.fate === 'D2') { c2++; setCounter(2, c2); sq('flash2').setAttribute('opacity', '1'); sq('lamp2').classList.add('lit'); }
              else if (d.f.fate === 'absorbed') {
                const mark = doc.createElementNS(NS, 'circle');
                mark.setAttribute('cx', end[0]); mark.setAttribute('cy', end[1]); mark.setAttribute('r', '9'); mark.setAttribute('class', 'absorb');
                layer('photons').appendChild(mark);
              }
              d.c.setAttribute('opacity', '0');
            } else if (tt < d.dur + 260) alive = true;
          }
          if (alive) anim.tick = later(step); else finish();
        };
        anim.tick = later(step);
      } else {
        // Many photons: the beam brightens briefly and the counters count up.
        layer('beam').classList.add('pulse');
        const dur = 450;
        anim.timer = setTimeout(finish, dur + 400);
        sq('lamp1').classList.toggle('lit', e.k1 > 0); sq('lamp2').classList.toggle('lit', e.k2 > 0);
        const step = (now) => {
          const x = Math.min(1, Math.max(0, (now - t0) / dur)), ease = 1 - Math.pow(1 - x, 3);
          setCounter(1, Math.round(e.k1 * ease)); setCounter(2, Math.round(e.k2 * ease));
          sq('flash1').setAttribute('opacity', e.k1 > 0 ? String(Math.min(1, 0.4 + ease)) : '0');
          sq('flash2').setAttribute('opacity', e.k2 > 0 ? String(Math.min(1, 0.4 + ease)) : '0');
          if (x < 1) anim.tick = later(step); else finish();
        };
        anim.tick = later(step);
      }
    }
    function runExperiment() {
      let rho, random;
      if (!isKnown()) { if (g.guessed) return; rho = g.hidden.rho; random = g.random; }
      else { rho = knownCand().rho; random = known.random; }
      const n = Number(values.nphot) || 100;
      const a = clone(M.normApp(app())), ip = Object.assign({}, imp());
      const r = M.sampleRun(rho, a, ip, n, random);
      const e = { app: a, imp: ip, n, k1: r.k1, k2: r.k2, run: r, sourceId: isKnown() ? values.source : null };
      exps().push(e);
      renderRuns(); renderGuess(); renderStatus();
      renderReadouts({ q1: M.question(M.operators(a, ip).E1) });
      if (!isKnown() && q('show-analysis').checked) renderAnalysis();
      animateRun(e);
    }

    /* ---------- Events ---------- */
    q('choices').addEventListener('change', renderGuess);
    q('show-analysis').addEventListener('change', () => renderAnalysis());
    function select(target) {
      if (selected === target) return;
      selected = target;
      renderTable();
    }
    const focusTarget = (target) => { const el = svg.querySelector(`[data-target="${target}"]`); if (el && el.focus) el.focus({ preventScroll: true }); };
    const slotEmpty = (target) => target !== 'cube' && !app().slots[Number(target.slice(4))];
    function focusElementKnob(target) {
      const el = doc.getElementById(uid + '-s' + (Number(target.slice(4)) + 1));
      if (el && el.focus) el.focus();
    }
    function setAngle(target, deg) {
      if (!Number.isFinite(deg)) return;
      ctx.state.set(angleParam(target), Math.min(180, Math.max(0, deg)));
    }
    let drag = null;
    function onPointerDown(ev) {
      const grp = ev.target.closest && ev.target.closest('[data-target]');
      if (!grp) return;
      const target = grp.dataset.target;
      select(target);
      if (slotEmpty(target)) { focusElementKnob(target); return; }
      const cx = target === 'cube' ? G.cubeX : G.slotX[Number(target.slice(4))];
      drag = { target, cx, cy: G.by, x0: ev.clientX, y0: ev.clientY, moved: false, id: ev.pointerId };
      try { svg.setPointerCapture(ev.pointerId); } catch (err) { /* capture is optional */ }
      ev.preventDefault();
    }
    function onPointerMove(ev) {
      if (!drag || ev.pointerId !== drag.id) return;
      if (!drag.moved && Math.hypot(ev.clientX - drag.x0, ev.clientY - drag.y0) < 4) return;
      drag.moved = true;
      const m = svg.getScreenCTM();
      if (!m) return;
      const p = new DOMPoint(ev.clientX, ev.clientY).matrixTransform(m.inverse());
      let deg = Math.atan2(drag.cy - p.y, p.x - drag.cx) * 180 / Math.PI;
      deg = ((deg % 180) + 180) % 180;
      setAngle(drag.target, Math.round(deg * 2) / 2);
    }
    function onPointerUp(ev) {
      if (drag && ev.pointerId === drag.id) { const t = drag.target; drag = null; focusTarget(t); }
    }
    function onKeyDown(ev) {
      const grp = ev.target.closest && ev.target.closest('[data-target]');
      if (!grp) return;
      const target = grp.dataset.target;
      if (ev.key === 'Enter' || ev.key === ' ') {
        ev.preventDefault();
        select(target);
        if (slotEmpty(target)) focusElementKnob(target); else focusTarget(target);
        return;
      }
      const dir = { ArrowRight: 1, ArrowUp: 1, ArrowLeft: -1, ArrowDown: -1 }[ev.key];
      if (!dir || slotEmpty(target)) return;
      ev.preventDefault();
      select(target);
      const current = Number(ctx.state.get(angleParam(target))) || 0;
      setAngle(target, ((current + dir * (ev.shiftKey ? 5 : 0.5)) % 180 + 180) % 180);
      focusTarget(target);
    }
    svg.addEventListener('pointerdown', onPointerDown);
    svg.addEventListener('pointermove', onPointerMove);
    svg.addEventListener('pointerup', onPointerUp);
    svg.addEventListener('pointercancel', onPointerUp);
    svg.addEventListener('keydown', onKeyDown);

    /* ---------- State changes from the knobs and presets ---------- */
    function onState(next) {
      const prev = values;
      values = next || ctx.state.all();
      if (prev.level !== values.level) newRound();
      if (prev.mode !== values.mode) resetCounters();
      if (prev.source !== values.source) { known.experiments = []; if (isKnown()) resetCounters(); }
      if (selected !== 'cube' && !app().slots[Number(selected.slice(4))] && prev['s' + (Number(selected.slice(4)) + 1)] !== values['s' + (Number(selected.slice(4)) + 1)]) selected = 'cube';
      renderAll();
    }

    buildStatic();
    newRound();
    renderAll();
    const unsubscribe = ctx.state.onChange(onState);
    return {
      destroy() {
        unsubscribe();
        finishAnimation();
        svg.removeEventListener('pointerdown', onPointerDown);
        svg.removeEventListener('pointermove', onPointerMove);
        svg.removeEventListener('pointerup', onPointerUp);
        svg.removeEventListener('pointercancel', onPointerUp);
        svg.removeEventListener('keydown', onKeyDown);
      },
    };
  });
})();

}).call(window);
