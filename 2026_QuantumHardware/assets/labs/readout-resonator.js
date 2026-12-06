/* readout-resonator: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['readout-resonator'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // A readout resonator between two lines, in the course's sign: a signal varies as e^{-i omega t}, a capacitor has
  // the admittance -i omega C and the impedance i/(omega C), an inductor the admittance i/(omega L).
  //
  // The second circuit of the module: an LC circuit (L, C) joined through C_c1 to node 1 of a resonator of length d,
  // at the distance x from its left end; the section of length x runs from node 1 to node 2 and the section of
  // length d - x from node 1 to node 3; node 2 is joined through C_c2 to line 1 and node 3 through C_c3 to line 2,
  // with C_c2 = C_c3 = C_c. Fixed: C = 100 fF, Z0 = 50 ohm, d = 20 mm, v = 2e8 m/s.
  //
  //   admittance at node 1 (the note before the lab):
  //     Y = Y'_LC + Y_end(phi_1) + Y_end(phi_2),   phi_1 = omega x/v,  phi_2 = omega (d - x)/v
  //     Y'_LC = (i/(omega C_c1) + 1/(-i omega C + i/(omega L)))^{-1} = Q/P
  //     Y_end(phi) = (1/Z0) (Z0 Y_out cos phi - i sin phi)/(cos phi - i Z0 Y_out sin phi),  Y_out = (i/(omega C_c) + Z0)^{-1}
  //   modes: the zeros of F = P D_1 D_2 Y, finite where Y has a pole, computed in the scaled form
  //     F_2 = g^2 F = Q Dt_1 Dt_2 + P (Nt_1 Dt_2 + Nt_2 Dt_1),
  //     Q = i omega C_c1 (1 - omega^2 L C),  P = omega^2 L (C + C_c1) - 1,  g = i + omega C_c Z0,
  //     Dt_k = g cos phi_k - i omega C_c Z0 sin phi_k,  Nt_k = (omega C_c Z0 cos phi_k - i g sin phi_k)/Z0
  //   the solver: Newton's method in complex omega on F_2, damped (each step at most a quarter of the mode spacing
  //     2 pi v/2d) and deflated (every root found, omega = 0 and each mirror root -conj(omega) divided out), with a
  //     central-difference derivative, seeded at omega_s = 1/sqrt(L (C + C_c1)) and then at 2 pi n v/2d, each root
  //     polished on F_2; the number of zeros counted by the winding of F_2 around the rectangle
  //     0.5 <= Re f <= 22.5 GHz, -4 <= Im f <= 1 GHz; if the count exceeds the roots found, seeds from a scan of
  //     |F_2| divided by the found roots along Im f = -1 MHz
  //   the LC mode: the mode nearest Omega, the zero of Im Y_a with C_eff > 0 nearest omega_s/2 pi within 10
  //     percent, Y_a = -i omega C + i/(omega L) + Y_env, Y_env = (i/(omega C_c1) + 1/(Y_end(phi_1) + Y_end(phi_2)))^{-1},
  //     C_eff = -(1/2) d Im Y_a/d omega at Omega by a central difference, the first-order width Re Y_env(Omega)/C_eff
  //   the scattering matrix by the route of the second example's impedance matrix: the 3x3 admittance matrix of the
  //     two sections and the LC branch at nodes 1 to 3, its inverse cropped to nodes 2 and 3 (a 2x2 block), plus
  //     diag(i/(omega C_c2), i/(omega C_c3)), then S = (Z/Z0 + 1)^{-1} (Z/Z0 - 1); within 1e-9 relative of omega_s,
  //     where the branch of C_c1 and the LC pair is a series short, node 1 is grounded: S_21 = 0, and S_11 and S_22
  //     are those of the two sections shorted at node 1
  //
  // Frequencies are f = omega/2 pi in GHz; a complex frequency z = Re f + i Im f is held in GHz and a width
  // kappa/2 pi = -2 Im f in Hz. Pure arithmetic: no DOM, no storage, no randomness; no NaN or infinite value
  // reaches a readout, and every plotted value is finite.

  const MINUS = '−';
  const LAB = 'readout-resonator';

  // The fixed circuit, in the units of the names
  const C_FF = 100;
  const Z0_OHM = 50;
  const D_MM = 20;
  const V_MPS = 2e8;

  // The controls: ranges and steps
  const L_RANGE_NH = [0.8, 12];
  const L_STEP_NH = 0.01;
  const CC1_RANGE_FF = [2, 60];
  const CC1_STEP_FF = 0.5;
  const X_RANGE_MM = [0.25, 10];
  const X_STEP_MM = 0.05;
  const CC_RANGE_FF = [2, 40];
  const CC_STEP_FF = 0.5;
  const SPAN_RANGE_GHZ = [6, 20];
  const SPAN_STEP_GHZ = 0.5;

  // The frames and the samples
  const F_MIN_GHZ = 2;
  const S21_FRAME_DB = [-120, 0];
  const PEAK_FRAME_DB = [-60, 0];
  const ZEROS_RE_FRAME_GHZ = [0, 20];
  const ZEROS_WIDTH_FRAME_HZ = [1e2, 1e9];
  const UNIFORM_SAMPLES = 2001;
  const MODE_SAMPLES = 201;
  const MODE_WIDTHS = 5;
  const PEAK_SAMPLES = 801;
  const PEAK_WIDTHS = 10;
  const SWEEP_L_NH = [0.8, 12];
  const SWEEP_STEP_NH = 0.05;
  const LOWEST_MODES = 4;

  // The solver
  const COUNT_RE_GHZ = [0.5, 22.5];
  const COUNT_IM_GHZ = [-4, 1];
  const SCAN_IM_MHZ = -1;
  const NEWTON_STEP_FRACTION = 0.25;
  const OMEGA_WINDOW = 0.1;
  const SHORT_TOL = 1e-9;
  const COUNT_STEP_GHZ = 0.1;        // the first samples of each side of the rectangle are at most this far apart
  const COUNT_TURN = 0.5;            // rad: a pair of contour samples whose phase differs more is bisected
  const COUNT_DEPTH = 40;
  const SCAN_SAMPLES = 4401;         // the fallback scan: 5 MHz apart from 0.5 to 22.5 GHz
  const NEWTON_ITERATIONS = 200;
  const NEWTON_TOL = 1e-13;          // relative size of the last step
  const POLISH_ITERATIONS = 6;
  const DIFF_STEP = 1e-7;            // central differences: h = 1e-7 max(1, |z|) GHz
  const DUPLICATE_TOL = 1e-9;        // two roots closer than 1e-9 |z| are one root
  const OMEGA_SCAN = 801;            // samples of Im Y_a over the 10 percent window
  const OMEGA_DIFF = 1e-7;           // relative step of the central difference of Im Y_a
  const COND_GUARD = 1e10;           // a real sample where the 3x3 matrix is worse conditioned is moved
  const GUARD_STEP = 1e-9;           // relative: the move, applied up to GUARD_MOVES times
  const GUARD_MOVES = 8;

  for (const a of [L_RANGE_NH, CC1_RANGE_FF, X_RANGE_MM, CC_RANGE_FF, SPAN_RANGE_GHZ, S21_FRAME_DB, PEAK_FRAME_DB,
    ZEROS_RE_FRAME_GHZ, ZEROS_WIDTH_FRAME_HZ, SWEEP_L_NH, COUNT_RE_GHZ, COUNT_IM_GHZ]) Object.freeze(a);

  // SI values and derived constants
  const FF = 1e-15, NH = 1e-9, MM = 1e-3, GHZ = 1e9;
  const TWO_PI_GHZ = 2 * Math.PI * GHZ;                 // omega in rad/s of f = 1 GHz
  const C_SI = C_FF * FF, Z0 = Z0_OHM, D_SI = D_MM * MM, V_SI = V_MPS;
  const TAU = D_SI / V_SI;                              // s: the one-way delay of the resonator, 100 ps
  const MODE_SPACING_GHZ = V_SI / (2 * D_SI) / GHZ;     // v/2d = 5 GHz, the bare modes at n v/2d
  const STEP_MAX_GHZ = NEWTON_STEP_FRACTION * MODE_SPACING_GHZ;
  const SWEEP_COUNT = Math.round((SWEEP_L_NH[1] - SWEEP_L_NH[0]) / SWEEP_STEP_NH) + 1;    // 225
  const sweepL = k => (16 + k) / 20;                    // nH: 0.8 + 0.05 k, exact in decimal

  const CONTROLS = Object.freeze({
    L: Object.freeze({ range: L_RANGE_NH, step: L_STEP_NH, origin: 80, per: 100, default: 5 }),
    cc1: Object.freeze({ range: CC1_RANGE_FF, step: CC1_STEP_FF, origin: 4, per: 2, default: 20 }),
    x: Object.freeze({ range: X_RANGE_MM, step: X_STEP_MM, origin: 5, per: 20, default: 0.5 }),
    cc: Object.freeze({ range: CC_RANGE_FF, step: CC_STEP_FF, origin: 4, per: 2, default: 20 }),
    span: Object.freeze({ range: SPAN_RANGE_GHZ, step: SPAN_STEP_GHZ, origin: 12, per: 2, default: 12 })
  });
  const IDS = Object.freeze(Object.keys(CONTROLS));
  const DEFAULTS = Object.freeze(Object.fromEntries(IDS.map(k => [k, CONTROLS[k].default])));

  const READOUTS = Object.freeze([
    ['r-modes', 'Lowest modes'],
    ['r-lc', 'LC mode'],
    ['r-rate', 'First-order rate'],
    ['r-ratio', 'Formula over mode'],
    ['r-peak', 'Peak width'],
    ['r-peak-height', 'Peak height']
  ]);
  const READOUT_IDS = Object.freeze(READOUTS.map(r => r[0]));
  const READOUT_LABELS = Object.freeze(Object.fromEntries(READOUTS));
  const MERGED_TEXT = 'peaks merge';
  // joins a number to its unit, so that a readout never wraps between them; a unit after a formula goes inside the
  // formula, since a browser may break a line after a formula even before a no-break space
  const NBSP = '\u00a0';
  const NO_OMEGA_TEXT = 'no zero of $\\mathrm{Im}\\,Y_a$ within 10 percent';
  const NO_PEAK_TEXT = 'no LC mode in the range';

  // ---------------------------------------------------------------------------
  // Complex arithmetic on [re, im]
  // ---------------------------------------------------------------------------

  const cadd = (a, b) => [a[0] + b[0], a[1] + b[1]];
  const csub = (a, b) => [a[0] - b[0], a[1] - b[1]];
  const cmul = (a, b) => [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]];
  const cscale = (a, k) => [a[0] * k, a[1] * k];
  const conj = a => [a[0], -a[1]];
  function cinv(b) {
    // Smith's algorithm for 1/b
    if (Math.abs(b[0]) >= Math.abs(b[1])) {
      const r = b[1] / b[0], d = b[0] + b[1] * r;
      return [1 / d, -r / d];
    }
    const r = b[0] / b[1], d = b[0] * r + b[1];
    return [r / d, -1 / d];
  }
  const cdiv = (a, b) => cmul(a, cinv(b));
  const cabs = a => Math.hypot(a[0], a[1]);
  const ccos = a => [Math.cos(a[0]) * Math.cosh(a[1]), -Math.sin(a[0]) * Math.sinh(a[1])];
  const csin = a => [Math.sin(a[0]) * Math.cosh(a[1]), Math.cos(a[0]) * Math.sinh(a[1])];
  const ONE = Object.freeze([1, 0]), IM = Object.freeze([0, 1]);

  // ---------------------------------------------------------------------------
  // The elements and the term functions, at the complex angular frequency w (rad/s); values in SI
  // ---------------------------------------------------------------------------

  function capacitorAdmittance(w, C) { return [w[1] * C, -w[0] * C]; }                         // -i w C
  function inductorAdmittance(w, L) { const q = (w[0] * w[0] + w[1] * w[1]) * L; return [w[1] / q, w[0] / q]; }   // i/(w L)
  function capacitorImpedance(w, C) { const q = (w[0] * w[0] + w[1] * w[1]) * C; return [w[1] / q, w[0] / q]; }   // i/(w C)
  const LAWS = Object.freeze({ capacitor: capacitorAdmittance, inductor: inductorAdmittance, capImpedance: capacitorImpedance });

  const omegaOf = z => [TWO_PI_GHZ * z[0], TWO_PI_GHZ * z[1]];
  // The electrical length w l/v of a section of length l (m)
  const phase = (w, length) => cscale(w, length / V_SI);
  // The parallel LC pair, -i w C + i/(w L)
  const lcPair = (w, s, laws = LAWS) => cadd(laws.capacitor(w, s.C), laws.inductor(w, s.L));
  // The branch from node 1 to ground: C_c1 in series with the pair
  const lcBranch = (w, s, laws = LAWS) => cinv(cadd(laws.capImpedance(w, s.Cc1), cinv(lcPair(w, s, laws))));
  // A line of Z0 behind a series capacitor C_c: Y_out = (i/(w C_c) + Z0)^{-1}
  const lineLoad = (w, Cc, laws = LAWS) => cinv(cadd(laws.capImpedance(w, Cc), [Z0, 0]));
  // A section of electrical length phi loaded at its far end by y; denominatorLoad replaces y in the denominator
  // (the checks pass 0 there to build the slip that drops it)
  function loadedSection(phi, y, denominatorLoad = y) {
    const c = ccos(phi), sn = csin(phi), zy = cscale(y, Z0), zd = cscale(denominatorLoad, Z0);
    return cscale(cdiv(csub(cmul(zy, c), cmul(IM, sn)), csub(c, cmul(IM, cmul(zd, sn)))), 1 / Z0);
  }
  // The two loaded sections seen from node 1
  function sectionLoads(w, s, laws = LAWS, slip = false) {
    const y2 = lineLoad(w, s.Cc2, laws), y3 = lineLoad(w, s.Cc3, laws);
    return [loadedSection(phase(w, s.x), y2, slip ? [0, 0] : y2), loadedSection(phase(w, s.d - s.x), y3, slip ? [0, 0] : y3)];
  }
  // Y at node 1, at a complex frequency z in GHz
  function admittance(z, s, laws = LAWS, slip = false) {
    const w = omegaOf(z), ends = sectionLoads(w, s, laws, slip);
    return cadd(lcBranch(w, s, laws), cadd(ends[0], ends[1]));
  }
  // Y_env, everything the LC pair sees through C_c1, and Y_a = -i w C + i/(w L) + Y_env
  function environment(z, s, laws = LAWS) {
    const w = omegaOf(z), ends = sectionLoads(w, s, laws);
    return cinv(cadd(laws.capImpedance(w, s.Cc1), cinv(cadd(ends[0], ends[1]))));
  }
  const nodeAdmittance = (z, s, laws = LAWS) => cadd(lcPair(omegaOf(z), s, laws), environment(z, s, laws));

  // The factors of the note: P, Q, g, Dt_k, Nt_k at a complex frequency z in GHz (C_c2 = C_c3 = C_c)
  function factors(z, s) {
    const w = omegaOf(z), w2 = cmul(w, w);
    const Q = cmul(cmul(IM, cscale(w, s.Cc1)), csub(ONE, cscale(w2, s.L * s.C)));
    const P = csub(cscale(w2, s.L * (s.C + s.Cc1)), ONE);
    const u = cscale(w, s.Cc * Z0), g = cadd(IM, u), iu = cmul(IM, u), ig = cmul(IM, g);
    const sec = length => {
      const p = phase(w, length), c = ccos(p), sn = csin(p);
      return { Dt: csub(cmul(g, c), cmul(iu, sn)), Nt: cscale(csub(cmul(u, c), cmul(ig, sn)), 1 / Z0) };
    };
    const a = sec(s.x), b = sec(s.d - s.x);
    return { P, Q, g, Dt: [a.Dt, b.Dt], Nt: [a.Nt, b.Nt] };
  }
  // F_2 = Q Dt_1 Dt_2 + P (Nt_1 Dt_2 + Nt_2 Dt_1), written out in real arithmetic (the solver's inner loop)
  function characteristic(s) {
    const LC = s.L * s.C, LT = s.L * (s.C + s.Cc1), cc1 = s.Cc1, k = s.Cc * Z0, a1 = s.x / V_SI, a2 = (s.d - s.x) / V_SI;
    return function characteristicValue(z) {
      const wr = TWO_PI_GHZ * z[0], wi = TWO_PI_GHZ * z[1];
      const w2r = wr * wr - wi * wi, w2i = 2 * wr * wi;
      const mr = 1 - w2r * LC, mi = -w2i * LC;                   // 1 - w^2 L C
      const jr = -wi * cc1, ji = wr * cc1;                        // i w C_c1
      const qr = jr * mr - ji * mi, qi = jr * mi + ji * mr;       // Q
      const pr = w2r * LT - 1, pi = w2i * LT;                     // P
      const ur = wr * k, ui = wi * k;                             // u = w C_c Z0
      const gr = ur, gi = 1 + ui;                                 // g = i + u
      // section 1
      let ar = wr * a1, ai = wi * a1;
      let ch = Math.cosh(ai), sh = Math.sinh(ai), ca = Math.cos(ar), sa = Math.sin(ar);
      let cr = ca * ch, ci = -sa * sh, sr = sa * ch, si = ca * sh;
      // Dt = g c - i u s;  i u s = (-(ui sr + ur si), ur sr - ui si)
      const d1r = gr * cr - gi * ci + (ui * sr + ur * si), d1i = gr * ci + gi * cr - (ur * sr - ui * si);
      // Nt = (u c - i g s)/Z0;  i g s = (-(gi sr + gr si), gr sr - gi si)
      const n1r = (ur * cr - ui * ci + (gi * sr + gr * si)) / Z0, n1i = (ur * ci + ui * cr - (gr * sr - gi * si)) / Z0;
      // section 2
      ar = wr * a2; ai = wi * a2;
      ch = Math.cosh(ai); sh = Math.sinh(ai); ca = Math.cos(ar); sa = Math.sin(ar);
      cr = ca * ch; ci = -sa * sh; sr = sa * ch; si = ca * sh;
      const d2r = gr * cr - gi * ci + (ui * sr + ur * si), d2i = gr * ci + gi * cr - (ur * sr - ui * si);
      const n2r = (ur * cr - ui * ci + (gi * sr + gr * si)) / Z0, n2i = (ur * ci + ui * cr - (gr * sr - gi * si)) / Z0;
      const ddr = d1r * d2r - d1i * d2i, ddi = d1r * d2i + d1i * d2r;                         // Dt_1 Dt_2
      const sumr = n1r * d2r - n1i * d2i + n2r * d1r - n2i * d1i, sumi = n1r * d2i + n1i * d2r + n2r * d1i + n2i * d1r;
      return [qr * ddr - qi * ddi + pr * sumr - pi * sumi, qr * ddi + qi * ddr + pr * sumi + pi * sumr];
    };
  }

  // ---------------------------------------------------------------------------
  // Parameters: checked against their ranges and step grids, then held at the grid values
  // ---------------------------------------------------------------------------

  function parameters(params) {
    if (params === null || typeof params !== 'object' || Array.isArray(params)) throw new TypeError('parameters must be an object');
    for (const key of Object.keys(params)) if (!Object.hasOwn(CONTROLS, key)) throw new RangeError(`Unknown parameter ${key}`);
    const out = {}, index = {};
    for (const id of IDS) {
      const c = CONTROLS[id], v = Object.hasOwn(params, id) ? params[id] : c.default;
      if (typeof v !== 'number' || !Number.isFinite(v)) throw new TypeError(`${id} must be a finite number`);
      const k = (v - c.range[0]) / c.step, n = Math.round(k);
      if (Math.abs(k - n) > 1e-9) throw new RangeError(`${id} must lie on its step grid of ${c.step}`);
      if (n < 0 || n > Math.round((c.range[1] - c.range[0]) / c.step)) throw new RangeError(`${id} must lie in [${c.range[0]}, ${c.range[1]}]`);
      index[id] = n;
      out[id] = (c.origin + n) / c.per;
    }
    return { ...out, index };
  }
  // The circuit in SI from the knob values
  const circuit = p => ({ L: p.L * NH, C: C_SI, Cc1: p.cc1 * FF, Cc2: p.cc * FF, Cc3: p.cc * FF, Cc: p.cc * FF, x: p.x * MM, d: D_SI, Z0 });
  const sweepKey = p => `${p.index.cc1}|${p.index.x}|${p.index.cc}`;
  // The series short of the branch, omega_s/2 pi = 1/(2 pi sqrt(L (C + C_c1))), in GHz
  const shortFrequency = s => 1 / (2 * Math.PI * Math.sqrt(s.L * (s.C + s.Cc1))) / GHZ;

  // ---------------------------------------------------------------------------
  // The roots: damped, deflated Newton's method on F_2, polished on F_2, and the count of the argument principle
  // ---------------------------------------------------------------------------

  // F divided by z, by (z - r)(z + conj r) for every root r already found
  function deflate(F, roots) {
    return z => {
      let q = [z[0], z[1]];
      for (const r of roots) q = cmul(q, cmul([z[0] - r[0], z[1] - r[1]], [z[0] + r[0], z[1] - r[1]]));
      return cdiv(F(z), q);
    };
  }
  function derivative(G, z) {
    const h = DIFF_STEP * Math.max(1, cabs(z));
    return cscale(csub(G([z[0] + h, z[1]]), G([z[0] - h, z[1]])), 1 / (2 * h));
  }
  // Newton's method from z with each step at most STEP_MAX_GHZ; null when it does not converge
  function newton(G, z, stats) {
    for (let k = 0; k < NEWTON_ITERATIONS; k++) {
      let dz = cscale(cdiv(G(z), derivative(G, z)), -1);
      const m = cabs(dz);
      if (!Number.isFinite(m)) return null;
      if (m > STEP_MAX_GHZ) { dz = cscale(dz, STEP_MAX_GHZ / m); if (stats) stats.damped++; }
      z = cadd(z, dz);
      if (stats) stats.steps++;
      if (m <= NEWTON_TOL * cabs(z)) return z;
    }
    return null;
  }
  function polish(F, z) {
    for (let k = 0; k < POLISH_ITERATIONS; k++) {
      const dz = cscale(cdiv(F(z), derivative(F, z)), -1);
      if (!Number.isFinite(dz[0]) || !Number.isFinite(dz[1])) break;
      z = cadd(z, dz);
      if (cabs(dz) <= 4e-16 * cabs(z)) break;
    }
    return z;
  }
  const inRectangle = z => z[0] >= COUNT_RE_GHZ[0] && z[0] <= COUNT_RE_GHZ[1] && z[1] >= COUNT_IM_GHZ[0] && z[1] <= COUNT_IM_GHZ[1];
  // The winding number of F around the rectangle, counterclockwise from its lower left corner; each pair of
  // neighboring samples whose phase differs by more than COUNT_TURN is bisected
  function windingCount(F) {
    const [x0, x1] = COUNT_RE_GHZ, [y0, y1] = COUNT_IM_GHZ;
    const corners = [[x0, y0], [x1, y0], [x1, y1], [x0, y1], [x0, y0]];
    let total = 0, evaluations = 0, bisections = 0;
    const turn = (a, b) => Math.atan2(a[0] * b[1] - a[1] * b[0], a[0] * b[0] + a[1] * b[1]);
    for (let e = 0; e < 4; e++) {
      const A = corners[e], B = corners[e + 1], n = Math.ceil(Math.hypot(B[0] - A[0], B[1] - A[1]) / COUNT_STEP_GHZ - 1e-9);
      let pa = A, fa = F(A);
      evaluations++;
      for (let k = 1; k <= n; k++) {
        const pb = k === n ? B : [A[0] + (B[0] - A[0]) * k / n, A[1] + (B[1] - A[1]) * k / n], fb = F(pb);
        evaluations++;
        const stack = [[pa, fa, pb, fb, 0]];
        while (stack.length) {
          const [p, fp, q, fq, depth] = stack.pop(), t = turn(fp, fq);
          if (Math.abs(t) > COUNT_TURN && depth < COUNT_DEPTH) {
            const m = [(p[0] + q[0]) / 2, (p[1] + q[1]) / 2], fm = F(m);
            evaluations++; bisections++;
            stack.push([m, fm, q, fq, depth + 1], [p, fp, m, fm, depth + 1]);
          } else total += t;
        }
        pa = pb; fa = fb;
      }
    }
    const winding = total / (2 * Math.PI);
    return { count: Math.round(winding), winding, evaluations, bisections };
  }
  // The seeds: omega_s, then the bare modes n v/2d up to the top of the rectangle (GHz)
  function seeds(s) {
    const out = [[shortFrequency(s), 0]];
    for (let n = 1; n * MODE_SPACING_GHZ <= COUNT_RE_GHZ[1]; n++) out.push([n * MODE_SPACING_GHZ, 0]);
    return out;
  }
  // One root from a seed, with the roots already found divided out, polished on F_2; null when Newton's method
  // fails or returns a root already found
  function rootFrom(F, found, seed, stats) {
    const r = newton(deflate(F, found), seed, stats);
    if (!r) return null;
    const z = polish(F, r);
    if (!Number.isFinite(z[0]) || !Number.isFinite(z[1])) return null;
    if (cabs(z) <= DUPLICATE_TOL) return null;
    for (const q of found) if (cabs(csub(z, q)) <= DUPLICATE_TOL * cabs(z)) return null;
    return z;
  }
  // The modes at one setting: every root of F_2 in the rectangle, sorted by its real part
  function findModes(s, options = {}) {
    const F = options.F || characteristic(s), stats = { steps: 0, damped: 0, scanSeeds: 0 };
    const found = [];
    for (const seed of (options.seeds || seeds(s))) { const z = rootFrom(F, found, seed, stats); if (z) found.push(z); }
    const counted = windingCount(F);
    let modes = found.filter(inRectangle);
    const seedRoots = modes.length;
    if (options.scan !== false && counted.count > modes.length) {
      // the scan along Im f = -1 MHz: local minima of |F_2| over the found roots, the deepest first
      const G = deflate(F, found), im = SCAN_IM_MHZ / 1000, xs = [], vals = [];
      for (let k = 0; k < SCAN_SAMPLES; k++) {
        const x = COUNT_RE_GHZ[0] + (COUNT_RE_GHZ[1] - COUNT_RE_GHZ[0]) * k / (SCAN_SAMPLES - 1);
        xs.push(x); vals.push(cabs(G([x, im])));
      }
      const minima = [];
      for (let k = 1; k + 1 < SCAN_SAMPLES; k++) if (vals[k] < vals[k - 1] && vals[k] <= vals[k + 1]) minima.push(k);
      minima.sort((a, b) => vals[a] - vals[b]);
      for (const k of minima) {
        if (found.filter(inRectangle).length >= counted.count) break;
        stats.scanSeeds++;
        const z = rootFrom(F, found, [xs[k], im], stats);
        if (z) found.push(z);
      }
      modes = found.filter(inRectangle);
    }
    modes.sort((a, b) => a[0] - b[0]);
    return { modes, count: counted.count, winding: counted.winding, evaluations: counted.evaluations, seedRoots, found, stats };
  }
  // kappa/2 pi = -2 Im f, in Hz
  const widthHz = z => -2 * z[1] * GHZ;

  // ---------------------------------------------------------------------------
  // Omega, C_eff and the first-order width
  // ---------------------------------------------------------------------------

  // Y_env at a real frequency f in GHz, in S, written out in real arithmetic (the scan's inner loop): at real
  // omega, Z0 Y_out = Z0/(Z0 + i/(omega C_c)) and each loaded section is (Z0 Y_out cos - i sin)/(cos - i Z0 Y_out sin)/Z0
  function environmentReal(f, s) {
    const w = TWO_PI_GHZ * f, b2 = 1 / (w * s.Cc2), b3 = 1 / (w * s.Cc3);
    const end = (length, b) => {
      const q = Z0 * Z0 + b * b, yr = Z0 * Z0 / q, yi = -Z0 * b / q;            // Z0 Y_out
      const p = w * length / V_SI, c = Math.cos(p), sn = Math.sin(p);
      const nr = yr * c, ni = yi * c - sn, dr = c + yi * sn, di = -yr * sn, dd = dr * dr + di * di;
      return [(nr * dr + ni * di) / dd / Z0, (ni * dr - nr * di) / dd / Z0];
    };
    const e1 = end(s.x, b2), e2 = end(s.d - s.x, b3), sr = e1[0] + e2[0], si = e1[1] + e2[1], ss = sr * sr + si * si;
    // 1/(i/(omega C_c1) + 1/(Y_end_1 + Y_end_2))
    const tr = sr / ss, ti = -si / ss + 1 / (w * s.Cc1), tt = tr * tr + ti * ti;
    return [tr / tt, -ti / tt];
  }
  // Im Y_a = -omega C + 1/(omega L) + Im Y_env at a real frequency f in GHz, in S
  const susceptance = (f, s) => { const w = TWO_PI_GHZ * f; return -w * s.C + 1 / (w * s.L) + environmentReal(f, s)[1]; };
  // The zero of Im Y_a with C_eff > 0 nearest omega_s/2 pi within 10 percent, by a scan and bisection; null when
  // there is none
  function omegaPoint(s) {
    const fs = shortFrequency(s), lo = fs * (1 - OMEGA_WINDOW), hi = fs * (1 + OMEGA_WINDOW);
    let best = null, fa = lo, ba = susceptance(lo, s);
    for (let k = 1; k < OMEGA_SCAN; k++) {
      const fb = k === OMEGA_SCAN - 1 ? hi : lo + (hi - lo) * k / (OMEGA_SCAN - 1), bb = susceptance(fb, s);
      if (ba > 0 && bb <= 0) {
        // bisection of the sign change, to the last representable bracket
        let a = fa, b = fb;
        for (let j = 0; j < 200; j++) {
          const m = (a + b) / 2;
          if (m === a || m === b) break;
          if (susceptance(m, s) > 0) a = m; else b = m;
        }
        const f = (a + b) / 2;
        if (!best || Math.abs(f - fs) < Math.abs(best - fs)) best = f;
      }
      fa = fb; ba = bb;
    }
    if (best === null) return null;
    const h = OMEGA_DIFF * best;
    const slope = (susceptance(best + h, s) - susceptance(best - h, s)) / (2 * h * TWO_PI_GHZ);   // S per rad/s
    const Ceff = -slope / 2;
    if (!(Ceff > 0)) return null;
    const G = environmentReal(best, s)[0];
    const kappa = G / Ceff;                                          // s^-1
    return { f: best, Ceff, G, kappa, widthHz: kappa / (2 * Math.PI) };
  }
  // The LC mode: the mode nearest Omega, or nearest omega_s/2 pi when Omega does not exist
  function lcIndex(modes, target) {
    let best = -1;
    for (let k = 0; k < modes.length; k++) if (best < 0 || cabs(csub(modes[k], [target, 0])) < cabs(csub(modes[best], [target, 0]))) best = k;
    return best;
  }

  // ---------------------------------------------------------------------------
  // The scattering matrix
  // ---------------------------------------------------------------------------

  // The 3x3 admittance matrix of the two sections (node 1 to node 2 of electrical length phi_1, node 1 to node 3
  // of phi_2) and the branch at node 1: a section stamps -i/(Z0 sin phi) [[-cos phi, 1], [1, -cos phi]]
  function nodeMatrix(w, s, laws = LAWS) {
    const sec = length => {
      const p = phase(w, length), k = cinv(cmul(IM, cscale(csin(p), Z0)));     // 1/(i Z0 sin phi) = -i/(Z0 sin phi)
      return { diag: cscale(cmul(k, ccos(p)), -1), off: k };                    // i cos/(Z0 sin), -i/(Z0 sin)
    };
    const a = sec(s.x), b = sec(s.d - s.x), y = lcBranch(w, s, laws);
    return [[cadd(cadd(a.diag, b.diag), y), a.off, b.off], [a.off, a.diag, [0, 0]], [b.off, [0, 0], b.diag]];
  }
  // The inverse of a complex 3x3 matrix by Gauss-Jordan elimination with partial pivoting
  function invert3(M) {
    const A = M.map((row, r) => [...row.map(v => [v[0], v[1]]), ...[0, 1, 2].map(c => (c === r ? [1, 0] : [0, 0]))]);
    for (let c = 0; c < 3; c++) {
      let p = c;
      for (let r = c + 1; r < 3; r++) if (cabs(A[r][c]) > cabs(A[p][c])) p = r;
      [A[c], A[p]] = [A[p], A[c]];
      const inv = cinv(A[c][c]);
      for (let j = 0; j < 6; j++) A[c][j] = cmul(A[c][j], inv);
      for (let r = 0; r < 3; r++) if (r !== c) {
        const f = A[r][c];
        for (let j = 0; j < 6; j++) A[r][j] = csub(A[r][j], cmul(f, A[c][j]));
      }
    }
    return A.map(row => row.slice(3));
  }
  // The crop of the inverse to nodes 2 and 3, a 2x2 block
  const cropPorts = Minv => [[Minv[1][1], Minv[1][2]], [Minv[2][1], Minv[2][2]]];
  // The coupling capacitors in series with the ports
  function seriesCapacitors(Zp, w, s, laws = LAWS) {
    return [[cadd(Zp[0][0], laws.capImpedance(w, s.Cc2)), Zp[0][1]], [Zp[1][0], cadd(Zp[1][1], laws.capImpedance(w, s.Cc3))]];
  }
  function inv2(M) {
    const det = csub(cmul(M[0][0], M[1][1]), cmul(M[0][1], M[1][0])), k = cinv(det);
    return [[cmul(M[1][1], k), cscale(cmul(M[0][1], k), -1)], [cscale(cmul(M[1][0], k), -1), cmul(M[0][0], k)]];
  }
  const mul2 = (A, B) => [[cadd(cmul(A[0][0], B[0][0]), cmul(A[0][1], B[1][0])), cadd(cmul(A[0][0], B[0][1]), cmul(A[0][1], B[1][1]))],
    [cadd(cmul(A[1][0], B[0][0]), cmul(A[1][1], B[1][0])), cadd(cmul(A[1][0], B[0][1]), cmul(A[1][1], B[1][1]))]];
  // S = (Z/Z0 + 1)^{-1} (Z/Z0 - 1)
  function sFromZ(Z) {
    const z = Z.map(row => row.map(v => cscale(v, 1 / Z0)));
    const plus = [[cadd(z[0][0], ONE), z[0][1]], [z[1][0], cadd(z[1][1], ONE)]];
    const minus = [[csub(z[0][0], ONE), z[0][1]], [z[1][0], csub(z[1][1], ONE)]];
    return mul2(inv2(plus), minus);
  }
  // Node 1 grounded: each port sees its coupling capacitor and its section shorted at node 1
  function shortScattering(w, s, laws = LAWS) {
    const port = (length, Cc) => {
      const p = phase(w, length), yshort = cdiv(cmul(IM, ccos(p)), cscale(csin(p), Z0));     // i cot(phi)/Z0
      const z = cscale(cadd(cinv(yshort), laws.capImpedance(w, Cc)), 1 / Z0);
      return cdiv(csub(z, ONE), cadd(z, ONE));
    };
    return [[port(s.x, s.Cc2), [0, 0]], [[0, 0], port(s.d - s.x, s.Cc3)]];
  }
  // The condition of the 3x3 matrix, 3 max|M| max|M^{-1}|: large where a section is within a tiny angle of a half
  // wave (its stamps grow as 1/sin phi) or at a real pole of the matrix with both ports open (at x = d/2 the modes
  // odd about the middle, at 5 and 15 GHz exactly)
  function conditionOf(M, Minv) {
    let u = 0, v = 0;
    for (let r = 0; r < 3; r++) for (let c = 0; c < 3; c++) { u = Math.max(u, cabs(M[r][c])); v = Math.max(v, cabs(Minv[r][c])); }
    return 3 * u * v;
  }
  // S at a real frequency f in GHz. Within SHORT_TOL relative of omega_s/2 pi the branch is a series short and node 1
  // is grounded. A sample where the condition exceeds COND_GUARD is moved up by GUARD_STEP relative, at most
  // GUARD_MOVES times; the result carries the frequency it was evaluated at.
  function scattering(f, s, fs = shortFrequency(s)) {
    if (Math.abs(f - fs) <= SHORT_TOL * fs) return { S: shortScattering(omegaOf([f, 0]), s), isShort: true, f, moves: 0 };
    let g = f, moves = 0;
    for (;;) {
      const w = omegaOf([g, 0]), M = nodeMatrix(w, s), Minv = invert3(M), cond = conditionOf(M, Minv);
      if ((Number.isFinite(cond) && cond <= COND_GUARD) || moves >= GUARD_MOVES) {
        return { S: sFromZ(seriesCapacitors(cropPorts(Minv), w, s)), isShort: false, f: g, moves, cond };
      }
      moves++;
      g = f * (1 + GUARD_STEP * moves);
    }
  }
  const power = a => a[0] * a[0] + a[1] * a[1];
  const dB = p => 10 * Math.log10(p);

  // ---------------------------------------------------------------------------
  // The plots of one setting
  // ---------------------------------------------------------------------------

  // The samples of the first plot, in GHz: uniform from F_MIN_GHZ to the span, MODE_SAMPLES within MODE_WIDTHS
  // widths of each mode, and omega_s/2 pi itself; sorted
  function transmissionSamples(modes, fs, span) {
    const out = [];
    for (let k = 0; k < UNIFORM_SAMPLES; k++) out.push(F_MIN_GHZ + (span - F_MIN_GHZ) * k / (UNIFORM_SAMPLES - 1));
    const half = (MODE_SAMPLES - 1) / 2;
    for (const z of modes) {
      const w = MODE_WIDTHS * widthHz(z) / GHZ;
      for (let j = 0; j < MODE_SAMPLES; j++) { const f = z[0] + w * (j - half) / half; if (f >= F_MIN_GHZ && f <= span) out.push(f); }
    }
    if (fs >= F_MIN_GHZ && fs <= span) out.push(fs);
    out.sort((a, b) => a - b);
    return out.filter((f, k) => k === 0 || f !== out[k - 1]);
  }
  // A clipping flag: some plotted value lies below the floor (or above the top) of its frame
  const belowFrame = (values, frame) => values.some(v => !(v >= frame[0]));
  const aboveFrame = (values, frame) => values.some(v => v > frame[1]);
  // The full width at half maximum on the samples (f, p) in linear power: the half of the largest sample, and on
  // each side the crossing interpolated linearly between the two samples that bracket it; null on a side where
  // the samples do not fall below the half
  function halfPowerWidth(fs, ps) {
    let top = 0;
    for (let k = 1; k < ps.length; k++) if (ps[k] > ps[top]) top = k;
    const half = ps[top] / 2;
    let left = null, right = null;
    for (let k = top; k > 0; k--) if (ps[k - 1] < half) { left = fs[k - 1] + (half - ps[k - 1]) / (ps[k] - ps[k - 1]) * (fs[k] - fs[k - 1]); break; }
    for (let k = top; k + 1 < ps.length; k++) if (ps[k + 1] < half) { right = fs[k] + (ps[k] - half) / (ps[k] - ps[k + 1]) * (fs[k + 1] - fs[k]); break; }
    return { top, peak: ps[top], peakF: fs[top], half, left, right, width: left !== null && right !== null ? right - left : null };
  }
  // The offset axis of the second plot: MHz when ten widths reach 1 MHz, else kHz
  const offsetUnit = halfWindowHz => (halfWindowHz >= 1e6 ? 'MHz' : 'kHz');
  const UNIT_HZ = Object.freeze({ Hz: 1, kHz: 1e3, MHz: 1e6, GHz: 1e9 });
  // The second plot: PEAK_SAMPLES within PEAK_WIDTHS widths of the LC mode on each side
  function peakPlot(lc, modes, s, fs) {
    const w = widthHz(lc), halfHz = PEAK_WIDTHS * w, unit = offsetUnit(halfHz), half = (PEAK_SAMPLES - 1) / 2;
    const f = [], p = [];
    for (let j = 0; j < PEAK_SAMPLES; j++) {
      const fj = lc[0] + (halfHz / GHZ) * (j - half) / half;
      const r = scattering(fj, s, fs);
      f.push(r.f); p.push(power(r.S[1][0]));
    }
    const fw = halfPowerWidth(f, p);
    const other = modes.some(z => z !== lc && Math.abs(z[0] - lc[0]) <= halfHz / GHZ);
    const merged = other || fw.width === null;
    const values = p.map(dB);
    return {
      unit, half: halfHz / UNIT_HZ[unit], center: lc[0],
      points: f.map((fj, j) => [(fj - lc[0]) * GHZ / UNIT_HZ[unit], Math.max(PEAK_FRAME_DB[0], values[j])]),
      frame: { x: [-halfHz / UNIT_HZ[unit], halfHz / UNIT_HZ[unit]], y: PEAK_FRAME_DB },
      floor: belowFrame(values, PEAK_FRAME_DB),
      halfPowerDb: dB(fw.half), crossings: merged ? [] : [fw.left, fw.right].map(x => (x - lc[0]) * GHZ / UNIT_HZ[unit]),
      fwhmHz: fw.width === null ? null : fw.width * GHZ, merged, otherMode: other, peak: fw.peak, peakF: fw.peakF, samples: { f, p }
    };
  }

  // ---------------------------------------------------------------------------
  // The sweep in L, by continuation, cached per (C_c1, x, C_c)
  // ---------------------------------------------------------------------------

  // The roots at one L from the roots at the previous L (and the one before, for a linear predictor), each seed
  // with the roots already found at this L divided out; null when the count disagrees
  function continueRoots(F, previous, before) {
    const found = [];
    for (let b = 0; b < previous.length; b++) {
      const seed = before && before[b] ? cadd(previous[b], csub(previous[b], before[b])) : previous[b];
      const z = rootFrom(F, found, seed);
      if (!z) return null;
      found.push(z);
    }
    return found;
  }
  function sweep(p) {
    const base = circuit(p), Ls = [], branches = [], lowest = [], omega = [], lcAt = [], counts = [];
    let previous = null, before = null, solves = 0, continued = 0;
    for (let k = 0; k < SWEEP_COUNT; k++) {
      const L = sweepL(k), s = { ...base, L: L * NH }, F = characteristic(s);
      let roots = previous ? continueRoots(F, previous, before) : null;
      const count = windingCount(F).count;
      if (roots && roots.filter(inRectangle).length === count && roots.every(inRectangle)) continued++;
      else { roots = null; }
      if (!roots) {
        const fresh = findModes(s).modes;
        solves++;
        // each previous branch keeps the nearest new root, the nearest pairs first
        if (previous && fresh.length === previous.length) {
          const pairs = [];
          for (let b = 0; b < previous.length; b++) for (let j = 0; j < fresh.length; j++) pairs.push([cabs(csub(previous[b], fresh[j])), b, j]);
          pairs.sort((a, c) => a[0] - c[0]);
          const taken = new Set(), out = new Array(previous.length).fill(null);
          for (const [, b, j] of pairs) if (!out[b] && !taken.has(j)) { out[b] = fresh[j]; taken.add(j); }
          roots = out;
        } else roots = fresh;
      }
      // the four lowest real parts at this L
      const order = roots.map((z, b) => [z[0], b]).sort((a, c) => a[0] - c[0]).slice(0, LOWEST_MODES).map(e => e[1]);
      const om = omegaPoint(s);
      Ls.push(L); branches.push(roots); lowest.push(new Set(order)); omega.push(om); counts.push(count);
      lcAt.push(lcIndex(roots, om ? om.f : shortFrequency(s)));
      before = previous && previous.length === roots.length ? previous : null;
      previous = roots;
    }
    return { key: sweepKey(p), L: Ls, branches, lowest, omega, lc: lcAt, counts, solves, continued };
  }
  // Polylines of the sweep: for each branch the points where it is among the four lowest, in the frame's units
  function sweepLines(sw) {
    const nb = Math.max(...sw.branches.map(r => r.length)), re = [], width = [];
    for (let b = 0; b < nb; b++) {
      let lineRe = [], lineW = [];
      const flush = () => { if (lineRe.length) { re.push(lineRe); width.push(lineW); } lineRe = []; lineW = []; };
      for (let k = 0; k < sw.L.length; k++) {
        const z = sw.branches[k][b];
        if (!z || !sw.lowest[k].has(b)) { flush(); continue; }
        lineRe.push([sw.L[k], z[0]]); lineW.push([sw.L[k], Math.log10(widthHz(z))]);
      }
      flush();
    }
    const formula = [];
    let line = [];
    for (let k = 0; k < sw.L.length; k++) {
      const om = sw.omega[k];
      if (!om || !(om.widthHz > 0)) { if (line.length) formula.push(line); line = []; continue; }
      line.push([sw.L[k], Math.log10(om.widthHz)]);
    }
    if (line.length) formula.push(line);
    return { re, width, formula };
  }
  // A polyline cut at the horizontal edges [lo, hi] of a frame by linear interpolation; each place where a line
  // leaves or re-enters the frame is returned as a mark on that edge
  function clipLines(lines, lo, hi) {
    const out = [], marks = [];
    for (const pts of lines) {
      let cur = [];
      for (let k = 0; k < pts.length; k++) {
        const [x, y] = pts[k], inside = y >= lo && y <= hi;
        if (k > 0) {
          const [x0, y0] = pts[k - 1], was = y0 >= lo && y0 <= hi;
          const cross = edge => [x0 + (edge - y0) / (y - y0) * (x - x0), edge];
          if (was && !inside) { const e = y > hi ? hi : lo, c = cross(e); cur.push(c); marks.push(c); if (cur.length > 1) out.push(cur); cur = []; }
          else if (!was && inside) { const e = y0 > hi ? hi : lo, c = cross(e); cur.push(c); marks.push(c); }
          else if (!was && !inside && (y0 > hi) !== (y > hi)) { const a = cross(y0 > hi ? hi : lo), b = cross(y > hi ? hi : lo); out.push([a, b]); marks.push(a, b); }
        } else if (!inside) marks.push([x, y > hi ? hi : lo]);
        if (inside) cur.push([x, y]);
      }
      if (cur.length > 1) out.push(cur);
      else if (cur.length === 1) out.push(cur);
    }
    return { lines: out, marks };
  }

  // ---------------------------------------------------------------------------
  // Formats: U+2212 for negatives, never a negative zero; a value of exactly one prints "1" in scientific form
  // ---------------------------------------------------------------------------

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
  // A change: three significant figures, scientific below 1e-3 so that no change rounds to zero
  const CHANGE_FLOOR = 1e-12;
  function formatChange(value) {
    if (!Number.isFinite(value) || value < 0) throw new RangeError('formatChange needs a finite nonnegative value');
    if (value < CHANGE_FLOOR) return `$<10^{${MINUS}12}$`;
    return value < 1e-3 ? formatScientific(value, 3) : formatSignificant(value, 3);
  }
  // A width in Hz to digits significant, in Hz, kHz or MHz, the unit chosen after rounding
  function formatWidth(hz, digits = 4) {
    if (!Number.isFinite(hz) || hz <= 0) throw new RangeError('formatWidth needs a finite positive value');
    const r = Number(hz.toPrecision(digits));
    const unit = r >= 1e6 ? 'MHz' : r >= 1e3 ? 'kHz' : 'Hz';
    return `${formatSignificant(hz / UNIT_HZ[unit], digits)}${NBSP}${unit}`;
  }
  const modeText = z => `${formatSignificant(z[0], 6)}${NBSP}GHz, width ${formatWidth(widthHz(z), 4)}`;

  function readouts(v) {
    return READOUTS.map(([id, label]) => ({ id, label, value: v.text[id] }));
  }

  // ---------------------------------------------------------------------------
  // One update
  // ---------------------------------------------------------------------------

  // The update at the controls; `cached` is the sweep of this (C_c1, x, C_c) when the caller kept it, and is
  // computed here otherwise
  function compute(params = {}, cached) {
    const p = parameters(params), s = circuit(p), key = sweepKey(p);
    const sw = cached && cached.key === key ? cached : sweep(p);
    const solved = findModes(s), modes = solved.modes, fs = shortFrequency(s), om = omegaPoint(s);
    const lc = modes.length ? modes[lcIndex(modes, om ? om.f : fs)] : null;
    // the first plot
    const fsamp = transmissionSamples(modes, fs, p.span), s21 = [];
    for (const f of fsamp) { const r = scattering(f, s, fs); s21.push([r.f, power(r.S[1][0])]); }
    const s21db = s21.map(([, q]) => dB(q));
    const peak = lc ? peakPlot(lc, modes, s, fs) : null;
    // the sweep plots
    const lines = sweepLines(sw), wf = ZEROS_WIDTH_FRAME_HZ.map(Math.log10);
    const reClip = clipLines(lines.re, ZEROS_RE_FRAME_GHZ[0], ZEROS_RE_FRAME_GHZ[1]);
    const wClip = clipLines(lines.width, wf[0], wf[1]), fClip = clipLines(lines.formula, wf[0], wf[1]);
    const allW = lines.width.flat().map(q => q[1]), allF = lines.formula.flat().map(q => q[1]), allRe = lines.re.flat().map(q => q[1]);
    const lowest = modes.slice(0, LOWEST_MODES);
    const text = {
      'r-modes': lowest.length ? lowest.map(modeText).join('; ') : NO_PEAK_TEXT,
      'r-lc': lc ? modeText(lc) : NO_PEAK_TEXT,
      'r-rate': om ? `${formatWidth(om.widthHz, 4)} at $\\Omega/2\\pi=${formatSignificant(om.f, 6)}\\,\\mathrm{GHz}$, $C_{\\mathrm{eff}}=${formatSignificant(om.Ceff / FF, 6)}\\,\\mathrm{fF}$` : NO_OMEGA_TEXT,
      'r-ratio': om && lc ? formatSignificant(om.widthHz / widthHz(lc), 5) : NO_OMEGA_TEXT,
      'r-peak': !peak ? NO_PEAK_TEXT : peak.merged ? MERGED_TEXT : formatWidth(peak.fwhmHz, 4),
      // where the peaks merge, the largest sample of the second plot may belong to the other mode, so the height
      // reads as the width does
      'r-peak-height': !peak ? NO_PEAK_TEXT : peak.merged ? MERGED_TEXT : `${formatDecimals(dB(peak.peak), 3)}${NBSP}dB`
    };
    const values = { modes, count: solved.count, lc, fs, omega: om, peak: peak && { fwhmHz: peak.fwhmHz, merged: peak.merged, peak: peak.peak, peakF: peak.peakF }, text };
    return {
      params: Object.fromEntries(IDS.map(k => [k, p[k]])), settings: p, circuit: s, key, sweep: sw, solved, values, readouts: readouts(values),
      plots: {
        s21: {
          frame: { x: [F_MIN_GHZ, p.span], y: S21_FRAME_DB },
          points: s21.map(([f], k) => [f, Math.max(S21_FRAME_DB[0], s21db[k])]),
          modes: modes.map(z => z[0]).filter(f => f >= F_MIN_GHZ && f <= p.span),
          zero: fs >= F_MIN_GHZ && fs <= p.span ? fs : null,
          floor: belowFrame(s21db, S21_FRAME_DB)
        },
        lcPeak: peak && { frame: peak.frame, unit: peak.unit, center: peak.center, points: peak.points, floor: peak.floor, halfPowerDb: peak.halfPowerDb, crossings: peak.crossings, merged: peak.merged },
        zerosRe: { frame: { x: SWEEP_L_NH, y: ZEROS_RE_FRAME_GHZ }, lines: reClip.lines, marks: reClip.marks, L: p.L, clipped: belowFrame(allRe, ZEROS_RE_FRAME_GHZ) || aboveFrame(allRe, ZEROS_RE_FRAME_GHZ) },
        zerosWidth: { frame: { x: SWEEP_L_NH, y: wf }, lines: wClip.lines, formula: fClip.lines, marks: [...wClip.marks, ...fClip.marks], L: p.L,
          clipped: belowFrame(allW, wf) || aboveFrame(allW, wf) || belowFrame(allF, wf) || aboveFrame(allF, wf) }
      }
    };
  }

  return {
    LAB, MINUS, IDS, DEFAULTS, CONTROLS, READOUTS, READOUT_IDS, READOUT_LABELS, MERGED_TEXT, NO_OMEGA_TEXT, NO_PEAK_TEXT,
    C_FF, Z0_OHM, D_MM, V_MPS, L_RANGE_NH, L_STEP_NH, CC1_RANGE_FF, CC1_STEP_FF, X_RANGE_MM, X_STEP_MM, CC_RANGE_FF, CC_STEP_FF,
    SPAN_RANGE_GHZ, SPAN_STEP_GHZ, F_MIN_GHZ, S21_FRAME_DB, PEAK_FRAME_DB, ZEROS_RE_FRAME_GHZ, ZEROS_WIDTH_FRAME_HZ,
    UNIFORM_SAMPLES, MODE_SAMPLES, MODE_WIDTHS, PEAK_SAMPLES, PEAK_WIDTHS, SWEEP_L_NH, SWEEP_STEP_NH, LOWEST_MODES,
    COUNT_RE_GHZ, COUNT_IM_GHZ, SCAN_IM_MHZ, NEWTON_STEP_FRACTION, OMEGA_WINDOW, SHORT_TOL, COUNT_STEP_GHZ, COUNT_TURN,
    SCAN_SAMPLES, NEWTON_TOL, DIFF_STEP, OMEGA_SCAN, OMEGA_DIFF, COND_GUARD, GUARD_STEP, GUARD_MOVES, FF, NH, MM, GHZ, TWO_PI_GHZ, TAU,
    MODE_SPACING_GHZ, STEP_MAX_GHZ, SWEEP_COUNT, UNIT_HZ,
    cadd, csub, cmul, cdiv, cinv, cabs, ccos, csin, conj, cscale,
    capacitorAdmittance, inductorAdmittance, capacitorImpedance, LAWS, omegaOf, phase, lcPair, lcBranch, lineLoad, loadedSection,
    sectionLoads, admittance, environment, environmentReal, nodeAdmittance, factors, characteristic, parameters, circuit, sweepKey, sweepL,
    shortFrequency, deflate, newton, polish, inRectangle, windingCount, seeds, findModes, widthHz, susceptance, omegaPoint,
    lcIndex, nodeMatrix, invert3, cropPorts, seriesCapacitors, inv2, sFromZ, shortScattering, conditionOf, scattering,
    power, dB, transmissionSamples, belowFrame, aboveFrame, halfPowerWidth, offsetUnit, peakPlot, sweep, sweepLines, clipLines,
    formatScientific, formatSignificant, formatDecimals, formatChange, formatWidth, readouts, compute
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // Roles and line styles. The transmission plot: the transmission plot-primary solid 2 px and the real part of
  // each mode a plot-reference vertical of round dots (0 4 with round caps, 2.5 px). The LC peak: the transmission
  // plot-primary solid 2 px, the level of half the largest sample plot-secondary dashed 6 4, 1.5 px, and its two
  // crossings open circles. Against L: the four lowest modes plot-primary solid 2 px, the first-order width of the
  // LC mode plot-secondary dashed 6 4, 5 px and drawn under the modes, so that its dashes stay visible where it runs
  // along the LC branch, the present L a plot-accent dash-dot vertical (8 3 2 3, 1.5 px) with an open caret in the
  // top margin above it, and each cut at the frame an open circle on the edge. Each curve is named, with a sample
  // of its line, in a legend under its plot, so that color alone never tells two things apart.
  //
  // Each plot is its own SVG drawn at the measured width of its figure (at least 240 px), one SVG unit per CSS
  // pixel: a 64 px left, 14 px right, 16 px top and 48 px bottom margin around the frame, the frame height 0.55 of
  // its width within 160 to 240 px, and every text at 12 px, the scripts at the same size, lowered or raised.
  // Fixed frames for given knob values: the transmission from 2 GHz to the span and from -120 to 0 dB; the LC
  // peak within ten widths of the LC mode and from -60 to 0 dB; against L from 0.8 to 12 nH, the real parts from
  // 0 to 20 GHz and the widths on a logarithmic axis from 10^2 to 10^9 Hz with a labeled grid line at every
  // decade. The title of each plot stands on its own line above its frame, the axis titles lie outside the frame,
  // the legend is one row of short entries under it, and a note under the legend says where a curve is drawn at
  // the floor or cut at the frame, shown exactly when the model's flag for that plot is set. Below a container
  // width of 640 px the plots stack at full width; from 640 px two share a row. The view draws what the model
  // computed and computes no physics.

  const FONT = 12;                                     // px, every text of the plots and the legends
  const MIN_TEXT = 12;                                 // px, the smallest plot text
  const MARGIN = Object.freeze({ left: 64, right: 14, top: 16, bottom: 48 });
  const FRAME_RATIO = 0.55, FRAME_MIN = 160, FRAME_MAX = 240;
  const MIN_WIDTH = 240;                               // px: an SVG is never drawn narrower
  const SUB = 3, SUP = 5;                              // px a subscript is lowered and a superscript raised
  const NARROW_BELOW = 640;
  const MAX_PLOT_WIDTH = 720;
  const CELL_FLEX_WIDE = '1 1 max(300px, calc(50% - 8px))';
  const CELL_FLEX_NARROW = '1 1 100%';
  const SVG_NS = 'http://www.w3.org/2000/svg';
  const MINUS = '−';
  const MARK_RADIUS = 3.5;                             // px, the open circles
  const CARET = 3.5;                                   // px, the half-width of the caret above the frame at the present L
  const NICE = Object.freeze([1, 2, 5]);

  const STYLES = Object.freeze({
    transmission: Object.freeze({ role: 'primary', dash: null, width: 2, legend: 'transmission' }),
    modes: Object.freeze({ role: 'reference', dash: '0 4', width: 2.5, cap: 'round', legend: 'modes' }),
    half: Object.freeze({ role: 'secondary', dash: '6 4', width: 1.5, legend: 'half power' }),
    zeros: Object.freeze({ role: 'primary', dash: null, width: 2, legend: 'zeros' }),
    formula: Object.freeze({ role: 'secondary', dash: '6 4', width: 5, legend: 'formula' }),
    present: Object.freeze({ role: 'accent', dash: '8 3 2 3', width: 1.5, legend: 'present L' }),
    marks: Object.freeze({ role: 'primary', dash: null, width: 1.5, legend: null })
  });
  const PLOTS = Object.freeze([
    Object.freeze({ id: 's21', title: 'Transmission', xTitle: 'f (GHz)', yTitle: '|S_{21}|^{2} (dB)', series: ['transmission', 'modes'] }),
    Object.freeze({ id: 'lc-peak', title: 'The LC peak', xTitle: 'offset from Re f', yTitle: '|S_{21}|^{2} (dB)', series: ['transmission', 'half'] }),
    Object.freeze({ id: 'zeros-re', title: 'Modes against L', xTitle: 'L (nH)', yTitle: 'Re f (GHz)', series: ['zeros', 'present'] }),
    Object.freeze({ id: 'zeros-width', title: 'Widths against L', xTitle: 'L (nH)', yTitle: 'κ/2π (Hz)', series: ['zeros', 'formula'] })
  ]);
  // The clipping notes under the plots, each shown exactly when the model sets the flag of its plot
  const CLIP_NOTES = Object.freeze({
    s21: `Below ${MINUS}120 dB the curve is drawn at the floor of the frame.`,
    'lc-peak': `Below ${MINUS}60 dB the curve is drawn at the floor of the frame.`,
    'zeros-re': 'A real part outside 0 to 20 GHz is cut at the frame; an open circle marks the cut.',
    'zeros-width': 'A width outside 10² to 10⁹ Hz is cut at the frame; an open circle marks the cut.'
  });
  // The Defaults button's tooltip: the default setting described, as a preset's shows is
  const DEFAULT_SHOWS = 'L = 5 nH, Cc1 = 20 fF, x = 0.5 mm, Cc = 20 fF, span 12 GHz';

  const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
  const r2 = v => String(Math.round(v * 100) / 100 + 0);

  // Text with scripts: "S_{21}" is S with the subscript 21 and "10^{9}" is 10 with the superscript 9
  function runs(s) {
    const out = [], re = /([_^])\{([^}]*)\}/g;
    let last = 0, m;
    while ((m = re.exec(s))) {
      if (m.index > last) out.push({ text: s.slice(last, m.index), shift: 0 });
      out.push({ text: m[2], shift: m[1] === '_' ? SUB : -SUP });
      last = re.lastIndex;
    }
    if (last < s.length) out.push({ text: s.slice(last), shift: 0 });
    return out;
  }
  function svgText(s) {
    let shift = 0, out = '';
    for (const r of runs(s)) {
      const dy = r.shift - shift;
      shift = r.shift;
      out += dy ? `<tspan dy="${dy}">${esc(r.text)}</tspan>` : esc(r.text);
    }
    return out;
  }
  function htmlText(s) {
    return runs(s).map(r => (r.shift ? `<span style="position:relative;top:${r.shift}px">${esc(r.text)}</span>` : esc(r.text))).join('');
  }
  // The advance of a text at FONT px, an estimate from the widths of a sans-serif face with a 10 percent margin,
  // and its box: ascent 0.8 and descent 0.25 of the size, widened by its scripts
  const ADVANCE = { ' ': 0.28, '.': 0.28, ',': 0.28, '|': 0.26, '(': 0.34, ')': 0.34, '−': 0.59, '-': 0.34, '/': 0.28,
    i: 0.23, l: 0.23, f: 0.29, t: 0.29, r: 0.34, j: 0.23, m: 0.84, w: 0.73, I: 0.28, M: 0.84, W: 0.95, 'κ': 0.56, 'π': 0.6 };
  const advance = c => (Object.hasOwn(ADVANCE, c) ? ADVANCE[c] : /[0-9]/.test(c) ? 0.56 : /[A-Z]/.test(c) ? 0.73 : 0.56);
  function textWidth(s) {
    let w = 0;
    for (const r of runs(s)) for (const c of r.text) w += advance(c);
    return w * FONT * 1.1;
  }
  function textBox(s, x, y, anchor, kind) {
    const w = textWidth(s), shifts = runs(s).map(r => r.shift);
    const x0 = anchor === 'end' ? x - w : anchor === 'middle' ? x - w / 2 : x;
    return { kind, text: s, x0, x1: x0 + w, y0: y - 0.8 * FONT + Math.min(0, ...shifts), y1: y + 0.25 * FONT + Math.max(0, ...shifts) };
  }

  // Tick numerals: "0" for zero, U+2212 for negatives
  function tickText(v) {
    if (v === 0) return '0';
    const s = String(Number(Math.abs(v).toPrecision(12)));
    return v < 0 ? MINUS + s : s;
  }
  const decadeText = p => `10^{${p < 0 ? MINUS : ''}${Math.abs(p)}}`;
  // Ticks at the multiples of the smallest step 1, 2 or 5 times a power of ten that leaves at most `most` steps
  // across [a, b]
  function niceTicks(a, b, most) {
    const span = b - a;
    let step = null;
    for (let p = Math.floor(Math.log10(span / most)) - 1; step === null; p++) for (const n of NICE) { const s = n * 10 ** p; if (span / s <= most + 1e-9) { step = s; break; } }
    const out = [];
    for (let k = Math.ceil(a / step - 1e-9); k * step <= b + 1e-9 * step; k++) out.push(Number((k * step).toPrecision(12)) + 0);
    return out;
  }

  // The axes of a plot for the last update: domains, the ticks with their labels, the grid
  function axesSpec(id, r) {
    const P = r.plots;
    if (id === 's21') {
      const x = P.s21.frame.x.slice(), ticks = niceTicks(x[0], x[1], 7).filter(v => v >= x[0] - 1e-9);
      return { x, y: P.s21.frame.y.slice(), xTicks: ticks.map(v => [v, tickText(v)]), yTicks: [-120, -100, -80, -60, -40, -20, 0].map(v => [v, tickText(v)]), yGrid: [-120, -100, -80, -60, -40, -20, 0], xTitle: 'f (GHz)' };
    }
    if (id === 'lc-peak') {
      const pk = P.lcPeak, x = pk ? pk.frame.x.slice() : [-1, 1];
      // at most four steps; a half window of 4 to 5 units (times a power of ten) would leave only the 0 tick, so it
      // takes the next smaller step, at most six, and keeps a labeled tick on each side of zero
      let ticks = niceTicks(x[0], x[1], 4);
      if (ticks.length < 3) ticks = niceTicks(x[0], x[1], 6);
      return { x, y: [-60, 0], xTicks: ticks.map(v => [v, tickText(v)]), yTicks: [-60, -40, -20, 0].map(v => [v, tickText(v)]), yGrid: [-60, -50, -40, -30, -20, -10, 0], xTitle: `offset from Re f (${pk ? pk.unit : 'MHz'})` };
    }
    const lTicks = [2, 4, 6, 8, 10, 12].map(v => [v, tickText(v)]);
    if (id === 'zeros-re') return { x: P.zerosRe.frame.x.slice(), y: P.zerosRe.frame.y.slice(), xTicks: lTicks, yTicks: [0, 5, 10, 15, 20].map(v => [v, tickText(v)]), yGrid: [0, 5, 10, 15, 20], xTitle: 'L (nH)' };
    const [a, b] = P.zerosWidth.frame.y, decades = [];
    for (let p = Math.round(a); p <= Math.round(b); p++) decades.push(p);
    return { x: P.zerosWidth.frame.x.slice(), y: [a, b], xTicks: lTicks, yTicks: decades.map(p => [p, decadeText(p)]), yGrid: decades, xTitle: 'L (nH)' };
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
  function seriesMarkup(id, style, d) {
    const dash = (style.dash ? ` stroke-dasharray="${style.dash}"` : '') + (style.cap ? ` stroke-linecap="${style.cap}"` : '');
    return `<g class="plot-series" data-series="${id}" data-role="${style.role}" stroke="var(--plot-${style.role})" stroke-width="${style.width}" fill="none"${dash}><path d="${d}"/></g>`;
  }
  function circlesMarkup(id, points, f) {
    if (!points.length) return '';
    const c = points.map(([x, y]) => `<circle cx="${r2(f.X(x))}" cy="${r2(f.Y(y))}" r="${MARK_RADIUS}"/>`).join('');
    return `<g class="plot-series" data-series="${id}" data-role="primary" stroke="var(--plot-primary)" stroke-width="${STYLES.marks.width}" fill="var(--panel)">${c}</g>`;
  }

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
    const xt = f.bottom + 40, mid = (f.top + f.bottom) / 2, yx = 18;
    s += `<text x="${r2(f.left + f.fw / 2)}" y="${xt}" text-anchor="middle" font-size="${FONT}" data-axis="x">${svgText(axes.xTitle)}</text>`;
    boxes.push(textBox(axes.xTitle, f.left + f.fw / 2, xt, 'middle', 'axis'));
    s += `<text x="0" y="0" text-anchor="middle" font-size="${FONT}" data-axis="y" transform="translate(${yx} ${r2(mid)}) rotate(-90)">${svgText(spec.yTitle)}</text>`;
    // rotated by -90 degrees: the text runs upward, its ascent (one font size, as Chrome measures the glyph cell) to the left of x = 18
    // and its descent to the right; a raised run moves further left by its shift
    const w = textWidth(spec.yTitle), shifts = runs(spec.yTitle).map(r => r.shift);
    boxes.push({ kind: 'axis', text: spec.yTitle, x0: yx - FONT + Math.min(0, ...shifts), x1: yx + 0.25 * FONT + Math.max(0, ...shifts), y0: mid - w / 2, y1: mid + w / 2 });
    return { markup: s + '</g>', boxes };
  }

  // The full SVG of one plot at the width w
  function plotMarkup(spec, width, r, uid) {
    const axes = axesSpec(spec.id, r), f = frameAt(axes, width), clip = `${uid}-clip`;
    const ax = axesMarkup(spec, axes, f), P = r.plots;
    let body = '', unclipped = '';
    const vline = x => `M${r2(f.X(x))} ${f.top}V${f.bottom}`;
    // the present L also as an open caret in the top margin, which stays visible where the line lies on a frame edge;
    // at the left corner its tip moves 2 px inside the frame, which keeps it clear of the top tick label
    const caret = x => { const c = Math.max(f.X(x), f.left + 2); return `<g class="plot-series" data-series="present-caret" data-role="accent" stroke="var(--plot-accent)" stroke-width="1.5" fill="none"><path d="M${r2(c - CARET)} ${f.top - 9}H${r2(c + CARET)}L${r2(c)} ${f.top - 2}Z"/></g>`; };
    if (spec.id === 's21') {
      unclipped += seriesMarkup('modes', STYLES.modes, P.s21.modes.map(vline).join(''));
      body += seriesMarkup('transmission', STYLES.transmission, pathData([P.s21.points], f));
    } else if (spec.id === 'lc-peak') {
      const pk = P.lcPeak;
      if (pk) {
        body += seriesMarkup('transmission', STYLES.transmission, pathData([pk.points], f));
        if (pk.halfPowerDb >= axes.y[0] && pk.halfPowerDb <= axes.y[1]) body += seriesMarkup('half', STYLES.half, `M${f.left} ${r2(f.Y(pk.halfPowerDb))}H${f.right}`);
        unclipped += circlesMarkup('crossings', pk.crossings.map(x => [x, pk.halfPowerDb]), f);
      }
    } else if (spec.id === 'zeros-re') {
      body += seriesMarkup('zeros', STYLES.zeros, pathData(P.zerosRe.lines, f));
      body += seriesMarkup('present', STYLES.present, vline(P.zerosRe.L));
      unclipped += caret(P.zerosRe.L) + circlesMarkup('cuts', P.zerosRe.marks, f);
    } else {
      // the first-order width under the modes and wider than them, so that its dashes stay visible where it runs
      // along the LC mode, in print as in every theme
      body += seriesMarkup('formula', STYLES.formula, pathData(P.zerosWidth.formula, f));
      body += seriesMarkup('zeros', STYLES.zeros, pathData(P.zerosWidth.lines, f));
      body += seriesMarkup('present', STYLES.present, vline(P.zerosWidth.L));
      unclipped += caret(P.zerosWidth.L) + circlesMarkup('cuts', P.zerosWidth.marks, f);
    }
    const svg = `<svg xmlns="${SVG_NS}" viewBox="0 0 ${f.width} ${f.height}" width="100%" role="img" aria-label="${esc(spec.title)}" data-output="${spec.id}">` +
      `<defs><clipPath id="${clip}"><rect x="${f.left}" y="${f.top}" width="${f.fw}" height="${f.fh}"/></clipPath></defs>` +
      ax.markup + `<g clip-path="url(#${clip})">${body}</g>` + unclipped + '</svg>';
    return { svg, frame: f, axes, boxes: ax.boxes, axisMarkup: ax.markup };
  }
  // The flag of a plot's note, as the model set it
  function clipFlag(id, r) {
    const P = r.plots;
    if (id === 's21') return P.s21.floor;
    if (id === 'lc-peak') return Boolean(P.lcPeak && P.lcPeak.floor);
    if (id === 'zeros-re') return P.zerosRe.clipped;
    return P.zerosWidth.clipped;
  }

  // The legend under a plot: a sample of each line and its short name, in one row
  function legendEntries(spec) {
    return spec.series.map(id => [STYLES[id].legend, STYLES[id].role, STYLES[id].dash, STYLES[id].width, STYLES[id].cap || null]);
  }
  function legendMarkup(entries) {
    return entries.map(([label, role, dash, width, cap]) => {
      const sample = `<path d="M 1 5 H 25" stroke="var(--plot-${role})" stroke-width="${width}" fill="none"${dash ? ` stroke-dasharray="${dash}"` : ''}${cap ? ` stroke-linecap="${cap}"` : ''}/>`;
      return `<span class="legend-item" style="display:inline-flex;align-items:center;gap:6px;white-space:nowrap"><svg xmlns="${SVG_NS}" width="26" height="10" viewBox="0 0 26 10" style="width:26px;height:10px;flex:0 0 26px;display:inline-block" aria-hidden="true" focusable="false">${sample}</svg><span>${htmlText(label)}</span></span>`;
    }).join('');
  }
  // The width of a legend row: each entry's sample, gap and label, and the gaps between entries
  const LEGEND_GAP = 16;
  const legendWidth = entries => entries.reduce((a, [label]) => a + 26 + 6 + textWidth(label), 0) + LEGEND_GAP * Math.max(0, entries.length - 1);

  StudyLab.register('readout-resonator', function mount(root, ctx) {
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

    // The plots, each a figure with its title, its SVG, its legend and its note
    const grid = make('div', layout.plots, 'lab-plot-row');
    Object.assign(grid.style, { display: 'flex', flexWrap: 'wrap', gap: '0 16px', alignItems: 'flex-start' });
    const outputs = ctx.card.outputs || [];
    const plots = PLOTS.map(spec => {
      const cell = make('div', grid, 'lab-plot-cell');
      Object.assign(cell.style, { flex: CELL_FLEX_NARROW, minWidth: '0', maxWidth: `${MAX_PLOT_WIDTH}px` });
      const figure = make('figure', cell, 'study-plot');
      Object.assign(figure.style, { overflowX: 'auto', margin: '0' });
      const caption = make('figcaption', figure, 'plot-title');
      caption.textContent = (outputs.find(o => o.id === spec.id) || {}).title || spec.title;
      Object.assign(caption.style, { display: 'block' });
      const holder = make('div', figure, 'plot-svg');
      const legend = make('div', figure, 'plot-legend');
      const entries = legendEntries(spec);
      Object.assign(legend.style, { display: 'flex', flexDirection: 'row', flexWrap: 'nowrap', gap: `4px ${LEGEND_GAP}px`, fontSize: `${FONT}px` });
      legend.innerHTML = legendMarkup(entries);
      const note = make('p', figure, 'plot-clip-note');
      Object.assign(note.style, { fontSize: `${FONT}px`, margin: '4px 0 0' });
      note.textContent = CLIP_NOTES[spec.id];
      note.hidden = true;
      return { spec, cell, figure, caption, holder, legend, note, entries, width: 0, markup: null, shownSvg: null };
    });

    // The sweep in L, kept while C_c1, x and C_c stay
    let sweep = null, misses = 0;
    let destroyed = false, last = null;
    function render(p) {
      if (!last) return;
      p.width = figureWidth(p);
      p.markup = plotMarkup(p.spec, p.width, last, `${ctx.id}-${p.spec.id}`);
      if (p.markup.svg !== p.shownSvg) { p.holder.innerHTML = p.markup.svg; p.shownSvg = p.markup.svg; }
      p.note.hidden = !clipFlag(p.spec.id, last);
    }
    function draw() {
      if (destroyed) return;
      const values = ctx.state.all(), s = model.parameters(values);
      if (!sweep || sweep.key !== model.sweepKey(s)) { sweep = model.sweep(s); misses++; }
      last = model.compute(values, sweep);
      for (const p of plots) render(p);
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
      for (const p of plots) if (figureWidth(p) !== p.width) render(p);
    }

    const host = typeof window !== 'undefined' ? window : null;
    const observer = typeof ResizeObserver === 'function' ? new ResizeObserver(() => { if (!destroyed) applyLayout(); }) : null;
    if (observer) { observer.observe(root); for (const p of plots) observer.observe(p.figure); }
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
      // For the checks: the plots, the drawing helpers, the layout and the last update
      plots, PLOTS, STYLES, CLIP_NOTES, FONT, MIN_TEXT, MARGIN, NARROW_BELOW, MIN_WIDTH, DEFAULT_SHOWS, LEGEND_GAP,
      applyLayout, render: () => { for (const p of plots) render(p); },
      runs, svgText, textWidth, tickText, decadeText, niceTicks, axesSpec, frameAt, legendEntries, legendWidth, clipFlag,
      get narrow() { return narrow; },
      get misses() { return misses; },
      get sweep() { return sweep; },
      get last() { return last; }
    };
  });
})();

}).call(window);
