/* bloch-operations: pure model, then SDK view; separate scopes for file://. */
(function(){
/* bloch-operations: gates turn the Bloch vector; noise and relaxation map the whole ball affinely.

   Conventions of the module and of conventions.md (conv-dissipator):
   - sigma_z|0> = +|0>, so |0> is the north pole (0, 0, 1); |psi> = cos(theta/2)|0> + e^{i phi} sin(theta/2)|1>.
   - R_n(angle) = cos(angle/2) I - i sin(angle/2) n.sigma turns m about the unit axis n by the angle, right-handed.
   - A wait under H = -(Delta/2) sigma_z is e^{-iHT} = R_z(-Delta T): |0> is the lower level and the azimuth turns by
     -Delta T. On the card Delta/2pi is in MHz and T in microseconds, so Delta T = 2 pi (Delta/2pi) T.
   - Ramsey: R_y(pi/2), the wait, R_y(pi/2) from |0> gives m = (0, -sin Delta T, -cos Delta T), P1 = cos^2(Delta T/2).
   - A linear, trace-preserving map E acts on m as m -> A m + b with A_jk = Tr[sigma_j E(sigma_k)]/2 and
     b_j = Tr[sigma_j E(I)]/2.
   - Lindblad form D[C]rho = C rho C^dag - {C^dag C, rho}/2. Pure dephasing: C = sigma_z at the rate gamma_phi/2, so the
     transverse components decay at gamma_phi. Damping toward the lower level |0>: C = |0><1| at the rate 1/T1.
   Complex numbers are [re, im], kets [c0, c1], 2 by 2 matrices [[a, b], [c, d]], Bloch vectors and 3 by 3 matrices
   plain arrays. Card angles are in degrees; every function below takes radians unless its name says otherwise. */
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['bloch-operations'] = api;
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
  const M2 = (a, b, c, d) => [[a, b], [c, d]];
  const mmul = (A, B) => [0, 1].map((i) => [0, 1].map((j) => cadd(cmul(A[i][0], B[0][j]), cmul(A[i][1], B[1][j]))));
  const mchain = (...Ms) => Ms.reduce((acc, X) => mmul(acc, X));
  const madd = (A, B) => A.map((row, i) => row.map((x, j) => cadd(x, B[i][j])));
  const msub = (A, B) => A.map((row, i) => row.map((x, j) => csub(x, B[i][j])));
  const mscale = (A, s) => A.map((row) => row.map((x) => cscale(x, s)));
  const mscaleC = (A, z) => A.map((row) => row.map((x) => cmul(x, z)));
  const dagger = (A) => [[cconj(A[0][0]), cconj(A[1][0])], [cconj(A[0][1]), cconj(A[1][1])]];
  const trace = (A) => cadd(A[0][0], A[1][1]);
  const det2 = (A) => csub(cmul(A[0][0], A[1][1]), cmul(A[0][1], A[1][0]));
  const mapply = (A, v) => [cadd(cmul(A[0][0], v[0]), cmul(A[0][1], v[1])), cadd(cmul(A[1][0], v[0]), cmul(A[1][1], v[1]))];
  const mnormDiff = (A, B) => Math.sqrt([0, 1].reduce((s, i) => s + [0, 1].reduce((t, j) => t + cabs2(csub(A[i][j], B[i][j])), 0), 0));
  const ZERO2 = M2(C(0), C(0), C(0), C(0));
  const I2 = M2(C(1), C(0), C(0), C(1));
  const SX = M2(C(0), C(1), C(1), C(0));
  const SY = M2(C(0), C(0, -1), C(0, 1), C(0));
  const SZ = M2(C(1), C(0), C(0), C(-1));
  const PAULI = [SX, SY, SZ];
  const KET0BRA1 = M2(C(0), C(1), C(0), C(0));
  const ndotsigma = (n) => madd(madd(mscale(SX, n[0]), mscale(SY, n[1])), mscale(SZ, n[2]));

  /* ---------- real 3-vectors and 3 by 3 matrices ---------- */
  const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const norm = (a) => Math.sqrt(dot(a, a));
  const add3 = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
  const sub3 = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
  const scale3 = (a, s) => [a[0] * s, a[1] * s, a[2] * s];
  const unit = (a) => { const n = norm(a); return n > 0 ? scale3(a, 1 / n) : [0, 0, 1]; };
  const diag3 = (a, b, c) => [[a, 0, 0], [0, b, 0], [0, 0, c]];
  const m3v = (A, v) => A.map((row) => dot(row, v));
  const m3m = (A, B) => A.map((row) => [0, 1, 2].map((j) => row[0] * B[0][j] + row[1] * B[1][j] + row[2] * B[2][j]));

  /* ---------- states ---------- */
  const ketFromAngles = (theta, phi) => [C(Math.cos(theta / 2)), cscale(cexpi(phi), Math.sin(theta / 2))];
  function normalizeKet(psi) {
    const n = Math.sqrt(cabs2(psi[0]) + cabs2(psi[1]));
    return n > 0 ? [cscale(psi[0], 1 / n), cscale(psi[1], 1 / n)] : [C(1), C(0)];
  }
  function blochFromKet(psi) {
    const [a0, a1] = normalizeKet(psi);
    const c = cmul(cconj(a0), a1);
    return [2 * c[0], 2 * c[1], cabs2(a0) - cabs2(a1)];
  }
  const blochFromAngles = (theta, phi, r = 1) => [r * Math.sin(theta) * Math.cos(phi), r * Math.sin(theta) * Math.sin(phi), r * Math.cos(theta)];
  function anglesFromBloch(m) {
    const r = norm(m);
    if (r < 1e-12) return { r: 0, theta: 0, phi: 0, atPole: true };
    const theta = Math.acos(clamp(m[2] / r, -1, 1));
    let phi = Math.atan2(m[1], m[0]);
    if (phi < 0) phi += TAU;
    if (phi >= TAU) phi -= TAU;
    return { r, theta, phi, atPole: Math.hypot(m[0], m[1]) < 1e-9 * Math.max(1, r) };
  }
  const ketFromBloch = (m) => { const a = anglesFromBloch(m); return ketFromAngles(a.theta, a.phi); };
  const rhoFromBloch = (m) => [[C((1 + m[2]) / 2), C(m[0] / 2, -m[1] / 2)], [C(m[0] / 2, m[1] / 2), C((1 - m[2]) / 2)]];
  const blochFromRho = (rho) => PAULI.map((s) => trace(mmul(rho, s))[0]);
  const purity = (m) => (1 + dot(m, m)) / 2;
  const purityRho = (rho) => trace(mmul(rho, rho))[0];

  /* ---------- rotations ---------- */
  function Urot(n, angle) {
    const u = unit(n);
    return madd(mscale(I2, Math.cos(angle / 2)), mscaleC(ndotsigma(u), C(0, -Math.sin(angle / 2))));
  }
  /* Rodrigues: O = cos a I + sin a [n]x + (1 - cos a) n n^T, the right-hand rotation by a about n. */
  function Orot(n, angle) {
    const u = unit(n), c = Math.cos(angle), s = Math.sin(angle), k = 1 - c;
    const [x, y, z] = u;
    return [
      [c + k * x * x, k * x * y - s * z, k * x * z + s * y],
      [k * y * x + s * z, c + k * y * y, k * y * z - s * x],
      [k * z * x - s * y, k * z * y + s * x, c + k * z * z],
    ];
  }
  /* The 3 by 3 action of a unitary on m: O_jk = Tr(sigma_j U sigma_k U^dag)/2. */
  function orthFromU(U) {
    const Ud = dagger(U);
    return PAULI.map((sj) => PAULI.map((sk) => trace(mchain(sj, U, sk, Ud))[0] / 2));
  }
  /* U = e^{i phase} R_n(angle) with the angle in [0, pi]; for the angle pi the sign of n makes its first nonzero
     component positive. */
  function axisAngleFromU(U) {
    const d = det2(U);
    let beta = carg(d) / 2;
    const V = mscaleC(U, cexpi(-beta));
    let c = trace(V)[0] / 2;
    let ns = PAULI.map((s) => -trace(mmul(V, s))[1] / 2);
    const firstSig = ns.find((x) => Math.abs(x) > 1e-9);
    if (c < -1e-12 || (Math.abs(c) <= 1e-12 && firstSig !== undefined && firstSig < 0)) {
      c = -c; ns = ns.map((x) => -x); beta += PI;
    }
    const s = norm(ns);
    const angle = 2 * Math.atan2(s, Math.max(c, 0));
    const n = s > 1e-12 ? scale3(ns, 1 / s) : [0, 0, 1];
    let phase = beta % TAU;
    if (phase > PI) phase -= TAU;
    if (phase <= -PI) phase += TAU;
    return { n, angle, phase };
  }

  /* ---------- gates ---------- */
  const r2 = Math.SQRT1_2;
  const GATE_LIST = [
    { id: 'X', label: 'X', tex: '\\hat X', matrixTex: '\\begin{pmatrix}0&1\\\\1&0\\end{pmatrix}', axisName: '\\hat x', U: SX },
    { id: 'Y', label: 'Y', tex: '\\hat Y', matrixTex: '\\begin{pmatrix}0&-i\\\\i&0\\end{pmatrix}', axisName: '\\hat y', U: SY },
    { id: 'Z', label: 'Z', tex: '\\hat Z', matrixTex: '\\begin{pmatrix}1&0\\\\0&-1\\end{pmatrix}', axisName: '\\hat z', U: SZ },
    { id: 'H', label: 'H', tex: '\\mathrm{H}', matrixTex: '\\frac{1}{\\sqrt2}\\begin{pmatrix}1&1\\\\1&-1\\end{pmatrix}', axisName: '(\\hat x+\\hat z)/\\sqrt2', U: mscale(M2(C(1), C(1), C(1), C(-1)), r2) },
    { id: 'S', label: 'S', tex: '\\mathrm{S}', matrixTex: '\\begin{pmatrix}1&0\\\\0&i\\end{pmatrix}', axisName: '\\hat z', U: M2(C(1), C(0), C(0), C(0, 1)) },
    { id: 'T', label: 'T', tex: '\\mathrm{T}', matrixTex: '\\begin{pmatrix}1&0\\\\0&e^{i\\pi/4}\\end{pmatrix}', axisName: '\\hat z', U: M2(C(1), C(0), C(0), cexpi(PI / 4)) },
    { id: 'SX', label: '√X', tex: '\\sqrt{\\hat X}', matrixTex: '\\frac12\\begin{pmatrix}1+i&1-i\\\\1-i&1+i\\end{pmatrix}', axisName: '\\hat x', U: mscale(M2(C(1, 1), C(1, -1), C(1, -1), C(1, 1)), 0.5) },
  ];
  GATE_LIST.forEach((g) => Object.assign(g, axisAngleFromU(g.U)));
  const gate = (id) => GATE_LIST.find((g) => g.id === id);

  /* ---------- sequence items: a gate, a rotation R_n(angle), or the wait ---------- */
  const deltaT = (values) => TAU * values.det * values.wait;
  function itemFromGate(id) {
    const g = gate(id);
    if (!g) throw new Error('Unknown gate ' + id);
    return { kind: 'gate', id, label: g.label, tex: g.tex, matrixTex: g.matrixTex, axisName: g.axisName, U: g.U, n: g.n, angle: g.angle, phase: g.phase };
  }
  function itemFromRotation(thetaDeg, phiDeg, angleDeg) {
    const n = blochFromAngles(thetaDeg * DEG, phiDeg * DEG), a = angleDeg * DEG;
    return { kind: 'rot', label: 'R', tex: '\\hat R_{\\mathbf n}(' + piTex(a) + ')', U: Urot(n, a), n, angle: a, phase: 0, thetaDeg, phiDeg, angleDeg };
  }
  const RAMSEY_PULSE = () => Object.assign(itemFromRotation(90, 90, 90), { tex: '\\hat R_y(\\pi/2)', axisName: '\\hat y', matrixTex: '\\tfrac{1}{\\sqrt2}\\begin{pmatrix}1&-1\\\\1&1\\end{pmatrix}' });
  const WAIT = () => ({ kind: 'wait', label: 'wait', tex: 'e^{-i\\hat HT}', axisName: '\\hat z' });
  /* The wait is resolved with the card's detuning and wait each time, so a sequence follows both knobs. */
  function resolve(item, values) {
    if (item.kind !== 'wait') return item;
    const a = -deltaT(values);
    return Object.assign({}, item, { U: Urot([0, 0, 1], a), n: [0, 0, 1], angle: a, phase: 0 });
  }
  const ramseySequence = () => [RAMSEY_PULSE(), WAIT(), RAMSEY_PULSE()];
  /* One step on a state {m, ket}: a pure state keeps its ket, a mixed one is turned by the 3 by 3 rotation. */
  function applyItem(item, st) {
    if (st.ket) {
      const ket = mapply(item.U, st.ket);
      return { m: blochFromKet(ket), ket };
    }
    return { m: m3v(orthFromU(item.U), st.m), ket: null };
  }
  /* The arc of one step: the vector turned about the item's axis by equal parts of its angle, at most 2 degrees apart. */
  function arc(item, m0) {
    const N = Math.min(720, Math.max(16, Math.ceil(Math.abs(item.angle) / (2 * DEG))));
    const pts = [];
    for (let k = 0; k <= N; k++) pts.push(m3v(Orot(item.n, item.angle * k / N), m0));
    return pts;
  }
  function runSequence(items, start, values) {
    const steps = [];
    let st = start;
    for (const raw of items) {
      const item = resolve(raw, values);
      const next = applyItem(item, st);
      steps.push({ item, m0: st.m, m1: next.m, ket0: st.ket, ket1: next.ket });
      st = next;
    }
    return { steps, final: st };
  }
  /* Product of the unitaries in order of application (first item first): U = U_k ... U_2 U_1. */
  const productInOrder = (Us) => Us.reduce((acc, U) => mmul(U, acc), I2);
  const FRINGE_SAMPLES = 241, WAIT_MAX = 2;
  function fringe(items, start, values) {
    const out = [];
    for (let i = 0; i < FRINGE_SAMPLES; i++) {
      const T = WAIT_MAX * i / (FRINGE_SAMPLES - 1);
      const f = runSequence(items, start, Object.assign({}, values, { wait: T })).final;
      out.push([T, (1 - f.m[2]) / 2]);
    }
    return out;
  }
  /* The module's Ramsey solution from |0>. */
  function ramsey(nuMHz, Tus) {
    const dT = TAU * nuMHz * Tus;
    return { dT, P1: Math.cos(dT / 2) ** 2, m: [0, -Math.sin(dT), -Math.cos(dT)] };
  }

  /* ---------- channels: Kraus operators and the affine map m -> A m + b ---------- */
  const applyKraus = (Ks, rho) => Ks.reduce((acc, k) => madd(acc, mchain(k.K, rho, dagger(k.K))), ZERO2);
  const krausCompleteness = (Ks) => Ks.reduce((acc, k) => madd(acc, mmul(dagger(k.K), k.K)), ZERO2);
  /* A_jk = Tr(sigma_j E(sigma_k))/2, b_j = Tr(sigma_j E(I))/2. */
  function affineFromKraus(Ks) {
    const E = (X) => applyKraus(Ks, X);
    const EI = E(I2);
    const b = PAULI.map((s) => trace(mmul(s, EI))[0] / 2);
    const Es = PAULI.map((s) => E(s));
    const A = PAULI.map((sj) => Es.map((Ek) => trace(mmul(sj, Ek))[0] / 2));
    return { A, b };
  }
  const applyAffine = (A, b, m) => add3(m3v(A, m), b);
  function dephasingKraus(lam) {
    return [
      { K: mscale(I2, Math.sqrt((1 + lam) / 2)), name: 'K_0', tex: '\\sqrt{1-q}\\;\\hat I' },
      { K: mscale(SZ, Math.sqrt((1 - lam) / 2)), name: 'K_1', tex: '\\sqrt{q}\\;\\hat Z' },
    ];
  }
  function dampingKraus(e1) {
    return [
      { K: M2(C(1), C(0), C(0), C(Math.sqrt(e1))), name: 'K_0', tex: '|0\\rangle\\langle0|+e^{-t/2T_1}|1\\rangle\\langle1|' },
      { K: M2(C(0), C(Math.sqrt(1 - e1)), C(0), C(0)), name: 'K_1', tex: '\\sqrt{1-e^{-t/T_1}}\\;|0\\rangle\\langle1|' },
    ];
  }
  const CHANNELS = ['bitflip', 'dephase', 'damp', 'depol', 't1t2'];
  /* bitflip {p}; dephase {gt = t/T2 = gamma_phi t}; damp {gt = t/T1}; depol {p};
     t1t2 {T1, T2, t, delta}: times in microseconds, delta = Delta in rad per microsecond; T2 is held at most 2 T1. */
  function channel(id, par) {
    if (id === 'bitflip') {
      const p = clamp(par.p, 0, 1);
      return {
        id, unital: true,
        kraus: [
          { K: mscale(I2, Math.sqrt(1 - p)), name: 'K_0', tex: '\\sqrt{1-p}\\;\\hat I' },
          { K: mscale(SX, Math.sqrt(p)), name: 'K_1', tex: '\\sqrt{p}\\;\\hat X' },
        ],
        A: diag3(1, 1 - 2 * p, 1 - 2 * p), b: [0, 0, 0],
      };
    }
    if (id === 'dephase') {
      const lam = Math.exp(-Math.max(0, par.gt));
      return { id, unital: true, q: (1 - lam) / 2, kraus: dephasingKraus(lam), A: diag3(lam, lam, 1), b: [0, 0, 0] };
    }
    if (id === 'damp') {
      const e1 = Math.exp(-Math.max(0, par.gt)), h = Math.sqrt(e1);
      return { id, unital: false, kraus: dampingKraus(e1), A: diag3(h, h, e1), b: [0, 0, 1 - e1] };
    }
    if (id === 'depol') {
      const p = clamp(par.p, 0, 1), q = Math.sqrt(p / 4);
      return {
        id, unital: true,
        kraus: [
          { K: mscale(I2, Math.sqrt(1 - 3 * p / 4)), name: 'K_0', tex: '\\sqrt{1-3p/4}\\;\\hat I' },
          { K: mscale(SX, q), name: 'K_1', tex: '\\tfrac{\\sqrt p}{2}\\,\\hat X' },
          { K: mscale(SY, q), name: 'K_2', tex: '\\tfrac{\\sqrt p}{2}\\,\\hat Y' },
          { K: mscale(SZ, q), name: 'K_3', tex: '\\tfrac{\\sqrt p}{2}\\,\\hat Z' },
        ],
        A: diag3(1 - p, 1 - p, 1 - p), b: [0, 0, 0],
      };
    }
    if (id === 't1t2') {
      const T1 = Math.max(1e-9, par.T1), T2 = Math.min(Math.max(1e-9, par.T2), 2 * T1), t = Math.max(0, par.t);
      const delta = par.delta || 0;
      const gphi = Math.max(0, 1 / T2 - 1 / (2 * T1));
      const e1 = Math.exp(-t / T1), lam = Math.exp(-gphi * t), e2 = Math.exp(-t / T2);
      const Uz = Urot([0, 0, 1], -delta * t);
      const kraus = [];
      dephasingKraus(lam).forEach((kp, i) => dampingKraus(e1).forEach((kd, j) => {
        const K = mchain(Uz, kp.K, kd.K);
        if (mnormDiff(K, ZERO2) > 1e-12) kraus.push({ K, name: 'K_{' + i + j + '}', tex: null });
      }));
      const A = m3m(Orot([0, 0, 1], -delta * t), diag3(e2, e2, e1));
      return { id, unital: false, kraus, A, b: [0, 0, 1 - e1], gphi, T2used: T2, clamped: par.T2 > 2 * T1 };
    }
    throw new Error('Unknown channel ' + id);
  }
  /* Lindblad right-hand side d rho/dt = -i[H, rho] + sum_k rate_k D[C_k] rho, and a fixed-step RK4 solution. */
  function lindbladRHS(rho, H, ops) {
    let out = mscaleC(msub(mmul(H, rho), mmul(rho, H)), C(0, -1));
    for (const [Cop, rate] of ops) {
      const Cd = dagger(Cop), CdC = mmul(Cd, Cop);
      const D = msub(mchain(Cop, rho, Cd), mscale(madd(mmul(CdC, rho), mmul(rho, CdC)), 0.5));
      out = madd(out, mscale(D, rate));
    }
    return out;
  }
  function lindbladEvolve(rho, H, ops, t, steps = 2000) {
    const h = t / steps;
    let r = rho;
    for (let i = 0; i < steps; i++) {
      const k1 = lindbladRHS(r, H, ops);
      const k2 = lindbladRHS(madd(r, mscale(k1, h / 2)), H, ops);
      const k3 = lindbladRHS(madd(r, mscale(k2, h / 2)), H, ops);
      const k4 = lindbladRHS(madd(r, mscale(k3, h)), H, ops);
      r = madd(r, mscale(madd(madd(k1, mscale(k2, 2)), madd(mscale(k3, 2), k4)), h / 6));
    }
    return r;
  }

  /* ---------- random numbers and the dephasing ensemble ---------- */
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
  /* N copies of m, each turned about z by an angle drawn from a normal distribution with standard deviation
     sqrt(2 gamma_phi t); the mean of cos(angle) is e^{-gamma_phi t}, the factor of the channel. */
  function dephasingEnsemble(m, gt, N, rand) {
    const sigma = Math.sqrt(2 * Math.max(0, gt));
    const copies = [];
    let avg = [0, 0, 0];
    for (let i = 0; i < N; i++) {
      const v = m3v(Orot([0, 0, 1], sigma * gaussian(rand)), m);
      copies.push(v);
      avg = add3(avg, v);
    }
    return { sigma, copies, avg: scale3(avg, 1 / Math.max(1, N)) };
  }
  const ensembleSeed = (draw) => draw * 104729 + 7;

  /* ---------- the card ---------- */
  const DEFAULTS = Object.freeze({
    part: 'gates', theta0: 0, phi0: 0, r0: 1,
    seq: 'ramsey', rot_theta: 90, rot_phi: 0, rot_angle: 90, det: 1, wait: 0.25,
    channel: 'bitflip', p_flip: 0, gphi_t: 0, g1_t: 0, p_depol: 0, T1: 20, T2: 15, t_us: 0, det_khz: 0, copies: 0,
  });
  const RANGES = {
    theta0: [0, 180], phi0: [0, 360], r0: [0, 1], rot_theta: [0, 180], rot_phi: [0, 360], rot_angle: [-360, 360],
    det: [-2, 2], wait: [0, 2], p_flip: [0, 1], gphi_t: [0, 3], g1_t: [0, 4], p_depol: [0, 1],
    T1: [2, 60], T2: [1, 120], t_us: [0, 100], det_khz: [-100, 100],
  };
  const CHOICES = { part: ['gates', 'noise'], seq: ['own', 'ramsey'], channel: CHANNELS, copies: [0, 20, 100, 500] };
  function parameters(values = {}) {
    if (!values || typeof values !== 'object') throw new TypeError('parameters must be an object');
    const out = Object.assign({}, DEFAULTS);
    for (const [k, v] of Object.entries(values)) {
      if (!(k in DEFAULTS)) throw new Error('Unknown parameter ' + k);
      if (k in RANGES) {
        if (typeof v !== 'number' || !Number.isFinite(v)) throw new TypeError(k + ' must be a finite number');
        out[k] = clamp(v, RANGES[k][0], RANGES[k][1]);
      } else if (!CHOICES[k].includes(v)) throw new RangeError('Unknown ' + k + ' ' + v);
      else out[k] = v;
    }
    return out;
  }
  /* The start state of the card: a ket on the sphere when r0 = 1, a point inside otherwise. */
  function initialState(values) {
    const q = parameters(values);
    if (q.r0 >= 1 - 1e-12) {
      const ket = ketFromAngles(q.theta0 * DEG, q.phi0 * DEG);
      return { m: blochFromKet(ket), ket };
    }
    return { m: blochFromAngles(q.theta0 * DEG, q.phi0 * DEG, q.r0), ket: null };
  }
  /* The channel's strength knob: its card id, range and the parameters it gives the channel. */
  const STRENGTH = {
    bitflip: { key: 'p_flip', range: [0, 1], params: (q, x) => ({ p: x }) },
    dephase: { key: 'gphi_t', range: [0, 3], params: (q, x) => ({ gt: x }) },
    damp: { key: 'g1_t', range: [0, 4], params: (q, x) => ({ gt: x }) },
    depol: { key: 'p_depol', range: [0, 1], params: (q, x) => ({ p: x }) },
    t1t2: { key: 't_us', range: [0, 100], params: (q, x) => ({ T1: q.T1, T2: q.T2, t: x, delta: TAU * q.det_khz * 1e-3 }) },
  };
  const channelAt = (q, x) => channel(q.channel, STRENGTH[q.channel].params(q, x));
  const PATH_SAMPLES = 161;
  /* The noise part: the input, the map at the card's strength, the output, and the output and its purity as the
     strength runs over its whole range. */
  function noise(values) {
    const q = parameters(values);
    const s = STRENGTH[q.channel], x = q[s.key];
    const input = initialState(q);
    const ch = channelAt(q, x);
    const out = applyAffine(ch.A, ch.b, input.m);
    const path = [], purities = [];
    for (let i = 0; i < PATH_SAMPLES; i++) {
      const xi = s.range[0] + (s.range[1] - s.range[0]) * i / (PATH_SAMPLES - 1);
      const c = channelAt(q, xi);
      const o = applyAffine(c.A, c.b, input.m);
      path.push(o);
      purities.push([xi, purity(o)]);
    }
    return { params: q, strengthKey: s.key, strength: x, range: s.range, input, channel: ch, out, purityIn: purity(input.m), purityOut: purity(out), path, purities };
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
  const matTex = (Mx, d = 3) => '\\begin{pmatrix}' + Mx.map((row) => row.map((z) => cTex(z, d)).join('&')).join('\\\\') + '\\end{pmatrix}';
  const mat3Tex = (A, d = 3) => '\\begin{pmatrix}' + A.map((row) => row.map((x) => num(x, d)).join('&')).join('\\\\') + '\\end{pmatrix}';
  const vecTex = (v, d = 3) => '(' + v.map((x) => num(x, d)).join(',\\,') + ')';
  const colTex = (v, d = 3) => '\\begin{pmatrix}' + v.map((x) => num(x, d)).join('\\\\') + '\\end{pmatrix}';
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

  return {
    PI, TAU, DEG, clamp,
    C, cadd, csub, cmul, cconj, cscale, cabs, cabs2, carg, cexpi, M2, mmul, mchain, madd, msub, mscale, mscaleC, dagger,
    trace, det2, mapply, mnormDiff, ZERO2, I2, SX, SY, SZ, PAULI, KET0BRA1, ndotsigma,
    dot, norm, add3, sub3, scale3, unit, diag3, m3v, m3m,
    ketFromAngles, normalizeKet, blochFromKet, blochFromAngles, anglesFromBloch, ketFromBloch, rhoFromBloch, blochFromRho,
    purity, purityRho,
    Urot, Orot, orthFromU, axisAngleFromU, GATE_LIST, gate,
    deltaT, itemFromGate, itemFromRotation, RAMSEY_PULSE, WAIT, resolve, ramseySequence, applyItem, arc, runSequence,
    productInOrder, fringe, FRINGE_SAMPLES, WAIT_MAX, ramsey,
    applyKraus, krausCompleteness, affineFromKraus, applyAffine, dephasingKraus, dampingKraus, CHANNELS, channel,
    lindbladRHS, lindbladEvolve,
    rng, gaussian, dephasingEnsemble, ensembleSeed,
    DEFAULTS, parameters, initialState, STRENGTH, channelAt, noise, PATH_SAMPLES,
    num, cTex, matTex, mat3Tex, vecTex, colTex, piTex, ketTex,
  };
});

}).call(window);
(function(){
/* bloch-operations view: the sphere (an SVG of our own, drawn below) beside two parts. Gates: apply a gate now or add
   it to a sequence, play the sequence from the start state, and read the fringe of the wait. Noise and relaxation: the
   affine map of a process on the whole ball, its Kraus operators, the output and its purity. */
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
.bl-root .bl-start{display:flex;flex-wrap:wrap;gap:6px;align-items:center;margin:0 0 10px;font-size:13px;color:var(--muted)}
.bl-root .bl-chips{display:flex;flex-wrap:wrap;gap:6px;margin:4px 0 8px}
.bl-root .bl-chips button,.bl-root .bl-start button{font-size:14px;padding:3px 10px;min-height:32px}
.bl-root .bl-seg{display:flex;flex-wrap:wrap;gap:4px;margin:4px 0 8px}
.bl-root .bl-seg button[aria-pressed=true]{border-color:var(--teal);box-shadow:inset 0 0 0 1px var(--teal)}
.bl-root .bl-seqstage{margin:2px 4px 6px}
.bl-root .bl-seqlabel{font-size:12px;color:var(--muted)}
.bl-root .bl-seqstage .bl-row{margin:4px 0 0}
.bl-root .bl-queue{display:flex;flex-wrap:wrap;gap:6px;min-height:36px;align-items:center;padding:6px;border:1px dashed var(--line);border-radius:6px;margin:6px 0}
.bl-root .bl-queue .bl-empty{color:var(--muted);font-size:13px}
.bl-root .bl-qchip{display:inline-flex;align-items:center;gap:4px;border:1px solid var(--line);background:var(--raised);border-radius:14px;padding:1px 4px 1px 9px;font-size:13px}
.bl-root .bl-qchip.now{border-color:var(--bl-gold);box-shadow:0 0 0 1px var(--bl-gold)}
.bl-root .bl-qchip button{min-height:22px;padding:0 6px;border:0;background:none;font-size:13px;color:var(--muted)}
.bl-root .bl-defs,.bl-root .bl-kraus{display:flex;flex-wrap:wrap;gap:4px 18px;align-items:center;margin:2px 0 8px;font-size:15px;overflow-x:auto}
.bl-root .bl-defs>span,.bl-root .bl-kraus>span{min-width:0;max-width:100%}
.bl-root .bl-why{border-left:3px solid var(--teal);padding:4px 0 4px 12px;margin:10px 0 4px;font-size:13.5px;line-height:1.5}
.bl-root .bl-why.up{border-left-color:var(--red)}
.bl-root h5.bl-h5{font:600 13px var(--sans);margin:10px 0 4px;color:var(--text)}
.bl-root .bl-desc{font-size:13.5px;line-height:1.5;margin:4px 0 6px}
`;

  /* Texts for each process: what it does, its definition, what happens to the ball, and whether purity can rise. */
  const WHY_UP = 'Purity can rise here. This process moves the center $\\hat I/2$ toward the pure state $|0\\rangle$, so a mixed start ends purer: try the start $\\hat I/2$. A process that leaves $\\hat I/2$ in place never raises the purity.';
  const CH = {
    bitflip: {
      xLabel: 'Flip probability p',
      desc: 'With probability $p$ the qubit is flipped by $\\hat X$; otherwise it is left alone.',
      def: ['\\hat\\rho\\to(1-p)\\,\\hat\\rho+p\\,\\hat X\\hat\\rho\\hat X'],
      note: '$m_x$ stays; $m_y$ and $m_z$ scale by $1-2p$. At $p=\\tfrac12$ the ball collapses onto the $x$ axis; beyond it the ball opens again, turned by $\\pi$ about $x$.',
      why: 'Purity cannot rise: the output mixes $\\hat\\rho$ with $\\hat X\\hat\\rho\\hat X$, which is exactly as pure, and a mixture is never purer than its parts.',
      up: false,
    },
    dephase: {
      xLabel: 'Time t/T2',
      desc: 'The relative phase of $|0\\rangle$ and $|1\\rangle$ is lost at the rate $\\gamma_\\varphi=1/T_2$; the populations stay. It is a phase flip $\\hat Z$ with probability $q$, where $1-2q=e^{-t/T_2}$.',
      def: ['\\hat\\rho\\to(1-q)\\,\\hat\\rho+q\\,\\hat Z\\hat\\rho\\hat Z', '\\rho_{01}\\to\\rho_{01}\\,e^{-t/T_2}'],
      note: '$m_x$ and $m_y$ shrink by $e^{-t/T_2}$; $m_z$ stays. The ball squashes onto the $z$ axis.',
      why: 'Purity cannot rise: $m_x$ and $m_y$ only shrink and $m_z$ stays, so $|\\mathbf m|$ cannot grow.',
      up: false,
    },
    damp: {
      xLabel: 'Time t/T1',
      desc: 'Energy leaks out to the surroundings. Under $\\hat H=-\\tfrac12\\Delta\\hat\\sigma_z$ the lower level is $|0\\rangle$, the north pole, so every state relaxes toward it.',
      def: ['P_1\\to P_1\\,e^{-t/T_1}', '\\rho_{01}\\to\\rho_{01}\\,e^{-t/2T_1}'],
      note: '$P_1$ shrinks by $e^{-t/T_1}$ and $m_x,m_y$ by $e^{-t/2T_1}$: the ball shrinks toward the north pole. The jump $|0\\rangle\\langle1|$ is this module\'s $\\hat\\sigma_+$: it raises the $\\hat\\sigma_z$ eigenvalue but lowers the energy.',
      why: WHY_UP,
      up: true,
    },
    depol: {
      xLabel: 'Replacement probability p',
      desc: 'With probability $p$ the state is replaced by the fully mixed state $\\hat I/2$.',
      def: ['\\hat\\rho\\to(1-p)\\,\\hat\\rho+p\\,\\hat I/2'],
      note: '$\\mathbf m\\to(1-p)\\,\\mathbf m$: the ball shrinks evenly toward its center.',
      why: 'Purity cannot rise: every direction shrinks by the same factor $1-p$.',
      up: false,
    },
    t1t2: {
      xLabel: 'Elapsed time t (μs)',
      desc: 'Damping and pure dephasing at once, with the free precession of $\\hat H=-\\tfrac12\\Delta\\hat\\sigma_z$; the lower level $|0\\rangle$ is the north pole.',
      def: ['P_1\\to P_1\\,e^{-t/T_1}', '\\rho_{01}\\to\\rho_{01}\\,e^{i\\Delta t}e^{-t/T_2}', '\\frac1{T_2}=\\frac1{2T_1}+\\gamma_\\varphi'],
      note: '$m_x,m_y$ shrink by $e^{-t/T_2}$ and turn by $-\\Delta t$ about $z$; $P_1$ shrinks by $e^{-t/T_1}$.',
      why: WHY_UP,
      up: true,
    },
  };
  const NAMED = [
    { tex: '|0\\rangle', theta0: 0, phi0: 0, r0: 1 },
    { tex: '|1\\rangle', theta0: 180, phi0: 0, r0: 1 },
    { tex: '|+\\rangle', theta0: 90, phi0: 0, r0: 1 },
    { tex: '|-\\rangle', theta0: 90, phi0: 180, r0: 1 },
    { tex: '|{+i}\\rangle', theta0: 90, phi0: 90, r0: 1 },
    { tex: '|{-i}\\rangle', theta0: 90, phi0: 270, r0: 1 },
    { tex: '\\hat I/2', theta0: 0, phi0: 0, r0: 0 },
  ];

  StudyLab.register('bloch-operations', function mount(root, ctx) {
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
    const html = (node, s) => { if (node._s !== s) { node._s = s; node.innerHTML = texText(s); } return node; };
    const button = (parent, label, isTex) => {
      const b = el('button', '', parent);
      b.type = 'button';
      if (isTex) tx(b, label); else html(b, label);
      return b;
    };
    const num = M.num;

    /* ---------- the start-state chips ---------- */
    const startRow = el('div', 'bl-start', layout.plots);
    el('span', '', startRow, 'Start from');
    for (const s of NAMED) {
      const b = button(startRow, s.tex, true);
      b.addEventListener('click', () => setMany({ theta0: s.theta0, phi0: s.phi0, r0: s.r0 }));
    }

    /* ---------- the stage ---------- */
    const grid = el('div', 'bl-grid', layout.plots);
    const stage = el('div', 'bl-stage', grid);
    const svg = doc.createElementNS(SVG_NS, 'svg');
    svg.setAttribute('class', 'bl-sphere');
    svg.setAttribute('role', 'img');
    svg.setAttribute('aria-label', 'Bloch sphere showing the state, the paths of the gates applied to it, or the image of the ball under a process. Drag the background to turn the view.');
    stage.appendChild(svg);
    /* The sequence and its Play button sit under the sphere, where the hand already is. */
    const seqStage = el('div', 'bl-seqstage', stage);
    el('span', 'bl-seqlabel', seqStage, 'Sequence');
    const queueBox = el('div', 'bl-queue', seqStage);
    const seqRow = el('div', 'bl-row', seqStage);
    const playBtn = button(seqRow, 'Play');
    const clearBtn = button(seqRow, 'Clear');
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
    const legendGates = el('div', 'bl-legend', stage);
    legendGates.setAttribute('aria-hidden', 'true');
    legendGates.innerHTML = [
      '<span><svg viewBox="0 0 22 12"><line x1="1" y1="6" x2="15" y2="6" stroke="var(--bl-state)" stroke-width="2.4"/><circle cx="16" cy="6" r="4.5" fill="var(--bl-state)"/></svg>state</span>',
      '<span><svg viewBox="0 0 22 12"><line x1="1" y1="6" x2="21" y2="6" stroke="var(--muted)" stroke-width="1.6" stroke-dasharray="4 3"/></svg>before the step</span>',
      '<span><svg viewBox="0 0 22 12"><line x1="1" y1="6" x2="21" y2="6" stroke="var(--bl-gold)" stroke-width="1.6"/></svg>rotation axis</span>',
      '<span><svg viewBox="0 0 22 12"><line x1="1" y1="6" x2="21" y2="6" stroke="var(--bl-state)" stroke-opacity=".55" stroke-width="1.4"/></svg>path</span>',
    ].join('');
    const legendNoise = el('div', 'bl-legend', stage);
    legendNoise.setAttribute('aria-hidden', 'true');
    legendNoise.innerHTML = [
      '<span><svg viewBox="0 0 22 12"><ellipse cx="11" cy="6" rx="9" ry="5" fill="var(--bl-blue)" fill-opacity=".2" stroke="var(--bl-blue)"/></svg>image of the ball</span>',
      '<span><svg viewBox="0 0 22 12"><line x1="1" y1="6" x2="21" y2="6" stroke="var(--muted)" stroke-width="1.6" stroke-dasharray="4 3"/></svg>start</span>',
      '<span><svg viewBox="0 0 22 12"><line x1="1" y1="6" x2="15" y2="6" stroke="var(--bl-state)" stroke-width="2.4"/><circle cx="16" cy="6" r="4.5" fill="var(--bl-state)"/></svg>output</span>',
      '<span><svg viewBox="0 0 22 12"><line x1="1" y1="6" x2="21" y2="6" stroke="var(--bl-violet)" stroke-width="1.6"/></svg>output as the strength grows</span>',
    ].join('');

    /* ---------- the information column ---------- */
    const info = el('div', 'bl-info', grid);
    const card = (parent, title, question) => {
      const c = el('div', 'bl-card', parent);
      el('h4', 'bl-h', c, title);
      if (question) html(el('p', 'bl-note', c), question);
      return c;
    };
    const roGrid = (parent) => el('div', 'bl-ro', parent);
    const roRow = (g, key) => {
      const k = el('div', 'k', g);
      html(k, key);
      const v = el('div', 'v', g);
      return { k, v, span: el('span', '', v) };
    };

    /* Part A, gates. */
    const gatesBox = el('div', '', info);
    const curCard = card(gatesBox, 'Current state');
    const cg = roGrid(curCard);
    const curM = roRow(cg, 'Bloch vector'), curPur = roRow(cg, 'Purity'), curKet = roRow(cg, 'Ket');
    const curRow = el('div', 'bl-row', curCard);
    const resetCur = button(curRow, 'Reset to the start');
    const clearPaths = button(curRow, 'Clear paths');

    const gateCard = card(gatesBox, 'Gates are rotations', 'Every single-qubit gate turns the Bloch vector about some axis. Which axis, and by how much?');
    const applySeg = el('div', 'bl-seg', gateCard);
    applySeg.setAttribute('role', 'group');
    applySeg.setAttribute('aria-label', 'What a gate button does');
    const segNow = button(applySeg, 'Apply now'), segQueue = button(applySeg, 'Add to sequence');
    const gateChips = el('div', 'bl-chips', gateCard);
    for (const g of M.GATE_LIST) {
      const b = button(gateChips, g.tex, true);
      b.dataset.gate = g.id;
      b.setAttribute('aria-label', 'Gate ' + g.label);
      b.addEventListener('click', () => act(M.itemFromGate(g.id)));
    }
    tx(el('p', 'bl-note', gateCard), '\\hat R_{\\mathbf n}(\\varphi)=\\cos\\tfrac{\\varphi}{2}\\,\\hat I-i\\sin\\tfrac{\\varphi}{2}\\,\\mathbf n\\cdot\\hat{\\boldsymbol\\sigma}');
    const rotRow = el('div', 'bl-row', gateCard);
    const rotBtn = button(rotRow, '');
    const waitBtn = button(rotRow, '');
    html(el('p', 'bl-note', gateCard), 'The axis and angle of $\\hat R_{\\mathbf n}$ and the detuning and length of the wait are knobs of the lab.');
    const gateInfo = el('div', '', gateCard);
    const gTitle = el('h5', 'bl-h5', gateInfo);
    const gg = roGrid(gateInfo);
    const gU = roRow(gg, 'Unitary'), gRot = roRow(gg, 'As a rotation'), gAxis = roRow(gg, 'Axis and angle'), gM = roRow(gg, 'Bloch vector'), gKet = roRow(gg, 'Ket');
    html(el('p', 'bl-note', gateInfo), 'A global phase $e^{i\\beta}$ in front of $\\hat R_{\\mathbf n}$ changes the ket but not the point. A gate acts on a mixed state too: $\\mathbf m$ turns and its length stays.');

    const seqCard = card(gatesBox, 'Sequences', 'The strip under the sphere holds up to eight steps, applied left to right from the start state. What single rotation do they add up to?');
    const ramseyBox = el('div', '', seqCard);
    html(el('p', 'bl-note', ramseyBox), 'From the start state: $\\hat R_y(\\pi/2)$, then a wait $T$ under $\\hat H=-\\tfrac12\\Delta\\hat\\sigma_z$, which turns the azimuth by $-\\Delta T$, then $\\hat R_y(\\pi/2)$ again.');
    const rg = roGrid(ramseyBox);
    const rPrec = roRow(rg, 'Precession'), rPred = roRow(rg, 'Prediction from $|0\\rangle$'), rMeas = roRow(rg, 'After playing');
    const prodBox = el('div', '', seqCard);
    const pg = roGrid(prodBox);
    const pProd = roRow(pg, 'Product'), pRot = roRow(pg, 'As one rotation');

    /* Part B, noise and relaxation. */
    const noiseBox = el('div', '', info);
    const procCard = card(noiseBox, 'Noise and relaxation', 'A process maps every point of the ball to a new point. What does it do to the whole ball, and to the start state?');
    const nDesc = el('p', 'bl-desc', procCard);
    const nDefs = el('div', 'bl-defs', procCard);
    const nWarn = el('div', '', procCard);
    const ng = roGrid(procCard);
    const nIn = roRow(ng, 'Start'), nOut = roRow(ng, 'Output'), nPur = roRow(ng, 'Purity');
    const t2Note = el('p', 'bl-note', procCard);
    const keepRow = el('div', 'bl-row', procCard);
    const keepBtn = button(keepRow, 'Keep the output as the start');
    const ensBox = el('div', '', procCard);
    html(el('p', 'bl-note', ensBox), 'Each copy is turned about $z$ by a random angle with standard deviation $\\sqrt{2t/T_2}$. Every copy keeps its length; their average is the violet arrow.');
    const ensRow = el('div', 'bl-row', ensBox);
    const ensNew = button(ensRow, 'New draw');
    const eg = roGrid(ensBox);
    const ensAvg = roRow(eg, 'Average of the copies');

    const mapCard = card(noiseBox, 'The map of the ball');
    const mg = roGrid(mapCard);
    const mMap = roRow(mg, 'Affine map');
    const mA = roRow(mg, '');
    const mB = el('span', '', mA.v);
    const mapNote = el('p', 'bl-note', mapCard);
    el('h5', 'bl-h5', mapCard, 'Kraus operators');
    html(el('p', 'bl-note', mapCard), '$\\hat\\rho\\to\\sum_k\\hat K_k\\hat\\rho\\hat K_k^\\dagger$ with $\\sum_k\\hat K_k^\\dagger\\hat K_k=\\hat I$');
    const kraus = el('div', 'bl-kraus', mapCard);
    const why = el('div', 'bl-why', mapCard);

    /* ---------- the plots ---------- */
    const fringeBox = el('div', '', layout.plots), purityBox = el('div', '', layout.plots);
    const fringePlot = ctx.plot(fringeBox, {
      title: 'Population of |1⟩ at the end of the sequence',
      x: { label: 'Wait T (μs)', domain: [0, M.WAIT_MAX] },
      y: { label: 'P1 after the sequence', domain: [-0.02, 1.02] },
      legend: true,
    });
    let purityPlot = null, purityLabel = '';

    /* ---------- the sphere ---------- */
    const sphere = createSphere(svg, { idPrefix: ctx.id, onCamera: (cm) => { syncCamera(cm); drawSphere(); } });
    function syncCamera(cm) {
      elKnob.input.value = String(Math.round(cm.el)); elKnob.out.textContent = Math.round(cm.el) + '°';
      azKnob.input.value = String(Math.round(cm.az)); azKnob.out.textContent = Math.round(cm.az) + '°';
    }
    syncCamera(CAMERA);
    const onView = () => { sphere.setCamera({ el: Number(elKnob.input.value), az: Number(azKnob.input.value) }); syncCamera(sphere.getCamera()); drawSphere(); };
    elKnob.input.addEventListener('input', onView);
    azKnob.input.addEventListener('input', onView);
    resetView.addEventListener('click', () => { sphere.setCamera(CAMERA); syncCamera(CAMERA); drawSphere(); });

    /* ---------- state of the gates part (view only) ---------- */
    let busy = false;
    const setMany = (obj) => {
      busy = true;
      try { for (const [k, v] of Object.entries(obj)) state.set(k, v); } finally { busy = false; }
      onState();
    };
    const g = {
      applyMode: 'now', current: M.initialState(state.all()), trails: [], last: null, preview: null, anim: null,
      queue: state.get('seq') === 'ramsey' ? M.ramseySequence() : [], playing: false, playIndex: -1, played: false, result: null, note: '',
    };
    let draw = 1, ensData = null, ensKey = '';
    const startKey = (v) => [v.theta0, v.phi0, v.r0].join();
    let prev = state.all();

    function resetCurrent() {
      finishAnim();
      g.current = M.initialState(state.all());
      g.trails = []; g.last = null; g.played = false; g.result = null;
    }
    function finishAnim() { if (g.anim) g.anim.finish(); }
    function setApplyMode(mode) {
      g.applyMode = mode;
      segNow.setAttribute('aria-pressed', String(mode === 'now'));
      segQueue.setAttribute('aria-pressed', String(mode === 'queue'));
      renderGateButtons();
    }
    segNow.addEventListener('click', () => setApplyMode('now'));
    segQueue.addEventListener('click', () => setApplyMode('queue'));
    function renderGateButtons() {
      const verb = g.applyMode === 'now' ? 'Apply' : 'Add';
      html(rotBtn, verb + ' $\\hat R_{\\mathbf n}(\\varphi)$');
      html(waitBtn, verb + ' the wait $e^{-i\\hat HT}$');
    }
    const rotItem = () => { const v = state.all(); return M.itemFromRotation(v.rot_theta, v.rot_phi, v.rot_angle); };
    rotBtn.addEventListener('click', () => act(rotItem()));
    waitBtn.addEventListener('click', () => act(M.WAIT()));
    resetCur.addEventListener('click', () => { resetCurrent(); renderAll(); });
    clearPaths.addEventListener('click', () => { g.trails = []; drawSphere(); });

    function act(item) {
      if (g.playing) return;
      if (g.applyMode === 'queue') { enqueue(item); return; }
      g.played = false; g.result = null;
      applyAnimated(M.resolve(item, state.all()), null);
    }
    function makeOwn() { if (state.get('seq') === 'ramsey') { ownNow = true; state.set('seq', 'own'); ownNow = false; prev = state.all(); } }
    let ownNow = false;
    function enqueue(item) {
      if (g.queue.length >= 8) { g.note = 'The sequence holds at most eight steps.'; renderQueue(); return; }
      makeOwn();
      g.queue.push(item);
      g.played = false; g.result = null;
      renderAll();
    }
    /* One step, animated along its arc; the state is committed at the end. */
    function applyAnimated(item, done) {
      finishAnim();
      const st0 = g.current, st1 = M.applyItem(item, st0);
      g.last = { item, m0: st0.m, m1: st1.m, ket0: st0.ket, ket1: st1.ket };
      g.preview = null;
      const trail = { pts: M.arc(item, st0.m), upto: 0 };
      g.trails.push(trail);
      if (g.trails.length > 30) g.trails.shift();
      const dur = Math.min(900, 250 + 350 * Math.abs(item.angle) / PI);
      let finished = false, anim = null;
      const finish = () => {
        if (finished) return;
        finished = true;
        if (anim) anim.pause();
        trail.upto = 1;
        g.anim = null;
        g.current = st1;
        renderAll();
        if (done) done();
      };
      g.anim = { item, m0: st0.m, s: 0, finish };
      renderGateInfo();
      anim = ctx.animate({
        duration: dur,
        onFrame: (t) => {
          if (finished) return;
          const u = Math.min(1, Math.max(0, t)), s = u * u * (3 - 2 * u);
          trail.upto = s;
          if (g.anim) g.anim.s = s;
          if (u >= 1) finish(); else drawSphere();
        },
      });
      anim.play();
    }
    /* Play: the whole sequence from the start state, one animated step at a time. */
    function play() {
      if (!g.queue.length || g.playing) return;
      resetCurrent();
      g.playing = true;
      let i = 0;
      const next = () => {
        if (i >= g.queue.length) {
          g.playing = false; g.playIndex = -1; g.played = true;
          g.result = { P1: (1 - g.current.m[2]) / 2, m: g.current.m };
          renderAll();
          return;
        }
        g.playIndex = i;
        renderQueue();
        applyAnimated(M.resolve(g.queue[i++], state.all()), () => { pending = setTimeout(next, 140); });
      };
      next();
    }
    let pending = null;
    /* After a run, a change of the detuning or the wait reruns the sequence at once. */
    function runInstant() {
      const v = state.all();
      const run = M.runSequence(g.queue, M.initialState(v), v);
      g.trails = run.steps.map((s) => ({ pts: M.arc(s.item, s.m0), upto: 1 }));
      const s = run.steps[run.steps.length - 1];
      g.last = s ? { item: s.item, m0: s.m0, m1: s.m1, ket0: s.ket0, ket1: s.ket1 } : null;
      g.current = run.final;
      g.result = { P1: (1 - run.final.m[2]) / 2, m: run.final.m };
    }
    playBtn.addEventListener('click', play);
    clearBtn.addEventListener('click', () => {
      if (g.playing) return;
      makeOwn();
      g.queue = []; g.played = false; g.result = null;
      renderAll();
    });

    /* ---------- noise part actions ---------- */
    keepBtn.addEventListener('click', () => {
      const n = M.noise(state.all());
      const a = M.anglesFromBloch(n.out);
      const next = { r0: Math.min(1, a.r) };
      if (a.r > 1e-9) { next.theta0 = a.theta / DEG; if (!a.atPole) next.phi0 = a.phi / DEG; }
      next[n.strengthKey] = n.range[0];
      setMany(next);
    });
    ensNew.addEventListener('click', () => { draw += 1; ensData = null; renderAll(); });

    /* ---------- rendering ---------- */
    function renderCurrent() {
      const st = g.current;
      tx(curM.span, '\\mathbf m=' + M.vecTex(st.m));
      tx(curPur.span, 'r=' + num(M.norm(st.m)) + ',\\quad\\mathrm{Tr}\\,\\hat\\rho^2=' + num(M.purity(st.m)));
      tx(curKet.span, st.ket ? '|\\psi\\rangle=' + M.ketTex(st.ket) : '\\text{none: the state is mixed}');
    }
    function renderGateInfo() {
      const L = g.last;
      gateInfo.hidden = !L;
      if (!L) return;
      const it = L.item;
      gTitle.textContent = it.kind === 'wait' ? 'Last step: the wait' : it.kind === 'gate' ? 'Last gate: ' + it.label : 'Last step: a rotation';
      const Utex = it.matrixTex || M.matTex(it.U);
      tx(gU.span, (it.kind === 'wait' ? 'e^{-i\\hat HT}' : it.tex) + '=' + Utex);
      const ph = Math.abs(it.phase) > 1e-9 ? 'e^{i\\,' + M.piTex(it.phase) + '}\\,' : '';
      let rot;
      if (it.kind === 'wait') rot = 'e^{-i\\hat HT}=\\hat R_z(-\\Delta T)=\\hat R_z(' + M.piTex(it.angle) + ')';
      else if (it.kind === 'gate') rot = it.tex + '=' + ph + '\\hat R_{\\mathbf n}(' + M.piTex(it.angle) + ')';
      else rot = '\\hat R_{\\mathbf n}(' + M.piTex(it.angle) + '),\\quad e^{i\\beta}=1';
      tx(gRot.span, rot);
      tx(gAxis.span, '\\mathbf n=' + (it.axisName ? it.axisName + '=' : '') + M.vecTex(it.n) + ',\\quad\\varphi=' + M.piTex(it.angle));
      tx(gM.span, M.vecTex(L.m0) + '\\ \\to\\ ' + M.vecTex(L.m1));
      tx(gKet.span, L.ket0 ? M.ketTex(L.ket0) + '\\ \\to\\ ' + M.ketTex(L.ket1) : '\\text{none: the state is mixed}');
    }
    function renderQueue() {
      queueBox.replaceChildren();
      if (!g.queue.length) el('span', 'bl-empty', queueBox, g.note || 'Empty. Choose Add to sequence, then press gates.');
      else {
        g.queue.forEach((it, i) => {
          const chip = el('span', 'bl-qchip' + (i === g.playIndex ? ' now' : ''), queueBox);
          tx(el('span', '', chip), it.tex);
          const x = el('button', '', chip, '×');
          x.type = 'button';
          x.setAttribute('aria-label', 'Remove this step');
          x.addEventListener('click', () => {
            if (g.playing) return;
            makeOwn();
            g.queue.splice(i, 1);
            g.played = false; g.result = null;
            renderAll();
          });
        });
        if (g.note) el('span', 'bl-empty', queueBox, g.note);
      }
      g.note = '';
      playBtn.disabled = g.playing || !g.queue.length;
      clearBtn.disabled = g.playing;
      const v = state.all();
      prodBox.hidden = !g.queue.length;
      if (g.queue.length) {
        const U = M.productInOrder(g.queue.map((it) => M.resolve(it, v).U));
        const a = M.axisAngleFromU(U);
        tx(pProd.span, '\\hat U_{\\mathrm{seq}}=\\hat U_' + g.queue.length + '\\cdots\\hat U_1=' + M.matTex(U));
        const ph = Math.abs(a.phase) > 1e-9 ? 'e^{i\\,' + M.piTex(a.phase) + '}\\,' : '';
        tx(pRot.span, a.angle < 1e-9 ? ph + '\\hat I' : ph + '\\hat R_{\\mathbf n}(' + M.piTex(a.angle) + '),\\ \\mathbf n=' + M.vecTex(a.n));
      }
    }
    function renderRamsey(v) {
      ramseyBox.hidden = v.seq !== 'ramsey';
      if (v.seq !== 'ramsey') return;
      const R = M.ramsey(v.det, v.wait);
      tx(rPrec.span, '\\Delta T=2\\pi\\,(\\Delta/2\\pi)\\,T=' + num(R.dT) + '\\ \\mathrm{rad}');
      tx(rPred.span, 'P_1=\\cos^2(\\Delta T/2)=' + num(R.P1) + ',\\quad\\mathbf m=' + M.vecTex(R.m));
      tx(rMeas.span, g.result ? 'P_1=\\tfrac{1-m_z}{2}=' + num(g.result.P1) + ',\\quad\\mathbf m=' + M.vecTex(g.result.m) : '\\text{press Play}');
    }
    function renderFringe(v) {
      const start = M.initialState(v);
      const pts = M.fringe(g.queue, start, v);
      const endNow = M.runSequence(g.queue, start, v).final;
      fringePlot.update([
        { id: 'fringe', label: 'P1 after the sequence', role: 'primary', points: pts },
        { id: 'now', label: 'the current wait', role: 'secondary', kind: 'scatter', width: 3, points: [[v.wait, (1 - endNow.m[2]) / 2]] },
      ], [{ type: 'vline', x: v.wait, role: 'reference' }]);
      return endNow;
    }
    function ensureEnsemble(n) {
      const q = n.params;
      if (q.channel !== 'dephase' || !q.copies) { ensData = null; return null; }
      const key = [q.theta0, q.phi0, q.r0, q.gphi_t, q.copies, draw].join();
      if (!ensData || ensKey !== key) { ensData = M.dephasingEnsemble(n.input.m, q.gphi_t, q.copies, M.rng(M.ensembleSeed(draw))); ensKey = key; }
      return ensData;
    }
    function renderNoise(v) {
      const n = M.noise(v), q = n.params, spec = CH[q.channel], c = n.channel;
      html(nDesc, spec.desc);
      nDefs.innerHTML = spec.def.map((s) => '<span>' + ctx.tex(s) + '</span>').join('');
      if (q.channel === 't1t2' && c.clamped) ctx.warn(nWarn, `$T_2$ is held at $2T_1=${num(2 * q.T1, 0)}\\ \\mu\\mathrm{s}$: a longer $T_2$ would need a negative dephasing rate.`);
      else ctx.warn(nWarn, null);
      tx(nIn.span, '\\mathbf m_{\\mathrm{in}}=' + M.vecTex(n.input.m));
      tx(nOut.span, "\\mathbf m'=A\\,\\mathbf m_{\\mathrm{in}}+\\mathbf b=" + M.vecTex(n.out));
      tx(nPur.span, "\\mathrm{Tr}\\,\\hat\\rho'^2=" + num(n.purityOut) + '\\quad(\\text{start } ' + num(n.purityIn) + ')');
      t2Note.hidden = q.channel !== 't1t2';
      if (q.channel === 't1t2') html(t2Note, `$T_2\\le 2T_1$: relaxation alone already removes coherence at the rate $1/2T_1$, and the added dephasing rate $\\gamma_\\varphi=1/T_2-1/2T_1$ cannot be negative. Here $\\gamma_\\varphi=${num(c.gphi, 4)}\\ \\mu\\mathrm{s}^{-1}$.`);
      const ens = ensureEnsemble(n);
      ensBox.hidden = !ens;
      if (ens) tx(ensAvg.span, '\\overline{\\mathbf m}=' + M.vecTex(ens.avg) + "\\quad\\text{vs}\\quad\\mathbf m'=" + M.vecTex(n.out));
      tx(mMap.span, "\\mathbf m'=A\\,\\mathbf m+\\mathbf b");
      tx(mA.span, 'A=' + M.mat3Tex(c.A));
      tx(mB, '\\mathbf b=' + M.colTex(c.b));
      html(mapNote, spec.note);
      const kr = c.kraus.map((K) => '\\hat ' + K.name + '=' + (K.tex ? K.tex + '=' : '') + M.matTex(K.K));
      kraus.innerHTML = kr.map((s) => '<span>' + ctx.tex(s) + '</span>').join('');
      html(why, spec.why);
      why.classList.toggle('up', !!spec.up);
      if (!purityPlot || purityLabel !== spec.xLabel) {
        purityBox.replaceChildren();
        purityPlot = ctx.plot(purityBox, {
          title: 'Purity of the output',
          x: { label: spec.xLabel, domain: n.range.slice() },
          y: { label: 'Purity of the output', domain: [0.48, 1.02] },
          legend: true,
        });
        purityLabel = spec.xLabel;
      }
      purityPlot.update([
        { id: 'purity', label: 'purity of the output', role: 'tertiary', points: n.purities },
        { id: 'now', label: 'the current strength', role: 'primary', kind: 'scatter', width: 3, points: [[n.strength, n.purityOut]] },
      ], [{ type: 'hline', y: n.purityIn, role: 'reference' }]);
      return n;
    }
    function drawSphere() {
      const v = state.all();
      const scene = { arrows: [], points: [], curves: [], dots: [] };
      let m;
      if (v.part === 'gates') {
        m = g.current.m;
        for (const t of g.trails) {
          const k = Math.max(2, Math.round(t.upto * (t.pts.length - 1)) + 1);
          scene.curves.push({ pts: t.pts.slice(0, k), color: 'var(--bl-state)', width: 1.5, opacity: 0.55 });
        }
        let axisItem = null;
        if (g.anim) { m = M.m3v(M.Orot(g.anim.item.n, g.anim.item.angle * g.anim.s), g.anim.m0); axisItem = g.anim.item; }
        else if (g.preview) axisItem = g.preview;
        else if (g.last) axisItem = g.last.item;
        if (axisItem) scene.axisLine = { n: axisItem.angle < 0 ? M.scale3(axisItem.n, -1) : axisItem.n, color: 'var(--bl-gold)', sense: Math.abs(axisItem.angle) > 1e-9 };
        const before = g.anim ? g.anim.m0 : (g.last ? g.last.m0 : null);
        if (before && M.norm(M.sub3(before, m)) > 1e-6) scene.arrows.push({ m: before, color: 'var(--muted)', width: 1.6, dash: '4 4', tipR: 4, opacity: 0.9 });
      } else {
        const n = M.noise(v);
        m = n.out;
        scene.ellipsoid = { A: n.channel.A, b: n.channel.b, color: 'var(--bl-blue)' };
        scene.curves.push({ pts: n.path, color: 'var(--bl-violet)', width: 1.8, layer: 'mid' });
        if (M.norm(M.sub3(n.input.m, m)) > 1e-6 && M.norm(n.input.m) > 1e-6) scene.arrows.push({ m: n.input.m, color: 'var(--muted)', width: 1.6, dash: '4 4', tipR: 4, opacity: 0.9 });
        const ens = ensureEnsemble(n);
        if (ens) {
          for (const p of ens.copies) scene.dots.push({ p, color: 'var(--bl-violet)', r: 2.3, opacity: 0.75 });
          scene.arrows.push({ m: ens.avg, color: 'var(--bl-violet)', width: 2, tipR: 4.5 });
        }
      }
      if (M.norm(m) > 1e-6) scene.arrows.push({ m, color: 'var(--bl-state)', width: 2.8 });
      else scene.points.push({ p: [0, 0, 0], color: 'var(--bl-state)', r: 6, label: 'Î/2' });
      sphere.render(scene);
    }
    function renderAll() {
      const v = state.all();
      const gates = v.part === 'gates';
      gatesBox.hidden = !gates; noiseBox.hidden = gates;
      legendGates.hidden = !gates; legendNoise.hidden = gates;
      seqStage.hidden = !gates;
      fringeBox.hidden = !gates; purityBox.hidden = gates;
      let items;
      if (gates) {
        renderCurrent();
        renderGateButtons();
        renderGateInfo();
        renderQueue();
        renderRamsey(v);
        const end = renderFringe(v);
        const R = M.ramsey(v.det, v.wait);
        items = [
          { tex: 'P_1\\ \\text{now}', value: tidy((1 - g.current.m[2]) / 2), digits: 3 },
          { tex: '|\\mathbf m|\\ \\text{now}', value: tidy(M.norm(g.current.m)), digits: 3 },
          { tex: '\\Delta T', value: R.dT, digits: 3, units: 'rad' },
          { tex: 'P_1\\ \\text{after the sequence}', value: tidy((1 - end.m[2]) / 2), digits: 3 },
        ];
      } else {
        const n = renderNoise(v);
        items = [
          { tex: '\\mathrm{Tr}\\,\\hat\\rho_{\\mathrm{in}}^2', value: tidy(n.purityIn), digits: 3 },
          { tex: "\\mathrm{Tr}\\,\\hat\\rho'^2", value: tidy(n.purityOut), digits: 3 },
          { tex: "|\\mathbf m'|", value: tidy(M.norm(n.out)), digits: 3 },
          { tex: "m'_z", value: tidy(n.out[2]), digits: 3 },
        ];
      }
      ctx.readouts(layout.readouts, items);
      drawSphere();
    }
    /* A change of the card: a new start resets the current state; a new Ramsey choice reloads the sequence; after a run
       a new detuning or wait reruns it; a moved rotation knob previews its axis. */
    function onState() {
      const v = state.all();
      if (v.part !== prev.part) finishAnim();
      if (v.seq !== prev.seq && v.seq === 'ramsey' && !g.playing) { g.queue = M.ramseySequence(); g.played = false; g.result = null; }
      if (startKey(v) !== startKey(prev) && !g.playing) resetCurrent();
      else if ((v.det !== prev.det || v.wait !== prev.wait) && g.played && !g.playing && g.queue.some((it) => it.kind === 'wait')) runInstant();
      if (['rot_theta', 'rot_phi', 'rot_angle'].some((k) => v[k] !== prev[k]) && !g.anim) g.preview = rotItem();
      prev = v;
      renderAll();
    }
    const off = state.onChange(() => { if (!busy && !ownNow) onState(); });
    setApplyMode('now');
    renderAll();
    return {
      destroy() {
        off();
        if (pending) clearTimeout(pending);
        finishAnim();
        sphere.destroy();
      },
    };
  });
})();

}).call(window);
