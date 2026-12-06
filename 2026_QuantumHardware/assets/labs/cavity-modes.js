/* cavity-modes: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['cavity-modes'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // Module 16's lab: the modes of an empty rectangular box with perfectly conducting walls,
  // 0 <= x <= L_x, 0 <= y <= L_y, 0 <= z <= L_z, with L_x = r_x L_z, L_y = r_y L_z and r_x, r_y <= 1,
  // so that L_z is the longest side. The closed forms, exact for this box (the panels on the shapes
  // the walls allow, the polarizations, the field operators, the mode count and the mode volume):
  //   j = (n_x, n_y, n_z), n_i >= 0, at most one zero; q = (n_x/r_x, n_y/r_y, n_z), s = |q|;
  //   K = (pi/L_z) q, omega_j = c|K| = pi c s / L_z, f = s c / 2 L_z;
  //   e_x = e_x0 cos(k_x x) sin(k_y y) sin(k_z z) and its companions, k_i = pi n_i / L_i;
  //   e_0,1 = (q_y, -q_x, 0)/sqrt(q_x^2 + q_y^2),
  //   e_0,2 = (q_x q_z, q_y q_z, -(q_x^2 + q_y^2))/(|q| sqrt(q_x^2 + q_y^2)),
  //   and with one zero index the unit vector along that axis (one polarization);
  //   V_eff/V = 1/4 with one zero index, sum_c e_c0^2 / (8 max_c e_c0^2) with none;
  //   E_zpf = sqrt(hbar omega_j / 2 epsilon_0 V_eff), so that |e_j(r_0)| = 2 E_zpf at the maximum;
  //   the count of ranks with omega_j < omega_th against N = V omega_th^3 / 3 pi^2 c^3
  //   = pi r_x r_y s_th^3 / 3, s_th = omega_th / (pi c / L_z).
  // Exact integer keys: P = round(20 r_x), Q = round(20 r_y) (integers 2 to 20 on the slider's steps)
  // and K = (20 n_x Q)^2 + (20 n_y P)^2 + (n_z P Q)^2 = s^2 (P Q)^2, an integer. Ranks (each
  // polarization its own rank) sort by K, then by (n_x, n_y, n_z) in lexicographic order, then by
  // the polarization, through one composite integer below 2^53, up to s = 40, once per box. With
  // t = round(2 s_th) the strict count is the number of ranks with 4K < t^2 (P Q)^2, so a mode at
  // exactly the threshold is not counted. Every condition on a knob value uses P, Q, t and the
  // integer rank, never the slider's floating value. No floating-point sort and no eigenproblem.
  // The box picture (added 2026-12-02): the electric shape e_j and the magnetic shape
  // b_j = curl e_j / omega_j, with b_x = b_x0 sin(k_x x) cos(k_y y) cos(k_z z) and its companions and
  // b_0 = k x e_0 / omega_j, sampled on a grid of 3 n_i points along an axis with n_i > 0 and 2 along an
  // axis with n_i = 0, at the centers of the grid cells. Each field is divided by its own largest
  // magnitude in the box, max_i |e_i0| or max_i |b_i0|; one length scale per field makes the longest
  // possible arrow of that field span 0.9 of a cell along every axis, and arrows below 0.1 of the
  // largest magnitude are left out. The box, in units of L_z, is seen in an orthographic projection
  // from the azimuth phi_v and the elevation theta_v: right u = (-sin phi_v, cos phi_v, 0), up
  // w = (-sin theta_v cos phi_v, -sin theta_v sin phi_v, cos theta_v), toward the viewer d = u x w;
  // the arrows are sorted by the depth r . d of their centers, farthest first. The wall of the two
  // perpendicular to x that is farther from the viewer carries the contours of the cross-section.
  // Arrow lengths (added 2026-12-04): "peak" draws each shape over its own largest magnitude, as above;
  // "instant" draws the field of one mode at the time t, X_j = A cos(omega_j t) and Y_j = -A sin(omega_j t)
  // from a maximum of X_j: the arrows e_j cos(2 pi t/T) and c b_j (-sin(2 pi t/T)), T = 2 pi/omega_j, in
  // units where |e_0| = |c b_0| = 1, on one length scale per unit field (the smaller of the two fields'
  // scales, so no arrow of either passes 0.9 of a cell), and arrows below 0.1 of the larger of the two
  // fields' largest magnitudes at that time, max(max_i|e_i0| |cos|, max_i|c b_i0| |sin|), are left out.
  // Pure arithmetic: no DOM, no storage, no randomness.

  const PI = Math.PI;
  const MINUS = '−';
  const C = 299792458;                       // m/s
  const H = 6.62607015e-34;                  // J s
  const HBAR = H / (2 * PI);
  const EPS0 = 8.8541878128e-12;             // F/m

  // The five controls of the box, then the five of the picture
  const BOX_IDS = Object.freeze(['Lz', 'rx', 'ry', 'rank', 'sth']);
  const VIEW_IDS = Object.freeze(['field', 'az', 'el', 'lengths', 'tT']);
  const IDS = Object.freeze([...BOX_IDS, ...VIEW_IDS]);
  const RANGES = Object.freeze({
    Lz: Object.freeze([1e-4, 10]), rx: Object.freeze([0.1, 1]), ry: Object.freeze([0.1, 1]),
    rank: Object.freeze([1, 30]), sth: Object.freeze([1, 40]),
    az: Object.freeze([-180, 180]), el: Object.freeze([-90, 90]), tT: Object.freeze([0, 1])
  });
  const FIELDS = Object.freeze(['both', 'electric', 'magnetic']);
  // Arrow lengths: each shape over its own largest magnitude, or the field of the mode at the time t/T
  const LENGTHS = Object.freeze(['peak', 'instant']);
  const DEFAULTS = Object.freeze({ Lz: 3, rx: 0.5, ry: 0.8, rank: 1, sth: 10, field: 'both', az: 30, el: 20, lengths: 'peak', tT: 0.125 });
  // The two view buttons of the picture: along x (the far wall face on, as the square plot) and the default view
  const VIEWS = Object.freeze({
    'along-x': Object.freeze({ az: 0, el: 0 }),
    'default-view': Object.freeze({ az: DEFAULTS.az, el: DEFAULTS.el })
  });

  const S_MAX = 40;                          // ranks are computed up to s = 40
  const RANKS_SHOWN = 30;                    // the spectrum shows the lowest 30 ranks
  const GRID = 61;                           // the cross-section's grid, 61 by 61 on [0, 1]^2
  const LEVELS = Object.freeze([0.25, 0.5, 0.75]);
  const ESTIMATE_SAMPLES = 201;              // the continuum estimate on [0, s_th]
  const STAIR_BINS = 1500;                   // the staircase keeps at most two vertices per bin
  const CACHE_BOXES = 12;                    // ladders kept, the most recent boxes
  const WITHIN = 0.01;                       // note (d): within 1 percent
  const OPTICAL = 1e14;                      // note (f): above 100 THz

  // Fixed frames (the count frame follows the threshold and the count)
  const LADDER_X = Object.freeze([0, 31]), LADDER_Y = Object.freeze([0, 5]);
  const SECTION_X = Object.freeze([0, 1]), SECTION_Y = Object.freeze([0, 1]);

  // The composite integer: K * 2^19 + n_x * 2^13 + n_y * 2^7 + n_z * 2 + (sigma - 1), with
  // n_x, n_y, n_z <= 40 < 64 and K <= 1600 * 400^2 < 2^28, so it stays below 2^47
  const SHIFT_K = 524288, SHIFT_X = 8192, SHIFT_Y = 128;

  const NOTES = Object.freeze({
    a: 'One index is zero: the field points along that axis, the mode has one polarization, and $V_{\\mathrm{eff}}=V/4$.',
    b: 'Modes with other indices have the same frequency; their ranks follow the order of the indices.',
    c: 'No mode lies below the threshold.',
    d: 'The exact count is within 1 percent of the continuum estimate.',
    e: 'Every mode below the threshold has a zero index along the shortest side: in this range the box acts as a two-dimensional cavity.',
    f: 'Real metal walls absorb at these frequencies; the model\'s walls are perfect conductors.'
  });
  const NOTE_ORDER = Object.freeze(['a', 'b', 'c', 'd', 'e', 'f']);

  // Readouts in display order: [id, label]
  const READOUTS = Object.freeze([
    ['indices', 'Indices'],
    ['polarization', 'Polarization'],
    ['e0', 'Direction of $\\mathbf e_0$'],
    ['frequency', 'Frequency'],
    ['omega-units', 'Frequency in $\\pi c/L_z$'],
    ['veff', '$V_{\\mathrm{eff}}/V$'],
    ['ezpf', 'Vacuum field $E_{\\mathrm{zpf}}$'],
    ['fundamental', 'Fundamental'],
    ['volume', 'Volume'],
    ['count', 'Modes below threshold'],
    ['estimate', 'Continuum estimate'],
    ['difference', 'Difference']
  ].map(Object.freeze));
  const READOUT_LABELS = Object.freeze(Object.fromEntries(READOUTS));
  const READOUT_GROUPS = Object.freeze([
    Object.freeze({ id: 'this-mode', title: 'This mode', ids: Object.freeze(['indices', 'polarization', 'e0', 'frequency', 'omega-units', 'veff', 'ezpf']) }),
    Object.freeze({ id: 'whole-box', title: 'The whole box', ids: Object.freeze(['fundamental', 'volume', 'count', 'estimate', 'difference']) })
  ]);

  // ---------------------------------------------------------------------------
  // Parameters and their integers
  // ---------------------------------------------------------------------------

  // Card values (ids of lab.yaml), finite numbers clamped to their ranges
  function parameters(params) {
    if (params === null || typeof params !== 'object') throw new TypeError('parameters must be an object');
    for (const key of Object.keys(params)) if (!Object.hasOwn(DEFAULTS, key)) throw new RangeError(`Unknown parameter ${key}`);
    const p = { ...DEFAULTS, ...params };
    for (const [key, [lo, hi]] of Object.entries(RANGES)) {
      const v = p[key];
      if (typeof v !== 'number' || !Number.isFinite(v)) throw new TypeError(`${key} must be a finite number`);
      p[key] = Math.min(hi, Math.max(lo, v));
    }
    if (!FIELDS.includes(p.field)) throw new TypeError(`field must be one of ${FIELDS.join(', ')}`);
    if (!LENGTHS.includes(p.lengths)) throw new TypeError(`lengths must be one of ${LENGTHS.join(', ')}`);
    return p;
  }
  // The integers every condition uses: P = 20 r_x, Q = 20 r_y, t = 2 s_th and the rank
  function integers(p) {
    const clampInt = (v, lo, hi) => Math.min(hi, Math.max(lo, Math.round(v)));
    return {
      P: clampInt(20 * p.rx, 2, 20), Q: clampInt(20 * p.ry, 2, 20),
      rank: clampInt(p.rank, 1, RANKS_SHOWN), t: clampInt(2 * p.sth, 2, 2 * S_MAX), Lz: p.Lz
    };
  }

  // ---------------------------------------------------------------------------
  // The ladder of a box, with exact integer keys
  // ---------------------------------------------------------------------------

  const cache = new Map();
  function build(P, Q) {
    const PQ = P * Q, KMAX = S_MAX * S_MAX * PQ * PQ, out = [];
    for (let nx = 0; nx <= 2 * P; nx++) {
      const a = (20 * nx * Q) ** 2;
      if (a > KMAX) break;
      for (let ny = 0; ny <= 2 * Q; ny++) {
        const b = a + (20 * ny * P) ** 2;
        if (b > KMAX) break;
        for (let nz = 0; nz <= S_MAX; nz++) {
          const K = b + (nz * PQ) ** 2;
          if (K > KMAX) break;
          const zeros = (nx === 0) + (ny === 0) + (nz === 0);
          if (zeros >= 2) continue;          // two zero indices carry no field
          const base = K * SHIFT_K + nx * SHIFT_X + ny * SHIFT_Y + nz * 2;
          out.push(base);
          if (zeros === 0) out.push(base + 1);
        }
      }
    }
    const keys = Float64Array.from(out);
    keys.sort();                             // ascending integers, exact below 2^53
    return { P, Q, keys, length: keys.length };
  }
  function ladder(P, Q) {
    const id = P * 100 + Q;
    let lad = cache.get(id);
    if (lad) { cache.delete(id); cache.set(id, lad); return lad; }
    lad = build(P, Q);
    cache.set(id, lad);
    while (cache.size > CACHE_BOXES) cache.delete(cache.keys().next().value);
    return lad;
  }
  // One rank (index i from 0): the key and the indices
  function entry(lad, i) {
    const c = lad.keys[i], K = Math.floor(c / SHIFT_K), rest = c - K * SHIFT_K;
    const nx = Math.floor(rest / SHIFT_X), ny = Math.floor((rest % SHIFT_X) / SHIFT_Y), nz = Math.floor((rest % SHIFT_Y) / 2);
    const sigma = (rest % 2) + 1, weight = nx && ny && nz ? 2 : 1;
    return { K, nx, ny, nz, sigma, weight };
  }
  // The first index whose composite is at least c (binary search)
  function lowerBound(keys, c) {
    let lo = 0, hi = keys.length;
    while (lo < hi) { const mid = (lo + hi) >>> 1; if (keys[mid] < c) lo = mid + 1; else hi = mid; }
    return lo;
  }
  // The strict count: ranks with 4K < t^2 (PQ)^2, that is K < ceil(t^2 (PQ)^2 / 4)
  function countBelow(lad, t) {
    const T = t * t * (lad.P * lad.Q) ** 2, Kc = Math.floor((T + 3) / 4);
    return lowerBound(lad.keys, Kc * SHIFT_K);
  }
  // Another field-carrying triple with the same key as rank i
  function degenerate(lad, i) {
    const e = entry(lad, i);
    const i0 = lowerBound(lad.keys, e.K * SHIFT_K), i1 = lowerBound(lad.keys, (e.K + 1) * SHIFT_K);
    for (let k = i0; k < i1; k++) {
      const f = entry(lad, k);
      if (f.nx !== e.nx || f.ny !== e.ny || f.nz !== e.nz) return true;
    }
    return false;
  }

  // ---------------------------------------------------------------------------
  // The mode: wavevector, polarization, mode volume, field
  // ---------------------------------------------------------------------------

  // The dimensionless wavevector q = (n_x/r_x, n_y/r_y, n_z) and the unit polarization e_0
  function polarization(nx, ny, nz, sigma, rx, ry) {
    if (nx === 0) return [1, 0, 0];
    if (ny === 0) return [0, 1, 0];
    if (nz === 0) return [0, 0, 1];
    const qx = nx / rx, qy = ny / ry, qz = nz, rho = Math.hypot(qx, qy);
    if (sigma === 1) return [qy / rho, -qx / rho, 0];
    const norm = Math.hypot(qx, qy, qz) * rho;
    return [qx * qz / norm, qy * qz / norm, -(rho * rho) / norm];
  }
  // V_eff/V at the field maximum: 1/4 with one zero index, sum e_c0^2 / 8 max e_c0^2 with none
  function veffRatio(nx, ny, nz, e0) {
    if (nx === 0 || ny === 0 || nz === 0) return 0.25;
    const sq = e0.map(v => v * v);
    return (sq[0] + sq[1] + sq[2]) / (8 * Math.max(sq[0], sq[1], sq[2]));
  }
  // The mode of rank r (from 1) of the box, with every quantity the readouts and plots need
  function mode(ints, lad = ladder(ints.P, ints.Q), r = ints.rank) {
    const e = entry(lad, r - 1), rx = ints.P / 20, ry = ints.Q / 20, LzM = ints.Lz / 100;
    const s = Math.sqrt(e.K) / (ints.P * ints.Q);
    const q = [e.nx / rx, e.ny / ry, e.nz];
    const e0 = polarization(e.nx, e.ny, e.nz, e.sigma, rx, ry);
    const kPhys = [PI * e.nx / (rx * LzM), PI * e.ny / (ry * LzM), PI * e.nz / LzM];
    const f = s * C / (2 * LzM), omega = 2 * PI * f;
    const veff = veffRatio(e.nx, e.ny, e.nz, e0), V = rx * ry * LzM ** 3;
    const ezpf = Math.sqrt(HBAR * omega / (2 * EPS0 * veff * V));
    return { ...e, rank: r, rx, ry, LzM, s, q, e0, k: kPhys, f, omega, veff, V, ezpf, sides: [rx * LzM, ry * LzM, LzM] };
  }
  // The mode function at a point (x, y, z in m) with the amplitudes e_0 (unit vector, or scaled)
  function fieldAt(m, x, y, z, e0 = m.e0) {
    const [kx, ky, kz] = m.k;
    const cx = Math.cos(kx * x), sx = Math.sin(kx * x), cy = Math.cos(ky * y), sy = Math.sin(ky * y), cz = Math.cos(kz * z), sz = Math.sin(kz * z);
    return [e0[0] * cx * sy * sz, e0[1] * sx * cy * sz, e0[2] * sx * sy * cz];
  }
  // The amplitudes of curl e: (e_z0 k_y - e_y0 k_z, e_x0 k_z - e_z0 k_x, e_y0 k_x - e_x0 k_y)
  function curlAmplitudes(m) {
    const [ex, ey, ez] = m.e0, [kx, ky, kz] = m.k;
    return [ez * ky - ey * kz, ex * kz - ez * kx, ey * kx - ex * ky];
  }
  // The x-averaged densities in the plane (u, v) = (y/L_y, z/L_z): <cos^2>_x = <sin^2>_x = 1/2 for
  // n_x > 0, and 1 and 0 for n_x = 0. Electric <|e|^2>_x and magnetic <|curl e|^2>_x.
  function averages(m) {
    return m.nx > 0 ? { cos2: 0.5, sin2: 0.5 } : { cos2: 1, sin2: 0 };
  }
  function electricDensity(m, u, v) {
    const { cos2, sin2 } = averages(m), [ex, ey, ez] = m.e0;
    const cy = Math.cos(PI * m.ny * u) ** 2, sy = Math.sin(PI * m.ny * u) ** 2, cz = Math.cos(PI * m.nz * v) ** 2, sz = Math.sin(PI * m.nz * v) ** 2;
    return cos2 * ex * ex * sy * sz + sin2 * ey * ey * cy * sz + sin2 * ez * ez * sy * cz;
  }
  function magneticDensity(m, u, v) {
    const { cos2, sin2 } = averages(m), [bx, by, bz] = curlAmplitudes(m);
    const cy = Math.cos(PI * m.ny * u) ** 2, sy = Math.sin(PI * m.ny * u) ** 2, cz = Math.cos(PI * m.nz * v) ** 2, sz = Math.sin(PI * m.nz * v) ** 2;
    return sin2 * bx * bx * cy * cz + cos2 * by * by * sy * cz + cos2 * bz * bz * cy * sz;
  }

  // ---------------------------------------------------------------------------
  // Contours: marching squares on the 61 by 61 grid, segments joined into polylines
  // ---------------------------------------------------------------------------

  // Values on the grid, each divided by its own maximum on the grid
  function normalizedGrid(fn) {
    const n = GRID, g = new Float64Array(n * n);
    let max = 0;
    for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) {
      const v = fn(i / (n - 1), j / (n - 1));
      g[j * n + i] = v;
      if (v > max) max = v;
    }
    if (max > 0) for (let k = 0; k < g.length; k++) g[k] /= max;
    return { values: g, max };
  }
  // Polylines of one level; each a list of [u, v] (a closed one repeats its first point)
  function contourLines(grid, level) {
    const n = GRID, cells = n - 1, g = grid.values, at = (i, j) => g[j * n + i];
    const H = (i, j) => j * cells + i, V = (i, j) => n * cells + i * cells + j;
    const point = new Map(), segs = [];
    const cross = (id, ia, ja, ib, jb) => {
      if (!point.has(id)) {
        const a = at(ia, ja), b = at(ib, jb), w = (level - a) / (b - a);
        point.set(id, [(ia + w * (ib - ia)) / cells, (ja + w * (jb - ja)) / cells]);
      }
      return id;
    };
    for (let j = 0; j < cells; j++) for (let i = 0; i < cells; i++) {
      const bl = at(i, j) > level, br = at(i + 1, j) > level, tr = at(i + 1, j + 1) > level, tl = at(i, j + 1) > level;
      const index = bl + 2 * br + 4 * tr + 8 * tl;
      if (index === 0 || index === 15) continue;
      const B = () => cross(H(i, j), i, j, i + 1, j), R = () => cross(V(i + 1, j), i + 1, j, i + 1, j + 1);
      const T = () => cross(H(i, j + 1), i, j + 1, i + 1, j + 1), L = () => cross(V(i, j), i, j, i, j + 1);
      const center = (at(i, j) + at(i + 1, j) + at(i + 1, j + 1) + at(i, j + 1)) / 4 > level;
      switch (index) {
        case 1: case 14: segs.push([L(), B()]); break;
        case 2: case 13: segs.push([B(), R()]); break;
        case 3: case 12: segs.push([L(), R()]); break;
        case 4: case 11: segs.push([R(), T()]); break;
        case 6: case 9: segs.push([B(), T()]); break;
        case 7: case 8: segs.push([L(), T()]); break;
        case 5: if (center) segs.push([B(), R()], [L(), T()]); else segs.push([L(), B()], [R(), T()]); break;
        case 10: if (center) segs.push([L(), B()], [R(), T()]); else segs.push([B(), R()], [L(), T()]); break;
        default: break;
      }
    }
    // Join the segments: each crossing point belongs to at most two segments
    const ends = new Map();
    segs.forEach(([a, b], k) => { for (const e of [a, b]) { if (!ends.has(e)) ends.set(e, []); ends.get(e).push(k); } });
    const used = new Uint8Array(segs.length), lines = [];
    const walk = (k, from) => {
      const ids = [from];
      let cur = from;
      while (k !== undefined && !used[k]) {
        used[k] = 1;
        const [a, b] = segs[k], next = a === cur ? b : a;
        ids.push(next);
        cur = next;
        k = (ends.get(cur) || []).find(x => !used[x]);
      }
      return ids.map(id => point.get(id));
    };
    for (const [id, list] of ends) if (list.length === 1 && !used[list[0]]) lines.push(walk(list[0], id));
    for (let k = 0; k < segs.length; k++) if (!used[k]) lines.push(walk(k, segs[k][0]));
    return lines;
  }
  // All levels as one line series broken by nonfinite samples
  function contourSeries(grid) {
    const pts = [], lines = [];
    for (const level of LEVELS) for (const line of contourLines(grid, level)) {
      lines.push({ level, points: line });
      if (pts.length) pts.push([NaN, NaN]);
      for (const p of line) pts.push(p);
    }
    return { points: pts, lines };
  }

  // ---------------------------------------------------------------------------
  // The count: staircase and continuum estimate
  // ---------------------------------------------------------------------------

  // The exact staircase on [0, s_th]: horizontal runs between steps, at most two vertices per bin
  // of width s_th / 1500, the vertical jump at each step exact when a bin holds one step
  function staircase(lad, t) {
    const PQ = lad.P * lad.Q, n = countBelow(lad, t), sth = t / 2, width = sth / STAIR_BINS, pts = [[0, 0]];
    let i = 0;
    while (i < n) {
      const K = entry(lad, i).K, a = Math.sqrt(K) / PQ, bin = Math.floor(a / width), before = i;
      let j = lowerBound(lad.keys, (K + 1) * SHIFT_K), b = a;
      while (j < n) {
        const K2 = entry(lad, j).K, s2 = Math.sqrt(K2) / PQ;
        if (Math.floor(s2 / width) !== bin) break;
        b = s2; j = lowerBound(lad.keys, (K2 + 1) * SHIFT_K);
      }
      pts.push([a, before], [b, Math.min(j, n)]);
      i = j;
    }
    pts.push([sth, n]);
    return pts;
  }
  const estimate = (rx, ry, sth) => PI * rx * ry * sth ** 3 / 3;
  function estimateSeries(rx, ry, sth) {
    return Array.from({ length: ESTIMATE_SAMPLES }, (_, k) => { const s = sth * k / (ESTIMATE_SAMPLES - 1); return [s, estimate(rx, ry, s)]; });
  }

  // ---------------------------------------------------------------------------
  // The box picture: the two shapes of the mode as arrows, in an orthographic view
  // ---------------------------------------------------------------------------

  const SAMPLES_PER_HALF_WAVE = 3;           // grid points per half wavelength along an axis with n_i > 0
  const SAMPLES_UNIFORM = 2;                 // grid points along an axis with n_i = 0, where the mode is uniform
  const ARROW_FILL = 0.9;                    // the longest possible arrow spans 0.9 of a cell along each axis
  const ARROW_FLOOR = 0.1;                   // arrows below 0.1 of the field's largest magnitude are left out
  // The picture's view box, drawn at most 480 px wide: at the 302 px of a phone a unit is 0.84 px, so the
  // 14-unit axis labels stay above 11 px. The sphere around the box fills it at every view.
  const VIEW_W = 360, VIEW_H = 330, VIEW_MARGIN = 12;
  // The axis triad in the lower left corner, 40 units in from both edges, so a 24-unit axis and its label stay inside
  const TRIAD_AT = Object.freeze([40, VIEW_H - 40]), TRIAD_LENGTH = 24;
  const SCENES = 24;                         // scenes kept, the most recent modes
  const RAD = PI / 180;

  const cross3 = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  const dot3 = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const maxAbs = v => Math.max(Math.abs(v[0]), Math.abs(v[1]), Math.abs(v[2]));

  // The orthographic view: right u, up w and the direction d toward the viewer, d = u x w
  function viewBasis(azDeg, elDeg) {
    const a = azDeg * RAD, e = elDeg * RAD, ca = Math.cos(a), sa = Math.sin(a), ce = Math.cos(e), se = Math.sin(e);
    return { right: [-sa, ca, 0], up: [-se * ca, -se * sa, ce], toward: [ce * ca, ce * sa, se] };
  }

  // The electric shape e_j and the magnetic shape b_j (times c, so in the units of e) at a point of the
  // box in units of L_z, for the wavevector k in units of 1/L_z: each component a product of sines and
  // cosines, the cosine in its own coordinate for e and the sine in its own coordinate for b
  function shapesAt(k, e0, b0, x, y, z) {
    const cx = Math.cos(k[0] * x), sx = Math.sin(k[0] * x), cy = Math.cos(k[1] * y), sy = Math.sin(k[1] * y), cz = Math.cos(k[2] * z), sz = Math.sin(k[2] * z);
    return {
      e: [e0[0] * cx * sy * sz, e0[1] * sx * cy * sz, e0[2] * sx * sy * cz],
      b: [b0[0] * sx * cy * cz, b0[1] * cx * sy * cz, b0[2] * cx * cy * sz]
    };
  }

  // The arrows of one mode, its grid and the contours of its cross-section: independent of L_z and of the view
  const scenes = new Map();
  function scene(ints) {
    const key = (ints.P * 100 + ints.Q) * 100 + ints.rank;
    let sc = scenes.get(key);
    if (sc) { scenes.delete(key); scenes.set(key, sc); return sc; }
    const lad = ladder(ints.P, ints.Q), e = entry(lad, ints.rank - 1), rx = ints.P / 20, ry = ints.Q / 20;
    const n = [e.nx, e.ny, e.nz], sides = [rx, ry, 1];
    const k = [PI * e.nx / rx, PI * e.ny / ry, PI * e.nz];
    const e0 = polarization(e.nx, e.ny, e.nz, e.sigma, rx, ry), kNorm = Math.hypot(k[0], k[1], k[2]);
    // c b_0 = c (k x e_0) / omega_j = k x e_0 / |k|, of length |e_0| = 1 since k . e_0 = 0
    const b0 = cross3(k, e0).map(v => v / kNorm);
    const eMax = maxAbs(e0), bMax = maxAbs(b0);
    const counts = n.map(v => (v > 0 ? SAMPLES_PER_HALF_WAVE * v : SAMPLES_UNIFORM));
    const spacing = sides.map((L, i) => L / counts[i]);
    // One length per field: the arrow of a unit field is s long, and s |F_i0| / max_i |F_i0| <= 0.9 spacing_i
    const lengthScale = (amp, max) => Math.min(...[0, 1, 2].filter(i => Math.abs(amp[i]) > 1e-12 * max)
      .map(i => ARROW_FILL * spacing[i] * max / Math.abs(amp[i])));
    const scales = { electric: lengthScale(e0, eMax), magnetic: lengthScale(b0, bMax) };
    // At one time both fields share one scale per unit field: the smaller of the two, so neither passes 0.9 of a cell
    const unit = Math.min(scales.electric / eMax, scales.magnetic / bMax);
    const arrows = [], samples = [];
    for (let i = 0; i < counts[0]; i++) for (let j = 0; j < counts[1]; j++) for (let l = 0; l < counts[2]; l++) {
      const at = [(i + 0.5) * spacing[0], (j + 0.5) * spacing[1], (l + 0.5) * spacing[2]];
      const f = shapesAt(k, e0, b0, at[0], at[1], at[2]);
      samples.push(Object.freeze({ at: Object.freeze(at), e: Object.freeze(f.e), b: Object.freeze(f.b) }));
      for (const [field, raw, max] of [['electric', f.e, eMax], ['magnetic', f.b, bMax]]) {
        const value = raw.map(v => v / max), magnitude = Math.hypot(value[0], value[1], value[2]);
        if (magnitude < ARROW_FLOOR) continue;
        arrows.push(Object.freeze({ field, at: Object.freeze(at), value: Object.freeze(value), magnitude, vector: Object.freeze(value.map(v => v * scales[field])) }));
      }
    }
    // The cross-section of the square plot, the same contours on the marked wall
    const m = mode({ ...ints, Lz: 1 }, lad);
    const eGrid = normalizedGrid((u, v) => electricDensity(m, u, v)), bGrid = normalizedGrid((u, v) => magneticDensity(m, u, v));
    sc = Object.freeze({
      key, indices: Object.freeze(n), sigma: e.sigma, weight: e.weight, sides: Object.freeze(sides), k: Object.freeze(k),
      e0: Object.freeze(e0), b0: Object.freeze(b0), eMax, bMax, counts: Object.freeze(counts), spacing: Object.freeze(spacing),
      scales: Object.freeze(scales), unit, arrows: Object.freeze(arrows), samples: Object.freeze(samples),
      section: { grids: { electric: eGrid, magnetic: bGrid }, electric: contourSeries(eGrid), magnetic: contourSeries(bGrid) }
    });
    scenes.set(key, sc);
    while (scenes.size > SCENES) scenes.delete(scenes.keys().next().value);
    return sc;
  }

  // The twelve edges of the box, each with its two faces (axis and side), and the six faces' outward normals
  const BOX_EDGES = (() => {
    const out = [];
    for (let axis = 0; axis < 3; axis++) {
      const [b, c] = [0, 1, 2].filter(i => i !== axis);
      for (const sb of [0, 1]) for (const scn of [0, 1]) out.push(Object.freeze({ axis, faces: Object.freeze([[b, sb], [c, scn]]) }));
    }
    return Object.freeze(out);
  })();
  const faceNormal = (axis, side) => { const v = [0, 0, 0]; v[axis] = side ? 1 : -1; return v; };

  // The picture for a setting: screen coordinates in the view box (y down), depth toward the viewer
  function picture(params = {}) {
    const p = parameters(params), ints = integers(p), sc = scene(ints), basis = viewBasis(p.az, p.el);
    const { right, up, toward } = basis, sides = sc.sides;
    const center = sides.map(L => L / 2), radius = Math.hypot(sides[0], sides[1], sides[2]) / 2;
    const scale = (Math.min(VIEW_W, VIEW_H) / 2 - VIEW_MARGIN) / radius;
    const project = r => {
      const q = [r[0] - center[0], r[1] - center[1], r[2] - center[2]];
      return [VIEW_W / 2 + scale * dot3(q, right), VIEW_H / 2 - scale * dot3(q, up), dot3(q, toward)];
    };
    const order = { electric: 0, magnetic: 1 };
    // The arrows of the setting: the scene's own (each shape at its peak), or the field at the time t/T
    let source = sc.arrows, scales = sc.scales, time = null;
    if (p.lengths === 'instant') {
      const phase = 2 * PI * p.tT, factor = { electric: Math.cos(phase), magnetic: -Math.sin(phase) };
      const floor = ARROW_FLOOR * Math.max(sc.eMax * Math.abs(factor.electric), sc.bMax * Math.abs(factor.magnetic));
      source = [];
      for (const s of sc.samples) for (const [field, raw] of [['electric', s.e], ['magnetic', s.b]]) {
        const value = raw.map(v => v * factor[field]), magnitude = Math.hypot(value[0], value[1], value[2]);
        if (magnitude < floor) continue;
        source.push({ field, at: s.at, value, magnitude, vector: value.map(v => v * sc.unit) });
      }
      scales = { electric: sc.unit, magnetic: sc.unit };
      time = { tT: p.tT, text: formatTime(p.tT), phase, electric: factor.electric, magnetic: factor.magnetic, floor };
    }
    const arrows = [];
    source.forEach((a, index) => {
      if (p.field !== 'both' && a.field !== p.field) return;
      const half = a.vector.map(v => v / 2);
      const tail = project([a.at[0] - half[0], a.at[1] - half[1], a.at[2] - half[2]]);
      const tip = project([a.at[0] + half[0], a.at[1] + half[1], a.at[2] + half[2]]);
      const depth = project(a.at)[2];
      arrows.push({
        field: a.field, index, at: a.at, value: a.value, magnitude: a.magnitude, depth, nearness: (depth + radius) / (2 * radius),
        tail: [tail[0], tail[1]], tip: [tip[0], tip[1]], screenLength: Math.hypot(tip[0] - tail[0], tip[1] - tail[1])
      });
    });
    // Farthest first; at equal depth the electric arrow first, then the order of the grid
    arrows.sort((a, b) => a.depth - b.depth || order[a.field] - order[b.field] || a.index - b.index);
    // Corners and edges; an edge is hidden when neither of its faces turns toward the viewer
    const corner = bits => [bits[0] ? sides[0] : 0, bits[1] ? sides[1] : 0, bits[2] ? sides[2] : 0];
    const front = (axis, side) => dot3(faceNormal(axis, side), toward) > 1e-12;
    const edges = BOX_EDGES.map(edge => {
      const bits = [0, 0, 0];
      for (const [axis, side] of edge.faces) bits[axis] = side;
      const a = corner(bits), bBits = bits.slice(); bBits[edge.axis] = 1;
      const b = corner(bBits), pa = project(a), pb = project(b);
      const onWall = edge.faces.some(([axis, side]) => axis === 0 && side === (toward[0] >= 0 ? 0 : 1));
      return { axis: edge.axis, from: [pa[0], pa[1]], to: [pb[0], pb[1]], ends: [a, b], hidden: !edge.faces.some(([axis, side]) => front(axis, side)), onWall };
    });
    // The marked wall: of x = 0 and x = L_x the one farther from the viewer (x = 0 when both are edge on)
    const wallX = toward[0] >= 0 ? 0 : sides[0];
    const onWall = (u, v) => { const q = project([wallX, u * sides[1], v * sides[2]]); return [q[0], q[1]]; };
    const mapLines = lines => lines.map(line => ({ level: line.level, points: line.points.map(([u, v]) => onWall(u, v)) }));
    const wall = {
      x: wallX, side: wallX === 0 ? 'x = 0' : 'x = L_x', facing: -Math.sign(toward[0]) || 0,
      outline: [[0, 0], [1, 0], [1, 1], [0, 1]].map(([u, v]) => onWall(u, v)),
      electric: mapLines(sc.section.electric.lines), magnetic: mapLines(sc.section.magnetic.lines)
    };
    // The axes in the lower left corner, each the projection of a unit vector
    const triad = ['x', 'y', 'z'].map((label, i) => {
      const unit = [0, 0, 0]; unit[i] = 1;
      return { label, from: TRIAD_AT.slice(), to: [TRIAD_AT[0] + TRIAD_LENGTH * dot3(unit, right), TRIAD_AT[1] - TRIAD_LENGTH * dot3(unit, up)], depth: dot3(unit, toward) };
    });
    const count = { electric: arrows.filter(a => a.field === 'electric').length, magnetic: arrows.filter(a => a.field === 'magnetic').length };
    return {
      width: VIEW_W, height: VIEW_H, scale, center, radius, basis, project,
      view: { az: p.az, el: p.el, field: p.field, lengths: p.lengths, tT: p.tT }, indices: sc.indices, sigma: sc.sigma, weight: sc.weight,
      counts: sc.counts, spacing: sc.spacing, scales, lengths: p.lengths, time, count, arrows, edges, wall, triad
    };
  }

  // ---------------------------------------------------------------------------
  // Formatting
  // ---------------------------------------------------------------------------

  // Fixed decimals; negatives with U+2212; a value that rounds to zero prints without a sign
  function formatFixed(value, digits) {
    if (!Number.isFinite(value)) return 'n/a';
    const s = Math.abs(value).toFixed(digits);
    if (Number(s) === 0) return s;
    return value < 0 ? MINUS + s : s;
  }
  // Four significant figures with trailing zeros (positive values)
  const sig4 = v => v.toPrecision(4);
  // Four significant figures, plain from 0.01 to below 10^4 (as rounded), else mantissa e exponent
  // with U+2212, "3.329e−4" and "1.332e5"
  function formatSci4(value) {
    const r = Number(value.toPrecision(4));
    if (r >= 0.01 && r < 1e4) return sig4(value);
    const [mant, exp] = value.toExponential(3).split('e');
    return `${mant}e${exp.startsWith('-') ? MINUS + exp.slice(1) : exp.replace('+', '')}`;
  }
  // A frequency in Hz to four significant figures in MHz, GHz or THz; the unit moves up at 1 GHz and
  // 1 THz, judged on the rounded value, so 999.96 MHz prints as 1.000 GHz
  function formatFrequency(fHz) {
    const units = [['MHz', 1e6], ['GHz', 1e9], ['THz', 1e12]];
    let k = 0;
    while (k < units.length - 1 && Number((fHz / units[k][1]).toPrecision(4)) >= 1000) k++;
    return `${sig4(fHz / units[k][1])} ${units[k][0]}`;
  }
  // A volume in cm^3 to four significant figures: in μm^3 below 10^4 μm^3 (10^-8 cm^3), judged on
  // the rounded value, else in cm^3, scientific below 0.01 cm^3
  function formatVolume(cm3) {
    const um3 = cm3 * 1e12;
    if (Number(um3.toPrecision(4)) < 1e4) return `${sig4(um3)} μm³`;
    return `${formatSci4(cm3)} cm³`;
  }
  // The sides in the equation display, all three in one unit, to four significant figures with
  // trailing zeros dropped: cm when the shortest side is at least 1 cm, mm when it is at least 1 mm,
  // else μm (each judged on the four-figure rounding). The sides are positive, so no minus sign
  // occurs. Evaluated with these rounded sides, the numeric line agrees with the frequency readout
  // to better than 5 parts in 10^4.
  const SIDE_UNITS = Object.freeze([['cm', 1, '\\mathrm{cm}'], ['mm', 10, '\\mathrm{mm}'], ['um', 1e4, '\\mu\\mathrm{m}']]);
  function sideUnit(sidesCm) {
    const shortest = Math.min(...sidesCm);
    return SIDE_UNITS.find(([, scale]) => Number((shortest * scale).toPrecision(4)) >= 1) || SIDE_UNITS[2];
  }
  function formatSide(cm, unit) {
    return String(Number((cm * unit[1]).toPrecision(4)));
  }
  const formatIndices = e => `(${e.nx}, ${e.ny}, ${e.nz})`;
  // The time t/T of the picture's title: three decimals, trailing zeros dropped (the slider's steps of 0.025 exactly)
  const formatTime = v => String(Number(v.toFixed(3)));
  const formatVector = v => `(${v.map(x => formatFixed(x, 3)).join(', ')})`;

  // ---------------------------------------------------------------------------
  // Readouts, notes and the equation display
  // ---------------------------------------------------------------------------

  // The equation display: the symbolic line, the numeric line with the current indices and sides
  // (zero-index terms dropped) and its value, equal to the frequency readout. With three terms the
  // square root is written as a bracket to the power 1/2, broken after the second term, so that the
  // display fits a phone's width.
  const SYMBOLIC = '\\omega_{\\mathbf j}&=\\pi c\\sqrt{\\Big(\\frac{n_x}{L_x}\\Big)^{2}+\\Big(\\frac{n_y}{L_y}\\Big)^{2}+\\Big(\\frac{n_z}{L_z}\\Big)^{2}}';
  function definition(m, frequency) {
    const sidesCm = m.sides.map(L => L * 100), unit = sideUnit(sidesCm);
    const term = (n, L) => `\\Big(\\frac{${n}}{${L}\\ ${unit[2]}}\\Big)^{2}`;
    const sides = sidesCm.map(L => formatSide(L, unit));
    const terms = [m.nx, m.ny, m.nz].map((n, i) => (n ? term(n, sides[i]) : null)).filter(Boolean);
    const numeric = terms.length === 3
      ? [`f&=\\frac c2\\Big[${terms[0]}+${terms[1]}`, `&\\qquad+${terms[2]}\\Big]^{1/2}`]
      : [`f&=\\frac c2\\sqrt{${terms.join('+')}}`];
    const [num, unitName] = frequency.split(' ');
    const rows = [SYMBOLIC, ...numeric, `&=${num}\\ \\mathrm{${unitName}}`];
    return {
      title: 'The frequency of the mode shown',
      tex: `\\begin{aligned}${rows.join('\\\\')}\\end{aligned}`,
      rows, sides, unit: unit[0], value: frequency
    };
  }
  function noteFlags(ints, lad, m, count, N) {
    return {
      a: m.nx === 0 || m.ny === 0 || m.nz === 0,
      b: degenerate(lad, ints.rank - 1),
      c: count === 0,
      d: count > 0 && Math.abs(count - N) / N < WITHIN,
      e: count > 0 && ints.t * Math.min(ints.P, ints.Q) <= 40,
      f: m.f > OPTICAL
    };
  }
  // The note ids alone, for a setting (the view's notes come from the same function)
  function noteIds(params = {}) {
    const ints = integers(parameters(params)), lad = ladder(ints.P, ints.Q), m = mode(ints, lad);
    const count = countBelow(lad, ints.t), N = estimate(ints.P / 20, ints.Q / 20, ints.t / 2);
    const on = noteFlags(ints, lad, m, count, N);
    return NOTE_ORDER.filter(id => on[id]);
  }

  // Everything but the plotted series: values, readouts, notes and the equation display
  function summary(params = {}) {
    const p = parameters(params), ints = integers(p), lad = ladder(ints.P, ints.Q);
    const m = mode(ints, lad), first = mode(ints, lad, 1);
    const sth = ints.t / 2, count = countBelow(lad, ints.t), N = estimate(m.rx, m.ry, sth);
    const volumeCm3 = m.rx * m.ry * ints.Lz ** 3, difference = 100 * (count - N) / N;
    const values = {
      P: ints.P, Q: ints.Q, t: ints.t, rank: ints.rank, sth, ranks: lad.length,
      nx: m.nx, ny: m.ny, nz: m.nz, sigma: m.sigma, weight: m.weight, K: m.K,
      e0: m.e0, f: m.f, omega: m.omega, s: m.s, veff: m.veff, ezpf: m.ezpf, V: m.V,
      fundamental: first.f, fundamentalIndices: [first.nx, first.ny, first.nz], s1: first.s,
      volumeCm3, count, estimate: N, difference
    };
    const frequency = formatFrequency(m.f);
    // V_eff/V is rounded to 12 figures before its four decimals, so that an exact value ending in 5 at the
    // fifth decimal prints one way whichever side of the tie the floating-point value falls
    const strings = {
      indices: formatIndices(m), polarization: `${m.sigma} of ${m.weight}`, e0: formatVector(m.e0),
      frequency, 'omega-units': formatFixed(m.s, 4), veff: formatFixed(Number(m.veff.toPrecision(12)), 4), ezpf: `${formatSci4(m.ezpf)} V/m`,
      fundamental: `${formatFrequency(first.f)} ${formatIndices(first)}`, volume: formatVolume(volumeCm3),
      count: String(count), estimate: formatFixed(N, 2), difference: `${formatFixed(difference, 2)}%`
    };
    const readouts = READOUTS.map(([id, label]) => ({
      id, label, value: strings[id], group: READOUT_GROUPS.find(g => g.ids.includes(id)).id
    }));
    const on = noteFlags(ints, lad, m, count, N), ids = NOTE_ORDER.filter(id => on[id]);
    return {
      params: p, ints, mode: m, values, strings, readouts,
      notes: ids, note: ids.map(id => NOTES[id]).join(' '),
      definition: definition(m, frequency)
    };
  }

  // The full update: the summary and the series of the three plots
  function compute(params = {}) {
    const s = summary(params), ints = s.ints, lad = ladder(ints.P, ints.Q), m = s.mode;
    // Spectrum: the lowest 30 ranks as stems from 0 to s_r/s_1, and the rank shown
    const K1 = entry(lad, 0).K, stems = [];
    for (let r = 1; r <= RANKS_SHOWN; r++) {
      if (stems.length) stems.push([NaN, NaN]);
      stems.push([r, 0], [r, Math.sqrt(entry(lad, r - 1).K / K1)]);
    }
    const ratio = Math.sqrt(m.K / K1);
    // Cross-section: the two x-averaged densities, each over its own maximum, contoured, once per mode
    // (the densities over their maxima do not depend on L_z); the box picture draws the same contours
    const section = scene(ints).section, eGrid = section.grids.electric, bGrid = section.grids.magnetic;
    const electric = section.electric, magnetic = section.magnetic;
    // Count: the staircase and the estimate, in a frame [0, s_th] by [0, 1.1 max(count, N, 1)]
    const sth = ints.t / 2, exact = staircase(lad, ints.t), est = estimateSeries(m.rx, m.ry, sth);
    const countY = [0, 1.1 * Math.max(s.values.count, s.values.estimate, 1)];
    return {
      ...s,
      plots: {
        ladder: { stems, chosen: [[ints.rank, ratio]] },
        section: { electric: electric.points, magnetic: magnetic.points, electricLines: electric.lines, magneticLines: magnetic.lines, grids: { electric: eGrid, magnetic: bGrid } },
        count: { exact, estimate: est }
      },
      picture: picture(s.params),
      axes: {
        ladder: { x: LADDER_X, y: LADDER_Y }, section: { x: SECTION_X, y: SECTION_Y },
        count: { x: [0, sth], y: countY }
      }
    };
  }

  return {
    PI, MINUS, C, H, HBAR, EPS0, IDS, BOX_IDS, VIEW_IDS, RANGES, FIELDS, LENGTHS, DEFAULTS, VIEWS, S_MAX, RANKS_SHOWN, GRID, LEVELS, ESTIMATE_SAMPLES, STAIR_BINS,
    CACHE_BOXES, WITHIN, OPTICAL, LADDER_X, LADDER_Y, SECTION_X, SECTION_Y, SHIFT_K, SHIFT_X, SHIFT_Y,
    SAMPLES_PER_HALF_WAVE, SAMPLES_UNIFORM, ARROW_FILL, ARROW_FLOOR, VIEW_W, VIEW_H, VIEW_MARGIN, TRIAD_AT, TRIAD_LENGTH, SCENES,
    NOTES, NOTE_ORDER, READOUTS, READOUT_LABELS, READOUT_GROUPS,
    parameters, integers, build, ladder, entry, lowerBound, countBelow, degenerate,
    polarization, veffRatio, mode, fieldAt, curlAmplitudes, electricDensity, magneticDensity,
    viewBasis, shapesAt, scene, picture, BOX_EDGES,
    normalizedGrid, contourLines, contourSeries, staircase, estimate, estimateSeries,
    formatFixed, formatSci4, formatFrequency, formatVolume, formatTime, SIDE_UNITS, sideUnit, formatSide, SYMBOLIC, definition, noteIds, summary, compute
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // Roles and line styles, shared with the module's figures: an exact result and the electric
  // field plot-primary, solid; the magnetic field and the continuum estimate plot-secondary,
  // dashed 6 4; the rank shown a plot-input dot. Spectrum: the lowest 30 ranks as plot-primary stems
  // (one line series broken by nonfinite points) and the rank shown as a dot. Cross-section: the
  // contours at 0.25, 0.5 and 0.75 of the x-averaged electric density (solid) and magnetic density
  // (dashed), each over its own maximum, joined into polylines so that the dashes run along each
  // curve. Count: the exact staircase (solid) and the continuum estimate (dashed, drawn over it).
  // Each legend label names its style, since the SDK's legend shows a color swatch and the label
  // only. The spectrum and the cross-section keep fixed frames; the count's frame follows the
  // threshold and the count, [0, s_th] by [0, 1.1 max(count, N, 1)]. The SDK clips every series at
  // the plot area.
  const DASHED = '6 4';
  // Readouts whose values must not break inside: the polarization vector and the fundamental's indices
  const UNBROKEN = new Set(['e0', 'fundamental']);
  // The plots in a grid that wraps: one column below 720 px of plot area (two cells of 352 px and
  // the 16 px gap), two from 720 px, three from 1088 px; a single cell never narrower than the area
  const GRID_COLUMNS = 'repeat(auto-fit, minmax(min(100%, 352px), 1fr))';
  const CELL_MIN = 352, CELL_GAP = 16;
  const PLOTS = Object.freeze([
    { id: 'ladder', title: 'Spectrum of the box', x: 'Mode rank', y: 'Frequency / fundamental' },
    { id: 'cross-section', title: 'Where the energy sits', x: 'Position y over side', y: 'Position z over side', aspect: 'equal' },
    // Axis titles are plain SVG text (no TeX, no subscripts in the SDK), and Unicode has no subscript z
    { id: 'count', title: 'Modes below a frequency', x: 'Frequency over πc/(longest side)', y: 'Number of modes' }
  ]);
  // The Defaults button's tooltip: the default setting described, as a preset's shows is
  const DEFAULT_SHOWS = 'A box of 1.5 by 2.4 by 3 cm, its lowest mode, a threshold of 10, both shapes at their peaks and the default view.';
  // The equation display's box: 4 px side padding, 14 px type (KaTeX at 1.21 em, 16.94 px per em), so
  // that its widest rows, 303.8 px as rendered, fit the 310 px a 360 px screen leaves
  const DEFINITION_STYLE = Object.freeze({ padding: '14px 4px', minWidth: '0', fontSize: '14px' });
  // The display's height: that of the tallest form (four rows with sides in μm), so that nothing below
  // moves when a mode with three nonzero indices adds a row
  const DEFINITION_MIN_HEIGHT = '192px';

  // The box picture (added 2026-12-02), drawn here from the model's projected arrows, edges and wall:
  // the electric shape plot-primary with filled heads, the magnetic shape plot-secondary with open heads,
  // so that the two differ by shape as well as by color (print turns both black); an arrow seen nearly
  // end on (under 4 units on the screen) becomes a dot, filled or open. Stroke widths grow by half from
  // the farthest arrow to the nearest. Hidden box edges dashed, visible edges solid, both muted; the
  // marked wall outlined in plot-input and carrying the square plot's contours (electric solid, magnetic
  // dashed). Drag turns the box (half a degree per unit of the view box, whole degrees); the arrow keys
  // turn it in steps of 5 degrees when the picture has the focus; the knobs are the same state.
  const SVG_NS = 'http://www.w3.org/2000/svg';
  const PICTURE_MAX_WIDTH = '480px';
  const LABEL_SIZE = 14;
  const TRIAD_END_ON = 0.35;   // an axis of the triad drawn shorter than this share of its length is shown end on
  const ARROW_WIDTH = { electric: 1.7, magnetic: 1.5 };
  const HEAD_MAX = 7, HEAD_SHARE = 0.38, HEAD_HALF = 0.45, END_ON = 4;
  const WALL_DASH = '6 4', EDGE_DASH = '3 3';   // the wall's magnetic contours dashed as in the square plot
  const DRAG_DEG_PER_UNIT = 0.5, KEY_STEP = 5;
  const VIEW_BUTTONS = Object.freeze([['along-x', 'Look along x'], ['default-view', 'Default view']]);
  const KEY_TEXT = 'Arrows: the electric shape $\\mathbf e_{\\mathbf j}$ (filled heads) and the magnetic shape $\\mathbf b_{\\mathbf j}$ (open heads), each over its own largest magnitude in the box; a dot is an arrow too short to draw, most often one seen end on. The outlined far wall at constant $x$ carries the contours of the square plot below. Hidden edges are dashed. Drag the picture, or use the view knobs, to turn the box.';
  // The key at one time (added 2026-12-04): the two fields of the mode at t/T on one length scale
  const KEY_TEXT_INSTANT = 'Arrows: the electric field $\\mathbf e_{\\mathbf j}\\cos(2\\pi t/T)$ (filled heads) and $c$ times the magnetic field, $-c\\,\\mathbf b_{\\mathbf j}\\sin(2\\pi t/T)$ (open heads), of the mode at the time set, on one length scale, so lengths compare the two fields; a dot is an arrow too short to draw. The outlined far wall at constant $x$ carries the contours of the square plot below. Hidden edges are dashed. Drag the picture, or use the view knobs, to turn the box.';
  const f1 = v => (Math.round(v * 10) / 10).toString();
  const escapeText = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', '\'': '&#39;' }[c]));
  const wrapAzimuth = a => { const w = ((a + 180) % 360 + 360) % 360 - 180; return w === -180 && a > 0 ? 180 : w; };

  // One arrow as one path: the shaft and a filled head (electric) or an open head (magnetic)
  function arrowSVG(a) {
    const color = a.field === 'electric' ? 'var(--plot-primary)' : 'var(--plot-secondary)';
    const width = f1(ARROW_WIDTH[a.field] * (0.8 + 0.4 * a.nearness));
    const [x0, y0] = a.tail, [x1, y1] = a.tip;
    if (a.screenLength < END_ON) {
      const cx = (x0 + x1) / 2, cy = (y0 + y1) / 2;
      return a.field === 'electric'
        ? `<circle cx="${f1(cx)}" cy="${f1(cy)}" r="2" fill="${color}" stroke="none"/>`
        : `<circle cx="${f1(cx)}" cy="${f1(cy)}" r="2.2" fill="none" stroke="${color}" stroke-width="${width}"/>`;
    }
    const L = a.screenLength, ux = (x1 - x0) / L, uy = (y1 - y0) / L, head = Math.min(HEAD_MAX, HEAD_SHARE * L), hw = HEAD_HALF * head;
    const bx = x1 - ux * head, by = y1 - uy * head, lx = bx - uy * hw, ly = by + ux * hw, rx = bx + uy * hw, ry = by - ux * hw;
    if (a.field === 'electric') {
      return `<path d="M${f1(x0)} ${f1(y0)}L${f1(bx)} ${f1(by)}M${f1(x1)} ${f1(y1)}L${f1(lx)} ${f1(ly)}L${f1(rx)} ${f1(ry)}Z" stroke="${color}" fill="${color}" stroke-width="${width}" stroke-linejoin="round" stroke-linecap="round"/>`;
    }
    return `<path d="M${f1(x0)} ${f1(y0)}L${f1(x1)} ${f1(y1)}M${f1(lx)} ${f1(ly)}L${f1(x1)} ${f1(y1)}L${f1(rx)} ${f1(ry)}" stroke="${color}" fill="none" stroke-width="${width}" stroke-linejoin="round" stroke-linecap="round"/>`;
  }
  const polyline = pts => pts.map((p, i) => `${i ? 'L' : 'M'}${f1(p[0])} ${f1(p[1])}`).join('');
  // The whole picture, in drawing order: hidden edges, the marked wall and its contours, the arrows from
  // the farthest, the visible edges, the axes
  function pictureSVG(pic) {
    const muted = 'var(--muted)', parts = [];
    for (const e of pic.edges) if (e.hidden && !e.onWall) parts.push(`<path d="M${f1(e.from[0])} ${f1(e.from[1])}L${f1(e.to[0])} ${f1(e.to[1])}" stroke="${muted}" stroke-width="0.9" stroke-dasharray="${EDGE_DASH}" fill="none"/>`);
    for (const line of pic.wall.electric) parts.push(`<path d="${polyline(line.points)}" stroke="var(--plot-primary)" stroke-width="0.9" fill="none"/>`);
    for (const line of pic.wall.magnetic) parts.push(`<path d="${polyline(line.points)}" stroke="var(--plot-secondary)" stroke-width="0.9" stroke-dasharray="${WALL_DASH}" fill="none"/>`);
    // The wall's own edges in plot-input, dashed where hidden like every other hidden edge
    for (const e of pic.edges) if (e.onWall) parts.push(`<path d="M${f1(e.from[0])} ${f1(e.from[1])}L${f1(e.to[0])} ${f1(e.to[1])}" stroke="var(--plot-input)" stroke-width="1.4" fill="none" stroke-linecap="round"${e.hidden ? ` stroke-dasharray="${EDGE_DASH}"` : ''}/>`);
    for (const a of pic.arrows) parts.push(arrowSVG(a));
    for (const e of pic.edges) if (!e.hidden && !e.onWall) parts.push(`<path d="M${f1(e.from[0])} ${f1(e.from[1])}L${f1(e.to[0])} ${f1(e.to[1])}" stroke="${muted}" stroke-width="1.1" fill="none"/>`);
    // The squared screen lengths of the three unit axes add to twice the squared length of one
    const full = Math.sqrt(pic.triad.reduce((sum, t) => sum + (t.to[0] - t.from[0]) ** 2 + (t.to[1] - t.from[1]) ** 2, 0) / 2);
    for (const t of pic.triad) {
      const [ox, oy] = t.from, dx = t.to[0] - ox, dy = t.to[1] - oy, L = Math.hypot(dx, dy);
      let lx, ly;
      if (L >= TRIAD_END_ON * full) {
        lx = t.to[0] + 9 * dx / L; ly = t.to[1] + 9 * dy / L;
        parts.push(`<path d="M${f1(ox)} ${f1(oy)}L${f1(t.to[0])} ${f1(t.to[1])}" stroke="var(--text)" stroke-width="1.2" fill="none" stroke-linecap="round"${t.depth < 0 ? ` stroke-dasharray="2 2"` : ''}/>`);
      } else {
        // An axis along the line of sight: a circle with a dot when it points at the viewer, a cross when away,
        // its label on the side away from the other two axes
        let sx = 0, sy = 0;
        for (const o of pic.triad) if (o !== t) { sx += o.to[0] - ox; sy += o.to[1] - oy; }
        const S = Math.hypot(sx, sy) || 1;
        lx = ox - 12 * sx / S; ly = oy - 12 * sy / S;
        const r = 4, c = r / Math.SQRT2;
        parts.push(`<circle cx="${f1(ox)}" cy="${f1(oy)}" r="${r}" stroke="var(--text)" stroke-width="1.1" fill="none"/>`);
        parts.push(t.depth >= 0
          ? `<circle cx="${f1(ox)}" cy="${f1(oy)}" r="1.3" fill="var(--text)"/>`
          : `<path d="M${f1(ox - c)} ${f1(oy - c)}L${f1(ox + c)} ${f1(oy + c)}M${f1(ox - c)} ${f1(oy + c)}L${f1(ox + c)} ${f1(oy - c)}" stroke="var(--text)" stroke-width="1.1"/>`);
      }
      parts.push(`<text x="${f1(lx)}" y="${f1(ly + 4.5)}" fill="var(--text)" text-anchor="middle" style="font:italic ${LABEL_SIZE}px var(--serif, serif)">${t.label}</text>`);
    }
    return parts.join('');
  }
  // Each at its peak the title and the label are those of 2026-12-02; at one time they add t/T
  const pictureLabel = pic => (pic.time
    ? `The mode (${pic.indices.join(', ')}) drawn in the box at time t/T = ${pic.time.text}, polarization ${pic.sigma} of ${pic.weight}, seen from azimuth ${f1(pic.view.az)} degrees and elevation ${f1(pic.view.el)} degrees: ${pic.count.electric} electric and ${pic.count.magnetic} magnetic arrows on one length scale; the far wall at ${pic.wall.side} carries the contours of the square plot.`
    : `The mode (${pic.indices.join(', ')}) drawn in the box, polarization ${pic.sigma} of ${pic.weight}, seen from azimuth ${f1(pic.view.az)} degrees and elevation ${f1(pic.view.el)} degrees: ${pic.count.electric} electric and ${pic.count.magnetic} magnetic arrows; the far wall at ${pic.wall.side} carries the contours of the square plot.`);
  const pictureTitle = pic => (pic.time
    ? `Mode (${pic.indices.join(', ')}), polarization ${pic.sigma} of ${pic.weight}; t/T = ${pic.time.text}; azimuth ${f1(pic.view.az)}°, elevation ${f1(pic.view.el)}°`
    : `Mode (${pic.indices.join(', ')}), polarization ${pic.sigma} of ${pic.weight}; azimuth ${f1(pic.view.az)}°, elevation ${f1(pic.view.el)}°`);

  StudyLab.register('cavity-modes', function mount(root, ctx) {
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
    Object.assign(definition.style, DEFINITION_STYLE);
    definition.setAttribute('aria-label', 'The frequency of the mode shown, with the current values');
    definition.setAttribute('aria-live', 'polite');
    const definitionTitle = make('strong', definition);
    const definitionEquation = make('div', definition);
    Object.assign(definitionEquation.style, { maxWidth: '100%', overflowX: 'auto', minHeight: DEFINITION_MIN_HEIGHT, display: 'grid', alignContent: 'center' });
    definitionEquation.setAttribute('tabindex', '0');
    definitionEquation.setAttribute('role', 'group');
    definitionEquation.setAttribute('aria-label', 'Equation with the current values');
    let definitionTex = null;

    const layout = ctx.layout(root);
    ctx.controls.fromCard(layout.controls);
    // The SDK's Defaults button carries no tooltip; give it the default's description
    if (layout.controls && typeof layout.controls.querySelectorAll === 'function') {
      for (const button of layout.controls.querySelectorAll('.presets button')) {
        if (button.textContent === 'Defaults') button.title = DEFAULT_SHOWS;
      }
    }

    // The view buttons, after the presets: they set the two view angles only
    const viewBar = make('div', layout.controls, 'presets');
    viewBar.setAttribute('aria-label', 'View of the box');
    const viewButtons = {};
    for (const [id, label] of VIEW_BUTTONS) {
      const values = model.VIEWS[id];
      viewButtons[id] = ctx.controls.button(viewBar, { label, onClick: () => { ctx.state.set('az', values.az); ctx.state.set('el', values.el); } });
      if (viewButtons[id]) viewButtons[id].title = `Azimuth ${values.az} and elevation ${values.el} degrees`;
    }

    // The box picture, first in the plot area: a title with the mode, the SVG and its key
    const withTex = text => String(text).split(/(\$[^$]+\$)/).map(part =>
      (part.length > 1 && part.startsWith('$') && part.endsWith('$') ? ctx.tex(part.slice(1, -1)) : escapeText(part))).join('');
    const figure = make('figure', layout.plots, 'lab-box-picture');
    Object.assign(figure.style, { margin: '4px auto 12px', maxWidth: PICTURE_MAX_WIDTH, minWidth: '0' });
    const pictureHead = make('div', figure);
    Object.assign(pictureHead.style, { fontSize: '12px', lineHeight: '1.45', textAlign: 'center' });
    const pictureName = make('strong', pictureHead);
    pictureName.textContent = 'The mode in the box';
    Object.assign(pictureName.style, { display: 'block', fontWeight: '600' });
    const pictureState = make('span', pictureHead);
    pictureState.style.color = 'var(--muted)';
    const svg = typeof doc.createElementNS === 'function' ? doc.createElementNS(SVG_NS, 'svg') : doc.createElement('svg');
    figure.appendChild(svg);
    svg.setAttribute('viewBox', `0 0 ${model.VIEW_W} ${model.VIEW_H}`);
    svg.setAttribute('role', 'img');
    svg.setAttribute('tabindex', '0');
    svg.setAttribute('data-output', 'box-picture');
    Object.assign(svg.style, { width: '100%', height: 'auto', display: 'block', margin: '0 auto', touchAction: 'pan-y', cursor: 'grab' });
    const key = make('p', figure);
    Object.assign(key.style, { fontSize: '11px', lineHeight: '1.5', color: 'var(--muted)', margin: '4px 8px 0' });
    // The key follows Arrow lengths; it is rendered again only when that choice changes
    const KEYS = { peak: KEY_TEXT, instant: KEY_TEXT_INSTANT };
    let keyLengths = null;
    const setKey = lengths => { if (lengths !== keyLengths) { key.innerHTML = withTex(KEYS[lengths]); keyLengths = lengths; } };
    setKey(ctx.state.get('lengths') === 'instant' ? 'instant' : 'peak');

    // Turning the box: drag (horizontal on a touch screen, where vertical moves scroll the page) and arrow keys
    const turn = (az, el) => {
      ctx.state.set('el', Math.max(model.RANGES.el[0], Math.min(model.RANGES.el[1], Math.round(el))));
      ctx.state.set('az', wrapAzimuth(Math.round(az)));
    };
    let drag = null;
    const listen = (type, fn) => { if (typeof svg.addEventListener === 'function') svg.addEventListener(type, fn); };
    const units = () => { const r = typeof svg.getBoundingClientRect === 'function' ? svg.getBoundingClientRect() : null; return r && r.width > 0 ? model.VIEW_W / r.width : 1; };
    listen('pointerdown', e => {
      drag = { x: e.clientX, y: e.clientY, az: ctx.state.get('az'), el: ctx.state.get('el'), k: units() };
      if (svg.setPointerCapture) { try { svg.setPointerCapture(e.pointerId); } catch (err) { /* capture is optional */ } }
      svg.style.cursor = 'grabbing';
    });
    listen('pointermove', e => {
      if (!drag) return;
      turn(drag.az - DRAG_DEG_PER_UNIT * drag.k * (e.clientX - drag.x), drag.el + DRAG_DEG_PER_UNIT * drag.k * (e.clientY - drag.y));
    });
    for (const type of ['pointerup', 'pointercancel', 'lostpointercapture']) listen(type, () => { drag = null; svg.style.cursor = 'grab'; });
    listen('keydown', e => {
      const step = { ArrowLeft: [KEY_STEP, 0], ArrowRight: [-KEY_STEP, 0], ArrowUp: [0, KEY_STEP], ArrowDown: [0, -KEY_STEP] }[e.key];
      if (!step) return;
      e.preventDefault();
      turn(ctx.state.get('az') + step[0], ctx.state.get('el') + step[1]);
    });

    // The plots: each made once and only updated; the count's domains are replaced on each update
    const row = make('div', layout.plots, 'lab-plot-row');
    Object.assign(row.style, { display: 'grid', gridTemplateColumns: GRID_COLUMNS, columnGap: CELL_GAP + 'px', alignItems: 'start' });
    const first = model.compute(ctx.state.all());
    const options = {
      ladder: { title: PLOTS[0].title, x: { label: PLOTS[0].x, domain: model.LADDER_X.slice() }, y: { label: PLOTS[0].y, domain: model.LADDER_Y.slice() }, legend: true },
      'cross-section': { title: PLOTS[1].title, x: { label: PLOTS[1].x, domain: model.SECTION_X.slice() }, y: { label: PLOTS[1].y, domain: model.SECTION_Y.slice() }, aspect: 'equal', legend: true },
      count: { title: PLOTS[2].title, x: { label: PLOTS[2].x, domain: first.axes.count.x.slice() }, y: { label: PLOTS[2].y, domain: first.axes.count.y.slice() }, legend: true }
    };
    const charts = {}, cells = {};
    for (const p of PLOTS) {
      cells[p.id] = make('div', row, 'lab-plot-cell');
      Object.assign(cells[p.id].style, { minWidth: '0' });
      charts[p.id] = ctx.plot(cells[p.id], options[p.id]);
      if (charts[p.id].svg && charts[p.id].svg.setAttribute) charts[p.id].svg.setAttribute('data-output', p.id);
    }

    // The readouts in two groups, "This mode" and "The whole box"
    const groups = {};
    for (const g of model.READOUT_GROUPS) {
      const section = make('section', layout.readouts, 'lab-readout-group');
      section.setAttribute('aria-label', g.title);
      const heading = make('strong', section);
      heading.textContent = g.title;
      Object.assign(heading.style, { display: 'block', fontSize: '13px', margin: '4px 0 8px' });
      groups[g.id] = make('div', section);
      Object.assign(groups[g.id].style, { marginBottom: '14px' });
    }

    // The series of each plot, in drawing order
    function series(r) {
      const L = r.plots.ladder, X = r.plots.section, N = r.plots.count;
      return {
        ladder: [
          { id: 'stems', label: 'modes (stems)', role: 'primary', kind: 'line', width: 2, points: L.stems },
          { id: 'chosen', label: 'rank shown (dot)', role: 'input', kind: 'scatter', width: 3, points: L.chosen }
        ],
        'cross-section': [
          { id: 'electric', label: 'electric energy (solid)', role: 'primary', kind: 'line', width: 2, points: X.electric },
          { id: 'magnetic', label: 'magnetic energy (dashed)', role: 'secondary', kind: 'line', width: 2, dash: DASHED, points: X.magnetic }
        ],
        count: [
          { id: 'exact', label: 'exact count (solid)', role: 'primary', kind: 'line', width: 2, points: N.exact },
          { id: 'estimate', label: 'continuum estimate (dashed)', role: 'secondary', kind: 'line', width: 2, dash: DASHED, points: N.estimate }
        ]
      };
    }

    // The time of the last update (the model and the drawing, without the browser's layout), for the checks
    let destroyed = false, last = null, lastBox = null, lastPicture = null, drawMs = 0, pictureOnly = false;
    const clock = () => (typeof performance !== 'undefined' && performance.now ? performance.now() : 0);
    function drawPicture(pic) {
      svg.innerHTML = pictureSVG(pic);
      setKey(pic.lengths);
      svg.setAttribute('aria-label', pictureLabel(pic));
      pictureState.textContent = pictureTitle(pic);
      lastPicture = pic;
    }
    function draw() {
      if (destroyed) return;
      const t0 = clock(), all = ctx.state.all(), box = model.BOX_IDS.map(id => all[id]).join('|');
      // A change of the view alone redraws the picture only
      pictureOnly = box === lastBox && Boolean(last);
      if (pictureOnly) { drawPicture(model.picture(all)); drawMs = clock() - t0; return; }
      lastBox = box;
      const r = model.compute(all);
      last = r;
      drawPicture(r.picture);
      if (r.definition.tex !== definitionTex) {
        definitionTitle.textContent = r.definition.title;
        definitionEquation.innerHTML = ctx.tex(r.definition.tex, { display: true });
        definitionTex = r.definition.tex;
      }
      options.count.x.domain = r.axes.count.x.slice();
      options.count.y.domain = r.axes.count.y.slice();
      const s = series(r);
      for (const p of PLOTS) charts[p.id].update(s[p.id], []);
      for (const g of model.READOUT_GROUPS) {
        const items = r.readouts.filter(item => item.group === g.id);
        ctx.readouts(groups[g.id], items);
        // A vector or an index triple reads as one unit: its readout keeps its full width instead of breaking inside
        const box = [...(groups[g.id].children || [])].find(c => c.className === 'readout-items');
        const nodes = box ? [...box.children] : [];
        items.forEach((item, k) => {
          if (!UNBROKEN.has(item.id) || !nodes[k]) return;
          nodes[k].style.minWidth = 'max-content';
          const value = [...nodes[k].children].find(c => String(c.tagName).toUpperCase() === 'STRONG');
          if (value) value.style.whiteSpace = 'nowrap';
        });
      }
      ctx.notes(layout.notes, r.note);
      drawMs = clock() - t0;
    }

    const unsubscribe = ctx.state.onChange(draw);
    draw();
    return {
      destroy() {
        destroyed = true;
        unsubscribe();
        last = null;
      },
      // For the checks: the plots, their options and cells, the readout groups, the equation display
      // and the last update
      charts, options, cells, row, groups, DEFAULT_SHOWS, GRID_COLUMNS, CELL_MIN, CELL_GAP, DEFINITION_STYLE, DEFINITION_MIN_HEIGHT, UNBROKEN,
      definition: { section: definition, title: definitionTitle, equation: definitionEquation },
      picture: { figure, svg, head: pictureHead, state: pictureState, key, viewBar, viewButtons },
      PICTURE_MAX_WIDTH, ARROW_WIDTH, HEAD_MAX, END_ON, KEY_TEXT, KEY_TEXT_INSTANT, VIEW_BUTTONS, arrowSVG, pictureSVG, wrapAzimuth,
      get last() { return last; },
      get lastPicture() { return lastPicture; },
      get drawMs() { return drawMs; },
      get pictureOnly() { return pictureOnly; }
    };
  });
})();

}).call(window);
