/* mass-chain-modes: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['mass-chain-modes'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // Module 15's lab: N equal masses m in a line between two fixed walls, joined by N + 1 equal
  // springs k, with q_0 = q_{N+1} = 0, in their ground state |vac>. Write M = N + 1 and
  // x_n = n pi / 2M. The closed forms, exact for this chain (equations 15.10 to 15.13):
  //   A_i^(n) / C^(n) = sin(2 x_n i) = sin(n pi i / M),  C^(n) = sqrt(2/M),
  //   omega_n / sqrt(k/m) = 2 sin x_n,  omega_n / (pi c / L) = (2M/pi) sin x_n,
  //   shortfall 1 - sin x_n / x_n,  K_n a / pi = n / M,  v_ph / c = sin x_n / x_n,  v_g / c = cos x_n,
  //   <q_i^2> / (hbar / mu c) = sum_n sin^2(n pi i / M) / (2M sin x_n),  mu c = sqrt(k m),
  //   one mode at an antinode: 1 / sqrt(2M sin x_n) in sqrt(hbar / mu c),
  //   E_0 = hbar sqrt(k/m) sum_n sin x_n, and in hbar pi c / L that times M / pi.
  // Two scalings, drawn side by side: at fixed k and m, frequencies in sqrt(k/m) against Ka/pi (one
  // curve for every N, the band edge fixed at 2); at fixed L, mu and Y, with a = L/M, m = mu a,
  // k = Y/a and c = sqrt(Y/mu), frequencies in pi c / L = pi sqrt(k/m) / M against KL/pi, which is n
  // at the modes (the rod's line omega = n pi c/L fixed, the band edge 2M/pi moving out).
  // Counting below omega_th (in sqrt(k/m)): the modes are evenly spaced in K, one every pi/L, so the
  // number below a frequency is L K(omega_th) / pi for the curve in question. The chain reaches
  // omega_th at K a = 2 arcsin(omega_th / 2) (none for omega_th >= 2), the rod at K a = omega_th
  // (in units where c = a sqrt(k/m)). The chain's count is strict, 2 sin x_n < omega_th - 1e-9, so a
  // mode exactly at the threshold (omega_3 = sqrt(k/m) at N = 8) is not counted; the rod's integer
  // count is the number of n >= 1 with n pi / M < omega_th (never a tie on the 0.05 grid, pi being
  // irrational), and its smooth estimate is L omega_th / pi c = M omega_th / pi. The chain's count is
  // never below the rod's, since every chain frequency lies below n pi c / L.
  // The mode shown is n' = min(n, N); the central mass is i_c = floor(M/2) (mass N/2 for even N,
  // whose two central masses have equal variances). "Band edge" names only the limit 2 sqrt(k/m)
  // of omega(K) at Ka = pi; mode N is the highest mode, 2 sqrt(k/m) cos(pi / 2M), below it.
  // The picture of the chain: each mass at X_i/L = i/M moved along the chain by
  // s sin(n pi i / M) cos(phase), with s the largest value, at most PICTURE_MAX = 6 percent of L,
  // for which no two neighbors (or a mass and a wall) close by more than PICTURE_GAP = half a
  // spacing; the view plays phase from 0 to 2 pi.
  // Pure arithmetic: no DOM, no storage, no randomness.

  const PI = Math.PI;
  const MINUS = '−';
  const IDS = Object.freeze(['N', 'n', 'wth']);
  const RANGES = Object.freeze({ N: Object.freeze([1, 64]), n: Object.freeze([1, 64]), wth: Object.freeze([0, 2.5]) });
  const DEFAULTS = Object.freeze({ N: 8, n: 1, wth: 1.6 });
  const WHOLE = Object.freeze({ N: true, n: true, wth: false });   // N and n are whole numbers

  // Fixed frames: nothing rescales while a control moves
  const MODE_X = Object.freeze([-0.03, 1.03]), MODE_Y = Object.freeze([-1.2, 1.2]);
  const DISPERSION_X = Object.freeze([0, 1]), DISPERSION_Y = Object.freeze([0, 3.2]);
  const ROD_X = Object.freeze([0, 10.5]), ROD_Y = Object.freeze([0, 10.5]);
  const ROD_MODES = 10;            // the rod plot draws modes 1 to 10, inside its frame
  const ZERO_POINT_X = Object.freeze([-0.03, 1.03]), ZERO_POINT_Y = Object.freeze([0, 1.2]);

  const SINE_SAMPLES = 401;        // sin(n pi X/L) on the mode plot
  const CHAIN_SAMPLES = 201;       // the chain's omega(K) on each frequency plot
  const WALL_HALF = 0.25;          // the walls: bars from -0.25 to 0.25 at X/L = 0 and 1
  const BAND_EDGE = 2;             // the band edge in sqrt(k/m)
  const GUARD = 1e-9;              // the strict count: omega_n < omega_th - GUARD, in sqrt(k/m)
  const WITHIN = 0.01;             // note (b): shortfall below 1 percent
  const BEYOND = 0.10;             // note (c): shortfall of at least 10 percent
  const PICTURE_MAX = 0.06;        // the picture: largest displacement, in units of L
  const PICTURE_GAP = 0.5;         // the picture: neighbors close by at most this many spacings
  // Half-arms of the rod's crosses, in data units: about 4 px each way on a 2-column plot
  const CROSS_DISPERSION = Object.freeze([0.011, 0.065]);
  const CROSS_ROD = Object.freeze([0.11, 0.2]);

  const NOTES = Object.freeze({
    a: 'There are only $N$ modes: the lab shows mode $N$.',
    b: 'This mode is within 1 percent of $n\\pi c/L$: for it the chain behaves as a continuous rod.',
    c: 'This mode is at least 10 percent below $n\\pi c/L$: its half wavelength spans only a few spacings, and the continuum does not describe it.',
    d: 'This is the highest mode: neighboring masses move in opposite directions.',
    e: 'The central mass stands still in this mode: it sits at a node.',
    f: 'Every mode of the chain lies below $\\omega_{\\mathrm{th}}$: the chain has only $N$ modes, while the rod\'s count keeps growing with $\\omega_{\\mathrm{th}}$.',
    g: 'One mass between two walls is a single oscillator, with frequency $\\sqrt{2k/m}$.',
    h: 'Below $\\omega_{\\mathrm{th}}$ the chain has more modes than the rod: each chain frequency lies below the rod\'s $n\\pi c/L$, so more of them fit under the same frequency.'
  });
  const NOTE_ORDER = Object.freeze(['a', 'b', 'c', 'd', 'e', 'f', 'g', 'h']);

  // Readouts in display order: [id, label, key, decimals, units]; the central mass's rms carries the
  // unit sqrt(hbar/mu c) in its value and adds "(mass i)". Twelve readouts since 2026-12-04: the
  // wavevector K_n a/pi (the plotted abscissa), the phase velocity (one minus the shortfall) and the
  // one-mode share at an antinode (the dashed curve's peak) restated other quantities and left the
  // panel; their values stay in summary().values.
  const RMS_UNIT = '$\\sqrt{\\hbar/\\mu c}$';
  const READOUTS = Object.freeze([
    ['omega', 'Frequency in $\\sqrt{k/m}$', 'omega', 4, null],
    ['omega-continuum', 'Frequency in $\\pi c/L$', 'omegaContinuum', 4, null],
    ['shortfall', 'Below $n\\pi c/L$ by', 'shortfallPercent', 2, '%'],
    ['v-group', 'Group velocity $v_{\\mathrm{g}}/c$', 'vGroup', 4, null],
    ['band-edge', 'Highest mode in $\\sqrt{k/m}$', 'highest', 4, null],
    ['band-edge-continuum', 'Highest mode in $\\pi c/L$', 'highestContinuum', 4, null],
    ['zp-middle', 'Zero-point rms, central mass', 'zpMiddle', 4, null],
    ['zero-point-energy', 'Zero-point energy in $\\hbar\\sqrt{k/m}$', 'zeroPointEnergy', 4, null],
    ['zero-point-energy-continuum', 'Zero-point energy in $\\hbar\\pi c/L$', 'zeroPointEnergyContinuum', 2, null],
    ['modes-below', 'Chain modes below $\\omega_{\\mathrm{th}}$', 'modesBelow', 0, null],
    ['modes-below-rod', 'Rod modes below $\\omega_{\\mathrm{th}}$', 'continuumCount', 0, null],
    ['modes-below-continuum', 'Rod estimate $L\\omega_{\\mathrm{th}}/\\pi c$', 'continuumEstimate', 2, null]
  ].map(Object.freeze));
  const READOUT_LABELS = Object.freeze(Object.fromEntries(READOUTS.map(([id, label]) => [id, label])));
  const READOUT_GROUPS = Object.freeze([
    Object.freeze({ id: 'this-mode', title: 'This mode', ids: Object.freeze(['omega', 'omega-continuum', 'shortfall', 'v-group']) }),
    Object.freeze({ id: 'whole-chain', title: 'The whole chain', ids: Object.freeze(['band-edge', 'band-edge-continuum', 'zp-middle', 'zero-point-energy', 'zero-point-energy-continuum']) }),
    Object.freeze({ id: 'counting', title: 'Counting modes below $\\omega_{\\mathrm{th}}$', ids: Object.freeze(['modes-below', 'modes-below-rod', 'modes-below-continuum']) })
  ]);

  // ---------------------------------------------------------------------------
  // Parameters
  // ---------------------------------------------------------------------------

  // Card values (ids of lab.yaml), clamped to their ranges; N and n rounded to whole numbers
  function parameters(params) {
    if (params === null || typeof params !== 'object') throw new TypeError('parameters must be an object');
    for (const key of Object.keys(params)) if (!Object.hasOwn(DEFAULTS, key)) throw new RangeError(`Unknown parameter ${key}`);
    const p = { ...DEFAULTS, ...params };
    for (const [key, [lo, hi]] of Object.entries(RANGES)) {
      const v = p[key];
      if (typeof v !== 'number' || !Number.isFinite(v)) throw new TypeError(`${key} must be a finite number`);
      const w = WHOLE[key] ? Math.round(v) : v;
      p[key] = Math.min(hi, Math.max(lo, w));
    }
    return p;
  }
  // The model's quantities; n is the mode shown, requested the control's setting
  function internal(p) {
    const N = p.N, M = N + 1, n = Math.min(p.n, N);
    return { N, M, requested: p.n, n, x: n * PI / (2 * M), ic: Math.floor(M / 2), wth: p.wth, unit: PI / M };
  }

  // ---------------------------------------------------------------------------
  // The closed forms (equations 15.10 to 15.13)
  // ---------------------------------------------------------------------------

  // A_i^(n)/C^(n) for i = 0..N+1, the walls exactly zero
  function amplitudes(N, n) {
    const M = N + 1, a = new Float64Array(M + 1);
    for (let i = 1; i <= N; i++) a[i] = Math.sin(n * PI * i / M);
    return a;
  }
  // omega_n in sqrt(k/m)
  const frequency = (N, n) => 2 * Math.sin(n * PI / (2 * (N + 1)));
  // The weights 1/(2M sin x_n), n = 1..N: the variance of mode n's share at an antinode
  function weights(N) {
    const M = N + 1, w = new Float64Array(N + 1);
    for (let n = 1; n <= N; n++) w[n] = 1 / (2 * M * Math.sin(n * PI / (2 * M)));
    return w;
  }
  // <q_i^2> in hbar/mu c at one mass, O(N)
  function variance(N, i, w = weights(N)) {
    const M = N + 1;
    let s = 0;
    for (let n = 1; n <= N; n++) { const a = Math.sin(n * PI * i / M); s += a * a * w[n]; }
    return s;
  }
  // <q_i^2> for i = 1..N (index 0 unused), O(N^2)
  function variances(N) {
    const w = weights(N), v = new Float64Array(N + 1);
    for (let i = 1; i <= N; i++) v[i] = variance(N, i, w);
    return v;
  }
  // E_0 in hbar sqrt(k/m): the sum of half the frequencies, sum_n sin x_n
  function zeroPointEnergy(N) {
    const M = N + 1;
    let s = 0;
    for (let n = 1; n <= N; n++) s += Math.sin(n * PI / (2 * M));
    return s;
  }
  // Is mode n of N counted below omega_th? The strict, guarded comparison
  const counted = (N, n, wth) => frequency(N, n) < wth - GUARD;
  // The strict count of modes with omega_n < omega_th - GUARD (omega_n increases with n)
  function count(N, wth) {
    let c = 0;
    for (let n = 1; n <= N; n++) { if (counted(N, n, wth)) c++; else break; }
    return c;
  }
  // The same count in closed form: N for omega_th >= 2, else min(N, max(0, ceil(b) - 1)) with
  // b = 2(N+1) arcsin((omega_th - GUARD)/2) / pi
  function countFormula(N, wth) {
    if (wth >= BAND_EDGE) return N;
    const b = 2 * (N + 1) * Math.asin((wth - GUARD) / 2) / PI;
    return Math.min(N, Math.max(0, Math.ceil(b) - 1));
  }
  // The rod's integer count: n >= 1 with n pi c / L < omega_th, that is n pi / (N+1) < omega_th
  function continuumCount(N, wth) {
    const unit = PI / (N + 1);
    let c = 0;
    while ((c + 1) * unit < wth) c++;
    return c;
  }
  // Where each curve reaches omega_th, in Ka/pi: the chain's (null at or above the band edge) and the rod's
  function crossings(wth) {
    return { chain: wth < BAND_EDGE ? 2 * Math.asin(wth / 2) / PI : null, rod: wth / PI };
  }
  // The picture of the chain at a phase of the oscillation: the rest positions X_i/L = i/M and the
  // moved positions, walls included (i = 0 and N + 1 never move)
  function picture(N, n, phase = 0) {
    const M = N + 1, nn = Math.min(Math.max(1, Math.round(n)), N), a = amplitudes(N, nn);
    let steepest = 0;
    for (let i = 0; i < M; i++) steepest = Math.max(steepest, Math.abs(a[i + 1] - a[i]));
    const scale = Math.min(PICTURE_MAX, PICTURE_GAP / (M * steepest)), swing = scale * Math.cos(phase);
    const rest = new Float64Array(M + 1), moved = new Float64Array(M + 1);
    for (let i = 0; i <= M; i++) { rest[i] = i / M; moved[i] = i / M + swing * a[i]; }
    rest[M] = moved[M] = 1;
    return { N, n: nn, rest, moved, spacing: 1 / M, scale };
  }

  // ---------------------------------------------------------------------------
  // Readouts, notes and the equation display
  // ---------------------------------------------------------------------------

  // Fixed decimals; negatives with U+2212; a value that rounds to zero prints without a sign
  function formatFixed(value, digits) {
    if (value === null || value === undefined) return 'n/a';
    if (!Number.isFinite(value)) return 'n/a';
    const s = Math.abs(value).toFixed(digits);
    if (Number(s) === 0) return s;
    return value < 0 ? MINUS + s : s;
  }
  function readouts(values, q) {
    return READOUTS.map(([id, label, key, digits, units]) => {
      const number = formatFixed(values[key], digits);
      const item = { id, label, number, value: number };
      if (id === 'zp-middle') { item.mass = q.ic; item.value = `${number} ${RMS_UNIT} (mass ${q.ic})`; }
      if (units) item.units = units;
      item.group = READOUT_GROUPS.find(g => g.ids.includes(id)).id;
      return item;
    });
  }
  // Each note is true of the displayed state
  function notes(q, values) {
    const on = {
      a: q.requested > q.N,
      b: values.shortfall < WITHIN,
      c: values.shortfall >= BEYOND,
      d: q.n === q.N && q.N >= 2,
      e: (q.n * q.ic) % q.M === 0,
      f: values.highest < q.wth - GUARD,
      g: q.N === 1,
      h: values.modesBelow > values.continuumCount && values.modesBelow < q.N
    };
    return NOTE_ORDER.filter(id => on[id]);
  }
  const gcd = (a, b) => (b === 0 ? a : gcd(b, a % b));
  // omega_n = 2 sqrt(k/m) sin(n pi / 2(N+1)) with the current values, the fraction reduced
  function definition(q, values) {
    const g = gcd(q.n, 2 * q.M), top = q.n / g, bottom = 2 * q.M / g;
    const angle = `${top === 1 ? '' : top}\\pi/${bottom}`;
    return {
      title: 'The frequency of the mode shown',
      tex: `\\omega_{${q.n}}=2\\sqrt{k/m}\\,\\sin(${angle})=${formatFixed(values.omega, 4)}\\,\\sqrt{k/m}=${formatFixed(values.omegaContinuum, 4)}\\,\\pi c/L`
    };
  }

  // ---------------------------------------------------------------------------
  // One update
  // ---------------------------------------------------------------------------

  // Everything but the plotted series, O(N): the readouts, the notes and the equation display
  function summary(params = {}) {
    const p = parameters(params), q = internal(p);
    const omega = frequency(q.N, q.n), sinc = Math.sin(q.x) / q.x;
    const highest = frequency(q.N, q.N), e0 = zeroPointEnergy(q.N), scale = q.M / PI;
    const values = {
      omega, omegaContinuum: omega * scale, shortfall: 1 - sinc, shortfallPercent: 100 * (1 - sinc),
      wavevector: q.n / q.M, vPhase: sinc, vGroup: Math.cos(q.x), zpMode: 1 / Math.sqrt(2 * q.M * Math.sin(q.x)),
      highest, highestContinuum: highest * scale, zpMiddle: Math.sqrt(variance(q.N, q.ic)), centralMass: q.ic,
      modesBelow: count(q.N, q.wth), continuumEstimate: q.wth * scale, continuumCount: continuumCount(q.N, q.wth),
      zeroPointEnergy: e0, zeroPointEnergyContinuum: e0 * scale
    };
    const noteIds = notes(q, values);
    return {
      params: p, q, values,
      readouts: readouts(values, q), notes: noteIds, note: noteIds.map(id => NOTES[id]).join(' '),
      definition: definition(q, values)
    };
  }

  // The rod's crosses: a "+" at each point, as one line series broken by NaN points
  function crosses(points, [hx, hy]) {
    const out = [];
    for (const [x, y] of points) out.push([x - hx, y], [x + hx, y], [NaN, NaN], [x, y - hy], [x, y + hy], [NaN, NaN]);
    return out;
  }

  // The full update: the summary and the series of the four plots
  function compute(params = {}) {
    const s = summary(params), q = s.q, { N, M, n, wth } = q;
    const a = amplitudes(N, n), X = i => (i === M ? 1 : i / M);
    // Mode shape, with the alternating envelope for the upper half of the band
    const masses = [], joined = [], sine = [];
    for (let i = 0; i <= M; i++) {
      joined.push([X(i), a[i]]);
      if (i >= 1 && i <= N) masses.push([X(i), a[i]]);
    }
    for (let j = 0; j < SINE_SAMPLES; j++) {
      const u = j / (SINE_SAMPLES - 1);
      sine.push([u, Math.sin(n * PI * u)]);
    }
    const envelope = [];
    if (2 * n > M) {
      const partner = M - n;
      for (const sign of [1, -1]) {
        if (sign < 0) envelope.push([NaN, NaN]);
        for (let j = 0; j < SINE_SAMPLES; j++) {
          const u = j / (SINE_SAMPLES - 1);
          envelope.push([u, sign * Math.sin(partner * PI * u)]);
        }
      }
    }
    const walls = [[0, -WALL_HALF], [0, WALL_HALF], [NaN, NaN], [1, -WALL_HALF], [1, WALL_HALF]];
    // Dispersion at fixed k and m, in sqrt(k/m) against Ka/pi
    const chain = [];
    for (let j = 0; j < CHAIN_SAMPLES; j++) {
      const sk = j / (CHAIN_SAMPLES - 1);
      chain.push([sk, 2 * Math.sin(PI * sk / 2)]);
    }
    const below = [], above = [], rodPoints = [];
    for (let m = 1; m <= N; m++) {
      (counted(N, m, wth) ? below : above).push([m / M, frequency(N, m)]);
      rodPoints.push([m / M, PI * m / M]);
    }
    const cross = crossings(wth);
    // Refining one rod, in pi c / L against KL/pi: the same chains seen at fixed L, mu and Y
    const scale = M / PI, rodChain = [], xEnd = Math.min(M, ROD_X[1] * 1.05);
    for (let j = 0; j < CHAIN_SAMPLES; j++) {
      const x = xEnd * j / (CHAIN_SAMPLES - 1);
      rodChain.push([x, 2 * scale * Math.sin(PI * x / (2 * M))]);
    }
    const rodBelow = [], rodAbove = [], rodModes = [];
    for (let m = 1; m <= Math.min(N, ROD_MODES); m++) {
      (counted(N, m, wth) ? rodBelow : rodAbove).push([m, frequency(N, m) * scale]);
      rodModes.push([m, m]);
    }
    // Zero-point motion, in sqrt(hbar/mu c)
    const v = variances(N), share = 1 / Math.sqrt(2 * M * Math.sin(q.x));
    const rms = [], shareLine = [[0, 0]];
    for (let i = 1; i <= N; i++) {
      rms.push([X(i), Math.sqrt(v[i])]);
      shareLine.push([X(i), Math.abs(a[i]) * share]);
    }
    shareLine.push([1, 0]);
    return {
      ...s,
      variances: v,
      crossings: cross,
      plots: {
        mode: { masses, joined, walls, sine, envelope },
        dispersion: {
          chain, continuum: [[0, 0], [1, PI]], bandEdge: [[0, BAND_EDGE], [1, BAND_EDGE]],
          threshold: [[0, wth], [1, wth]], below, above, chosen: [[n / M, s.values.omega]],
          rod: crosses(rodPoints, CROSS_DISPERSION), rodPoints,
          chainReach: cross.chain === null ? [] : [[cross.chain, 0], [cross.chain, wth]],
          rodReach: [[cross.rod, 0], [cross.rod, wth]]
        },
        rod: {
          chain: rodChain, line: [[0, 0], [ROD_X[1], ROD_X[1]]], bandEdge: [[0, BAND_EDGE * scale], [ROD_X[1], BAND_EDGE * scale]],
          threshold: [[0, wth * scale], [ROD_X[1], wth * scale]], below: rodBelow, above: rodAbove,
          chosen: [[n, s.values.omegaContinuum]], rod: crosses(rodModes, CROSS_ROD), rodPoints: rodModes,
          // the counting line and the band edge, in pi c/L, when they lie above this plot's fixed frame
          offFrame: {
            threshold: wth * scale > ROD_Y[1] ? wth * scale : null,
            bandEdge: BAND_EDGE * scale > ROD_Y[1] ? BAND_EDGE * scale : null
          }
        },
        zeroPoint: { masses: rms, joined: [[0, 0], ...rms, [1, 0]], share: shareLine }
      },
      axes: {
        mode: { x: MODE_X, y: MODE_Y }, dispersion: { x: DISPERSION_X, y: DISPERSION_Y },
        rod: { x: ROD_X, y: ROD_Y }, zeroPoint: { x: ZERO_POINT_X, y: ZERO_POINT_Y }
      }
    };
  }

  return {
    PI, MINUS, IDS, RANGES, DEFAULTS, WHOLE,
    MODE_X, MODE_Y, DISPERSION_X, DISPERSION_Y, ROD_X, ROD_Y, ZERO_POINT_X, ZERO_POINT_Y,
    ROD_MODES, SINE_SAMPLES, CHAIN_SAMPLES, WALL_HALF, BAND_EDGE, GUARD, WITHIN, BEYOND, PICTURE_MAX, PICTURE_GAP, CROSS_DISPERSION, CROSS_ROD,
    NOTES, NOTE_ORDER, RMS_UNIT, READOUTS, READOUT_LABELS, READOUT_GROUPS,
    parameters, internal, amplitudes, frequency, weights, variance, variances, zeroPointEnergy,
    counted, count, countFormula, continuumCount, crossings, picture, crosses,
    formatFixed, readouts, notes, definition, summary, compute
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // The view of Module 15's chain lab. From the top: the equation display (the frequency of the mode
  // shown with the current values); a picture of the chain, the masses moved along it in the mode
  // shown (enlarged), with a player that runs one period; then four SDK plots in two rows: the mode
  // shape and the zero-point motion (both against X/L), and the two frequency plots side by side,
  // at fixed springs and masses (sqrt(k/m) against Ka/pi) and for one rod cut finer (pi c/L against
  // KL/pi). Both frequency plots mark the counting frequency omega_th: the chain's modes below it are
  // filled dots, those above it open dots, and the rod's modes crosses; on the dispersion plot two
  // thin verticals mark where the chain's curve and the rod's line reach omega_th, whose wavevectors
  // times L/pi are the two counts. Roles and line styles, shared with the module's figures: the
  // chain plot-primary solid, the rod plot-secondary dashed 6 4, the band edge plot-reference dotted
  // 2 3, the counting frequency plot-accent dash-dot 8 3 2 3, the mode shown a larger plot-input dot,
  // the alternating envelope plot-reference dotted. Every legend entry carries a sample of its line
  // or marker, so that color never carries meaning alone (the print theme paints every role black).
  // The two frequency plots share one legend under their row (2026-12-04), whose two verticals'
  // entries state the counts ("chain: 5 modes below", "rod: 4 modes below"); their own legend boxes
  // stay empty.
  // The open dots are SDK scatter circles filled with the panel color by a style rule scoped to
  // this lab, which survives the SDK's redraws. Every plot is made once with fixed domains and only
  // updated, so nothing rescales while a control is dragged; the SDK clips every series at the plot.
  const SVG_NS = 'http://www.w3.org/2000/svg';
  const DASHED = '6 4';
  const DOTTED = '2 3';
  const DASH_DOT = '8 3 2 3';
  const PERIOD_MS = 2400;              // the player: one period of the mode shown, looped
  const STYLE_ID = 'mass-chain-modes-style';
  const STYLE = '.lab[data-lab-src="mass-chain-modes"] .plot-series[data-series="above"] circle{fill:var(--panel)}'
    + '.lab[data-lab-src="mass-chain-modes"] .plot-legend{flex-direction:row!important;gap:4px 14px}'
    + '.lab[data-lab-src="mass-chain-modes"] .lab-frequency-legend{font-size:12px;margin:2px 0 10px}'
    + '.lab[data-lab-src="mass-chain-modes"] .lab-frequency-legend .legend-item{white-space:nowrap}';
  const FREQUENCY_PLOTS = Object.freeze(['dispersion', 'rod']);
  // Two plots in a row when each gets at least 300 px, one above another otherwise
  const CELL_FLEX = '1 1 max(300px, calc(50% - 8px))';
  const PLOTS = Object.freeze([
    { id: 'mode-shape', title: 'Mode shape', x: 'X/L', y: 'Aᵢ⁽ⁿ⁾/C⁽ⁿ⁾', domains: ['MODE_X', 'MODE_Y'] },
    { id: 'zero-point', title: 'Zero-point motion', x: 'X/L', y: 'rms displacement (√(ħ/μc))', domains: ['ZERO_POINT_X', 'ZERO_POINT_Y'] },
    { id: 'dispersion', title: 'Dispersion, fixed springs and masses', x: 'Ka/π', y: 'ω/√(k/m)', domains: ['DISPERSION_X', 'DISPERSION_Y'] },
    { id: 'rod', title: 'One rod cut finer, fixed L, μ and Y', x: 'KL/π (n at the modes)', y: 'ω/(πc/L)', domains: ['ROD_X', 'ROD_Y'] }
  ]);
  // The picture of the chain, in its own 720-unit frame
  const PIC = Object.freeze({ width: 720, height: 78, left: 34, right: 686, mid: 36, wall: 14, wallHalf: 24, tick: [62, 70] });

  function ensureStyle(doc) {
    if (!doc || !doc.head || typeof doc.getElementById !== 'function' || typeof doc.createElement !== 'function') return null;
    const present = doc.getElementById(STYLE_ID);
    if (present) return present;
    const style = doc.createElement('style');
    style.id = STYLE_ID;
    style.textContent = STYLE;
    doc.head.appendChild(style);
    return style;
  }
  const f1 = v => (Math.round(v * 10) / 10).toString();

  StudyLab.register('mass-chain-modes', function mount(root, ctx) {
    const model = ctx.model;
    const doc = root.ownerDocument || document;
    const make = (tag, parent, className) => {
      const e = doc.createElement(tag);
      if (className) e.className = className;
      if (parent) parent.appendChild(e);
      return e;
    };
    const escapeText = s => String(s).replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' })[c]);
    // Plain text with inline TeX between dollar signs
    const withTex = text => String(text).split(/(\$[^$]+\$)/).map(part =>
      (part.length > 1 && part.startsWith('$') && part.endsWith('$') ? ctx.tex(part.slice(1, -1)) : escapeText(part))).join('');
    ensureStyle(doc);

    // The equation display stays at the top of the interactive area (the pattern of Modules 9 to 13)
    const definition = make('section', root, 'lab-state-definition');
    Object.assign(definition.style, { padding: '16px 20px', minWidth: '0', fontSize: '14px' });
    definition.setAttribute('aria-label', 'The frequency of the mode shown, with the current values');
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

    // The picture of the chain, with its player
    const pictureBox = make('figure', layout.plots, 'lab-chain-picture');
    Object.assign(pictureBox.style, { margin: '6px 0 10px', minWidth: '0' });
    const pictureTitle = make('figcaption', pictureBox, 'plot-title');
    const pictureSvg = doc.createElementNS ? doc.createElementNS(SVG_NS, 'svg') : make('svg');
    pictureSvg.setAttribute('viewBox', `0 0 ${PIC.width} ${PIC.height}`);
    pictureSvg.setAttribute('role', 'img');
    pictureSvg.setAttribute('data-output', 'chain-picture');
    if (pictureSvg.style) Object.assign(pictureSvg.style, { width: '100%', height: 'auto', display: 'block' });
    pictureBox.appendChild(pictureSvg);
    let phase = 0, lastPicture = null;
    const animation = ctx.animate({
      duration: PERIOD_MS, loop: true,
      onFrame(t01) { phase = 2 * Math.PI * t01; drawPicture(); }
    });
    const playerBox = make('div', pictureBox, 'lab-chain-player');
    ctx.controls.player(playerBox, animation);

    // Fixed frames: each plot is made once with explicit domains and only updated
    const row = make('div', layout.plots, 'lab-plot-row');
    Object.assign(row.style, { display: 'flex', flexWrap: 'wrap', gap: '0 16px', alignItems: 'flex-start' });
    const charts = {};
    for (const p of PLOTS) {
      const cell = make('div', row, 'lab-plot-cell');
      Object.assign(cell.style, { flex: CELL_FLEX, minWidth: '0' });
      charts[p.id] = ctx.plot(cell, {
        title: p.title,
        x: { label: p.x, domain: model[p.domains[0]].slice() },
        y: { label: p.y, domain: model[p.domains[1]].slice() }
      });
      if (charts[p.id].svg && charts[p.id].svg.setAttribute) charts[p.id].svg.setAttribute('data-output', p.id);
    }
    // The shared legend of the two frequency plots, under their row
    const sharedLegend = make('div', layout.plots, 'plot-legend lab-frequency-legend');
    sharedLegend.setAttribute('aria-label', 'Legend of the two frequency plots');

    // A legend: one entry per labeled series, each with a sample of its line or marker
    const legendBox = chart => {
      const figure = chart.svg && chart.svg.parentElement;
      return (figure && figure.querySelector && figure.querySelector('.plot-legend')) || null;
    };
    function legend(box, series) {
      if (!box) return;
      box.replaceChildren();
      for (const s of series) {
        if (!s.label) continue;
        const item = make('span', box, 'legend-item');
        const svg = doc.createElementNS(SVG_NS, 'svg');
        svg.setAttribute('viewBox', '0 0 30 12'); svg.setAttribute('aria-hidden', 'true'); svg.setAttribute('focusable', 'false');
        Object.assign(svg.style, { width: '30px', height: '12px', minWidth: '30px', flex: '0 0 30px' });
        const color = `var(--plot-${s.role})`;
        let mark;
        if (s.sample === 'dot' || s.sample === 'open') {
          mark = doc.createElementNS(SVG_NS, 'circle');
          mark.setAttribute('cx', '15'); mark.setAttribute('cy', '6'); mark.setAttribute('r', String(Math.min(5, s.width + 1)));
          mark.setAttribute('fill', s.sample === 'open' ? 'var(--panel)' : color);
          mark.setAttribute('stroke', color); mark.setAttribute('stroke-width', s.sample === 'open' ? '1.6' : '1');
        } else {
          mark = doc.createElementNS(SVG_NS, 'path');
          const d = { cross: 'M 10 6 H 20 M 15 1 V 11', bars: 'M 11 1 V 11 M 19 1 V 11', vertical: 'M 15 0 V 12' }[s.sample] || 'M 0 6 H 30';
          mark.setAttribute('d', d); mark.setAttribute('fill', 'none'); mark.setAttribute('stroke', color);
          mark.setAttribute('stroke-width', String(s.width || 2));
          if (s.dash) mark.setAttribute('stroke-dasharray', s.dash);
        }
        svg.appendChild(mark);
        item.appendChild(svg);
        const text = make('span', item);
        text.innerHTML = withTex(s.label);
      }
    }

    // The readouts in three groups, each with its heading
    const groups = {};
    for (const g of model.READOUT_GROUPS) {
      const section = make('section', layout.readouts, 'lab-readout-group');
      section.setAttribute('aria-label', g.title.replace(/\$\\omega_\{\\mathrm\{th\}\}\$/, 'omega th'));
      const heading = make('strong', section);
      heading.innerHTML = withTex(g.title);
      Object.assign(heading.style, { display: 'block', fontSize: '13px', margin: '4px 0 8px' });
      groups[g.id] = make('div', section);
      Object.assign(groups[g.id].style, { marginBottom: '14px' });
    }

    // The series of each plot, in drawing order (the dots last)
    function series(r) {
      const m = r.plots.mode, d = r.plots.dispersion, o = r.plots.rod, z = r.plots.zeroPoint;
      const th = '\\omega_{\\mathrm{th}}';
      const modeSeries = [
        { id: 'joined', label: 'masses joined', role: 'primary', kind: 'line', width: 2, points: m.joined, sample: 'line' },
        { id: 'walls', label: 'walls', role: 'reference', kind: 'line', width: 3, points: m.walls, sample: 'bars' },
        { id: 'sine', label: '$\\sin(n\\pi X/L)$', role: 'secondary', kind: 'line', width: 2, dash: DASHED, points: m.sine, sample: 'line' }
      ];
      if (m.envelope.length) modeSeries.push({ id: 'envelope', label: '$\\pm\\sin((N+1-n)\\pi X/L)$', role: 'reference', kind: 'line', width: 1.5, dash: DOTTED, points: m.envelope, sample: 'line' });
      modeSeries.push({ id: 'masses', label: 'masses', role: 'primary', kind: 'scatter', width: 2.5, points: m.masses, sample: 'dot' });
      // the two frequency plots: the same labels for the same ids, the dispersion plot's two verticals
      // labeled with the chain's strict count and the rod's integer count
      const frequencySeries = (p, reach) => [
        { id: 'chain', label: 'chain', role: 'primary', kind: 'line', width: 2, points: p.chain, sample: 'line' },
        { id: 'continuum', label: 'rod', role: 'secondary', kind: 'line', width: 2, dash: DASHED, points: p.continuum || p.line, sample: 'line' },
        { id: 'band-edge', label: 'band edge', role: 'reference', kind: 'line', width: 1.5, dash: DOTTED, points: p.bandEdge, sample: 'line' },
        { id: 'threshold', label: `counting line $${th}$`, role: 'accent', kind: 'line', width: 2, dash: DASH_DOT, points: p.threshold, sample: 'line' },
        ...reach,
        { id: 'rod', label: 'rod modes', role: 'secondary', kind: 'line', width: 1.6, points: p.rod, sample: 'cross' },
        { id: 'below', label: 'counted', role: 'primary', kind: 'scatter', width: 2, points: p.below, sample: 'dot' },
        { id: 'above', label: 'not counted', role: 'primary', kind: 'scatter', width: 2, points: p.above, sample: 'open' },
        { id: 'chosen', label: 'mode $n$', role: 'input', kind: 'scatter', width: 3.5, points: p.chosen, sample: 'dot' }
      ];
      const modesBelow = (who, count) => `${who}: ${count} mode${count === 1 ? '' : 's'} below`;
      return {
        'mode-shape': modeSeries,
        'zero-point': [
          { id: 'joined', label: 'all modes', role: 'primary', kind: 'line', width: 2, points: z.joined, sample: 'line' },
          { id: 'share', label: 'mode $n$ alone', role: 'secondary', kind: 'line', width: 2, dash: DASHED, points: z.share, sample: 'line' },
          { id: 'masses', label: 'masses', role: 'primary', kind: 'scatter', width: 2.5, points: z.masses, sample: 'dot' }
        ],
        dispersion: frequencySeries(d, [
          // at or above the band edge the chain never reaches the counting line: no vertical, so its entry
          // shows a counted dot (reviewer round 1, 2026-12-04)
          { id: 'chain-reach', label: modesBelow('chain', r.values.modesBelow), role: 'primary', kind: 'line', width: 1, points: d.chainReach, sample: d.chainReach.length ? 'vertical' : 'dot' },
          { id: 'rod-reach', label: modesBelow('rod', r.values.continuumCount), role: 'secondary', kind: 'line', width: 1, dash: DASHED, points: d.rodReach, sample: 'vertical' }
        ]),
        rod: frequencySeries(o, [])
      };
    }

    // On the plot of one rod cut finer, a line above the fixed frame is named at the top left with
    // its height in pi c/L (the counting line's height is the rod estimate L omega_th / pi c)
    function offFrameNotes(off) {
      const top = model.ROD_Y[1], out = [];
      if (off.threshold !== null) out.push({ x: 0.3, y: top, role: 'accent', label: `↑ counting line ${off.threshold.toFixed(2)}` });
      if (off.bandEdge !== null) out.push({ x: 0.3, y: top - 0.8, role: 'reference', label: `↑ band edge ${off.bandEdge.toFixed(2)}` });
      return out;
    }

    // The picture: walls, springs, the masses at their moved positions and ticks at their rest positions
    function zigzag(x0, x1, y, teeth, amp) {
      const len = x1 - x0;
      if (teeth < 1 || len <= 6) return `M${f1(x0)} ${f1(y)}H${f1(x1)}`;
      const lead = Math.min(3, len * 0.15), body = len - 2 * lead, step = body / (2 * teeth);
      let d = `M${f1(x0)} ${f1(y)}h${f1(lead)}`;
      for (let k = 0; k < 2 * teeth; k++) d += `L${f1(x0 + lead + step * (k + 0.5))} ${f1(y + (k % 2 ? amp : -amp))}`;
      return d + `L${f1(x1 - lead)} ${f1(y)}H${f1(x1)}`;
    }
    function pictureMarkup(p) {
      const span = PIC.right - PIC.left, X = u => PIC.left + span * u, M = p.N + 1, gap = span / M;
      const radius = Math.max(2.2, Math.min(10, 0.18 * gap)), teeth = gap >= 26 ? 5 : 0, amp = Math.min(5, 0.2 * gap);
      const ink = 'var(--plot-reference)', bead = 'var(--plot-primary)';
      let svg = '';
      // the walls, hatched on their outer sides
      for (const [face, out] of [[PIC.left, -1], [PIC.right, 1]]) {
        const x0 = Math.min(face, face + out * PIC.wall), y0 = PIC.mid - PIC.wallHalf, y1 = PIC.mid + PIC.wallHalf;
        svg += `<path d="M${f1(face)} ${f1(y0)}V${f1(y1)}" fill="none" stroke="${ink}" stroke-width="2"/>`;
        let hatch = '';
        for (let y = y0; y < y1; y += 6) hatch += `M${f1(x0)} ${f1(y + 6)}L${f1(x0 + PIC.wall)} ${f1(y)}`;
        svg += `<path d="${hatch}" fill="none" stroke="${ink}" stroke-width="1"/>`;
      }
      // the rest positions, each with an arrow to where its mass has moved (none when the move is
      // tiny); a long chain gets an arrow at every step-th mass, counted from the middle, so that
      // arrows do not run into each other
      let ticks = '', arrows = '';
      const yArrow = (PIC.tick[0] + PIC.tick[1]) / 2, step = Math.max(1, Math.ceil(p.N / 12)), middle = Math.ceil(M / 2);
      for (let i = 1; i <= p.N; i++) {
        const x0 = X(p.rest[i]), x1 = X(p.moved[i]), dx = x1 - x0;
        ticks += `M${f1(x0)} ${PIC.tick[0]}V${PIC.tick[1]}`;
        if (Math.abs(dx) >= 4 && Math.abs(i - middle) % step === 0) {
          const head = Math.min(4, Math.abs(dx) * 0.45), sign = Math.sign(dx);
          arrows += `M${f1(x0)} ${f1(yArrow)}H${f1(x1)}M${f1(x1 - sign * head)} ${f1(yArrow - head * 0.7)}L${f1(x1)} ${f1(yArrow)}L${f1(x1 - sign * head)} ${f1(yArrow + head * 0.7)}`;
        }
      }
      svg += `<path d="${ticks}" fill="none" stroke="${ink}" stroke-width="1.2"/>`;
      if (arrows) svg += `<path d="${arrows}" fill="none" stroke="var(--plot-input)" stroke-width="1.4" stroke-linejoin="round" stroke-linecap="round"/>`;
      // the springs between neighbors, from wall face or bead edge to the next
      let springs = '';
      for (let i = 0; i <= p.N; i++) {
        const a = X(p.moved[i]) + (i === 0 ? 0 : radius), b = X(p.moved[i + 1]) - (i + 1 === M ? 0 : radius);
        springs += zigzag(a, b, PIC.mid, teeth, amp);
      }
      svg += `<path d="${springs}" fill="none" stroke="${ink}" stroke-width="1.4" stroke-linejoin="round"/>`;
      // the masses
      for (let i = 1; i <= p.N; i++) svg += `<circle cx="${f1(X(p.moved[i]))}" cy="${PIC.mid}" r="${f1(radius)}" fill="${bead}" stroke="${bead}" stroke-width="1"/>`;
      return svg;
    }
    function drawPicture() {
      const st = ctx.state.all();
      const p = model.picture(model.parameters(st).N, model.parameters(st).n, phase);
      lastPicture = p;
      pictureSvg.innerHTML = pictureMarkup(p);
      pictureSvg.setAttribute('aria-label', `The chain of ${p.N} masses between two walls in mode ${p.n}; each mass is moved along the chain by its enlarged displacement; short ticks below mark the rest positions, and arrows run from them to where the masses have moved, for every mass or, on a long chain, for every few masses.`);
    }

    let destroyed = false, last = null;
    function draw() {
      if (destroyed) return;
      const r = model.compute(ctx.state.all());
      last = r;
      if (r.definition.tex !== definitionTex) {
        definitionTitle.textContent = r.definition.title;
        definitionEquation.innerHTML = ctx.tex(r.definition.tex, { display: true });
        definitionTex = r.definition.tex;
      }
      pictureTitle.innerHTML = withTex(`The chain in mode $n=${r.q.n}$ of $N=${r.q.N}$, each mass moved along the chain (enlarged); arrows run from the rest positions`);
      drawPicture();
      const s = series(r);
      const notes = { rod: offFrameNotes(r.plots.rod.offFrame) };
      for (const id of Object.keys(charts)) {
        charts[id].update(s[id], notes[id] || []);
        legend(legendBox(charts[id]), FREQUENCY_PLOTS.includes(id) ? [] : s[id]);
      }
      legend(sharedLegend, s.dispersion);
      for (const g of model.READOUT_GROUPS) ctx.readouts(groups[g.id], r.readouts.filter(item => item.group === g.id));
      ctx.notes(layout.notes, r.note);
    }

    if (layout.notes.setAttribute) { layout.notes.setAttribute('role', 'status'); layout.notes.setAttribute('aria-live', 'polite'); }
    const unsubscribe = ctx.state.onChange(draw);
    draw();
    return {
      destroy() {
        destroyed = true;
        unsubscribe();
        if (animation && animation.pause) animation.pause();
        last = null;
      },
      // For the checks: the plots, the picture, the readout groups, the equation display and the last update
      charts, groups, legend: sharedLegend, picture: { svg: pictureSvg, title: pictureTitle, get last() { return lastPicture; }, get phase() { return phase; } },
      animation, definition: { section: definition, title: definitionTitle, equation: definitionEquation },
      get last() { return last; }
    };
  });
})();

}).call(window);
