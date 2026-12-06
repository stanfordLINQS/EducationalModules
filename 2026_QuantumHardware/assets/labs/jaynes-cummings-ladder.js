/* jaynes-cummings-ladder: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['jaynes-cummings-ladder'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // Module 18's lab: the block panel (m18-der-jc-block), the dispersive panel (m18-der-dispersive-expansion) and
  // the level-shift panel (m18-der-level-shift) made interactive, for the four blocks n = 1..4 at once. One
  // transition at omega_a and one mode at omega_c, coupled by the real, positive g in the rotating wave
  // approximation, in the frame that rotates at omega_a for the atom and the mode (the constant -omega_a/2
  // dropped). The block of n >= 1 excitations, in the basis (|ng>, |(n-1)e>) and in units of g, with
  // d = delta/g and delta = omega_c - omega_a:
  //   H_n/(hbar g) = (n - 1/2) d 1 + [[d/2, sqrt n], [sqrt n, -d/2]]
  // The block panel gives the exact doublet and the states of equation 18.9:
  //   lambda_+-/g = (n - 1/2) d +- R_n/2,   R_n = sqrt(d^2 + 4n)   (the splitting in units of g)
  //   2theta_n = atan2(2 sqrt n, -d), between 0 and pi; the weight of |(n-1)e> in |n+> is (1 - d/R_n)/2
  // The level-shift panel measures each dressed level from the bare level it continues (the bare levels of the
  // block, n d and (n - 1) d, are (n - 1/2) d +- |d|/2, that is +-|d|/2 about the center):
  //   s_n/g = R_n/2 - |d|/2 = 2n/(R_n + |d|)   (the cancellation-free form; s_n = sqrt n on resonance)
  // and the dispersive panel gives its estimate n g^2/|delta| (n/|d| in units of g), the dispersive levels at
  // +-(|d|/2 + n/|d|) about the center, and chi/g = 1/d. The estimate exceeds the exact shift by
  //   n/|d| - s_n = 4 n^2/(|d| (R_n + |d|)^2),   about n^2/|d|^3 far from resonance.
  // The dashed curves and marks are drawn only for |d| > 2 sqrt(n), where the series in g sqrt(n)/delta
  // converges (a display choice: it converges at the boundary too, but poorly). Closed forms only: no numerical
  // diagonalization. Pure arithmetic: no DOM, no storage, no randomness.
  //
  // Every knob value is replaced by the nearest point of its step grid: n by the integer round(n), and the
  // detuning by d = k/10 with the integer k = round(10 delta). Every condition that compares knob values (the
  // notes, the dashed-curve mask, delta = 0) compares the integers: |d| > 2 sqrt(n) is k^2 > 400 n, |d| >= 10
  // sqrt(n) is k^2 >= 10000 n, so slider arithmetic never flips a tie.

  const MINUS = '−';
  const UNDEFINED = 'undefined';
  const IDS = Object.freeze(['n', 'delta', 'disp']);
  const RANGES = Object.freeze({ n: Object.freeze([1, 4]), delta: Object.freeze([-20, 20]) });
  const STEPS = Object.freeze({ n: 1, delta: 0.1 });
  const GRID = Object.freeze({ n: 1, delta: 10 });          // a value is k / GRID[id] with an integer k
  const DEFAULTS = Object.freeze({ n: 2, delta: -6, disp: 'on' });
  const DISP_CHOICES = Object.freeze(['off', 'on']);
  const N_VALUES = Object.freeze([1, 2, 3, 4]);

  // Fixed frames: nothing rescales while a control moves. The detuning frame is the knob's range [-20, 20] with a
  // margin of 1 g, so that the marker at +-20 g stands clear of the frame line. The level frame holds the largest
  // exact level, sqrt(400 + 16)/2 = 10.198 g, and the largest dashed level, 10.2 g. The shift frame holds the
  // largest shift, 2 g (n = 4 on resonance), and keeps 0.15 g below the bare level so that it is not the frame line.
  const DETUNING_AXIS = Object.freeze([-21, 21]);
  const LEVEL_AXIS = Object.freeze([-11, 11]);
  const SHIFT_AXIS = Object.freeze([-0.15, 2.2]);

  // Samples on the knob grid: d_j = (j - 200)/10 for j = 0..400, so d = 0 and every boundary of the dashed
  // curves fall on samples
  const DETUNING_SAMPLES = 401, DETUNING_CENTER = 200;

  // Note thresholds in units of g sqrt(n): the dispersive regime from 10, the dashed curves beyond 2
  const DISPERSIVE_FACTOR = 10, MASK_FACTOR = 2;

  const NOTES = Object.freeze({
    a: 'On resonance: each dressed state is an equal superposition of the excited atom with $n-1$ photons and the atom in $|g\\rangle$ with $n$ photons. The splitting is $2g\\sqrt n$, so the level shifts $g\\sqrt n$ of neighboring blocks differ by steps that shrink as $n$ grows.',
    b: 'Dispersive regime: the dressed states are close to the bare states, each level shift is close to $ng^2/|\\delta|$, and the shifts of neighboring blocks differ by nearly $|\\chi|=g^2/|\\delta|$.',
    c: 'Strong mixing: the expansion in $g\\sqrt n/\\delta$ does not converge for $|\\delta|<2g\\sqrt n$ and is poor at the boundary, so the dashed curve and mark of this block are not drawn.',
    d: 'Mode below the atom: the upper dressed state is mostly the excited atom with one photon fewer.',
    e: 'Mode above the atom: the upper dressed state is mostly the atom in its ground state with $n$ photons.'
  });
  const NOTE_ORDER = Object.freeze(['a', 'b', 'c', 'd', 'e']);

  // Readouts in display order, two to a row: [id, label, key, units_tex]; four decimals each
  const READOUTS = Object.freeze([
    ['resonant', 'Resonant splitting $2g\\sqrt n$', 'resonant', 'g'],
    ['splitting', 'Splitting $\\lambda_+-\\lambda_-$', 'splitting', 'g'],
    ['ratio', 'Ratio $g/|\\delta|$', 'ratio', null],
    ['block-ratio', 'Ratio $g\\sqrt n/|\\delta|$', 'blockRatio', null],
    ['chi', 'Dispersive shift $\\chi=g^2/\\delta$', 'chi', 'g'],
    ['weight-plus', 'Weight of $|(n-1)e\\rangle$ in $|n+\\rangle$', 'weightPlus', null],
    ['estimate', 'Level shift $ng^2/|\\delta|$', 'estimate', 'g'],
    ['shift', 'Level shift, exact', 'shift', 'g']
  ].map(Object.freeze));
  const READOUT_IDS = Object.freeze(READOUTS.map(r => r[0]));
  const DECIMALS = 4;
  // A value within this relative distance of a half of its last digit is that half and goes to the even digit
  // (an exact half occurs only for rational values, such as chi = 10/64)
  const TIE_TOLERANCE = 1e-12;

  // ---------------------------------------------------------------------------
  // Parameters
  // ---------------------------------------------------------------------------

  function parameters(params) {
    if (params === null || typeof params !== 'object') throw new TypeError('parameters must be an object');
    for (const key of Object.keys(params)) if (!Object.hasOwn(DEFAULTS, key)) throw new RangeError(`Unknown parameter ${key}`);
    const p = { ...DEFAULTS, ...params };
    for (const key of ['n', 'delta']) if (typeof p[key] !== 'number' || !Number.isFinite(p[key])) throw new TypeError(`${key} must be a finite number`);
    if (!DISP_CHOICES.includes(p.disp)) throw new RangeError('disp must be on or off');
    const n = Math.min(RANGES.n[1], Math.max(RANGES.n[0], Math.round(p.n)));
    const kMax = Math.round(RANGES.delta[1] * GRID.delta), kMin = Math.round(RANGES.delta[0] * GRID.delta);
    const k = Math.min(kMax, Math.max(kMin, Math.round(p.delta * GRID.delta))) + 0;
    return { values: { n, delta: k / GRID.delta, disp: p.disp }, n, k, disp: p.disp === 'on' };
  }

  // ---------------------------------------------------------------------------
  // The closed forms, in units of g; d = k/10
  // ---------------------------------------------------------------------------

  // R = sqrt(d^2 + 4n) = sqrt(k^2 + 400 n)/10: the root of an integer, the same for k and -k
  const splittingOf = (n, k) => Math.sqrt(k * k + 400 * n) / GRID.delta;
  // The level shift 2n/(R + |d|), with |d| from the integer k
  const shiftOf = (n, k, R = splittingOf(n, k)) => 2 * n / (R + (k < 0 ? -k : k) / GRID.delta);

  // One setting: the doublet, the angle, the weights, the shift and, for d != 0, the dispersive values
  function block(n, k) {
    const d = k / GRID.delta, a = (k < 0 ? -k : k) / GRID.delta, R = splittingOf(n, k), center = (n - 0.5) * d;
    const shift = shiftOf(n, k, R), root = Math.sqrt(n);
    const out = {
      n, k, d, R, splitting: R, center,
      lambdaPlus: center + R / 2, lambdaMinus: center - R / 2,
      cos2: -d / R, sin2: 2 * root / R,
      twoTheta: Math.atan2(2 * root, -d),
      weightPlus: 0.5 * (1 - d / R), weightMinus: 0.5 * (1 + d / R),
      resonant: 2 * root, shift,
      ratio: null, blockRatio: null, chi: null, estimate: null, estimateError: null, dispPlus: null, dispMinus: null
    };
    if (k !== 0) {
      out.ratio = 1 / a;
      out.blockRatio = root / a;
      out.chi = 1 / d;
      out.estimate = n / a;
      out.estimateError = 4 * n * n / (a * (R + a) * (R + a));   // = n/|d| - s_n, without the cancellation
      out.dispPlus = center + a / 2 + n / a; out.dispMinus = center - a / 2 - n / a;
    }
    return out;
  }

  // The integer conditions of the notes and of the dashed curves
  const outsideMask = (n, k) => k * k > MASK_FACTOR * MASK_FACTOR * 100 * n;        // |d| > 2 sqrt(n)
  const dispersiveRegime = (n, k) => k * k >= DISPERSIVE_FACTOR * DISPERSIVE_FACTOR * 100 * n; // |d| >= 10 sqrt(n)

  function notes(n, k) {
    const on = {
      a: k === 0,
      b: dispersiveRegime(n, k),
      c: k !== 0 && !outsideMask(n, k),
      d: k < 0 && outsideMask(n, k),
      e: k > 0 && outsideMask(n, k)
    };
    return NOTE_ORDER.filter(id => on[id]);
  }

  // ---------------------------------------------------------------------------
  // Formatting
  // ---------------------------------------------------------------------------

  // Round the nonnegative scaled value to an integer, an exact half (within TIE_TOLERANCE) to the even integer
  function roundScaled(scaled) {
    const low = Math.floor(scaled);
    if (Math.abs(scaled - low - 0.5) <= TIE_TOLERANCE * Math.max(1, scaled)) return low + (low % 2);
    return Math.round(scaled);
  }
  // Four decimals; negatives with U+2212; a value that rounds to zero prints without a sign
  function formatFixed(value, digits = DECIMALS) {
    if (value === null || value === undefined) return UNDEFINED;
    if (!Number.isFinite(value)) throw new RangeError('formatFixed needs a finite value');
    const scale = 10 ** digits, units = roundScaled(Math.abs(value) * scale);
    const s = (units / scale).toFixed(digits);
    return units === 0 || value >= 0 ? s : MINUS + s;
  }

  function readouts(b) {
    return READOUTS.map(([id, label, key, unitsTex]) => {
      const value = formatFixed(b[key]);
      const item = { id, label, value };
      if (unitsTex && value !== UNDEFINED) item.units_tex = unitsTex;
      return item;
    });
  }

  // ---------------------------------------------------------------------------
  // The equation display: the doublet, its substitution with the current values, the two answers
  // ---------------------------------------------------------------------------

  const SYMBOLIC = '\\lambda_\\pm=\\Big(n-\\frac12\\Big)\\delta\\pm\\frac12\\sqrt{\\delta^2+4ng^2}';
  // The substitution is set on two rows, the second beginning with the plus-or-minus sign, so that it fits the
  // 278 px the header has at a 360 px viewport at every setting (one row would need up to 325 px)
  // The grid decimal of k/10 in TeX: an integer, or one decimal; a negative value in parentheses
  function gridTex(k) {
    const m = Math.abs(k), s = m % GRID.delta === 0 ? String(m / GRID.delta) : (m / GRID.delta).toFixed(1);
    return k < 0 ? `(-${s})` : s;
  }
  function substitutionTex(n, k) {
    const factor = k < 0 ? gridTex(k) : `\\cdot ${gridTex(k)}`;
    return `\\begin{aligned}\\lambda_\\pm/g&=\\Big(${n}-\\frac12\\Big)${factor}\\\\&\\quad\\pm\\frac12\\sqrt{${gridTex(k)}^2+4\\cdot ${n}}\\end{aligned}`;
  }
  // The answers in TeX: the readout strings with U+2212 written as the TeX minus
  const texNumber = s => s.replace(MINUS, '-');
  function answersTex(b) {
    return `\\lambda_+=${texNumber(formatFixed(b.lambdaPlus))}\\,g,\\quad\\lambda_-=${texNumber(formatFixed(b.lambdaMinus))}\\,g`;
  }
  function definition(b) {
    return {
      title: 'The two levels of the chosen block, with the current values',
      rows: [SYMBOLIC, substitutionTex(b.n, b.k), answersTex(b)]
    };
  }

  // ---------------------------------------------------------------------------
  // One update
  // ---------------------------------------------------------------------------

  // The readouts, notes and equation display, without the drawn curves
  function summary(params = {}) {
    const p = parameters(params), b = block(p.n, p.k), noteIds = notes(p.n, p.k);
    return {
      params: p.values, n: p.n, k: p.k, disp: p.disp, values: b,
      readouts: readouts(b), notes: noteIds, note: noteIds.map(id => NOTES[id]).join(' '),
      definition: definition(b)
    };
  }

  const detuningAt = j => (j - DETUNING_CENTER) / GRID.delta;

  // The drawn data. Levels: the doublet of every block relative to its own center, the dispersive levels of the
  // chosen block (a NaN level where they are not drawn), the bare levels +-d/2 that every block shares, and the marker.
  // Shifts: for every block at the chosen detuning, the exact shift and its estimate n/|d| (null where it is not
  // drawn). Each detuning sample takes one square root per block, reused by both branches.
  function curves(n, k, disp) {
    const blocks = N_VALUES.map(m => ({ n: m, plus: [], minus: [] }));
    const dispPlus = [], dispMinus = [];
    for (let j = 0; j < DETUNING_SAMPLES; j++) {
      const kj = j - DETUNING_CENTER, d = kj / GRID.delta;
      for (const b of blocks) {
        const half = splittingOf(b.n, kj) / 2;
        b.plus.push([d, half]); b.minus.push([d, -half]);
      }
      if (disp && outsideMask(n, kj)) {
        const a = (kj < 0 ? -kj : kj) / GRID.delta, out = a / 2 + n / a;
        dispPlus.push([d, out]); dispMinus.push([d, -out]);
      } else { dispPlus.push([d, NaN]); dispMinus.push([d, NaN]); }
    }
    const [x0, x1] = RANGES.delta, d = k / GRID.delta, a = (k < 0 ? -k : k) / GRID.delta;
    return {
      levels: {
        blocks, chosen: n, dispPlus, dispMinus,
        bareG: [[x0, x0 / 2], [x1, x1 / 2]],                 // |ng> at +d/2
        bareE: [[x0, -x0 / 2], [x1, -x1 / 2]],               // |(n-1)e> at -d/2
        marker: [[d, LEVEL_AXIS[0]], [d, LEVEL_AXIS[1]]]
      },
      shifts: {
        chosen: n,
        rows: N_VALUES.map(m => ({ n: m, exact: shiftOf(m, k), estimate: disp && k !== 0 && outsideMask(m, k) ? m / a : null }))
      }
    };
  }

  // The full update: the summary and every drawn curve
  function compute(params = {}) {
    const s = summary(params);
    return { ...s, plots: curves(s.n, s.k, s.disp) };
  }

  return {
    MINUS, UNDEFINED, IDS, RANGES, STEPS, GRID, DEFAULTS, DISP_CHOICES, N_VALUES,
    DETUNING_AXIS, LEVEL_AXIS, SHIFT_AXIS, DETUNING_SAMPLES, DETUNING_CENTER, DISPERSIVE_FACTOR, MASK_FACTOR,
    NOTES, NOTE_ORDER, READOUTS, READOUT_IDS, DECIMALS, TIE_TOLERANCE, SYMBOLIC,
    parameters, splittingOf, shiftOf, block, outsideMask, dispersiveRegime, notes,
    roundScaled, formatFixed, readouts,
    gridTex, substitutionTex, answersTex, definition, summary, detuningAt, curves, compute
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // Two plots side by side when the row has room for both, one above the other otherwise. On the left, the levels
  // of the four blocks against the detuning, each relative to its own center, so that the four avoided crossings
  // share the bare levels; the chosen block is drawn bold and the others thin. On the right, the level shifts at
  // the chosen detuning: how far each block's dressed level stands outside its bare level, exact and in the
  // dispersive estimate, on a scale about nine times finer than the left plot's.
  //
  // Roles and line styles, shared with the module's figures: the chosen block's exact levels plot-primary, solid;
  // its dispersive levels plot-secondary, dashed 6 4; the other blocks plot-reference, thin and solid (their
  // estimates dashed); the bare levels plot-tertiary, dotted 2 3; the detuning marker plot-bound, long dashes 12 5.
  // Each legend entry names its line style and carries a sample of the line, since color alone never tells two
  // things apart, also in print, where every color is black and the widths and dashes remain.
  //
  // Each plot is its own SVG drawn at the measured width of its figure, one SVG unit per CSS pixel, with a 46 px
  // left and 12 px right margin around the frame and the plot text at 12 px: nothing in the lab relies on
  // horizontal scrolling. Fixed frames: the domains and the ticks never change with a control. Every series is
  // clipped at its frame; the labels stand inside it, placed from estimated glyph advances clear of every curve,
  // on a halo of the panel color so that the marker or a grid line passing behind a label does not cross it.

  const MINUS = '−';
  const FONT = 12;                                    // px
  const ASCENT = 0.78 * FONT, DESCENT = 0.24 * FONT;  // the text box around a baseline
  const MARGIN = Object.freeze({ left: 46, right: 12, top: 10, bottom: 44 });
  const GAP = 3;                                      // px between a curve label and any curve or label
  const STYLE = Object.freeze({ solid: null, dashed: '6 4', short: '4 3', dotted: '2 3', long: '12 5' });
  const WIDTH = Object.freeze({ chosen: 2.5, other: 1.25, bare: 1.5, marker: 1.5, link: 1 });
  const CELL_GAP = 16;
  // The chosen block's dispersive levels lie within 0.2 g of its exact levels wherever they are drawn beyond
  // |delta| = 5 g, under 3 px on the 22 g frame, so a 2 px dashed line under the solid one would not show. They are
  // drawn as a 5 px dashed band under the bare and exact levels, whose dashes stand out on each side of the line
  const DISP_WIDTH = 5;
  const LEVEL_RATIO = 0.8, LEVEL_MIN_H = 240, LEVEL_MAX_H = 330;
  // The shift plot's two columns and its label column, as fractions of its frame width
  const EXACT_COLUMN = Object.freeze([0.05, 0.36]), ESTIMATE_COLUMN = Object.freeze([0.46, 0.7]), LABEL_X = 0.74;
  const WIDE = '(min-width: 720px)';                  // the readouts in two columns from this viewport, one below
  const NARROW = 420;                                 // below this width the legend stacks
  const SVG_NS = 'http://www.w3.org/2000/svg';

  // Conservative advances in em for the plot text (system sans fonts at 12 px), used to place labels
  const ADVANCE = (() => {
    const a = { ' ': 0.3, '.': 0.32, ',': 0.32, '|': 0.32, '/': 0.42, '(': 0.4, ')': 0.4, '+': 0.68, '-': 0.42, '=': 0.68,
      '−': 0.68, '±': 0.68, '⟨': 0.48, '⟩': 0.48, '½': 0.92, '²': 0.44, '√': 0.66,
      'λ': 0.62, 'δ': 0.6, i: 0.28, j: 0.28, l: 0.28, f: 0.4, r: 0.42, t: 0.42, m: 0.92, w: 0.86 };
    for (const c of '0123456789') a[c] = 0.66;
    return a;
  })();
  const advance = c => (ADVANCE[c] !== undefined ? ADVANCE[c] : c >= 'A' && c <= 'Z' ? 0.74 : 0.62);
  const textWidth = (s, px = FONT) => [...String(s)].reduce((w, c) => w + advance(c) * px, 0);

  // Tick numerals from the tick values: "0" for zero, U+2212 for negatives
  function tickText(v) {
    if (v === 0) return '0';
    const s = String(Number(Math.abs(v).toPrecision(12)));
    return v < 0 ? MINUS + s : s;
  }
  const r2 = v => String(Math.round(v * 100) / 100 + 0);
  const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
  const ket = s => `|${s}⟩`;

  // The two plots: frames, ticks and axis titles. The shift plot has no numeric x axis: its two columns are named
  // under the frame
  function plotSpecs(model) {
    return Object.freeze([
      { id: 'levels', title: 'Levels of the four blocks', x: model.DETUNING_AXIS, y: model.LEVEL_AXIS,
        xTicks: [-20, -10, 0, 10, 20], yTicks: [-10, -5, 0, 5, 10], xTitle: 'detuning δ/g', yTitle: '(λ − (n − ½)δ)/g' },
      { id: 'shifts', title: 'Level shifts at this detuning', x: [0, 1], y: model.SHIFT_AXIS,
        xTicks: [], yTicks: [0, 0.5, 1, 1.5, 2], xTitle: '', yTitle: 'level shift / g',
        categories: [['exact', (EXACT_COLUMN[0] + EXACT_COLUMN[1]) / 2], ['ng²/|δ|', (ESTIMATE_COLUMN[0] + ESTIMATE_COLUMN[1]) / 2]] }
    ].map(Object.freeze));
  }

  // The frame of a plot at the width w and the frame height fh: margins, frame size and the data transforms
  const levelHeight = fw => Math.round(Math.min(LEVEL_MAX_H, Math.max(LEVEL_MIN_H, fw * LEVEL_RATIO)));
  function frameAt(spec, width, fh) {
    const w = Math.max(1, Math.round(width));
    const fw = Math.max(40, w - MARGIN.left - MARGIN.right);
    const h = fh === undefined ? levelHeight(fw) : fh;
    const left = MARGIN.left, top = MARGIN.top, right = left + fw, bottom = top + h;
    const [x0, x1] = spec.x, [y0, y1] = spec.y;
    return {
      width: w, height: bottom + MARGIN.bottom, left, top, right, bottom, fw, fh: h,
      X: x => left + fw * (x - x0) / (x1 - x0), Y: y => bottom - h * (y - y0) / (y1 - y0)
    };
  }

  // A polyline in SVG units with NaN breaks, as one path
  function pathData(points, f) {
    let d = '', pen = false;
    for (const [x, y] of points) {
      if (!Number.isFinite(x) || !Number.isFinite(y)) { pen = false; continue; }
      d += `${pen ? 'L' : 'M'}${r2(f.X(x))} ${r2(f.Y(y))}`;
      pen = true;
    }
    return d;
  }

  // The axes, ticks, grid and titles of a frame
  function axesMarkup(spec, f) {
    let s = `<g class="plot-axis">`;
    for (const t of spec.xTicks) {
      const x = f.X(t);
      s += `<path d="M${r2(x)} ${f.top}V${f.bottom}" class="plot-grid" fill="none"/>`;
      s += `<text x="${r2(x)}" y="${f.bottom + 17}" text-anchor="middle" font-size="${FONT}" data-tick="x">${esc(tickText(t))}</text>`;
    }
    for (const [name, at] of spec.categories || []) {
      s += `<text x="${r2(f.X(at))}" y="${f.bottom + 17}" text-anchor="middle" font-size="${FONT}" data-tick="category">${esc(name)}</text>`;
    }
    for (const t of spec.yTicks) {
      const y = f.Y(t);
      s += `<path d="M${f.left} ${r2(y)}H${f.right}" class="plot-grid" fill="none"/>`;
      s += `<text x="${f.left - 6}" y="${r2(y + 4)}" text-anchor="end" font-size="${FONT}" data-tick="y">${esc(tickText(t))}</text>`;
    }
    s += `<path d="M${f.left} ${f.top}V${f.bottom}H${f.right}V${f.top}H${f.left}" fill="none"/>`;
    if (spec.xTitle) s += `<text x="${r2(f.left + f.fw / 2)}" y="${f.bottom + 36}" text-anchor="middle" font-size="${FONT}" data-axis="x">${esc(spec.xTitle)}</text>`;
    s += `<text x="0" y="0" text-anchor="middle" font-size="${FONT}" data-axis="y" transform="translate(13 ${r2(f.top + f.fh / 2)}) rotate(-90)">${esc(spec.yTitle)}</text>`;
    return s + '</g>';
  }

  const seriesAttrs = s => `class="plot-series" data-series="${s.id}" data-role="${s.role}"${s.chosen !== undefined ? ` data-chosen="${s.chosen}"` : ''} stroke="var(--plot-${s.role})" stroke-width="${s.width}" fill="none"${s.dash ? ` stroke-dasharray="${s.dash}"` : ''}`;
  const seriesMarkup = (s, f) => `<g ${seriesAttrs(s)}><path d="${pathData(s.points, f)}" fill="none"/></g>`;

  // ---------------------------------------------------------------------------
  // Curve labels of the levels: a box beside a curve, scanned from the right end of the frame leftward to 45
  // percent of its width, clear of every curve that any block can draw
  // ---------------------------------------------------------------------------

  // A polyline in SVG units, sorted by x, with NaN breaks kept as NaN
  function track(points, f) {
    const xs = new Float64Array(points.length), ys = new Float64Array(points.length);
    points.forEach(([x, y], i) => { xs[i] = Number.isFinite(x) ? f.X(x) : NaN; ys[i] = Number.isFinite(y) ? f.Y(y) : NaN; });
    return { xs, ys };
  }
  // The extreme SVG y of a track over [xa, xb], or null; the first segment that can reach xa is found by bisection
  function extremeY(tr, xa, xb, wantMax) {
    const { xs, ys } = tr, n = xs.length;
    let lo = 0, hi = n - 1;
    if (n > 8 && Number.isFinite(xs[0]) && Number.isFinite(xs[n - 1])) {
      while (hi - lo > 1) { const mid = (lo + hi) >> 1; if (!(xs[mid] < xa)) hi = mid; else lo = mid; }
      lo = Math.max(0, lo - 1);
    } else lo = 0;
    let best = null;
    const take = y => { if (best === null || (wantMax ? y > best : y < best)) best = y; };
    for (let i = lo; i + 1 < n; i++) {
      let ax = xs[i], ay = ys[i], bx = xs[i + 1], by = ys[i + 1];
      if (!(Number.isFinite(ax) && Number.isFinite(ay) && Number.isFinite(bx) && Number.isFinite(by))) continue;
      if (ax > bx) [ax, ay, bx, by] = [bx, by, ax, ay];
      if (ax > xb && n > 8) break;
      if (bx < xa || ax > xb) continue;
      const atX = x => (bx === ax ? ay : ay + (by - ay) * (x - ax) / (bx - ax));
      take(atX(Math.max(ax, xa))); take(atX(Math.min(bx, xb)));
    }
    return best;
  }
  // The vertical clearance between a box and a track over the box widened by GAP on each side (0 when they meet)
  function boxDistance(box, tr) {
    const xa = box.x0 - GAP, xb = box.x1 + GAP;
    const above = extremeY(tr, xa, xb, false), below = extremeY(tr, xa, xb, true);
    if (above === null) return Infinity;
    if (below < box.y0) return box.y0 - below;
    if (above > box.y1) return above - box.y1;
    return 0;
  }
  const boxesApart = (a, b) => a.x1 + GAP <= b.x0 || b.x1 + GAP <= a.x0 || a.y1 + GAP <= b.y0 || b.y1 + GAP <= a.y0;

  // labels: [{id, text, role, target (track), side: 'above' | 'below'}]; avoid: every track that may be drawn
  function placeLabels(labels, avoid, f) {
    const placed = [];
    for (const L of labels) {
      const w = textWidth(L.text), h = ASCENT + DESCENT;
      let chosen = null, fallback = null;
      for (let xr = f.right - GAP; xr - w >= f.left + f.fw * 0.45; xr -= 1) {
        const x0 = xr - w, ext = extremeY(L.target, x0 - GAP, xr + GAP, L.side === 'below');
        if (ext === null) continue;
        const y0 = L.side === 'above' ? ext - GAP - h : ext + GAP, box = { x0, x1: xr, y0, y1: y0 + h };
        const inside = box.y0 >= f.top + 1 && box.y1 <= f.bottom - 1;
        let clear = Infinity;
        for (const tr of avoid) { clear = Math.min(clear, boxDistance(box, tr)); if (clear < GAP) break; }
        const apart = placed.every(p => boxesApart(box, p.box));
        if (inside && apart && clear >= GAP) { chosen = box; break; }
        const score = (inside ? 0 : -100) + (apart ? 0 : -50) + Math.min(clear, GAP);
        if (!fallback || score > fallback.score) fallback = { box, score };
      }
      const box = chosen || fallback.box;
      placed.push({ id: L.id, text: L.text, role: L.role, box, clear: Boolean(chosen), baseline: box.y0 + ASCENT });
    }
    return placed;
  }
  const labelText = (p, extra = '') =>
    `<text x="${r2(p.box.x0)}" y="${r2(p.baseline)}" font-size="${FONT}"${extra} fill="var(--plot-${p.role})" stroke="var(--panel)" stroke-width="3" stroke-linejoin="round" paint-order="stroke" data-label="${p.id}">${esc(p.text)}</text>`;

  // ---------------------------------------------------------------------------
  // The levels of the four blocks
  // ---------------------------------------------------------------------------

  // The series in drawing order: the marker first, so that the curves lie over it; the thin blocks; the chosen
  // block's dashed band; the bare levels; the chosen block's levels on top
  function levelSeries(r) {
    const P = r.plots.levels, n = r.n, out = [
      { id: 'marker', role: 'bound', width: WIDTH.marker, dash: STYLE.long, points: P.marker }
    ];
    for (const b of P.blocks) if (b.n !== n) out.push(
      { id: `block-${b.n}-plus`, role: 'reference', chosen: false, width: WIDTH.other, dash: STYLE.solid, points: b.plus },
      { id: `block-${b.n}-minus`, role: 'reference', chosen: false, width: WIDTH.other, dash: STYLE.solid, points: b.minus });
    if (r.disp) out.push(
      { id: 'dispersive-plus', role: 'secondary', width: DISP_WIDTH, dash: STYLE.dashed, points: P.dispPlus },
      { id: 'dispersive-minus', role: 'secondary', width: DISP_WIDTH, dash: STYLE.dashed, points: P.dispMinus });
    const chosen = P.blocks[n - 1];
    out.push(
      { id: 'bare-g', role: 'tertiary', width: WIDTH.bare, dash: STYLE.dotted, points: P.bareG },
      { id: 'bare-e', role: 'tertiary', width: WIDTH.bare, dash: STYLE.dotted, points: P.bareE },
      { id: `block-${n}-plus`, role: 'primary', chosen: true, width: WIDTH.chosen, dash: STYLE.solid, points: chosen.plus },
      { id: `block-${n}-minus`, role: 'primary', chosen: true, width: WIDTH.chosen, dash: STYLE.solid, points: chosen.minus });
    return out;
  }

  // The tracks that the labels avoid at a frame: every block's two levels, the bare levels and every block's
  // dispersive levels, so that the labels stand at one place for every block, detuning and toggle. Returns the
  // avoided tracks and the two envelopes that the outer labels follow.
  function levelGuides(model, f) {
    const all = model.N_VALUES.map(m => model.curves(m, 0, true).levels);
    const blocks = all[0].blocks, avoid = [];
    for (const b of blocks) avoid.push(track(b.plus, f), track(b.minus, f));
    avoid.push(track(all[0].bareG, f), track(all[0].bareE, f));
    for (const L of all) avoid.push(track(L.dispPlus, f), track(L.dispMinus, f));
    // the outermost upper and lower curves at each sample: the n = 4 level or a dashed level beyond it
    const top = blocks[3].plus.map(([x, y], j) => [x, Math.max(y, ...all.map(L => (Number.isFinite(L.dispPlus[j][1]) ? L.dispPlus[j][1] : y)))]);
    const bottom = blocks[3].minus.map(([x, y], j) => [x, Math.min(y, ...all.map(L => (Number.isFinite(L.dispMinus[j][1]) ? L.dispMinus[j][1] : y)))]);
    return { avoid, top: track(top, f), bottom: track(bottom, f), bareG: avoid[8], bareE: avoid[9] };
  }
  function levelLabels(n, guides, f) {
    // at the right end the upper bundle is |n+> above the line |ng> = +delta/2, the lower bundle |n-> below |(n-1)e>
    return placeLabels([
      { id: 'chosen-plus', text: ket(`${n}+`), role: 'primary', target: guides.top, side: 'above' },
      { id: 'bare-g', text: ket(`${n}g`), role: 'tertiary', target: guides.bareG, side: 'below' },
      { id: 'bare-e', text: ket(`${n - 1}e`), role: 'tertiary', target: guides.bareE, side: 'above' },
      { id: 'chosen-minus', text: ket(`${n}${MINUS}`), role: 'primary', target: guides.bottom, side: 'below' }
    ], guides.avoid, f);
  }

  // ---------------------------------------------------------------------------
  // The level shifts at the chosen detuning
  // ---------------------------------------------------------------------------

  // Two columns: the exact shift of each block on the left, its estimate n g^2/|delta| on the right (where the
  // series converges), joined by a thin line; the bare level along the bottom; a label "n = m" for each block to
  // the right, spread at least one line apart and joined to its level by a leader where it had to move
  function shiftParts(r, f) {
    const S = r.plots.shifts, n = S.chosen;
    const ex = EXACT_COLUMN.map(u => f.left + u * f.fw), es = ESTIMATE_COLUMN.map(u => f.left + u * f.fw);
    const rows = S.rows.map(row => {
      const chosen = row.n === n, yExact = f.Y(row.exact), yEstimate = row.estimate === null ? null : f.Y(row.estimate);
      return { ...row, chosen, yExact, yEstimate, end: yEstimate === null ? [ex[1], yExact] : [es[1], yEstimate] };
    });
    // labels: from the lowest level up, each at least one line above the one below, then moved down as a whole if
    // the top one leaves the frame
    const line = ASCENT + DESCENT + 1, centers = [];
    rows.forEach((row, i) => { centers.push(Math.min(row.end[1], f.bottom - line / 2, i ? centers[i - 1] - line : Infinity)); });
    const over = f.top + line / 2 - centers[centers.length - 1];
    if (over > 0) for (let i = centers.length - 1; i >= 0; i--) centers[i] = i === centers.length - 1 ? centers[i] + over : Math.max(centers[i], centers[i + 1] + line);
    const lx = f.left + LABEL_X * f.fw;
    const labels = rows.map((row, i) => ({
      id: `n-${row.n}`, text: `n = ${row.n}`, role: row.chosen ? 'primary' : 'reference', chosen: row.chosen,
      box: { x0: lx, x1: lx + textWidth(`n = ${row.n}`), y0: centers[i] - (ASCENT + DESCENT) / 2, y1: centers[i] + (ASCENT + DESCENT) / 2 },
      baseline: centers[i] - (ASCENT + DESCENT) / 2 + ASCENT, leader: Math.abs(centers[i] - row.end[1]) > 1 ? [row.end, [lx - GAP, centers[i]]] : null
    }));
    return { rows, labels, ex, es, bare: f.Y(0) };
  }
  function shiftMarkup(r, f) {
    const { rows, labels, ex, es, bare } = shiftParts(r, f);
    const seg = (id, role, chosen, width, dash, x0, x1, y) =>
      `<g ${seriesAttrs({ id, role, chosen, width, dash })}><path d="M${r2(x0)} ${r2(y)}H${r2(x1)}" fill="none"/></g>`;
    let s = `<g ${seriesAttrs({ id: 'bare', role: 'tertiary', width: WIDTH.bare, dash: STYLE.dotted })}><path d="M${f.left} ${r2(bare)}H${f.right}" fill="none"/></g>`;
    // the other blocks first, the chosen block on top
    for (const row of [...rows.filter(x => !x.chosen), ...rows.filter(x => x.chosen)]) {
      const w = row.chosen ? WIDTH.chosen : WIDTH.other;
      if (row.yEstimate !== null) {
        s += `<g ${seriesAttrs({ id: `link-${row.n}`, role: 'reference', width: WIDTH.link })}><path d="M${r2(ex[1])} ${r2(row.yExact)}L${r2(es[0])} ${r2(row.yEstimate)}" fill="none"/></g>`;
        s += seg(`estimate-${row.n}`, row.chosen ? 'secondary' : 'reference', row.chosen, w, row.chosen ? STYLE.dashed : STYLE.short, es[0], es[1], row.yEstimate);
      }
      s += seg(`exact-${row.n}`, row.chosen ? 'primary' : 'reference', row.chosen, w, STYLE.solid, ex[0], ex[1], row.yExact);
    }
    let text = '';
    for (const L of labels) {
      if (L.leader) s += `<g ${seriesAttrs({ id: `leader-${L.id.slice(2)}`, role: 'reference', width: WIDTH.link })}><path d="M${r2(L.leader[0][0] + 2)} ${r2(L.leader[0][1])}L${r2(L.leader[1][0])} ${r2(L.leader[1][1])}" fill="none"/></g>`;
      text += labelText(L, L.chosen ? ' font-weight="600"' : '');
    }
    return { body: s, labels, text };
  }

  // ---------------------------------------------------------------------------
  // The two plots
  // ---------------------------------------------------------------------------

  function legends(r) {
    const n = r.n, line = (label, role, width, dash) => ({ label, role, width, dash, kind: 'line' });
    return {
      levels: [
        line(`block n = ${n}, exact (bold)`, 'primary', WIDTH.chosen, STYLE.solid),
        ...(r.disp ? [line(`block n = ${n}, dispersive (dashed)`, 'secondary', DISP_WIDTH, STYLE.dashed)] : []),
        line('the other blocks, n growing outward (thin)', 'reference', WIDTH.other, STYLE.solid),
        line('bare levels ±δ/2 (dotted)', 'tertiary', WIDTH.bare, STYLE.dotted),
        line('this detuning (long dashes)', 'bound', WIDTH.marker, STYLE.long)],
      shifts: [
        line(`block n = ${n}, exact (bold)`, 'primary', WIDTH.chosen, STYLE.solid),
        ...(r.disp ? [line(`block n = ${n}, ng²/|δ| (bold dashed)`, 'secondary', WIDTH.chosen, STYLE.dashed),
          line('the other blocks, thin: exact solid, ng²/|δ| dashed', 'reference', WIDTH.other, STYLE.short)]
          : [line('the other blocks, exact (thin)', 'reference', WIDTH.other, STYLE.solid)]),
        line('bare level (dotted)', 'tertiary', WIDTH.bare, STYLE.dotted)]
    };
  }

  // The full SVG of one plot at the width w (and, for the shifts, the frame height of the levels). The labels of
  // the levels depend only on the block and the width, so they are placed once per block and width and reused.
  function plotMarkup(spec, width, r, model, uid, cache, fh) {
    const f = frameAt(spec, width, fh);
    let body = '', text = '', labels = [];
    if (spec.id === 'levels') {
      body = levelSeries(r).map(s => seriesMarkup(s, f)).join('');
      const key = `${r.n}|${f.width}`;
      if (cache && cache.has(key)) labels = cache.get(key);
      else {
        const gk = `guides|${f.width}`;
        let guides = cache && cache.get(gk);
        if (!guides) { guides = levelGuides(model, f); if (cache) cache.set(gk, guides); }
        labels = levelLabels(r.n, guides, f);
        if (cache) cache.set(key, labels);
      }
      text = labels.map(p => labelText(p)).join('');
    } else {
      const m = shiftMarkup(r, f);
      body = m.body; labels = m.labels; text = m.text;
    }
    const clip = `${uid}-clip`;
    const svg = `<svg xmlns="${SVG_NS}" viewBox="0 0 ${f.width} ${f.height}" width="100%" role="img" aria-label="${esc(spec.title)}" data-output="${spec.id}">` +
      `<defs><clipPath id="${clip}"><rect x="${f.left}" y="${f.top}" width="${f.fw}" height="${f.fh}"/></clipPath></defs>` +
      axesMarkup(spec, f) + `<g clip-path="url(#${clip})">${body}</g>` + `<g class="plot-annotation plot-curve-labels">${text}</g>` + '</svg>';
    return { svg, frame: f, labels };
  }

  function legendMarkup(entries) {
    return entries.map(e => {
      const color = `var(--plot-${e.role})`;
      const sample = `<path d="M1 5H25" stroke="${color}" stroke-width="${e.width}" fill="none"${e.dash ? ` stroke-dasharray="${e.dash}"` : ''}/>`;
      return `<span class="legend-item"><svg xmlns="${SVG_NS}" width="26" height="10" viewBox="0 0 26 10" style="width:26px;height:10px;flex:0 0 26px;display:inline-block" aria-hidden="true" focusable="false">${sample}</svg><span>${esc(e.label)}</span></span>`;
    }).join('');
  }

  StudyLab.register('jaynes-cummings-ladder', function mount(root, ctx) {
    const model = ctx.model;
    const doc = root.ownerDocument || document;
    const make = (tag, parent, className) => {
      const e = doc.createElement(tag);
      if (className) e.className = className;
      if (parent) parent.appendChild(e);
      return e;
    };
    const SPECS = plotSpecs(model);

    // The equation display at the top of the interactive area: three display blocks, each wrapping on its
    // own (the doublet, its substitution with the current values, the two levels)
    const definition = make('section', root, 'lab-state-definition');
    Object.assign(definition.style, { padding: '16px 20px', minWidth: '0', fontSize: '14px' });
    definition.setAttribute('aria-label', 'The doublet of the chosen block with the current values');
    definition.setAttribute('aria-live', 'polite');
    const definitionTitle = make('strong', definition);
    const definitionRows = make('div', definition);
    Object.assign(definitionRows.style, { display: 'flex', flexWrap: 'wrap', alignItems: 'center', columnGap: '28px', maxWidth: '100%' });
    const rows = ['Symbolic form', 'Current values', 'Result'].map(name => {
      const row = make('div', definitionRows);
      // 2 px on the right hold the 2 px strut KaTeX sets after each fraction, so the row does not scroll
      Object.assign(row.style, { flex: '0 1 auto', minWidth: '0', maxWidth: '100%', overflowX: 'auto', paddingRight: '2px' });
      row.setAttribute('tabindex', '0');
      row.setAttribute('role', 'group');
      row.setAttribute('aria-label', name);
      return row;
    });
    const shownTex = [null, null, null];

    const layout = ctx.layout(root);
    ctx.controls.fromCard(layout.controls);
    // The Defaults button carries no tooltip from the card; give it the default's description
    const DEFAULT_SHOWS = 'Two excitations with the mode below the atom.';
    if (layout.controls && typeof layout.controls.querySelectorAll === 'function') {
      for (const button of layout.controls.querySelectorAll('.presets button')) if (button.textContent === 'Defaults') button.title = DEFAULT_SHOWS;
    }

    // The plots: the levels and the shifts side by side when the row holds 340 px and 200 px, one above the
    // other otherwise; the shifts take the frame height of the levels
    const grid = make('div', layout.plots, 'lab-plot-row');
    Object.assign(grid.style, { display: 'flex', flexWrap: 'wrap', gap: `0 ${CELL_GAP}px`, alignItems: 'flex-start' });
    const host = typeof window !== 'undefined' ? window : null;
    const wide = host && typeof host.matchMedia === 'function' ? host.matchMedia(WIDE) : null;
    const plots = SPECS.map(spec => {
      const cell = make('div', grid, 'lab-plot-cell');
      Object.assign(cell.style, { flex: spec.id === 'levels' ? '3 1 340px' : '2 1 200px', minWidth: '0' });
      const figure = make('figure', cell, 'study-plot');
      Object.assign(figure.style, { overflowX: 'hidden' });
      const caption = make('figcaption', figure, 'plot-title');
      caption.textContent = spec.title;
      const holder = make('div', figure, 'plot-svg');
      const legend = make('div', figure, 'plot-legend');
      // the SDK's legend size: the stylesheet gives .plot-legend 10 px, and the SDK sets its own legends to 12 px
      legend.style.fontSize = '12px';
      return { spec, cell, figure, holder, legend, width: 0, markup: null, shownSvg: null, shownLegend: null };
    });
    const widthOf = node => (node && typeof node.getBoundingClientRect === 'function' ? node.getBoundingClientRect().width : 0);

    let destroyed = false, last = null, legendSets = null;
    const labelCache = new Map();
    function renderAll() {
      if (!last) return;
      let fh;
      for (const p of plots) {
        p.width = Math.round(widthOf(p.figure) || widthOf(p.cell) || 600);
        p.markup = plotMarkup(p.spec, p.width, last, model, `${ctx.id}-${p.spec.id}`, labelCache, fh);
        if (p.spec.id === 'levels') fh = p.markup.frame.fh;
        if (p.markup.svg !== p.shownSvg) { p.holder.innerHTML = p.markup.svg; p.shownSvg = p.markup.svg; }
        const legend = legendMarkup(legendSets[p.spec.id]);
        if (legend !== p.shownLegend) { p.legend.innerHTML = legend; p.shownLegend = legend; }
        p.legend.style.flexDirection = p.width < NARROW ? 'column' : 'row';
      }
    }
    const changed = () => plots.some(p => Math.round(widthOf(p.figure)) !== p.width);
    const observers = plots.map(p => {
      if (typeof ResizeObserver !== 'function') return null;
      const o = new ResizeObserver(() => { if (!destroyed && changed()) renderAll(); });
      o.observe(p.figure);
      return o;
    });
    const onResize = () => { if (!destroyed && changed()) renderAll(); };
    if (!observers.some(Boolean) && host && typeof host.addEventListener === 'function') host.addEventListener('resize', onResize);

    function draw() {
      if (destroyed) return;
      const r = model.compute(ctx.state.all());
      last = r;
      legendSets = legends(r);
      definitionTitle.textContent = r.definition.title;
      r.definition.rows.forEach((tex, i) => {
        if (tex === shownTex[i]) return;
        rows[i].innerHTML = ctx.tex(tex, { display: true });
        shownTex[i] = tex;
      });
      renderAll();
      ctx.readouts(layout.readouts, r.readouts);
      // The readouts in two columns from a 720 px viewport, one below it
      const group = layout.readouts && typeof layout.readouts.querySelector === 'function' ? layout.readouts.querySelector(':scope > .readout-items') : null;
      if (group) Object.assign(group.style, { display: 'grid', gridTemplateColumns: wide && wide.matches ? 'repeat(2, minmax(0, 1fr))' : 'minmax(0, 1fr)', gap: '14px 20px' });
      ctx.notes(layout.notes, r.note);
    }

    const unsubscribe = ctx.state.onChange(draw);
    if (wide && typeof wide.addEventListener === 'function') wide.addEventListener('change', draw);
    draw();
    return {
      destroy() {
        destroyed = true;
        unsubscribe();
        for (const o of observers) if (o) o.disconnect();
        if (host && typeof host.removeEventListener === 'function') host.removeEventListener('resize', onResize);
        if (wide && typeof wide.removeEventListener === 'function') wide.removeEventListener('change', draw);
        last = null;
      },
      // For the checks: the plots, the equation display, the last update and the label estimate
      resize: () => { if (!destroyed) renderAll(); },
      plots, SPECS, DEFAULT_SHOWS, MARGIN, FONT, GAP, ASCENT, DESCENT, DISP_WIDTH, WIDTH, WIDE, EXACT_COLUMN, ESTIMATE_COLUMN, LABEL_X,
      textWidth, tickText, frameAt, levelHeight, shiftParts, legends,
      definition: { section: definition, title: definitionTitle, rows },
      get last() { return last; }
    };
  });
})();

}).call(window);
