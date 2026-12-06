/* coherent-phase-space: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['coherent-phase-space'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // A coherent state in phase space (m4, plan section 7 as amended by sections 13 to 15).
  // The oscillator H0 = hbar w_m (a^dag a + 1/2) under the resonant force
  // F(t) = 2 F_w cos(w_m t + phi), in the text's rotating frame (l.265):
  //   H_int = -x_zp F_w (e^{i phi} a + a^dag e^{-i phi}).
  // Units: theta = w_m t (time in periods is theta / 2 pi); amplitudes are dimensionless
  // and hbar cancels. The force enters only through r = x_zp F_w / (hbar w_m) = |d alpha / d theta|,
  // the distance the amplitude moves in the rotating frame per radian of the free phase.
  // ("r" is a name in this code only; the page writes x_zp F_w / hbar w_m.)
  //   Rotating frame (eq-m4-add-rotating-amplitude): alpha(t) = alpha(0) + i r theta e^{-i phi}.
  //   Lab frame (eq-m4-add-lab-amplitude): mean of a = e^{-i theta} alpha(t).
  //   Number distribution (eq-m4-add-number-distribution), the same in both frames:
  //     P(n) = e^{-|alpha|^2} |alpha|^{2n} / n!,  n = 0 .. max(10, ceil(|alpha|^2 + 6|alpha| + 6)).
  //   Means (eq-m4-add-means): <x>/x_zpf = 2 Re, <p>/p_zpf = 2 Im of the lab-frame mean of a.
  //   Spread (eq-m4-add-spread): a disk of radius 1/2 in the amplitude plane.
  //   Closest approach to the origin (A30 step 6): along the straight line the smallest
  //     |alpha|^2 is at theta_* = -Re(alpha(0)^* u) / r with u = i e^{-i phi}, clamped to
  //     [0, theta]; unclamped it equals (Im(alpha(0)^* u))^2 = d_perp^2.
  // The displayed probabilities are never renormalized. Pure functions only: no DOM,
  // no storage, no randomness.

  const TWO_PI = 2 * Math.PI;
  const DEG = Math.PI / 180;
  const RANGES = Object.freeze({
    re0: Object.freeze([-2.5, 2.5]),
    im0: Object.freeze([-2.5, 2.5]),
    rate: Object.freeze([0, 0.1]),
    phi: Object.freeze([0, 345]),
    periods: Object.freeze([0, 3])
  });
  const FRAMES = Object.freeze(['lab', 'rotating']);
  const DEFAULTS = Object.freeze({ re0: 1.5, im0: 0, rate: 0, phi: 0, periods: 1, frame: 'lab' });
  const PATH_SAMPLES = 601;          // equally spaced times from 0 to t
  const DISK_POINTS = 97;            // closed line: 96 segments
  const DISK_RADIUS = 0.5;           // one standard deviation of x/2x_zpf and of p/2p_zpf
  const MIN_N_MAX = 10;
  const CROSSING_TOLERANCE = 1e-9;   // d_perp below this: the line passes through the origin
  const AT_ORIGIN = 1e-9;            // |alpha(0)| below this: the run starts at the origin
  const NEAR_APPROACH = 0.01;        // smallest mean number below this: a near approach
  // Fixed frames (Amir, 2026-11-14): the axes never rescale while the controls move.
  // The largest reachable |alpha| is 2.5*sqrt(2) + 0.1 * 2*pi*3 = 5.42; with the disk radius
  // 0.5 it stays below 6, and n_max at that amplitude is 68, below 70.
  const PLANE_HALF_WIDTH = 6;
  const N_AXIS_MAX = 70;
  const PROBABILITY_TOP = 1;

  // ---------------------------------------------------------------------------
  // Parameters
  // ---------------------------------------------------------------------------

  function parameters(params = {}) {
    if (params === null || typeof params !== 'object' || Array.isArray(params)) throw new TypeError('Parameters must be an object.');
    for (const id of Object.keys(params))
      if (!Object.prototype.hasOwnProperty.call(DEFAULTS, id)) throw new RangeError('Unknown parameter: ' + id);
    const p = Object.assign({}, DEFAULTS, params);
    const out = {};
    for (const id of Object.keys(RANGES)) {
      const v = p[id];
      if (typeof v !== 'number' || !Number.isFinite(v)) throw new TypeError(id + ' must be a finite number.');
      out[id] = Math.min(RANGES[id][1], Math.max(RANGES[id][0], v));
    }
    if (!FRAMES.includes(p.frame)) throw new RangeError('frame must be "lab" or "rotating".');
    out.frame = p.frame;
    return out;
  }

  // ---------------------------------------------------------------------------
  // The equations
  // ---------------------------------------------------------------------------

  // u = i e^{-i phi} = (sin phi, cos phi): the direction of the push in the rotating frame.
  function pushDirection(phiDegrees) {
    const phi = phiDegrees * DEG;
    return [Math.sin(phi), Math.cos(phi)];
  }

  // alpha(t) = alpha(0) + i r theta e^{-i phi}  (eq-m4-add-rotating-amplitude), theta = w_m t.
  function rotatingAmplitude(p, theta) {
    const u = pushDirection(p.phi), s = p.rate * theta;
    return [p.re0 + s * u[0], p.im0 + s * u[1]];
  }

  // e^{-i theta} z: the lab frame adds one clockwise turn per period (eq-m4-add-lab-amplitude).
  function toLabFrame(z, theta) {
    const c = Math.cos(theta), s = Math.sin(theta);
    return [c * z[0] + s * z[1], c * z[1] - s * z[0]];
  }
  function labAmplitude(p, theta) {
    return toLabFrame(rotatingAmplitude(p, theta), theta);
  }

  // n_max = max(10, ceil(|alpha|^2 + 6|alpha| + 6)).
  function nMax(absAlpha) {
    return Math.max(MIN_N_MAX, Math.ceil(absAlpha * absAlpha + 6 * absAlpha + 6));
  }

  // P(n) = e^{-mu} mu^n / n! for n = 0 .. nmax (eq-m4-add-number-distribution), by the
  // recursion P(n) = P(n-1) mu / n; mu = 0 gives P(0) = 1 and zeros. Not renormalized.
  function poisson(mu, nmax) {
    if (!(mu >= 0) || !Number.isFinite(mu)) throw new RangeError('mu must be a finite nonnegative number.');
    if (!Number.isInteger(nmax) || nmax < 0) throw new RangeError('nmax must be a nonnegative integer.');
    const P = new Float64Array(nmax + 1);
    P[0] = Math.exp(-mu);
    for (let n = 1; n <= nmax; n++) P[n] = P[n - 1] * mu / n;
    return P;
  }

  // Closest approach to the origin along the rotating-frame line, for 0 <= theta' <= theta
  // (A30 step 6). proj = Re(alpha(0)^* u), perp = Im(alpha(0)^* u); theta_* = -proj / r.
  // With no force or no elapsed time the smallest mean number is |alpha(0)|^2 at t = 0.
  function closestApproach(p, theta) {
    const u = pushDirection(p.phi), r = p.rate;
    const proj = p.re0 * u[0] + p.im0 * u[1];
    const perp = p.re0 * u[1] - p.im0 * u[0];
    const start = p.re0 * p.re0 + p.im0 * p.im0;
    const dPerp = Math.abs(perp);
    const thetaStar = r > 0 ? -proj / r : NaN;
    const startsAtOrigin = Math.sqrt(start) < AT_ORIGIN;
    let at = 0, meanNumber = start;
    if (r > 0 && theta > 0 && thetaStar > 0) {
      if (thetaStar <= theta) { at = thetaStar; meanNumber = perp * perp; }
      else {
        at = theta;
        const z = rotatingAmplitude(p, theta);
        meanNumber = z[0] * z[0] + z[1] * z[1];
      }
    }
    // The line passes through the origin (exact crossing) when d_perp vanishes and the run
    // does not start there; the crossing has happened when theta_* lies within [0, theta].
    const throughOrigin = r > 0 && !startsAtOrigin && dPerp < CROSSING_TOLERANCE && thetaStar > 0;
    const crossed = throughOrigin && thetaStar <= theta;
    return {
      theta: at, periods: at / TWO_PI, meanNumber,
      thetaStar, periodsStar: thetaStar / TWO_PI, dPerp, proj, perp,
      startsAtOrigin, throughOrigin, crossed
    };
  }

  // ---------------------------------------------------------------------------
  // Formatting (plan section 4 rounding rule and section 7 readouts)
  // ---------------------------------------------------------------------------

  // Fixed decimals; a value that rounds to zero prints without a minus sign ("0.00").
  function formatFixed(value, digits) {
    if (!Number.isFinite(value)) return '—';
    const s = value.toFixed(digits);
    return Number(s) === 0 ? (0).toFixed(digits) : s;
  }
  // The SDK's `auto` format with `digits` decimals: scientific below 1e-3 and from 1e5 on.
  function formatAuto(value, digits = 4) {
    if (!Number.isFinite(value)) return '—';
    const m = Math.abs(value);
    if (m > 0 && (m < 1e-3 || m >= 1e5)) return value.toExponential(digits);
    return formatFixed(value, digits);
  }
  // The same digits as inline TeX for the notes: 5.2660e-7 becomes 5.2660\times10^{-7}.
  function texAuto(value, digits = 4) {
    const s = formatAuto(value, digits);
    const m = s.match(/^(-?[\d.]+)e([+-]?)(\d+)$/);
    if (!m) return s;
    return `$${m[1]}\\times10^{${m[2] === '-' ? '-' : ''}${m[3]}}$`;
  }

  // ---------------------------------------------------------------------------
  // Plot coordinates
  // ---------------------------------------------------------------------------

  function circle(center, radius, count = DISK_POINTS) {
    const pts = new Array(count);
    for (let j = 0; j < count; j++) {
      const a = TWO_PI * (j % (count - 1)) / (count - 1);
      pts[j] = [center[0] + radius * Math.cos(a), center[1] + radius * Math.sin(a)];
    }
    return pts;
  }

  // Half-width: fixed at PLANE_HALF_WIDTH, the same for every setting and both frames, so
  // that the plane does not rescale while a control is dragged.
  function planeHalfWidth() {
    return PLANE_HALF_WIDTH;
  }

  function pathPoints(p, theta, frame) {
    const pts = new Array(PATH_SAMPLES);
    for (let k = 0; k < PATH_SAMPLES; k++) {
      const th = theta * k / (PATH_SAMPLES - 1);
      pts[k] = frame === 'lab' ? labAmplitude(p, th) : rotatingAmplitude(p, th);
    }
    return pts;
  }

  // ---------------------------------------------------------------------------
  // Readouts and the note
  // ---------------------------------------------------------------------------

  function readouts(r) {
    return [
      { id: 'amplitude-real', label: 'Amplitude now, real part', value: formatFixed(r.shown[0], 2) },
      { id: 'amplitude-imaginary', label: 'Amplitude now, imaginary part', value: formatFixed(r.shown[1], 2) },
      { id: 'mean-number', label: 'Mean number of quanta', value: formatFixed(r.meanNumber, 3) },
      { id: 'ground-probability', label: 'Probability of the ground state', value: formatAuto(r.groundProbability, 4) },
      { id: 'mean-position', label: 'Mean position, in units of $x_{\\mathrm{zpf}}$', value: formatFixed(r.meanPosition, 2) },
      { id: 'mean-momentum', label: 'Mean momentum, in units of $p_{\\mathrm{zpf}}$', value: formatFixed(r.meanMomentum, 2) },
      { id: 'smallest-mean', label: 'Smallest mean number since $t=0$', value: formatFixed(r.closest.meanNumber, 3) },
      { id: 'smallest-time', label: 'Time of the smallest mean number, in periods', value: formatFixed(r.closest.periods, 2) }
    ];
  }

  const NOTES = Object.freeze({
    offLab: 'The force is off: the amplitude turns once per period at a fixed distance from the origin, and the number distribution does not change.',
    offRotating: 'The force is off: in the rotating frame the amplitude stays at its starting value, and the number distribution does not change.',
    offVacuum: 'The force is off and the starting amplitude is zero: the oscillator stays in its ground state, and the number distribution does not change.',
    on: 'In the rotating frame the amplitude moves along a straight line in the direction $ie^{-i\\phi}$; the lab frame adds one turn per period.'
  });

  // Each sentence is true of the displayed run (plan section 7, must-fix 7): the crossing
  // sentence only when the exact crossing time lies within the elapsed interval, the
  // near-approach sentence only when the smallest mean number so far is below 0.01 and was
  // reached after t = 0, i.e. while the amplitude moved toward the origin.
  function note(r) {
    const p = r.params, c = r.closest;
    if (p.rate === 0) {
      if (c.startsAtOrigin) return NOTES.offVacuum;
      return p.frame === 'lab' ? NOTES.offLab : NOTES.offRotating;
    }
    let text = NOTES.on;
    if (c.crossed) {
      text += ` The amplitude passed through the origin at ${formatFixed(c.periodsStar, 2)} periods: ` +
        'at that instant the oscillator was in its ground state, up to a phase.';
    } else if (c.theta > 0 && c.meanNumber < NEAR_APPROACH) {
      text += ' So far the amplitude has come close to the origin without passing through it: ' +
        `smallest mean number ${texAuto(c.meanNumber, 4)} at ${formatFixed(c.periods, 2)} periods.`;
    }
    return text;
  }

  // ---------------------------------------------------------------------------
  // One update
  // ---------------------------------------------------------------------------

  function compute(params = {}) {
    const p = parameters(params);
    const theta = TWO_PI * p.periods;
    const rotating = rotatingAmplitude(p, theta);
    const lab = toLabFrame(rotating, theta);
    const shown = p.frame === 'lab' ? lab : rotating;
    const absAlpha = Math.hypot(rotating[0], rotating[1]);
    const meanNumber = rotating[0] * rotating[0] + rotating[1] * rotating[1];
    const n = nMax(absAlpha);
    const probabilities = poisson(meanNumber, n);
    const closest = closestApproach(p, theta);
    const H = planeHalfWidth();
    const top = PROBABILITY_TOP;
    const stems = new Array(n + 1), tops = new Array(n + 1);
    for (let k = 0; k <= n; k++) { stems[k] = [k, 0, k, probabilities[k]]; tops[k] = [k, probabilities[k]]; }
    const result = {
      params: p, theta, periods: p.periods, push: pushDirection(p.phi),
      rotating, lab, shown, absAlpha, meanNumber,
      nMax: n, probabilities, groundProbability: probabilities[0],
      meanPosition: 2 * lab[0], meanMomentum: 2 * lab[1],
      closest,
      plane: {
        frame: p.frame, halfWidth: H, domain: [-H, H],
        path: pathPoints(p, theta, p.frame),
        disk: circle(shown, DISK_RADIUS),
        vacuum: circle([0, 0], DISK_RADIUS),
        start: [p.re0, p.im0],
        now: shown
      },
      numbers: {
        stems, tops, top,
        // Fixed axes: half a unit beyond 0 and N_AXIS_MAX, and 2 percent of the top below
        // zero, so that the markers at the ends are drawn whole.
        xDomain: [-0.5, N_AXIS_MAX + 0.5], yDomain: [-0.02 * top, top]
      }
    };
    result.readouts = readouts(result);
    result.note = note(result);
    return result;
  }

  return {
    DEFAULTS, RANGES, FRAMES, PATH_SAMPLES, DISK_POINTS, DISK_RADIUS, MIN_N_MAX, PLANE_HALF_WIDTH, N_AXIS_MAX,
    CROSSING_TOLERANCE, AT_ORIGIN, NEAR_APPROACH, NOTES,
    parameters, pushDirection, rotatingAmplitude, toLabFrame, labAmplitude, nMax, poisson,
    closestApproach, planeHalfWidth, pathPoints, circle,
    formatFixed, formatAuto, texAuto, readouts, note, compute
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  const PERIODS_MAX = 3;      // the player runs the time control from 0 to 3 periods
  const PLAYER_MS = 6000;     // one run of the player, no loop, no autoplay
  const LABEL_OFFSET = 0.5;   // data units: the disk's radius, along each axis
  // Roles as in m3 and the module's figures: the rotating frame (interaction picture) is
  // primary and solid, the lab frame secondary and dashed; the vacuum is the reference.
  const FRAME_STYLE = {
    rotating: { role: 'primary', dash: null, name: 'rotating frame', line: 'solid' },
    lab: { role: 'secondary', dash: '7 5', name: 'lab frame', line: 'dashed' }
  };

  StudyLab.register('coherent-phase-space', function mount(root, ctx) {
    const layout = ctx.layout(root);
    const doc = root.ownerDocument || document;
    ctx.controls.fromCard(layout.controls);

    // The player drives the time control; the time control, presets and Defaults move the player.
    let fromPlayer = false, syncing = false, destroyed = false;
    const animation = ctx.animate({
      duration: PLAYER_MS, loop: false,
      onFrame(t01) {
        if (syncing) return;                  // a seek that follows the state changes nothing
        fromPlayer = true;
        try { ctx.state.set('periods', PERIODS_MAX * t01); } finally { fromPlayer = false; }
      }
    });
    ctx.controls.player(layout.controls, animation);
    function seekToState() {
      const periods = ctx.state.get('periods');
      if (!Number.isFinite(periods)) return;
      syncing = true;
      try { animation.seek(Math.max(0, Math.min(1, periods / PERIODS_MAX))); } finally { syncing = false; }
    }

    // One holder per plot, so that a plot whose axes change can be rebuilt alone.
    const planeBox = doc.createElement('div'), numbersBox = doc.createElement('div');
    layout.plots.appendChild(planeBox);
    layout.plots.appendChild(numbersBox);
    let plane = null, numbers = null, planeKey = '', numbersKey = '';

    function planeOptions(frame, H) {
      return {
        title: `Amplitude in the ${FRAME_STYLE[frame].name}`,
        x: { label: 'Re α', domain: [-H, H] },
        y: { label: 'Im α', domain: [-H, H] },
        aspect: 'equal', legend: true
      };
    }
    function numbersOptions(xDomain, yDomain) {
      return {
        title: 'Number distribution now',
        x: { label: 'n', domain: xDomain },
        y: { label: 'probability P(n)', domain: yDomain },
        legend: false
      };
    }
    // Domains are fixed per plot; a new domain (or frame title) rebuilds that plot only.
    function ensurePlots(r) {
      const pKey = r.plane.frame + ':' + r.plane.halfWidth;
      if (!plane || pKey !== planeKey) {
        if (plane) plane.destroy();
        planeBox.replaceChildren();
        plane = ctx.plot(planeBox, planeOptions(r.plane.frame, r.plane.halfWidth));
        if (plane.svg && plane.svg.setAttribute) plane.svg.setAttribute('data-output', 'plane');
        planeKey = pKey;
      }
      const nKey = r.numbers.xDomain.join(',') + ':' + r.numbers.yDomain.join(',');
      if (!numbers || nKey !== numbersKey) {
        if (numbers) numbers.destroy();
        numbersBox.replaceChildren();
        numbers = ctx.plot(numbersBox, numbersOptions(r.numbers.xDomain.slice(), r.numbers.yDomain.slice()));
        if (numbers.svg && numbers.svg.setAttribute) numbers.svg.setAttribute('data-output', 'numbers');
        numbersKey = nKey;
      }
    }

    function drawPlane(r) {
      const style = FRAME_STYLE[r.plane.frame], dash = style.dash ? { dash: style.dash } : {};
      const now = r.plane.now;
      plane.update([
        { id: 'vacuum', label: 'Vacuum: disk of radius ½ at the origin (thin, dotted)', role: 'reference', kind: 'line', width: 1.25,
          dash: '2 3', points: r.plane.vacuum },
        { id: 'path', label: `Amplitude since t = 0, ${style.name} (${style.line})`, role: style.role, kind: 'line', width: 2.5,
          points: r.plane.path, ...dash },
        { id: 'disk', label: 'Spread now: disk of radius ½, one standard deviation', role: style.role, kind: 'line', width: 1.5,
          points: r.plane.disk, ...dash },
        { id: 'start', label: 'Starting amplitude α(0) (dot)', role: 'accent', kind: 'scatter', width: 2.5,
          points: [r.plane.start] }
      ], [
        { type: 'point', x: now[0], y: now[1], role: style.role },
        // The SDK writes a label 5 px right of and 15 px below its anchor; an anchor at the
        // upper right of the disk puts "now" just outside it at every half-width the plane uses.
        { type: 'label', x: now[0] + LABEL_OFFSET, y: now[1] + LABEL_OFFSET, text: 'now', role: style.role }
      ]);
    }

    function drawNumbers(r) {
      numbers.update([
        { id: 'stems', label: 'Probability P(n) of n quanta', role: 'primary', kind: 'arrows', head: 0, width: 2,
          points: r.numbers.stems },
        { id: 'tops', label: 'P(n)', role: 'primary', kind: 'scatter', width: 2, points: r.numbers.tops }
      ]);
    }

    function draw() {
      if (destroyed) return;
      const r = ctx.model.compute(ctx.state.all());
      ensurePlots(r);
      drawPlane(r);
      drawNumbers(r);
      ctx.readouts(layout.readouts, r.readouts);
      ctx.notes(layout.notes, r.note);
    }

    const unsubscribe = ctx.state.onChange(() => {
      if (destroyed) return;
      if (!fromPlayer) seekToState();
      draw();
    });
    seekToState();
    draw();
    return {
      destroy() {
        destroyed = true;
        unsubscribe();
        animation.pause();
        if (plane) plane.destroy();
        if (numbers) numbers.destroy();
        if (planeBox.remove) planeBox.remove();
        if (numbersBox.remove) numbersBox.remove();
      }
    };
  });
})();

}).call(window);
