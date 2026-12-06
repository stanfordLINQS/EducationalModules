/* three-frames: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['three-frames'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // One motion in three frames (m3; plan/m3.md section 15).
  // The module's two-level system: H0 = hbar w0 |phi0><phi0| (|phi0> upper, energy hbar w0;
  // |phi1> lower, energy 0) and the drive V(t) = hbar Omega cos(w_d t)(|phi0><phi1| + |phi1><phi0|),
  // that is Omega(t) = 2 Omega cos(w_d t) (eq-m3-add-detuned-drive), with w_d = w0 + delta.
  // A frame that turns with the upper level, U_T = e^{-i w_T t}|phi0><phi0| + |phi1><phi1|, has
  // coefficients a0 = e^{i w_T t} d0, a1 = d1 and (eq-m3-add-frame-coefficients)
  //   i a0' = (w0 - w_T) a0 + Omega cos(w_d t) e^{i w_T t} a1,   i a1' = Omega cos(w_d t) e^{-i w_T t} a0.
  // The model integrates the frame of the drive, w_T = w_d (eq-m3-add-drive-frame), in the
  // unexpanded form above, with every term kept, by classical fourth-order Runge-Kutta with
  // 2 w_d h <= 0.02. The Schrodinger picture (w_T = 0) and the interaction picture (w_T = w0)
  // follow from the definitions of the coefficients (eq-m3-add-frame-rotation): the vector
  // m = (<sigma_x>, <sigma_y>, <sigma_z>) of a frame (eq-m3-add-bloch-vector) is the
  // frame-of-the-drive vector turned about z by (w_d - w_T) t. The lab's sigma_x seen from a
  // frame (eq-m3-add-lab-axis) is cos(w_T t) sigma_x - sin(w_T t) sigma_y.
  // Units: Omega = 1, so w0 = 1/strength, delta = detuning, w_d = w0 + delta; hbar cancels.
  // The time control counts units of 2 pi/Omega: t = 2 pi * time.
  // Pure functions only: no DOM, no storage, no randomness.

  const TWO_PI = 2 * Math.PI;
  const RANGES = Object.freeze({
    strength: Object.freeze([0.02, 0.25]),
    detuning: Object.freeze([-2, 2]),
    time: Object.freeze([0, 2])
  });
  const DEFAULTS = Object.freeze({ strength: 0.05, detuning: 0.5, time: 0.58 });
  const TIME_MAX = 2;                 // the time control's upper end, in units of 2 pi/Omega
  const SAMPLES_PER_TURN = 40;        // stored states per turn of the drive phase w_d t
  const MIN_SAMPLES_PER_UNIT = 600;   // and at least this many per unit of Omega t/2 pi
  const MAX_PHASE_STEP = 0.02;        // Runge-Kutta step: 2 w_d h <= 0.02 rad
  // Fixed frames: the axes never rescale while the controls move.
  const TIME_AXIS = Object.freeze([0, 2]);
  const POPULATION_AXIS = Object.freeze([-0.02, 1.02]);
  const COMPONENT_AXIS = Object.freeze([-1.05, 1.05]);
  // The course's shared view of the sphere (plan/figures-m6.md): orthographic, azimuth 30 deg,
  // elevation 20 deg; x toward the viewer and to the lower left, y to the right, z up.
  const VIEW_AZIMUTH = Math.PI / 6, VIEW_ELEVATION = Math.PI / 9;
  const SA = Math.sin(VIEW_AZIMUTH), CA = Math.cos(VIEW_AZIMUTH);
  const SE = Math.sin(VIEW_ELEVATION), CE = Math.cos(VIEW_ELEVATION);

  const FRAMES = Object.freeze([
    Object.freeze({ id: 'S', name: 'Schrödinger picture', rate: 'zero' }),
    Object.freeze({ id: 'I', name: 'interaction picture', rate: 'omega0' }),
    Object.freeze({ id: 'D', name: 'frame of the drive', rate: 'omegaD' })
  ]);

  function finite(value, name) {
    const v = typeof value === 'string' && value.trim() !== '' ? Number(value) : value;
    if (typeof v !== 'number' || !Number.isFinite(v)) throw new RangeError(`${name} must be a finite number`);
    return v;
  }
  const clamp = (v, [a, b]) => Math.min(b, Math.max(a, v));

  // Validated settings; values outside a control's range are moved to its nearer end.
  function settings(params = {}) {
    const strength = clamp(finite(params.strength ?? DEFAULTS.strength, 'strength'), RANGES.strength);
    const detuning = clamp(finite(params.detuning ?? DEFAULTS.detuning, 'detuning'), RANGES.detuning);
    const time = clamp(finite(params.time ?? DEFAULTS.time, 'time'), RANGES.time);
    return { strength, detuning, time };
  }

  // The three rates in units of Omega.
  function rates(strength, detuning) {
    const omega0 = 1 / strength, delta = detuning;
    return { omega0, delta, omegaD: omega0 + delta };
  }
  function frameRate(frame, r) {
    return frame.rate === 'zero' ? 0 : frame.rate === 'omega0' ? r.omega0 : r.omegaD;
  }

  // Frame of the drive, Omega = 1, y = [Re b0, Im b0, Re b1, Im b1]:
  //   b0' = i delta b0 - i g b1,  b1' = -i conj(g) b0,  g = cos(w_d t) e^{i w_d t}.
  function driveFrameRate(t, y, delta, wd, out) {
    const c = Math.cos(wd * t), s = Math.sin(wd * t);
    const gr = c * c, gi = c * s;
    const gb1r = gr * y[2] - gi * y[3], gb1i = gr * y[3] + gi * y[2];
    out[0] = -delta * y[1] + gb1i;
    out[1] = delta * y[0] - gb1r;
    const hb0r = gr * y[0] + gi * y[1], hb0i = gr * y[1] - gi * y[0];
    out[2] = hb0i;
    out[3] = -hb0r;
  }

  // Classical fourth-order Runge-Kutta, `count` equal steps of length h from time t, in place.
  function advance(y, t, h, count, delta, wd) {
    const k1 = new Float64Array(4), k2 = new Float64Array(4), k3 = new Float64Array(4), k4 = new Float64Array(4);
    const z = new Float64Array(4);
    for (let n = 0; n < count; n++) {
      const t0 = t + n * h;
      driveFrameRate(t0, y, delta, wd, k1);
      for (let i = 0; i < 4; i++) z[i] = y[i] + 0.5 * h * k1[i];
      driveFrameRate(t0 + 0.5 * h, z, delta, wd, k2);
      for (let i = 0; i < 4; i++) z[i] = y[i] + 0.5 * h * k2[i];
      driveFrameRate(t0 + 0.5 * h, z, delta, wd, k3);
      for (let i = 0; i < 4; i++) z[i] = y[i] + h * k3[i];
      driveFrameRate(t0 + h, z, delta, wd, k4);
      for (let i = 0; i < 4; i++) y[i] += h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
    }
    return y;
  }

  // The expensive, deterministic part: frame-of-the-drive amplitudes at n + 1 equally spaced
  // times from 0 to 2 pi TIME_MAX, starting in the lower level (b0 = 0, b1 = 1). The view caches
  // it per (strength, detuning).
  function trajectory(strength, detuning) {
    const s = settings({ strength, detuning, time: 0 });
    const r = rates(s.strength, s.detuning);
    const perUnit = Math.max(MIN_SAMPLES_PER_UNIT, Math.ceil(SAMPLES_PER_TURN * r.omegaD));
    const n = perUnit * TIME_MAX, dtau = TIME_MAX / n, dt = TWO_PI * dtau;
    const sub = Math.max(1, Math.ceil(2 * r.omegaD * dt / MAX_PHASE_STEP)), h = dt / sub;
    const amps = new Float64Array(4 * (n + 1));
    const y = new Float64Array([0, 0, 1, 0]);
    amps.set(y, 0);
    for (let k = 0; k < n; k++) {
      advance(y, k * dt, h, sub, r.delta, r.omegaD);
      amps.set(y, 4 * (k + 1));
    }
    return { strength: s.strength, detuning: s.detuning, ...r, n, dtau, dt, sub, h, steps: n * sub, amps };
  }

  // Frame-of-the-drive amplitudes at a time between the stored samples (in units of 2 pi/Omega).
  function stateAt(traj, time) {
    const tau = clamp(time, RANGES.time);
    const j = Math.min(traj.n, Math.max(0, Math.floor(tau / traj.dtau + 1e-9)));
    const y = traj.amps.slice(4 * j, 4 * j + 4);
    const rest = TWO_PI * tau - j * traj.dt;
    if (rest > 1e-14) {
      const count = Math.max(1, Math.ceil(2 * traj.omegaD * rest / MAX_PHASE_STEP));
      advance(y, j * traj.dt, rest / count, count, traj.delta, traj.omegaD);
    }
    return { j, y };
  }

  // m = (Tr[rho sigma_x], Tr[rho sigma_y], Tr[rho sigma_z]) from the coefficients of one frame:
  // m_x + i m_y = 2 conj(a0) a1, m_z = |a0|^2 - |a1|^2 (eq-m3-add-bloch-vector).
  function bloch(y, at = 0) {
    const a0r = y[at], a0i = y[at + 1], a1r = y[at + 2], a1i = y[at + 3];
    return [2 * (a0r * a1r + a0i * a1i), 2 * (a0r * a1i - a0i * a1r), a0r * a0r + a0i * a0i - a1r * a1r - a1i * a1i];
  }
  // Turn a vector about z by an angle (counterclockwise seen from +z).
  function turn(m, angle) {
    const c = Math.cos(angle), s = Math.sin(angle);
    return [m[0] * c - m[1] * s, m[0] * s + m[1] * c, m[2]];
  }
  // The vector of a frame turning at w_T, from the frame-of-the-drive vector at time t
  // (eq-m3-add-frame-rotation): (m_x + i m_y)_T = e^{i (w_d - w_T) t} (m_x + i m_y)_D.
  function inFrame(mD, wT, wd, t) {
    return turn(mD, (wd - wT) * t);
  }
  // The direction of the lab's sigma_x seen from a frame turning at w_T (eq-m3-add-lab-axis):
  // U_T^dagger sigma_x U_T = cos(w_T t) sigma_x - sin(w_T t) sigma_y.
  function labAxis(wT, t) {
    return [Math.cos(wT * t), -Math.sin(wT * t), 0];
  }
  const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];

  // The shared orthographic view: screen coordinates (right, up) and depth (> 0 in front).
  function project(p) {
    return [-p[0] * SA + p[1] * CA, -p[0] * SE * CA - p[1] * SE * SA + p[2] * CE];
  }
  function depth(p) {
    return CE * CA * p[0] + CE * SA * p[1] + SE * p[2];
  }

  const fixed = (v, d) => {
    const s = (Math.abs(v) < 0.5 * Math.pow(10, -d) ? 0 : v).toFixed(d);
    return s.startsWith('-') ? '−' + s.slice(1) : s;
  };

  function compute(params, cached) {
    const s = settings(params);
    const traj = cached && cached.strength === s.strength && cached.detuning === s.detuning
      ? cached : trajectory(s.strength, s.detuning);
    const r = { omega0: traj.omega0, delta: traj.delta, omegaD: traj.omegaD };
    const tNow = TWO_PI * s.time;
    const now = stateAt(traj, s.time);
    const last = Math.min(now.j, traj.n);
    const mDNow = bloch(now.y);

    const frames = FRAMES.map(frame => {
      const wT = frameRate(frame, r);
      const path = [];
      for (let k = 0; k <= last; k++) path.push(inFrame(bloch(traj.amps, 4 * k), wT, r.omegaD, k * traj.dt));
      const vector = inFrame(mDNow, wT, r.omegaD, tNow);
      if (TWO_PI * s.time - last * traj.dt > 1e-14) path.push(vector);
      const axis = labAxis(wT, tNow);
      return { id: frame.id, name: frame.name, rate: wT, path, now: vector, axis, labValue: dot(vector, axis) };
    });
    const [S, I, D] = frames;

    // Plots against time in units of 2 pi/Omega.
    const full = [], sofar = [], lab = [], inter = [], drive = [];
    for (let k = 0; k <= traj.n; k++) {
      const tau = k * traj.dtau, mD = bloch(traj.amps, 4 * k);
      full.push([tau, (1 + mD[2]) / 2]);
      if (k > last) continue;
      const t = k * traj.dt;
      sofar.push([tau, (1 + mD[2]) / 2]);
      lab.push([tau, inFrame(mD, 0, r.omegaD, t)[0]]);
      inter.push([tau, inFrame(mD, r.omega0, r.omegaD, t)[0]]);
      drive.push([tau, mD[0]]);
    }
    if (TWO_PI * s.time - last * traj.dt > 1e-14) {
      sofar.push([s.time, (1 + mDNow[2]) / 2]);
      lab.push([s.time, S.now[0]]);
      inter.push([s.time, I.now[0]]);
      drive.push([s.time, D.now[0]]);
    }

    const P0 = (1 + mDNow[2]) / 2;
    const freeTurns = s.time / s.strength, offsetTurns = s.detuning * s.time;
    // Values are printed here (Unicode minus, no "-0.000"); `number` keeps the unrounded value.
    const readouts = [
      { id: 'population', label: 'Upper-level population now, $P_0$', value: fixed(P0, 3), number: P0 },
      { id: 'lab-x', label: 'Lab measurement now, $\\langle\\hat\\sigma_x\\rangle$', value: fixed(S.now[0], 3), number: S.now[0] },
      { id: 'interaction-x', label: 'Interaction-picture state alone, $\\mathrm{Tr}[\\hat\\rho_{\\mathrm I}\\hat\\sigma_x]$', value: fixed(I.now[0], 3), number: I.now[0] },
      { id: 'drive-x', label: 'Frame-of-the-drive state alone, $\\mathrm{Tr}[\\hat\\rho_{\\mathrm D}\\hat\\sigma_x]$', value: fixed(D.now[0], 3), number: D.now[0] },
      { id: 'free-turns', label: 'Turns of the free phase so far, $\\omega_0t/2\\pi$', value: fixed(freeTurns, 2), number: freeTurns },
      { id: 'frame-turns', label: 'Turn of the interaction picture against the drive frame, $\\delta t/2\\pi$', value: fixed(offsetTurns, 2), number: offsetTurns }
    ];
    const resonant = Math.abs(s.detuning) < 1e-12;
    const note = (resonant
      ? 'On resonance the frame of the drive is the interaction picture, so the two right-hand spheres show the same path. '
      : `The interaction-picture vector is the frame-of-the-drive vector turned about the $z$ axis by $\\delta t$, so far ${fixed(offsetTurns, 2)} turns. `)
      + 'The height $m_z$ is the same on all three spheres, so every frame gives the same $P_0=(1+m_z)/2$.';

    return {
      settings: s,
      rates: r,
      frames,
      plots: {
        population: { full, sofar, now: [s.time, P0] },
        components: { lab, interaction: inter, drive }
      },
      readouts,
      note,
      strings: { P0: fixed(P0, 3), lab: fixed(S.now[0], 3), interaction: fixed(I.now[0], 3), drive: fixed(D.now[0], 3),
        freeTurns: fixed(freeTurns, 2), offsetTurns: fixed(offsetTurns, 2) }
    };
  }

  return {
    TWO_PI, RANGES, DEFAULTS, TIME_MAX, MAX_PHASE_STEP, TIME_AXIS, POPULATION_AXIS, COMPONENT_AXIS,
    VIEW_AZIMUTH, VIEW_ELEVATION, FRAMES,
    settings, rates, trajectory, stateAt, bloch, turn, inFrame, labAxis, project, depth, fixed, compute
  };
});

}).call(window);
(function(){
(function () {
  'use strict';

  // One motion in three frames. Three spheres show the vector m of one state in the
  // Schrödinger picture, the interaction picture and the frame of the drive, in the course's
  // shared orthographic view (azimuth 30 deg, elevation 20 deg, as in Module 5's figures).
  // Two plots against time follow: the upper-level population, which every frame shares, and
  // the x components that tell the frames apart. Roles as in m3 and m4: the interaction
  // picture is primary, the Schrödinger picture (lab frame) secondary, the frame of the drive
  // tertiary; the lab's x axis is the accent; the outline and axes are the reference.
  const SVG_NS = 'http://www.w3.org/2000/svg';
  const W = 240, H = 232, CX = 120, CY = 120, R = 84;   // view box units; R is the sphere's radius
  const AXIS_LENGTH = 1.22;
  const PLAYER_MS = 12000;                              // one run of the player, 0 to 2, no loop, no autoplay
  const DASHED = '7 5', DOTTED = '2 3';
  const ROLE = { S: 'secondary', I: 'primary', D: 'tertiary' };
  const TITLE = {
    S: ['Schrödinger picture', 'does not turn: $\\hat U_{\\mathrm T}=\\hat 1$'],
    I: ['Interaction picture', 'turns with $\\hat U_0$, at $\\omega_0$'],
    D: ['Frame of the drive', 'turns at the drive frequency $\\omega_d$']
  };

  const escapeText = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', '\'': '&#39;' }[c]));
  const f1 = v => (Math.round(v * 10) / 10).toString();

  StudyLab.register('three-frames', function mount(root, ctx) {
    const layout = ctx.layout(root);
    const doc = root.ownerDocument || document;
    const model = ctx.model;
    ctx.controls.fromCard(layout.controls);
    const withTex = text => String(text).split(/(\$[^$]+\$)/).map(part =>
      (part.length > 1 && part.startsWith('$') && part.endsWith('$') && typeof ctx.tex === 'function'
        ? ctx.tex(part.slice(1, -1)) : escapeText(part))).join('');

    // The player drives the time control; the time control, presets and Defaults move the player.
    let fromPlayer = false, syncing = false, destroyed = false;
    const animation = ctx.animate({
      duration: PLAYER_MS, loop: false,
      onFrame(t01) {
        if (syncing) return;
        fromPlayer = true;
        try { ctx.state.set('time', model.TIME_MAX * t01); } finally { fromPlayer = false; }
      }
    });
    ctx.controls.player(layout.controls, animation);
    function seekToState() {
      const time = ctx.state.get('time');
      if (!Number.isFinite(time)) return;
      syncing = true;
      try { animation.seek(Math.max(0, Math.min(1, time / model.TIME_MAX))); } finally { syncing = false; }
    }

    // Three spheres side by side when each gets at least 160 px, one above another otherwise.
    const spheres = doc.createElement('div');
    spheres.className = 'three-frames-spheres';
    spheres.style.display = 'grid';
    spheres.style.gridTemplateColumns = 'repeat(auto-fit, minmax(min(160px, 100%), 1fr))';
    spheres.style.gap = '4px 10px';
    spheres.style.margin = '10px 0 4px';
    const svgs = {};
    for (const frame of model.FRAMES) {
      const cell = doc.createElement('figure');
      cell.style.margin = '0';
      cell.style.minWidth = '0';
      cell.style.textAlign = 'center';
      const head = doc.createElement('div');
      head.style.fontSize = '12px';
      head.style.lineHeight = '1.45';
      head.innerHTML = `<strong style="font-weight:600">${escapeText(TITLE[frame.id][0])}</strong><br><span style="color:var(--muted)">${withTex(TITLE[frame.id][1])}</span>`;
      const svg = doc.createElementNS(SVG_NS, 'svg');
      svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
      svg.setAttribute('role', 'img');
      svg.setAttribute('data-output', `sphere-${frame.id}`);
      svg.style.width = '100%';
      svg.style.maxWidth = '300px';
      svg.style.height = 'auto';
      svg.style.display = 'block';
      svg.style.margin = '0 auto';
      svg.style.overflow = 'visible';
      cell.appendChild(head);
      cell.appendChild(svg);
      spheres.appendChild(cell);
      svgs[frame.id] = svg;
    }
    const key = doc.createElement('p');
    key.style.fontSize = '11px';
    key.style.lineHeight = '1.5';
    key.style.color = 'var(--muted)';
    key.style.margin = '2px 8px 6px';
    key.innerHTML = withTex('Each sphere shows the same state as the vector $\\mathbf m=(m_x,m_y,m_z)$ of its frame: the path since $t=0$ (solid on the near side, dashed behind), the vector now (thick arrow) and the start in the lower level $|\\phi_1\\rangle$ (open dot). The accent arrow is the lab\'s $x$ axis seen from that frame; the lab\'s $\\langle\\hat\\sigma_x\\rangle$ is the projection of the vector on it.');
    layout.plots.appendChild(spheres);
    layout.plots.appendChild(key);

    const popBox = doc.createElement('div'), compBox = doc.createElement('div');
    layout.plots.appendChild(popBox);
    layout.plots.appendChild(compBox);
    const population = ctx.plot(popBox, {
      title: 'Upper-level population, the same in every frame',
      x: { label: 'time Ωt/2π', domain: model.TIME_AXIS.slice() },
      y: { label: 'population P₀ of |φ₀⟩', domain: model.POPULATION_AXIS.slice() },
      legend: true
    });
    const components = ctx.plot(compBox, {
      title: 'x components: the lab measurement and each frame’s state',
      x: { label: 'time Ωt/2π', domain: model.TIME_AXIS.slice() },
      y: { label: 'x component', domain: model.COMPONENT_AXIS.slice() },
      legend: true
    });
    for (const [chart, id] of [[population, 'population'], [components, 'components']])
      if (chart.svg && chart.svg.setAttribute) chart.svg.setAttribute('data-output', id);

    // Screen coordinates in the view box: the shared projection, y up.
    const P = p => { const q = model.project(p); return [CX + R * q[0], CY - R * q[1]]; };
    const pathD = pts => pts.map((p, i) => `${i ? 'L' : 'M'}${f1(p[0])} ${f1(p[1])}`).join('');
    // Split a path in space into runs on the near side (depth > 0) and behind.
    function runs(points) {
      const out = [];
      let cur = null;
      for (let k = 1; k < points.length; k++) {
        const a = points[k - 1], b = points[k];
        const front = model.depth([(a[0] + b[0]) / 2, (a[1] + b[1]) / 2, (a[2] + b[2]) / 2]) >= 0;
        if (!cur || cur.front !== front) { cur = { front, pts: [P(a)] }; out.push(cur); }
        cur.pts.push(P(b));
      }
      return out;
    }
    function arrow(p0, p1, color, width, head) {
      const [x0, y0] = P(p0), [x1, y1] = P(p1);
      const L = Math.hypot(x1 - x0, y1 - y0);
      if (L < 1e-6) return '';
      const ux = (x1 - x0) / L, uy = (y1 - y0) / L, hl = Math.min(head, 0.6 * L), hw = 0.45 * hl;
      const bx = x1 - ux * hl, by = y1 - uy * hl;
      return `<path d="M${f1(x0)} ${f1(y0)}L${f1(bx)} ${f1(by)}" stroke="${color}" stroke-width="${width}" fill="none" stroke-linecap="round"/>`
        + `<path d="M${f1(x1)} ${f1(y1)}L${f1(bx - uy * hw)} ${f1(by + ux * hw)}L${f1(bx + uy * hw)} ${f1(by - ux * hw)}Z" fill="${color}" stroke="none"/>`;
    }
    function label(x, y, text, color, anchor = 'middle', size = 14, italic = false) {
      return `<text x="${f1(x)}" y="${f1(y)}" fill="${color}" text-anchor="${anchor}" style="font:${italic ? 'italic ' : ''}${size}px var(--serif, serif)">${escapeText(text)}</text>`;
    }

    // The fixed parts of a sphere: outline, equator (dashed behind), axes and pole labels.
    const equator = Array.from({ length: 121 }, (_, k) => [Math.cos(k * Math.PI / 60), Math.sin(k * Math.PI / 60), 0]);
    function frameParts(id) {
      const ink = 'var(--plot-reference)', muted = 'var(--muted)';
      let back = `<circle cx="${CX}" cy="${CY}" r="${R}" fill="none" stroke="${ink}" stroke-width="1.1"/>`;
      let front = '';
      for (const run of runs(equator)) {
        if (run.front) front += `<path d="${pathD(run.pts)}" fill="none" stroke="${ink}" stroke-width="0.9"/>`;
        else back += `<path d="${pathD(run.pts)}" fill="none" stroke="${muted}" stroke-width="0.9" stroke-dasharray="3 3"/>`;
      }
      for (const [name, e] of [['x', [1, 0, 0]], ['y', [0, 1, 0]], ['z', [0, 0, 1]]]) {
        const [x0, y0] = P([0, 0, 0]), [x1, y1] = P(e);
        back += `<path d="M${f1(x0)} ${f1(y0)}L${f1(x1)} ${f1(y1)}" stroke="${muted}" stroke-width="0.9" stroke-dasharray="3 3" fill="none"/>`;
        front += arrow(e, e.map(v => v * AXIS_LENGTH), muted, 1, 7);
        const [tx, ty] = P(e.map(v => v * AXIS_LENGTH));
        if (name === 'x') continue;                          // drawn per state, beside the lab's x axis
        if (name === 'y') front += label(tx + 4, ty + 5, 'y', muted, 'start', 14, true);
        if (name === 'z') front += label(tx + 8, ty + 4, 'z', muted, 'start', 14, true);
      }
      const [nx, ny] = P([0, 0, 1]), [sx, sy] = P([0, 0, -1]);
      front += label(nx + 30, ny - 4, '|φ₀⟩', 'var(--text)', 'start', 13);
      front += label(sx + 9, sy + 16, '|φ₁⟩', 'var(--text)', 'start', 13);
      const [xx, xy] = P([AXIS_LENGTH, 0, 0]);
      return { back, front, xLabel: label(xx - 4, xy + 14, 'x', muted, 'end', 14, true) };
    }
    const parts = Object.fromEntries(model.FRAMES.map(f => [f.id, frameParts(f.id)]));

    function drawSphere(frame) {
      const color = `var(--plot-${ROLE[frame.id]})`;
      const { back, front, xLabel } = parts[frame.id];
      let behind = '', near = '';
      for (const run of runs(frame.path)) {
        if (run.front) near += `<path d="${pathD(run.pts)}" fill="none" stroke="${color}" stroke-width="1.8" stroke-linejoin="round"/>`;
        else behind += `<path d="${pathD(run.pts)}" fill="none" stroke="${color}" stroke-width="1.1" stroke-dasharray="3 2.5" stroke-opacity="0.6"/>`;
      }
      const accent = 'var(--plot-accent)';
      const axisTip = frame.axis.map(v => v * 1.0);
      const [lx, ly] = P(frame.axis.map(v => v * 1.17));
      const labAxis = arrow([0, 0, 0], axisTip, accent, 1.6, 8)
        + label(lx, ly + 4, 'lab x', accent, lx < CX ? 'end' : 'start', 12);
      const [s0x, s0y] = P([0, 0, -1]);
      const start = `<circle cx="${f1(s0x)}" cy="${f1(s0y)}" r="3.6" fill="var(--panel, none)" stroke="var(--plot-reference)" stroke-width="1.4"/>`;
      const vec = arrow([0, 0, 0], frame.now, color, 2.8, 11);
      const [vx, vy] = P(frame.now);
      const tip = `<circle cx="${f1(vx)}" cy="${f1(vy)}" r="2.6" fill="${color}"/>`;
      const svg = svgs[frame.id];
      // The x label gives way to "lab x" while the lab's axis lies within about 23 degrees of x
      // (always in the Schrödinger picture, where the two axes coincide).
      const nearX = Math.atan2(Math.abs(frame.axis[1]), frame.axis[0]) < 0.4;
      svg.innerHTML = back + behind + start + front + (nearX ? '' : xLabel) + near + labAxis + vec + tip;
      const m = frame.now.map(v => (Math.abs(v) < 0.0005 ? 0 : v).toFixed(3));
      svg.setAttribute('aria-label', `${frame.name}: the vector now is m = (${m.join(', ')}); the lab's x axis seen from this frame points along (${frame.axis.slice(0, 2).map(v => (Math.abs(v) < 0.0005 ? 0 : v).toFixed(3)).join(', ')}, 0).`);
    }

    function drawPlots(r) {
      const p = r.plots.population;
      population.update([
        { id: 'whole-run', label: 'P₀ over the whole run (thin, dotted)', role: 'reference', kind: 'line', width: 1.2, dash: DOTTED, points: p.full },
        { id: 'so-far', label: 'P₀ up to now (solid)', role: 'primary', kind: 'line', width: 2.5, points: p.sofar }
      ], [
        { type: 'vline', x: p.now[0], role: 'accent' },
        { type: 'point', x: p.now[0], y: p.now[1], role: 'primary' }
      ]);
      const c = r.plots.components;
      components.update([
        { id: 'lab', label: 'lab ⟨σx⟩, the same from every frame with its turned axis (solid)', role: 'secondary', kind: 'line', width: 1.4, points: c.lab },
        { id: 'interaction', label: 'interaction-picture state alone, Tr[ρ_I σx] (dashed)', role: 'primary', kind: 'line', width: 2, dash: DASHED, points: c.interaction },
        { id: 'drive', label: 'frame-of-the-drive state alone, Tr[ρ_D σx] (dotted)', role: 'tertiary', kind: 'line', width: 2.4, dash: DOTTED, points: c.drive }
      ], [
        { type: 'vline', x: p.now[0], role: 'accent' }
      ]);
    }

    // One trajectory per (strength, detuning), least recently used first out.
    const cache = new Map();
    function trajectoryFor(s) {
      const k = `${s.strength}|${s.detuning}`;
      if (cache.has(k)) { const t = cache.get(k); cache.delete(k); cache.set(k, t); return t; }
      const t = model.trajectory(s.strength, s.detuning);
      cache.set(k, t);
      if (cache.size > 8) cache.delete(cache.keys().next().value);
      return t;
    }

    function draw() {
      if (destroyed) return;
      const s = model.settings(ctx.state.all());
      const r = model.compute(s, trajectoryFor(s));
      for (const frame of r.frames) drawSphere(frame);
      drawPlots(r);
      ctx.readouts(layout.readouts, r.readouts);
      ctx.notes(layout.notes, r.note);
    }

    // Measured in Chrome: a new (strength, detuning) takes a few milliseconds, a new time about
    // as long again; every change redraws at once.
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
        if (population.destroy) population.destroy();
        if (components.destroy) components.destroy();
        for (const el of [spheres, key, popBox, compBox]) if (el.remove) el.remove();
      }
    };
  });
})();

}).call(window);
