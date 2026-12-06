/* noisy-cold-damping: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else ((root.StudyLabModels = root.StudyLabModels || {})['noisy-cold-damping'] = api);
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // Noisy cold damping (Module 45). A mirror of mass m and natural angular frequency omega_m, with intrinsic energy
  // damping gamma_i and a white thermal force of two-sided density S_F = 2 m gamma_i k_B T_env, is damped by a
  // derivative controller that differentiates the record x + x_n, where x_n is white detector error of two-sided
  // density S_n. Closed loop (panel P3):
  //   chi_eff = 1 / (m [omega_m^2 - Omega^2 - i Omega (gamma_i + Gamma_fb)]),
  //   S_xx^true = |chi_eff|^2 [S_F + m^2 Omega^2 Gamma_fb^2 S_n],
  //   k_B T_x = [gamma_i k_B T_env + m omega_m^2 Gamma_fb^2 S_n / 2] / (gamma_i + Gamma_fb),
  // and the best rate (panel P4) u_* = -gamma_i + sqrt(gamma_i^2 + A/C), k_B T_x* = 2 C u_*, with
  // A = gamma_i k_B T_env and C = m omega_m^2 S_n / 2. The knobs are ordinary frequencies (Hz); every rate is
  // multiplied by 2 pi here. Spectral densities are two-sided; against ordinary frequency f they keep their value,
  // because dOmega/(2 pi) = df. No numerical integration: the temperatures are the closed-form full areas.

  const TWO_PI = 2 * Math.PI;
  const KB = 1.380649e-23;                 // J/K, exact SI
  const H = 6.62607015e-34;                // J s, exact SI
  const HBAR = H / TWO_PI;
  const MASS = 1e-12;                      // kg
  const F_M = 1e5;                         // Hz, mechanical frequency
  const OMEGA_M = TWO_PI * F_M;            // rad/s
  const FM_PER_M = 1e15;                   // imprecision knob in fm/sqrt(Hz)
  const PM2_PER_M2 = 1e24;                 // densities shown in pm^2/Hz
  const PM_PER_M = 1e12;                   // RMS position shown in pm

  const PARAMS = Object.freeze({
    'feedback-rate': Object.freeze({ range: Object.freeze([0, 2000]), step: 1, default: 200 }),
    imprecision: Object.freeze({ range: Object.freeze([0, 300]), step: 5, default: 100 }),
    'bath-temperature': Object.freeze({ range: Object.freeze([10, 300]), step: 1, default: 30 }),
    'intrinsic-rate': Object.freeze({ range: Object.freeze([1, 50]), step: 1, default: 10 })
  });
  const FB_MAX = PARAMS['feedback-rate'].range[1];

  const SPEC_HALF = 10;                    // spectrum window, total linewidths either side of f_m
  const SPEC_N = 801;                      // spectrum samples
  const SWEEP_N = 401;                     // feedback-rate samples, plus the exact current and best points
  const FRAME_REF_HZ = FB_MAX / 10;        // 200 Hz: the temperature frame holds the curves from here on
  const FRAME_PAD = 1.1;                   // frames run to 1.1 times their reference value

  const constants = Object.freeze({
    TWO_PI, KB, H, HBAR, MASS, F_M, OMEGA_M, FM_PER_M, PM2_PER_M2, PM_PER_M,
    FB_MAX, SPEC_HALF, SPEC_N, SWEEP_N, FRAME_REF_HZ, FRAME_PAD
  });

  // Knob values, defaults filled in and clamped to the card ranges (the SDK clamps too)
  function parameters(p) {
    const out = {};
    for (const [id, spec] of Object.entries(PARAMS)) {
      const v = Number(p && p[id] !== undefined ? p[id] : spec.default);
      out[id] = Number.isFinite(v) ? Math.min(spec.range[1], Math.max(spec.range[0], v)) : spec.default;
    }
    return out;
  }

  // SI quantities from knob values: angular rates in rad/s, S_n in m^2/Hz (two-sided), T in K
  function physical(p) {
    const q = parameters(p);
    const gi = TWO_PI * q['intrinsic-rate'];
    const u = TWO_PI * q['feedback-rate'];
    const amp = q.imprecision / FM_PER_M;
    return { m: MASS, wm: OMEGA_M, gi, u, gamma: gi + u, T: q['bath-temperature'], Sn: amp * amp };
  }

  // Thermal, feedback and total position temperatures (K) at feedback rate u (rad/s; default s.u)
  function temperatures(s, u = s.u) {
    const gamma = s.gi + u;
    const thermal = s.gi * s.T / gamma;
    const feedback = s.m * s.wm * s.wm * u * u * s.Sn / (2 * KB * gamma);
    return { thermal, feedback, total: thermal + feedback };
  }

  // Two-sided true-motion density (m^2/Hz) at angular frequency Omega: the thermal and feedback-driven parts
  function density(s, Omega) {
    const w2 = Omega * Omega, d = s.wm * s.wm - w2;
    const chi2 = 1 / (s.m * s.m * (d * d + s.gamma * s.gamma * w2));
    const thermal = chi2 * 2 * s.m * s.gi * KB * s.T;
    const feedback = chi2 * s.m * s.m * w2 * s.u * s.u * s.Sn;
    return { thermal, feedback, total: thermal + feedback };
  }

  // The best nonnegative feedback rate of panel P4, written as (A/C)/(gamma_i + sqrt(gamma_i^2 + A/C)) to avoid
  // cancellation; none when S_n = 0, where T_x falls monotonically with the rate
  function optimum(s) {
    if (!(s.Sn > 0)) return { exists: false, u: null, rateHz: null, minimum: null, inRange: false };
    const A = s.gi * KB * s.T, C = s.m * s.wm * s.wm * s.Sn / 2, q = A / C;
    const u = q / (s.gi + Math.sqrt(s.gi * s.gi + q));
    const rateHz = u / TWO_PI;
    return { exists: true, u, rateHz, minimum: 2 * C * u / KB, inRange: rateHz <= FB_MAX };
  }

  function compute(p) {
    const params = parameters(p);
    const s = physical(params);
    const t = temperatures(s);
    const best = optimum(s);
    const lw = s.gamma / TWO_PI;            // total linewidth (FWHM) in Hz
    const atFm = density(s, s.wm);

    // Spectrum: SPEC_N samples of x = (f - f_m)/(Gamma_tot/2 pi) from -SPEC_HALF to SPEC_HALF
    const x = new Array(SPEC_N), thermal = new Array(SPEC_N), feedback = new Array(SPEC_N), total = new Array(SPEC_N);
    let top = 0;
    for (let j = 0; j < SPEC_N; j++) {
      const xi = -SPEC_HALF + 2 * SPEC_HALF * j / (SPEC_N - 1);
      const dd = density(s, TWO_PI * (F_M + xi * lw));
      x[j] = xi;
      thermal[j] = dd.thermal * PM2_PER_M2;
      feedback[j] = dd.feedback * PM2_PER_M2;
      total[j] = thermal[j] + feedback[j];
      if (total[j] > top) top = total[j];
    }

    // Sweep: SWEEP_N rates from 0 to FB_MAX, with the current rate and an in-range best rate inserted exactly
    const rates = [];
    for (let j = 0; j < SWEEP_N; j++) rates.push(FB_MAX * j / (SWEEP_N - 1));
    rates.push(params['feedback-rate']);
    if (best.exists && best.inRange) rates.push(best.rateHz);
    rates.sort((a, b) => a - b);
    const sweepRate = [], sweepThermal = [], sweepFeedback = [], sweepTotal = [];
    for (const r of rates) {
      if (sweepRate.length && r === sweepRate[sweepRate.length - 1]) continue;
      const tt = temperatures(s, TWO_PI * r);
      sweepRate.push(r); sweepThermal.push(tt.thermal); sweepFeedback.push(tt.feedback); sweepTotal.push(tt.total);
    }
    const sweepTop = FRAME_PAD * Math.max(temperatures(s, TWO_PI * FRAME_REF_HZ).total, temperatures(s, TWO_PI * FB_MAX).total);

    const readouts = {
      'thermal-temperature': t.thermal,
      'feedback-temperature': t.feedback,
      'position-temperature': t.total,
      'rms-position': Math.sqrt(KB * t.total / (s.m * s.wm * s.wm)) * PM_PER_M,
      'resonance-density': atFm.total * PM2_PER_M2,
      'total-linewidth': lw,
      'best-rate': best.exists ? best.rateHz : null,
      'minimum-temperature': best.exists ? best.minimum : null,
      'damping-ratio': s.gamma / s.wm,
      'thermal-ratio': KB * s.T / (HBAR * s.wm)
    };

    return {
      params, physical: s, temperatures: t, best, readouts,
      spectrum: { x, thermal, feedback, total, top: FRAME_PAD * top, marker: atFm.total * PM2_PER_M2 },
      sweep: { rate: sweepRate, thermal: sweepThermal, feedback: sweepFeedback, total: sweepTotal, top: sweepTop },
      current: { rate: params['feedback-rate'], total: t.total, above: t.total > sweepTop },
      shares: { thermal: t.thermal / t.total, feedback: t.feedback / t.total },
      loop: { controllerOn: s.u > 0, detectorError: s.Sn > 0 }
    };
  }

  return { constants, PARAMS, parameters, physical, temperatures, density, optimum, compute };
});

}).call(window);
(function(){
StudyLab.register('noisy-cold-damping', function mount(root, ctx) {
  'use strict';

  // A drawing of the loop being solved, then two SDK plots and ten readouts. The drawing: the mirror (mass on a
  // spring), the bath force F_th, the true-motion tap x, the summing point where the detector adds its error x_n,
  // the controller and the return force F_fb. The bath arrow and the detector-error arrow thicken with their shares
  // of the position temperature T_x; with Gamma_fb = 0 the loop is dashed and muted. The spectrum: the thermal
  // (dashed), feedback-driven (dotted) and total (solid) true-motion density at 801 offsets within ten total
  // linewidths of f_m, with a dot at f_m. The sweep: the same three temperatures at 401 feedback rates and the
  // inserted exact points, the current setting as a dot (an arrow at the top when it lies above the frame) and the
  // best rate as a vertical line when it lies in range. Every legend entry names its line style, so color is never
  // the only cue. Knob events are coalesced into one draw per animation frame.

  const model = ctx.model, C = model.constants;
  const layout = ctx.layout(root);
  ctx.controls.fromCard(layout.controls);
  const doc = root.ownerDocument || document;
  const outputs = (ctx.card && ctx.card.outputs) || [];
  const titleOf = (id, fallback) => (outputs.find(o => o.id === id) || {}).title || fallback;

  // ---- The drawing --------------------------------------------------------------------------------------------
  // 400 by 246 units, shown at most 360 px wide (18 px text). Every text, subscripts included, is 20 units, so that at
  // a 360 px screen (the drawing about 302 px wide, scale 0.755) the smallest text is about 15 px. Top row: the bath box and the
  // detector-error input. Middle row: wall, spring, mirror, the true position x with its tap, the summing point. Below:
  // the record x_obs runs down into the controller, and the actuator force returns along the bottom into the mirror.
  const W = 400, H = 246, FONT = 20, SUBF = 20, SUB_DY = 5;
  const COLORS = Object.freeze({ ink: 'var(--text)', muted: 'var(--muted)', thermal: 'var(--plot-secondary)',
    error: 'var(--plot-tertiary)', motion: 'var(--plot-primary)' });
  const WIDTH = Object.freeze({ base: 1.5, span: 5.5 });   // arrow stroke = base + span * share of T_x
  const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
  // A text in a small markup: *x* italic, _{x} subscript (lowered SUB_DY units, at SUBF; the next run is raised back)
  function rich(s) {
    let out = '', italic = false, sub = false, buf = '', dy = 0;
    const push = () => {
      if (!buf) return;
      const attrs = (dy ? ` dy="${dy}"` : '') + (italic ? ' font-style="italic"' : '') + (sub && SUBF !== FONT ? ` font-size="${SUBF}"` : '');
      out += attrs ? `<tspan${attrs}>${esc(buf)}</tspan>` : esc(buf);
      buf = ''; dy = 0;
    };
    for (let i = 0; i < s.length; i++) {
      const c = s[i];
      if (c === '*') { push(); italic = !italic; }
      else if (c === '_' && s[i + 1] === '{') { push(); sub = true; dy += SUB_DY; i++; }
      else if (c === '}' && sub) { push(); sub = false; dy -= SUB_DY; }
      else buf += c;
    }
    push();
    return out;
  }
  const text = (x, y, body, anchor, color, extra = '') =>
    `<text x="${x}" y="${y}" text-anchor="${anchor}" fill="${color}" style="font:${FONT}px var(--sans)"${extra}>${rich(body)}</text>`;
  const line = (pts, color, width, dashed) =>
    `<path d="M${pts.map(p => p.join(' ')).join('L')}" fill="none" stroke="${color}" stroke-width="${width}" stroke-linecap="round" stroke-linejoin="round"${dashed ? ' stroke-dasharray="5 4"' : ''}/>`;
  // An arrow from (x1,y1) to (x2,y2), head drawn as a filled triangle that ends at (x2,y2)
  function arrow(x1, y1, x2, y2, color, width, dashed) {
    const a = Math.atan2(y2 - y1, x2 - x1), L = 7 + 1.2 * width, hw = 3.5 + 0.8 * width;
    const bx = x2 - L * Math.cos(a), by = y2 - L * Math.sin(a);
    const p1 = [bx + hw * Math.sin(a), by - hw * Math.cos(a)], p2 = [bx - hw * Math.sin(a), by + hw * Math.cos(a)];
    return line([[x1, y1], [bx, by]], color, width, dashed) +
      `<path d="M${x2} ${y2}L${p1[0].toFixed(2)} ${p1[1].toFixed(2)}L${p2[0].toFixed(2)} ${p2[1].toFixed(2)}Z" fill="${color}" stroke="none"/>`;
  }
  const r2 = v => Math.round(v * 100) / 100;
  // Geometry: the mirror's centre (MX, MY), the tap at TAP_X, the summing point at (SX, MY), the controller box
  const MX = 72, MY = 100, TAP_X = 160, SX = 326, SR = 11;
  const BOX = Object.freeze({ x: 256, y: 155, w: 140, h: 66 }), RETURN_Y = 238;
  function drawingMarkup(r) {
    const on = r.loop.controllerOn, err = r.loop.detectorError;
    const wTh = r2(WIDTH.base + WIDTH.span * r.shares.thermal);
    const wFb = r2(WIDTH.base + WIDTH.span * r.shares.feedback);
    const loopColor = on ? COLORS.ink : COLORS.muted;
    const errColor = on && err ? COLORS.error : COLORS.muted;
    let s = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${W} ${H}" width="100%" role="img" ` +
      `aria-label="${esc(titleOf('drawing', 'The loop being solved'))}: a mirror on a spring driven by a thermal bath, with a detector, controller and actuator returning a force" ` +
      `data-output="drawing" data-controller="${on ? 'on' : 'off'}" data-detector-error="${err ? 'on' : 'off'}" ` +
      `data-thermal-width="${wTh}" data-feedback-width="${wFb}" style="display:block;width:100%;max-width:360px;height:auto">`;
    // wall and spring
    s += line([[10, MY - 24], [10, MY + 24]], COLORS.ink, 2);
    for (const y of [MY - 22, MY - 10, MY + 2, MY + 14]) s += line([[10, y], [3, y + 8]], COLORS.ink, 1.2);
    const zig = [[10, MY], [16, MY]];
    for (let k = 0; k < 6; k++) zig.push([19 + 4.5 * k, k % 2 ? MY + 7 : MY - 7]);
    zig.push([MX - 26, MY]);
    s += line(zig, COLORS.ink, 1.6);
    // mirror
    s += `<rect x="${MX - 26}" y="${MY - 22}" width="52" height="44" rx="3" fill="none" stroke="${COLORS.ink}" stroke-width="2"/>` +
      text(MX, MY + 7, '*m*', 'middle', COLORS.ink);
    // bath and its force
    s += `<rect x="8" y="4" width="142" height="38" rx="4" fill="none" stroke="${COLORS.thermal}" stroke-width="1.5"/>` +
      text(79, 27, 'bath at *T*_{env}', 'middle', COLORS.thermal) +
      arrow(MX, 43, MX, MY - 23, COLORS.thermal, wTh) + text(MX + 16, 66, '*F*_{th}', 'start', COLORS.thermal);
    // true motion and its tap
    s += line([[MX + 26, MY], [SX - SR, MY]], COLORS.ink, 2) + text(MX + 60, MY - 8, '*x*', 'middle', COLORS.ink) +
      `<circle cx="${TAP_X}" cy="${MY}" r="4" fill="${COLORS.motion}"/>` + arrow(TAP_X, MY + 4, TAP_X, MY + 50, COLORS.motion, 3) +
      text(TAP_X + 12, MY + 44, 'true motion *x*', 'start', COLORS.motion);
    // detector: summing point, error input, record
    s += `<circle cx="${SX}" cy="${MY}" r="${SR}" fill="none" stroke="${COLORS.ink}" stroke-width="2"/>` +
      line([[SX - 7, MY], [SX + 7, MY]], COLORS.ink, 1.6) + line([[SX, MY - 7], [SX, MY + 7]], COLORS.ink, 1.6) +
      text(394, 30, 'detector error *x*_{n}', 'end', errColor) + arrow(SX, 48, SX, MY - SR - 1, errColor, wFb, !(on && err));
    s += arrow(SX, MY + SR, SX, BOX.y - 1, loopColor, 2, !on) + text(SX + 14, 137, '*x*_{obs}', 'start', loopColor);
    // controller and the return force
    s += `<rect x="${BOX.x}" y="${BOX.y}" width="${BOX.w}" height="${BOX.h}" rx="4" fill="none" stroke="${loopColor}" stroke-width="2"${on ? '' : ' stroke-dasharray="5 4"'}/>` +
      text(SX, BOX.y + 25, on ? 'controller' : 'controller off', 'middle', loopColor) +
      text(SX, BOX.y + 51, '−*m*Γ_{fb} d/d*t*', 'middle', loopColor);
    s += line([[SX, BOX.y + BOX.h], [SX, RETURN_Y], [MX, RETURN_Y], [MX, MY + 38]], loopColor, 2, !on) +
      arrow(MX, MY + 40, MX, MY + 23, loopColor, 2, false) +
      text(165, 225, 'actuator force *F*_{fb}', 'middle', loopColor);
    return s + '</svg>';
  }
  const drawing = doc.createElement('figure');
  drawing.className = 'lab-schematic';
  Object.assign(drawing.style, { margin: '15px 0', overflow: 'hidden' });
  const drawingTitle = doc.createElement('figcaption');
  drawingTitle.className = 'plot-title';
  drawingTitle.textContent = titleOf('drawing', 'The loop being solved');
  const drawingBody = doc.createElement('div');
  drawing.append(drawingTitle, drawingBody);
  layout.plots.appendChild(drawing);
  let drawingShown = null;

  // ---- The plots ----------------------------------------------------------------------------------------------
  const SWEEP_PAD = 40;   // Hz either side, so that the dots at 0 and 2000 Hz are not cut by the frame
  // The spectrum frame: the model's frame (1.1 times the largest sample) rounded up to the next value in ROUND times a
  // power of ten, so that the SDK's vertical ticks land at least three times. When that power is below 10^-2 or above
  // 10^3 the axis counts in it, and its label names it (10⁻⁵ pm²/Hz), so that no tick prints in e-notation and the
  // ticks read against the Density at fₘ readout's mantissa. A change of that power rebuilds the plot in place, since
  // the SDK lays out an axis label once.
  const ROUND = Object.freeze([1, 1.2, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10]);
  const SUP = Object.freeze({ '-': '⁻', 0: '⁰', 1: '¹', 2: '²', 3: '³', 4: '⁴', 5: '⁵', 6: '⁶', 7: '⁷', 8: '⁸', 9: '⁹' });
  const SPECTRUM_Y = 'true-motion density, two-sided';
  function spectrumFrame(top) {
    let e = Math.floor(Math.log10(top));
    let m = ROUND.find(v => v >= top / 10 ** e * (1 - 1e-12));
    if (m === undefined || m === 10) { m = 1; e += 1; }
    const p = e <= -3 || e >= 4 ? e : 0;
    const unit = p ? `10${String(p).split('').map(c => SUP[c]).join('')} pm²/Hz` : 'pm²/Hz';
    return { top: Number((m * 10 ** (e - p)).toPrecision(12)), scale: 10 ** p, power: p, label: `${SPECTRUM_Y} (${unit})` };
  }
  const first = model.compute(ctx.state.all());
  const spectrumOpts = {
    title: titleOf('plot-spectrum', 'True-motion spectrum'),
    x: { label: 'offset from fₘ, in total linewidths', domain: [-C.SPEC_HALF, C.SPEC_HALF] },
    y: { label: spectrumFrame(first.spectrum.top).label, domain: [0, 1] },
    legend: true
  };
  const sweepOpts = {
    title: titleOf('plot-sweep', 'Position temperature against feedback rate'),
    x: { label: 'feedback rate (Hz)', domain: [-SWEEP_PAD, C.FB_MAX + SWEEP_PAD] },
    y: { label: 'temperature (K)', domain: [0, 1] },
    legend: true
  };
  let spectrumPlot = ctx.plot(layout.plots, spectrumOpts);
  const sweepPlot = ctx.plot(layout.plots, sweepOpts);
  function relabelSpectrum(label) {
    if (label === spectrumOpts.y.label) return;
    spectrumOpts.y.label = label;
    const old = spectrumPlot, oldFigure = old.svg && old.svg.parentNode;
    spectrumPlot = ctx.plot(layout.plots, spectrumOpts);
    const figure = spectrumPlot.svg && spectrumPlot.svg.parentNode;
    if (oldFigure && figure && oldFigure.parentNode) oldFigure.parentNode.replaceChild(figure, oldFigure);
    old.destroy();
  }
  const LEGEND = Object.freeze({
    total: 'total (solid)', thermal: 'thermal force (dashed)', feedback: 'detector error through feedback (dotted)',
    marker: 'density at fₘ (dot)', current: 'current setting (dot)', above: 'current setting, above the frame (arrow)',
    best: 'best rate (vertical line)'
  });
  const STYLE = Object.freeze({
    total: { role: 'primary', width: 2.4 },
    thermal: { role: 'secondary', width: 2, dash: '7 4' },
    feedback: { role: 'tertiary', width: 2.2, dash: '2 3' },
    marker: { role: 'accent', width: 3 },
    best: { role: 'reference', width: 1.5 }
  });
  // Legend swatches drawn in each series' own style (solid, dashed or dotted line, dot, vertical line or arrow), so that
  // the key reads in print and without colour; the SDK's swatch is a short solid bar. Skipped when the legend is absent.
  const GLYPH = Object.freeze({ marker: 'dot', current: 'dot', best: 'vline', above: 'arrow' });
  function swatch(s) {
    const color = `var(--plot-${s.role})`, g = GLYPH[s.id] || 'line';
    const body = g === 'dot' ? `<circle cx="11" cy="6" r="4" fill="${color}"/>`
      : g === 'vline' ? `<path d="M11 0V12" stroke="${color}" stroke-width="${s.width}" fill="none"/>`
        : g === 'arrow' ? `<path d="M11 12V1M7 5L11 1L15 5" stroke="${color}" stroke-width="2" fill="none"/>`
          : `<path d="M0 6H22" stroke="${color}" stroke-width="${s.width}" fill="none"${s.dash ? ` stroke-dasharray="${s.dash}"` : ''}/>`;
    return `<svg width="22" height="12" viewBox="0 0 22 12" aria-hidden="true" focusable="false" style="display:block;overflow:visible">${body}</svg>`;
  }
  function styleLegend(chart, list) {
    const figure = chart.svg && chart.svg.parentNode;
    const legend = figure && figure.querySelector ? figure.querySelector('.plot-legend') : null;
    if (!legend) return;
    const items = legend.children;
    for (let j = 0; j < items.length && j < list.length; j++) {
      const mark = items[j].firstElementChild;
      if (!mark || mark.tagName !== 'I') continue;
      Object.assign(mark.style, { background: 'none', width: '22px', height: '12px' });
      mark.innerHTML = swatch(list[j]);
    }
  }
  const zip = (a, b) => { const out = new Array(a.length); for (let j = 0; j < a.length; j++) out[j] = [a[j], b[j]]; return out; };
  const series = (id, points, kind = 'line') => Object.assign({ id, label: LEGEND[id], kind, points }, STYLE[id] || STYLE.marker);

  // ---- Readouts -----------------------------------------------------------------------------------------------
  // Four significant figures from 1e-3 up to 1e4; otherwise a mantissa of four figures times a power of ten, in TeX
  // (toPrecision alone would print 1.155e+4 between 1e4 and 1e5)
  function fmt(v) {
    if (v === 0) return '0';
    const a = Math.abs(v);
    if (a >= 1e-3 && a < 1e4) { const plain = v.toPrecision(4); if (!/e/.test(plain)) return plain; }
    let e = Math.floor(Math.log10(a)), mant = (v / 10 ** e).toPrecision(4);
    if (Math.abs(Number(mant)) >= 10) { e += 1; mant = (v / 10 ** e).toPrecision(4); }
    return `$${mant}\\times10^{${e}}$`;
  }
  const NO_OPTIMUM = 'No finite optimum in this model';
  const ABOVE = 'above range';
  function readoutItems(r) {
    const R = r.readouts, b = r.best;
    const item = (label, value, units) => units ? { label, value, units } : { label, value };
    return [
      item('Position temperature $T_x$', fmt(R['position-temperature']), 'K'),
      item('Thermal temperature $T_{\\rm th}$', fmt(R['thermal-temperature']), 'K'),
      item('Feedback temperature $T_{\\rm fb}$', fmt(R['feedback-temperature']), 'K'),
      item('RMS position $x_{\\rm rms}$', fmt(R['rms-position']), 'pm'),
      item('Density at $f_m$', fmt(R['resonance-density']), 'pm²/Hz'),
      item('Total linewidth $\\Gamma_{\\rm tot}/2\\pi$', fmt(R['total-linewidth']), 'Hz'),
      !b.exists ? item('Best rate $u_*/2\\pi$', NO_OPTIMUM)
        : b.inRange ? item('Best rate $u_*/2\\pi$', fmt(b.rateHz), 'Hz')
          : item('Best rate $u_*/2\\pi$', `${fmt(b.rateHz)} Hz (${ABOVE})`),
      !b.exists ? item('Minimum temperature $T_{x,*}$', 'No finite minimum')
        : b.inRange ? item('Minimum temperature $T_{x,*}$', fmt(b.minimum), 'K')
          : item('Minimum temperature $T_{x,*}$', `${fmt(b.minimum)} K (rate ${ABOVE})`),
      item('Damping ratio $\\Gamma_{\\rm tot}/\\omega_m$', fmt(R['damping-ratio'])),
      item('Thermal ratio $k_BT_{\\rm env}/\\hbar\\omega_m$', fmt(R['thermal-ratio']))
    ];
  }

  // ---- The computed preset ------------------------------------------------------------------------------------
  // "Best gain" keeps the bath, intrinsic rate and imprecision and sets Feedback rate to u_*/2 pi at full precision.
  // Without imprecision, or with u_*/2 pi above the control range, it leaves the rate unchanged and says why; it never
  // moves the knob to an endpoint as if that were the optimum.
  const MESSAGES = Object.freeze({
    none: 'Best gain: without imprecision this model has no finite best rate, so Feedback rate is unchanged.',
    outside: 'Best gain: the best rate for this calibration is above the control range, so Feedback rate is unchanged.'
  });
  const baseApply = ctx.state.applyPreset;
  let presetMessage = null;
  function applyPreset(id) {
    if (id !== 'best') return baseApply(id);
    const b = model.optimum(model.physical(ctx.state.all()));
    if (b.exists && b.inRange) {
      presetMessage = null;
      ctx.state.set('feedback-rate', b.rateHz);
      return;
    }
    presetMessage = b.exists ? MESSAGES.outside : MESSAGES.none;
    draw();
  }
  ctx.state.applyPreset = applyPreset;

  const NOTE = 'The spectrum is a positive-frequency view of a two-sided density, so its area is not the variance; ' +
    'the temperatures are the full areas. One unit of its horizontal axis is the Total linewidth readout.';
  const NOTE_ABOVE = ' The current setting lies above the temperature frame: read Position temperature.';

  function draw() {
    const r = model.compute(ctx.state.all());
    const markup = drawingMarkup(r);
    if (markup !== drawingShown) { drawingBody.innerHTML = markup; drawingShown = markup; }

    const frame = spectrumFrame(r.spectrum.top), k = 1 / frame.scale;
    relabelSpectrum(frame.label);
    spectrumOpts.y.domain = [0, frame.top];
    const scaled = a => frame.power ? a.map(v => v * k) : a;
    const spectrumSeries = [
      series('total', zip(r.spectrum.x, scaled(r.spectrum.total))),
      series('thermal', zip(r.spectrum.x, scaled(r.spectrum.thermal))),
      series('feedback', zip(r.spectrum.x, scaled(r.spectrum.feedback))),
      series('marker', [[0, frame.power ? r.spectrum.marker * k : r.spectrum.marker]], 'scatter')
    ];
    spectrumPlot.update(spectrumSeries);
    styleLegend(spectrumPlot, spectrumSeries);

    const top = r.sweep.top;
    sweepOpts.y.domain = [0, top];
    const sweepSeries = [
      series('total', zip(r.sweep.rate, r.sweep.total)),
      series('thermal', zip(r.sweep.rate, r.sweep.thermal)),
      series('feedback', zip(r.sweep.rate, r.sweep.feedback))
    ];
    if (r.best.exists && r.best.inRange) sweepSeries.push(series('best', [[r.best.rateHz, 0], [r.best.rateHz, top]]));
    if (r.current.above) sweepSeries.push(Object.assign(series('above', [[r.current.rate, 0.78 * top, r.current.rate, 0.98 * top]], 'arrows'), STYLE.marker, { width: 2.4 }));
    else sweepSeries.push(series('current', [[r.current.rate, r.current.total]], 'scatter'));
    sweepPlot.update(sweepSeries);
    styleLegend(sweepPlot, sweepSeries);

    ctx.readouts(layout.readouts, readoutItems(r));
    ctx.notes(layout.notes, NOTE + (r.current.above ? NOTE_ABOVE : ''));
    ctx.warn(layout.notes, presetMessage);
  }

  const raf = typeof requestAnimationFrame === 'function' ? requestAnimationFrame : null;
  const caf = typeof cancelAnimationFrame === 'function' ? cancelAnimationFrame : null;
  let pending = 0;
  function schedule() {
    presetMessage = null;
    if (!raf) { draw(); return; }
    if (pending) return;
    pending = raf(() => { pending = 0; draw(); });
  }
  const unsubscribe = ctx.state.onChange(schedule);
  draw();
  return {
    destroy() {
      unsubscribe();
      if (pending && caf) caf(pending);
      if (ctx.state.applyPreset === applyPreset) ctx.state.applyPreset = baseApply;
      spectrumPlot.destroy(); sweepPlot.destroy(); drawing.remove();
    }
  };
});

}).call(window);
