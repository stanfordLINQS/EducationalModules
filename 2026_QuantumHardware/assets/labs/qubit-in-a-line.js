/* qubit-in-a-line: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['qubit-in-a-line'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';
  const defaults = {view:'steady', geometry:'end', system:'qubit', rate:1, loss:0.1,
    dephasing:0.1, flux:0.05, detuning:0.5, rise:1, photon_detuning:0};
  const ranges = {rate:[0.1,10], loss:[0,1], dephasing:[0,2], flux:[0,20],
    detuning:[-5,5], rise:[0.25,4], photon_detuning:[-5,5]};
  const add = (a,b) => [a[0]+b[0], a[1]+b[1]];
  const scale = (a,b) => [a[0]*b,a[1]*b];
  const mul = (a,b) => [a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]];
  const conj = a => [a[0],-a[1]];
  const norm = a => a[0]*a[0]+a[1]*a[1];
  const div = (a,b) => scale(mul(a,conj(b)),1/norm(b));
  const exp = a => scale([Math.cos(a[1]),Math.sin(a[1])],Math.exp(a[0]));
  const expm1 = a => [Math.expm1(a[0])*Math.cos(a[1])-2*Math.sin(a[1]/2)**2,
    Math.exp(a[0])*Math.sin(a[1])];
  const H = (z,y) => z[0]===0&&z[1]===0 ? [y,0] : div(expm1(scale(z,y)),z);
  const undefinedValue = reason => ({defined:false,reason});
  function parameters(input = {}) {
    if (!input || typeof input!=='object' || Array.isArray(input)) throw new TypeError('Parameters must be an object.');
    const p = {...defaults,...input};
    for (const [k,values] of Object.entries({view:['steady','photon'],geometry:['end','open'],system:['qubit','resonator']}))
      if (!values.includes(p[k])) throw new RangeError('Unknown '+k+'.');
    for (const [k,[lo,hi]] of Object.entries(ranges)) {
      if (typeof p[k]!=='number'||!Number.isFinite(p[k])||p[k]<lo||p[k]>hi) throw new RangeError('Invalid '+k+'.');
      if (Object.is(p[k],-0)) p[k]=0;
    }
    if (p.flux>0&&p.flux<1e-4) throw new RangeError('Drive flux must be zero or at least 0.0001.');
    if (p.drivePhase!==undefined && (typeof p.drivePhase!=='number'||!Number.isFinite(p.drivePhase))) throw new RangeError('Invalid drive phase.');
    for (const k of Object.keys(input)) if (!(k in defaults)&&k!=='drivePhase') throw new RangeError('Unknown parameter '+k+'.');
    return p;
  }
  function steady(input) {
    const p=parameters(input),Gamma=2*Math.PI*p.rate*1e6,one=1+p.loss;
    const pure=p.system==='qubit'&&p.view==='steady'?p.dephasing:0;
    const transverse=one/2+pure,drive=p.geometry==='end'?1:0.5;
    const alpha=scale([Math.cos(p.drivePhase||0),Math.sin(p.drivePhase||0)],Math.sqrt(p.flux));
    const b=scale(alpha,Math.sqrt(drive));
    const s=4*drive*p.flux*transverse/(one*(transverse*transverse+p.detuning*p.detuning));
    const qubit=p.system==='qubit';
    const v=scale(div(b,[transverse,-p.detuning]),-1/(qubit?1+s:1));
    const population=qubit?s/(2*(1+s)):norm(v);
    const variance=qubit?s*(2*pure+2*transverse*s)/(4*transverse*(1+s)**2):0;
    const determinant=qubit?s*(s+2*pure/transverse)/(4*(1+s)**2):undefinedValue('Not applicable to a coherent resonator.');
    return {params:p,Gamma,Gamma1:Gamma*one,gamma2:Gamma*transverse,Gamma_d:Gamma*drive,
      F:Gamma*p.flux,alpha:scale(alpha,Math.sqrt(Gamma)),alphaNormalized:alpha,effectiveDephasing:pure,
      s:qubit?s:undefinedValue('Not applicable to a coherent resonator.'),population,v,variance,determinant,
      rho:qubit?[[[population,0],v],[conj(v),[1-population,0]]]:undefinedValue('Not a two-state density matrix.')};
  }
  function product(a,b) {
    return [0,1].map(i=>[0,1].map(j=>add(mul(a[i][0],b[0][j]),mul(a[i][1],b[1][j]))));
  }
  function matrixMoment(j,rho) {
    const adj=[0,1].map(i=>[0,1].map(k=>conj(j[k][i]))),out=product(product(adj,j),rho);
    return out[0][0][0]+out[1][1][0];
  }
  function portMoments(state, geometry=state.params.geometry) {
    if (!['end','open'].includes(geometry)||geometry!==state.params.geometry) throw new RangeError('Port geometry must match the stationary state.');
    const p=state.params,G=state.Gamma,g=geometry==='end'?1:0.5;
    const calculate=(id,prompt)=>{
      const d=prompt?state.alphaNormalized:[0,0],c=Math.sqrt(g),mean=add(d,scale(state.v,c));
      const dark=p.system==='resonator'&&p.detuning===0&&((geometry==='end'&&p.loss===1)||(geometry==='open'&&id==='t'&&p.loss===0));
      const C=p.flux===0||dark?0:norm(mean),I=C+g*state.variance;
      const a=mul(d,d),b=scale(d,2*c);
      const Q=p.system==='qubit'?norm(add(a,mul(b,state.v)))+norm(b)*state.variance:I*I;
      const j=[[d,[0,0]],[[c,0],d]],j2=product(j,j);
      return {id,prompt,rate:G*g,mean:scale(dark?[0,0]:mean,Math.sqrt(G)),I:I*G,C:C*G,Q:Q*G*G,
        normalized:{I,C,Q},direct:p.system==='qubit'?{I:matrixMoment(j,state.rho),Q:matrixMoment(j2,state.rho)}:null,
        fraction:p.flux===0?undefinedValue('Zero input flux.'):I/p.flux,
        coherentFraction:p.flux===0?undefinedValue('Zero input flux.'):C/p.flux,
        g2:I===0?undefinedValue('Zero output flux.'):Q/(I*I)};
    };
    const r=calculate('r',geometry==='end'),t=geometry==='open'?calculate('t',true):null;
    const loss=p.loss*state.population*G;
    return {r,t,loss,lostFraction:p.flux===0?undefinedValue('Zero input flux.'):loss/state.F,
      balanceError:r.I+(t?t.I:0)+loss-state.F};
  }
  function pulseConstants(input) {
    const p=parameters(input),Gamma=2*Math.PI*p.rate*1e6,Gamma1=Gamma*(1+p.loss);
    const g=(p.geometry==='end'?1:0.5)/(1+p.loss),loss=p.loss/(1+p.loss),w=p.rise;
    const q=[-0.5,p.photon_detuning],den=[(w+1)/2,-p.photon_detuning];
    const A=Math.sqrt(w/-Math.expm1(-16*w)),A0=A*Math.exp(-8*w);
    return {p,Gamma,Gamma1,g,loss,w,q,den,A,A0};
  }
  function amplitude(c,x) {
    if(x<=-16)return [0,0];
    if(x>0)return mul(amplitude(c,0),exp(scale(c.q,x)));
    return scale(div(expm1(scale(c.den,-(x+16))),c.den),Math.sqrt(c.g)*c.A*Math.exp(c.w*x/2));
  }
  function at(c,position) {
    const x=typeof position==='number'?position:position?.value,side=typeof position==='number'?'right':position?.side;
    if(!Number.isFinite(x)||!['left','right'].includes(side))throw new RangeError('Invalid pulse coordinate.');
    const e=amplitude(c,x),on=(x>-16&&x<0)||(x===-16&&side==='right')||(x===0&&side==='left');
    const xi=on?c.A*Math.exp(c.w*x/2):0,emission=scale(e,Math.sqrt(c.g));
    const r=c.p.geometry==='end'?add([xi,0],emission):emission;
    const t=c.p.geometry==='open'?add([xi,0],emission):null;
    return {x,time:x/c.Gamma1,e,population:norm(e),input:xi*xi,r:norm(r),t:t?norm(t):null,loss:c.loss*norm(e)};
  }
  function pulse(input,x) {return at(pulseConstants(input),x);}
  function integrals(c,x) {
    if(!Number.isFinite(x))throw new RangeError('Invalid integration endpoint.');
    const y=Math.max(0,Math.min(16,x+16)),post=Math.max(0,x),c1=scale(div([c.A0,0],c.den),-Math.sqrt(c.g)),c2=scale(c1,-1);
    const rising=(prompt,g)=>{
      const b1=add([prompt*c.A0,0],scale(c1,Math.sqrt(g))),b2=scale(c2,Math.sqrt(g));
      return norm(b1)*H([c.w,0],y)[0]+norm(b2)*H([-1,0],y)[0]+
        2*mul(mul(b1,conj(b2)),H([c.w/2-0.5,-c.q[1]],y))[0];
    };
    const stop=norm(amplitude(c,0)),residual=norm(amplitude(c,x)),after=stop*-Math.expm1(-post);
    const input=y===16?1:c.A0*c.A0*H([c.w,0],y)[0];
    const r=rising(c.p.geometry==='end'?1:0,c.g)+c.g*after;
    const t=c.p.geometry==='open'?rising(1,c.g)+c.g*after:null;
    const loss=rising(0,c.loss)+c.loss*after;
    const late=x>=0?{r:c.g*residual,t:t===null?null:c.g*residual,loss:c.loss*residual}:null;
    for(const value of [input,r,t??0,loss,residual])if(!Number.isFinite(value)||value < -1e-12)throw new RangeError('Invalid probability integral.');
    return {input,r,t,loss,residual,late,balanceError:r+(t??0)+loss+residual-input,
      inputTail:Math.exp(-16*c.w),stopProbability:stop};
  }
  function pulseIntegrals(input,x=16) {return integrals(pulseConstants(input),x);}
  function compute(input) {
    const p=parameters(input);
    if(p.view==='steady') {const state=steady(p);return {params:p,state,ports:portMoments(state,p.geometry)};}
    // Closed-form samples every 0.01 in x=Gamma1*t, with both one-sided values at the jumps x=-16 and x=0.
    const c=pulseConstants(p),curves={input:[],r:[],t:p.geometry==='open'?[]:null,loss:[],population:[]};
    const put=point=>{for(const key of Object.keys(curves))if(curves[key])curves[key].push([point.x,point[key]]);};
    put(at(c,{value:-16,side:'left'}));
    for(let i=0;i<=3200;i++) {
      const x=(i-1600)/100;
      put(at(c,{value:x,side:x===0?'left':'right'}));
      if(x===0)put(at(c,{value:0,side:'right'}));
    }
    // Plot-grid certificate (derivation: plan/lab-m39-report.md, section "Reviewer round 1 (2026-12-03)").
    // amplitudeBound: the largest normalized input amplitude A=sqrt(w/(1-exp(-16w))) over 1/4<=w<=4.
    // curvatureBound: |J''| for every plotted intensity J on each smooth piece; both hold for the continuous curves
    // at any spacing. interpolationBound: the straight-line error between samples, 600*h^2/8 for spacing h.
    // residualBound: exp(-16), the decay factor of the excitation probability from x=0 to x=16.
    return {params:p,Gamma:c.Gamma,Gamma1:c.Gamma1,effectiveDephasing:0,integral:integrals(c,16),curves,
      certificate:{inputWindow:[-16,0],outputWindow:[-16,16],spacing:0.01,maxSamples:3203,
        amplitudeBound:2.001,curvatureBound:600,interpolationBound:600*0.01**2/8,residualBound:Math.exp(-16)}};
  }
  return {steady,portMoments,pulse,pulseIntegrals,compute};
});

}).call(window);
(function(){
(function () {
  'use strict';
  // What the lab draws. Above the plots, the line being solved: the qubit (two levels) or the resonator (an evenly
  // spaced ladder) at the end of the line or beside an open line, with an arrow for the incident wave, for R, for T on
  // the open line and for loss when the loss rate is nonzero. Each arrow is as wide as its share of the input. In the
  // steady view an output arrow is a pale band (the total) around a dark core (the coherent part); in the photon view it
  // is solid (the probability of leaving that way). Steady view: one plot of the fractions against the drive on a
  // logarithmic axis over the slider range, a vertical line at the chosen drive with a marker on every curve, and a dotted
  // line at s = 1. Photon view: the fluxes and the excitation probability against x = Gamma1 t, with x = 0 marked.
  // Curves differ by color, dash and marker shape, so they stay distinct in print and in dark themes. Everything is
  // computed and drawn synchronously, once per animation frame, from closed-form expressions.

  // BEGIN PURE: functions without DOM access; checks.test.mjs and the numbers script run them in isolation.
  const MINUS = '\u2212';
  const SWEEP = Object.freeze({ lo: -4, hi: Math.log10(20), n: 200 });
  const ARROW = 14;                                   // px: arrow width for the whole input
  const STYLES = Object.freeze({
    rTotal: { role: 'primary', dash: '', marker: 'circle', filled: true, width: 2.25, label: 'R total' },
    rCoherent: { role: 'primary', dash: '6 4', marker: 'circle', filled: false, width: 2, label: 'R coherent' },
    tTotal: { role: 'secondary', dash: '', marker: 'square', filled: true, width: 2.25, label: 'T total' },
    tCoherent: { role: 'secondary', dash: '6 4', marker: 'square', filled: false, width: 2, label: 'T coherent' },
    loss: { role: 'warning', dash: '8 3 2 3', marker: 'triangle', filled: true, width: 2, label: 'Loss' },
    population: { role: 'tertiary', dash: '2 3', marker: 'diamond', filled: true, width: 2.25, label: 'p_{e}' },
    input: { role: 'input', dash: '', marker: null, filled: true, width: 3, label: 'Input' },
    r: { role: 'primary', dash: '', marker: 'circle', filled: true, width: 1.75, label: 'R' },
    t: { role: 'secondary', dash: '', marker: 'square', filled: true, width: 1.75, label: 'T' },
    photonLoss: { role: 'warning', dash: '8 3 2 3', marker: 'triangle', filled: true, width: 2, label: 'Loss' },
    excitation: { role: 'tertiary', dash: '', marker: 'diamond', filled: true, width: 2.25, label: '|e|^{2}' }
  });

  function format(v) {
    if (v && typeof v === 'object') return v.reason.startsWith('Not applicable') ? 'Not applicable' : 'undefined';
    if (v === 0 || v === 1) return String(v);
    if (!Number.isFinite(v)) throw new RangeError('A readout is not finite.');
    const text = Math.abs(v) < 1e-3 || Math.abs(v) >= 1e5 ? v.toExponential(3).replace('e+', 'e') : String(Number(v.toPrecision(4)));
    return text.replace(/-/g, MINUS);
  }
  // Drive F/Gamma at which s = 1, from s = 4 Gamma_d F gamma_2 / [Gamma_1 (gamma_2^2 + delta^2)].
  function saturationFlux(p) {
    const one = 1 + p.loss, transverse = one / 2 + p.dephasing, drive = p.geometry === 'end' ? 1 : 0.5;
    return one * (transverse * transverse + p.detuning * p.detuning) / (4 * drive * transverse);
  }
  function sweep(model, p) {
    const out = { u: [], rTotal: [], rCoherent: [], tTotal: [], tCoherent: [], loss: [], population: [] };
    const qubit = p.system === 'qubit', open = p.geometry === 'open';
    for (let i = 0; i <= SWEEP.n; i++) {
      const u = SWEEP.lo + (SWEEP.hi - SWEEP.lo) * i / SWEEP.n;
      const flux = i === 0 ? 1e-4 : i === SWEEP.n ? 20 : 10 ** u;
      const state = model.steady({ ...p, view: 'steady', flux }), ports = model.portMoments(state, p.geometry);
      out.u.push(i === SWEEP.n ? SWEEP.hi : u);
      out.rTotal.push(ports.r.fraction);
      out.rCoherent.push(ports.r.coherentFraction);
      if (open) { out.tTotal.push(ports.t.fraction); out.tCoherent.push(ports.t.coherentFraction); }
      out.loss.push(ports.lostFraction);
      if (qubit) out.population.push(state.population);
    }
    if (!open) out.tTotal = out.tCoherent = null;
    if (!qubit) out.population = null;
    return out;
  }
  function rows(data) {
    const out = [], add = (id, label, value, units = '') => out.push({ id, label, value: format(value), units });
    const p = data.params;
    if (p.view === 'steady') {
      const s = data.state, q = data.ports, qubit = p.system === 'qubit';
      if (qubit) { add('saturation', 'Saturation $s$', s.s); add('population', 'Excited population $p_e$', s.population); }
      else add('population', 'Mean occupation $|\\beta|^2$', s.population, 'quanta');
      for (const id of ['r', 't']) if (q[id]) {
        const N = id.toUpperCase();
        add('fraction-' + id, N + ' total / input', q[id].fraction);
        add('coherent-fraction-' + id, N + ' coherent / input', q[id].coherentFraction);
      }
      add('loss-fraction', 'Loss / input', q.lostFraction);
      for (const id of ['r', 't']) if (q[id]) add('g2-' + id, '$g^{(2)}(0)$ at ' + id.toUpperCase(), q[id].g2);
      add('incident-flux', 'Incident flux $F$', s.F, 'photons/s');
      if (qubit) add('saturation-flux', 'Flux at $s=1$', saturationFlux(p) * s.Gamma, 'photons/s');
    } else {
      const a = data.integral;
      add('peak-at-stop', 'Excitation at $x=0$', a.stopProbability);
      add('output-r-probability', 'Probability out of R', a.r);
      if (a.t !== null) add('output-t-probability', 'Probability out of T', a.t);
      add('loss-probability', 'Probability lost', a.loss);
      add('residual-population', 'Still excited at $x=16$', a.residual);
      add('lifetime', 'Lifetime $1/\\Gamma_1$', 1e6 / data.Gamma1, '\u00b5s');
    }
    return out;
  }
  // Arrow shares: the input is one; steady outputs carry total and coherent fractions, photon outputs probabilities.
  function shares(data) {
    const p = data.params, value = v => typeof v === 'number' ? v : 0;
    if (p.view === 'steady') {
      const q = data.ports, port = x => x ? { total: value(x.fraction), coherent: value(x.coherentFraction) } : null;
      return { input: 1, r: port(q.r), t: port(q.t), loss: value(q.lostFraction) };
    }
    const a = data.integral;
    return { input: 1, r: { total: a.r }, t: a.t === null ? null : { total: a.t }, loss: a.loss };
  }
  // Fixed steps for the flux frame, so that a small change of a control never rescales the plot.
  function fluxFrame(curves) {
    let top = 0;
    for (const key of ['input', 'r', 't', 'loss']) if (curves[key]) for (const point of curves[key]) top = Math.max(top, point[1]);
    return [1.25, 2.5, 5, 10].find(step => step >= 1.05 * top) || 10;
  }

  const esc = s => String(s).replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));
  const color = role => 'var(--plot-' + role + ')';
  const num = v => Number(v.toFixed(2));
  // "x = Γ_{1}t" and "10^{−4}" become runs with lowered and raised small text. SVG applies dy to the first
  // character of a tspan, so the shift back to the baseline rides on the text that follows a script.
  function rich(s) {
    let out = '', back = 0;
    for (const part of String(s).split(/([_^]\{[^}]*\})/)) {
      if (!part) continue;
      const m = part.match(/^([_^])\{([^}]*)\}$/);
      if (m) {
        const shift = m[1] === '_' ? 3 : -5;
        out += '<tspan dy="' + (back + shift) + '" font-size="10">' + esc(m[2]) + '</tspan>';
        back = -shift;
      } else if (back) {
        out += '<tspan dy="' + back + '">' + esc(part) + '</tspan>';
        back = 0;
      } else out += esc(part);
    }
    return out;
  }
  function text(x, y, s, extra = '') {
    return '<text x="' + num(x) + '" y="' + num(y) + '" font-size="12" fill="var(--text)" stroke="none" ' + extra + '>' + rich(s) + '</text>';
  }
  function marker(shape, x, y, size, role, filled) {
    const fill = filled ? color(role) : 'var(--panel)', a = 'fill="' + fill + '" stroke="' + color(role) + '" stroke-width="1.5" stroke-dasharray="none"';
    if (shape === 'circle') return '<circle cx="' + num(x) + '" cy="' + num(y) + '" r="' + size + '" ' + a + '/>';
    if (shape === 'square') return '<rect x="' + num(x - size) + '" y="' + num(y - size) + '" width="' + 2 * size + '" height="' + 2 * size + '" ' + a + '/>';
    const h = size * 1.25;
    if (shape === 'triangle') return '<path d="M' + num(x) + ' ' + num(y - h) + 'L' + num(x + h) + ' ' + num(y + h * 0.8) + 'L' + num(x - h) + ' ' + num(y + h * 0.8) + 'Z" ' + a + '/>';
    return '<path d="M' + num(x) + ' ' + num(y - h) + 'L' + num(x + h) + ' ' + num(y) + 'L' + num(x) + ' ' + num(y + h) + 'L' + num(x - h) + ' ' + num(y) + 'Z" ' + a + '/>';
  }
  function frame(width, opts) {
    const left = 58, right = 16, top = 14, bottom = 53, height = Math.round(Math.max(190, Math.min(260, (width - left - right) * 0.5))) + top + bottom;
    const pw = width - left - right, ph = height - top - bottom, [x0, x1] = opts.x, [y0, y1] = opts.y;
    const X = x => left + pw * (x - x0) / (x1 - x0), Y = y => top + ph - ph * (y - y0) / (y1 - y0);
    let s = '<g class="plot-axis" stroke="var(--line)" fill="none">';
    for (const t of opts.xTicks) s += '<path d="M' + num(X(t.v)) + ' ' + top + 'V' + (top + ph) + '" class="plot-grid" fill="none"/>' + text(X(t.v), top + ph + 25, t.s, 'text-anchor="middle"');
    for (const t of opts.yTicks) s += '<path d="M' + left + ' ' + num(Y(t)) + 'H' + (left + pw) + '" class="plot-grid" fill="none"/>' + text(left - 8, Y(t) + 4, format(t), 'text-anchor="end"');
    s += '<path d="M' + left + ' ' + top + 'V' + (top + ph) + 'H' + (left + pw) + '" stroke="var(--muted)" fill="none"/>';
    s += text(left + pw / 2, height - 6, opts.xLabel, 'text-anchor="middle"');
    s += text(0, 0, opts.yLabel, 'text-anchor="middle" transform="translate(14 ' + num(top + ph / 2) + ') rotate(-90)"') + '</g>';
    return { width, height, left, top, pw, ph, X, Y, svg: s, clip: '<clipPath id="CLIP"><rect x="' + left + '" y="' + (top - 6) + '" width="' + pw + '" height="' + (ph + 12) + '"/></clipPath>' };
  }
  function series(f, id, style, points, every, offset) {
    let d = '';
    points.forEach((p, i) => { d += (i ? 'L' : 'M') + num(f.X(p[0])) + ' ' + num(f.Y(p[1])); });
    let s = '<g class="plot-series" data-series-kind="line" data-series="' + id + '" stroke="' + color(style.role) + '" stroke-width="' + style.width + '"' +
      (style.dash ? ' stroke-dasharray="' + style.dash + '"' : '') + ' fill="none" clip-path="url(#CLIP)"><path d="' + d + '" fill="none"/></g>';
    if (style.marker) {
      s += '<g class="m39-markers" data-series="' + id + '" clip-path="url(#CLIP)">';
      for (let i = offset; i < points.length; i += every) s += marker(style.marker, f.X(points[i][0]), f.Y(points[i][1]), 3, style.role, style.filled);
      s += '</g>';
    }
    return s;
  }
  function steadyPlotSVG(sw, data, width) {
    const p = data.params, ticks = [];
    for (let k = -4; k <= 1; k++) ticks.push({ v: k, s: '10^{' + String(k).replace('-', MINUS) + '}' });
    const f = frame(width, { x: [SWEEP.lo, SWEEP.hi], y: [0, 1.05], xTicks: ticks, yTicks: [0, 0.25, 0.5, 0.75, 1],
      xLabel: 'Drive F/\u0393 (log scale)', yLabel: 'Fraction of input, or p_{e}' });
    let s = f.svg;
    const sat = p.system === 'qubit' ? Math.log10(saturationFlux(p)) : null;
    if (sat !== null && sat >= SWEEP.lo && sat <= SWEEP.hi) s += '<g class="m39-saturation-mark" data-u="' + sat + '"><path d="M' + num(f.X(sat)) + ' ' + f.top + 'V' + (f.top + f.ph) +
      '" stroke="var(--muted)" stroke-width="1.5" stroke-dasharray="1 3" fill="none"/>' + text(f.X(sat) + 4, f.top + 12, 's = 1', 'font-style="italic"') + '</g>';
    const keys = ['rTotal', 'rCoherent', 'tTotal', 'tCoherent', 'loss', 'population'].filter(k => sw[k] && (k !== 'loss' || p.loss > 0)), id = k => k.replace(/[A-Z]/g, c => '-' + c.toLowerCase());
    keys.forEach((k, j) => { s += series(f, id(k), STYLES[k], sw.u.map((u, i) => [u, sw[k][i]]), 25, 5 + 4 * j); });
    const u = Math.log10(p.flux), q = data.ports, now = { rTotal: q.r.fraction, rCoherent: q.r.coherentFraction,
      tTotal: q.t?.fraction, tCoherent: q.t?.coherentFraction, loss: q.lostFraction, population: data.state.population };
    // A zero drive (reachable only outside the slider) has no position on the logarithmic axis and no mark.
    if (p.flux > 0) {
      s += '<g class="m39-drive-mark" data-u="' + u + '"><path d="M' + num(f.X(u)) + ' ' + f.top + 'V' + (f.top + f.ph) + '" stroke="var(--plot-accent)" stroke-width="1.5" fill="none"/>';
      for (const k of keys) s += '<g data-series="' + id(k) + '" data-value="' + now[k] + '">' + marker(STYLES[k].marker, f.X(u), f.Y(now[k]), 5, STYLES[k].role, STYLES[k].filled) + '</g>';
      s += '</g>';
    }
    return { svg: f.clip + s, height: f.height, keys: keys.map(id) };
  }
  function photonPlotSVG(curves, keys, width, kind) {
    const top = kind === 'flux' ? fluxFrame(curves) : 1, step = top / 5, yTicks = [];
    for (let k = 0; k <= 5; k++) yTicks.push(Number((k * step).toPrecision(6)));
    const xTicks = [-16, -8, 0, 8, 16].map(v => ({ v, s: String(v).replace('-', MINUS) }));
    const f = frame(width, { x: [-16, 16], y: [0, top * 1.05], xTicks, yTicks, xLabel: 'x = \u0393_{1}t',
      yLabel: kind === 'flux' ? 'Flux / \u0393_{1}' : '|e|^{2}' });
    let s = f.svg + '<g class="m39-stop-mark"><path d="M' + num(f.X(0)) + ' ' + f.top + 'V' + (f.top + f.ph) + '" stroke="var(--muted)" stroke-width="1.5" stroke-dasharray="1 3" fill="none"/>' +
      text(f.X(0) + 4, f.top + 12, 'input stops') + '</g>';
    keys.forEach((k, j) => { const style = STYLES[k === 'loss' ? 'photonLoss' : k === 'population' ? 'excitation' : k];
      s += series(f, k, style, curves[k], 400, 150 + 60 * j); });
    return { svg: f.clip + s, height: f.height, frame: top };
  }
  function arrow(x0, y0, x1, y1, width, role, opacity, cls) {
    const dx = x1 - x0, dy = y1 - y0, L = Math.hypot(dx, dy), ux = dx / L, uy = dy / L, head = Math.min(L * 0.45, 8 + width * 0.7), half = Math.max(5, width * 0.85);
    const bx = x1 - ux * head, by = y1 - uy * head;
    return '<g class="' + cls + '" data-width="' + width + '"><path d="M' + num(x0) + ' ' + num(y0) + 'L' + num(bx) + ' ' + num(by) + '" stroke="' + color(role) + '" stroke-width="' + num(width) +
      '" stroke-opacity="' + opacity + '" fill="none"/><path d="M' + num(x1) + ' ' + num(y1) + 'L' + num(bx - uy * half) + ' ' + num(by + ux * half) + 'L' + num(bx + uy * half) + ' ' + num(by - ux * half) +
      'Z" fill="' + color(role) + '" fill-opacity="' + opacity + '" stroke="none"/></g>';
  }
  function output(x0, y0, x1, y1, share, role, steady, cls) {
    if (!share || share.total < 0.005) return '<g class="' + cls + '" data-width="0"><path d="M' + num(x0) + ' ' + num(y0) + 'L' + num(x1) + ' ' + num(y1) +
      '" stroke="var(--muted)" stroke-width="1" stroke-dasharray="3 4" fill="none"/></g>';
    if (!steady) return arrow(x0, y0, x1, y1, ARROW * share.total, role, 1, cls);
    const core = ARROW * share.coherent, dx = x1 - x0, dy = y1 - y0, L = Math.hypot(dx, dy), head = Math.min(L * 0.45, 8 + ARROW * share.total * 0.7);
    return arrow(x0, y0, x1, y1, ARROW * share.total, role, 0.35, cls) + (core >= 0.5 ? '<path class="' + cls + '-core" data-width="' + core + '" d="M' + num(x0) + ' ' + num(y0) + 'L' +
      num(x1 - dx / L * head) + ' ' + num(y1 - dy / L * head) + '" stroke="' + color(role) + '" stroke-width="' + num(core) + '" fill="none"/>' : '');
  }
  function system(x, y, resonator) {
    let s = '<g class="m39-system"><circle cx="' + num(x) + '" cy="' + num(y) + '" r="19" fill="var(--panel)" stroke="var(--text)" stroke-width="1.5"/>';
    const levels = resonator ? [-9, -3, 3, 9] : [-6, 6];
    for (const dy of levels) s += '<path d="M' + num(x - 8) + ' ' + num(y - dy) + 'H' + num(x + 8) + '" stroke="var(--text)" stroke-width="1.5" fill="none"/>';
    return s + '</g>';
  }
  function diagramSVG(sh, p, width) {
    const steady = p.view === 'steady', resonator = p.system === 'resonator', name = resonator ? 'resonator' : 'qubit';
    const rail = (x0, x1, y) => '<path d="M' + num(x0) + ' ' + (y - 3) + 'H' + num(x1) + 'M' + num(x0) + ' ' + (y + 3) + 'H' + num(x1) + '" stroke="var(--muted)" stroke-width="1.5" fill="none"/>';
    let s = '', height;
    if (p.geometry === 'end') {
      height = 150; const y = 72, xe = Math.round(width * 0.62), xc = xe + 32;
      s += rail(14, xe, y) + '<path d="M' + xe + ' ' + y + 'H' + (xc - 19) + '" stroke="var(--muted)" stroke-width="1.5" fill="none"/>' + system(xc, y, resonator);
      s += arrow(22, y - 24, xe - 18, y - 24, ARROW * sh.input, 'input', 1, 'm39-arrow-input');
      s += output(xe - 18, y + 24, 22, y + 24, sh.r, 'primary', steady, 'm39-arrow-r');
      if (p.loss > 0) s += output(xc + 14, y + 14, xc + 54, y + 62, { total: sh.loss, coherent: 0 }, 'warning', false, 'm39-arrow-loss') + text(xc + 60, y + 70, '\u2113', 'font-style="italic" font-size="14"');
      s += text(22, y - 40, 'in') + text(22, y + 50, 'R') + text(xc, y - 26, name, 'text-anchor="middle"');
    } else {
      height = 160; const y = 104, xc = Math.round(width / 2), yc = 44;
      s += rail(14, width - 14, y) + '<path d="M' + (xc - 7) + ' ' + (yc + 17) + 'L' + (xc - 14) + ' ' + (y - 3) + 'M' + (xc + 7) + ' ' + (yc + 17) + 'L' + (xc + 14) + ' ' + (y - 3) +
        '" stroke="var(--muted)" stroke-width="1.5" fill="none"/>' + system(xc, yc, resonator);
      s += arrow(22, y - 22, xc - 34, y - 22, ARROW * sh.input, 'input', 1, 'm39-arrow-input');
      s += output(xc - 34, y + 24, 22, y + 24, sh.r, 'primary', steady, 'm39-arrow-r');
      s += output(xc + 34, y - 22, width - 22, y - 22, sh.t, 'secondary', steady, 'm39-arrow-t');
      if (p.loss > 0) s += output(xc + 15, yc - 12, xc + 58, yc - 30, { total: sh.loss, coherent: 0 }, 'warning', false, 'm39-arrow-loss') + text(xc + 64, yc - 26, '\u2113', 'font-style="italic" font-size="14"');
      s += text(22, y - 38, 'in') + text(22, y + 50, 'R') + text(width - 22, y - 38, 'T', 'text-anchor="end"') + text(xc - 26, yc + 4, name, 'text-anchor="end"');
    }
    return { svg: s, height };
  }
  // END PURE

  StudyLab.register('qubit-in-a-line', function mount(root, ctx) {
    const doc = root.ownerDocument, win = doc.defaultView, host = root.closest('[data-kind="lab"]') || root, model = ctx.model;
    const layout = ctx.layout(root), now = () => win.performance.now(), cleanups = [], runs = [], resizes = [];
    let destroyed = false, frameId = null, pendingSince = null, generation = 0, last = null, cache = null;
    const make = (tag, parent, cls, txt) => { const e = doc.createElement(tag); if (cls) e.className = cls; if (txt !== undefined) e.textContent = txt; parent.append(e); return e; };

    const style = make('style', root), H = '#' + host.id;
    style.textContent = H + ' .lab-plots{min-width:0}' +
      H + ' .readout-items{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,118px),1fr));gap:12px 14px}' + H + ' .readout{min-width:0}' +
      H + ' .m39-figure{margin:0 0 14px;overflow-x:auto}' + H + ' .m39-figure svg{display:block;min-width:300px}' +
      H + ' .m39-legend{display:flex;flex-wrap:wrap;gap:6px 14px;font-size:12px;margin-top:4px}' + H + ' .m39-legend>span{display:inline-flex;align-items:center;gap:6px}' +
      H + ' .m39-legend>span>svg{min-width:0;width:34px;height:12px;flex-shrink:0}' +
      H + ' .model-card .katex{font-size:2.05em}' + H + ' .control-label .katex{font-size:1.5em}' +
      H + ' .model-equation .equation-body{min-width:0;width:100%;overflow:visible}' + H + ' .model-equation .equation{display:block;overflow:visible}' +
      H + ' .model-equation .katex{font-size:24.5px}' + H + ' .model-equation .katex-display{text-align:left;margin:0.35em 0}';
    // The card's displays, each broken onto short lines so that it fits a phone screen; the canonical TeX is kept.
    const equations = [
      String.raw`\begin{gathered}s=\frac{4\Gamma_d F\gamma_2}{\Gamma_1(\gamma_2^2+\delta^2)},\\z=-\frac1{1+s},\\p_e=\frac{s}{2(1+s)},\\v=-\frac{\sqrt{\Gamma_d}\alpha}{(\gamma_2-i\delta)(1+s)}.\end{gathered}`,
      String.raw`\begin{gathered}I_j=|d|^2\\{}+2\sqrt{\Gamma_j}\operatorname{Re}(d^*v)\\{}+\Gamma_jp_e,\\C_j=|d+\sqrt{\Gamma_j}v|^2,\\g_j^{(2)}(0)=\\\frac{\begin{gathered}|d|^4\\{}+4|d|^2\sqrt{\Gamma_j}\operatorname{Re}(d^*v)\\{}+4|d|^2\Gamma_jp_e\end{gathered}}{I_j^2}\\(I_j>0).\end{gathered}`,
      String.raw`\begin{gathered}\beta=-\frac{\sqrt{\Gamma_d}\alpha}{\Gamma_1/2-i\delta},\\I_j=C_j\\{}=|d+\sqrt{\Gamma_j}\beta|^2,\\g_j^{(2)}(0)=1\\(I_j>0).\end{gathered}`,
      String.raw`\begin{gathered}\dot e=(i\delta-\Gamma_1/2)e\\{}-\sqrt{\Gamma_d}\xi_{\mathrm{in}},\\\xi_j=u_j\xi_{\mathrm{in}}+\sqrt{\Gamma_j}e,\\\frac{d|e|^2}{dt}=\\|\xi_{\mathrm{in}}|^2-\sum_j|\xi_j|^2\\{}-\ell|e|^2.\end{gathered}`,
      String.raw`\begin{gathered}e(t)=\\-\frac{\sqrt{\Gamma_d}N}{\lambda/2-q}\\\bigl[e^{\lambda t/2}\\{}-e^{q(t+T)}e^{-\lambda T/2}\bigr]\\(-T\le t\le0),\\e(t)=e(0)e^{qt}\\(t>0),\\q=i\delta-\Gamma_1/2.\end{gathered}`
    ];
    for (const [i, body] of [...host.querySelectorAll('.model-equation .equation-body')].entries()) {
      body.innerHTML = ctx.tex(equations[i], { display: true }); body.dataset.canonicalTex = ctx.card.evaluates[i].tex;
    }
    for (const cell of host.querySelectorAll('.model-card table tbody tr > td:last-child')) {
      const walker = doc.createTreeWalker(cell, 4); let node;
      while ((node = walker.nextNode())) if (!node.parentElement.closest('.katex')) node.data = node.data.replace(/-(?=\d)/g, MINUS);
    }
    ctx.controls.fromCard(layout.controls);

    function figure(id, title) {
      const fig = make('figure', layout.plots, 'study-plot m39-figure');
      fig.id = 'm39-' + id;
      make('figcaption', fig, 'plot-title', title);
      const svg = doc.createElementNS('http://www.w3.org/2000/svg', 'svg');
      svg.setAttribute('role', 'img'); svg.setAttribute('aria-label', title); svg.id = 'm39-plot-' + id;
      fig.append(svg);
      const legend = make('div', fig, 'm39-legend');
      return { fig, svg, legend, title, id };
    }
    const panels = { diagram: figure('line-diagram', 'The line being solved'), saturation: figure('saturation', 'Fractions against drive'),
      fluxes: figure('pulse-fluxes', 'Photon fluxes'), population: figure('pulse-population', 'Excitation probability') };
    const widthOf = panel => Math.max(300, Math.round(panel.fig.clientWidth || layout.plots.clientWidth || 600));
    function paint(panel, built, width) {
      panel.svg.setAttribute('viewBox', '0 0 ' + width + ' ' + built.height);
      panel.svg.setAttribute('width', width); panel.svg.setAttribute('height', built.height);
      panel.svg.innerHTML = built.svg.replace(/CLIP/g, panel.svg.id + '-clip');
    }
    function swatch(style) {
      const dash = style.dash ? ' stroke-dasharray="' + style.dash + '"' : '';
      return '<svg viewBox="0 0 34 12" aria-hidden="true"><path d="M1 6H33" stroke="' + color(style.role) + '" stroke-width="' + style.width + '"' + dash + ' fill="none"/>' +
        (style.marker ? marker(style.marker, 17, 6, 3.5, style.role, style.filled) : '') + '</svg>';
    }
    function legend(panel, items) {
      panel.legend.innerHTML = items.map(([style, label]) => '<span>' + (style ? swatch(style) : '') + '<span>' + label + '</span></span>').join('');
    }
    function draw(data) {
      const p = data.params, steady = p.view === 'steady';
      panels.saturation.fig.hidden = !steady; panels.fluxes.fig.hidden = steady; panels.population.fig.hidden = steady;
      const W = widthOf(panels.diagram);
      paint(panels.diagram, diagramSVG(shares(data), p, W), W);
      legend(panels.diagram, steady ? [[null, 'Arrow width: share of the input. Pale band: total; dark core: coherent part.']] :
        [[null, 'Arrow width: probability that the photon leaves that way by ' + ctx.tex('x=16') + '.']]);
      if (steady) {
        const built = steadyPlotSVG(data.sweep, data, W);
        paint(panels.saturation, built, W);
        const names = { 'r-total': 'rTotal', 'r-coherent': 'rCoherent', 't-total': 'tTotal', 't-coherent': 'tCoherent', loss: 'loss', population: 'population' };
        legend(panels.saturation, built.keys.map(k => [STYLES[names[k]], k === 'population' ? ctx.tex('p_e') : STYLES[names[k]].label])
          .concat([[{ role: 'accent', dash: '', width: 1.5 }, 'chosen drive'], ...(p.system === 'qubit' ? [[{ role: 'reference', dash: '1 3', width: 1.5 }, ctx.tex('s=1')]] : [])]));
      } else {
        const keys = ['input', 'r', ...(p.geometry === 'open' ? ['t'] : []), ...(p.loss > 0 ? ['loss'] : [])];
        paint(panels.fluxes, photonPlotSVG(data.curves, keys, W, 'flux'), W);
        legend(panels.fluxes, keys.map(k => [STYLES[k === 'loss' ? 'photonLoss' : k], STYLES[k === 'loss' ? 'photonLoss' : k].label]));
        paint(panels.population, photonPlotSVG(data.curves, ['population'], W, 'population'), W);
        legend(panels.population, [[STYLES.excitation, ctx.tex('|e|^2')]]);
      }
    }
    function compute(p) {
      const data = model.compute(p);
      if (p.view === 'steady') {
        const key = JSON.stringify([p.geometry, p.system, p.loss, p.dephasing, p.detuning]);
        if (!cache || cache.key !== key) cache = { key, sweep: sweep(model, p) };
        data.sweep = cache.sweep;
      }
      return data;
    }
    function render() {
      frameId = null;
      if (destroyed) return;
      const started = pendingSince ?? now(), p = ctx.state.all(), run = { generation: ++generation, params: p, started };
      pendingSince = null;
      try {
        const t0 = now(), data = compute(p), t1 = now();
        draw(data);
        const rowsNow = rows(data);
        ctx.readouts(layout.readouts, rowsNow);
        layout.readouts.querySelectorAll('.readout').forEach((el, i) => { el.id = 'm39-ro-' + rowsNow[i].id; el.dataset.quantity = rowsNow[i].id; });
        ctx.notes(layout.notes, p.view === 'steady' && p.system === 'resonator' ? 'The resonator never saturates: each fraction is the same at every drive, and its output is fully coherent.' :
          p.view === 'photon' && p.system === 'resonator' ? 'With one photon the resonator and the qubit respond identically.' : '');
        ctx.warn(layout.notes, null);
        last = data; run.rows = rowsNow; run.compute = t1 - t0; run.draw = now() - t1; run.total = now() - started; run.complete = true;
        host.dataset.computation = 'complete';
      } catch (error) {
        run.error = error.message; host.dataset.computation = 'failed';
        ctx.readouts(layout.readouts, []); ctx.warn(layout.notes, 'Calculation failed: ' + error.message);
      }
      host.setAttribute('aria-busy', 'false');
      runs.push(run); if (runs.length > 400) runs.shift();
    }
    function schedule() {
      if (destroyed) return;
      if (pendingSince === null) pendingSince = now();
      host.dataset.computation = 'pending'; host.setAttribute('aria-busy', 'true');
      if (frameId === null) frameId = win.requestAnimationFrame(render);
    }
    cleanups.push(ctx.state.onChange(schedule));
    let resizeFrame = null, lastWidth = 0;
    const observer = win.ResizeObserver ? new win.ResizeObserver(() => {
      if (resizeFrame !== null || destroyed) return;
      resizeFrame = win.requestAnimationFrame(() => {
        resizeFrame = null;
        const w = widthOf(panels.diagram);
        if (!last || destroyed || w === lastWidth) return;
        lastWidth = w; const t = now(); draw(last); resizes.push(now() - t);
      });
    }) : null;
    observer?.observe(layout.plots);
    cleanups.push(() => { observer?.disconnect(); if (resizeFrame !== null) win.cancelAnimationFrame(resizeFrame); });
    render();
    lastWidth = widthOf(panels.diagram);
    host.qubitLineDiagnostics = { timings: { runs, resize: resizes }, get result() { return last; }, get generation() { return generation; } };
    return { destroy() {
      destroyed = true; if (frameId !== null) win.cancelAnimationFrame(frameId);
      for (const off of cleanups) off(); delete host.qubitLineDiagnostics;
    } };
  });
})();

}).call(window);
