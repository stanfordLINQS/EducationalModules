/* output-records: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['output-records'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';
  const DEFAULTS = Object.freeze({view:'conditioned', detector:'counter', state:'fock2', bin:0.05,
    eta:0.65, angle:0, incident:9, records:600, seed:380038});
  const STATES = ['vacuum','fock1','fock2','superposition02','mixture02','mixture01'];
  const SUPPORT = [
    'Incoming vacuum: omitted incoming probability is exactly zero.',
    'Initial source: all six preparations have support only at n = 0, 1, 2.',
    'Collision: source plus outgoing-bin excitation is conserved, so neither exceeds two.',
    'Loss and projection: every nonzero conditional outcome remains on the same source support.',
    'Induction: accumulated omitted trace, first number moment and second number moment are exactly zero.'
  ];
  function parameters(input = {}) {
    const p = {...DEFAULTS, ...input};
    if (!['conditioned','prescribed'].includes(p.view) || !['counter','homodyne'].includes(p.detector) || !STATES.includes(p.state)) throw new RangeError('Unknown preparation or measurement.');
    for (const [k,lo,hi,step] of [['bin',.01,.1,.005],['eta',0,1,.05],['angle',-180,180,5],['incident',0,25,1],['records',100,5000,100],['seed',0,4294967295,1]]) {
      const v=Number(p[k]);
      if (!Number.isFinite(v) || v<lo-1e-14 || v>hi+1e-14 || Math.abs((v-lo)/step-Math.round((v-lo)/step))>1e-8) throw new RangeError('Choose an allowed '+k+' value.');
      p[k]=v;
    }
    return p;
  }
  function format(v) {
    if (!Number.isFinite(v)) return 'Unavailable';
    if (v===0) return '0';
    return String(Number(v.toPrecision(4))).replace(/-/g,'−');
  }
  const matrix = () => new Float64Array(18);
  const trace = a => a[0]+a[8]+a[16];
  const occupation = a => a[8]+2*a[16];
  function pure(vector) {
    const a=matrix();
    for(let i=0;i<3;i++)for(let j=0;j<3;j++) {
      const k=2*(3*i+j),u=vector[i],v=vector[j];
      a[k]=u[0]*v[0]+u[1]*v[1];a[k+1]=u[1]*v[0]-u[0]*v[1];
    }
    return a;
  }
  function initialState(name='fock2') {
    const a=matrix();
    if(name==='vacuum')a[0]=1;
    else if(name==='fock1')a[8]=1;
    else if(name==='fock2')a[16]=1;
    else if(name==='superposition02'){a[0]=a[16]=a[4]=a[12]=.5;}
    else if(name==='mixture02'){a[0]=a[16]=.5;}
    else if(name==='mixture01'){a[0]=a[8]=.5;}
    else throw new RangeError('Unknown source state.');
    return a;
  }
  function diagnostics(a) {
    let herm=0,min=Math.min(a[0],a[8],a[16]);
    for(let i=0;i<3;i++)for(let j=0;j<3;j++) {
      const k=2*(3*i+j),l=2*(3*j+i);
      herm=Math.max(herm,Math.abs(a[k]-a[l]),Math.abs(a[k+1]+a[l+1]));
      if(i<j)min=Math.min(min,a[8*i]*a[8*j]-a[k]**2-a[k+1]**2);
    }
    const cross=(a[2]*a[10]-a[3]*a[11])*a[12]-(a[2]*a[11]+a[3]*a[10])*a[13];
    const det=a[0]*a[8]*a[16]+2*cross-a[0]*(a[10]**2+a[11]**2)-a[8]*(a[4]**2+a[5]**2)-a[16]*(a[2]**2+a[3]**2);
    return {trace:Math.abs(trace(a)-1),hermiticity:herm,minor:Math.min(min,det)};
  }
  function requireState(a) {
    const d=diagnostics(a);
    let finite=true;for(let k=0;k<a.length;k++)if(!Number.isFinite(a[k])){finite=false;break;}
    if (!finite||d.trace>=1e-10||d.hermiticity>=1e-12||d.minor< -1e-12) throw new Error('Numerical state check failed; no conditional state was certified.');
    return d;
  }
  function normalize(a) {
    const probability=trace(a);
    if(!(probability>0)||!Number.isFinite(probability))return {probability,state:null};
    const n=a.length,state=new a.constructor(n);for(let k=0;k<n;k++)state[k]=a[k]/probability;return {probability,state};
  }
  function durations(x) {
    const n=Math.floor(2/x+1e-12),out=Array(n).fill(x),rem=2-n*x;
    if(rem>1e-12)out.push(rem);
    return out;
  }
  function operators(x,eta,theta=0) {
    const c=Math.cos(Math.sqrt(x)),s=Math.sin(Math.sqrt(x)),d=Math.sqrt(eta)*s,l=Math.sqrt(1-eta)*s;
    const factorial=[1,1,2],count=[];
    for(let m=0;m<3;m++)for(let ell=0;ell<3-m;ell++) {
      const entries=[];
      for(let n=m+ell;n<3;n++)entries.push([n-m-ell,n,
        Math.sqrt(factorial[n]/(factorial[n-m-ell]*factorial[m]*factorial[ell]))*c**(n-m-ell)*d**m*l**ell,0,m]);
      count.push({m,ell,entries});
    }
    return {x,eta,theta,c,s,d,l,count,cos:Math.cos(theta),sin:Math.sin(theta),cos2:Math.cos(2*theta),sin2:Math.sin(2*theta)};
  }
  function sandwich(a,entries,out) {
    for(const [i,n,ar,ai] of entries)for(const [j,k,br,bi] of entries) {
      const u=2*(3*n+k),v=2*(3*i+j),rr=ar*br+ai*bi,ii=ai*br-ar*bi;
      out[v]+=rr*a[u]-ii*a[u+1];out[v+1]+=rr*a[u+1]+ii*a[u];
    }
  }
  function countNumerator(a,op,m) {
    const out=matrix();for(const k of op.count)if(k.m===m)sandwich(a,k.entries,out);return out;
  }
  // The count entries of each loss number, listed once per operator in the order of op.count; the weights are
  // formed below with the same products as before, into reused buffers, so the arithmetic is unchanged.
  const quadratureBases=new WeakMap(),weightRe=new Float64Array(8),weightIm=new Float64Array(8);
  function quadratureBase(op) {
    let base=quadratureBases.get(op);
    if(!base){base=[0,1,2].map(ell=>{const list=[];for(const k of op.count)if(k.ell===ell)for(const e of k.entries)list.push([e[0],e[1],e[2],k.m]);return list;});quadratureBases.set(op,base);}
    return base;
  }
  function quadraturePolynomialInto(a,op,q,out) {
    const h=[1,2*q,(4*q*q-1)/Math.SQRT2],cs=[0,1,2].map(m=>Math.cos(m*op.theta)),sn=[0,1,2].map(m=>Math.sin(m*op.theta));
    for(const list of quadratureBase(op)) {
      const len=list.length;
      for(let t=0;t<len;t++){const e=list[t],m=e[3];weightRe[t]=e[2]*h[m]*cs[m];weightIm[t]=-e[2]*h[m]*sn[m];}
      for(let s=0;s<len;s++) {
        const i=list[s][0],n=list[s][1],ar=weightRe[s],ai=weightIm[s];
        for(let t=0;t<len;t++) {
          const j=list[t][0],k=list[t][1],br=weightRe[t],bi=weightIm[t];
          const u=2*(3*n+k),v=2*(3*i+j),rr=ar*br+ai*bi,ii=ai*br-ar*bi;
          out[v]+=rr*a[u]-ii*a[u+1];out[v+1]+=rr*a[u+1]+ii*a[u];
        }
      }
    }
    return out;
  }
  const quadraturePolynomial=(a,op,q)=>quadraturePolynomialInto(a,op,q,matrix());
  const quadratureScratch=matrix();
  function quadratureNumerator(a,op,q) {
    const factor=Math.sqrt(2/Math.PI)*Math.exp(-2*q*q);
    return quadraturePolynomial(a,op,q).map(v=>v*factor);
  }
  // A separate closed pure-loss channel retains every complex coherence.
  function lossChannel(a,t) {
    const b=matrix(),r=1-t,h=Math.sqrt(t);
    b[0]=a[0]+r*a[8]+r*r*a[16];b[8]=t*a[8]+2*t*r*a[16];b[16]=t*t*a[16];
    for(const imag of [0,1]) {
      b[2+imag]=h*(a[2+imag]+Math.SQRT2*r*a[10+imag]);
      b[4+imag]=t*a[4+imag];b[10+imag]=t*h*a[10+imag];
    }
    for(let i=0;i<3;i++)for(let j=i+1;j<3;j++) {
      const k=2*(3*i+j),v=2*(3*j+i);b[v]=b[k];b[v+1]=-b[k+1];
    }
    return b;
  }
  function densityCoefficients(a,op) {
    const b=lossChannel(a,op.eta*op.s*op.s);
    const r01=b[2]*op.cos-b[3]*op.sin,r12=b[10]*op.cos-b[11]*op.sin,r02=b[4]*op.cos2-b[5]*op.sin2;
    return [b[0]+b[16]/2-Math.SQRT2*r02,4*r01-2*Math.SQRT2*r12,
      4*b[8]-4*b[16]+4*Math.SQRT2*r02,8*Math.SQRT2*r12,8*b[16]];
  }
  const polynomial=(coeff,q)=>((((coeff[4]*q+coeff[3])*q+coeff[2])*q+coeff[1])*q+coeff[0]);
  const density=(coeff,q)=>Math.sqrt(2/Math.PI)*Math.exp(-2*q*q)*polynomial(coeff,q);
  function rng(seed) {
    let a=seed>>>0,draws=0;
    function uint32() {
      a=(a+0x6D2B79F5)>>>0;let t=a;
      t=Math.imul(t^(t>>>15),t|1);t^=t+Math.imul(t^(t>>>7),t|61);draws++;
      return (t^(t>>>14))>>>0;
    }
    return {uint32,uniform:()=>uint32()/4294967296,open:()=>(uint32()+.5)/4294967296,get draws(){return draws;}};
  }
  const salt=p=>p.view==='conditioned'?(p.detector==='counter'?0:1):(p.detector==='counter'?2:3);
  const recordSeed=(p,index)=>(p.seed^Math.imul(index+1,0x9E3779B9)^salt(p))>>>0;
  const normal=r=>Math.sqrt(-2*Math.log(r.open()))*Math.cos(2*Math.PI*r.open());
  function poissonMass(mu,n) {
    if(n<0||!Number.isInteger(n))return 0;
    let p=Math.exp(-mu);for(let k=1;k<=n;k++)p*=mu/k;return p;
  }
  function poissonSample(mu,r) {
    const u=r.uniform();let term=Math.exp(-mu),cdf=term,k=0;
    while(u>=cdf) {
      k++;term*=mu/k;const next=cdf+term;
      if(next===cdf)throw new Error('Numerical Poisson CDF ambiguity; the draw has no certified interval.');
      cdf=next;
    }
    return k;
  }
  // Reused numerator buffers: countSample is synchronous and returns a fresh normalized state, so the three
  // numerators never escape; the arithmetic is that of countNumerator.
  const countScratch=[matrix(),matrix(),matrix()];
  function countSample(a,op,r) {
    const nums=countScratch;
    for(let m=0;m<3;m++){const out=nums[m];out.fill(0);for(const k of op.count)if(k.m===m)sandwich(a,k.entries,out);}
    const p=[trace(nums[0]),trace(nums[1]),trace(nums[2])],sum=p[0]+p[1]+p[2];
    if(Math.abs(sum-1)>=1e-10||p.some(v=>v<0))throw new Error('Numerical count completeness failed.');
    const u=r.uniform();let cdf=0;
    for(let m=0;m<3;m++){cdf+=p[m];if(u<cdf&&p[m]>0)return {q:m,state:normalize(nums[m]).state,completeness:Math.abs(sum-1)};}
    throw new Error('Numerical count CDF ambiguity; no outcome was assigned.');
  }
  function* quadratureSample(a,op,r) {
    const coeff=densityCoefficients(a,op);let proposals=0;
    while(true) {
      const q=normal(r)/Math.SQRT2,u=r.open(),poly=polynomial(coeff,q);proposals++;
      if(poly< -1e-12||!Number.isFinite(poly))throw new Error('Numerical quadrature density failed.');
      const ratio=Math.SQRT2*Math.exp(-q*q)*poly/7;
      if(ratio>1+1e-12)throw new Error('Numerical rejection envelope failed.');
      if(u<ratio) {
        quadratureScratch.fill(0);const accepted=normalize(quadraturePolynomialInto(a,op,q,quadratureScratch));
        if(!accepted.state)throw new Error('Numerical quadrature normalization failed.');
        return {q,state:accepted.state,proposals};
      }
      if(proposals%16===0)yield {phase:'sampling'};
    }
  }
  function erfc(z) {
    if(z<0)return 2-erfc(-z);
    const x=z*z;if(x===0)return 1;
    if(x<1.5) {
      let term=2,sum=term;
      for(let n=1;n<200;n++){term*=x/(n+.5);sum+=term;if(Math.abs(term)<Math.abs(sum)*2e-16)break;}
      return 1-sum*Math.exp(-x+.5*Math.log(x)-.5*Math.log(Math.PI));
    }
    let b=x+.5,c=1e300,d=1/b,h=d;
    for(let n=1;n<200;n++) {
      const an=-n*(n-.5);b+=2;d=an*d+b;if(Math.abs(d)<1e-300)d=1e-300;
      c=b+an/c;if(Math.abs(c)<1e-300)c=1e-300;d=1/d;const delta=d*c;h*=delta;
      if(Math.abs(delta-1)<3e-16)break;
    }
    return Math.exp(-x+.5*Math.log(x)-.5*Math.log(Math.PI))*h;
  }
  function envelopeTails(R) {
    const e=Math.exp(-2*R*R),I=[Math.sqrt(Math.PI)*erfc(Math.SQRT2*R)/(2*Math.SQRT2),e/4];
    for(let j=2;j<=6;j++)I[j]=R**(j-1)*e/4+(j-1)*I[j-2]/4;
    const c=2*Math.sqrt(2/Math.PI);
    return {probability:c*(1.5*I[0]+8*I[4]),first:c*(1.5*I[1]+8*I[5]),second:c*(1.5*I[2]+8*I[6])};
  }
  function prescribed(p,dt) {
    const theta=p.angle*Math.PI/180,mu=p.eta*p.incident*dt/2;
    return {countMean:mu,countVariance:mu,qMean:Math.sqrt(mu)*Math.cos(theta),qVariance:.25,
      totalMean:p.eta*p.incident,totalVariance:p.eta*p.incident,
      QMean:Math.sqrt(p.eta*p.incident)*Math.cos(theta),QVariance:.25,snr:4*p.eta*p.incident*Math.cos(theta)**2};
  }
  function stats(values) {
    let n=0,mean=0,M2=0;for(const x of values){n++;const d=x-mean;mean+=d/n;M2+=d*(x-mean);}
    const variance=n>1?M2/(n-1):0;return {n,mean,variance,se:n>1?Math.sqrt(variance/n):0};
  }
  function quiet(z,eta,p=.5) {const probability=1-eta*p*(1-z);return {probability,posterior:p*z/probability};}
  function* computeSteps(input={}) {
    const p=parameters(input),steps=durations(p.bin),times=[0],ops=[],cache=new Map(),theta=p.angle*Math.PI/180;
    const initial=initialState(p.state),n0=occupation(initial),reference=[initial],exact=[n0],continuous=[n0];let z=1;
    const result={params:p,steps,times,completed:0,requested:p.records,outcomes:steps.map(()=>[]),preSums:steps.map(matrix),
      mean:Array(steps.length+1).fill(0),M2:Array(steps.length+1).fill(0),totals:[],Qs:[],selected:null,
      reference,exact,continuous,bias:[0],diagnostics:{trace:0,hermiticity:0,minor:0},proposals:0,draws:0,ready:false};
    for(let k=0;k<steps.length;k++) {
      const dt=steps[k],key=dt.toPrecision(14);if(!cache.has(key))cache.set(key,operators(dt,p.eta,theta));const op=cache.get(key);ops.push(op);
      times.push(k===steps.length-1?2:times[k]+dt);z*=op.c*op.c;
      const a=lossChannel(reference[k],op.c*op.c),d=requireState(a);reference.push(a);
      result.diagnostics.trace=Math.max(result.diagnostics.trace,d.trace);
      exact.push(n0*z);continuous.push(n0*Math.exp(-times[k+1]));result.bias.push(exact[k+1]-continuous[k+1]);
    }
    result.totalExact=p.view==='conditioned'?p.eta*n0*(1-z):p.eta*p.incident;
    result.ops=ops;yield {phase:'prepared',result};
    for(let index=0;index<p.records;index++) {
      const r=rng(recordSeed(p,index)),samples=[],pre=[],ns=[n0],path=[initial];let a=initial,total=0,Q=0;
      for(let k=0;k<steps.length;k++) {
        const op=ops[k];let sample;
        if(p.view==='conditioned') {
          pre.push(a);
          if(p.detector==='counter')sample=countSample(a,op,r);
          else sample=yield* quadratureSample(a,op,r);
          a=sample.state;const d=requireState(a);
          result.diagnostics.trace=Math.max(result.diagnostics.trace,sample.completeness||0);
          result.diagnostics.hermiticity=Math.max(result.diagnostics.hermiticity,d.hermiticity);
          result.diagnostics.minor=Math.min(result.diagnostics.minor,d.minor);
          ns.push(occupation(a));if(index===0)path.push(a);
          result.proposals+=sample.proposals||0;
        } else {
          const law=prescribed(p,steps[k]);sample={q:p.detector==='counter'?poissonSample(law.countMean,r):law.qMean+.5*normal(r)};
        }
        samples.push(sample.q);if(p.detector==='counter')total+=sample.q;else Q+=Math.sqrt(steps[k]/2)*sample.q;
        yield {phase:'sampling',completed:result.completed};
      }
      const count=index+1;
      for(let k=0;k<steps.length;k++) {
        result.outcomes[k].push(samples[k]);
        if(p.view==='conditioned')for(let j=0;j<18;j++)result.preSums[k][j]+=pre[k][j];
      }
      if(p.view==='conditioned')for(let k=0;k<ns.length;k++) {
        const delta=ns[k]-result.mean[k];result.mean[k]+=delta/count;result.M2[k]+=delta*(ns[k]-result.mean[k]);
      }
      result.totals.push(total);result.Qs.push(Q);result.draws+=r.draws;result.completed=count;
      if(index===0)result.selected={samples,path,total,Q};
      yield {phase:'record',result};
    }
    result.totalStats=stats(result.totals);result.QStats=stats(result.Qs);
    result.se=result.M2.map(v=>Math.sqrt(v/(p.records*(p.records-1))));result.ready=true;return result;
  }
  function exhaust(iterator) {let r;do{r=iterator.next();}while(!r.done);return r.value;}
  const compute=p=>exhaust(computeSteps(p));
  function histogram(r,index) {
    const k=Math.max(0,Math.min(r.steps.length-1,index)),values=r.outcomes[k],n=values.length;
    if(!n)return {k,n,bars:[],reference:[],tail:null};
    const p=r.params,dt=r.steps[k],meanPre=r.preSums[k].map(v=>v/n),op=r.ops[k];
    if(p.detector==='counter') {
      let hi=p.view==='conditioned'?2:0;for(const q of values)hi=Math.max(hi,q);
      const counts=Array(hi+1).fill(0);for(const q of values)counts[q]++;
      const law=prescribed(p,dt),reference=counts.map((_,m)=>[m,p.view==='conditioned'?trace(countNumerator(meanPre,op,m)):poissonMass(law.countMean,m)]);
      const mass=reference.reduce((s,v)=>s+v[1],0);
      return {k,n,dt,meanPre,width:1,bars:counts.map((v,m)=>[m,v/n]),reference,tail:p.view==='conditioned'?0:Math.max(0,1-mass),domain:[-.5,hi+.5]};
    }
    const law=prescribed(p,dt);let R=p.view==='conditioned'?2:Math.abs(law.qMean)+2;
    for(const q of values)R=Math.max(R,Math.abs(q)*1.01);
    const width=2*R/32,counts=Array(32).fill(0);
    for(const q of values)counts[Math.min(31,Math.floor((q+R)/width))]++;
    const coeff=p.view==='conditioned'?densityCoefficients(meanPre,op):null;
    const reference=Array.from({length:161},(_,j)=>{const q=-R+2*R*j/160;
      return [q,coeff?density(coeff,q):Math.sqrt(2/Math.PI)*Math.exp(-2*(q-law.qMean)**2)];});
    return {k,n,dt,meanPre,width,bars:counts.map((v,j)=>[-R+(j+.5)*width,v/(n*width)]),reference,domain:[-R,R],
      tail:p.view==='conditioned'?Math.min(1,7*erfc(R)):(erfc(Math.SQRT2*(R-law.qMean))+erfc(Math.SQRT2*(R+law.qMean)))/2};
  }
  function visible(id,p) {
    if(['record','histogram','progress'].includes(id))return true;
    if(id==='total-count')return p.detector==='counter';
    if(['q-mean','q-variance','snr'].includes(id))return p.view==='prescribed'&&p.detector==='homodyne';
    return p.view==='conditioned';
  }
  return {DEFAULTS,STATES,SUPPORT,parameters,format,matrix,pure,initialState,trace,occupation,diagnostics,requireState,normalize,
    durations,operators,countNumerator,quadraturePolynomial,quadratureNumerator,lossChannel,densityCoefficients,polynomial,density,
    rng,recordSeed,normal,poissonMass,poissonSample,countSample,quadratureSample,erfc,envelopeTails,prescribed,stats,quiet,
    computeSteps,compute,exhaust,histogram,visible};
});

}).call(window);
(function(){
(function () {
  'use strict';
  StudyLab.register('output-records', function mount(root,ctx) {
    const m=ctx.model,doc=root.ownerDocument,host=root.closest('[data-kind="lab"]')||root;
    host.classList.add('output-records-lab');
    const make=(tag,parent,text='')=>{const el=doc.createElement(tag);el.textContent=text;parent.appendChild(el);return el;};
    const style=make('style',root);
    style.textContent=`
      .output-records-lab .presets{grid-column:1/-1;display:flex;flex-wrap:wrap;gap:8px}
      .output-records-lab .lab-plots{padding:0;min-width:0;display:block}
      .output-records-lab .study-plot{margin:12px 0;padding:0;min-width:0}
      .output-records-lab .record-panel{min-width:0;margin-bottom:20px}
      .output-records-lab .record-panel[hidden]{display:none}
      .output-records-lab .plot-legend{display:flex;flex-wrap:wrap;gap:10px;font-size:12px;padding:8px 0}
      .output-records-lab .legend-item{display:inline-flex;gap:6px;align-items:center}
      .output-records-lab .readout-items{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:14px}
      .output-records-lab .readout strong{font-size:18px;overflow-wrap:anywhere}
      .output-records-lab .readout>span,.output-records-lab .control-label{font-size:13px}
      .output-records-lab .record-status,.output-records-lab .record-key{font-size:13px;overflow-wrap:anywhere}
      .output-records-lab .model-details dl{display:block}
      .output-records-lab .model-details dt{margin-top:12px}
      .output-records-lab .model-card .equation,.output-records-lab .model-card .equation-body{display:block;min-width:0;width:100%;overflow-x:auto}
      .output-records-lab .equation-row{font-size:18px;line-height:2.4;margin:8px 0}
      .output-records-lab .equation-row .katex{font-size:1em;white-space:nowrap;display:inline-block}
      .output-records-lab .budget-row{margin:8px 0;font-size:13px;overflow-wrap:anywhere}
      .output-records-lab .lab-player{display:flex;flex-wrap:wrap;gap:12px;align-items:center}
      .output-records-lab input:focus-visible,.output-records-lab select:focus-visible,.output-records-lab button:focus-visible{outline:2px solid var(--focus);outline-offset:3px}
      @media print{
        .output-records-lab .record-panel,.output-records-lab .readout{break-inside:avoid;page-break-inside:avoid}
        .output-records-lab .record-panel{max-width:600px}
        .output-records-lab .study-plot>svg[data-output]{width:600px;max-width:100%}
        .output-records-lab .record-panel figcaption{break-after:avoid;page-break-after:avoid}
        .output-records-lab .scroll-cue{display:none}
      }
      @media(max-width:639px){
        .output-records-lab .readout-items{grid-template-columns:minmax(0,1fr)}
        .output-records-lab .model-card .table-wrap{overflow:visible}
        .output-records-lab .model-card table,.output-records-lab .model-card tbody,.output-records-lab .model-card tr,.output-records-lab .model-card td{display:block;width:auto}
        .output-records-lab .model-card thead{display:none}
        .output-records-lab .model-card tr{border-bottom:1px solid var(--line);margin-bottom:14px}
      }
    `;
    const bodies=host.querySelectorAll('.model-equations .equation-body');
    bodies.forEach((body,i)=>{
      const eq=ctx.card.evaluates[i];if(!eq)return;
      const rows=eq.tex.replace(/^\\begin\{aligned\}\s*|\s*\\end\{aligned\}$/g,'').split(/\\\\/);
      body.innerHTML=rows.map(row=>'<div class="equation-row">'+ctx.tex(row.replace(/&/g,''))+'</div>').join('');
      body.tabIndex=0;body.setAttribute('aria-label','Equation; scroll horizontally if needed');
      make('p',body.parentElement,'Scroll the equation horizontally to see the complete relation.').className='record-key scroll-cue';
    });
    const layout=ctx.layout(root);ctx.controls.fromCard(layout.controls);
    const status=make('p',layout.plots);status.className='record-status';status.id=ctx.id+'-progress';
    status.setAttribute('role','status');status.setAttribute('aria-live','polite');
    const snapshot=make('p',layout.plots);snapshot.className='record-key';snapshot.id=ctx.id+'-parameters';
    const cursorText=make('p',layout.plots);cursorText.className='record-key';cursorText.id=ctx.id+'-selected-bin';
    const playerBox=make('div',layout.plots);
    const chartSpecs=[
      ['record','One seeded record','Time τ = κt','Detected outcome'],
      ['histogram','Selected-bin ensemble','Detected outcome','Probability mass or density'],
      ['occupation-path','Conditional source occupation','Time τ = κt','Occupation (dimensionless)'],
      ['coherence01','Vacuum and one-photon coherence','Time τ = κt','ρ01 (dimensionless)'],
      ['coherence02','Vacuum and two-photon coherence','Time τ = κt','ρ02 (dimensionless)'],
      ['occupation-ensemble','Ensemble source occupation','Time τ = κt','Occupation (dimensionless)'],
      ['collision-bias','Collision minus continuum','Time τ = κt','Occupation difference (dimensionless)']
    ];
    let generation=0,certified=-1,destroyed=false,last=null,current=0,timer=null,iterator=null,eventStart=null,normalizing=false,printing=false;
    // Zero-delay task queue: chained setTimeout(0) is clamped to 4 ms or more, which doubled the update time.
    const channel=typeof MessageChannel==='function'?new MessageChannel():null,queued=[];
    if(channel)channel.port1.onmessage=()=>{const fn=queued.shift();if(fn)fn();};
    const soon=fn=>{if(!channel)return setTimeout(fn,0);queued.push(fn);channel.port2.postMessage(0);return null;};
    const now=()=>performance.now(),cleanups=[],charts={},timings={runs:[],callbacks:[],state:[]};
    const environment=()=>({visibility:doc.visibilityState||'unknown',focused:doc.hasFocus?.()??null,active:doc.activeElement?.tagName||null});
    function measured(kind,fn) {
      const start=now(),before=environment(),token=generation;
      try{return fn();}finally{timings.callbacks.push({kind,ms:now()-start,generation:token,before,after:environment()});}
    }
    function currentResult(){return !destroyed&&last&&certified===generation&&last.ready;}
    const line=(id,label,points,role='primary',dash='')=>({id,label,points,role,dash,width:2,kind:'line'});
    function newChart([id,title,x,y]) {
      const section=make('section',layout.plots);section.className='record-panel';section.id=ctx.id+'-'+id;
      const options={title,x:{label:x,domain:'auto'},y:{label:y,domain:'auto'},legend:true};
      const sdk=ctx.plot(section,options);sdk.destroy();
      const svg=sdk.svg,figure=svg.parentElement,legend=figure.querySelector('.plot-legend');
      svg.dataset.output=id;
      const cue=make('p',section,'Scroll horizontally to see all plot labels.');cue.className='record-key scroll-cue';
      const note=make('p',section);note.className='record-key';
      let series=[],owner=-1,size;
      function render() {
        if(destroyed||owner!==generation||!currentResult()||section.hidden)return;
        const printMedia=printing||(typeof matchMedia==='function'&&matchMedia('print').matches);
        const width=printMedia?600:figure.getBoundingClientRect().width||300;
        size=StudyLab.plotLayout(width,options);svg.setAttribute('viewBox','0 0 '+size.width+' '+size.height);
        let html=StudyLab.plotSVG(series,options,[],ctx.id+'-'+id,size);
        html=html.replace(/(<text[^>]*>)([^<]*)(<\/text>)/g,(all,a,b,c)=>a+b.replace(/-/g,'−')+c);
        html=html.replace(/ρ(0[12]) \(dimensionless\)/g,(_,indices)=>'<tspan font-size="16">ρ</tspan><tspan class="coherence-index" font-size="12" baseline-shift="-3">'+indices+'</tspan><tspan font-size="12"> (dimensionless)</tspan>');
        html=html.replace(/(<g class="plot-series"[^>]*data-series="standard-error"[^>]*>)([\s\S]*?)(<\/g>)/g,(all,a,b,c)=>
          a.replace('data-series-kind="line"','data-series-kind="area"')+b.replace(/d="([^"]*)" fill="none"/,'d="$1Z" fill="var(--plot-bound)" fill-opacity="0.18"')+c);
        svg.innerHTML=html;legend.replaceChildren();
        for(const s of series.filter(s=>s.label)) {
          const item=make('span',legend);item.className='legend-item';
          const ns='http://www.w3.org/2000/svg',key=doc.createElementNS(ns,'svg');
          key.setAttribute('viewBox','0 0 36 12');key.setAttribute('aria-hidden','true');
          Object.assign(key.style,{width:'36px',height:'12px',minWidth:'36px'});
          const path=doc.createElementNS(ns,'path');path.setAttribute('d','M0 6H36');path.setAttribute('fill','none');
          if(s.kind==='area'||s.id==='standard-error'){
            path.setAttribute('d','M1 2H35V10H1Z');path.setAttribute('fill','var(--plot-'+s.role+')');path.setAttribute('fill-opacity','0.18');
          }
          path.setAttribute('stroke','var(--plot-'+s.role+')');path.setAttribute('stroke-width',String(s.width));
          if(s.dash)path.setAttribute('stroke-dasharray',s.dash);if(s.kind!=='scatter')key.appendChild(path);
          if(s.kind==='scatter') {
            const circle=doc.createElementNS(ns,'circle');circle.setAttribute('cx','18');circle.setAttribute('cy','6');circle.setAttribute('r',String(s.width+1));
            circle.setAttribute('fill','var(--plot-'+s.role+')');circle.setAttribute('stroke','var(--plot-'+s.role+')');
            circle.setAttribute('stroke-width',String(s.width));if(s.dash)circle.setAttribute('stroke-dasharray',s.dash);key.appendChild(circle);
          }
          item.appendChild(key);make('span',item,s.label);
        }
        cue.hidden=width>=300;figure.tabIndex=width<300?0:-1;
      }
      let queued=false;
      const resize=()=>{if(queued||destroyed)return;queued=true;const token=generation;
        requestAnimationFrame(()=>{queued=false;if(token===generation)measured('resize',render);});};
      const observer=new ResizeObserver(resize);observer.observe(figure);
      cleanups.push(()=>observer.disconnect());
      return {section,svg,options,note,get series(){return series;},render,
        update(next,token){if(token!==generation)return;series=next;owner=token;render();},
        clear(){owner=-1;series=[];svg.innerHTML='';legend.replaceChildren();note.textContent='';}};
    }
    // The apparatus and the source state, first among the plots. Conditioned emission: the source mode a meets a fresh
    // vacuum bin in the collision U; the departing bin crosses the loss splitter (eta to the detector, 1 - eta lost)
    // into the chosen detector, a photon counter or a quadrature detector fed by a local oscillator at the angle theta.
    // Beside them, the source populations of |0>, |1>, |2> after the cursor bin: filled bars for the conditional state
    // given the record so far (the selected path) and dashed outlines for the unread channel at the same time (the
    // reference). Prescribed field: the incoming vacuum or tone and the detector, no bars. The detector marks the
    // cursor bin's outcome without a numeral: one accent dot per counted photon, or the quadrature's place on a meter
    // (full deflection at |q| = clip, an open marker beyond). Drawing units: apparatus AW by AH and bars BW by BH,
    // scaled together by at most max to the measured width; side by side when the scale reaches side, else stacked.
    const KET=['|0⟩','|1⟩','|2⟩'],POP=[0,8,16];
    const STATE=Object.freeze({AW:330,AH:150,BW:210,BH:150,GAP:24,max:1.2,side:0.9,top:26,base:116,bar:19,groups:[50,110,170],meter:35,clip:2});
    const r2=v=>Math.round(v*100)/100,unit=v=>Math.min(1,Math.max(0,v));
    function svgText(x,y,text,{anchor='middle',fill='var(--text)',size=14,serif=false,italic=false}={}) {
      return '<text x="'+r2(x)+'" y="'+r2(y)+'" text-anchor="'+anchor+'" font-size="'+size+'" fill="'+fill+'" stroke="none" style="font-family:var(--'+(serif?'serif':'sans')+')"'+(italic?' font-style="italic"':'')+'>'+text+'</text>';
    }
    function arrow(x1,y1,x2,y2,color) {
      const a=Math.atan2(y2-y1,x2-x1),bx=x2-7*Math.cos(a),by=y2-7*Math.sin(a),px=-3.5*Math.sin(a),py=3.5*Math.cos(a);
      return '<path d="M'+r2(x1)+' '+r2(y1)+'L'+r2(bx)+' '+r2(by)+'" stroke="'+color+'" stroke-width="1.5" fill="none"/>'+
        '<path d="M'+r2(x2)+' '+r2(y2)+'L'+r2(bx+px)+' '+r2(by+py)+'L'+r2(bx-px)+' '+r2(by-py)+'Z" fill="'+color+'" stroke="none"/>';
    }
    const box=(x,y,w,h,{rx=3,stroke='var(--text)',width=1.5,dash=''}={})=>'<rect x="'+x+'" y="'+y+'" width="'+w+'" height="'+h+'" rx="'+rx+'" fill="none" stroke="'+stroke+'" stroke-width="'+width+'"'+(dash?' stroke-dasharray="'+dash+'"':'')+'/>';
    const eta='<tspan font-style="italic">η</tspan>';
    function apparatusMarkup(d) {
      const T='var(--text)',M='var(--muted)',A='var(--plot-accent)',S=STATE,counter=d.detector==='counter';
      let s='';
      if(d.view==='conditioned') {
        s+='<g data-part="source">'+box(6,54,70,36,{rx:8})+svgText(41,77,'source <tspan font-style="italic" style="font-family:var(--serif)">a</tspan>')+'</g>'+
          '<path d="M76 72H94" stroke="'+T+'" stroke-width="1.5" fill="none"/>'+
          '<g data-part="collision">'+box(94,58,28,28)+svgText(108,78,'U',{serif:true,italic:true,size:16})+'</g>'+
          '<g data-part="vacuum-bin">'+box(93,4,30,22,{rx:2,width:1.25,dash:'3 2'})+svgText(108,20,KET[0],{serif:true})+arrow(108,26,108,58,T)+
          svgText(129,19,'fresh vacuum bin',{anchor:'start',fill:M,size:13})+'</g>'+
          '<path d="M122 72H176" stroke="'+T+'" stroke-width="1.5" fill="none"/>';
      } else if(d.tone) {
        let path='M10 72';for(let x=12;x<=150;x+=2)path+='L'+x+' '+r2(72-9*Math.sin((x-10)*Math.PI/20));
        s+='<g data-field="tone"><path d="'+path+'" stroke="var(--plot-primary)" stroke-width="2" fill="none"/>'+svgText(80,46,'incoming tone',{fill:M,size:13})+'</g>'+
          '<path d="M150 72H176" stroke="'+T+'" stroke-width="1.5" fill="none"/>';
      } else {
        s+='<g data-field="vacuum">';
        for(const x of [8,47,86])s+=box(x,61,28,22,{rx:2,width:1.25,dash:'3 2'})+svgText(x+14,77,KET[0],{serif:true});
        s+=svgText(61,46,'incoming vacuum',{fill:M,size:13})+'</g><path d="M36 72H47M75 72H86M114 72H176" stroke="'+T+'" stroke-width="1.5" fill="none"/>';
      }
      s+='<g data-part="splitter"><path d="M166 62L186 82" stroke="'+T+'" stroke-width="2.5" stroke-linecap="round" fill="none"/>'+arrow(176,72,226,72,T)+
        svgText(201,64,eta,{serif:true,size:16})+arrow(176,72,176,118,T)+svgText(184,102,'1 − '+eta,{anchor:'start',serif:true,size:15})+
        svgText(184,118,'lost',{anchor:'start',fill:M,size:13})+'</g>';
      const m=counter?d.outcome:0,click=m>0;
      s+='<g data-detector="'+d.detector+'" data-click="'+click+'">'+box(226,50,98,44,{rx:6,stroke:click?A:T,width:click?2.5:1.5})+svgText(275,68,counter?'counter':'quadrature');
      if(counter) {
        const gap=m>1?Math.min(13,80/(m-1)):0;
        for(let i=0;i<m;i++)s+='<circle class="state-click" cx="'+r2(275+(i-(m-1)/2)*gap)+'" cy="82" r="4.5" fill="'+A+'" stroke="none"/>';
      } else {
        const q=d.outcome,clipped=Math.abs(q)>S.clip,x=275+Math.max(-1,Math.min(1,q/S.clip))*S.meter;
        s+='<path d="M'+(275-S.meter)+' 82H'+(275+S.meter)+'M275 78V86" stroke="'+M+'" stroke-width="1.25" fill="none"/>'+
          '<circle class="state-q" cx="'+r2(x)+'" cy="82" r="4.5" fill="'+(clipped?'none':A)+'" stroke="'+A+'" stroke-width="1.5" data-clipped="'+clipped+'"/>';
      }
      s+='</g>';
      if(!counter)s+='<g data-part="local-oscillator">'+arrow(275,117,275,94,T)+'<circle cx="275" cy="128" r="11" fill="none" stroke="'+T+'" stroke-width="1.25"/>'+
        '<path d="M275 128H286" stroke="'+M+'" stroke-width="1" stroke-dasharray="2 2" fill="none"/>'+
        '<path d="M275 128L'+r2(275+11*Math.cos(d.theta))+' '+r2(128-11*Math.sin(d.theta))+'" stroke="'+A+'" stroke-width="2" stroke-linecap="round" fill="none"/>'+
        svgText(293,125,'LO',{anchor:'start',size:13})+svgText(293,143,'θ',{anchor:'start',serif:true,italic:true,size:15})+'</g>';
      return s;
    }
    function barsMarkup(d) {
      const S=STATE,full=S.base-S.top;
      let s=svgText(20,14,'population',{anchor:'start',fill:'var(--muted)',size:13})+
        '<path d="M20 '+S.top+'H200" stroke="var(--muted)" stroke-width="1" stroke-dasharray="2 3" fill="none" data-guide="top"/>'+
        '<path d="M20 '+S.base+'H200" stroke="var(--text)" stroke-width="1.25" fill="none" data-guide="base"/>';
      S.groups.forEach((cx,n)=>{
        const hc=r2(full*unit(d.conditional[n])),hu=r2(full*unit(d.unread[n]));
        s+='<rect class="state-bar" data-set="conditional" data-n="'+n+'" x="'+(cx-21)+'" y="'+r2(S.base-hc)+'" width="'+S.bar+'" height="'+hc+'" fill="var(--plot-primary)" fill-opacity="0.85" stroke="var(--plot-primary)" stroke-width="1.5"/>'+
          '<rect class="state-bar" data-set="unread" data-n="'+n+'" x="'+(cx+2)+'" y="'+r2(S.base-hu)+'" width="'+S.bar+'" height="'+hu+'" fill="none" stroke="var(--plot-reference)" stroke-width="2" stroke-dasharray="5 3"/>'+
          svgText(cx,140,KET[n],{serif:true,size:16});
      });
      return s;
    }
    function stateMarkup(width,d) {
      const S=STATE,W=Math.max(300,Math.round(width)),cond=d.view==='conditioned',both=S.AW+S.GAP+S.BW;
      const place=(x,y,k,inner,name)=>'<g class="'+name+'" transform="translate('+r2(x)+' '+r2(y)+') scale('+Math.round(k*1e4)/1e4+')">'+inner+'</g>';
      let k,body,height,arrangement;
      if(cond&&W/both>=S.side) {
        k=Math.min(S.max,W/both);const ox=(W-both*k)/2;arrangement='side';
        body=place(ox,4*k,k,apparatusMarkup(d),'state-apparatus')+place(ox+(S.AW+S.GAP)*k,4*k,k,barsMarkup(d),'state-bars');height=(Math.max(S.AH,S.BH)+4)*k;
      } else {
        k=Math.min(S.max,W/S.AW);arrangement=cond?'stacked':'apparatus';
        body=place((W-S.AW*k)/2,4*k,k,apparatusMarkup(d),'state-apparatus');height=(S.AH+4)*k;
        if(cond){body+=place((W-S.BW*k)/2,height+8,k,barsMarkup(d),'state-bars');height+=8+(S.BH+4)*k;}
      }
      return {width:W,height:Math.ceil(height),body,arrangement,scale:k};
    }
    function stateLegend(d) {
      const key=inner=>'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 36 12" aria-hidden="true" style="width:36px;height:12px;min-width:36px">'+inner+'</svg>';
      const item=(inner,text)=>'<span class="legend-item">'+key(inner)+'<span>'+text+'</span></span>',items=[];
      if(d.view==='conditioned')items.push(
        item('<rect x="10" y="1" width="16" height="10" fill="var(--plot-primary)" fill-opacity="0.85" stroke="var(--plot-primary)" stroke-width="1.5"/>','Given the record so far'),
        item('<rect x="10" y="1" width="16" height="10" fill="none" stroke="var(--plot-reference)" stroke-width="2" stroke-dasharray="5 3"/>','Unread channel, same time'));
      items.push(item('<circle cx="18" cy="6" r="4.5" fill="var(--plot-accent)"/>',d.detector==='counter'?'A photon counted in the cursor bin':'The cursor bin’s quadrature on the meter'));
      return items.join('');
    }
    function stateData() {
      const r=last,p=r.params,k=current,cond=p.view==='conditioned',pick=a=>POP.map(i=>a[i]);
      return {view:p.view,detector:p.detector,theta:p.angle*Math.PI/180,tone:p.incident>0,outcome:r.selected.samples[k],
        conditional:cond?pick(r.selected.path[k+1]):null,unread:cond?pick(r.reference[k+1]):null};
    }
    function newStatePanel() {
      const section=make('section',layout.plots);section.className='record-panel state-panel';section.id=ctx.id+'-state';
      const sdk=ctx.plot(section,{title:'Apparatus and source state'});sdk.destroy();
      const svg=sdk.svg,figure=svg.parentElement,legend=figure.querySelector('.plot-legend');
      svg.dataset.output='state';svg.innerHTML='';
      const note=make('p',section);note.className='record-key';
      let data=null,owner=-1,drawn=null;
      function render() {
        if(destroyed||owner!==generation||!data||section.hidden)return;
        const start=now(),printMedia=printing||(typeof matchMedia==='function'&&matchMedia('print').matches);
        const width=printMedia?600:figure.getBoundingClientRect().width||300,cond=data.view==='conditioned',counter=data.detector==='counter';
        drawn=stateMarkup(width,data);
        svg.setAttribute('viewBox','0 0 '+drawn.width+' '+drawn.height);svg.innerHTML=drawn.body;
        svg.setAttribute('aria-label','Apparatus: '+(cond?'source, fresh vacuum bin':'incoming '+(data.tone?'tone':'vacuum'))+', loss splitter and '+
          (counter?'photon counter'+(data.outcome>0?', which counted in the cursor bin':''):'quadrature detector with its local oscillator')+
          (cond?'. Filled bars: populations of |0⟩, |1⟩ and |2⟩ given the record so far; dashed bars: the unread channel.':'.'));
        legend.innerHTML=stateLegend(data);
        note.textContent=cond?'Bars: source populations after the cursor bin; the dotted line is certainty.':'A prescribed field has no source to condition, so no populations are drawn.';
        timings.state.push(now()-start);if(timings.state.length>200)timings.state.shift();
      }
      let queued=false;
      const resize=()=>{if(queued||destroyed)return;queued=true;const token=generation;
        requestAnimationFrame(()=>{queued=false;if(token===generation)measured('resize',render);});};
      const observer=new ResizeObserver(resize);observer.observe(figure);
      cleanups.push(()=>observer.disconnect());
      return {section,svg,legend,note,get data(){return data;},get drawn(){return drawn;},render,
        update(next,token){if(token!==generation)return;data=next;owner=token;render();},
        clear(){owner=-1;data=null;drawn=null;svg.innerHTML='';legend.replaceChildren();note.textContent='';}};
    }
    const statePanel=newStatePanel();
    chartSpecs.forEach(spec=>{charts[spec[0]]=newChart(spec);});
    const budgets=make('details',layout.notes);make('summary',budgets,'Separate error budgets');
    const budgetRows={};
    for(const key of ['excitation','ideal','rng','visual','integration','arithmetic','collision','sampling','physical']) {
      const el=make('p',budgets);el.className='budget-row';el.id=ctx.id+'-budget-'+key;budgetRows[key]=el;
    }
    budgetRows.excitation.textContent=m.SUPPORT.join(' ');
    budgetRows.ideal.textContent='Ideal quadrature law: full real line; Gaussian rejection constant 7. No explicit sampling window or retry cap.';
    budgetRows.rng.textContent='Finite random precision: inaccessible probability at most 4.890338683975503e−18; inaccessible second-moment integral at most 1.1438531213883502e−16. Interior discretization and correlations are not bounded.';
    budgetRows.integration.textContent='Verification integration uses [−8,8] and 800/1600 Simpson intervals. Omitted probability is at most 4.252803098913681e−53; weighted moment tails and quadrature residuals are separate checks.';
    budgetRows.physical.textContent='Physical approximation: the ideal Markov model supplies no measured real-device bandwidth-error bound.';
    function invalidate() {
      for(const key of ['visual','arithmetic','collision','sampling'])budgetRows[key].textContent='Current calculation pending; no numerical result is certified.';
      ctx.readouts(layout.readouts,[]);cursorText.textContent='No completed record for the selected parameters.';
    }
    function describe(p) {
      const label=id=>ctx.card.parameters.find(x=>x.id===id).choices.find(x=>x.value===p[id]).label;
      const active=p.view==='conditioned'?'; source: '+label('state'):'; incident photons '+m.format(p.incident);
      const retained=p.view==='conditioned'?'incident photons '+m.format(p.incident):'source: '+label('state');
      return 'View: '+label('view')+'; detector: '+label('detector')+active+'; bin length '+m.format(p.bin)+
        '; efficiency '+m.format(p.eta)+(p.detector==='homodyne'?'; angle '+m.format(p.angle)+' degrees':'')+
        '; records '+p.records+'; seed '+p.seed+'. Retained inactive settings: '+retained+
        (p.detector==='counter'?'; angle '+m.format(p.angle)+' degrees':'')+'.';
    }
    function refreshReadouts() {
      if(!currentResult())return;
      const r=last,p=r.params,values=[],add=(id,label,value)=>values.push({id,label,value:typeof value==='number'?m.format(value):value,units:typeof value==='number'?'dimensionless':''});
      if(p.detector==='counter') {
        add('total-count','Single-record total',r.selected.total);add('count-mean','Ensemble total mean',r.totalStats.mean);
        add('count-exact','Exact total mean',r.totalExact);add('count-se','Total mean standard error',r.totalStats.se);
      }
      if(p.view==='prescribed'&&p.detector==='homodyne') {
        const law=m.prescribed(p,2),s=r.QStats;
        add('q-mean','Integrated Q mean',s.mean);add('q-exact','Exact Q mean',law.QMean);add('q-se','Q mean standard error',s.se);
        add('q-variance','Unbiased Q variance',s.variance);add('q-variance-exact','Exact Q variance',law.QVariance);
        add('snr','Sample squared SNR',s.variance>0?s.mean*s.mean/s.variance:'Undefined at zero sample variance');add('snr-exact','Exact squared SNR',law.snr);
      }
      if(p.view==='conditioned') {
        add('trace-error','Trace diagnostic',r.diagnostics.trace);add('support-error','Excitation omission',0);
      }
      ctx.readouts(layout.readouts,values);
      layout.readouts.querySelectorAll('.readout').forEach((el,i)=>el.id=ctx.id+'-'+values[i].id);
    }
    function histogramSeries() {
      const r=last,h=m.histogram(r,current),counter=r.params.detector==='counter',chart=charts.histogram;
      chart.options.x.label=counter?'Detected count m':'Bin quadrature q (dimensionless)';
      chart.options.y.label=counter?'Probability mass':'Density per unit q';chart.options.x.domain=h.domain;
      const bars=[];for(const [x,y] of h.bars){const half=h.width*(counter?.4:.5);bars.push([x-half,0],[x-half,y],[x+half,y],[x+half,0],[NaN,NaN]);}
      chart.note.textContent='Bin '+(h.k+1)+', duration '+m.format(h.dt)+'; '+h.n+' independent completed records. '+
        (counter?'Mass = bin count / completed records. ':'Density = bin count / (completed records × histogram-bin width). ')+
        (r.params.view==='conditioned'?'Reference uses the average pre-bin source state. ':'Reference is the analytic bin law. ')+
        'Omitted visual probability '+(r.params.view==='conditioned'&&!counter?'(conservative envelope bound) ':'')+m.format(h.tail)+'.';
      budgetRows.visual.textContent=chart.note.textContent;
      const ref=line('bin-law','Selected-bin reference',h.reference,'reference','7 4');if(counter)ref.kind='scatter';
      const zeroPoints=h.reference.filter(p=>p[1]===0);
      return [{id:'histogram-bars',label:'Completed records',points:bars,role:'primary',width:2,kind:'area'},ref,
        ...(zeroPoints.length?[{id:'exact-zero',label:'Exact zero',points:zeroPoints,role:'bound',width:2,kind:'scatter'}]:[])];
    }
    function recordSeries() {
      const r=last,counter=r.params.detector==='counter',samples=r.selected.samples;
      charts.record.options.y.label=counter?'Detected count m':'Bin quadrature q (dimensionless)';
      const points=samples.map((v,k)=>[r.times[k+1],v]);
      const selected={id:'selected-bin',label:'Selected bin',points:points.length?[points[current]]:[],role:'accent',width:3,kind:'scatter'};
      return [line('record-samples','Stored record',points),selected];
    }
    function updateCursor() {
      if(!currentResult())return;
      current=Math.max(0,Math.min(last.steps.length-1,current));
      cursorText.textContent='Selected bin '+(current+1)+' of '+last.steps.length+': τ '+m.format(last.times[current])+' to '+m.format(last.times[current+1])+', duration '+m.format(last.steps[current])+'.';
      charts.record.update(recordSeries(),generation);charts.histogram.update(histogramSeries(),generation);
      statePanel.update(stateData(),generation);
    }
    const player=ctx.animate({duration:8000,loop:false,onFrame:f=>measured('playback',()=>{
      if(!currentResult())return;current=Math.min(last.steps.length-1,Math.round(f*(last.steps.length-1)));updateCursor();
    })});
    const playerControls=ctx.controls.player(playerBox,player),scrub=playerControls.querySelector('input[type="range"]');
    const scrubInput=event=>{const requested=Number(scrub.value);event.stopImmediatePropagation();player.pause();player.seek(requested);};
    scrub.addEventListener('input',scrubInput,true);
    function stagedRender(run,r) {
      if(run.generation!==generation||destroyed)return;
      last=r;certified=generation;current=0;
      const token=generation,cond=r.params.view==='conditioned';
      for(const [id,chart] of Object.entries(charts))chart.section.hidden=!m.visible(id,r.params);
      statePanel.section.hidden=false;
      const points=values=>values.map((v,k)=>[r.times[k],v]);
      const named=(name,fn)=>Object.assign(fn,{jobName:name});
      const jobs=[named('record and histogram',()=>updateCursor())];
      if(cond) {
        jobs.push(named('occupation',()=>charts['occupation-path'].update([line('conditional','Selected source path',points(r.selected.path.map(m.occupation)))],token)));
        for(const [id,re,im] of [['coherence01',2,3],['coherence02',4,5]])jobs.push(named(id,()=>{
          charts[id].update([line('real','Real part',points(r.selected.path.map(a=>a[re]))),line('imaginary','Imaginary part',points(r.selected.path.map(a=>a[im])),'secondary','3 4')],token);
          charts[id].note.textContent=r.selected.path.every(a=>a[re]===a[im])?'Real and imaginary parts coincide at every stored time. Both curves are present.':'Real part: solid. Imaginary part: dotted.';
        }));
        jobs.push(named('ensemble',()=>{
          const band=points(r.mean.map((v,k)=>v+r.se[k])).concat(points(r.mean.map((v,k)=>v-r.se[k])).reverse());
          charts['occupation-ensemble'].update([line('standard-error','One standard error',band,'bound'),line('ensemble','Trajectory mean',points(r.mean)),
            line('collision','Exact collision',points(r.exact),'reference','7 4'),line('continuum','Continuum',points(r.continuous),'tertiary','2 4')],token);
        }));
        jobs.push(named('collision bias',()=>charts['collision-bias'].update([line('bias','Collision minus continuum',points(r.bias))],token)));
      }
      jobs.push(named('readouts and budgets',()=>{
        refreshReadouts();
        budgetRows.arithmetic.textContent=cond?'Measured trace/completeness '+m.format(r.diagnostics.trace)+', Hermiticity '+m.format(r.diagnostics.hermiticity)+', minimum principal minor '+m.format(r.diagnostics.minor)+'.':'Analytic prescribed laws; no source density matrix is propagated.';
        budgetRows.collision.textContent=cond?'Signed final collision-minus-continuum occupation: '+m.format(r.bias.at(-1))+'.':'No collision discretization in the analytic prescribed field.';
        budgetRows.sampling.textContent='Monte Carlo uncertainty uses completed records and unbiased sample variance.'+
          (r.params.view==='prescribed'&&r.params.detector==='homodyne'?' The sample squared SNR has positive finite-sample bias near zero signal.':'');
        host.dataset.computation='complete';host.setAttribute('aria-busy','false');
        status.textContent=r.completed+' / '+r.requested+' records complete. Stored playback uses no new random draws.';
        run.outcome='complete';run.fullLatency=now()-run.started;
      }));
      let i=0;const renderStarted=now();
      function next() {
        if(token!==generation||destroyed)return;
        const start=now(),job=jobs[i++];try{measured('render: '+job.jobName,job);}catch(e){fail(run,e);return;}
        run.renderCallbacks.push(now()-start);
        if(i<jobs.length)timer=soon(next);else{run.finalRender=now()-renderStarted;run.fullLatency=now()-run.started;}
      }
      timer=soon(next);
    }
    function fail(run,error) {
      if(run.generation!==generation||destroyed)return;
      certified=-1;last=null;iterator=null;invalidate();for(const chart of Object.values(charts))chart.clear();statePanel.clear();
      host.dataset.computation='failed';host.setAttribute('aria-busy','false');status.textContent='Numerical calculation failed. '+error.message;
      for(const key of ['visual','arithmetic','collision','sampling'])budgetRows[key].textContent='Unavailable after numerical failure.';
      run.outcome='failed';run.error=error.message;run.fullLatency=now()-run.started;
    }
    function begin(run) {
      if(run.generation!==generation||destroyed)return;
      try{iterator=m.computeSteps(run.params);}catch(e){fail(run,e);return;}
      function slice() {
        if(run.generation!==generation||destroyed)return;
        const start=now(),beforeEnvironment=environment();let item;
        try {
          do {
            const before=now();item=iterator.next();const ms=now()-before,phase=item.value?.phase||'finalize';
            run.maxStep=Math.max(run.maxStep,ms);
            if(!run.steps[phase]||ms>run.steps[phase].ms)run.steps[phase]={ms,before:beforeEnvironment,after:environment(),completed:run.completed||0};
            if(!item.done&&item.value?.result)run.completed=item.value.result.completed;
          }while(!item.done&&now()-start<6);
          run.work.push(now()-start);
          status.textContent=(run.completed||0)+' / '+run.params.records+' records completed; calculating the selected parameters.';
          if(item.done){iterator=null;run.compute=now()-run.started;host.dataset.computation='rendering';stagedRender(run,item.value);}
          else timer=soon(slice);
        } catch(e){fail(run,e);}finally{const ms=now()-start;run.callbacks.push(ms);timings.callbacks.push({kind:'compute',ms,generation:run.generation,before:beforeEnvironment,after:environment()});}
      }
      timer=soon(slice);
    }
    function acknowledge() {
      if(destroyed||normalizing)return;
      const start=eventStart??now();eventStart=null;
      const old=timings.runs.at(-1);if(old&&!old.outcome){old.outcome='canceled';old.fullLatency=now()-old.started;}
      generation++;certified=-1;last=null;iterator=null;if(timer!==null)clearTimeout(timer);player.pause();
      const p=ctx.state.all();
      normalizing=true;
      for(const key of ['records','seed'])if(!Number.isInteger(p[key]))ctx.state.set(key,Math.round(p[key]));
      normalizing=false;
      for(const output of layout.controls.querySelectorAll('output'))output.textContent=output.textContent.replace(/-/g,'−');
      for(const chart of Object.values(charts))chart.clear();statePanel.clear();invalidate();
      host.dataset.computation='pending';host.setAttribute('aria-busy','true');
      status.textContent='Calculating the selected parameters. Numerical readouts are pending.';snapshot.textContent=describe(ctx.state.all());
      for(const [id,chart] of Object.entries(charts))chart.section.hidden=!m.visible(id,p);
      const run={generation,started:start,params:ctx.state.all(),acknowledgment:now()-start,work:[],callbacks:[],renderCallbacks:[],maxStep:0,steps:{},environment:environment()};
      timings.runs.push(run);timer=soon(()=>begin(run));
    }
    const inputStart=()=>{eventStart=now();};layout.controls.addEventListener('input',inputStart,true);
    cleanups.push(ctx.state.onChange(acknowledge));
    cleanups.push(ctx.onThemeChange(()=>{const token=generation;requestAnimationFrame(()=>{if(token===generation)for(const chart of Object.values(charts))measured('theme',chart.render);measured('theme',statePanel.render);});}));
    const printLayout=value=>{
      if(destroyed)return;printing=value;
      measured(value?'before print':'after print',()=>{for(const chart of Object.values(charts))chart.render();statePanel.render();});
    };
    const beforePrint=()=>printLayout(true),afterPrint=()=>printLayout(false);
    addEventListener('beforeprint',beforePrint);addEventListener('afterprint',afterPrint);
    cleanups.push(()=>{removeEventListener('beforeprint',beforePrint);removeEventListener('afterprint',afterPrint);});
    acknowledge();
    return {get last(){return last;},get current(){return current;},get generation(){return generation;},charts,statePanel,layout,player,timings,state:ctx.state,
      destroy(){destroyed=true;generation++;certified=-1;last=null;iterator=null;if(timer!==null)clearTimeout(timer);queued.length=0;if(channel)channel.port1.close();player.pause();
        scrub.removeEventListener('input',scrubInput,true);layout.controls.removeEventListener('input',inputStart,true);cleanups.forEach(fn=>fn());}
    };
  });
})();

}).call(window);
