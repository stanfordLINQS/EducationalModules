/* resonator-scattering: pure model, then SDK view; separate scopes for file://. */
(function(){
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else (root.StudyLabModels = root.StudyLabModels || {})['resonator-scattering'] = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';
  const h = 6.62607015e-34, kB = 1.380649e-23;
  const DEFAULTS = Object.freeze({geometry:'loss', externalMHz:1, secondRatio:1, lossRatio:.1,
    inputK:.01, otherK:.2, carrierGHz:5, zeta:0, squeezeDeg:0, readoutDeg:0,
    carrierDelta:0, sideband:0, cursorDelta:0});
  const RANGES = Object.freeze({externalMHz:[.1,10], secondRatio:[0,5], lossRatio:[0,5],
    inputK:[0,4], otherK:[0,4], carrierGHz:[1,12], zeta:[0,1], squeezeDeg:[-180,180],
    readoutDeg:[-180,180], carrierDelta:[-3,3], sideband:[0,3], cursorDelta:[-10,10]});
  const GEOMETRIES = ['one-port','two-port','loss','hanger'];
  const POWER_POINTS = 1601, ANGLE_POINTS = 721, PHASE_MASK = 1e-12;
  const THERMAL_BOUND = Math.exp(-700) / (1 - Math.exp(-700));
  const POWER_BOUND = 64 * (20 / (POWER_POINTS - 1)) ** 2 / 8;
  const AMPLITUDE_BOUND = 16 * (20 / (POWER_POINTS - 1)) ** 2 / 8;
  // Fixed plot frames. The occupation plot's vertical frame and the noise plane are set from the data (frames below).
  const FRAMES = Object.freeze({powers:{x:[-10,10],y:[0,1]}, phase:{x:[-10,10],y:[-Math.PI,Math.PI]},
    reflection:{x:[-1.2,1.2],y:[-1.2,1.2]}, thermal:{x:[-10,10]}});
  const ELLIPSE_POINTS = 241, LADDER = Object.freeze([1,1.2,1.5,2,2.5,3,4,5,6,8,10]);
  const BAND_SENTENCE = 'Rates and direct path are flat over the sweep: an ideal model, not a device.';
  const add=(a,b)=>[a[0]+b[0],a[1]+b[1]], sub=(a,b)=>[a[0]-b[0],a[1]-b[1]];
  const mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]];
  const conj=a=>[a[0],-a[1]], abs2=a=>a[0]*a[0]+a[1]*a[1];
  const scale=(a,b)=>[a[0]*b,a[1]*b], polar=t=>[Math.cos(t),Math.sin(t)];
  const div=(a,b)=>scale(mul(a,conj(b)),1/abs2(b));
  const identity=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>[Number(i===j),0]));
  const dagger=A=>A[0].map((_,j)=>A.map(row=>conj(row[j])));
  const product=(A,B)=>A.map(row=>B[0].map((_,j)=>row.reduce((z,a,k)=>add(z,mul(a,B[k][j])),[0,0])));
  const NETWORK_FAILURE='Unresolved passive network: numerical checks failed';
  const finiteMatrix=A=>A.every(r=>r.every(z=>z.every(Number.isFinite)));
  const matrixNorm=A=>Math.max(0,...A.flat().map(z=>Math.hypot(...z)));
  function solveNetwork(A,B,dark) {
    const n=A.length,w=B[0].length,a=A.map((r,i)=>r.concat(B[i]).map(z=>z.slice())),pivots=[];
    const quotient=(z,d)=>{
      const s=Math.max(Math.abs(d[0]),Math.abs(d[1])),r=d[0]/s,i=d[1]/s,q=r*r+i*i;
      return [((z[0]/s)*r+(z[1]/s)*i)/q,((z[1]/s)*r-(z[0]/s)*i)/q];
    };
    for(let k=0;k<n;k++) {
      const row=pivots.length;let pivot=row;
      for(let j=row+1;j<n;j++)if(Math.hypot(...a[j][k])>Math.hypot(...a[pivot][k]))pivot=j;
      // Only an exact zero can be a free direction. No numerical rank cutoff is used.
      if(a[pivot][k].every(v=>v===0))continue;
      [a[row],a[pivot]]=[a[pivot],a[row]];
      const d=a[row][k];for(let j=k;j<n+w;j++)a[row][j]=quotient(a[row][j],d);
      for(let i=0;i<n;i++)if(i!==row){const q=a[i][k];for(let j=k;j<n+w;j++)a[i][j]=sub(a[i][j],mul(q,a[row][j]));}
      pivots.push(k);
      if(!finiteMatrix(a))throw new RangeError(NETWORK_FAILURE);
    }
    for(let k=0;k<n;k++)if(!pivots.includes(k)) {
      const v=Array.from({length:n},()=>[0,0]);v[k]=[1,0];
      pivots.forEach((col,row)=>{v[col]=scale(a[row][k],-1);});
      if(!dark(v))throw new RangeError(NETWORK_FAILURE);
    }
    const X=Array.from({length:n},()=>Array.from({length:w},()=>[0,0]));
    pivots.forEach((col,row)=>{X[col]=a[row].slice(n);});
    return X;
  }
  function networkChecks(H,K,C,omega,result) {
    const {S,internal:A,drive}=result;
    if(![S,A,drive].every(finiteMatrix))return false;
    const D=H.map((r,i)=>r.map((z,j)=>mul([0,1],sub(z,[i===j?omega:0,0]))));
    const DA=product(D,A),KA=product(dagger(K),A),radiation=product(K,KA).map(r=>r.map(z=>scale(z,.5))),KC=product(K,C);
    const E=DA.map((r,i)=>r.map((z,j)=>add(add(z,radiation[i][j]),KC[i][j])));
    const B=S.map((r,i)=>r.map((z,j)=>sub(sub(z,C[i][j]),KA[i][j])));
    const left=product(S,dagger(S)),right=product(dagger(S),S);
    if(![D,DA,KA,radiation,KC,E,B,left,right].every(finiteMatrix))return false;
    const modeScale=Math.max(1,matrixNorm(DA)+matrixNorm(radiation)+matrixNorm(KC));
    const outputScale=Math.max(1,matrixNorm(S)+matrixNorm(C)+matrixNorm(KA));
    const identityError=M=>matrixNorm(M.map((r,i)=>r.map((z,j)=>sub(z,[Number(i===j),0]))));
    return Number.isFinite(modeScale)&&Number.isFinite(outputScale)&&matrixNorm(E)/modeScale<=1e-12&&
      matrixNorm(B)/outputScale<=1e-12&&identityError(left)<=1e-12&&identityError(right)<=1e-12;
  }
  function network(H,K,C,omega) {
    const n=H?.length,p=C?.length;
    const matrix=(M,rows,cols)=>Array.isArray(M)&&M.length===rows&&M.every(r=>Array.isArray(r)&&r.length===cols&&
      r.every(z=>Array.isArray(z)&&z.length===2&&z.every(v=>typeof v==='number'&&Number.isFinite(v))));
    if(!n||!p||!Number.isFinite(omega)||!matrix(H,n,n)||!matrix(K,n,p)||!matrix(C,p,p))throw new RangeError(NETWORK_FAILURE);
    const D=H.map((r,i)=>r.map((z,j)=>mul([0,1],sub(z,[i===j?omega:0,0])))),Kd=dagger(K),KC=product(K,C),I=identity(p);
    // Solve for A and Y=K†A without first forming the ill-conditioned K K† product.
    const augmented=[...D.map((r,i)=>r.concat(K[i].map(z=>scale(z,.5)))),...Kd.map((r,i)=>r.map(z=>scale(z,-1)).concat(I[i]))];
    const drive=KC.map(r=>r.map(z=>scale(z,-1))),rhs=drive.concat(I.map(r=>r.map(()=>[0,0])));
    if(![augmented,rhs].every(finiteMatrix))throw new RangeError(NETWORK_FAILURE);
    const dark=v=>{
      const internal=v.slice(0,n).map(z=>[z]);
      return v.slice(n).every(z=>z.every(x=>x===0))&&
        [product(D,internal),product(Kd,internal)].every(M=>finiteMatrix(M)&&matrixNorm(M)===0);
    };
    const internal=solveNetwork(augmented,rhs,dark).slice(0,n),boundary=product(Kd,internal);
    const result={S:C.map((r,i)=>r.map((z,j)=>add(z,boundary[i][j]))),drive,internal};
    if(!networkChecks(H,K,C,omega,result))throw new RangeError(NETWORK_FAILURE);
    return result;
  }
  function unitarity(S) {
    const a=product(S,dagger(S)),b=product(dagger(S),S);let error=0;
    for(const A of [a,b])for(let i=0;i<A.length;i++)for(let j=0;j<A.length;j++)
      error=Math.max(error,Math.hypot(A[i][j][0]-Number(i===j),A[i][j][1]));
    return error;
  }
  function parameters(input={}) {
    if(!input||typeof input!=='object'||Array.isArray(input))throw new TypeError('Expected controls');
    const p={...DEFAULTS};
    for(const [key,v] of Object.entries(input)) {
      if(!Object.hasOwn(p,key))throw new RangeError('Unknown control: '+key);
      if(key==='geometry') {if(!GEOMETRIES.includes(v))throw new RangeError('Unknown geometry');}
      else if(typeof v!=='number'||!Number.isFinite(v))throw new TypeError('Control must be finite');
      else if(v<RANGES[key][0]||v>RANGES[key][1])throw new RangeError('Control outside range: '+key);
      p[key]=v;
    }
    return p;
  }
  function effective(p) {
    const e={...p};
    if(e.geometry!=='two-port')delete e.secondRatio;
    if(!['loss','hanger'].includes(e.geometry))delete e.lossRatio;
    if(e.geometry==='one-port')delete e.otherK;
    if(e.zeta===0)delete e.squeezeDeg;
    return e;
  }
  function key(input,mesh=false) {
    const e=effective(parameters(input));
    if(mesh)for(const k of ['zeta','squeezeDeg','readoutDeg','sideband','cursorDelta'])delete e[k];
    return JSON.stringify(e);
  }
  function rates(p) {
    const e=2*Math.PI*p.externalMHz*1e6;
    const row=p.geometry==='one-port'?[e]:p.geometry==='two-port'?[e,p.secondRatio*e]:
      p.geometry==='loss'?[e,p.lossRatio*e]:[e/2,e/2,p.lossRatio*e];
    const kappa=row.reduce((s,v)=>s+v,0);
    return {row,kappa,linewidthMHz:kappa/(2*Math.PI*1e6),accessible:p.geometry==='loss'?1:p.geometry==='one-port'?1:2};
  }
  function scattering(row,x,hanger=false) {
    const total=row.reduce((s,v)=>s+v,0),D=[.5,-x];
    if(!(total>0))throw new RangeError('Positive total rate required');
    return row.map((a,j)=>row.map((b,k)=>{
      const col=hanger&&k<2?1-k:k;
      return sub([Number(j===col),0],div([Math.sqrt(a*row[col])/total,0],D));
    }));
  }
  function phase(z,exactZero=false) {
    if(exactZero)return {value:null,reason:'undefined at zero amplitude',exactZero:true};
    if(Math.hypot(...z)<PHASE_MASK)return {value:null,reason:'below numerical phase threshold',exactZero:false};
    const a=Math.atan2(z[1],z[0]);return {value:a===-Math.PI?Math.PI:a,reason:'defined',exactZero:false};
  }
  function response(p,x,r=rates(p)) {
    const S=scattering(r.row,x,p.geometry==='hanger'),reflection=S[0][0];
    const transmission=r.accessible>1?S[1][0]:[0,0];
    const R=abs2(reflection),T=abs2(transmission);
    const A=S.slice(r.accessible).reduce((s,row)=>s+abs2(row[0]),0);
    const rZero=p.geometry!=='hanger'&&x===0&&r.row[0]===r.kappa/2;
    const tZero=r.accessible===1||(p.geometry==='two-port'&&p.secondRatio===0)||
      (p.geometry==='hanger'&&p.lossRatio===0&&x===0);
    return {x,S,reflection,transmission,R,T,A,phaseR:phase(reflection,rZero),phaseT:phase(transmission,tZero),
      fullCommutator:S[0].reduce((s,z)=>s+abs2(z),0),
      accessibleCommutator:S[0].slice(0,r.accessible).reduce((s,z)=>s+abs2(z),0)};
  }
  function occupation(f,T) {
    if(!(f>0)||!Number.isFinite(f)||!Number.isFinite(T)||T<0)throw new RangeError('Positive physical frequency and nonnegative temperature required');
    if(T===0)return 0;
    const x=h*f/(kB*T);return x>700?0:1/Math.expm1(x);
  }
  function inferTemperature(measured,known,weight,f) {
    if(!(f>0)||![measured,known,weight,f].every(Number.isFinite)||weight<0)throw new RangeError('Invalid thermometer calibration');
    if(weight===0)return {temperature:null,occupation:null,status:'unidentifiable'};
    const n=(measured-known)/weight;
    if(n<0)throw new RangeError('Negative inferred occupation');
    return {occupation:n,temperature:n===0?0:h*f/(kB*Math.log1p(1/n)),status:'identified'};
  }
  function normal(row,N) {
    let z=[0,0];
    for(let k=0;k<row.length;k++)for(let l=0;l<row.length;l++)z=add(z,mul(mul(conj(row[k]),row[l]),N[k][l]));
    return z;
  }
  function anomalous(plus,minus,M) {
    let z=[0,0];
    for(let k=0;k<plus.length;k++)for(let l=0;l<minus.length;l++)z=add(z,mul(mul(plus[k],minus[l]),M[k][l]));
    return z;
  }
  function squeezed(n,zeta,phi) {
    const N=n*Math.cosh(2*zeta)+Math.sinh(zeta)**2;
    const M=scale(polar(2*phi),-(n+.5)*Math.sinh(2*zeta));
    const residual=Math.abs((N+.5)**2-abs2(M)-(n+.5)**2)/Math.max(1,(n+.5)**2);
    if(residual>1e-12)throw new RangeError('Inconsistent squeezed covariance');
    return {N,M,residual};
  }
  function quadrature(Nplus,Nminus,M,theta) {
    return 1+Nplus+Nminus+2*mul(polar(-2*theta),M)[0];
  }
  function thermal(row,f,p) {
    return row.reduce((s,z,k)=>s+abs2(z)*occupation(f,k===0?p.inputK:p.otherK),0);
  }
  function noise(p,r=rates(p)) {
    const fc=p.carrierGHz*1e9, offset=p.sideband*r.kappa/(2*Math.PI),fplus=fc+offset,fminus=fc-offset;
    const plus=response(p,p.carrierDelta+p.sideband,r),minus=response(p,p.carrierDelta-p.sideband,r);
    const nc=occupation(fc,p.inputK),input=squeezed(nc,p.zeta,p.squeezeDeg*Math.PI/180);
    const a=plus.S[0],b=minus.S[0];
    const Nplus=a.reduce((s,z,k)=>s+abs2(z)*(k===0?input.N:occupation(fplus,p.otherK)),0);
    const Nminus=b.reduce((s,z,k)=>s+abs2(z)*(k===0?input.N:occupation(fminus,p.otherK)),0);
    const Mout=mul(mul(a[0],b[0]),input.M),mag=Math.hypot(...Mout),base=1+Nplus+Nminus;
    const minimum=base-2*mag,maximum=base+2*mag;
    const positivityTolerance=1e-12*Math.max(1,maximum);
    if(minimum < -positivityTolerance)throw new RangeError('Negative quadrature spectrum');
    const optimum=mag===0?null:((Math.atan2(Mout[1],Mout[0])+Math.PI)/2+Math.PI)%Math.PI;
    const mismatch=Math.max(Math.abs(occupation(fplus,p.inputK)-nc),Math.abs(occupation(fminus,p.inputK)-nc));
    const normalMismatch=mismatch*Math.cosh(2*p.zeta),anomalousMismatch=mismatch*Math.sinh(2*p.zeta);
    return {fc,fplus,fminus,plus,minus,nc,input,Nplus,Nminus,Mout,minimum,maximum,optimum,
      value:quadrature(Nplus,Nminus,Mout,p.readoutDeg*Math.PI/180),mismatch,normalMismatch,anomalousMismatch,
      outputNormalBound:normalMismatch*Math.max(abs2(a[0]),abs2(b[0])),
      outputAnomalousBound:anomalousMismatch*Math.hypot(...mul(a[0],b[0])),
      angleBound:mag*(Math.PI/360)**2,positivityTolerance};
  }
  function buildMesh(p,r) {
    const fa=p.carrierGHz*1e9-p.carrierDelta*r.kappa/(2*Math.PI),rows=[];
    for(let j=0;j<POWER_POINTS;j++) {
      const x=-10+20*j/(POWER_POINTS-1),a=response(p,x,r),f=fa+x*r.kappa/(2*Math.PI);
      const thermalN=thermal(a.S[0],f,p);
      const thermalPositive=a.S[0].some((z,k)=>abs2(z)>0&&(k===0?p.inputK:p.otherK)>0);
      const nIn=occupation(f,p.inputK),nOther=p.geometry==='one-port'?null:occupation(f,p.otherK);
      rows.push({x,f,R:a.R,T:a.T,A:a.A,reflection:a.reflection,phaseR:a.phaseR,phaseT:a.phaseT,thermalN,thermalPositive,nIn,nOther});
    }
    return {key:key(p,true),rows,top:occupationTop(rows)};
  }
  // The smallest value of 1, 1.2, 1.5, 2, 2.5, 3, 4, 5, 6, 8 times a power of ten that is at least v (1 if v is zero).
  function niceUp(v) {
    if(!(v>0)||!Number.isFinite(v))return 1;
    const base=10**Math.floor(Math.log10(v));
    for(const l of LADDER){const c=Number((l*base).toPrecision(12));if(c>=v*(1-1e-12))return c;}
    return Number((10*base).toPrecision(12));
  }
  // Top of the occupation plot: the rounded largest returned, input or other-port occupation over the sweep.
  function occupationTop(rows) {
    let top=0;
    for(const row of rows)top=Math.max(top,row.thermalN,row.nIn,row.nOther??0);
    return niceUp(top);
  }
  // The rates (MHz, as kappa/2pi) and input temperatures of the drawn ports, in the order of the scattering matrix.
  function ports(p) {
    const x=p.externalMHz,port=(id,rateMHz,tempK,accessible)=>({id,rateMHz,tempK,accessible});
    if(p.geometry==='one-port')return [port('port1',x,p.inputK,true)];
    if(p.geometry==='two-port')return [port('port1',x,p.inputK,true),port('port2',p.secondRatio*x,p.otherK,true)];
    if(p.geometry==='loss')return [port('port1',x,p.inputK,true),port('loss',p.lossRatio*x,p.otherK,false)];
    return [port('L',x/2,p.inputK,true),port('R',x/2,p.otherK,true),port('loss',p.lossRatio*x,p.otherK,false)];
  }
  // Reflection at one detuning as the direct (prompt) path plus the field the mode radiates back, and its circle.
  function phasor(p,c,r=rates(p)) {
    const hanger=p.geometry==='hanger',direct=hanger?[0,0]:[1,0];
    const w=hanger?Math.sqrt(r.row[0]*r.row[1]):r.row[0],radius=w/r.kappa;
    return {direct,reflection:c.reflection,radiated:sub(c.reflection,direct),center:[direct[0]-radius,0],radius};
  }
  // 4V_theta = a + b cos 2theta + c sin 2theta is the support function squared of an ellipse in the quadrature plane:
  // semi-axes sqrt(4V_max) and sqrt(4V_min), major axis at half the phase of M; vacuum is the unit circle.
  function ellipse(Nplus,Nminus,M,count=ELLIPSE_POINTS) {
    const a=1+Nplus+Nminus,m=Math.hypot(M[0],M[1]),max=a+2*m,min=a-2*m;
    const angle=m===0?0:Math.atan2(M[1],M[0])/2,major=Math.sqrt(max),minor=Math.sqrt(Math.max(0,min));
    const c=Math.cos(angle),s=Math.sin(angle);
    const points=Array.from({length:count},(_,i)=>{
      const t=2*Math.PI*i/(count-1),u=major*Math.cos(t),v=minor*Math.sin(t);return [u*c-v*s,u*s+v*c];
    });
    return {max,min,major,minor,angle,points};
  }
  const noiseRadius=(a,b)=>niceUp(1.08*Math.max(1,a.major,b.major));
  function format(v) {
    if(typeof v==='string')return v;
    if(!Number.isFinite(v))throw new RangeError('Nonfinite readout');
    if(v===0)return '0';if(v===1)return '1';
    return (Math.abs(v)<1e-3||Math.abs(v)>=1e5?v.toExponential(3):v.toPrecision(4)).replace(/-/g,'−');
  }
  const READOUTS = [
    ['resonance','Resonance frequency $f_a$','GHz'],['linewidth','Total rate $\\kappa/2\\pi$','MHz'],
    ['reflection-power','Reflected fraction $R$',''],['transmission-power','Transmitted fraction $T$',''],
    ['inaccessible-power','Inaccessible fraction',''],['reflection-phase','Reflection phase','rad'],
    ['returned-occupation','Returned thermal occupation $N_{\\mathrm{out}}$',''],['input-occupation','Input thermal occupation $n_{\\mathrm{in}}$',''],
    ['other-occupation','Other-port thermal occupation $n_{\\mathrm{other}}$',''],['quadrature','$4V_\\theta$ at the readout angle',''],
    ['quadrature-min','Minimum $4V_\\theta$',''],['quadrature-max','Maximum $4V_\\theta$','']
  ];
  function compute(input={},previous=null) {
    const p=parameters(input),r=rates(p),n=noise(p,r),cursor=response(p,p.cursorDelta,r);
    const fa=n.fc-p.carrierDelta*r.kappa/(2*Math.PI),probe=fa+p.cursorDelta*r.kappa/(2*Math.PI);
    const offsetRatio=Math.max(10+Math.abs(p.carrierDelta),p.sideband)*r.kappa/(2*Math.PI*n.fc);
    const mesh=previous&&previous.mesh&&previous.mesh.key===key(p,true)?previous.mesh:buildMesh(p,r);
    const angles=Array.from({length:ANGLE_POINTS},(_,i)=>{
      const theta=-Math.PI+2*Math.PI*i/(ANGLE_POINTS-1);return [theta,quadrature(n.Nplus,n.Nminus,n.Mout,theta)];
    });
    const residual=Math.max(unitarity(cursor.S),unitarity(n.plus.S),unitarity(n.minus.S));
    const occupations={returned:thermal(cursor.S[0],probe,p),input:occupation(probe,p.inputK),
      other:p.geometry==='one-port'?null:occupation(probe,p.otherK)};
    const ellipses={input:ellipse(n.input.N,n.input.N,n.input.M),output:ellipse(n.Nplus,n.Nminus,n.Mout)};
    ellipses.radius=noiseRadius(ellipses.input,ellipses.output);
    const values=[fa/1e9,r.linewidthMHz,cursor.R,cursor.T,cursor.A,
      cursor.phaseR.value===null?cursor.phaseR.reason:cursor.phaseR.value,occupations.returned,occupations.input,
      occupations.other===null?'no other port':occupations.other,n.value,n.minimum,n.maximum];
    const readouts=READOUTS.map(([id,label,units],i)=>({id:'m37-rs-'+id,label,raw:values[i],
      value:format(values[i]),units:typeof values[i]==='string'?'':units}));
    return {params:p,key:key(p),rates:r,noise:n,cursor,probe,fa,offsetRatio,mesh,angles,residual,readouts,
      ports:ports(p),phasor:phasor(p,cursor,r),occupations,ellipses};
  }
  function kernelTail(kappa,t,inverse=false) {
    if(!(kappa>0))throw new RangeError('Positive rate required');
    return (inverse?t<0:t>0)?-kappa*Math.exp((inverse?1:-1)*kappa*t/2):0;
  }
  function dark(kappa,g,delta,gamma=0) {
    if(g===0){const r=div([-kappa/2,0],[kappa/2,-delta]);return {r,t:add([1,0],r),A:0};}
    const dd=[gamma/2,-delta],det=add(mul([kappa/2,-delta],dd),[g*g,0]);
    const r=div(scale(dd,-kappa/2),det),t=add([1,0],r);
    return {r,t,A:gamma*g*g*kappa/2/abs2(det)};
  }
  const darkWidth=q=>(Math.sqrt(1+16*q*q)-1)/4;
  const darkLossLimit=(q,target)=>4*q*q*(1-Math.sqrt(target))/Math.sqrt(target);
  function mirror(kappa,delta,phi) {
    const q=polar(phi),decoupled=Math.abs(phi%(2*Math.PI))===Math.PI;
    const effectiveRate=decoupled?0:kappa*(1+Math.cos(phi));
    const effectiveDelta=decoupled?delta:delta-kappa*Math.sin(phi)/2;
    return {effectiveRate,effectiveDelta,r:decoupled?[-1,0]:
      mul(q,div([-effectiveRate/2,-effectiveDelta],[effectiveRate/2,-effectiveDelta]))};
  }
  return {h,kB,DEFAULTS,RANGES,GEOMETRIES,POWER_POINTS,ANGLE_POINTS,PHASE_MASK,THERMAL_BOUND,
    POWER_BOUND,AMPLITUDE_BOUND,FRAMES,ELLIPSE_POINTS,LADDER,BAND_SENTENCE,READOUTS,parameters,effective,key,rates,
    scattering,response,phase,occupation,inferTemperature,normal,anomalous,squeezed,quadrature,noise,compute,
    kernelTail,dark,darkWidth,darkLossLimit,mirror,format,network,unitarity,niceUp,occupationTop,ports,phasor,ellipse,noiseRadius};
});

}).call(window);
(function(){
(function () {
  'use strict';
  // The view draws, from top to bottom: the resonator and its ports (the network being solved, each port with its
  // rate and input temperature), the port powers and phases against the probe detuning, the complex reflection as
  // the prompt path plus the radiated field on its circle, the returned occupation against the same detuning, and
  // the returned noise as an ellipse in the plane of the two quadratures. Readouts follow, then the controls.
  const SVG_NS = 'http://www.w3.org/2000/svg', MINUS = '−', FONT = 12, SUB = 3;
  const PANELS = Object.freeze(['ports', 'powers', 'phase', 'reflection', 'thermal', 'quadrature']);
  const AXES = {powers:['δ/κ','R, T, inaccessible fraction'],phase:['δ/κ','Phase (rad)'],
    reflection:['Re r','Im r'],thermal:['δ/κ','Occupation'],quadrature:['θ = 0 quadrature','θ = 90° quadrature']};
  const KEYS = {
    ports:'Arrows: the wave each port sends in and the wave it carries out. Labels: each rate as $\\kappa/2\\pi$ and the temperature of the field the port sends in. The loss port is dashed because its output is not measured.',
    powers:'Solid: reflected fraction $R$; dashed: transmitted fraction $T$; dotted: the fraction lost. Diamonds mark the probe.',
    phase:'Solid: phase of $r$; dashed: phase of $t$, when there is a second port. A gap marks a zero amplitude or a jump of $2\\pi$.',
    reflection:'The reflected field is the prompt reflection plus what the mode radiates back. As the probe sweeps, $r$ moves on a circle with center $1-\\kappa_1/\\kappa$ and radius $\\kappa_1/\\kappa$.',
    'reflection-hanger':'The hanger has no prompt reflection: all of $r$ is radiated by the mode. As the probe sweeps, $r$ moves on a circle with center $-\\kappa_{\\mathrm e}/(2\\kappa)$ and radius $\\kappa_{\\mathrm e}/(2\\kappa)$.',
    thermal:'Solid: thermal occupation returned at port 1, or L for the hanger. Dotted: the input occupation $n_{\\mathrm{in}}$ and the other-port occupation $n_{\\mathrm{other}}$ at the same frequency. The returned value is their average weighted by the power fractions; squeezing enters only the noise panel.',
    'thermal-one-port':'Solid: thermal occupation returned at port 1. Dotted: the input occupation $n_{\\mathrm{in}}$ at the same frequency. With one port, all of it returns; squeezing enters only the noise panel.',
    quadrature:'Noise ellipses in units where vacuum is the dotted unit circle: input dashed, returned solid. The thin line is the readout angle $\\theta$; the bars across it mark $\\pm\\sqrt{4V_\\theta}$, the half-width of the shadow the returned ellipse casts on that line.'
  };
  const READOUT_NOTE = 'Power, phase and thermal occupation values are at the probe. The three noise values are for the sideband pair at $f_{\\mathrm c}\\pm\\nu/(2\\pi)$.';
  const REASONS = {'undefined at zero amplitude':'zero amplitude','below numerical phase threshold':'amplitude too small to resolve'};
  // Line styles: role, dash and width of every series, shared by the plots and their legends.
  const STYLE = Object.freeze({
    R:{role:'primary',dash:'',width:2,label:'R'}, T:{role:'secondary',dash:'7 4',width:2,label:'T'},
    A:{role:'bound',dash:'2 3',width:2,label:'Inaccessible fraction'},
    'r-phase':{role:'primary',dash:'',width:2,label:'Phase of r'}, 't-phase':{role:'secondary',dash:'7 4',width:2,label:'Phase of t'},
    reflection:{role:'primary',dash:'',width:2,label:'Reflection r'}, prompt:{role:'secondary',dash:'',width:6,opacity:0.4,label:'Prompt'},
    radiated:{role:'accent',dash:'',width:2.5,label:'Radiated'},
    'N-out':{role:'primary',dash:'',width:2,label:'Returned'}, 'n-in':{role:'input',dash:'2 3',width:2,label:'Input'},
    'n-other':{role:'bound',dash:'2 3',width:2,label:'Other ports'},
    vacuum:{role:'bound',dash:'2 3',width:1.5,label:'Vacuum'}, 'input-ellipse':{role:'secondary',dash:'7 4',width:2,label:'Input'},
    'returned-ellipse':{role:'primary',dash:'',width:2.5,label:'Returned'}, readout:{role:'accent',dash:'',width:1.25,label:'Readout angle θ'},
    shadow:{role:'accent',dash:'',width:2.5,label:''}
  });
  // Conservative advances in em of the 12 px sans text of the drawing and the plot labels.
  const ADVANCE = (() => {
    const a = {' ':0.3,'.':0.32,',':0.32,':':0.32,'/':0.42,'(':0.4,')':0.4,'=':0.62,'−':0.68,'κ':0.62,'π':0.7,'±':0.62,i:0.28,l:0.28,j:0.28,f:0.36,t:0.42,r:0.42,m:0.9,w:0.82};
    for (const c of '0123456789') a[c] = 0.66;
    return a;
  })();
  function runs(s) {
    const out = [], re = /_\{([^}]*)\}/g;
    let last = 0, m;
    while ((m = re.exec(s))) {
      if (m.index > last) out.push({text:s.slice(last, m.index), sub:false});
      out.push({text:m[1], sub:true}); last = re.lastIndex;
    }
    if (last < s.length) out.push({text:s.slice(last), sub:false});
    return out;
  }
  const esc = s => String(s).replace(/[&<>"']/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
  const plain = s => runs(s).map(r => r.text).join('');
  const advance = c => ADVANCE[c] !== undefined ? ADVANCE[c] : c >= 'A' && c <= 'Z' ? 0.8 : 0.62;
  const textWidth = s => runs(s).reduce((w, r) => w + [...r.text].reduce((v, c) => v + advance(c) * FONT * (r.sub ? 0.8 : 1), 0), 0);
  function svgText(s) {
    let out = '';
    for (const r of runs(s)) out += r.sub ? `<tspan dy="${SUB}" font-size="${FONT * 0.8}">${esc(r.text)}</tspan><tspan dy="${-SUB}"></tspan>` : esc(r.text);
    return out;
  }
  const r2 = v => String(Math.round(v * 100) / 100 + 0);
  // A drawn value: at most four significant figures, no padded zeros, a true minus sign.
  const label = v => (v === 0 ? '0' : String(Number(v.toPrecision(4)))).replace(/-/g, MINUS);
  // The TeX of a key, rendered once per string; the source stays in data-text.
  function texHTML(ctx, s) {
    return String(s).split(/(\$[^$]+\$)/g).map(part => part.startsWith('$') && part.endsWith('$') && part.length > 1 ? ctx.tex(part.slice(1, -1)) : esc(part)).join('');
  }

  // The resonator and its ports. Two layouts: ports on the left and right of the mode (one port, two ports, loss),
  // or the hanger: a waveguide from L to R under the mode, the loss port to the right of the mode.
  function portsData(model, r) {
    const p = r.params, list = model.ports(p);
    const temp = (q, prefix) => `${prefix}T_{${q.id === 'port1' || q.id === 'L' ? 'in' : 'other'}} = ${label(q.tempK)} K`;
    const rate = q => `${q.id === 'port1' ? 'κ_{1}/2π' : q.id === 'port2' ? 'κ_{2}/2π' : q.id === 'loss' ? 'κ_{0}/2π' : 'κ_{e}/4π'} = ${label(q.rateMHz)} MHz`;
    const ports = list.map(q => ({...q, name:q.id === 'port1' ? 'Port 1' : q.id === 'port2' ? 'Port 2' : q.id === 'loss' ? 'Loss, not measured' : q.id,
      temp:temp(q, q.id === 'L' ? 'L: ' : q.id === 'R' ? 'R: ' : ''), rate:rate(q)}));
    return {geometry:p.geometry, ports, total:`total κ/2π = ${label(r.rates.linewidthMHz)} MHz`,
      each:p.geometry === 'hanger' ? `each way ${ports[0].rate}` : null};
  }
  function portsMarkup(width, data) {
    const W = Math.max(300, Math.round(width)), w = Math.min(W, 640), ox = (W - w) / 2, L = ox + 6, Rx = ox + w - 6, rad = 18;
    const boxes = []; let lines = '', arrows = '', labels = '', mode = '';
    const text = (s, x, y, anchor, id, muted = false) => {
      const tw = textWidth(s), x0 = anchor === 'end' ? x - tw : anchor === 'middle' ? x - tw / 2 : x;
      boxes.push({id, text:plain(s), x0, x1:x0 + tw, y0:y - 0.75 * FONT, y1:y + 0.25 * FONT + (s.includes('_{') ? SUB : 0)});
      labels += `<text x="${r2(x)}" y="${r2(y)}" text-anchor="${anchor}" font-size="${FONT}" fill="var(--${muted ? 'muted' : 'text'})" data-text="${esc(id)}" data-label="${esc(plain(s))}">${svgText(s)}</text>`;
    };
    const dash = loss => loss ? ' stroke-dasharray="5 3"' : '';
    const color = loss => loss ? 'var(--muted)' : 'var(--text)';
    const guide = (x0, x1, y, loss, id, vertical = false) => {
      lines += vertical ? `<path d="M${r2(y - 2.5)} ${r2(x0)}V${r2(x1)}M${r2(y + 2.5)} ${r2(x0)}V${r2(x1)}" stroke="${color(loss)}"${dash(loss)} data-port="${id}"/>`
        : `<path d="M${r2(x0)} ${r2(y - 2.5)}H${r2(x1)}M${r2(x0)} ${r2(y + 2.5)}H${r2(x1)}" stroke="${color(loss)}"${dash(loss)} data-port="${id}"/>`;
    };
    // An arrow along x (or along y when vertical), from a0 to a1 at the cross coordinate c.
    const arrow = (a0, a1, c, loss, id, vertical = false) => {
      const s = Math.sign(a1 - a0), h = 7, P = (a, b) => vertical ? `${r2(b)} ${r2(a)}` : `${r2(a)} ${r2(b)}`;
      arrows += `<path d="M${P(a0, c)}${vertical ? 'V' : 'H'}${r2(a1)}M${P(a1 - s * h, c - 4)}L${P(a1, c)}L${P(a1 - s * h, c + 4)}" stroke="${color(loss)}"${dash(loss)} data-arrow="${id}" data-axis="${vertical ? 'y' : 'x'}" data-from="${r2(a0)}" data-to="${r2(a1)}"/>`;
    };
    const circle = (cx, cy) => {
      mode = `<circle cx="${r2(cx)}" cy="${r2(cy)}" r="${rad}" fill="var(--panel)" stroke="var(--plot-primary)" stroke-width="2"/>` +
        `<text x="${r2(cx)}" y="${r2(cy + 4.5)}" text-anchor="middle" font-size="15" font-style="italic" fill="var(--text)" data-text="mode">a</text>`;
    };
    let height;
    if (data.geometry !== 'hanger') {
      const cx = ox + w / 2, cy = 58, aw = Math.min(70, (cx - rad - L) * 0.55);
      circle(cx, cy);
      const [left, right] = data.ports;
      guide(L, cx - rad, cy, false, left.id);
      arrow(L + 4, L + 4 + aw, cy - 14, false, left.id + '-in'); arrow(L + 4 + aw, L + 4, cy + 14, false, left.id + '-out');
      text(left.name, L, 16, 'start', left.id + '-name'); text(left.temp, L, 31, 'start', left.id + '-temp'); text(left.rate, L, 92, 'start', left.id + '-rate');
      if (right) {
        const loss = !right.accessible;
        guide(cx + rad, Rx, cy, loss, right.id);
        arrow(Rx - 4, Rx - 4 - aw, cy - 14, loss, right.id + '-in'); arrow(Rx - 4 - aw, Rx - 4, cy + 14, loss, right.id + '-out');
        text(right.name, Rx, 16, 'end', right.id + '-name', loss); text(right.temp, Rx, 31, 'end', right.id + '-temp', loss);
        text(right.rate, Rx, 92, 'end', right.id + '-rate', loss);
      }
      text(data.total, ox + w / 2, 116, 'middle', 'total');
      height = 126;
    } else {
      // the loss port rises from the top of the mode, its labels to the right of the stub
      const [left, right, loss] = data.ports, lossWidth = Math.max(...[loss.name, loss.rate, loss.temp].map(textWidth));
      const cx = Math.max(L + 40, Math.min(ox + w / 2, Rx - 22 - lossWidth)), cy = 66, top = 8, wy = 124, aw = Math.min(70, (Rx - L) * 0.22);
      circle(cx, cy);
      guide(top, cy - rad, cx, true, 'loss', true);
      arrow(top, cy - rad - 6, cx - 11, true, 'loss-in', true); arrow(cy - rad - 6, top, cx + 11, true, 'loss-out', true);
      const lx = cx + 20;
      text(loss.name, lx, top + 10, 'start', 'loss-name', true); text(loss.rate, lx, top + 27, 'start', 'loss-rate', true);
      text(loss.temp, lx, top + 44, 'start', 'loss-temp', true);
      // the two legs from the mode down to the waveguide: the mode couples to both directions, kappa_e/2 each
      const a = Math.PI / 3, foot = `M${r2(cx - rad * Math.sin(a / 2))} ${r2(cy + rad * Math.cos(a / 2))}L${r2(cx)} ${wy - 2.5}L${r2(cx + rad * Math.sin(a / 2))} ${r2(cy + rad * Math.cos(a / 2))}`;
      lines += `<path d="${foot}" stroke="var(--text)" data-port="legs"/>`;
      guide(L, Rx, wy, false, 'waveguide');
      arrow(L + 4, L + 4 + aw, wy - 12, false, 'L-in'); arrow(L + 4 + aw, L + 4, wy + 12, false, 'L-out');
      arrow(Rx - 4, Rx - 4 - aw, wy + 12, false, 'R-in'); arrow(Rx - 4 - aw, Rx - 4, wy - 12, false, 'R-out');
      text(left.temp, L, wy - 24, 'start', 'L-temp'); text(right.temp, Rx, wy + 32, 'end', 'R-temp');
      const ew = textWidth(data.each), ex = Math.max(L + ew / 2, Math.min(cx, Rx - textWidth(right.temp) - 10 - ew / 2));
      text(data.each, ex, wy + 32, 'middle', 'each-rate'); text(data.total, ox + w / 2, wy + 54, 'middle', 'total');
      height = wy + 64;
    }
    const summary = data.ports.map(q => `${q.name}: ${plain(q.rate)}, ${plain(q.temp).replace(/^[LR]: /, '')}`).join('; ');
    const svg = `<desc>${esc(summary + '; ' + plain(data.total))}</desc>` +
      `<g class="rs-lines" fill="none" stroke-width="1.25">${lines}</g><g class="rs-arrows" fill="none" stroke-width="1.5" stroke-linecap="round" stroke-linejoin="round">${arrows}</g>` +
      `${mode}<g class="rs-labels" stroke="none" style="font-family:var(--sans)">${labels}</g>`;
    return {svg, width:W, height, boxes};
  }

  StudyLab.register('resonator-scattering', function mount(root, ctx) {
    const model = ctx.model, doc = root.ownerDocument, host = root.closest('[data-kind="lab"]') || root;
    const now = () => performance.now(), started = now(), make = (tag, parent, cls, text) => {
      const e = doc.createElement(tag); if (cls) e.className = cls; if (text) e.textContent = text; if (parent) parent.appendChild(e); return e;
    };
    host.classList.add('resonator-scattering-lab');
    const css = make('style', root);
    css.textContent = `
      .resonator-scattering-lab .lab-plots{display:grid;grid-template-columns:minmax(0,1fr);gap:14px;padding:12px 0}
      .resonator-scattering-lab .rs-panel{min-width:0;border-bottom:1px solid var(--line)}
      .resonator-scattering-lab .study-plot{margin:0;padding:0;overflow-x:auto}
      .resonator-scattering-lab .plot-title,.resonator-scattering-lab .plot-legend{padding:8px 12px}
      .resonator-scattering-lab .rs-key,.resonator-scattering-lab .rs-status,.resonator-scattering-lab .rs-readout-note{font-size:12px;line-height:1.6;overflow-wrap:anywhere;margin:8px 12px}
      .resonator-scattering-lab .rs-status:empty{display:none}
      .resonator-scattering-lab .rs-readout-note{margin:0 0 12px;color:var(--muted)}
      .resonator-scattering-lab .lab-control{min-width:0}
      .resonator-scattering-lab .presets{grid-column:1/-1}
      .resonator-scattering-lab .presets button,.resonator-scattering-lab .model-method p,.resonator-scattering-lab .model-method li,.resonator-scattering-lab .lab-validity>strong{font-size:12px}
      .resonator-scattering-lab .control-label,.resonator-scattering-lab .lab-control small,.resonator-scattering-lab .readout>span{font-size:12px}
      .resonator-scattering-lab .readout-items{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:16px}
      .resonator-scattering-lab .readout strong{font-size:18px;overflow-wrap:anywhere}
      .resonator-scattering-lab [data-current="false"]{opacity:.65}
      .resonator-scattering-lab .model-details dl{display:block}
      .resonator-scattering-lab .model-details dt{margin-top:10px}
      .resonator-scattering-lab .equation-body{overflow-x:auto;max-width:100%;min-width:0}
      .resonator-scattering-lab .model-equations .katex{font-size:20px}
      .resonator-scattering-lab .model-card table{font-size:12px}
      .resonator-scattering-lab .model-equation-note,.resonator-scattering-lab .model-card td small,.resonator-scattering-lab .model-card .block-kind{font-size:12px}
      .resonator-scattering-lab input:focus-visible,.resonator-scattering-lab select:focus-visible,.resonator-scattering-lab figure:focus-visible{outline:2px solid var(--focus);outline-offset:2px}
      .resonator-scattering-lab .legend-item{min-width:0;overflow-wrap:anywhere;display:flex;align-items:center;gap:6px}
      .resonator-scattering-lab .legend-item svg{width:28px;min-width:28px;height:12px;flex-shrink:0}
      .resonator-scattering-lab .rs-overlay text{paint-order:stroke;stroke:var(--panel);stroke-width:3px;stroke-linejoin:round}
      @media(max-width:639px){
        .resonator-scattering-lab .readout-items{grid-template-columns:repeat(2,minmax(0,1fr))}
        .resonator-scattering-lab .model-card table,.resonator-scattering-lab .model-card tbody,.resonator-scattering-lab .model-card tr,.resonator-scattering-lab .model-card td{display:block;width:auto}
        .resonator-scattering-lab .model-card thead{display:none}
        .resonator-scattering-lab .model-card tr{margin:12px 0;border-bottom:1px solid var(--line)}
      }
      @media print{
        .resonator-scattering-lab .lab-plots{display:block}
        .resonator-scattering-lab .rs-panel{break-inside:avoid;page-break-inside:avoid;margin-bottom:16px}
        .resonator-scattering-lab .model-card tr,.resonator-scattering-lab .readout{break-inside:avoid;page-break-inside:avoid}
        .resonator-scattering-lab .study-plot{overflow:visible}
        .resonator-scattering-lab .study-plot>svg{display:block;width:480px!important;min-width:0!important;max-width:100%;height:auto}
      }
    `;
    // Four long card equations break onto two lines; the canonical TeX stays the card's.
    for (const expression of ctx.card.evaluates) {
      const id = expression.derived_at, canonical = expression.tex; let tex;
      if (id === 'eq-m37-add-hanger-amplitudes') tex = '\\begin{gathered}' + canonical.replace(/\\quad /g, '\\\\ ') + '\\end{gathered}';
      if (id === 'eq-m37-add-squeezed-input') tex = '\\begin{gathered}' + canonical.replace('\\qquad ', '\\\\ ') + '\\end{gathered}';
      if (id === 'eq-m37-add-quadrature') tex = '\\begin{aligned}' + canonical.replace('=', '&=').replace('+2\\operatorname', '\\\\ &\\quad+2\\operatorname') + '\\end{aligned}';
      if (id === 'eq-m37-add-squeezing-floor') tex = '\\begin{gathered}' + canonical.replace('\\quad', '\\\\') + '\\end{gathered}';
      const body = tex && host.querySelector('[data-equation-ref="' + id + '"] .equation-body');
      if (body) body.innerHTML = ctx.tex(tex, {display:true});
    }
    const layout = ctx.layout(root), status = make('p', layout.plots, 'rs-status');
    status.setAttribute('role', 'status'); status.setAttribute('aria-live', 'polite');
    const note = make('p', layout.readouts, 'rs-readout-note');
    note.dataset.text = READOUT_NOTE; note.innerHTML = texHTML(ctx, READOUT_NOTE);
    ctx.controls.fromCard(layout.controls);
    let destroyed = false, revision = 0, last = null, frame = null, renderedMesh = null, printing = false;
    const timings = {mountStarted:started, runs:[], resizes:[]}, charts = {}, cleanups = [], keyCache = new Map();
    function setKey(el, source) {
      if (el.dataset.text === source) return;
      if (!keyCache.has(source)) keyCache.set(source, texHTML(ctx, source));
      el.dataset.text = source; el.innerHTML = keyCache.get(source);
    }
    function controls() {
      for (const output of layout.controls.querySelectorAll('output')) output.textContent = output.textContent.replace(/-/g, MINUS);
      for (const a of ctx.card.parameters) {
        const input = layout.controls.querySelector('[id="' + ctx.id + '-' + a.id + '"]');
        if (input && a.type === 'number') input.setAttribute('aria-valuetext', model.format(ctx.state.get(a.id)) + (a.units === 'dimensionless' ? '' : ' ' + a.units));
      }
      const squeeze = layout.controls.querySelector('[id="' + ctx.id + '-squeezeDeg"]');
      if (squeeze) squeeze.disabled = ctx.state.get('zeta') === 0;
    }
    function legendHTML(series) {
      return series.filter(s => s.label).map(s => '<span class="legend-item"><svg viewBox="0 0 28 12" aria-hidden="true"><path d="' +
        (s.marker === 'plus' ? 'M9 6H19M14 1V11' : s.kind === 'scatter' ? 'M10 6h0.01 M18 6h0.01' : 'M1 6H27') + '" fill="none"' + (s.kind === 'scatter' && !s.marker ? ' stroke-linecap="round"' : '') +
        ' stroke="var(--plot-' + s.role + ')" stroke-width="' + (s.marker ? 1.5 : s.kind === 'scatter' ? 5 : Math.min(s.width || 2, 5)) + '"' +
        (s.opacity ? ' stroke-opacity="' + s.opacity + '"' : '') + (s.dash ? ' stroke-dasharray="' + esc(s.dash) + '"' : '') + '/></svg><span>' + esc(s.label) + '</span></span>').join('');
    }
    // Markers: a filled diamond at the probe, a plus at the circle's center.
    function markers(html) {
      let drawn = '';
      html = html.replace(/<g class="plot-series"[^>]*data-series="([^"]+)"[^>]*>.*?<\/g>/g, (group, name) => {
        if (!/-(cursor|center)$/.test(name)) return group;
        drawn += group.replace(/<circle cx="([^"]+)" cy="([^"]+)"[^>]*\/>/g, (_, xs, ys) => {
          const x = Number(xs), y = Number(ys), r = 4;
          return name.endsWith('-center') ? `<path d="M${x - r - 1} ${y}H${x + r + 1}M${x} ${y - r - 1}V${y + r + 1}" fill="none"/>`
            : `<path d="M${x} ${y - r}L${x + r} ${y}L${x} ${y + r}L${x - r} ${y}Z" fill="var(--plot-primary)" stroke="var(--panel)" stroke-width="1"/>`;
        });
        return '';
      });
      return html + drawn;
    }
    function plot(id) {
      const cell = make('section', layout.plots, 'rs-panel'), output = ctx.card.outputs.find(a => a.id === id);
      const figure = make('figure', cell, 'study-plot');
      make('figcaption', figure, 'plot-title', output.title);
      const svg = doc.createElementNS(SVG_NS, 'svg'); figure.appendChild(svg);
      svg.style.width = '100%'; svg.style.minWidth = '300px'; svg.style.height = 'auto';
      svg.setAttribute('role', 'img'); svg.setAttribute('aria-label', output.title); svg.dataset.output = id;
      const legend = id === 'ports' ? null : make('div', figure, 'plot-legend');
      if (legend) { legend.style.fontSize = '12px'; legend.style.flexWrap = 'wrap'; }
      const key = make('p', cell, 'rs-key');
      let series = [], data = null, size = null, resizeFrame = null, overlay = null, drawing = null, opts = null;
      const chart = {svg, figure, cell, key, id, get series(){return series;}, get size(){return size;}, get opts(){return opts;},
        get drawing(){return drawing;}, get overlay(){return overlay;}};
      function draw() {
        const width = printing ? 480 : Math.max(300, Math.round(figure.getBoundingClientRect().width || 300));
        if (id === 'ports') {
          if (!data) return;
          drawing = portsMarkup(width, data); size = {width:drawing.width, height:drawing.height};
          svg.setAttribute('viewBox', '0 0 ' + drawing.width + ' ' + drawing.height); svg.innerHTML = drawing.svg;
        } else {
          size = StudyLab.plotLayout(width, opts);
          if (opts.aspect === 'equal') {
            const extra = size.height - size.bottom;
            size.plotHeight = Math.round(Math.max(200, Math.min(340, size.plotWidth * 0.6)));
            size.bottom = size.top + size.plotHeight; size.height = size.bottom + extra;
            // the widened horizontal axis still gets at least three numbered ticks
            size.xTicks = Math.max(size.xTicks, 5);
          }
          svg.setAttribute('viewBox', '0 0 ' + size.width + ' ' + size.height);
          let html = StudyLab.plotSVG(series, opts, [], ctx.id + '-' + id, size);
          // SVG coordinates keep ASCII signs; visible text gets the mathematical minus.
          html = html.replace(/(<text[^>]*>)([^<]*)/g, (_, a, v) => a + v.replace(/-/g, MINUS));
          html = markers(html);
          for (const s of series) if (s.opacity) html = html.replace('data-series="' + s.id + '"', 'data-series="' + s.id + '" stroke-opacity="' + s.opacity + '"');
          overlay = chart.labels ? chart.labels(size) : null;
          svg.innerHTML = html + (overlay ? overlay.svg : '');
          legend.innerHTML = legendHTML(series);
          legend.style.flexDirection = size.narrow ? 'column' : 'row';
        }
        figure.tabIndex = width > (figure.getBoundingClientRect().width || width) + 1 ? 0 : -1;
      }
      const resize = () => {
        if (destroyed || resizeFrame !== null) return;
        resizeFrame = requestAnimationFrame(() => {
          resizeFrame = null; if (destroyed) return; const t = now();
          const width = printing ? 480 : Math.max(300, Math.round(figure.getBoundingClientRect().width || 300));
          if (!size || size.width !== width) draw(); timings.resizes.push(now() - t);
        });
      };
      const observer = typeof ResizeObserver === 'function' ? new ResizeObserver(resize) : null;
      if (observer) observer.observe(figure); else window.addEventListener('resize', resize);
      Object.assign(chart, {
        redraw:draw,
        update(next, nextOpts) { series = next; opts = nextOpts; draw(); },
        updateDrawing(next) { data = next; draw(); },
        destroy() { observer?.disconnect(); if (resizeFrame !== null) cancelAnimationFrame(resizeFrame); window.removeEventListener('resize', resize); }
      });
      return chart;
    }
    for (const id of PANELS) charts[id] = plot(id);
    function printMode(next) { if (destroyed) return; printing = next; Object.values(charts).forEach(chart => chart.redraw()); }
    const beforePrint = () => printMode(true), afterPrint = () => printMode(false), printMedia = window.matchMedia?.('print');
    const printChange = event => printMode(event.matches);
    window.addEventListener('beforeprint', beforePrint); window.addEventListener('afterprint', afterPrint);
    printMedia?.addEventListener('change', printChange);
    if (printMedia?.matches) printing = true;
    cleanups.push(() => { window.removeEventListener('beforeprint', beforePrint); window.removeEventListener('afterprint', afterPrint); printMedia?.removeEventListener('change', printChange); });

    const line = (id, points, extra = {}) => ({id, kind:'line', points, ...STYLE[id], ...extra});
    const mark = (id, points, role = 'primary') => ({id, role, kind:'scatter', width:1.5, points});
    const options = (id, x, y, extra = {}) => ({title:ctx.card.outputs.find(a => a.id === id).title, legend:true,
      x:{label:AXES[id][0], domain:x.slice()}, y:{label:AXES[id][1], domain:y.slice()}, ...extra});
    function phases(rows, field) {
      const out = []; let previous = null;
      for (const row of rows) {
        const v = row[field].value;
        if (v === null) { out.push([row.x, NaN]); previous = null; continue; }
        if (previous !== null && Math.abs(v - previous) > Math.PI) out.push([row.x, NaN]);
        out.push([row.x, v]); previous = v;
      }
      return out;
    }
    // Labels of the reflection plot, in pixels of the drawn frame: prompt over its arrow, radiated beyond the arrow's
    // head away from the center, and center beside its plus where it overlaps neither.
    charts.reflection.labels = size => {
      const r = last && last.phasor; if (!r) return null;
      const d = StudyLab.domains(charts.reflection.series, charts.reflection.opts, size.plotWidth / size.plotHeight);
      const X = x => size.left + size.plotWidth * (x - d.x[0]) / (d.x[1] - d.x[0]), Y = y => size.bottom - size.plotHeight * (y - d.y[0]) / (d.y[1] - d.y[0]);
      const boxes = [], items = [], fx0 = size.left + 2, fx1 = size.left + size.plotWidth - 2, fy0 = size.top + 2, fy1 = size.bottom - 2;
      const box = (s, x, y, anchor) => { const w = textWidth(s), x0 = anchor === 'end' ? x - w : anchor === 'middle' ? x - w / 2 : x; return {x0, x1:x0 + w, y0:y - 9, y1:y + 3}; };
      // the drawn curve and both arrows, sampled in pixels: a label box may not contain any of these points
      const ink = [];
      for (const [x, y] of last.mesh.rows.map(a => a.reflection)) ink.push([X(x), Y(y)]);
      for (const [a, b] of [[[0, 0], r.direct], [r.direct, r.reflection]]) for (let k = 0; k <= 40; k++) ink.push([X(a[0] + (b[0] - a[0]) * k / 40), Y(a[1] + (b[1] - a[1]) * k / 40)]);
      const hit = b => b.x0 < fx0 || b.x1 > fx1 || b.y0 < fy0 || b.y1 > fy1 || boxes.some(o => b.x0 < o.x1 && o.x0 < b.x1 && b.y0 < o.y1 && o.y0 < b.y1) ||
        ink.some(([x, y]) => x > b.x0 - 2 && x < b.x1 + 2 && y > b.y0 - 2 && y < b.y1 + 2);
      const put = (s, x, y, anchor, id, role) => { const b = box(s, x, y, anchor); boxes.push({...b, id}); items.push({s, x, y, anchor, id, role}); };
      const [rx, ry] = r.reflection, [cx, cy] = r.center, px = X(rx), py = Y(ry);
      boxes.push({x0:px - 5, x1:px + 5, y0:py - 5, y1:py + 5, id:'probe'});
      const ux = px - X(cx), uy = py - Y(cy), n = Math.hypot(ux, uy) || 1;
      // outward from the center first (clear of the arrow, which arrives from inside the circle), then a ring of
      // directions turning away from outward, at three distances
      const base = Math.atan2(uy, ux), spots = [];
      for (const d of [12, 22, 36]) for (const k of [0, 1, -1, 2, -2, 3, -3, 4, -4, 5, -5, 6]) {
        const a = base + k * Math.PI / 6, cx0 = Math.cos(a), cy0 = Math.sin(a);
        spots.push([px + d * cx0, py + d * cy0 + (cy0 > 0.5 ? 9 : cy0 < -0.5 ? -2 : 4), cx0 > 0.3 ? 'start' : cx0 < -0.3 ? 'end' : 'middle']);
      }
      // when the circle crowds the head (a small frame), over or under the radiated arrow itself, then a wider ring
      const [hx, hy] = [X(r.direct[0]), Y(r.direct[1])], along = [];
      for (const [f, dy] of [[0.5, -8], [0.5, 18], [0.35, -8], [0.65, -8], [0.35, 18], [0.65, 18]]) along.push([hx + f * (px - hx), hy + f * (py - hy) + dy, 'middle']);
      for (const d of [50, 64]) for (const k of [0, 1, -1, 2, -2, 3, -3, 4, -4, 5, -5, 6]) {
        const a = base + k * Math.PI / 6;
        along.push([px + d * Math.cos(a), py + d * Math.sin(a) + 4, 'middle']);
      }
      for (const [x, y, anchor] of [...spots, ...along]) if (!hit(box('radiated', x, y, anchor))) { put('radiated', x, y, anchor, 'radiated', 'accent'); break; }
      if (r.direct[0] !== 0) {
        // over or under the prompt arrow, nearest its middle first
        for (const [f, dy] of [[0.5, -8], [0.5, 18], [0.3, -8], [0.7, -8], [0.3, 18], [0.7, 18]]) {
          const mx = X(0) + f * (X(1) - X(0));
          if (!hit(box('prompt', mx, Y(0) + dy, 'middle'))) { put('prompt', mx, Y(0) + dy, 'middle', 'prompt', 'secondary'); break; }
        }
      }
      const ox = X(cx), oy = Y(cy), rp = Math.abs(X(cx + r.radius) - ox);
      const inside = b => [[b.x0, b.y0], [b.x1, b.y0], [b.x0, b.y1], [b.x1, b.y1]].every(([x, y]) => Math.hypot(x - ox, y - oy) < rp - 4);
      for (const [dx, dy, anchor] of [[7, 17, 'start'], [-7, 17, 'end'], [7, -9, 'start'], [-7, -9, 'end']]) {
        const b = box('center', ox + dx, oy + dy, anchor);
        if (inside(b) && !hit(b)) { put('center', ox + dx, oy + dy, anchor, 'center', 'reference'); break; }
      }
      const svg = '<g class="rs-overlay">' + items.map(t => `<text x="${r2(t.x)}" y="${r2(t.y)}" text-anchor="${t.anchor}" font-size="${FONT}" fill="var(--plot-${t.role})" data-text="${t.id}">${t.s}</text>`).join('') + '</g>';
      return {svg, items, boxes, domain:d};
    };
    // Direct labels on the occupation plot's reference lines: the input occupation at the left end, the other ports'
    // at the right end, each just above its line (below it when the line runs along the top of the frame).
    charts.thermal.labels = size => {
      const rows = last && last.mesh.rows; if (!rows) return null;
      const d = StudyLab.domains(charts.thermal.series, charts.thermal.opts, size.plotWidth / size.plotHeight);
      const Y = y => size.bottom - size.plotHeight * (y - d.y[0]) / (d.y[1] - d.y[0]), items = [];
      const tag = (s, value, x, anchor, id, role) => { const y = Y(value); items.push({s, x, y:y - 17 < size.top ? y + 15 : y - 6, anchor, id, role}); };
      tag('n_{in}', rows[0].nIn, size.left + 6, 'start', 'n-in', 'input');
      if (last.params.geometry !== 'one-port') tag('n_{other}', rows.at(-1).nOther, size.left + size.plotWidth - 6, 'end', 'n-other', 'bound');
      const svg = '<g class="rs-overlay">' + items.map(t => `<text x="${r2(t.x)}" y="${r2(t.y)}" text-anchor="${t.anchor}" font-size="${FONT}" fill="var(--plot-${t.role})" data-text="${t.id}">${svgText(t.s)}</text>`).join('') + '</g>';
      return {svg, items};
    };
    function draw(r) {
      const rows = r.mesh.rows, c = r.cursor, n = r.noise, p = r.params, cursorMoved = !last || last.params.cursorDelta !== p.cursorDelta;
      charts.ports.updateDrawing(portsData(model, r)); setKey(charts.ports.key, KEYS.ports);
      if (renderedMesh !== r.mesh || cursorMoved) {
        charts.powers.update([line('R', rows.map(a => [a.x, a.R])), line('T', rows.map(a => [a.x, a.T])), line('A', rows.map(a => [a.x, a.A])),
          mark('power-cursor', [[p.cursorDelta, c.R], [p.cursorDelta, c.T], [p.cursorDelta, c.A]])], options('powers', model.FRAMES.powers.x, model.FRAMES.powers.y));
        const two = r.rates.accessible > 1;
        charts.phase.update([line('r-phase', phases(rows, 'phaseR')), ...(two ? [line('t-phase', phases(rows, 'phaseT'))] : []),
          mark('phase-cursor', [c.phaseR.value, two ? c.phaseT.value : null].filter(v => v !== null).map(v => [p.cursorDelta, v]))],
          options('phase', model.FRAMES.phase.x, model.FRAMES.phase.y));
        const f = r.phasor;
        charts.reflection.update([line('reflection', rows.map(a => a.reflection)),
          {id:'prompt', kind:'arrows', ...STYLE.prompt, points:f.direct[0] !== 0 ? [[0, 0, ...f.direct]] : [], ...(f.direct[0] !== 0 ? {} : {label:''})},
          {id:'radiated', kind:'arrows', ...STYLE.radiated, points:[[...f.direct, ...f.reflection]]},
          {...mark('circle-center', [f.center], 'reference'), label:'Circle center', marker:'plus'}, mark('reflection-cursor', [c.reflection])],
          options('reflection', model.FRAMES.reflection.x, model.FRAMES.reflection.y, {aspect:'equal'}));
        const one = p.geometry === 'one-port';
        charts.thermal.update([line('N-out', rows.map(a => [a.x, a.thermalN])), line('n-in', rows.map(a => [a.x, a.nIn])),
          ...(one ? [] : [line('n-other', rows.map(a => [a.x, a.nOther]))]), mark('thermal-cursor', [[p.cursorDelta, r.occupations.returned]])],
          options('thermal', model.FRAMES.thermal.x, [0, r.mesh.top]));
        setKey(charts.powers.key, KEYS.powers); setKey(charts.phase.key, KEYS.phase);
        setKey(charts.reflection.key, p.geometry === 'hanger' ? KEYS['reflection-hanger'] : KEYS.reflection);
        setKey(charts.thermal.key, one ? KEYS['thermal-one-port'] : KEYS.thermal);
      }
      const R = r.ellipses.radius, t = p.readoutDeg * Math.PI / 180, u = [Math.cos(t), Math.sin(t)], v = [-u[1], u[0]];
      const h = Math.sqrt(Math.max(0, n.value)), b = 0.12 * R, far = 4 * R;
      const at = (s, q) => [s * u[0] + q * v[0], s * u[1] + q * v[1]];
      charts.quadrature.update([
        line('vacuum', Array.from({length:model.ELLIPSE_POINTS}, (_, i) => { const a = 2 * Math.PI * i / (model.ELLIPSE_POINTS - 1); return [Math.cos(a), Math.sin(a)]; })),
        line('input-ellipse', r.ellipses.input.points), line('returned-ellipse', r.ellipses.output.points),
        line('readout', [at(-far, 0), at(far, 0)]), line('shadow', [at(h, -b), at(h, b), [NaN, NaN], at(-h, -b), at(-h, b)])],
        options('quadrature', [-R, R], [-R, R], {aspect:'equal'}));
      setKey(charts.quadrature.key, KEYS.quadrature);
      renderedMesh = r.mesh;
    }
    function statusText(r) {
      const parts = [];
      if (r.cursor.phaseR.value === null) parts.push('Reflection phase undefined at the probe: ' + REASONS[r.cursor.phaseR.reason] + '.');
      if (r.rates.accessible > 1 && r.cursor.phaseT.value === null) parts.push('Transmission phase undefined at the probe: ' + REASONS[r.cursor.phaseT.reason] + '.');
      return parts.join(' ');
    }
    function invalidate() {
      host.dataset.computation = 'pending'; host.setAttribute('aria-busy', 'true');
      layout.plots.dataset.current = 'false'; layout.readouts.dataset.current = 'false';
      for (const el of layout.readouts.querySelectorAll('.readout strong')) el.textContent = 'Pending';
      status.textContent = 'Updating...';
    }
    function schedule() {
      if (destroyed) return;
      const begin = now(), rev = ++revision, p = ctx.state.all();
      invalidate(); controls();
      const run = {revision:rev, params:{...p}, started:begin, acknowledgment:now() - begin, chunks:[], outcome:'pending'};
      timings.runs.push(run);
      if (frame !== null) cancelAnimationFrame(frame);
      frame = requestAnimationFrame(() => {
        frame = null; if (destroyed || rev !== revision) { run.outcome = 'superseded'; return; }
        const callback = now(); let r;
        try {
          let t = now(); r = model.compute(p, last); run.model = now() - t; run.chunks.push(run.model);
          if (destroyed || rev !== revision || r.key !== model.key(ctx.state.all())) { run.outcome = 'superseded'; return; }
          const previous = last; last = r;
          t = now();
          try { draw(r); } catch (error) { last = previous; throw error; }
          run.render = now() - t; run.chunks.push(run.render);
          t = now(); ctx.readouts(layout.readouts, r.readouts);
          layout.readouts.querySelectorAll('.readout').forEach((el, i) => { el.id = r.readouts[i].id; el.dataset.label = r.readouts[i].label; });
          run.readouts = now() - t; run.chunks.push(run.readouts);
          host.dataset.computation = 'complete'; host.dataset.resultKey = r.key;
          host.setAttribute('aria-busy', 'false'); layout.plots.dataset.current = 'true'; layout.readouts.dataset.current = 'true';
          status.textContent = statusText(r);
          ctx.warn(layout.notes, null);
          t = now(); host.getBoundingClientRect(); run.layout = now() - t; run.chunks.push(run.layout);
          run.outcome = 'complete'; run.callback = now() - callback; run.computeToPublish = now() - begin;
          requestAnimationFrame(() => { if (!destroyed && revision === rev) { run.throughFrame = now() - begin; run.frameCurrent = true; } else run.frameCurrent = false; });
        } catch (error) {
          if (destroyed || rev !== revision) { run.outcome = 'superseded'; return; }
          host.dataset.computation = 'rejected'; host.setAttribute('aria-busy', 'false');
          status.textContent = 'Setting unavailable: ' + error.message + '.';
          for (const el of layout.readouts.querySelectorAll('.readout strong')) el.textContent = 'Unavailable';
          ctx.warn(layout.notes, status.textContent); run.outcome = 'rejected'; run.callback = now() - callback;
        }
      });
    }
    cleanups.push(ctx.state.onChange(schedule)); schedule(); timings.mountSetup = now() - started;
    return {charts, layout, status, note, timings, get last(){return last;}, get revision(){return revision;},
      destroy(){destroyed = true; revision++; if (frame !== null) cancelAnimationFrame(frame); cleanups.forEach(fn => fn()); Object.values(charts).forEach(chart => chart.destroy());}};
  });
})();

}).call(window);
