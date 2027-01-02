'use strict';
(() => {
const $ = id => document.getElementById(id);
const show = (name, value) => { $(name).textContent = value; };
const fix = (x, n=5) => x.toFixed(n).replace(/^-/, '−');
const {abs, cos, cosh, exp, expm1, log, max, min, PI, sin, sqrt} = Math;
const tau = PI * 2;
const palette = ['#08645d', '#b15426', '#7558a1'];
function selected(id) {
  return $(id).querySelector('[aria-pressed="true"]').dataset.value;
}
function choose(id, value) {
  for (const b of $(id).querySelectorAll('button')) {
    b.setAttribute('aria-pressed', String(b.dataset.value === String(value)));
  }
}
function connect(id, update) {
  $(id).addEventListener('click', event => {
    const button = event.target.closest('button');
    if (!button) return;
    choose(id, button.dataset.value);
    update();
  });
}
function inputs(ids, update) {
  for (const id of ids) $(id).addEventListener('input', update);
}
function row(values) {
  return '<tr>' + values.map(value => '<td>' + value + '</td>').join('') + '</tr>';
}

// All axes and plotted values have physical labels. A marker samples the same
// function used for drawing the line, without interpolation between pixels.
function plot(id, {xmax=1, ymin=0, ymax=1, xlabel, ylabel, series, probe, aria, ticks=4, pin}) {
  const box = $(id);
  const W = max(300, Math.round(box.getBoundingClientRect().width) || 500);
  const H = W < 450 ? 216 : 242;
  const left=49, right=W-14, top=30, bottom=H-42;
  const X = x => left + x/xmax*(right-left);
  const Y = y => bottom - (y-ymin)/(ymax-ymin)*(bottom-top);
  const label = (x,y,s,align='start',color='#506368') =>
    '<text x="'+x+'" y="'+y+'" text-anchor="'+align+'" fill="'+color+'">'+s+'</text>';
  const points = (x1,y1,x2,y2,stroke,dash='') => '<line x1="'+x1+'" x2="'+x2+'" y1="'+y1+'" y2="'+y2+'" stroke="'+stroke+'" stroke-dasharray="'+dash+'"/>';
  const mark = (x,y,r,c) => '<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="'+c+'" stroke="white" stroke-width="1.5"/>';
  let svg = '<svg viewBox="0 0 '+W+' '+H+'" role="img" aria-label="'+aria+'">';
  svg += label(left,15,ylabel,'start','#133645');
  for (let j=0; j<=4; j++) {
    const v=ymin+j*(ymax-ymin)/4;
    svg+=points(left,Y(v),right,Y(v), j ? '#dbe2dd' : '#9aada9');
    svg+=label(left-8,Y(v)+4,Number(v.toFixed(4)),'end');
  }
  for (let j=0; j<=ticks; j++) {
    const x=j*xmax/ticks;
    svg+=label(X(x),bottom+18,Number(x.toFixed(3)),'middle');
  }
  svg+=label((left+right)/2,H-3,xlabel,'middle');
  if (pin) {
    svg+=points(X(pin[0]),top,X(pin[0]),bottom,'#ac7939','3 3');
    svg+=label(X(pin[0])+4,top-5,pin[1],'start','#915a25');
  }
  if (probe!==undefined) svg+=points(X(probe),top,X(probe),bottom,'#6a7778','4 3');
  series.forEach((s,j) => {
    const color=s.color || palette[j];
    let path='';
    if(s.bins){
      for (let i=0; i<s.bins.length; i++) {
        const x1=X(i*xmax/s.bins.length), x2=X((i+1)*xmax/s.bins.length);
        path+=(i?'L':'M')+x1.toFixed(2)+' '+Y(s.bins[i]).toFixed(2)+'H'+x2.toFixed(2);
      }
    }else{
      for (let i=0; i<=400; i++) {
        const t=i*xmax/400;
        path+=(i ? 'L' : 'M') + X(t).toFixed(2)+' '+Y(s.f(t)).toFixed(2);
      }
    }
    svg+='<path d="'+path+'" fill="none" stroke="'+color+'" stroke-width="'+(s.width||2.4)+'" stroke-linejoin="round" stroke-dasharray="'+(s.dash||'')+'"/>';
    if (probe!==undefined) svg+=mark(X(probe),Y(s.f(probe)),4.4,color);
  });
  box.innerHTML=svg+'</svg>';
}

// The two dark disks use one linear scale in areal radius. The rings outside
// each boundary are guides to scale, without any ray-tracing interpretation.
function horizons(radius) {
  const canvas=$('orbits'), ctx=canvas.getContext('2d');
  if (!ctx) return;
  const w=1200, h=492;
  if (canvas.width!==w) {canvas.width=w; canvas.height=h;}
  ctx.clearRect(0,0,w,h);
  let seed=127;
  const rand=()=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)/4294967296);
  for(let i=0;i<1300;i++) {
    const x=w*rand(), y=h*rand();
    ctx.fillStyle='rgba(195,232,231,'+(0.1+0.5*rand())*sin(y/h*PI)+')';
    ctx.beginPath(); ctx.arc(x,y,rand()**3*1.65+.4,0,tau); ctx.fill();
  }
  const circle = (r,color,width,start=0,end=tau) => {
    ctx.strokeStyle=color; ctx.lineWidth=width; ctx.beginPath();
    ctx.arc(0,0,r,start,end); ctx.stroke();
  };
  ctx.save();
  ctx.strokeStyle='#c2dfdf42';ctx.lineWidth=1.5;ctx.setLineDash([5,12]);
  ctx.beginPath();ctx.moveTo(20,h/2);ctx.lineTo(w-20,h/2);ctx.stroke();ctx.restore();
  radius.forEach((rh, i) => {
    const r=102*rh, bright=i?'#9cf4e8':'#ffce87';
    const hue=i?'86,221,214':'255,164,68';
    ctx.save();ctx.translate(w*(i ? .75 : .25),h/2);
    for(let k=1;k<=4;k++)circle(51*k,'#afdbde45',1.25);
    for(let k=0;k<120;k++){
      const a=tau*k/120, a1=k%10?211:207, a2=k%10?215:221;
      ctx.strokeStyle=k%10?'#accace59':'#d7eae884';ctx.lineWidth=k%10?1.2:2;
      ctx.beginPath();ctx.moveTo(cos(a)*a1,sin(a)*a1);ctx.lineTo(cos(a)*a2,sin(a)*a2);ctx.stroke();
    }
    const glow=ctx.createRadialGradient(0,0,max(0,r-1),0,0,r+116);
    for (const [stop,alpha] of [[0,.94],[.03,.76],[.105,.4],[.23,.2],[.54,.06],[1,0]]) {
      glow.addColorStop(stop,'rgba('+hue+','+alpha+')');
    }
    ctx.fillStyle=glow;ctx.fillRect(-325,-315,650,630);
    for(let j=0;j<90;j++) {
      const a=tau*rand(), x=r+rand()**3*47+4;
      circle(x,'rgba('+hue+','+(.06+.36*rand())+')',.3+rand()*1.6,a,a+.12+rand()*.84);
    }
    ctx.fillStyle='#031017';ctx.beginPath();ctx.arc(0,0,r,0,tau);ctx.fill();
    const aura=ctx.createRadialGradient(0,0,r*.5,0,0,r);
    aura.addColorStop(0,'rgba('+hue+',0)');aura.addColorStop(.85,'rgba('+hue+',.026)');aura.addColorStop(1,'rgba('+hue+',.36)');
    ctx.fillStyle=aura;ctx.fill();circle(r,bright,3.8);
    circle(r+1,'#fff8dd',2.4,i?2.54:-1.55,i?4.7:.6);
    circle(r+7,'rgba('+hue+',.5)',1.3);
    ctx.restore();
  });
  canvas.setAttribute('aria-label','Areal radii in units of M. Reissner–Nordström '+fix(radius[0],4)+', Kaluza–Klein '+fix(radius[1],4)+'.');
}

function orbit(q) {
  const delta=sqrt(1-q*q);
  const rc=(3+sqrt(9-8*q*q))/2;
  const u=1-2*q*q/(rc*rc), omega=sqrt((1+u)/6)/rc;
  return {delta, u, omega, lambda:omega*sqrt(u), gap:3*(1-u)**2/(16*(2-u))};
}
function pair() {
  const q=Number($('q').value), {delta,u,omega,lambda,gap}=orbit(q);
  const radii=[1+delta,2*sqrt(delta)];
  horizons(radii);
  show('q-value',fix(q,3));show('field-charge',fix(q,3));
  radii.forEach((r,i)=>{
    show('area'+(i+1),fix(4*PI*r*r,3));
    show('temp'+(i+1),fix(delta/(r*r*tau),5));
  });
  show('product',fix(delta/2,5));
  show('freq',fix(omega));show('damping',fix(lambda));show('ratio',fix(u));
  show('orbit-ts',fix((1+u)*sqrt(2*u-1)/(12*sqrt(3)*omega)));
  const scalar=selected('probe')==='scalar';
  show('gap', fix(scalar?0:gap,8));
  plot('split-chart',{xmin:0,xmax:1,ymax:.032,xlabel:'Charge ratio  |Q| / M',ylabel:'Δe₂ / Uc',probe:q,
    series:[{f:t=>scalar ? 0 : orbit(t).gap, color:palette[scalar?0:1]}],
    aria:scalar?'Scalar energy difference is zero for every charge.':'The test Maxwell splitting rises with charge from zero.'});
  show('probe-answer',q===0?'At zero charge the two representatives coincide. Both probes agree.':
    scalar?'The scalar gap vanishes. The common poles leave two different areas possible even at nonzero charge.':
    'The leading spacings still agree. The first field-dependent correction separates the pair by '+fix(gap*omega**2,8)+' in the scaled energy coefficient e₂.');
}
for(const id of ['q','field-q']) $(id).addEventListener('input',()=>{
  $('q').value=$('field-q').value=$(id).value; pair();
});
for(const button of document.querySelectorAll('[data-q]')) button.onclick=()=>{
  $('q').value=$('field-q').value=button.dataset.q;pair();
};
connect('probe',pair);

const steps=[
  ['Isolate the outgoing poles','ωℓⱼ = L Ωc − i (j + ½) λc + Oⱼ(1/L)',
   'Hold the overtone j fixed and send the angular degree ℓ to infinity. The tilted radial operator isolates one simple pole near each scaled oscillator level. The proof uses the coefficients to every order.',
   'lem-isolate','Lemma 2'],
  ['Recover the barrier actions','Σₘ ℏ²ᵐ J₂ₘ(Eⱼ(ℏ)) = iπℏ (j + ½)',
   'At each order, the dependence on j separates the derivatives of the different actions at the barrier top. The complete expansions determine local analytic functions, which can be continued toward zero energy.',
   'prop-actions','Proposition 3'],
  ['Take the two endpoint limits','J₂ₘ(0⁺) = Kₘ / 2 + C₂ₘ   for m ≥ 1',
   'The classical action J₀ yields the length C∞. Each higher action has an extra universal term from the receding outer turning point. Subtract it to recover the static trace coefficients Kₘ.',
   'act-limits','Proposition 4'],
  ['Identify a finite-parameter function','aₛ(L) = 𝒟(L)²',
   'The coefficients determine the Taylor series of an analytic Volterra kernel. Continuation and a Laplace integral then fix the inverse transmission on a displaced static contour. Its square root is normalized at large L.',
   'st-uniqueness','Theorem 2'],
  ['Use the constant scalar monopole','ℬ = 2πα C∞^(2α) / aₛ(α)',
   'Here α = (D − 3)/2. At this angular parameter the regular static scalar is constant. Comparing its horizon value and its growth at infinity supplies ℬ. The same function at larger angular parameters gives all static transfers.',
   'eq-mainformula','Equation (8)']
];
function proofStep(){
  const index=Number(selected('steps')), item=steps[index];
  show('step-title',item[0]);show('step-math',item[1]);show('step-prose',item[2]);
  $('step-link').href='letter.html#'+item[3];show('step-link',item[4]+' →');
  show('step-next',index===4?'Start again ↺':'Next step →');
}
connect('steps',proofStep);
$('step-next').onclick=()=>{choose('steps',(Number(selected('steps'))+1)%5);proofStep();};
function magnetic(){
  const [gamma,,gx,twice,as,,geom]=examples.magnetic[Number(selected('mag-choice'))];
  show('mag-length',fix(twice,7));show('mag-det',fix(PI*twice/(2*as),7));show('mag-geom',fix(geom,7));
  show('mag-chi',fix((1-6*gx)/(1-2*gx),4));
  const modes=examples.modes[gamma] || [];
  $('higher-modes').hidden=!modes.length;
  $('higher-values').innerHTML=modes.map(([n,v,e])=>row([n+'/2',fix(v,12),e.toExponential(2)])).join('');
  show('mag-note', (gamma===0?'At zero coupling aₛ(½) = π/2. Both formulas agree.':
    'The geometric product is '+fix(100*(geom/twice-1),3)+'% above the length estimate. The static determinant corrects it.')+
    (gx>1/6?' At γ = 7 this is a neutral-scalar test of the geometry. The magnetic field loses hyperbolicity near the horizon.':''));
}
connect('mag-choice',magnetic);

// The same bisection works for either sign of a continuous endpoint function.
function zero(f,a,b) {
  const sign=Math.sign(f(a));
  if (sign===Math.sign(f(b))) throw new Error('Stationary point is outside its bracket');
  for(let i=0;i<80;i++) {
    const x=(a+b)/2;
    if (Math.sign(f(x))===sign) a=x;
    else b=x;
  }
  return (a+b)/2;
}
function family(k, signed=-.5) {
  if(k==='unique'){
    const profile=x=>(x*x-1)/(x*(x+2)**3);
    const xc=zero(x=>x**3-x*x-2*x-1,1,5);
    return [{b:3,area:sqrt(27),uc:profile(xc),sigma:Math.acosh(xc),U:s=>profile(cosh(s))}];
  }
  const lengths=k===55?[6,7,8]:k===84?[8,9,10]:[1,2,signed].sort((a,b)=>a-b);
  return lengths.flatMap((b,i)=>{
    if(i>0 && lengths[i-1]===b)return [];
    const [p,q]=lengths.filter((a,j)=>j!==i);
    if(p+q<=0)return [];
    const add=(p+q)**2/2, sub=(p-q)**2/2;
    const profile=x=>x<=1?0:1/(x*x+2*b*x+k+add/(x-1)-sub/(x+1));
    const xc=zero(x=>2*x+2*b-add/(x-1)**2+sub/(x+1)**2,1.00001,50);
    return {b,area:p+q,uc:profile(xc),sigma:Math.acosh(xc),U:s=>profile(cosh(s))};
  });
}
function triple(){
  const key=$('orbit-choice').value, signed=Number($('signed-q').value);
  const k=key==='unique'?key:Number(key), members=family(k,signed);
  const single=k==='unique';
  $('sign-test').hidden=k!==20;
  $('triple-mode').hidden=single;
  if(k===20){
    show('signed-number',fix(signed,2));
    const reason=signed===-1?'For b = 2 the sum 1 + q vanishes, so the horizon area would be zero.':
      signed < -1?'For b = 2 the sum 1 + q is negative. The exchange changes the peak height.':
      signed===1||signed===2?'Two entries coincide and yield the same metric.':
      'All three choices leave a positive sum for the other two entries.';
    show('sign-message',members.length+' distinct metrics. '+reason);
  }
  const mode=single?'profile':selected('triple-mode'), profile=mode==='profile', raw=mode==='raw';
  const unit=members[0], omega=sqrt(unit.uc), xmax=profile?5:.5, probe=xmax*Number($('slice').value)/500;
  const funcs=members.map(member=> x=>{
    if(profile)return member.U(x)/unit.uc;
    if(!raw) return 1;
    if(x===0)return member.area/unit.area;
    return expm1(-tau*member.area*x*omega)/expm1(-tau*unit.area*x*omega);
  });
  const title=profile?'U / Uc':raw?'Raw flux ratio':'Thermal ratio';
  plot('triple-plot',{xmax,ymin:profile||k===20?0:.84,ymax:1,
    xlabel:profile?'Optical coordinate σ':'Frequency  ω / Ωc',ylabel:title,
    series:funcs.map((f,i)=>({f,dash:['','6 3','2 3'][i],width:profile?2.45:2.7})),probe,ticks:5,
    aria:single?'One optical profile with a unique maximum.':
      profile?'Optical profiles with equal maxima at different positions.':
      raw?'Ratios to the first raw flux start below or at one and approach one.':'All thermally divided ratios coincide at one.'});
  show('slice-axis', profile?'Position σ':'Frequency ω / Ωc');show('slice-read',fix(probe,3));show('slice-column',title);
  $('triples').innerHTML=members.map(({b,area},i)=>row(['<span class="swatch" style="--swatch:'+palette[i]+'"></span>'+String(b).replace('-','−'),Number(area.toFixed(5)),fix(1/area),1,fix(funcs[i](probe),5)])).join('');
  show('triple-answer',single?'For H(v) = v(v + 2)³, H(−1) = −1. The peak is at σ = '+fix(unit.sigma,5)+'. This exterior has no scalar partner in the admissible monic quartic family.':
    profile?'The '+(members.length===3?'three':'two')+' peaks have Uc = '+fix(unit.uc,7)+' at σ = '+members.map(m=>fix(m.sigma,3)).join(', ')+'.':
   raw?'Ratios use the b = '+unit.b+' representative as reference at a common degree. The continuous limits at zero frequency are the ratios of horizon areas.':
   'All ratios equal one after each transmission is divided by its own thermal factor. The same relation holds at every angular degree.');
}
connect('triple-mode',triple);inputs(['orbit-choice','slice','signed-q'],triple);
for(const button of document.querySelectorAll('[data-sign]')) button.onclick=()=>{
  $('signed-q').value=button.dataset.sign;triple();
};

// Compute the two spacings and two real corrections from a three-charge seed.
// Only these four numbers cross the boundary to the inverse function.
function cubicForward(m,qs) {
  const station=y=>1+y/(y-2*m)-qs.reduce((s,q)=>s+y/(y+q),0);
  const y=zero(station,2*m+1e-8,100);
  const v=y-m, p=v*v-m*m, H=8*qs.reduce((a,q)=>a*(y+q),1);
  const w=4*p/H, u=w*8*(3*y+qs[0]+qs[1]+qs[2])-4;
  const c=v/sqrt(p), a=8*w*sqrt(p)/u;
  const s=2*c*a-1.25*a*a, t=2*c*a-1.75*a*a;
  const A0=t/4, A2=(6*s-4-u)/2;
  return [sqrt(w),sqrt(u*w),A0+A2/4,A0+9*A2/4];
}
function cubicInverse(om,lam,x,y){
  const u=(lam/om)**2, w=om*om, A2=(y-x)/2, A0=x-A2/4;
  const s=(4+2*A2+u)/6, t=4*A0, Z=7*s-5*t, D=Z*Z-32*(s-t);
  const v=u*Z/(32*w), B=u*sqrt(D)/(8*w), m=B/4;
  const H=r=>(4*(r*r-m*m)+u*(r-v)**2)/w+8*(r-v)**3;
  return {B,v,H,A:2*PI**2*sqrt(H(m)),u};
}
const cubicIds=['cm','cq1','cq2','cq3'];
function cubic(){
  const [m,...qs]=cubicIds.map(id=>{
    const n=Number($(id).value);
    document.querySelector('output[for="'+id+'"]').textContent=fix(n,2);
    return n;
  });
  const both=selected('overtone')==='two', data=cubicForward(m,qs);
  ['c-om','c-lam','c-x','c-y'].forEach((id,i)=>show(id, i===3&&!both?'Hidden':fix(data[i],6)));
  show('c-true',fix(m*4,6));
  if (!both){
    show('c-fit','Need second overtone');show('c-poly','A second real correction is missing.');
    show('c-answer','One observation fixes only A₀ + A₂/4. The two-coefficient interpolation needs another value of N².');
    return;
  }
  const r=cubicInverse(...data);
  show('c-fit',fix(r.B,6));
  show('c-answer','The inverse places the maximum at v = '+fix(r.v,6)+' and gives m = '+fix(r.B/4,6)+' and horizon area '+fix(r.A,4)+'.');
  show('c-poly','H(v) = [4(v² − '+fix((r.B/4)**2,6)+') + '+fix(r.u,6)+'(v − '+fix(r.v,6)+')²] / '+fix(data[0]**2,8)+' + 8(v − '+fix(r.v,6)+')³');
}
inputs(cubicIds,cubic);connect('overtone',cubic);
$('cubic-reset').onclick=()=>{cubicIds.forEach(id=>{$(id).value=$(id).defaultValue;});choose('overtone','two');cubic();};

// Lagrange intercept and derivative at zero, evaluated on nodes 1/L².
// See check_low_degree.py for the independent high-precision computation.
function extrapolate(nodes,values){
  let intercept=0,slope=0;
  nodes.forEach((x,i)=>{
    let term=values[i], weights=0;
    nodes.forEach((y,j)=>{if(i!==j){term*=y/(y-x);weights+=1/y;}});
    intercept+=term;slope-=term*weights;
  });
  return [intercept,slope];
}
function estimate(data,ppm){
  const values=data.values.map((v,i)=>v*(1+ppm*1e-6*data.direction[i]));
  const L=data.degrees.map(n=>n+.5), nodes=L.map(l=>1/l**2);
  const [om,r0]=extrapolate(nodes,L.map((l,i)=>values[i]/l));
  const [,r1]=extrapolate(nodes,L.map((l,i)=>values[i+4]/l));
  const [lam,i0]=extrapolate(nodes,L.map((l,i)=>-2*values[i+8]));
  const q=lam/om,u=q*q,x0=r0/om,x1=r1/om,y0=-i0/om;
  const r=x0-x1-u,s=2*(1-r)/3,t=18*x0-2*x1;
  const C=1-5*t+35*(4*s*t-s*s-t*t)/16, K=5*t-3*s+(35*s*s-70*s*t+15*t*t)/8;
  const delta=(16*q*y0+r*(t+2)-2*C-6*K-2*(r*r-C))/48;
  return q*sqrt(delta)/om;
}
function noise(){
  const ppm=Number($('ppm').value);
  const data=['low','high'].map(tag=>examples.poles[$('model').value+'-'+tag]);
  show('ppm-val',fix(ppm,2)+' ppm');
  const base=data.map(d=>estimate(d,0));
  const shifts=data.map((d,i)=>p=>100*(estimate(d,p)/base[i]-1));
  plot('noise-plot',{xmax:1,ymax:20,xlabel:'Relative perturbation (ppm)',ylabel:'Change in fitted product (%)',
    series:shifts.map((f,i)=>({f,dash:i?'6 3':''})),probe:ppm,
    aria:'Larger degrees amplify the change in the fitted product more strongly than smaller degrees.'});
  $('fits').innerHTML=data.map((d,i)=>row(['<span class="swatch" style="--swatch:'+palette[i]+'"></span>'+d.degrees.join(', '),fix(base[i],8),fix(estimate(d,ppm),8),fix(shifts[i](ppm),3)+'%'])).join('');
  const bias=base.map((v,i)=>abs(v/data[i].truth-1).toExponential(2));
  show('fit-note','True ℬ = '+data[0].truth+'. With zero noise the relative biases are '+bias[0]+' and '+bias[1]+'. The shift compares each new fit with its own unperturbed estimate.');
  $('samples').innerHTML=data.map(d=>d.degrees.map((ell,i)=>row([ell,...[i,i+4,i+8].map(j=>fix(d.values[j],7)+(d.direction[j]>0?' (+)':' (−)'))])).join('')).join('');
}
inputs(['model','ppm'],noise);
for(const button of document.querySelectorAll('[data-ppm]')) button.onclick=()=>{$('ppm').value=button.dataset.ppm;noise();};

function limit(){
  const certificate=selected('smooth')==='cert';
  for(const name of ['ordinary-controls','ordinary-details'])$(name).hidden=certificate;
  for(const name of ['bounds-controls','bounds-details'])$(name).hidden=!certificate;
  if(certificate){
    const j=Number($('interval').value);
    const series=examples.bounds.map((values,i)=>{
      const bins=values.map(x=>x/1e6);
      return {bins,f:()=>bins[j],dash:i?'6 3':''};
    });
    const n=series[0].bins.length;
    plot('limit-plot',{xmax:1,ymin:0,ymax:1,probe:(j+.5)/n,series,
      xlabel:'Photon sphere    ←    w    →    Horizon',ylabel:'Bounds relative to the threshold',
      aria:'Two step curves. The radial bound peaks at interval 134 and the transverse bound at 185. Both stay below one.'});
    show('index-val',j+'  ·  '+fix(j/n,3)+' ≤ w ≤ '+fix((j+1)/n,3));
    show('radial-bound',fix(series[0].bins[j],6));
    show('transverse-bound',fix(series[1].bins[j],6));
    show('conf-b',fix((36/37)**2,6));
    show('limit-answer','Both ratios stay below one on all 200 intervals. The deformed metric agrees with the seed from the photon sphere outward and has the same scalar expansions at every order.');
    return;
  }
  const eps=Number($('epsilon').value), flat=selected('smooth')==='flat';
  const factor=x=>{
    const g=1-x,w=3*g-2;
    const v=flat?(abs(w)<1e-10?0:g*exp(1-1/(w*w))):g*w**8;
    return exp(eps*v);
  };
  show('eps-val',fix(eps,3));
  const values=Array.from({length:501},(_,i)=>factor(i/500));
  const range=max(.02,Math.ceil(50*max(...values.map(t=>abs(t-1))))/50);
  // Center the smaller perturbations but keep the larger analytic example positive.
  const lo=eps>=0?1-range*.1:max(0,1-range*1.1), hi=eps>=0?1+range*1.1:1+range*.1;
  plot('limit-plot',{xmax:1,ymin:lo,ymax:hi,xlabel:'Horizon    ←    x = 1 − g    →    Infinity',ylabel:'R / R₀',
    series:[{f:()=>1,color:'#8b9b9d',width:1.6,dash:'6 3'},{f:factor,color:palette[0]}],pin:[1/3,'Photon sphere'],
    aria:'Ratio of deformed to original radius. It equals one at the photon sphere and tends to one at infinity.'});
  show('conf-b',fix(exp(2*eps),5));
  show('limit-answer',eps===0?'The undeformed metric has ℬ = 1. Change ε to move the horizon area.':
    flat?'All derivatives of the deformation vanish at the photon sphere. Every algebraic order of the scalar expansions agrees with the original.':
    'The deformation vanishes to order eight at the photon sphere. A larger K can hide it to any chosen finite order.');
}
inputs(['epsilon','interval'],limit);connect('smooth',limit);
for(const button of document.querySelectorAll('[data-bound]'))button.onclick=()=>{
  const bounds=examples.bounds[Number(button.dataset.bound)];
  $('interval').value=bounds.indexOf(max(...bounds));limit();
};
function result(){
  const d=Number($('dimension').value), vector=$('vector').checked, radial=$('stress').checked;
  const rigid=$('wec').checked, extra=$('tails').checked;
  $('tail-row').hidden=d!==7||!vector;
  const full=rigid||radial||(vector&&(d<7||extra));
  const title=full?'The entire exterior':vector?'Area and temperature separately':'One product and all static transfers';
  const reason=rigid?'Saturation identifies the Schwarzschild–Tangherlini exterior. The scalar width fixes its scale.':
    radial?'The radial condition ties the radius to the optical potential. The full scalar expansions suffice for uniqueness.':
    full?'The two independent channels fix the exterior metric in proper distance with the clock normalized at infinity.':
    vector?'The horizon data are determined. For the full metric, the higher-dimensional proof still needs the decay or common-zero test.':
    'The scalar determines ℬ in every allowed dimension. The general theorem alone supplies no separate area and temperature.';
  const location=rigid?'cor-rigidity':radial?'prop-scalar-metric':full?'thm-metric':vector?'thm-probes':'thm-main';
  const label=rigid?'Corollary 1':radial?'Proposition 11':full?'Theorem 6':vector?'Theorem 3':'Theorem 1';
  const plus=vector&&d===4?' In four dimensions a complete combined catalogue in bounded damping strips also suffices without labels.':'';
  $('conclusion').innerHTML='<h3>'+title+'</h3><p>'+reason+plus+'</p><a class="arrow" href="letter.html#'+location+'">'+label+' →</a>';
}
inputs(['dimension','vector','stress','wec','tails'],result);
function draw(){pair();triple();noise();limit();}
draw();proofStep();magnetic();cubic();result();
let scheduled=false;
window.addEventListener('resize',()=>{if(!scheduled)requestAnimationFrame(()=>{scheduled=false; draw();});scheduled=true;});
const nav=[...document.querySelectorAll('.chapters a')];
const sections=nav.map(a=>document.querySelector(a.hash));
let lastChapter=-1;
function track(){
  const index=sections.reduce((i,section,j)=>section.getBoundingClientRect().top<=Math.min(190,innerHeight*.32)?j:i,-1);
  if(index===lastChapter)return;
  lastChapter=index;
  nav.forEach((a,i)=>{if(index===i)a.setAttribute('aria-current','location');else a.removeAttribute('aria-current');});
  const rail=nav[0].parentElement;
  if(rail.scrollWidth>rail.clientWidth){
    const active=nav[Math.max(0,index)].getBoundingClientRect(), box=rail.getBoundingClientRect();
    rail.scrollLeft+=active.left-box.left-(box.width-active.width)/2;
  }
}
window.addEventListener('scroll',track,{passive:true});track();
})();

/* Evolvion guide interface */
;(() => {
  if (typeof document === 'undefined' || !document.currentScript || document.getElementById('evg-assets')) return
  const css = document.createElement('link'), js = document.createElement('script')
  css.id = 'evg-assets'
  css.rel = 'stylesheet'
  css.href = 'guide/evolvion.css?v=9af025578d4a'
  js.src = 'guide/evolvion.js?v=9af025578d4a'
  document.head.append(css, js)
})()
/* End Evolvion guide interface */
