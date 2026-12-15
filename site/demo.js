'use strict';
const $=id=>document.getElementById(id), data=JSON.parse($('data').textContent);
let idx=2,phi=48,spin=0,tilt=.56,drag=null;
const tau=2*Math.PI, {cos,sin,abs,sqrt,min,max}=Math;
const eta=(modes,t,p)=>modes.reduce((s,[m,n,q])=>s+Number(q)*cos(m*t+n*p),0);
const degrees=t=>t*tau/360;
const leading=c=>c.modes.find(([m,n])=>c.torus?m===1&&n===0:m===2&&n===1);
const canvas=$('surface'),ctx=canvas.getContext('2d');
const texWidth=144,texHeight=88;
let shape;
function prepare(){
  const c=data[idx];shape=[];
  for(let i=0;i<=texWidth;i++){
    let line=[],p=tau*i/texWidth;
    for(let j=0;j<=texHeight;j++){
      const t=tau*j/texHeight,v=eta(c.modes,t,p),r=1+850*v;
      line.push([r*cos(t),r*sin(t),p,v]);
    }
    shape.push(line);
  }
}
function screen(x,y,z){
  let u=x,v=y*sin(tilt)-z*cos(tilt),r=idx===2?-.24:-.32;
  return [650+(u*cos(r)-v*sin(r))*155,422+(v*cos(r)+u*sin(r))*155,y*cos(tilt)+z*sin(tilt)];
}
function project([s,h,p,v]){
  if(idx===2)return screen((2.42+s)*cos(p+spin),(2.42+s)*sin(p+spin),h);
  let a=(p/Math.PI-1)*2.92;
  return screen(a*.94-(s*cos(spin)-h*sin(spin))*.342,a*.342+(s*cos(spin)-h*sin(spin))*.94,s*sin(spin)+h*cos(spin));
}
function surface(){
  ctx.clearRect(0,0,1300,844);
  let points=shape.map(line=>line.map(project)),faces=[];
  for(let i=0;i<texWidth;i++)for(let j=0;j<texHeight;j++){
    const a=points[i][j],b=points[i+1][j],c=points[i+1][j+1],d=points[i][j+1];
    let dx=b[0]-a[0],dy=b[1]-a[1],dz=155*(b[2]-a[2]),ex=d[0]-a[0],ey=d[1]-a[1],ez=155*(d[2]-a[2]);
    let nx=dy*ez-dz*ey,ny=dz*ex-dx*ez,nz=dx*ey-dy*ex;
    if(idx===2&&nz<0)continue;
    let length=Math.hypot(nx,ny,nz)*(nz<0?-1:1);nx/=length;ny/=length;nz/=length;
    let q=(shape[i][j][3]+shape[i+1][j+1][3])/2;
    let z=(a[2]+b[2]+c[2]+d[2])/4;
    const lum=max(0,-.36*nx-.76*ny+.55*nz);
    const spec=Math.pow(max(0,-.26*nx-.47*ny+.842*nz),24),edge=Math.pow(1-nz,2.7);
    let k=.34+.63*lum+z*.044;
    const s=max(0,min(1,.43+q*(idx===0?4400:idx===1?2200:1500)));
    let rgb=[12+48*s,75+139*s,150+90*s].map((base,l)=>Math.round(max(0,min(255,base*k+spec*112+edge*(l===0?56:103)))));
    faces.push([z,a,b,c,d,'rgb('+rgb.join(',')+')',i,j]);
  }
  faces.sort((a,b)=>a[0]-b[0]);
  ctx.lineJoin='round';

  const line=(a,b,col,w)=>{ctx.beginPath();ctx.moveTo(a[0],a[1]);ctx.lineTo(b[0],b[1]);ctx.strokeStyle=col;ctx.lineWidth=w;ctx.stroke()};
  for(const [z,a,b,c,d,color,i,j] of faces){
    ctx.beginPath();ctx.moveTo(a[0],a[1]);ctx.lineTo(b[0],b[1]);ctx.lineTo(c[0],c[1]);ctx.lineTo(d[0],d[1]);ctx.closePath();ctx.fillStyle=color;ctx.fill();ctx.strokeStyle=color;ctx.lineWidth=1.4;ctx.stroke();
    if(i%4===0)line(a,d,'rgba(194,244,255,.34)',1.4);
    if(j%4===0)line(a,b,'rgba(196,244,255,.28)',1.3);
    if(idx!==2&&i===texWidth-1)line(b,c,'#9bdaed',2);
  }
  // Exact selected phase, drawn above the illustration, including the hidden arc.
  const seq=[];for(let j=0;j<=160;j++){
    let t=tau*j/160,p=degrees(phi),r=1+850*eta(data[idx].modes,t,p);
    seq.push(project([r*cos(t),r*sin(t),p,0]));
  }
  function ring(col,w){ctx.beginPath();seq.forEach(([x,y])=>ctx.lineTo(x,y));ctx.closePath();ctx.strokeStyle=col;ctx.lineWidth=w;ctx.stroke()}
  ring('rgba(40,33,19,.42)',10);ring('#ffbe5a',5);
  const [tx,ty]=seq.reduce((a,b)=>a[1]<b[1]?a:b);
  ctx.beginPath();ctx.arc(tx,ty,7,0,tau);ctx.fillStyle='#ffca75';ctx.fill();
  const view=$('locator'),mini=view.getContext('2d');
  mini.clearRect(0,0,view.width,view.height);mini.drawImage(canvas,0,0,view.width,view.height);
}
function trace(){
  let c=data[idx],p=degrees(phi),single=leading(c);
  let h=[120,245,340][idx];
  const x=t=>69+519*t/360,y=v=>130-110*v/h;
  let axes='';
  for(let v of [-h,0,h]){
    axes+='<line x1="69" x2="588" y1="'+y(v)+'" y2="'+y(v)+'" stroke="'+(v===0?'#7097ac':'#c6d7de')+'"/><text x="59" text-anchor="end" y="'+(y(v)+6)+'">'+v+'</text>';
  }
  for(let a of [0,90,180,270,360])axes+='<text x="'+x(a)+'" y="269" text-anchor="middle">'+a+'°</text>';
  $('axes').innerHTML=axes;let full='',ref='',tbl='';
  for(let j=0;j<=360;j++){
    let v=1e6*eta(c.modes,degrees(j),p), w=1e6*eta([single],degrees(j),p);
    full+=(j?'L':'M')+x(j)+' '+y(v);ref+=(j?'L':'M')+x(j)+' '+y(w);
    if(j%45===0)tbl+='<tr><th scope="row">'+j+'°</th><td>'+v.toFixed(4)+'</td><td>'+w.toFixed(4)+'</td></tr>';
  }
  $('complete').setAttribute('d',full);$('single').setAttribute('d',ref);
  $('guide').hidden=!$('helix').checked;$('single').style.visibility=$('helix').checked?'visible':'hidden';
  $('samples').innerHTML=tbl;$('phase').textContent=phi+'°';$('phi').setAttribute('aria-valuetext',phi+' degrees');
  $('pDesc').textContent='Section at '+phi+' degrees. The solid curve uses all '+c.modes.length+' modes. A table follows the plot.';
}
function paint(){
 const c=data[idx];document.querySelectorAll('#cases button').forEach(b=>b.setAttribute('aria-pressed',String(+b.dataset.i===idx)));
 $('setup').textContent=c.setup;$('title').textContent=c.name+' · '+c.modes.length+' modes';$('caseName').textContent=c.name;
 $('fullkey').textContent='All '+c.modes.length+' terms';$('guide').textContent=idx===2?'cos θ only':'cos(2θ + φ) only';
 $('factor').textContent='Over '+c.claim.toLocaleString('en-US')+'×';
 $('lower').textContent=c.lower;$('error').textContent=c.error;
 $('scale').textContent=(idx===2?'One period wrapped into a ring.':'One repeat of a straight cylinder.')+' Log-radius magnified 850×. Drag to rotate.';
 canvas.setAttribute('aria-label',c.name+' trial interface with a gold cross-section at '+phi+' degrees. Illustrative geometry.');
 prepare();surface();trace();
}
for(const btn of document.querySelectorAll('#cases button'))btn.onclick=()=>{idx=Number(btn.dataset.i);spin=0;tilt=.56;paint()};
$('phi').oninput=e=>{phi=Number(e.target.value);trace();surface();canvas.setAttribute('aria-label',data[idx].name+' trial surface. Gold ring at '+phi+' degrees.')};
$('helix').onchange=trace;
$('left').onclick=()=>{spin-=.38;surface()};$('right').onclick=()=>{spin+=.38;surface()};
$('reset').onclick=()=>{spin=0;tilt=.56;surface()};
canvas.onpointerdown=e=>{drag=[e.clientX,e.clientY,spin,tilt];canvas.setPointerCapture(e.pointerId)};
canvas.onpointermove=e=>{if(drag){spin=drag[2]+(e.clientX-drag[0])*.011;tilt=min(1.06,max(.12,drag[3]+(e.clientY-drag[1])*.006));surface()}};
canvas.onlostpointercapture=()=>{drag=null};
$('csv').onclick=()=>{
 const c=data[idx],a=document.createElement('a');
 let blob=new Blob(['m,n,cosine_amplitude\r\n'+c.modes.map(row=>row.join(',')).join('\r\n')+'\r\n'],{type:'text/csv'});
 a.href=URL.createObjectURL(blob);a.download=c.key+'.csv';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),2000);
};
$('copy').onclick=async()=>{try{await navigator.clipboard.writeText($('commands').textContent);$('copyinfo').textContent='Commands copied.'}catch(e){const r=document.createRange();r.selectNodeContents($('commands'));const s=window.getSelection();s.removeAllRanges();s.addRange(r);$('copyinfo').textContent='Commands selected. Use your browser’s Copy command.'}};
// Base-10 to integer on a common exact lattice. No trig or floating-point comparisons here.
function units(x){
 const match=/^(-?)(\d+)(?:\.(\d+))?(?:e([+-]?\d+))?$/.exec(x);
 if(!match)throw Error('Invalid coefficient.');
 let places=48+Number(match[4]||0)-(match[3]||'').length;
 if(places<0||places>60)throw Error('Out of range.');
 return BigInt(match[1]+match[2]+(match[3]||''))*10n**BigInt(places);
}
function gap(c,i){
 const u=10n**48n,R=units(c.r),C=units(c.c),E=units(c.error);
 if(E<=0n||C<=0n||R<=0n||8n*R*R*u*u>27n*E*E*C*C)throw Error('Check the radius and normalization.');
 let terms=new Map(c.modes.map(([m,n,a])=>[m+','+n,units(a)]));
 if(terms.size!==c.modes.length||terms.size!==[12,12,30][i])throw Error('Check the mode inventory.');
 const take=k=>{const a=terms.get(k);if(!(a>0n))throw Error('Principal mode missing.');terms.delete(k);return a};
 const a=take('2,1'),b=take('-3,2'),t=i===2?take('1,0'):0n;
 let budget=E;
 for(let q of terms.values())budget+=q<0n?-q:q;
 // At cos(d)=3/10, sin(d)>9539/10000. Use the two-point lower bound, rounded down.
 const along=i===2?(5n*a+3n*b)*9539n/50000n:b;
 const other=i===2?t-a-b:a-b;
 const diff=(along<other?along:other)-budget;
 if(diff<=BigInt(c.claim)*E)throw Error('The stated factor did not pass.');
 return (diff/E).toString();
}
$('check').onclick=()=>{
 try{
 const proof=data.map((c,i)=>c.name+' ≥ '+gap(c,i)+'×');
 $('answer').textContent='All three comparisons pass using integers. '+proof.join(' · ')+'. Assumes the stated proof bounds.';
 }catch(e){$('answer').textContent='Check failed. '+e.message}
};
paint();
