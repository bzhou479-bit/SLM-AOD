// AOD chirp phase during the 912 nm setup move. Units: X in mm, t in us, f in MHz (cycles/us), phase in rad.
const VA=0.705, B=30, FC=70, T=763.1, LAM=0.912e-6, MPRE=1/6, WB=6.0, AP=7.5;   // va mm/us, beam 1/e^2 radius 6 mm, aperture half 7.5 mm
const Sm=t=>10*t**3-15*t**4+6*t**5, Sp=t=>30*t*t*(1-t)*(1-t), Spp=t=>60*t*(1-t)*(1-2*t);
const Sint=t=>2.5*t**4-3*t**5+t**6;
const cl=x=>Math.max(0,Math.min(1,x));
const fdev=s=>B*(Sm(cl(s/T))-0.5);                       // MHz, s in us
function Phi(s){const u=s/T;if(u<0)return 2*Math.PI*(-0.5*B*s);if(u>1)return 2*Math.PI*(B*T*(Sint(1)-0.5)+0.5*B*(s-T));return 2*Math.PI*B*T*(Sint(u)-0.5*u)}
// transducer at the left aperture edge X = -AP: sound at X was launched (X+AP)/va ago
const XT=-AP,dl=X=>(X-XT)/VA;
const phiFull=(X,t)=>-(Phi(t-dl(X))-Phi(t));                       // exact, relative to the 70 MHz beam, zero at the transducer
const tiltX=(X,t)=>2*Math.PI*fdev(t)*dl(X);                       // tilt of the RF now at the transducer
const phiX=(X,t)=>phiFull(X,t)-tiltX(X,t);                         // tilt removed
const alpha=t=>{const u=t/T;return (u<0||u>1)?0:B*Sp(u)/T};       // MHz/us
const adot=t=>{const u=t/T;return (u<0||u>1)?0:B*Spp(u)/(T*T)};
const lensX=(X,t)=>-Math.PI*alpha(t)*(X-XT)**2/(VA*VA);
const FAOD=t=>{const a=alpha(t)*1e12;return a>0?VA*VA*1e6/(LAM*a):Infinity};  // m (va in m/s: 705)
const cv=document.getElementById('c'),g=cv.getContext('2d');
const INK='#14161a',MUTE='#6b7078',RULE='#d9dbdf',LAS='#ff4f00',LENS='#2f6f8f',BG='#ffffff',PANEL='#f4f5f7',OK='#0f8a5f';
const F=(w,sz)=>`${w} ${sz}px Inter, "Helvetica Neue", Arial, sans-serif`;
const ease=x=>x<0?0:x>1?1:x*x*(3-2*x);
function text(str,x,y,{sz=26,w=400,c=INK,a='left',al=1}={}){g.globalAlpha=al;g.font=F(w,sz);g.fillStyle=c;g.textAlign=a;g.textBaseline='alphabetic';g.fillText(str,x,y);g.globalAlpha=1}
const T_IN=1.0,T_LBL=1.4,T_MOVE0=3.0,T_MOVE=8.0,T_END=T_MOVE0+T_MOVE,T_SUM=T_END+0.8,T_TOTAL=16;
// real time: includes 12 us before the move and after it so the acoustic fill is visible at the ends
const tOf=s=>s<T_MOVE0?-6:s>T_END?T+26:-6+(s-T_MOVE0)/T_MOVE*(T+32);
let RT=0;
// ---------- 1. crystal face with the acoustic wave ----------
const CR={x:100,y:284,w:340,h:340}, KX=CR.w/(2*AP);
function crystal(t,al){const {x,y,w,h}=CR;g.save();g.globalAlpha=al;
 g.fillStyle=PANEL;g.strokeStyle=INK;g.lineWidth=2;g.beginPath();g.roundRect(x,y,w,h,6);g.fill();
 g.save();g.beginPath();g.roundRect(x+2,y+2,w-4,h-4,5);g.clip();
 const k=18/15,E=25;
 for(let c=0;c<w;c++){const X=-AP+(c+0.5)/KX;
    const dfc=fdev(t-dl(X))-fdev(t);                         // minus the RF now at the transducer
  const psi=2*Math.PI*k*X-RT*6;                          // carrier, travels +X
  // local wavelength stretch (exaggerated): integrate numerically along X
  const v=0.5+0.5*Math.cos(psi+STR[c]);
  const r=dfc>0?255:47,gg=dfc>0?79:111,bb=dfc>0?0:143,aa=Math.min(1,Math.abs(dfc)/1.6);
  g.fillStyle=`rgba(${Math.round(120*(1-aa)+r*aa)},${Math.round(120*(1-aa)+gg*aa)},${Math.round(130*(1-aa)+bb*aa)},${(0.10+0.55*v).toFixed(3)})`;
  g.fillRect(x+c,y,1.2,h)}
 g.restore();
 // beam footprint 1/e^2 (12 mm), seen face-on
 g.strokeStyle=LAS;g.lineWidth=3;g.setLineDash([]);g.beginPath();g.arc(x+w/2,y+h/2,WB*KX,0,7);g.stroke();
 g.fillStyle=INK;g.fillRect(x-16,y,14,h);g.restore();
 g.restore();}
const STR=new Float64Array(CR.w);
function stretch(t){ // exaggerated local wavelength: psi' = 2pi k E * df/FC integrated in X
 const k=18/15,E=25;let acc=0;const dX=1/KX;
 for(let c=0;c<CR.w;c++){const X=-AP+(c+0.5)/KX;const dfc=fdev(t-dl(X))-fdev(t);acc+=2*Math.PI*k*E*dfc/FC*dX;STR[c]=acc}}
function crystalLabels(t,al){const {x,y,w,h}=CR;
 text('AOD crystal, face-on (15 mm aperture)',x-10,y-62,{sz:24,w:500,al});
 text('sound travels → at 705 m/s; circle: 12 mm beam',x-10,y-36,{sz:17,c:MUTE,al});
 text('spacing ×25; blue = RF older than at the transducer',x-10,y-14,{sz:17,c:MUTE,al});
 text('transducer',x-10,y+h+24,{sz:16,c:MUTE,al});
}
// frequency-across-aperture plot under the crystal
const FP_={x:100,y:700,w:340,h:76};
function fplot(t,al){const {x,y,w,h}=FP_,top=0.3,bot=-1.8;const Xp=X=>x+(X+AP)*KX,Yp=v=>y+(top-v)/(top-bot)*h;
 g.save();g.globalAlpha=al;g.strokeStyle=RULE;g.lineWidth=1;g.beginPath();g.moveTo(x,Yp(0));g.lineTo(x+w,Yp(0));g.stroke();
 g.fillStyle='rgba(255,79,0,0.08)';g.fillRect(Xp(-WB),y,2*WB*KX,h);
 g.strokeStyle=LENS;g.lineWidth=3.5;g.beginPath();for(let i=0;i<=200;i++){const X=-AP+2*AP*i/200,v=fdev(t-dl(X))-fdev(t);const p=[Xp(X),Yp(Math.max(bot,Math.min(top,v)))];i?g.lineTo(...p):g.moveTo(...p)}g.stroke();
 g.font=F(400,16);g.fillStyle=MUTE;g.textAlign='right';for(const v of [0,-1.5])g.fillText((v<0?'−':'')+Math.abs(v)+' MHz',x-8,Yp(v)+5);
 g.textAlign='center';for(const X of [-6,0,6])g.fillText(`${X} mm`,Xp(X),y+h+22);g.restore();
 const sl=-alpha(t)/VA;text(`RF in the crystal − RF at the transducer: ${sl<=-0.0005?'−':''}${Math.abs(sl).toFixed(3)} MHz/mm`,x-10,y-14,{sz:18,w:500,c:LENS,al});}
// ---------- 2. wrapped phase map across the beam ----------
const PM={x:580,y:284,s:340};let pmImg=null;
function pmap(t,al){const {x,y,s}=PM;if(!pmImg)pmImg=g.createImageData(s,s);const d=pmImg.data;const sc=2*AP/s,NS=4,CY=2*Math.PI;
 const vv=new Float64Array(s),mm=new Float64Array(s);
 for(let c=0;c<s;c++){let re=0,im=0;for(let k=0;k<NS;k++){const X=-AP+(c+(k+0.5)/NS)*sc,ps=2*Math.PI*phiX(X,t)/CY;re+=Math.cos(ps);im+=Math.sin(ps)}
  re/=NS;im/=NS;mm[c]=Math.hypot(re,im);vv[c]=((Math.atan2(im,re)+2*Math.PI)%(2*Math.PI))/(2*Math.PI)}
 for(let r=0;r<s;r++){const Y=AP-(r+0.5)*sc;for(let c=0;c<s;c++){const X=-AP+(c+0.5)*sc;const I=Math.exp(-2*(X*X+Y*Y)/(WB*WB));
  const m=Math.min(1,I*2.2);const gray=140+105*mm[c]*Math.cos(2*Math.PI*vv[c]);const o=4*(r*s+c);const G=Math.round(255*(1-m)+gray*m);d[o]=G;d[o+1]=G;d[o+2]=G;d[o+3]=255}}
 g.save();g.globalAlpha=al;g.putImageData(pmImg,x,y);g.strokeStyle=LAS;g.lineWidth=2.5;g.beginPath();g.arc(x+s/2,y+s/2,WB/sc,0,7);g.stroke();
 g.strokeStyle=INK;g.lineWidth=1.5;g.strokeRect(x-1,y-1,s+2,s+2);g.restore();
 text('The lens part across the beam',x,y-62,{sz:24,w:500,al});
 text('full phase minus tilt, one fringe = 1 wave (2π)',x,y-36,{sz:17,c:MUTE,al});
 text('fringes along Y only: a cylindrical lens',x,y-14,{sz:17,c:MUTE,al});
 text('X →',x+s,y+s+24,{sz:16,c:MUTE,a:'right',al});
 text('denser fringes = stronger lens',x,y+s+24,{sz:16,c:MUTE,al});}
// ---------- 3. phase profile ----------
const PP={x:1080,y:284,w:760,h:330};//w:780,h:340};
const MIDL=(()=>{const a=[];for(let i=0;i<=240;i++){const X=-AP+2*AP*i/240;a.push(phiX(X,T/2+AP/VA))}return a})();
function pprof(t,al){const {x,w}=PP,y2=PP.y,h2=236,h1=50,y=y2+h2+64;const Xp=X=>x+(X+AP)/(2*AP)*w;
 const A=2200,Y1=v=>y+(A-v)/(2*A)*h1,W=2*Math.PI,lo=-18,hi=1,Y2=v=>y2+(hi-v/W)/(hi-lo)*h2;
 g.save();g.globalAlpha=al;g.font=F(400,15);g.fillStyle=MUTE;g.textAlign='right';
 g.strokeStyle=RULE;g.lineWidth=1;for(const v of [2000,0,-2000]){g.beginPath();g.moveTo(x,Y1(v));g.lineTo(x+w,Y1(v));g.stroke();g.fillText(v,x-8,Y1(v)+5)}
 g.font=F(400,16);for(const v of [0,-5,-10,-15]){g.beginPath();g.moveTo(x,Y2(v*W));g.lineTo(x+w,Y2(v*W));g.stroke();g.fillText(v,x-8,Y2(v*W)+5)}
 g.fillStyle='rgba(255,79,0,0.07)';g.fillRect(Xp(-WB),y2,2*WB*w/(2*AP),h2);
 g.textAlign='center';g.fillStyle=MUTE;for(const X of [-6,0,6])g.fillText(`${X} mm`,Xp(X),y2+h2+22);g.textAlign='left';g.fillText('X',x+w+8,y2+h2+5);
 const pts=fn=>{const p=[];for(let i=0;i<=240;i++){const X=-AP+2*AP*i/240;p.push([Xp(X),fn(X,i)])}return p};
 const line=(p,c,lw,dash)=>{g.strokeStyle=c;g.lineWidth=lw;g.setLineDash(dash);g.beginPath();p.forEach((q,i)=>i?g.lineTo(...q):g.moveTo(...q));g.stroke();g.setLineDash([])};
 // top strip: full phase (muted)
 line(pts(X=>Y1(Math.max(-A,Math.min(A,tiltX(X,t))))),'#c9ccd1',2,[6,5]);line(pts(X=>Y1(Math.max(-A,Math.min(A,phiFull(X,t))))),'#9aa0a8',2.5,[]);
 // main: lens part in waves, highlighted
 line(pts((X,i)=>Y2(Math.max(lo*W,MIDL[i]))),'#9aa0a8',2,[8,6]);
 const P=pts(X=>Y2(Math.max(lo*W,Math.min(hi*W,phiX(X,t)))));
 g.fillStyle='rgba(255,79,0,0.22)';g.beginPath();g.moveTo(Xp(-AP),Y2(0));P.forEach(q=>g.lineTo(...q));g.lineTo(Xp(AP),Y2(0));g.closePath();g.fill();
 line(P,LAS,5,[]);
 g.fillStyle=LAS;g.beginPath();g.arc(Xp(-AP),Y2(phiX(-AP,t)),7,0,7);g.fill();
 g.restore();
 text('full phase incl. tilt (rad, ±2000): the tilt dominates, the lens is invisible at this scale',x,y-10,{sz:15,c:MUTE,al});
 text('Quadratic phase = the AOD lens (waves)',x-40,y2-62,{sz:24,w:600,c:LAS,al});
 text('— full phase minus tilt, now   - - at mid-move (strongest)',x-40,y2-36,{sz:17,w:500,c:LAS,al});
 text('● vertex at the transducer   shaded band: the 12 mm beam',x-40,y2-14,{sz:17,c:MUTE,al});
 const m=0.5*(phiX(WB,t)+phiX(-WB,t))-phiX(0,t);
 text(`sag over the beam (±6 mm): ${(Math.abs(m)/W).toFixed(2)} waves`,x+12,y2+h2-14,{sz:20,w:600,c:LAS,al});}
// ---------- 4. time traces ----------
const TR=[{k:'f',lab:'RF frequency (MHz)',lo:50,hi:90,ticks:[55,70,85],fn:t=>FC+fdev(t),c:INK},
 {k:'a',lab:'Chirp rate α (MHz/µs)',lo:0,hi:0.08,ticks:[0,0.04,0.08],fn:alpha,c:LENS},
 {k:'P',lab:'AOD lens power at P, 1/F_P (D)',lo:0,hi:5.5,ticks:[0,2.5,5],fn:t=>{const Fm=FAOD(t);return isFinite(Fm)?1/(Fm*MPRE*MPRE):0},c:LAS},
 {k:'c',lab:'Coma about the beam center, at 6 mm (rad)',lo:-0.25,hi:0.25,ticks:[-0.2,0,0.2],fn:t=>Math.PI*adot(t)*WB**3/(3*VA**3),c:MUTE}];
const TB={y:872,h:150,w:370,x0:100,gap:70};
function traces(t,al){TR.forEach((q,i)=>{const x=TB.x0+i*(TB.w+TB.gap),y=TB.y,w=TB.w,h=TB.h;const ts=-6,te=T+26;
 const Xp=s=>x+(s-ts)/(te-ts)*w,Yp=v=>y+(q.hi-v)/(q.hi-q.lo)*h;
 g.save();g.globalAlpha=al;g.strokeStyle=RULE;g.lineWidth=1;g.font=F(400,16);g.fillStyle=MUTE;g.textAlign='right';
 for(const v of q.ticks){g.beginPath();g.moveTo(x,Yp(v));g.lineTo(x+w,Yp(v));g.stroke();g.fillText(String(v),x-8,Yp(v)+5)}
 g.textAlign='center';for(const s of [0,T/2,T])g.fillText(`${Math.round(s)} µs`,Xp(s),y+h+22);
 g.strokeStyle='rgba(154,160,168,0.6)';g.lineWidth=2;g.setLineDash([5,6]);g.beginPath();for(let k=0;k<=300;k++){const s=ts+(te-ts)*k/300,p=[Xp(s),Yp(q.fn(s))];k?g.lineTo(...p):g.moveTo(...p)}g.stroke();g.setLineDash([]);
 g.strokeStyle=q.c;g.lineWidth=3.5;g.beginPath();for(let k=0;k<=300;k++){const s=ts+(te-ts)*k/300;if(s>t)break;const p=[Xp(s),Yp(q.fn(s))];k?g.lineTo(...p):g.moveTo(...p)}g.lineTo(Xp(t),Yp(q.fn(t)));g.stroke();
 g.fillStyle=q.c;g.beginPath();g.arc(Xp(t),Yp(q.fn(t)),6,0,7);g.fill();
 g.restore();text(q.lab,x,y-16,{sz:20,w:500,al})});}
function clock(t,al){const tc=Math.max(0,Math.min(T,t));text(`t = ${tc.toFixed(0)} µs`,1840,80,{sz:40,w:500,a:'right',al});
 text(`RF ${(FC+fdev(t)).toFixed(1)} MHz`,1840,114,{sz:20,c:MUTE,a:'right',al});
 g.save();g.globalAlpha=al;g.fillStyle=RULE;g.fillRect(1440,130,400,6);g.fillStyle=LAS;g.fillRect(1440,130,400*tc/T,6);g.restore();}
function readout(t,al){const Fm=FAOD(t);const x=730,y=740;
 text(isFinite(Fm)?`AOD lens now: F_AOD = ${Fm.toFixed(1)} m at the AOD  →  F_P = ${(Fm*MPRE*MPRE*1000).toFixed(0)} mm at P (×1/36)`:'AOD lens now: none (constant RF)',100,820,{sz:22,w:500,al});}
function summary(al){if(al<=0)return;g.save();g.globalAlpha=al;g.fillStyle=PANEL;g.beginPath();g.roundRect(1060,676,800,130,14);g.fill();g.restore();
 text('A chirp turns the AOD into a cylindrical lens, F_AOD = v_a² / (λα)',1084,716,{sz:22,w:500,al});
 text('vertex at the transducer; 16.8 rad (2.7 waves) of sag over the beam; F_P = 205 mm',1084,750,{sz:18,al});
 text('coma (∝ dα/dt) stays below 0.2 rad: the SLM has to cancel the lens term',1084,782,{sz:17,c:MUTE,al});}
window.render=function(s){RT=s;g.fillStyle=BG;g.fillRect(0,0,1920,1080);const aIn=ease(s/T_IN),aL=ease((s-T_LBL)/0.8),t=tOf(s),u=t/T;
 text('The phase an AOD adds during a move: tilt + quadratic',80,80,{sz:44,w:600,al:aIn});
 text(`Setup at 912 nm: G&H AODF 4085, 12 mm beam, min-jerk move over the full 30 MHz band (55 → 85 MHz) in ${T.toFixed(0)} µs`,80,122,{sz:22,c:MUTE,al:aIn});
 stretch(t);crystal(t,aIn);crystalLabels(t,aL);fplot(t,aIn);pmap(t,aIn);pprof(t,aIn);readout(t,aIn);traces(t,aIn);clock(t,ease((s-T_MOVE0+0.6)/0.6));
 let cap;
 if(u<=0)cap='Before the move the RF is constant at 55 MHz: the phase is a pure tilt (beam at one end of the scan), with no curvature.';
 else if(u>=1)cap='After the move the RF is constant at 85 MHz: a pure tilt the other way, no lens.';
 else if(u<0.12||u>0.88)cap='The chirp enters at the transducer and crosses the aperture in 21 µs; the parabola starts there.';
 else if(Math.abs(u-0.5)<0.14)cap='Mid-move: the RF at the transducer crosses 70 MHz (no tilt) at the fastest chirp: strongest lens.';
 else cap='The tilt rotates with the RF; the frequency gradient across the beam adds the curvature on top.';
 if(s<T_SUM)text(cap,80,172,{sz:22,al:aL});summary(ease((s-T_SUM)/0.8));};
window.T_TOTAL=T_TOTAL;
