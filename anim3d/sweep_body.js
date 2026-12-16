const R=V.rows.map(r=>({tau:r[0],f:r[1],Sh:r[2],a:r[3],iFP:r[4],iFh:r[5]}));
const TAU=R.map(r=>r.tau);
const be=20*Math.PI/180,dd=52.5,s0=V.s0,lam=0.912e-3,L3D=47.5+V.s0,PWm=V.slm.W,PHm=V.slm.H,PIX=V.slm.p/1000,pc=(V.fmin+V.fmax)/2;
const Sm=t=>10*t**3-15*t**4+6*t**5;
function interp(xs,ys,x){if(x<=xs[0])return ys[0];const n=xs.length;if(x>=xs[n-1])return ys[n-1];let lo=0,hi=n-1;while(hi-lo>1){const m=(lo+hi)>>1;if(xs[m]<=x)lo=m;else hi=m}const f=(x-xs[lo])/(xs[hi]-xs[lo]);return ys[lo]*(1-f)+ys[hi]*f}
const col=k=>R.map(r=>r[k]);const IFP=col('iFP'),IFH=col('iFh'),RAT=V.on.map(o=>o.ratio),PK=V.on.map(o=>o.peak);
function dec(s){const b=atob(s),u=new Uint8Array(b.length);for(let i=0;i<b.length;i++)u[i]=b.charCodeAt(i);return u}
const MON=V.on.map(o=>dec(o.map)),NG=V.grid.n;
function phi(S){const u=(S-V.g0)/V.dg,i=Math.max(0,Math.min(V.ph.length-2,Math.floor(u))),t=u-i,h=V.dg;const p0=V.ph[i],p1=V.ph[i+1],m0=V.sl[i]*h,m1=V.sl[i+1]*h,t2=t*t,t3=t2*t;return (2*t3-3*t2+1)*p0+(t3-2*t2+t)*m0+(-2*t3+3*t2)*p1+(t3-t2)*m1}
function slope(S){const u=(S-V.g0)/V.dg,i=Math.max(0,Math.min(V.sl.length-2,Math.floor(u))),t=u-i;return V.sl[i]*(1-t)+V.sl[i+1]*t}
const fdev=tau=>30*(Sm(Math.max(0,Math.min(1,tau)))-0.5);
const thetaOf=tau=>0.912e-6*fdev(tau)*1e6*6/705;
const cv=document.getElementById('c'),g=cv.getContext('2d');
const INK='#14161a',MUTE='#6b7078',RULE='#d9dbdf',LAS='#ff4f00',LENS='#2f6f8f',BG='#ffffff',PANEL='#f4f5f7',OK='#0f8a5f';
const F=(w,sz)=>`${w} ${sz}px Inter, "Helvetica Neue", Arial, sans-serif`;
const ease=x=>x<0?0:x>1?1:x*x*(3-2*x);
function text(str,x,y,{sz=26,w=400,c=INK,a='left',al=1}={}){g.globalAlpha=al;g.font=F(w,sz);g.fillStyle=c;g.textAlign=a;g.textBaseline='alphabetic';g.fillText(str,x,y);g.globalAlpha=1}
const T_IN=1.0,T_LBL=1.4,T_MOVE0=3.0,T_MOVE=8.0,T_END=T_MOVE0+T_MOVE,T_SUM=T_END+0.8,T_TOTAL=16;
const tauOf=t=>t<T_MOVE0?0:t>T_END?1:(t-T_MOVE0)/T_MOVE;
const K=6,Y0=560,XP=1060,XS=XP+dd*K;
const M=(x,y)=>[XS+x*K,Y0-y*K];
const nrm=[-Math.cos(be),Math.sin(be)],tg=[Math.sin(be),Math.cos(be)],axR=[-Math.cos(2*be),Math.sin(2*be)];
function geom(tau){const th=thetaOf(tau),s=dd/(Math.cos(th)-Math.sin(th)*Math.tan(be)),yh=s*Math.sin(th),xh=-dd+s*Math.cos(th),Sh=yh/Math.cos(be);
 const u=[Math.cos(th),Math.sin(th)],dn=u[0]*nrm[0]+u[1]*nrm[1];let ur=[u[0]-2*dn*nrm[0],u[1]-2*dn*nrm[1]];
 const del=lam*slope(Sh)/(2*Math.PI),ut=ur[0]*tg[0]+ur[1]*tg[1]+del,un=Math.sqrt(1-ut*ut);const uh=[ut*tg[0]+un*nrm[0],ut*tg[1]+un*nrm[1]];
 return {th,xh,yh,Sh,u,ur,uh,del}}
function band(p0,p1,dir,hw,fill){const q=[-dir[1],dir[0]];g.fillStyle=fill;g.beginPath();const A=M(p0[0]+q[0]*hw,p0[1]+q[1]*hw),B=M(p1[0]+q[0]*hw,p1[1]+q[1]*hw),C=M(p1[0]-q[0]*hw,p1[1]-q[1]*hw),D=M(p0[0]-q[0]*hw,p0[1]-q[1]*hw);g.moveTo(...A);g.lineTo(...B);g.lineTo(...C);g.lineTo(...D);g.closePath();g.fill()}
function lens(cx,cy,ang,half,bw){g.save();g.translate(cx,cy);g.rotate(ang);g.fillStyle='rgba(47,111,143,0.16)';g.strokeStyle=LENS;g.lineWidth=2;g.beginPath();g.moveTo(0,-half);g.quadraticCurveTo(bw,0,0,half);g.quadraticCurveTo(-bw,0,0,-half);g.fill();g.stroke();g.restore()}
let RT=0;
function bench(tau,al,showHolo){g.save();g.globalAlpha=al;const G=geom(tau);
 g.strokeStyle=RULE;g.setLineDash([8,8]);g.lineWidth=2;g.beginPath();g.moveTo(60,Y0);g.lineTo(XS+30,Y0);g.stroke();g.setLineDash([]);
 const ax=150,aw=64,ah=240;g.fillStyle=PANEL;g.strokeStyle=INK;g.lineWidth=2;g.beginPath();g.roundRect(ax-aw/2,Y0-ah/2,aw,ah,6);g.fill();g.stroke();
 g.save();g.beginPath();g.roundRect(ax-aw/2+3,Y0-ah/2+3,aw-6,ah-6,4);g.clip();let phs=-RT*2.2;
 for(let yy=0;yy<ah;yy++){const h=yy/ah,tl=tau-h*0.03;const fl=1+fdev(tl)/70;phs+=fl*2*Math.PI/16;const v=0.5+0.5*Math.cos(phs);g.fillStyle=`rgba(47,111,143,${(0.08+0.5*v).toFixed(3)})`;g.fillRect(ax-aw/2,Y0+ah/2-yy-1,aw,1.2)}
 g.restore();g.fillStyle=INK;g.fillRect(ax-aw/2-4,Y0+ah/2,aw+8,14);
 const l1=430,foc=780,l2=850,f1=l1-ax,f2=XP-l2,sP=Math.tan(G.th)*1,thA=sP*f2/f1,hA=f1*thA,hwA=42,hw=1*K;
 g.fillStyle='rgba(255,79,0,0.22)';
 g.beginPath();g.moveTo(60,Y0-hwA);g.lineTo(ax-aw/2,Y0-hwA);g.lineTo(ax-aw/2,Y0+hwA);g.lineTo(60,Y0+hwA);g.fill();
 g.beginPath();g.moveTo(ax+aw/2,Y0-hwA);g.lineTo(l1,Y0+hA-hwA);g.lineTo(l1,Y0+hA+hwA);g.lineTo(ax+aw/2,Y0+hwA);g.closePath();g.fill();
 g.beginPath();g.moveTo(l1,Y0+hA-hwA);g.lineTo(foc,Y0+hA);g.lineTo(l1,Y0+hA+hwA);g.closePath();g.fill();
 g.beginPath();g.moveTo(foc,Y0+hA);g.lineTo(l2,Y0+hA-hw);g.lineTo(l2,Y0+hA+hw);g.closePath();g.fill();
 g.beginPath();g.moveTo(l2,Y0+hA-hw);g.lineTo(XP,Y0-hw);g.lineTo(XP,Y0+hw);g.lineTo(l2,Y0+hA+hw);g.closePath();g.fill();
 lens(l1,Y0,0,130,14);lens(l2,Y0,0,70,22);
 // drift region to scale
 const P=[-dd,0],H=[G.xh,G.yh];band(P,H,G.u,1,'rgba(255,79,0,0.30)');
 g.strokeStyle=LAS;g.lineWidth=2.5;g.beginPath();g.moveTo(...M(...P));g.lineTo(...M(...H));g.stroke();
 const uo=showHolo?G.uh:G.ur;const L3c=[axR[0]*L3D,axR[1]*L3D];
 const tL=((L3c[0]-H[0])*axR[0]+(L3c[1]-H[1])*axR[1])/(uo[0]*axR[0]+uo[1]*axR[1]);const HL=[H[0]+uo[0]*tL,H[1]+uo[1]*tL];
 band(H,HL,uo,1,'rgba(255,79,0,0.34)');g.strokeStyle=LAS;g.lineWidth=2.5;g.beginPath();g.moveTo(...M(...H));g.lineTo(...M(...HL));const HE=[HL[0]+axR[0]*8,HL[1]+axR[1]*8];g.lineTo(...M(...HE));g.stroke();
 // back extension toward the P* image
 const Q=[-(dd-s0)*axR[0],-(dd-s0)*axR[1]];g.strokeStyle='rgba(255,79,0,0.55)';g.setLineDash([5,5]);g.lineWidth=1.5;const BE=[H[0]-uo[0]*(dd-s0)*0.55,H[1]-uo[1]*(dd-s0)*0.55];g.beginPath();g.moveTo(...M(...H));g.lineTo(...M(...BE));g.stroke();g.setLineDash([]);
 g.strokeStyle=MUTE;g.lineWidth=1;g.setLineDash([3,5]);g.beginPath();g.moveTo(...M(0,0));g.lineTo(...M(axR[0]*L3D*1.12,axR[1]*L3D*1.12));g.stroke();g.setLineDash([]);
 lens(...M(...L3c),Math.atan2(-axR[1],axR[0]),25.4*K,10);
 // SLM panel edge-on (to scale), 15.36 mm long, center at pc
 const a0=[(pc-PWm/2)*Math.cos(be)*Math.tan(be),(pc-PWm/2)*Math.cos(be)],a1=[(pc+PWm/2)*Math.cos(be)*Math.tan(be),(pc+PWm/2)*Math.cos(be)];
 const sAt=S=>[S*Math.sin(be),S*Math.cos(be)];
 g.save();const c0=M(...sAt(pc-PWm/2)),c1=M(...sAt(pc+PWm/2));g.strokeStyle='#2a2d33';g.lineWidth=9;g.beginPath();g.moveTo(c0[0]+6,c0[1]);g.lineTo(c1[0]+6,c1[1]);g.stroke();g.strokeStyle='#9aa0a8';g.lineWidth=3;g.beginPath();g.moveTo(...c0);g.lineTo(...c1);g.stroke();g.restore();
 const e0=M(...sAt(R[0].Sh)),e1=M(...sAt(R[R.length-1].Sh));g.strokeStyle='rgba(15,138,95,0.9)';g.lineWidth=4;g.beginPath();g.moveTo(e0[0]-4,e0[1]);g.lineTo(e1[0]-4,e1[1]);g.stroke();
 g.fillStyle=INK;g.beginPath();g.arc(...M(...P),5,0,7);g.fill();
 g.fillStyle=LAS;g.beginPath();g.arc(...M(-(dd-s0),0),5,0,7);g.fill();
 g.restore();return {G,L3c,HL,Q}}
function labels(al,info){const G=info.G;
 text('AOD',150,Y0-160,{sz:26,w:500,a:'center',al});text('G&H AODF 4085, 12 mm beam',150,Y0-134,{sz:18,c:MUTE,a:'center',al});
 text('T1 · 300 / 50 mm (×1/6)',640,Y0-150,{sz:24,w:500,a:'center',al});text('not to scale',640,Y0-122,{sz:18,c:MUTE,a:'center',al});
 text('P',XP-6,Y0+34,{sz:24,w:500,a:'center',al});text('2 mm beam',XP-22,Y0+58,{sz:18,c:MUTE,a:'right',al});
 const ps=M(-(dd-s0),0);text('P*',ps[0],Y0+34,{sz:24,w:500,c:LAS,a:'center',al});text(`s = ${s0.toFixed(1)} mm`,ps[0]+4,Y0+58,{sz:18,c:MUTE,a:'left',al});
 text(`d = ${dd.toFixed(1)} mm · drift region to scale`,(XP+XS)/2,Y0+96,{sz:18,c:MUTE,a:'center',al});
 text('SLM, 20° in the scan plane',XS+50,Y0-150,{sz:22,w:500,al});text(`${PWm} mm panel, edge-on`,XS+50,Y0-124,{sz:18,c:MUTE,al});text(`green: chirp region ${(R[R.length-1].Sh-R[0].Sh).toFixed(1)} mm`,XS+50,Y0-100,{sz:18,c:OK,al});
 const l3=M(...info.L3c);text('T2 lens 1 (f = 100 mm)',l3[0]+140,l3[1]-70,{sz:22,w:500,al});text(`${L3D.toFixed(1)} mm from SLM, images P*`,l3[0]+140,l3[1]-44,{sz:18,c:MUTE,al});
 text('↖ to L4 (600 mm) and the objective',930,222,{sz:18,c:MUTE,a:'right',al});
 text(`hologram deflection ${(G.del*1e3>=0?'+':'−')+Math.abs(G.del*1e3).toFixed(1)} mrad`,XS+50,Y0-70,{sz:18,c:LAS,w:500,al});}
const SF={x:80,y:730,w:540,h:304};
let faceImg=null;
function slmFace(tau,al){g.save();g.globalAlpha=al;const {x,y,w,h}=SF;
 if(!faceImg){faceImg=g.createImageData(w,h);const row=new Uint8ClampedArray(w*4);
  for(let c=0;c<w;c++){let re=0,im=0;for(let s=0;s<8;s++){const S=pc-PWm/2+(c+(s+0.5)/8)/w*PWm,p=phi(S);re+=Math.cos(p);im+=Math.sin(p)}re/=8;im/=8;const m=Math.hypot(re,im),u=((Math.atan2(im,re)+2*Math.PI)%(2*Math.PI))/(2*Math.PI),v=Math.round(128+(u-0.5)*m*220);row[4*c]=v;row[4*c+1]=v;row[4*c+2]=v;row[4*c+3]=255}
  for(let r=0;r<h;r++)faceImg.data.set(row,r*w*4)}
 g.putImageData(faceImg,x,y);
 const X=S=>x+(S-pc+PWm/2)/PWm*w,Y=yy=>y+h/2-yy/PHm*h;
 g.strokeStyle='rgba(15,138,95,0.95)';g.setLineDash([7,5]);g.lineWidth=2;for(const S of [R[0].Sh,R[R.length-1].Sh]){g.beginPath();g.moveTo(X(S),y);g.lineTo(X(S),y+h);g.stroke()}g.setLineDash([]);
 const Sh=interp(TAU,col('Sh'),tau),a=interp(TAU,col('a'),tau),rx=1/a/PWm*w,ry=1/PHm*h;
 const rg=g.createRadialGradient(X(Sh),Y(0),0,X(Sh),Y(0),rx*1.3);rg.addColorStop(0,'rgba(255,79,0,0.75)');rg.addColorStop(0.6,'rgba(255,79,0,0.35)');rg.addColorStop(1,'rgba(255,79,0,0)');g.fillStyle=rg;g.beginPath();g.ellipse(X(Sh),Y(0),rx*1.3,ry*1.3,0,0,7);g.fill();
 g.strokeStyle=LAS;g.lineWidth=2;g.beginPath();g.ellipse(X(Sh),Y(0),rx,ry,0,0,7);g.stroke();
 g.strokeStyle=INK;g.lineWidth=2;g.strokeRect(x-1,y-1,w+2,h+2);g.restore();
 text(`SLM face to scale, ${V.slm.name}, ${PWm} × ${PHm} mm`,x,y-14,{sz:22,w:500,al});
 g.globalAlpha=al;g.strokeStyle=MUTE;g.lineWidth=1.5;g.beginPath();g.moveTo(X(V.fmin),y+h+12);g.lineTo(X(V.fmax),y+h+12);g.stroke();g.globalAlpha=1;
 text(`wrapped correction phase (carrier not shown) · illuminated ${(V.fmax-V.fmin).toFixed(2)} mm · chirp region ${(R[R.length-1].Sh-R[0].Sh).toFixed(2)} mm`,x,y+h+30,{sz:16,c:MUTE,al});}
function zoom(tau,al){const x=690,y=730,w=460,h=110,n=150,Sh=interp(TAU,col('Sh'),tau),c0=Math.round(Sh/PIX)-n/2,cw=w/n;
 g.save();g.globalAlpha=al;for(let i=0;i<n;i++){const S=(c0+i+0.5)*PIX,p=((phi(S)%(2*Math.PI))+2*Math.PI)%(2*Math.PI),v=Math.round(255*p/(2*Math.PI));g.fillStyle=`rgb(${v},${v},${v})`;g.fillRect(x+i*cw,y,Math.ceil(cw),h)}
 g.strokeStyle=LAS;g.lineWidth=2;g.beginPath();g.moveTo(x+w/2,y-4);g.lineTo(x+w/2,y+h+4);g.stroke();g.strokeStyle=INK;g.strokeRect(x-1,y-1,w+2,h+2);g.restore();
 text(`under the beam center: 150 pixels (${(150*PIX).toFixed(2)} mm)`,x,y-16,{sz:20,w:500,al});
 const sv=Math.abs(slope(Sh)),per=2*Math.PI/Math.max(1e-6,sv);text(sv<1?'local fringe period: > 6 mm (flat at the center)':`local fringe period ${(per*1000).toFixed(0)} µm = ${(per/PIX).toFixed(1)} pixels`,x,y+h+26,{sz:18,c:MUTE,al});
 const iFP=interp(TAU,IFP,tau),iFh=interp(TAU,IFH,tau);
 text(iFP>0.02?`AOD lens at P: F = ${(1000/iFP).toFixed(0)} mm`:'AOD lens at P: none (no chirp)',x,y+h+66,{sz:20,al});
 text(iFh>0.02?`hologram lens under the beam: F = ${(1000/iFh).toFixed(0)} mm`:'hologram lens under the beam: none',x,y+h+94,{sz:20,al});
 text('(cancels the AOD lens after the drift: F_P − z_hit)',x,y+h+120,{sz:16,c:MUTE,al});}
const PB={x:1250,y:770,w:220,h:220};
const C0=[250,249,246],C1=[8,80,65];let heatCv=null;
function plot(tau,al){const {x,y,w,h}=PB,u=tau*(V.on.length-1),i0=Math.min(V.on.length-2,Math.floor(u)),f=u-i0,A0=MON[i0],A1=MON[i0+1];
 if(!heatCv){heatCv=document.createElement('canvas');heatCv.width=NG;heatCv.height=NG}
 const hg=heatCv.getContext('2d'),im=hg.createImageData(NG,NG);
 for(let iz=0;iz<NG;iz++)for(let ix=0;ix<NG;ix++){const k=iz*NG+ix,v=Math.pow((A0[k]*(1-f)+A1[k]*f)/255,0.8),j=((NG-1-iz)*NG+ix)*4;for(let c=0;c<3;c++)im.data[j+c]=Math.round(C0[c]+(C1[c]-C0[c])*v);im.data[j+3]=255}
 hg.putImageData(im,0,0);g.save();g.globalAlpha=al;g.imageSmoothingEnabled=true;g.drawImage(heatCv,x,y,w,h);g.strokeStyle=INK;g.lineWidth=1.5;g.strokeRect(x,y,w,h);
 g.font=F(400,16);g.fillStyle=MUTE;g.textAlign='center';for(const v of [-6,0,6])g.fillText(v,x+(v+6)/12*w,y+h+22);g.fillText('x / w₀ (move axis)',x+w/2,y+h+44);
 g.textAlign='right';for(const v of [-6,0,6])g.fillText(v,x-8,y+(6-v)/12*h+6);g.save();g.translate(x-38,y+h/2);g.rotate(-Math.PI/2);g.textAlign='center';g.fillText('z / z_R (beam axis)',0,0);g.restore();
 // trace: side lobe and peak
 const tx=x+w+80,tw=300,ty=y,th=h,Xp=t=>tx+t*tw,Yp=v=>ty+(1-v)*th;
 g.fillStyle='rgba(255,79,0,0.07)';g.fillRect(tx,Yp(1),tw,Yp(0.5)-Yp(1));g.strokeStyle=RULE;g.lineWidth=1;g.textAlign='right';g.fillStyle=MUTE;g.font=F(400,16);
 for(const v of [0,0.2,0.5,1]){g.beginPath();g.moveTo(tx,Yp(v));g.lineTo(tx+tw,Yp(v));g.stroke();g.fillText(v,tx-8,Yp(v)+6)}
 g.textAlign='center';for(const q of [0,1])g.fillText(`${Math.round(q*V.T)} µs`,Xp(q),ty+th+22);
 const draw=(arr,c)=>{g.strokeStyle=c;g.lineWidth=4;g.beginPath();let first=true;for(let i=0;i<TAU.length;i++){if(TAU[i]>tau+1e-9)break;const p=[Xp(TAU[i]),Yp(arr[i])];first?g.moveTo(...p):g.lineTo(...p);first=false}if(tau>0&&tau<1)g.lineTo(Xp(tau),Yp(interp(TAU,arr,tau)));g.stroke()};
 draw(RAT,LAS);draw(PK,OK);g.strokeStyle=INK;g.lineWidth=1.5;g.beginPath();g.moveTo(Xp(tau),ty);g.lineTo(Xp(tau),ty+th);g.stroke();g.restore();
 const r=interp(TAU,RAT,tau),pk=interp(TAU,PK,tau);
 text('The 3D trap the atom sees (simulated)',x-40,y-56,{sz:22,w:500,al});text(`x–z, scaled to its own peak · ${r>=0.5?'split':'single'}, side lobe ${r.toFixed(2)}, peak ${pk.toFixed(2)} × ideal`,x-40,y-28,{sz:18,c:MUTE,al});
 text('— side lobe (split at 0.5)',tx,ty+th+50,{sz:16,w:500,c:LAS,al});text('— peak, × ideal (floor 0.2)',tx,ty+th+72,{sz:16,w:500,c:OK,al});}
function clock(tau,al){text(`t = ${(tau*V.T).toFixed(0).padStart(3,' ')} µs`,1840,80,{sz:40,w:500,a:'right',al});text(`RF ${fdev(tau)>=0?'+':'−'}${Math.abs(fdev(tau)).toFixed(1)} MHz from 70 MHz`,1840,114,{sz:20,c:MUTE,a:'right',al});
 g.save();g.globalAlpha=al;g.fillStyle=RULE;g.fillRect(1440,130,400,6);g.fillStyle=LAS;g.fillRect(1440,130,400*tau,6);g.restore();}
function summary(al){if(al<=0)return;g.save();g.globalAlpha=al;g.fillStyle=PANEL;g.beginPath();g.roundRect(60,150,930,146,14);g.fill();g.restore();
 const rm=Math.max(...RAT),pm=Math.min(...PK),zm=Math.max(...V.off.map(o=>Math.abs(o.zline)));
 text('One static hologram keeps the 3D trap single over the whole move:',84,192,{sz:26,w:500,al});
 text(`largest side lobe ${rm.toFixed(2)} (split at 0.50) · lowest peak ${pm.toFixed(2)} × ideal`,84,228,{sz:22,al});
 text(`plain AOD, same move: x focus up to ${zm.toFixed(0)} z_R off, the trap splits`,84,256,{sz:22,al});
 text(`full band, ${V.Dtrue.toFixed(0)} µm in ${V.T.toFixed(0)} µs (${(V.Dtrue/V.T).toFixed(2)} m/s) · ${V.slm.name} · 20 mm objective aperture`,84,282,{sz:18,c:MUTE,al});}
window.render=function(t){RT=t;g.fillStyle=BG;g.fillRect(0,0,1920,1080);const aIn=ease(t/T_IN),aL=ease((t-T_LBL)/0.8),tau=tauOf(t);
 text('A static SLM hologram cancels the AOD chirp lens',80,80,{sz:44,w:600,al:aIn});
 text(`Setup at 912 nm: G&H AODF 4085, full 30 MHz band, min-jerk move in ${V.T.toFixed(0)} µs · 2 mm beam on a ${V.slm.name} SLM tilted 20° · T2 ×6`,80,122,{sz:22,c:MUTE,al:aIn});
 const info=bench(tau,aIn,true);labels(aL,info);slmFace(tau,aIn);zoom(tau,aIn);plot(tau,aIn);clock(tau,ease((t-T_MOVE0+0.6)/0.6));
 const cap=tau<=0?'Move start: the beam sits at one end of the chirp region; no chirp yet, so no lens.':tau>=1?'Each SLM position is used at exactly one moment of the move.':(Math.abs(tau-0.5)<0.12?`Mid-move: the AOD lens is strongest (F ≈ ${(1000/Math.max(...IFP)).toFixed(0)} mm at P), and so is the hologram curvature under the beam.`:'As the beam walks across the SLM it meets the curvature its chirp needs at that instant.');
 if(t<T_SUM)text(cap,80,172,{sz:22,al:aL});summary(ease((t-T_SUM)/0.8));};
window.T_TOTAL=T_TOTAL;
