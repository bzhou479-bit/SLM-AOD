"""912 nm runs of 2026-12-12 (continuation of audit_2026-12-11.py; prac.py, sep.py, tiltsim.py are defined there)."""
import os as _os; ROOT=_os.environ.get('SLMAOD_ROOT', _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
# ######## 2026-12-12: switch to 912 nm (operating wavelength) ########
# prac.py CFG gained 912 nm option entries (GH9/GH6/GH 1.0 mm/AA 1.0 mm, GH 2 mm at 20 deg).
# ----- prac.py output, 912 nm (options, setup at 20 deg) -----
# GH_912_2.0_b20 full: v=1.033 m/s over 717 um (T=694 us, Daod=557) z=1.99 Imin=0.52 Iend=0.66/0.65 eta=0.37 slope=214 s=12.4mm walk=1.37mm | binding ['focus']
# GH_912_2.0_b20 200: v=0.444 m/s over 200 um (T=451 us, Daod=179) z=1.98 Imin=0.57 Iend=0.67/0.67 eta=0.90 slope=29 s=5.8mm walk=0.15mm | binding ['focus']
# GH9_912_1.5 full: v=1.082 m/s over 587 um (T=543 us, Daod=418) z=1.50 Imin=0.62 Iend=0.75/0.73 eta=0.20 slope=309 s=15.9mm walk=2.18mm | binding ['efficiency']
# GH9_912_1.5 200: v=0.844 m/s over 200 um (T=238 us, Daod=153) z=1.99 Imin=0.53 Iend=0.66/0.65 eta=0.72 slope=88 s=13.1mm walk=0.52mm | binding ['focus']
# GH6_912_1.5 full: v=1.623 m/s over 451 um (T=278 us, Daod=279) z=1.57 Imin=0.53 Iend=0.74/0.74 eta=0.20 slope=312 s=31.6mm walk=2.75mm | binding ['efficiency']
# GH6_912_1.5 200: v=1.626 m/s over 202 um (T=124 us, Daod=125) z=1.97 Imin=0.51 Iend=0.66/0.65 eta=0.57 slope=140 s=31.2mm walk=1.12mm | binding ['focus']
# GH_912_1.0 full: v=0.354 m/s over 666 um (T=1882 us, Daod=557) z=0.88 Imin=0.78 Iend=0.88/0.88 eta=0.20 slope=297 s=4.6mm walk=2.31mm | binding ['efficiency']
# GH_912_1.0 200: v=0.660 m/s over 201 um (T=304 us, Daod=148) z=1.97 Imin=0.53 Iend=0.67/0.65 eta=0.56 slope=147 s=7.1mm walk=0.67mm | binding ['focus']
# AA_912_1.0 full: v=0.670 m/s over 416 um (T=621 us, Daod=302) z=0.85 Imin=0.66 Iend=0.86/0.88 eta=0.20 slope=315 s=14.0mm walk=2.61mm | binding ['efficiency']
# AA_912_1.0 200: v=2.180 m/s over 201 um (T=92 us, Daod=88) z=1.98 Imin=0.33 Iend=0.62/0.61 eta=0.22 slope=313 s=28.2mm walk=1.86mm | binding ['focus']

# ===== fixs912.py (T2 at the full-band position, 200 um moves, limit scan from slow) =====
import sys; args=sys.argv[1:]; sys.argv=['x']
exec(open('prac.py').read().split("out={}")[0])
for key,s in (("GH_912_2.0",11.9e-3),("AA_912_1.5",27.8e-3),("AA_912_2.0",38.4e-3),("GH_912_1.5",9.6e-3)):
    c=CFG[key]; S,sim,B=build(c); effT.B=B
    r=limit(lambda T: solve200(S,sim,B,T,s),c[6]*1.3)
    o=r.get("ok") or r["fail"]; print(key,"200 fixed s=%.1f mm: v=%.3f T=%.0f z=%.2f walk=%.2f Imin=%.2f binding %s note %s"%(s*1e3,o['Dtrue']/o['T'],o['T']*1e6,o['z'],o['walk']*1e3,o['Imin'],(r.get('fail') or {}).get('fails'),r.get('note')),flush=True)

# ----- output (fixs912.log) -----
# GH_912_2.0 200 fixed s=11.9 mm: v=0.484 T=412 z=1.99 walk=1.55 Imin=0.55 binding ['focus'] note None
# AA_912_1.5 200 fixed s=27.8 mm: v=0.687 T=293 z=2.50 walk=6.06 Imin=0.60 binding ['focus'] note fails at start
# AA_912_2.0 200 fixed s=38.4 mm: v=0.599 T=335 z=2.65 walk=6.30 Imin=0.58 binding ['focus'] note fails at start
# GH_912_1.5 200 fixed s=9.6 mm: v=0.558 T=358 z=1.99 walk=1.49 Imin=0.53 binding ['focus'] note None

# ===== fixs912b.py (setup at 20 deg) =====
import sys; args=sys.argv[1:]; sys.argv=['x']
exec(open('prac.py').read().split("out={}")[0])
for key,s in (("GH_912_2.0_b20",12.4e-3),):
    c=CFG[key]; S,sim,B=build(c); effT.B=B
    r=limit(lambda T: solve200(S,sim,B,T,s),c[6]*1.3)
    o=r.get("ok") or r["fail"]; print(key,"200 fixed s=%.1f mm: v=%.3f T=%.0f z=%.2f walk=%.2f Imin=%.2f binding %s"%(s*1e3,o['Dtrue']/o['T'],o['T']*1e6,o['z'],o['walk']*1e3,o['Imin'],(r.get('fail') or {}).get('fails')),flush=True)

# ----- output (fixs912b.log) -----
# GH_912_2.0_b20 200 fixed s=12.4 mm: v=0.490 T=408 z=1.99 walk=1.67 Imin=0.54 binding ['focus']

# ===== scheck.py (fixed T2 position at the design move time; P* vs T) =====
import sys; sys.argv=['x']
exec(open('prac.py').read().split("out={}")[0])
for key,s,Ts in (("AA_912_1.5",27.8e-3,(144e-6,160e-6,190e-6)),("AA_912_2.0",38.4e-3,(167e-6,190e-6))):
    c=CFG[key]; S,sim,B=build(c); effT.B=B
    for T in Ts:
        m=solve200(S,sim,B,T,s); m0=solve200(S,sim,B,T,None)
        print(key,"T=%.0f fixed s=%.1f: z=%.2f walk=%.2f Imin=%.2f | own s=%.1f z=%.2f walk=%.2f"%(T*1e6,s*1e3,m['z'],m['walk']*1e3,m['Imin'],m0['s']*1e3,m0['z'],m0['walk']*1e3),flush=True)
c=CFG["GH_912_2.0"]; S,sim,B=build(c); effT.B=B
for T in (715e-6,1000e-6,1500e-6):
    m=met(S,sim,B,S.D_full(),T); print("GH2 full T=%.0f s_opt=%.1f walk=%.2f z=%.2f"%(T*1e6,m['s']*1e3,m['walk']*1e3,m['z']),flush=True)

# ----- output (scheck.log) -----
# AA_912_1.5 T=144 fixed s=27.8: z=1.92 walk=1.60 Imin=0.52 | own s=26.2 z=1.97 walk=0.89
# AA_912_1.5 T=160 fixed s=27.8: z=1.67 walk=2.35 Imin=0.54 | own s=24.3 z=1.70 walk=0.84
# AA_912_1.5 T=190 fixed s=27.8: z=1.98 walk=3.52 Imin=0.60 | own s=21.3 z=1.28 walk=0.79
# AA_912_2.0 T=167 fixed s=38.4: z=2.33 walk=3.73 Imin=0.54 | own s=25.5 z=1.98 walk=0.52
# AA_912_2.0 T=190 fixed s=38.4: z=2.52 walk=4.29 Imin=0.58 | own s=22.9 z=1.55 walk=0.47
# GH2 full T=715 s_opt=11.9 walk=1.15 z=2.00
# GH2 full T=1000 s_opt=8.4 walk=0.80 z=1.34
# GH2 full T=1500 s_opt=5.6 walk=0.49 z=1.12

# ===== scheck1060.py =====
import sys; sys.argv=['x']
exec(open('prac.py').read().split("out={}")[0])
c=CFG["AA_1060_1.5"]; S,sim,B=build(c); effT.B=B
for T in (135e-6,):
    m=solve200(S,sim,B,T,23.9e-3); print("AA_1060_1.5 T=%.0f fixed s=23.9: z=%.2f walk=%.2f Imin=%.2f"%(T*1e6,m['z'],m['walk']*1e3,m['Imin']),flush=True)
# AA_1060_1.5 T=135 fixed s=23.9: z=1.98 walk=1.94 Imin=0.52

# ===== etaAA.py (AA efficiency and Nyquist limits, G&H Nyquist, 912 nm) =====
import numpy as np, json, sys
sys.path.insert(0,ROOT+'/core/tilt2')
import effT, aodsim
from tiltsim import *
x=np.arange(-9e-3,9e-3,2e-6); taus=np.linspace(0,1,41); NYQ=np.pi/8e-6
CFG={"AA":(650,6e-3,10),"GH":(705,12e-3,15)}
def build(w,dslm,lam):
    va,fill,b=CFG[w]; aodsim.LAM=lam; Mp=dslm/fill; th=lam*30e6/(2*va*Mp)
    return System(w,va=va,A=1,B_full=30e6,M_pre=Mp,M_post=12e-3/dslm,d=6.14e-3/np.tan(th),w_slm=dslm/2),np.deg2rad(b)
def shift(S,B,D,T):
    sl=holo_tilted(S,Trajectory(S.B_eff(D),T),B,x)[1]; return 1.03*(sl.max()-sl.min())*aodsim.LAM/(2*np.pi)*S.f_obj/S.M_post
def D200(S,B,T):
    lo,hi=20e-6,200e-6
    for _ in range(30):
        m=0.5*(lo+hi)
        if m+shift(S,B,m,T)>200e-6: hi=m
        else: lo=m
    return 0.5*(lo+hi)
Tg=np.geomspace(30e-6,2e-2,60); out={}
for w,lam,dslm in (("AA",0.912e-6,1.5e-3),("AA",0.912e-6,2e-3),("AA",1.06e-6,1.5e-3)):
    S,B=build(w,dslm,lam); effT.B=B; Df=S.D_full(); key=f"{w}_{lam*1e9:.0f}_{dslm*1e3:.1f}"; out[key]={}
    for mv in ("full","200"):
        Ds=[Df if mv=="full" else D200(S,B,T) for T in Tg]
        eta=np.array([effT.eta_curve(S,D,T,10e-6,taus)[0].min() for D,T in zip(Ds,Tg)])
        slp=np.array([np.abs(holo_tilted(S,Trajectory(S.B_eff(D),T),B,x)[1]).max() for D,T in zip(Ds,Tg)])
        res={}
        for tag,arr,tgt,inc in (("eta0.1",eta,0.1,1),("eta0.2",eta,0.2,1),("eta0.3",eta,0.3,1),("nyq",-slp,-NYQ,1)):
            ok=arr>=tgt; j=len(Tg)-1
            if not ok[-1]: res[tag]=None; continue
            while j>0 and ok[j-1]: j-=1
            Tc=Tg[0] if j==0 else float(np.exp(np.interp(tgt,[arr[j-1],arr[j]],[np.log(Tg[j-1]),np.log(Tg[j])])))
            D=Df if mv=="full" else D200(S,B,Tc); Dt=D+shift(S,B,D,Tc); res[tag]=dict(T=Tc,v=Dt/Tc,Dtrue=Dt,edge=j==0)
        out[key][mv]=res; print(key,mv,{k:(round(v['v'],2),round(v['Dtrue']*1e6),v['edge']) if v else None for k,v in res.items()},flush=True)
# GH nyquist at 912
for w,lam,dslm in (("GH",0.912e-6,1.5e-3),("GH",0.912e-6,2e-3)):
    S,B=build(w,dslm,lam); Df=S.D_full()
    slp=np.array([np.abs(holo_tilted(S,Trajectory(S.B_eff(Df),T),B,x)[1]).max() for T in Tg]); ok=slp<=NYQ; j=len(Tg)-1
    while j>0 and ok[j-1]: j-=1
    Tc=float(np.exp(np.interp(-NYQ,[-slp[j-1],-slp[j]],[np.log(Tg[j-1]),np.log(Tg[j])]))); Dt=Df+shift(S,B,Df,Tc)
    print(w,lam,dslm,"full nyq v=%.2f D=%.0f"%(Dt/Tc,Dt*1e6),flush=True)
json.dump(out,open("etaAA912.json","w"),indent=1)

# ----- output (etaAA.log) -----
# AA_912_1.5 full {'eta0.1': (np.float64(1.85), 514, False), 'eta0.2': (np.float64(1.5), 473, False), 'eta0.3': (np.float64(1.24), 442, False), 'nyq': (np.float64(1.82), 511, False)}
# AA_912_1.5 200 {'eta0.1': (np.float64(6.67), 200, True), 'eta0.2': (np.float64(6.67), 200, True), 'eta0.3': (np.float64(6.67), 200, True), 'nyq': (np.float64(6.67), 200, True)}
# AA_912_2.0 full {'eta0.1': (np.float64(3.28), 588, False), 'eta0.2': (np.float64(2.67), 532, False), 'eta0.3': (np.float64(2.2), 491, False), 'nyq': (np.float64(3.19), 580, False)}
# AA_912_2.0 200 {'eta0.1': (np.float64(6.67), 200, True), 'eta0.2': (np.float64(6.67), 200, True), 'eta0.3': (np.float64(6.67), 200, True), 'nyq': (np.float64(6.67), 200, True)}
# AA_1060_1.5 full {'eta0.1': (np.float64(2.14), 597, False), 'eta0.2': (np.float64(1.74), 549, False), 'eta0.3': (np.float64(1.43), 513, False), 'nyq': (np.float64(2.12), 594, False)}
# AA_1060_1.5 200 {'eta0.1': (np.float64(6.67), 200, True), 'eta0.2': (np.float64(6.67), 200, True), 'eta0.3': (np.float64(6.67), 200, True), 'nyq': (np.float64(6.67), 200, True)}
# GH 9.12e-07 0.0015 full nyq v=1.02 D=766
# GH 9.12e-07 0.002 full nyq v=1.80 D=836

# ===== hama.py (12.5 um Nyquist cap) =====
import sys; sys.argv=['x']
exec(open('etaAA.py').read().split("Tg=np.geomspace")[0])
Tg=np.geomspace(100e-6,3e-3,60)
for p in (12.5e-6,):
    S,B=build("AA",1.5e-3,0.912e-6); Df=S.D_full()
    slp=np.array([np.abs(holo_tilted(S,Trajectory(S.B_eff(Df),T),B,x)[1]).max() for T in Tg]); lim=np.pi/p; ok=slp<=lim; j=len(Tg)-1
    while j>0 and ok[j-1]: j-=1
    Tc=float(np.exp(np.interp(-lim,[-slp[j-1],-slp[j]],[np.log(Tg[j-1]),np.log(Tg[j])]))); Dt=Df+shift(S,B,Df,Tc); print("hama AA full 912 1.5mm v=%.2f D=%.0f"%(Dt/Tc,Dt*1e6))

# ===== sep912.py (deflection, separation, pupil walk at 912 nm) =====
import sys,json,numpy as np
sys.path.insert(0,ROOT+'/core/tilt2'); sys.path.insert(0,ROOT+'/simulations/sep')
import aodsim
from sep import geom,x
from tiltsim import *
from aodsim import System
LAM=0.912e-6
CF={"AA 1.5 mm":(650,6e-3,1.5e-3,10,314e-6),"AA 2 mm":(650,6e-3,2.0e-3,10,227e-6),
    "G&H 1.5 mm":(705,12e-3,1.5e-3,15,897e-6),"G&H 2 mm":(705,12e-3,2.0e-3,15,715e-6)}
def build(va,fill,dslm):
    aodsim.LAM=LAM; Mp=dslm/fill; th=LAM*30e6/(2*va*Mp)
    return System("x",va=va,A=1,B_full=30e6,M_pre=Mp,M_post=12e-3/dslm,d=6.14e-3/np.tan(th),w_slm=dslm/2)
out={}
for name,(va,fill,dslm,bdeg,T) in CF.items():
    S=build(va,fill,dslm); B=np.deg2rad(bdeg); w=dslm/2; lam=LAM
    G=geom(S,T,B); G0=geom(S,T,B,kick=False); sep=S.d*G["psi"]; sep0=S.d*G0["psi"]
    def minsep(b,k): g=geom(S,T,np.deg2rad(b),kick=k,n=201); return (S.d*g["psi"]).min()
    bs=np.arange(4,30.01,0.25); ms=np.array([minsep(b,True) for b in bs]); ms0=np.array([minsep(b,False) for b in bs])
    need=3*w; bmin=float(bs[np.argmax(ms>=need)]); bmin0=float(bs[np.argmax(ms0>=need)])
    sim=Sim(S,N=4096,dx=4e-6,zspan=25,nz=201); sim.refine=True
    tr=Trajectory(S.B_eff(S.D_full()),T); ph,sl=holo_tilted(S,tr,B,x); taus=np.linspace(0,1,41)
    E=[];C=[];A=[];V=[];XP=[]
    for tau in taus:
        t=tau*T; Ep=pupil_tilt(sim,tr,t,holo_fn(x,ph),B); I=abs(Ep)**2
        F=abs(np.fft.fft(Ep))**2; th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
        E.append(Ep);C.append((I*sim.xi).sum()/I.sum());A.append(lam*(F*sim.u).sum()/F.sum());V.append(vx)
        XP.append(sim._focus(Ep)[2])
    C,A,V,XP=map(np.array,(C,A,V,XP))
    ss=np.linspace(0,S.d,451); mw=[np.abs(C+s*(V+A)).max() for s in ss]; i=int(np.argmin(mw)); s=ss[i]
    res={}
    for lab_,sv in (("P",0.0),("P*",s)):
        II=[];zz=[]
        for Ep,vx in zip(E,V):
            u0=vx/np.sqrt(1+vx**2)/lam; kz0=np.sqrt(1/lam**2-u0**2); kz=np.sqrt(np.maximum(1/lam**2-(sim.u+u0)**2,0))
            Es=np.fft.ifft(np.fft.fft(Ep)*np.exp(2j*np.pi*sv*(kz-kz0+sim.u*vx)))*(np.abs((sim.xi+sv*vx)*S.M_post)<=10e-3)
            Ip,zp,_,_=sim._focus(Es); II.append(Ip/sim.I_ideal); zz.append(zp/S.zR)
        res[lab_]=dict(zmax=float(np.abs(zz).max()),Imin=float(min(II)),Iend=[float(II[0]),float(II[-1])])
    out[name]=dict(beta=bdeg,T=T,d=S.d,w=w,Mpost=S.M_post,tau=G["tau"].tolist(),aoi=G["aoi"].tolist(),defl=G["defl"].tolist(),sep=sep.tolist(),sep0=sep0.tolist(),
        bs=bs.tolist(),ms=ms.tolist(),ms0=ms0.tolist(),bmin=bmin,bmin0=bmin0,need=need,taus=taus.tolist(),xp=XP.tolist(),
        walk=(C*S.M_post).tolist(),walkcurve_Pstar=((C+s*(V+A))*S.M_post).tolist(),s=float(s),res=res,Daod=S.D_full(),Dtrue=float(S.D_full()+XP[-1]-XP[0]))
    print(f"{name}: d={S.d*1e3:.1f} AOI {G['aoi'].min():.1f}-{G['aoi'].max():.1f}; defl {G['defl'][0]:+.2f}/{G['defl'][-1]:+.2f}; sep min {sep.min()*1e3:.2f} (no kick {sep0.min()*1e3:.2f}); bmin {bmin} ({bmin0});"
          f" shift {XP[0]*1e6:+.1f}/{XP[-1]*1e6:+.1f} um; walk P {np.abs(C).max()*S.M_post*1e3:.1f} mm (ends {abs(C[0])*S.M_post*1e3:.1f}/{abs(C[-1])*S.M_post*1e3:.1f}); s {s*1e3:.1f} walk P* {mw[i]*S.M_post*1e3:.2f}; res {res}",flush=True)
json.dump(out,open(ROOT+'/simulations/sep912/sep912.json','w'))

# ----- output (sep912.log) -----
# AA 1.5 mm: d=72.8 AOI 5.2-14.8; defl -2.65/+2.67; sep min 9.77 (no kick 13.15); bmin 7.25 (5.75); shift -85.1/+89.2 um; walk P 28.9 mm (ends 26.8/28.9); s 28.0 walk P* 2.35; res {'P': {'zmax': 24.667479561011703, 'Imin': 8.990707451892932e-12, 'Iend': [1.4212330540251016e-09, 9.065690776249762e-12]}, 'P*': {'zmax': 1.5026882712975427, 'Imin': 0.5493197176640177, 'Iend': [0.7418116497307997, 0.7401716889330923]}}
# AA 2 mm: d=97.1 AOI 6.4-13.6; defl -2.12/+2.13; sep min 18.03 (no kick 21.64); bmin 5.75 (4.75); shift -90.6/+93.8 um; walk P 22.7 mm (ends 21.4/22.7); s 38.6 walk P* 1.78; res {'P': {'zmax': 12.69786019550365, 'Imin': 1.2035840636973672e-06, 'Iend': [1.1376967108111429e-05, 1.2035840636973672e-06]}, 'P*': {'zmax': 1.9981611681010907, 'Imin': 0.514762140738068, 'Iend': [0.6580433399384115, 0.6499580882177163]}}
# G&H 1.5 mm: d=39.2 AOI 6.1-23.9; defl -2.51/+2.53; sep min 6.64 (no kick 8.36); bmin 12.0 (10.75); shift -78.8/+87.8 um; walk P 16.5 mm (ends 13.6/16.5); s 9.6 walk P* 1.80; res {'P': {'zmax': 7.052915984323841, 'Imin': 0.003324878806896271, 'Iend': [0.03939733043555098, 0.003324878806896271]}, 'P*': {'zmax': 1.4783911454923597, 'Imin': 0.61669775154915, 'Iend': [0.7431598799761298, 0.7266303072111725]}}
# G&H 2 mm: d=52.5 AOI 8.3-21.7; defl -1.74/+1.76; sep min 13.65 (no kick 15.26); bmin 9.25 (8.5); shift -73.5/+79.6 um; walk P 10.9 mm (ends 9.5/10.9); s 12.0 walk P* 1.15; res {'P': {'zmax': 6.969226378213347, 'Imin': 0.16208470593179677, 'Iend': [0.29961349946650834, 0.16208470593179677]}, 'P*': {'zmax': 1.9614731541745964, 'Imin': 0.532852495093846, 'Iend': [0.6694563858908846, 0.6561828324758101]}}

# ===== traj912.py (true-trajectory peak speed and acceleration) =====
import sys,json,numpy as np
sys.path.insert(0,ROOT+'/core/tilt2'); import aodsim
from tiltsim import *
from aodsim import System, S_mj
LAM=0.912e-6; x=np.arange(-9e-3,9e-3,2e-6)
rows=[("AA 1.5 200",650,6e-3,1.5e-3,10,144e-6,132e-6),("AA 1.5 full",650,6e-3,1.5e-3,10,314e-6,None),
      ("AA 2 200",650,6e-3,2e-3,10,167e-6,150e-6),("AA 2 full",650,6e-3,2e-3,10,227e-6,None),
      ("GH 1.5 200",705,12e-3,1.5e-3,15,371e-6,168e-6),("GH 1.5 full",705,12e-3,1.5e-3,15,897e-6,None),
      ("GH 2 200",705,12e-3,2e-3,15,448e-6,179e-6),("GH 2 full",705,12e-3,2e-3,15,715e-6,None)]
taus=np.linspace(0,1,81); out={}
for name,va,fill,dslm,b,T,D in rows:
    aodsim.LAM=LAM; Mp=dslm/fill; th=LAM*30e6/(2*va*Mp)
    S=System("x",va=va,A=1,B_full=30e6,M_pre=Mp,M_post=12e-3/dslm,d=6.14e-3/np.tan(th),w_slm=dslm/2)
    D=D or S.D_full(); B=np.deg2rad(b); sim=Sim(S,N=4096,dx=4e-6,zspan=25,nz=201); sim.refine=True
    tr=Trajectory(S.B_eff(D),T); ph,sl=holo_tilted(S,tr,B,x); r=run_tilt(sim,tr,holo_fn(x,ph),B,taus)
    xt=D*(S_mj(taus)-0.5)+r[:,3]; t=taus*T; v=np.gradient(xt,t); a=np.gradient(v,t)
    Dt=xt[-1]-xt[0]; out[name]=dict(Dtrue=Dt,vavg=Dt/T,vpk=v.max(),ratio=v.max()/(Dt/T),apk=np.abs(a).max(),amj=5.77*Dt/T**2)
    print(name,{k:round(float(q),4) if q<1 else round(float(q),2) for k,q in out[name].items()},flush=True)
json.dump(out,open('traj912.json','w'))

# ----- output (traj912.log) -----
# AA 1.5 200 {'Dtrue': 0.0002, 'vavg': 1.4, 'vpk': 2.96, 'ratio': 2.12, 'apk': 88250.35, 'amj': 56124.81}
# AA 1.5 full {'Dtrue': 0.0005, 'vavg': 1.52, 'vpk': 3.26, 'ratio': 2.15, 'apk': 36201.92, 'amj': 27885.61}
# AA 2 200 {'Dtrue': 0.0002, 'vavg': 1.2, 'vpk': 2.43, 'ratio': 2.03, 'apk': 57695.8, 'amj': 41325.2}
# AA 2 full {'Dtrue': 0.0005, 'vavg': 2.14, 'vpk': 4.66, 'ratio': 2.17, 'apk': 88066.87, 'amj': 54487.59}
# GH 1.5 200 {'Dtrue': 0.0002, 'vavg': 0.5406, 'vpk': 1.06, 'ratio': 1.97, 'apk': 9849.62, 'amj': 8407.99}
# GH 1.5 full {'Dtrue': 0.0007, 'vavg': 0.807, 'vpk': 1.63, 'ratio': 2.03, 'apk': 6210.09, 'amj': 5191.37}
# GH 2 200 {'Dtrue': 0.0002, 'vavg': 0.4465, 'vpk': 0.8619, 'ratio': 1.93, 'apk': 6124.45, 'amj': 5750.09}
# GH 2 full {'Dtrue': 0.0007, 'vavg': 0.9935, 'vpk': 2.0, 'ratio': 2.02, 'apk': 10552.97, 'amj': 8017.74}

# ===== ex912.py (Background worked example; 912 nm run at T = 200 us via ex912b) =====
import sys,numpy as np
sys.path.insert(0,ROOT+'/core/tilt2'); import aodsim
for lam in (1.06e-6,0.912e-6):
    aodsim.LAM=lam
    from aodsim import System,Trajectory,Sim,make_hologram,holo_fn
    import tiltsim
    th=lam*30e6/(2*650*0.25); S=System("AA",va=650,A=7.5e-3,B_full=30e6,M_pre=0.25,M_post=8,d=6.14e-3/np.tan(th))
    T=150e-6; D=200e-6; tr=Trajectory(S.B_eff(D),T); x=np.arange(-9e-3,9e-3,2e-6)
    sim=Sim(S,zspan=25,nz=201); sim.refine=True; taus=np.array([0,0.5,1.0])
    al=tr.alpha(T/2); FP=S.M_pre**2*S.va**2/(lam*al)
    r0=sim.run(tr,lambda q:0*q,"P",taus); 
    pA=make_hologram(S,tr,x,"A")[0]; rA=sim.run(tr,holo_fn(x,pA),"P",taus)
    pP=make_hologram(S,tr,x,"Aprop")[0]; rP=sim.run(tr,holo_fn(x,pP),"P",np.linspace(0,1,41))
    ph,sl=tiltsim.holo_tilted(S,tr,np.deg2rad(10),x); rt=tiltsim.run_tilt(sim,tr,holo_fn(x,ph),np.deg2rad(10),np.array([0.,1.]))
    print(f"lam {lam*1e9:.0f}: d={S.d*1e3:.1f} Beff={S.B_eff(D)/1e6:.2f}MHz alpha={al/1e12:.3f}MHz/us FP={FP*1e3:.1f}mm cap={1-S.d/FP:.3f} zR={S.zR*1e6:.3f} w0={S.w0*1e6:.3f}"
          f" | uncorr mid {r0[1,1]:.2f} | A mid {rA[1,1]:.2f} | Aprop mid {rP[20,1]:.2f} minI {rP[:,2].min():.3f} | tilt endshift {rt[0,3]*1e6:.1f}/{rt[1,3]*1e6:.1f} um, true D {(D+rt[1,3]-rt[0,3])*1e6:.0f}",flush=True)

# ----- output (ex912.log) -----
# lam 1060: d=62.6 Beff=17.08MHz alpha=0.214MHz/us FP=116.7mm cap=0.464 zR=1.933 w0=0.808 | uncorr mid -14.24 | A mid -10.16 | Aprop mid -0.36 minI 0.465 | tilt endshift -77.0/79.7 um, true D 357
# lam 912: d=72.8 Beff=19.85MHz alpha=0.248MHz/us FP=116.7mm cap=0.376 zR=1.663 w0=0.695 | uncorr mid -16.55 | A mid -13.49 | Aprop mid -0.88 minI 0.380 | tilt endshift -101.7/105.9 um, true D 408
# ----- ex912b output -----
# lam 912: d=72.8 Beff=19.85MHz alpha=0.186MHz/us FP=155.6mm cap=0.532 zR=1.663 w0=0.695 | uncorr mid -12.43 | A mid -7.77 | Aprop mid -0.24 minI 0.535 | tilt endshift -60.4/62.3 um, true D 323

# ===== geomk912.py: geomk_ps.py with lam = 912 nm, holo_gh2_912.json, s from env SPS =====
# beta 20, SPS=12.4: gap L3 mount <-> incident beams 9.09 mm; SPS=0: 0.9 mm; beta 15: 0.0 mm
