# NOTE (2026-12-16): the 2 zR line-focus speed rule in this file is retired; the speed criterion is the 3D trap test in lim3d/. This file stays as the simulator core (CFG, build, met) that lim3d/ loads.
"""Practical speed limits with a finite objective aperture (20 mm diameter) and T2 imaging the virtual pivot P*.
Conditions over the whole move: max|z| <= 2 zR, endpoint eta_min >= 0.2 (dX = 10 um + walk-off), slope <= pi/8um.
Full band: P* (s) optimized for each (D,T) (the design move). 200 um moves: s fixed at the full-band design value."""
import os as _os; ROOT=_os.environ.get('SLMAOD_ROOT', _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
import numpy as np, json, sys
sys.path.insert(0,ROOT+'/core/tilt2')
import effT, aodsim
from tiltsim import *
x=np.arange(-9e-3,9e-3,2e-6); taus=np.linspace(0,1,41); NYQ=np.pi/8e-6; RAP=10e-3
CFG={ # name: (va, fill, dslm, lam, beta_deg, T_hint_full, T_hint_200)
 "AA_1060_1.5":(650,6e-3,1.5e-3,1.06e-6,10,316e-6,132e-6),"AA_1060_2.0":(650,6e-3,2.0e-3,1.06e-6,10,220e-6,150e-6),
 "AA_912_1.5":(650,6e-3,1.5e-3,0.912e-6,10,315e-6,141e-6),"AA_912_2.0":(650,6e-3,2.0e-3,0.912e-6,10,218e-6,161e-6),
 "AA_1060_1.0":(650,6e-3,1.0e-3,1.06e-6,10,624e-6,112e-6),
 "GH_1060_1.5":(705,12e-3,1.5e-3,1.06e-6,15,901e-6,321e-6),"GH_1060_2.0":(705,12e-3,2.0e-3,1.06e-6,15,653e-6,361e-6),
 "GH_912_1.5":(705,12e-3,1.5e-3,0.912e-6,15,898e-6,339e-6),"GH_912_2.0":(705,12e-3,2.0e-3,0.912e-6,15,655e-6,390e-6),
 "GH9_1060_1.5":(705,9e-3,1.5e-3,1.06e-6,15,545e-6,209e-6),"GH6_1060_1.5":(705,6e-3,1.5e-3,1.06e-6,15,279e-6,119e-6),
 "GH_1060_1.0":(705,12e-3,1.0e-3,1.06e-6,15,1895e-6,270e-6),
 "GH9_912_1.5":(705,9e-3,1.5e-3,0.912e-6,15,545e-6,230e-6),"GH6_912_1.5":(705,6e-3,1.5e-3,0.912e-6,15,279e-6,125e-6),
 "GH_912_1.0":(705,12e-3,1.0e-3,0.912e-6,15,1895e-6,300e-6),"AA_912_1.0":(650,6e-3,1.0e-3,0.912e-6,10,624e-6,95e-6),
 "GH_912_2.0_b20":(705,12e-3,2.0e-3,0.912e-6,20,715e-6,448e-6),"GH_1060_2.0_b20":(705,12e-3,2.0e-3,1.06e-6,20,653e-6,361e-6)}
def build(c):
    va,fill,dslm,lam,bdeg=c[:5]; aodsim.LAM=lam; Mp=dslm/fill; th=lam*30e6/(2*va*Mp)
    S=System("x",va=va,A=1,B_full=30e6,M_pre=Mp,M_post=12e-3/dslm,d=6.14e-3/np.tan(th),w_slm=dslm/2)
    sim=Sim(S,N=4096,dx=4e-6,zspan=25,nz=201); sim.refine=True; return S,sim,np.deg2rad(bdeg)
def met(S,sim,B,D,T,s=None):
    lam=aodsim.LAM; tr=Trajectory(S.B_eff(D),T); ph,sl=holo_tilted(S,tr,B,x); fn=holo_fn(x,ph)
    E=[];C=[];A=[];V=[]
    for tau in taus:
        t=tau*T; Ep=pupil_tilt(sim,tr,t,fn,B); I=abs(Ep)**2; F=abs(np.fft.fft(Ep))**2
        th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
        E.append(Ep);C.append((I*sim.xi).sum()/I.sum());A.append(lam*(F*sim.u).sum()/F.sum());V.append(vx)
    C,A,V=map(np.array,(C,A,V))
    if s is None:
        ss=np.linspace(0,S.d,226); s=float(ss[np.argmin([np.abs(C+q*(V+A)).max() for q in ss])])
    walk=float(np.abs(C+s*(V+A)).max()*S.M_post)
    zz=[];II=[];xx=[]
    for Ep,vx in zip(E,V):
        u0=vx/np.sqrt(1+vx**2)/lam; kz0=np.sqrt(1/lam**2-u0**2); kz=np.sqrt(np.maximum(1/lam**2-(sim.u+u0)**2,0))
        Es=np.fft.ifft(np.fft.fft(Ep)*np.exp(2j*np.pi*s*(kz-kz0+sim.u*vx)))*(np.abs((sim.xi+s*vx)*S.M_post)<=RAP)
        Ip,zp,xp,_=sim._focus(Es); zz.append(zp/S.zR); II.append(Ip/sim.I_ideal); xx.append(xp)
    eta=float(effT.eta_curve(S,D,T,10e-6,taus)[0].min()); slope=float(np.abs(sl).max()); z=float(np.abs(zz).max())
    fails=[k for k,b in (("focus",z>2.0),("efficiency",eta<0.2),("Nyquist",slope>NYQ)) if b]
    return dict(T=T,Daod=D,Dtrue=float(D+xx[-1]-xx[0]),z=z,Imin=float(min(II)),Iend=[float(II[0]),float(II[-1])],eta=eta,slope=slope/1e3,s=s,walk=walk,fails=fails)
def ashift(S,B,D,T):
    sl=holo_tilted(S,Trajectory(S.B_eff(D),T),B,x)[1]; return 1.03*(sl.max()-sl.min())*aodsim.LAM/(2*np.pi)*S.f_obj/S.M_post
def solve200(S,sim,B,T,s):
    lo,hi=20e-6,200e-6
    for _ in range(25):
        m_=0.5*(lo+hi)
        if m_+ashift(S,B,m_,T)>200e-6: hi=m_
        else: lo=m_
    D=0.5*(lo+hi); m=met(S,sim,B,D,T,s)
    for _ in range(2):
        if abs(m["Dtrue"]-200e-6)<2e-6 or m["z"]>8: break
        g=1+2*ashift(S,B,D,T)/D          # dDtrue/dD (shift ~ D^2)
        D=D+(200e-6-m["Dtrue"])/g; m=met(S,sim,B,D,T,s)
    return m
def limit(f,T0):
    prev=None; T=T0*1.6
    while T>T0/4:
        m=f(T)
        if m["fails"]:
            if prev is None: return dict(note="fails at start",fail=m)
            lo,hi=m,prev
            for _ in range(5):
                mm=f(np.sqrt(lo["T"]*hi["T"]))
                if mm["fails"]: lo=mm
                else: hi=mm
            return dict(ok=hi,fail=lo)
        prev=m; T*=0.92
    return dict(ok=prev,note="never failed")
out={}
for arg in sys.argv[1:]:
    key,_,mode=arg.partition(":"); c=CFG[key]; S,sim,B=build(c); Df=S.D_full(); effT.B=B; res={}
    if mode in ("","full"): res["full"]=limit(lambda T: met(S,sim,B,Df,T),c[5])
    if mode in ("","200"): res["200"]=limit(lambda T: solve200(S,sim,B,T,None),c[6])
    out[arg]=dict(d=S.d,Mpost=S.M_post,**res)
    for nm,r in res.items():
        o=r["ok"]; fl=r.get("fail")
        print(f"{key} {nm}: v={o['Dtrue']/o['T']:.3f} m/s over {o['Dtrue']*1e6:.0f} um (T={o['T']*1e6:.0f} us, Daod={o['Daod']*1e6:.0f}) z={o['z']:.2f} Imin={o['Imin']:.2f} Iend={o['Iend'][0]:.2f}/{o['Iend'][1]:.2f} eta={o['eta']:.2f} slope={o['slope']:.0f} s={o['s']*1e3:.1f}mm walk={o['walk']*1e3:.2f}mm | binding {fl['fails'] if fl else r.get('note')}",flush=True)
    json.dump(out,open(f"prac_{sys.argv[1].replace(':','-')}_n{len(sys.argv)-1}.json","w"),indent=1)
