"""Hologram deflection, beam separation at P, minimum SLM tilt and pupil walk at the 3D-criterion practical limits
(PLUTO-2.1 and GAEA-2.1), 912 nm, full RF band. Replaces sep912.py (line-focus limits). Output sep3d.json."""
import os as _os; ROOT=_os.environ.get('SLMAOD_ROOT', _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
import sys,json,numpy as np
sys.path.insert(0,ROOT+'/core/tilt2'); sys.path.insert(0,ROOT+'/simulations/sep')
import aodsim
from sep import geom,x
from tiltsim import *
from aodsim import System
LAM=0.912e-6
CF={"AA 1.5 mm":(650,6e-3,1.5e-3,10,(314e-6,216e-6)),"AA 2 mm":(650,6e-3,2.0e-3,10,(199e-6,161e-6)),
    "G&H 1.5 mm":(705,12e-3,1.5e-3,15,(896e-6,546e-6)),"G&H 2 mm":(705,12e-3,2.0e-3,15,(542e-6,346e-6)),
    "G&H 2 mm, 20° (setup)":(705,12e-3,2.0e-3,20,(542e-6,352e-6))}
def build(va,fill,dslm):
    aodsim.LAM=LAM; Mp=dslm/fill; th=LAM*30e6/(2*va*Mp)
    return System("x",va=va,A=1,B_full=30e6,M_pre=Mp,M_post=12e-3/dslm,d=6.14e-3/np.tan(th),w_slm=dslm/2)
out=json.load(open(ROOT+'/simulations/sep3d/sep3d.json')) if _os.path.exists(ROOT+'/simulations/sep3d/sep3d.json') else {}
for name,(va,fill,dslm,bdeg,Ts) in CF.items():
    for slm,T in zip(("PLUTO","GAEA"),Ts):
        k=f"{name} | {slm}"
        if k in out: continue
        S=build(va,fill,dslm); B=np.deg2rad(bdeg); w=dslm/2; lam=LAM
        G=geom(S,T,B); G0=geom(S,T,B,kick=False); sep=S.d*G["psi"]; sep0=S.d*G0["psi"]
        def minsep(b,kk): g=geom(S,T,np.deg2rad(b),kick=kk,n=201); return (S.d*g["psi"]).min()
        bs=np.arange(4,30.01,0.25); ms=np.array([minsep(b,True) for b in bs]); ms0=np.array([minsep(b,False) for b in bs])
        need=3*w; bmin=float(bs[np.argmax(ms>=need)]); bmin0=float(bs[np.argmax(ms0>=need)])
        tr=Trajectory(S.B_eff(S.D_full()),T); ph,sl=holo_tilted(S,tr,B,x); fine=float(np.abs(sl).max())>550e3
        sim=Sim(S,N=8192 if fine else 4096,dx=2e-6 if fine else 4e-6,zspan=25,nz=201); sim.refine=True
        taus=np.linspace(0,1,41); C=[];A=[];V=[];XP=[]
        for tau in taus:
            t=tau*T; Ep=pupil_tilt(sim,tr,t,holo_fn(x,ph),B); I=abs(Ep)**2
            F=abs(np.fft.fft(Ep))**2; th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
            C.append((I*sim.xi).sum()/I.sum());A.append(lam*(F*sim.u).sum()/F.sum());V.append(vx); XP.append(sim._focus(Ep)[2])
        C,A,V,XP=map(np.array,(C,A,V,XP))
        ss=np.linspace(0,S.d,451); mw=[np.abs(C+s*(V+A)).max() for s in ss]; i=int(np.argmin(mw)); s=ss[i]
        out[k]=dict(design=name,slm=slm,beta=bdeg,T=T,d=S.d,w=w,Mpost=S.M_post,tau=G["tau"].tolist(),aoi=G["aoi"].tolist(),defl=G["defl"].tolist(),
            sepmin=float(sep.min()),sep0min=float(sep0.min()),bs=bs.tolist(),ms=ms.tolist(),ms0=ms0.tolist(),bmin=bmin,bmin0=bmin0,need=need,
            taus=taus.tolist(),xp=XP.tolist(),walk=(C*S.M_post).tolist(),walkcurve_Pstar=((C+s*(V+A))*S.M_post).tolist(),s=float(s),
            walkP=float(np.abs(C).max()*S.M_post),walkPs=float(mw[i]*S.M_post),Dtrue=float(S.D_full()+XP[-1]-XP[0]),
            defl_end=float(max(abs(G['defl'][0]),abs(G['defl'][-1]))))
        print(f"{k}: T {T*1e6:.0f} us defl {G['defl'][0]:+.2f}/{G['defl'][-1]:+.2f} deg; sep min {sep.min()*1e3:.1f} mm (no kick {sep0.min()*1e3:.1f}); "
              f"bmin {bmin} ({bmin0}); walk P {np.abs(C).max()*S.M_post*1e3:.1f} mm; s {s*1e3:.1f} walk P* {mw[i]*S.M_post*1e3:.2f} mm; shift {XP[0]*1e6:+.0f}/{XP[-1]*1e6:+.0f} um",flush=True)
        json.dump(out,open(ROOT+'/simulations/sep3d/sep3d.json','w'))
