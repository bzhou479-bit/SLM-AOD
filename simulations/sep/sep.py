"""Beam separation at the SLM including the hologram's deflection, and the trap's lateral shift during the move."""
import os as _os; ROOT=_os.environ.get('SLMAOD_ROOT', _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
import numpy as np, json, sys
sys.path.insert(0,ROOT+'/core/tilt2'); sys.path.insert(0,ROOT+'/core/audit')
import aodsim
from tiltsim import *
x=np.arange(-9e-3,9e-3,2e-6)
CF={  # name: (va, fill, dslm, beta_deg, T_practical_fullband)
 "AA 1.5 mm":(650,6e-3,1.5e-3,10,316e-6),"AA 2 mm":(650,6e-3,2.0e-3,10,220e-6),
 "G&H 1.5 mm":(705,12e-3,1.5e-3,15,901e-6),"G&H 2 mm":(705,12e-3,2.0e-3,15,653e-6)}
def build(va,fill,dslm,lam=1.06e-6):
    aodsim.LAM=lam; Mp=dslm/fill; th=lam*30e6/(2*va*Mp)
    return System("x",va=va,A=1,B_full=30e6,M_pre=Mp,M_post=12e-3/dslm,d=6.14e-3/np.tan(th),w_slm=dslm/2)
def geom(S,T,beta,kick=True,n=401):
    """chief ray at each tau: AOI, deflection, angle between incident and reflected (psi)"""
    lam=aodsim.LAM; tr=Trajectory(S.B_eff(S.D_full()),T); ph,sl=holo_tilted(S,tr,beta,x)
    t=np.linspace(0,T,n); th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2); thl=np.arctan(vx)
    xh,zh=hit(S.d,vx,beta); Sh=xh/np.cos(beta); g=np.interp(Sh,x,sl) if kick else 0*Sh   # rad/m along surface
    uin=np.stack([np.sin(thl),np.cos(thl)],1); tvec=np.array([np.cos(beta),np.sin(beta)]); nvec=np.array([-np.sin(beta),np.cos(beta)])
    ut=uin@tvec+lam*g/(2*np.pi)                      # tangential component after the hologram (preserved by the mirror)
    un=-np.sqrt(1-ut**2)                             # reflected: travels back (normal component reversed)
    uref=ut[:,None]*tvec+un[:,None]*nvec
    psi=np.arccos(np.clip(-(uin*uref).sum(1),-1,1)) # angle between reversed incident and reflected
    aoi=np.degrees(np.arccos(np.abs(uin@nvec)))
    defl=np.degrees(np.arcsin(np.clip(lam*g/(2*np.pi),-1,1)))
    return dict(tau=t/T,Sh=Sh,aoi=aoi,defl=defl,psi=psi,zh=zh,g=g)
if __name__=="__main__":
    out={}
    for name,(va,fill,dslm,bdeg,T) in CF.items():
        S=build(va,fill,dslm); B=np.deg2rad(bdeg); w=dslm/2
        G=geom(S,T,B); G0=geom(S,T,B,kick=False)
        sep=S.d*G["psi"]; sep0=S.d*G0["psi"]
        # min beta for chief-ray separation at P >= 3w (1/e^2 edges + margin) at this speed
        def minsep(b,k): g=geom(S,T,np.deg2rad(b),kick=k,n=201); return (S.d*g["psi"]).min()
        bs=np.arange(4,30.01,0.25); ms=np.array([minsep(b,True) for b in bs]); ms0=np.array([minsep(b,False) for b in bs])
        need=3*w; bmin=float(bs[np.argmax(ms>=need)]); bmin0=float(bs[np.argmax(ms0>=need)])
        # trap lateral shift during the move (simulated)
        sim=Sim(S,N=4096 if dslm>1.8e-3 else 2048,dx=4e-6,zspan=25,nz=201); sim.refine=True
        tr=Trajectory(S.B_eff(S.D_full()),T); ph,sl=holo_tilted(S,tr,B,x); taus=np.linspace(0,1,41)
        r=run_tilt(sim,tr,holo_fn(x,ph),B,taus)
        ana=aodsim.LAM*S.f_obj*np.interp(np.linspace(0,1,401),G["tau"],G["g"])/(2*np.pi*S.M_post)*1.03
        out[name]=dict(beta=bdeg,T=T,d=S.d,w=w,tau=G["tau"].tolist(),aoi=G["aoi"].tolist(),defl=G["defl"].tolist(),sep=sep.tolist(),sep0=sep0.tolist(),
            bs=bs.tolist(),ms=ms.tolist(),ms0=ms0.tolist(),bmin=bmin,bmin0=bmin0,need=need,
            taus=taus.tolist(),xp=r[:,3].tolist(),ana=ana.tolist(),Dtrue=float(S.D_full()+r[-1,3]-r[0,3]),Daod=S.D_full())
        print(f"{name}: beta={bdeg} T={T*1e6:.0f}us d={S.d*1e3:.1f}mm  AOI {G['aoi'].min():.1f}-{G['aoi'].max():.1f} deg; hologram deflection {G['defl'][0]:+.2f} (start) / {G['defl'][-1]:+.2f} (end) deg;"
              f" chief sep at P min {sep.min()*1e3:.2f} mm (no kick {sep0.min()*1e3:.2f}); need 3w={need*1e3:.2f}; min beta {bmin} (no kick {bmin0});"
              f" shift at atoms start/end {r[0,3]*1e6:+.1f}/{r[-1,3]*1e6:+.1f} um (analytic {ana[0]*1e6:+.1f}/{ana[-1]*1e6:+.1f}); Dtrue {(S.D_full()+r[-1,3]-r[0,3])*1e6:.0f} um",flush=True)
    json.dump(out,open("sep.json","w"))
