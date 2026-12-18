"""Fringing-limited efficiency in the in-plane tilted geometry.
Efron model eta = (1 - dX/Lambda)^2 on the SLM pixel coordinate S, with the redesigned (tilted) hologram.
dX = dX0 + LC walk-off: two passes through a ~2.8 um LC layer, 0.6 um at 10 deg AOI in air; AOI(S) = beta + theta(S)."""
import numpy as np, json, sys
from tiltsim import *
B=np.deg2rad(10); n_lc=1.6
w10=0.6e-6/np.tan(np.arcsin(np.sin(B)/n_lc))
walk=lambda aoi: w10*np.tan(np.arcsin(np.sin(np.abs(aoi))/n_lc))
Sx=np.arange(-9e-3,9e-3,1e-6)
def geom(S):
    x=Sx*np.cos(B); th=np.arctan(x/(S.d+x*np.tan(B))); return th, B+th
def eta_curve(S,D,T,dX0,taus=np.linspace(0,1,41),walk_on=True):
    tr=Trajectory(S.B_eff(D),T); _,sl=holo_tilted(S,tr,B,Sx)
    th,aoi=geom(S); dX=dX0+(walk(aoi) if walk_on else 0)
    eta=np.clip(1-dX*np.abs(sl)/(2*np.pi),0,1)**2
    LAM=aodsim.LAM; out=[]
    for tau in taus:
        t=tau*T; thc=theta_P(S,tr.fdev(t)); u0=np.sin(thc)/LAM; vx=u0/np.sqrt(1/LAM**2-u0**2)
        xh,zh=hit(S.d,vx,B); Sh=xh/np.cos(B); wS=S.w_slm/np.cos(B+thc)*np.cos(thc)
        wg=np.exp(-2*((Sx-Sh)/wS)**2); out.append((eta*wg).sum()/wg.sum())
    return np.array(out), np.abs(sl).max()/1e3
if __name__=="__main__":
    res={}
    Ts=np.geomspace(80e-6,2e-2,110)
    for lam in (1.06e-6,0.912e-6):
        for dslm in (1.5e-3,2e-3):
            for w in ("AA","GH"):
                S=mk(w,lam,dslm)
                for Dl in ("D200","Dfull"):
                    D=200e-6 if Dl=="D200" else S.D_full(); key=f"{w}_{lam*1e9:.0f}_{dslm*1e3:.1f}_{Dl}"; r={}
                    for dX0 in (6e-6,10e-6,14e-6):
                        e=np.array([eta_curve(S,D,T,dX0,np.linspace(0,1,21))[0].min() for T in Ts])
                        for tgt in (0.7,0.9):
                            ok=e>=tgt
                            if not ok.any(): r[f"{dX0*1e6:.0f}_{tgt}"]=None; continue
                            i=np.argmax(ok)
                            Tc=Ts[0] if i==0 else np.exp(np.interp(tgt,[e[i-1],e[i]],[np.log(Ts[i-1]),np.log(Ts[i])]))
                            r[f"{dX0*1e6:.0f}_{tgt}"]=float(D/Tc)
                    res[key]=r; print(key,r,flush=True)
    json.dump(res,open("effT.json","w"),indent=1)
