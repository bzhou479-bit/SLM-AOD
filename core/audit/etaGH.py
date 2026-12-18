import os as _os; ROOT=_os.environ.get('SLMAOD_ROOT', _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
import numpy as np, json, sys
sys.path.insert(0,ROOT+'/core/tilt2')
import effT, aodsim
from tiltsim import *
x=np.arange(-9e-3,9e-3,2e-6); B=np.deg2rad(15); effT.B=B; taus=np.linspace(0,1,41)
def build(dslm,lam):
    aodsim.LAM=lam; Mp=dslm/12e-3; th=lam*30e6/(2*705*Mp)
    return System("GH",va=705,A=15e-3,B_full=30e6,M_pre=Mp,M_post=12e-3/dslm,d=6.14e-3/np.tan(th),w_slm=dslm/2)
def shift(S,D,T):
    sl=holo_tilted(S,Trajectory(S.B_eff(D),T),B,x)[1]; return 1.03*(sl.max()-sl.min())*aodsim.LAM/(2*np.pi)*S.f_obj/S.M_post
def D200(S,T):
    lo,hi=20e-6,200e-6
    for _ in range(30):
        m=0.5*(lo+hi)
        if m+shift(S,m,T)>200e-6: hi=m
        else: lo=m
    return 0.5*(lo+hi)
Tg=np.geomspace(15e-6,2e-2,70); out={}
for lam in (1.06e-6,0.912e-6):
  for dslm in (1.5e-3,2.0e-3):
    S=build(dslm,lam); Df=S.D_full(); key=f"{lam*1e9:.0f}_{dslm*1e3:.1f}"; out[key]={}
    for mv in ("full","200"):
        Ds=[Df if mv=="full" else D200(S,T) for T in Tg]
        res={}
        for dX in (6e-6,10e-6,14e-6):
            eta=np.array([effT.eta_curve(S,D,T,dX,taus)[0].min() for D,T in zip(Ds,Tg)])
            for tgt in ((0.1,0.2,0.3,0.7,0.9) if dX==10e-6 else (0.7,0.9)):
                ok=eta>=tgt
                if not ok.any(): res[f"{dX*1e6:.0f}_{tgt}"]=None; continue
                i=np.argmax(ok)   # first T (fast->slow ordering? Tg ascending: fast first)
                # Tg ascending: fastest T first; need slowest-to-fast first failure -> find last index where fails, then interpolate
                j=len(Tg)-1
                while j>0 and ok[j-1]: j-=1
                if j==0: Tc=Tg[0]
                else: Tc=float(np.exp(np.interp(tgt,[eta[j-1],eta[j]],[np.log(Tg[j-1]),np.log(Tg[j])])))
                D=Df if mv=="full" else D200(S,Tc); Dt=D+shift(S,D,Tc)
                res[f"{dX*1e6:.0f}_{tgt}"]=dict(T=Tc,v=Dt/Tc,Dtrue=Dt)
        out[key][mv]=res; print(key,mv,{k:(round(v['v'],2),round(v['Dtrue']*1e6)) if v else None for k,v in res.items()},flush=True)
json.dump(out,open("etaGH15.json","w"),indent=1)
