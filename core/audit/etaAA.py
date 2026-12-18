import os as _os; ROOT=_os.environ.get('SLMAOD_ROOT', _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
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
