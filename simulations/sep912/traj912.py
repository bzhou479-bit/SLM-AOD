import os as _os; ROOT=_os.environ.get('SLMAOD_ROOT', _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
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
