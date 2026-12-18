import os as _os; ROOT=_os.environ.get('SLMAOD_ROOT', _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
import sys,json,numpy as np; sys.path.insert(0,ROOT+'/core/tilt2')
from sep import build,x,CF
from tiltsim import *
d=json.load(open('sep.json'))
for name,(va,fill,dslm,bdeg,T) in CF.items():
    S=build(va,fill,dslm); B=np.deg2rad(bdeg); sim=Sim(S,N=4096,dx=4e-6,zspan=25,nz=201)
    tr=Trajectory(S.B_eff(S.D_full()),T); ph,sl=holo_tilted(S,tr,B,x); taus=np.linspace(0,1,41); w=[]
    for tau in taus:
        Ep=pupil_tilt(sim,tr,tau*T,holo_fn(x,ph),B); I=abs(Ep)**2; w.append(float((I*sim.xi).sum()/I.sum()*S.M_post))
    d[name]["walk"]=w; d[name]["Mpost"]=S.M_post; print(name,round(max(abs(np.array(w)))*1e3,1),flush=True)
json.dump(d,open('sep.json','w'))
