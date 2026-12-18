import os as _os; ROOT=_os.environ.get('SLMAOD_ROOT', _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
import sys,numpy as np; sys.path.insert(0,ROOT+'/core/tilt2')
from tiltsim import *
B=np.deg2rad(20); x=np.arange(-9e-3,9e-3,2e-6)
S=mk('GH',1.06e-6,2e-3); D=S.D_full(); sim=Sim(S,N=4096,dx=4e-6,zspan=25,nz=201); sim.refine=True
T=654.16e-6; tr=Trajectory(S.B_eff(D),T); ph,sl=holo_tilted(S,tr,B,x)
taus=np.r_[np.linspace(0,0.25,51),np.linspace(0.75,1,51)]
r=run_tilt(sim,tr,holo_fn(x,ph),B,taus); i=np.argmax(abs(r[:,1]))
print("fine tau grid: max|z|=%.3f at tau=%.3f minI=%.3f"%(abs(r[i,1]),r[i,0],r[:,2].min()))
