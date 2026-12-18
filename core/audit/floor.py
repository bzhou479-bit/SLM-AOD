import os as _os; ROOT=_os.environ.get('SLMAOD_ROOT', _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
import sys,numpy as np; sys.path.insert(0,ROOT+'/core/tilt2')
from tiltsim import *
B=np.deg2rad(20); x=np.arange(-9e-3,9e-3,2e-6); taus=np.linspace(0,1,41)
S=mk('GH',1.06e-6,2e-3); D=S.D_full(); sim=Sim(S,N=4096,dx=4e-6,zspan=25,nz=201); sim.refine=True
for T in (0.65e-3,1.7e-3,3.4e-3,6.8e-3,13.6e-3):
    tr=Trajectory(S.B_eff(D),T); ph,sl=holo_tilted(S,tr,B,x); r=run_tilt(sim,tr,holo_fn(x,ph),B,taus)
    i=np.argmax(abs(r[:,1])); print(f"T={T*1e3:.2f}ms max|z|={abs(r[i,1]):.2f} at tau={r[i,0]:.3f}; z(0)={r[0,1]:.2f} z(1)={r[-1,1]:.2f} I(0)={r[0,2]:.2f} minI={r[:,2].min():.2f}",flush=True)
