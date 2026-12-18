import os as _os; ROOT=_os.environ.get('SLMAOD_ROOT', _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
import sys,numpy as np; sys.path.insert(0,ROOT+'/core/tilt2')
from tiltsim import *
B=np.deg2rad(10); x=np.arange(-9e-3,9e-3,2e-6); taus=np.linspace(0,1,41)
S=mk('GH',1.06e-6,1.5e-3); D=S.D_full(); sim=Sim(S,N=2048,dx=4e-6,zspan=25,nz=201); sim.refine=True
for T in (420,440,460,500,550,600,650,700,750,800,880,1000):
    tr=Trajectory(S.B_eff(D),T*1e-6); ph,sl=holo_tilted(S,tr,B,x); r=run_tilt(sim,tr,holo_fn(x,ph),B,taus)
    i=np.argmax(abs(r[:,1])); Dt=D+r[-1,3]-r[0,3]
    print(f"T={T} us  max|z|={abs(r[i,1]):.2f} at tau={r[i,0]:.3f}  minI={r[:,2].min():.2f}  slope={abs(sl).max()/1e3:.0f} rad/mm  v_true={Dt/(T*1e-6):.2f} m/s",flush=True)
