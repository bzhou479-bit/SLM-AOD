import os as _os; ROOT=_os.environ.get('SLMAOD_ROOT', _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
import sys,numpy as np; sys.path.insert(0,ROOT+'/core/tilt2')
from tiltsim import *
B=np.deg2rad(10); x=np.arange(-9e-3,9e-3,1e-6); taus=np.linspace(0,1,41)
S=mk('AA',1.06e-6,1.5e-3); D=S.D_full()
for T in (268e-6,200e-6,180e-6):
    tr=Trajectory(S.B_eff(D),T); ph,sl=holo_tilted(S,tr,B,x)
    for N,dx in ((2048,4e-6),(8192,1e-6)):
        sim=Sim(S,N=N,dx=dx,zspan=25,nz=201); sim.refine=True
        r=run_tilt(sim,tr,holo_fn(x,ph),B,taus)
        print(f"T={T*1e6:.0f} slope={abs(sl).max()/1e3:.0f} dx={dx*1e6:.0f}um: max|z|={np.abs(r[:,1]).max():.2f} minI={r[:,2].min():.3f} C={(np.abs(r[:,1])+1-r[:,2]).max():.2f} xend={(r[-1,3]-r[0,3])*1e6:.1f}um",flush=True)
