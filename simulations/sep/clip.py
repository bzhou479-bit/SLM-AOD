import os as _os; ROOT=_os.environ.get('SLMAOD_ROOT', _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
import sys,json,numpy as np; sys.path.insert(0,ROOT+'/core/tilt2')
from sep import build,x,CF
from tiltsim import *
for name in ("G&H 2 mm","AA 1.5 mm"):
    va,fill,dslm,bdeg,T=CF[name]; S=build(va,fill,dslm); B=np.deg2rad(bdeg)
    sim=Sim(S,N=4096,dx=4e-6,zspan=25,nz=201); sim.refine=True
    tr=Trajectory(S.B_eff(S.D_full()),T); ph,sl=holo_tilted(S,tr,B,x)
    for R in (None,10e-3,7.2e-3):
        I0=sim._focus(sim.gauss*(1 if R is None else (abs(sim.xi*S.M_post)<=R)))[0]
        row=[]
        for tau in (0,0.25,0.5,0.75,1):
            Ep=pupil_tilt(sim,tr,tau*T,holo_fn(x,ph),B)
            if R: Ep=Ep*(abs(sim.xi*S.M_post)<=R)
            Ip,zp,xp,_=sim._focus(Ep); row.append(f"I={Ip/sim.I_ideal:.2f} z={zp/S.zR:+.2f}")
        print(name,"pupil radius",("none" if R is None else f"{R*1e3:.1f} mm (NA {R/S.f_obj:.2f})"),"| tau 0/.25/.5/.75/1:"," ; ".join(row),flush=True)
