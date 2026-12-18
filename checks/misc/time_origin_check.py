"""Check (2026-12-14): the simulator measures the acoustic delay from the beam center (aodsim.Sim.pupil).
Physically the transducer sits at the aperture edge. The physical field at time t equals the simulated field
at t - 10.6 us up to piston and tilt, and the tilt equals the deflection the simulator uses at that time."""
import sys; sys.path.insert(0,'../../core/tilt2')
import numpy as np, aodsim
from aodsim import Trajectory
va=705.0; T=763.1e-6; tr=Trajectory(30e6,T)
X=np.linspace(-7.5e-3,7.5e-3,3001); Xtr=-7.5e-3; td=-Xtr/va
phi_sim=lambda X,t: -(tr.Phi(t-X/va)-tr.Phi(t))-2*np.pi*tr.fdev(t)*X/va
phi_true=lambda X,t: -tr.Phi(t-(X-Xtr)/va)
wr=wt=0
for t in np.linspace(-20e-6,T+40e-6,400):
    r=phi_true(X,t)-phi_sim(X,t-td); c=np.polyfit(X,r,1)
    wr=max(wr,np.abs(r-np.polyval(c,X)).max()); wt=max(wt,abs(c[0]-2*np.pi*tr.fdev(t-td)/va)*7.5e-3)
print("delay %.2f us | beyond piston+tilt %.1e rad | tilt mismatch %.1e rad"%(td*1e6,wr,wt))
# output: delay 10.64 us | beyond piston+tilt 1.7e-10 rad | tilt mismatch 2.8e-11 rad
