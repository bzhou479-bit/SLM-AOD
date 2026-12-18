"""Rough axial-excitation estimate for the 763 us setup move (2026-12-14), after Bera, arXiv:2612.18225.
1D harmonic oscillator along the beam; trap minimum at half the simulated x-focus shift (astigmatic trap).
Caveat: the focus trace has 41 samples (19 us spacing, ~26 kHz Nyquist), below/at the axial frequencies:
treat as order-of-magnitude only; rerun with 2-5 us sampling."""
import json, numpy as np
from scipy.interpolate import CubicSpline
V=json.load(open('../../figures/viz/vizdata.json')); R=V['rows']; T=V['T']; zR=V['zR']
tau=np.array([r['tau'] for r in R]); zon=np.array([r['z_on'] for r in R]); zoff=np.array([r['z_off'] for r in R])
m=132.905*1.6605e-27; kB=1.380649e-23; t=np.linspace(0,T,40001)
for UmK in (0.5,1.0,2.0):
    wz=np.sqrt(2*UmK*1e-3*kB/(m*zR**2))
    for name,z in (("corrected",zon),("plain",zoff)):
        z0=CubicSpline(tau,z)(t/T)*zR/2; dz=np.gradient(z0,t)
        for fac in (1.0,0.85,0.7):
            w=fac*wz; A=abs(np.trapezoid(dz*np.exp(1j*w*t),t))
            print(f"U={UmK} mK f={w/2/np.pi/1e3:.1f} kHz {name}: {0.5*m*w**2*A**2/kB*1e6:.1f} uK")
