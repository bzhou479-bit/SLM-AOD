"""Sensitivity of the alignment signals proposed in the alignment guide (912 nm setup)."""
import numpy as np
# 1) SLM knife edge: blazed grating for S > S0, flat below; fraction of the beam in the deflected spot vs S0
#    (a pi step is useless: a real field has a symmetric far field). Beam 1/e^2 radius along the surface ~1.1 mm.
from scipy.special import erfc
for w in (1.03e-3,1.12e-3):
    k=np.sqrt(2/np.pi)/w
    print("SLM knife edge, footprint radius %.2f mm: slope %.2f per mm -> 1e-3 power noise = %.1f um; 21-point erf fit ~%.1f um"%(w*1e3,k*1e-3,1e-3/k*1e6,1e-3/k*1e6/np.sqrt(21)*2))
# 2) clocking from two Y rows: offset difference / row separation
for dy in (2e-3,6.8e-3):
    print("clocking, rows %.1f mm apart on the SLM, 1 um per-row precision: %.3f deg"%(dy*1e3,np.degrees(np.sqrt(2)*1e-6/dy)))
# endpoint y offset at the atoms per degree (GAEA 387 us full band 3.15 um/deg; test move 1.15)
for nm,k_ in (("GAEA point",3.15),("test move",1.15)):
    print("clocking from parked-endpoint y offset (%s): 0.02 um centroid -> %.4f deg"%(nm,0.02/k_))
# 3) pivot plane: walk slope vs camera position; full band +-116 mrad at P
for sig in (0.5e-6,2e-6):
    print("pivot plane from walk vs z: centroid %.1f um -> P located to %.0f um per plane pair (fit over 5 planes ~ x0.6)"%(sig*1e6,sig/0.233*1e6))
# 4) zeroth-order walk on the BFP gives s directly: walk = Mpost*s*theta
for sig in (5e-6,20e-6):
    print("s from 0th-order BFP walk (+-116 mrad, Mpost 6): centroid %.0f um -> s to %.1f um"%(sig*1e6,sig/(6*0.233)*1e6))
# 5) bench axial magnification
f_b=100.0; fo=14.36; m=(f_b/fo)**2; zR=1.66; print("bench lens 100 mm: axial lengths x%.1f -> 0.1 zR = %.1f um at the bench (zR_bench %.0f um)"%(m,0.1*zR*m,zR*m))
print("L3-L4 spacing at the bench: %.1f um of focus per mm"%(0.57*m))
# 6) phase-scale by zeroth-order null of a binary grating: P0 = cos^2(phi/2); 1% power floor -> phi error
for floor in (1e-3,1e-2):
    print("binary-grating null: zeroth-order floor %.0e -> phase within %.1f %% of pi"%(floor,2*np.arcsin(np.sqrt(floor))/np.pi*100))
# 7) polarization to LC director: unmodulated light sin^2(psi)
for psi in (1,2,5): print("psi %d deg -> leak %.2f %%"%(psi,100*np.sin(np.radians(psi))**2))
# 8) beta from the RF->column map curvature: dS/dbeta ~ d*theta^2*sec^2(beta)
d=52.5; th=0.116; b=np.radians(20); print("SLM tilt from map: dS/dbeta = %.2f mm/rad -> 2 um => %.2f deg"%(d*th**2/np.cos(b)**2, np.degrees(2e-3/(d*th**2/np.cos(b)**2))))
# 9) L4 afocality by shear plate (insensitive) vs focus
f4=600; r=6; dl=0.3; print("L3-L4 spacing error %.1f mm -> wavefront sag over 6 mm radius %.1f nm (lambda/%.0f): shear plate too weak"%(dl,r**2/(2*f4**2/dl)*1e6,912/(r**2/(2*f4**2/dl)*1e6)))
