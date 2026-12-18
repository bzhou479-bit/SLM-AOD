"""Setup speed limits with the flyback width derived from the vendor's binary-grating data (vendor/fitbin.py, dx.py)."""
import sys as _s; ARGS=list(_s.argv)
from common import *
from slmlim import bis, scan
KEY="GH_912_2.0_b20"
c,S,sim,B=setup(KEY); Th=c[5]
res={}
for nm,p,dXs in (("PLUTO",8e-6,(10e-6,7.7e-6,6.6e-6)),("GAEA",3.74e-6,(4e-6,3.6e-6,3.1e-6))):
    Tn=scan(lambda T: slope(S,B,D_for(S,B,'full',T),T)<=np.pi/p,Th)
    for dX in dXs:
        Te=scan(lambda T: eta_min(S,D_for(S,B,'full',T),T,dX)>=0.2,Th)
        T=max(Te,Tn); D=D_for(S,B,'full',T); D=D+ashift(S,B,D,T)
        res[f"{nm}_{dX*1e6:.1f}"]=dict(T_eff=Te,T_nyq=Tn,T=T,D=D,v=D/T)
        print(f"{nm} dX={dX*1e6:4.1f} um: eff limit {Te*1e6:5.0f} us, Nyquist {Tn*1e6:5.0f} us -> {T*1e6:5.0f} us, {D*1e6:5.0f} um, {D/T:.2f} m/s",flush=True)
json.dump(res,open('vendor_lim.json','w'),indent=1)
