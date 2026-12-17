"""GAEA-2.1 full-band efficiency/Nyquist limits for all efficiency-limited designs with the vendor-derived flyback width."""
import sys as _s; ARGS=list(_s.argv)
from common import *
from slmlim import bis, scan
res={}
for key in ("GH_912_1.5","GH_912_2.0","GH_912_2.0_b20","GH9_912_1.5","AA_912_1.5","AA_912_2.0","GH6_912_1.5"):
    c,S,sim,B=setup(key); Th=c[5]; Tn=scan(lambda T: slope(S,B,D_for(S,B,'full',T),T)<=np.pi/3.74e-6,Th); r={}
    for dX in (4e-6,3.6e-6,3.1e-6):
        Te=scan(lambda T: eta_min(S,D_for(S,B,'full',T),T,dX)>=0.2,Th); T=max(Te,Tn); D=D_for(S,B,'full',T); D=D+ashift(S,B,D,T)
        r[f"{dX*1e6:.1f}"]=dict(T_eff=Te,T_nyq=Tn,T=T,D=D,v=D/T)
        print(f"{key:15s} dX={dX*1e6:.1f}: eff {Te*1e6:5.0f} us, Nyq {Tn*1e6:5.0f} us -> {T*1e6:5.0f} us, {D*1e6:5.0f} um, {D/T:.2f} m/s",flush=True)
    res[key]=r
    json.dump(res,open('vendor_rows.json','w'),indent=1)
