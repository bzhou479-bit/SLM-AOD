"""Heating check for the RF designed for a min-jerk atom (dq_*, dc_*) vs the min-jerk RF (q_*, c_*) at the same move times; same method as dynL.py."""
import numpy as np, sys, json, os
from scipy.interpolate import RectBivariateSpline
from scipy.optimize import minimize
from dyn4 import simulate
from dyn3 import load, waiting_freqs
Uw=np.round(np.arange(0.3,3.0001,0.02),3); res=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'results',os.environ.get('OUT','dynD.json')))) if os.path.exists(os.path.join(os.path.dirname(os.path.abspath(__file__)),'results',os.environ.get('OUT','dynD.json'))) else {}
for f in sys.argv[1:]:
    r=simulate(f,Uw); E=r['E']; L=r['lost']; wz,wx,_=waiting_freqs(f)
    ts,zr,xr,J,w0,zR,T,xc,s=load(f); bots=[]
    for i in (0,len(ts)-1):
        sp=RectBivariateSpline(zr,xr,J[i]); iz,ix=np.unravel_index(J[i].argmax(),J[i].shape)
        b=minimize(lambda p:-sp.ev(p[0],p[1]),[zr[iz],xr[ix]],method='Nelder-Mead',options=dict(xatol=1e-7,fatol=1e-14)).x; bots.append((float(b[0]),float(b[1])))
    pk=J.reshape(len(ts),-1).max(1); mv=(ts>=0)&(ts<=T)
    sel=lambda lo,hi:(Uw>=lo-1e-9)&(Uw<=hi+1e-9)
    worst=float(E[sel(0.5,2)&~L].max()) if (sel(0.5,2)&~L).any() else float('nan')
    res[os.path.basename(f)]=dict(T=T,E=E.tolist(),lost=L.tolist(),Uw=Uw.tolist(),wz=wz,wx=wx,bottom=bots,peak=[float(pk[mv].min()),float(pk[mv].max())])
    json.dump(res,open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'results',os.environ.get('OUT','dynD.json')),'w'))
    lostb=Uw[L&sel(0.5,2)].tolist()
    print(f"{os.path.basename(f)}: E at 0.5/1/2 mK {np.interp(0.5,Uw,E):.1f}/{np.interp(1,Uw,E):.1f}/{np.interp(2,Uw,E):.1f} uK; worst 0.5-2 mK {worst:.1f} uK; "
          f"lost (0.3-3 mK) at {Uw[L].min() if L.any() else '-'}..{Uw[L].max() if L.any() else '-'} mK ({L.sum()} pts); waiting modes soft/stiff {wz:.2f}/{wx:.2f}; "
          f"bottom start z={bots[0][0]:+.2f} zR x={bots[0][1]:+.2f} w0, end z={bots[1][0]:+.2f} x={bots[1][1]:+.2f}; peak during move {pk[mv].min():.2f}-{pk[mv].max():.2f}",flush=True)
