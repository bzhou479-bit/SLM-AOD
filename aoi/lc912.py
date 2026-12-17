"""LC angle-of-incidence table (SLM page 8.7) at the 912 nm sweep angles: AA 10 deg +-4.8 deg, G&H 15 deg +-8.9 deg (1.5 mm SLM beam)."""
import numpy as np
from lc import stroke,pol_rot
d=np.deg2rad; psis=d(np.linspace(2,80,40))
def geo(name,beta,half):
    th=d(np.linspace(-half,half,41)); B=d(beta)
    G={"dir along scan, POI along scan (setup)":(lambda t:(B+t,0.0),"x"),
       "dir perp scan, POI along scan":(lambda t:(B+t,0.0),"y"),
       "dir along scan, POI perp scan":(lambda t:(t,B),"x"),
       "dir perp scan, POI perp scan":(lambda t:(t,B),"y")}
    out={}
    for k,(f,dr) in G.items():
        s0=stroke(0,0,dr); S=np.array([stroke(*f(t),dr)/s0-1 for t in th])*100
        X=np.array([[np.sin(pol_rot(*f(t),p,dr))**2 for p in psis] for t in th])*100
        out[k]=(S.min(),S.max(),S.max()-S.min(),X.mean(),X.max(),X[[0,-1]].mean())
    return out
A=geo("AA",10,4.8); G=geo("GH",15,8.9)
for k in A:
    a=A[k]; g=G[k]
    print(f"{k:42s} stroke vs normal AA {a[0]:+.1f}..{a[1]:+.1f}%  GH {g[0]:+.1f}..{g[1]:+.1f}% | variation AA {a[2]:.1f} GH {g[2]:.1f}% | crosspol mean AA {a[3]:.2f} GH {g[3]:.2f}% max {a[4]:.1f}/{g[4]:.1f}% edges {a[5]:.2f}/{g[5]:.2f}")
