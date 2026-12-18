import numpy as np, json
from scipy.optimize import least_squares
import fitbin as F
def model_c(p,N,g):
    sig,c,s,a1,a2,a3=p; A=F.amp0(N,F.lut(g,(a1,a2,a3)),sig); return s*np.abs(c+(1-c)*A)**2
def res(p):
    r=[]
    for k,v in F.D.items():
        g=np.array(v['g']); y=np.array(v['eta'])/100; sel=slice(None,None,3); r.append(model_c(p,int(k),g[sel])-y[sel])
    return np.concatenate(r)
f=least_squares(res,[0.3,0.3,1,1,0.1,0],bounds=([0,-1,0.9,0,-2,-2],[3,1,1.1,3,2,2]))
print("coherent unmodulated model: sigma %.3f px, c %.3f, rms %.2f %%"%(f.x[0],f.x[1],100*np.sqrt(np.mean(f.fun**2))))
