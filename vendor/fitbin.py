"""Fit the vendor's binary-grating zeroth-order curves with a pixel model:
phase = binary 0/phi(g) pixel pattern (period N px) convolved with a Gaussian LC kernel (sigma, in px),
zeroth order = q + (1-q)|<exp(i phase)>|^2 (q: unmodulated light, adds in power), LUT phi(g) cubic in g."""
import numpy as np, json
from scipy.optimize import least_squares
D=json.load(open('binary0_digitized.json')); S=32   # subsamples per pixel
def amp0(N,phi,sig):
    x=np.arange(N*S); ph=np.where((x//S)<N//2,0.0,1.0)
    if sig>0:
        L=N*S; d=np.arange(L)/S; d=np.minimum(d,N-d)
        g=sum(np.exp(-((d+m*N)/sig)**2/2)+(np.exp(-((m*N-d)/sig)**2/2) if m>0 else 0) for m in range(0,8)); g/=g.sum()
        ph=np.real(np.fft.ifft(np.fft.fft(ph)*np.fft.fft(g)))
    return np.mean(np.exp(1j*np.outer(phi,ph)),axis=1)
def lut(g,a): t=g/255; return 2*np.pi*(a[0]*t+a[1]*t**2+a[2]*t**3)
def model(p,N,g):
    sig,q,s,a1,a2,a3=p; return s*(q+(1-q)*np.abs(amp0(N,lut(g,(a1,a2,a3)),sig))**2)
def res(p):
    r=[]
    for k,v in D.items():
        g=np.array(v['g']); y=np.array(v['eta'])/100; sel=slice(None,None,3)
        r.append(model(p,int(k),g[sel])-y[sel])
    return np.concatenate(r)
p0=[0.4,0.12,1.0,1.0,0.1,0.0]
f=least_squares(res,p0,bounds=([0,0,0.9,0,-2,-2],[3,0.5,1.1,3,2,2]))
p=f.x; rms=np.sqrt(np.mean(f.fun**2))
J=f.jac; cov=np.linalg.inv(J.T@J)*rms**2; err=np.sqrt(np.diag(cov))
names=['sigma_px','q','scale','a1','a2','a3']
for n,v,e in zip(names,p,err): print("%-9s %.4f +- %.4f"%(n,v,e))
print("rms residual %.2f %%"%(rms*100))
g2=np.linspace(0,255,2561); ph=lut(g2,p[3:]); print("gray for pi: %.0f, for 2pi: %.0f; phase at 255: %.2f pi"%(g2[np.argmin(abs(ph-np.pi))],g2[np.argmin(abs(ph-2*np.pi))],ph[-1]/np.pi))
json.dump(dict(zip(names,p.tolist()),rms=rms,err=err.tolist()),open('fitbin.json','w'))
# per-curve check
for k,v in D.items():
    g=np.array(v['g']); y=np.array(v['eta'])/100; m=model(p,int(k),g)
    print("  %2s px: rms %.2f %%, max |res| %.1f %%"%(k,100*np.sqrt(np.mean((m-y)**2)),100*np.abs(m-y).max()))
