"""Convert the fitted LC kernel (Gaussian sigma in pixels) into the Efron flyback width dX used for the speed limits,
and give blazed first-order efficiency vs period (same model as audit/fringe.py)."""
import numpy as np, json
sig_px=json.load(open('fitbin.json'))['sigma_px']
def eta(Lam,sig,p,dx=0.01):
    x=np.arange(0,Lam*20,dx); xc=(np.floor(x/p)+0.5)*p; ph=np.mod(2*np.pi*xc/Lam,2*np.pi)
    if sig>0:
        k=np.arange(-6*sig,6*sig+dx,dx); g=np.exp(-k**2/2/sig**2); g/=g.sum()
        ph=np.convolve(np.pad(ph,(len(k)//2,len(k)//2),mode='wrap'),g,'valid')[:len(x)]
    return abs(np.mean(np.exp(1j*ph)*np.exp(-2j*np.pi*x/Lam)))**2
out={}
for name,p in (("PLUTO-2.1",8.0),("GAEA-2.1",3.74)):
    sig=sig_px*p; Lb=40*p
    dX=(1-np.sqrt(eta(Lb,sig,p)/eta(Lb,0,p)))*Lb
    out[name]=dict(sigma_um=sig,dX_um=dX)
    print("%s: kernel sigma %.2f um -> Efron flyback width dX = %.2f um (%.2f px)"%(name,sig,dX,dX/p))
    for npx in (2,3,4,5,8,16):
        Lam=npx*p; e=eta(Lam,sig,p); print("   blazed period %2d px (%5.1f um): 1st order %.3f | Efron (1-dX/L)^2 x sinc^2 %.3f"%(npx,Lam,e,(1-dX/Lam)**2*np.sinc(1/npx)**2))
json.dump(out,open('dx.json','w'),indent=1)
