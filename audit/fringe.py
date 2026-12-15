import numpy as np
p=8.0; dx=0.05; L=4000.0
x=np.arange(0,L,dx)
def eta(Lam,sig,pix=True):
    if pix:
        xc=(np.floor(x/p)+0.5)*p; ph=np.mod(2*np.pi*xc/Lam,2*np.pi)
    else: ph=np.mod(2*np.pi*x/Lam,2*np.pi)
    if sig>0:
        k=np.arange(-6*sig,6*sig+dx,dx); g=np.exp(-k**2/2/sig**2); g/=g.sum()
        ph=np.convolve(np.pad(ph,(len(k)//2,len(k)//2),mode='wrap'),g,'valid')[:len(x)]
    E=np.exp(1j*ph); c=np.mean(E*np.exp(-2j*np.pi*x/Lam)); c0=np.mean(E)
    return abs(c)**2, abs(c0)**2
# calibrate sigma: Efron at large period with dX=10 (no pixel staircase for calibration -> use pix too, 200um)
from scipy.optimize import brentq
for dX in (6,10,14):
    s=brentq(lambda s: eta(200,s)[0]-(1-dX/200)**2,0.2,20)
    print(f"dX={dX}: sigma={s:.2f} um")
    for Lam in (16,18,20,24,28,32,40,60,100):
        e,e0=eta(Lam,s); ef=max(0,1-dX/Lam)**2; sc=np.sinc(p/Lam)**2
        print(f"  Lam={Lam:5.1f}um ({Lam/p:.2f} px)  model={e:.3f} (0th {e0:.3f})  Efron={ef:.3f}  Efron*sinc2={ef*sc:.3f}  pixel-only={eta(Lam,0)[0]:.3f}")
