import numpy as np
p=8.0; dx=0.05; L=8000.0; x=np.arange(0,L,dx)
def orders(Lam,sig):
    xc=(np.floor(x/p)+0.5)*p; ph=np.mod(2*np.pi*xc/Lam,2*np.pi)
    k=np.arange(-6*sig,6*sig+dx,dx); g=np.exp(-k**2/2/sig**2); g/=g.sum()
    ph=np.convolve(np.pad(ph,(len(k)//2,len(k)//2),mode='wrap'),g,'valid')[:len(x)]
    E=np.exp(1j*ph); return {m:abs(np.mean(E*np.exp(-2j*np.pi*m*x/Lam)))**2 for m in (1,0,-1,2)}
for sig,dX in ((3.43,10),):
    for Lc in (18,24,40):
        acc={m:[] for m in (1,0,-1,2)}
        for Lam in np.linspace(Lc*0.95,Lc*1.05,9):
            o=orders(Lam,sig); [acc[m].append(o[m]) for m in o]
        a={m:np.mean(v) for m,v in acc.items()}
        print(f"dX={dX} Lam~{Lc}um: +1 {a[1]:.2f}  0th {a[0]:.2f}  -1 {a[-1]:.2f}  +2 {a[2]:.2f}  rest {1-sum(a.values()):.2f};  0th/+1 = {a[0]/a[1]:.2f}")
