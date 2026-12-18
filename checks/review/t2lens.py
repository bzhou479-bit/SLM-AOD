"""Real-lens tables for T2 (912 nm), saved to t2lens.npz.
L3 = AC508-100-B (Thorlabs catalog radii; flint thickness assumed 2 mm), stop at its paraxial front focal plane (P*).
L4 = the same doublet form scaled x6 (f = 600 mm), curved side toward L3 (representative long-focal doublet).
For chief-ray angle theta at P*:
  walk_real(theta) : chief-ray landing point on the objective BFP relative to the ideal lens [mm, real (inverted) T2 frame]
  dzt, dzs         : tangential (x, scan) / sagittal (y) focus shift at the intermediate image vs on-axis paraxial [mm],
                     L3 and L4 combined (negative = toward L3)."""
import numpy as np
from rt import *
def flip(L):
    zt=L[-1][0]; out=[]; ns=[1.0]+[n for _,_,n in L[:-1]]
    for (z,R,n),nb in zip(L[::-1],ns[::-1]): out.append((zt-z,-R,nb))
    return out
L3b=doublet(65.8,-56.0,-280.6,13.0,2.0,NLAK22,NSF6HT)
L3f=flip(L3b)
L4=doublet(65.8*6,-56.0*6,-280.6*6,13.0*6,2.0*6,NLAK22,NSF6HT)
def paraxial_ffp(L):
    th=1e-4; d=np.array([np.sin(th),0,np.cos(th)])
    def ang(z): P,D=trace(L,np.array([[0,0,z]])-2*d,d[None,:]); return D[0,0]
    a,b=-800.0,-1.0
    for _ in range(80):
        m=0.5*(a+b)
        if ang(a)*ang(m)<=0: b=m
        else: a=m
    return 0.5*(a+b)
def exit_angle(L,zst,th):
    d=np.array([np.sin(th),0,np.cos(th)]); P,D=trace(L,np.array([[0,0,zst]])-2*d,d[None,:]); return np.arctan2(D[0,0],D[0,2])
f3=efl(L3b)[0]; f4=efl(L4)[0]
th=np.linspace(0,0.25,26)
out={}
# L4: parallel chief ray at height h -> landing offset e on its paraxial back focal plane; field defocus via reversed trace
L4r=flip(L4); z4=paraxial_ffp(L4r)          # stop at the BFP (front focal plane of the reversed lens)
f04=foci(L4r,z4,1e-4)
for name,L in (("built",L3b),("flipped",L3f)):
    z3=paraxial_ffp(L); f0=foci(L,z3,1e-4); W=[];T=[];Sg=[]
    for t in th:
        al=exit_angle(L,z3,t) if t>0 else 0.0
        h=f3*np.tan(t); ph=np.arctan(h/f4)
        e=-f4*exit_angle(L4r,z4,ph) if t>0 else 0.0   # reversed-lens pupil error -> landing offset (same sign as h when over-converging is +)
        F=foci(L,z3,max(t,1e-4)); F4=foci(L4r,z4,max(ph,1e-4))
        W.append(f4*np.tan(al)+e)
        T.append((F['t']-f0['t'])+(F4['t']-f04['t'])); Sg.append((F['s']-f0['s'])+(F4['s']-f04['s']))
    out[name+"_walk"]=np.array(W); out[name+"_dzt"]=np.array(T); out[name+"_dzs"]=np.array(Sg)
    print(name, "f3 %.1f f4 %.1f"%(f3,f4))
    for i in range(0,26,4): print("  theta %3.0f mrad: walk %+6.2f mm  dzt %+6.2f  dzs %+6.2f mm (int.)"%(th[i]*1e3,W[i],T[i],Sg[i]))
np.savez("t2lens.npz",theta=th,f3=f3,f4=f4,**out)
