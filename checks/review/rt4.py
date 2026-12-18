"""Compare relay first lens options: field curvature/astigmatism (focus shifts at the atoms)
and pupil aberration (residual beam walk on the objective BFP after the best L3 position)."""
import numpy as np
from rt import *
fobj=14.36
def system(kind):
    if kind=="AC508-100-B (as built)":
        return doublet(65.8,-56.0,-280.6,13.0,2.0,NLAK22,NSF6HT),100.0
    if kind=="AC508-100-B reversed":
        L=doublet(280.6,56.0,-65.8,2.0,13.0,NSF6HT,NLAK22); return L,100.0
    if kind=="2x f=200 doublet (Plossl), f=100":
        A=doublet(65.8*2,-56.0*2,-280.6*2,13.0,2.0,NLAK22,NSF6HT)   # f~200 (same form, thickness kept)
        B=[(-280.6*2*0+0,280.6*2,NSF6HT),(2.0,56.0*2,NLAK22),(2.0+13.0,-65.8*2,1.0)]  # reversed copy
        gap=2.0; zB=13.0+2.0+gap
        B=[(zB+z,R,n) for z,R,n in B]; return A+B,None
    if kind=="f=200 doublet (needs f4=1200)":
        return doublet(65.8*2,-56.0*2,-280.6*2,13.0*2,2.0*2,NLAK22,NSF6HT),200.0
def front_focus(L):
    def ang(z,th=0.03):
        d=np.array([np.sin(th),0,np.cos(th)]); P,D=trace(L,np.array([[0,0,z]])-2*d,d[None,:]); return D[0,0]
    a,b=-600.0,-5.0
    for _ in range(80):
        m=0.5*(a+b)
        if ang(a)*ang(m)<=0: b=m
        else: a=m
    return 0.5*(a+b)
for kind in ["AC508-100-B (as built)","AC508-100-B reversed","2x f=200 doublet (Plossl), f=100","f=200 doublet (needs f4=1200)"]:
    L,f=system(kind)
    if f is None: f=efl(L)[0]
    zst=front_focus(L); f4=6*f
    thmax=0.207
    ths=np.linspace(-thmax,thmax,41); al=[]
    for th in ths:
        d=np.array([np.sin(th),0,np.cos(th)]); P,D=trace(L,np.array([[0,0,zst]])-2*d,d[None,:]); al.append(D[0,0])
    al=np.array(al)
    # best linear removal (L3 position) in the minimax sense
    ks=np.linspace(-0.2,0.2,4001); res=[np.max(np.abs(al-k*ths)) for k in ks]; k=ks[np.argmin(res)]
    walk_res=f4*np.min(res)
    f0=foci(L,zst,1e-4); F=foci(L,zst,thmax); F2=foci(L,zst,0.145)
    m=(fobj/f4)**2*1e3/1.66   # mm at the intermediate image -> z_R at atoms
    print("%-36s EFL %.1f  BFP walk residual (+-mm) %.2f | at 207 mrad: x focus %+.2f z_R, y focus %+.2f z_R, x-y %+.2f z_R | at 145 mrad: x %+.2f y %+.2f"%(
        kind,f,walk_res,(F['t']-f0['t'])*m,(F['s']-f0['s'])*m,(F['t']-F['s'])*m,(F2['t']-f0['t'])*m,(F2['s']-f0['s'])*m))
