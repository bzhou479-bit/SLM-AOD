import numpy as np
from rt import *
L3=doublet(65.8,-56.0,-280.6,13.0,2.0,NLAK22,NSF6HT)
def chief_exit_angle(surfs,zstop,th=0.05):
    d=np.array([np.sin(th),0,np.cos(th)])
    P,D=trace(surfs,np.array([[0,0,zstop]])-2*d,d[None,:]); return D[0,0]
# front focal plane: chief ray exits parallel
a,b=-150.0,-50.0
for _ in range(60):
    m=0.5*(a+b)
    if chief_exit_angle(L3,a)*chief_exit_angle(L3,m)<=0: b=m
    else: a=m
zst=0.5*(a+b); print("stop (front focal plane) at z=%.2f mm before vertex"%zst)
f0=foci(L3,zst,1e-4)
print("paraxial-ish focus z=%.3f"%f0['t'])
print(" theta(mrad)  h_int(mm)  dz_t(mm)  dz_s(mm)  t-s(mm)")
res=[]
for th in [0.05,0.10,0.145,0.18,0.207,0.23]:
    F=foci(L3,zst,th)
    res.append((th,F['h'],F['t']-f0['t'],F['s']-f0['s']))
    print("  %5.0f      %6.2f    %+7.3f   %+7.3f   %+7.3f"%(th*1e3,F['h'],F['t']-f0['t'],F['s']-f0['s'],F['t']-F['s']))
np.save('L3_foci.npy',np.array(res))
