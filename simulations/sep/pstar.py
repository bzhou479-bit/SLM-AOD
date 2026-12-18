import os as _os; ROOT=_os.environ.get('SLMAOD_ROOT', _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
import sys,json,numpy as np; sys.path.insert(0,ROOT+'/core/tilt2')
from sep import build,x,CF
from tiltsim import *
import aodsim
out={}
for name,(va,fill,dslm,bdeg,T) in CF.items():
    S=build(va,fill,dslm); B=np.deg2rad(bdeg); lam=aodsim.LAM
    sim=Sim(S,N=4096,dx=4e-6,zspan=25,nz=201); sim.refine=True
    tr=Trajectory(S.B_eff(S.D_full()),T); ph,sl=holo_tilted(S,tr,B,x); taus=np.linspace(0,1,41)
    E=[];C=[];A=[];V=[]
    for tau in taus:
        t=tau*T; Ep=pupil_tilt(sim,tr,t,holo_fn(x,ph),B); I=abs(Ep)**2; c=(I*sim.xi).sum()/I.sum()
        F=abs(np.fft.fft(Ep))**2; uc=(F*sim.u).sum()/F.sum()
        th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
        E.append(Ep);C.append(c);A.append(lam*uc);V.append(vx)
    C=np.array(C);A=np.array(A);V=np.array(V)
    ss=np.linspace(0,S.d,451); mw=[np.abs(C+s*(V+A)).max() for s in ss]; i=int(np.argmin(mw)); s=ss[i]
    walk0=np.abs(C).max()*S.M_post; walk1=mw[i]*S.M_post
    # trap with a finite objective aperture, imaging P (s=0) vs P* (s opt)
    res={}
    for R in (7.2e-3,10e-3):
        for lab_,sv in (("P",0.0),("P*",s)):
            zz=[];II=[]
            for Ep,vx in zip(E,V):
                k0=1/lam; u0=vx/np.sqrt(1+vx**2)/lam; kz0=np.sqrt(k0**2-u0**2); kz=np.sqrt(np.maximum(k0**2-(sim.u+u0)**2,0))
                Es=np.fft.ifft(np.fft.fft(Ep)*np.exp(2j*np.pi*sv*(kz-kz0+sim.u*vx)))
                Es=Es*(np.abs((sim.xi+sv*vx)*S.M_post)<=R)
                Ip,zp,xp,_=sim._focus(Es); zz.append(zp/S.zR); II.append(Ip/sim.I_ideal)
            res[f"{lab_} R={R*1e3:.1f}"]=dict(zmax=float(np.abs(zz).max()),Imin=float(min(II)),Iend=[float(II[0]),float(II[-1])])
    out[name]=dict(s=float(s),d=S.d,walk_P=walk0,walk_Pstar=walk1,res=res,walkcurve_Pstar=((C+s*(V+A))*S.M_post).tolist())
    print(f"{name}: image P* at s = {s*1e3:.1f} mm from P toward the SLM (d = {S.d*1e3:.1f}); max pupil walk {walk0*1e3:.1f} -> {walk1*1e3:.2f} mm",flush=True)
    for k,v in res.items(): print("   ",k,{q:(round(w,2) if not isinstance(w,list) else [round(a,2) for a in w]) for q,w in v.items()},flush=True)
json.dump(out,open('pstar.json','w'))
