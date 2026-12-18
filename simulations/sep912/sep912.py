import os as _os; ROOT=_os.environ.get('SLMAOD_ROOT', _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
import sys,json,numpy as np
sys.path.insert(0,ROOT+'/core/tilt2'); sys.path.insert(0,ROOT+'/simulations/sep')
import aodsim
from sep import geom,x
from tiltsim import *
from aodsim import System
LAM=0.912e-6
CF={"AA 1.5 mm":(650,6e-3,1.5e-3,10,314e-6),"AA 2 mm":(650,6e-3,2.0e-3,10,227e-6),
    "G&H 1.5 mm":(705,12e-3,1.5e-3,15,897e-6),"G&H 2 mm":(705,12e-3,2.0e-3,15,715e-6)}
def build(va,fill,dslm):
    aodsim.LAM=LAM; Mp=dslm/fill; th=LAM*30e6/(2*va*Mp)
    return System("x",va=va,A=1,B_full=30e6,M_pre=Mp,M_post=12e-3/dslm,d=6.14e-3/np.tan(th),w_slm=dslm/2)
out={}
for name,(va,fill,dslm,bdeg,T) in CF.items():
    S=build(va,fill,dslm); B=np.deg2rad(bdeg); w=dslm/2; lam=LAM
    G=geom(S,T,B); G0=geom(S,T,B,kick=False); sep=S.d*G["psi"]; sep0=S.d*G0["psi"]
    def minsep(b,k): g=geom(S,T,np.deg2rad(b),kick=k,n=201); return (S.d*g["psi"]).min()
    bs=np.arange(4,30.01,0.25); ms=np.array([minsep(b,True) for b in bs]); ms0=np.array([minsep(b,False) for b in bs])
    need=3*w; bmin=float(bs[np.argmax(ms>=need)]); bmin0=float(bs[np.argmax(ms0>=need)])
    sim=Sim(S,N=4096,dx=4e-6,zspan=25,nz=201); sim.refine=True
    tr=Trajectory(S.B_eff(S.D_full()),T); ph,sl=holo_tilted(S,tr,B,x); taus=np.linspace(0,1,41)
    E=[];C=[];A=[];V=[];XP=[]
    for tau in taus:
        t=tau*T; Ep=pupil_tilt(sim,tr,t,holo_fn(x,ph),B); I=abs(Ep)**2
        F=abs(np.fft.fft(Ep))**2; th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
        E.append(Ep);C.append((I*sim.xi).sum()/I.sum());A.append(lam*(F*sim.u).sum()/F.sum());V.append(vx)
        XP.append(sim._focus(Ep)[2])
    C,A,V,XP=map(np.array,(C,A,V,XP))
    ss=np.linspace(0,S.d,451); mw=[np.abs(C+s*(V+A)).max() for s in ss]; i=int(np.argmin(mw)); s=ss[i]
    res={}
    for lab_,sv in (("P",0.0),("P*",s)):
        II=[];zz=[]
        for Ep,vx in zip(E,V):
            u0=vx/np.sqrt(1+vx**2)/lam; kz0=np.sqrt(1/lam**2-u0**2); kz=np.sqrt(np.maximum(1/lam**2-(sim.u+u0)**2,0))
            Es=np.fft.ifft(np.fft.fft(Ep)*np.exp(2j*np.pi*sv*(kz-kz0+sim.u*vx)))*(np.abs((sim.xi+sv*vx)*S.M_post)<=10e-3)
            Ip,zp,_,_=sim._focus(Es); II.append(Ip/sim.I_ideal); zz.append(zp/S.zR)
        res[lab_]=dict(zmax=float(np.abs(zz).max()),Imin=float(min(II)),Iend=[float(II[0]),float(II[-1])])
    out[name]=dict(beta=bdeg,T=T,d=S.d,w=w,Mpost=S.M_post,tau=G["tau"].tolist(),aoi=G["aoi"].tolist(),defl=G["defl"].tolist(),sep=sep.tolist(),sep0=sep0.tolist(),
        bs=bs.tolist(),ms=ms.tolist(),ms0=ms0.tolist(),bmin=bmin,bmin0=bmin0,need=need,taus=taus.tolist(),xp=XP.tolist(),
        walk=(C*S.M_post).tolist(),walkcurve_Pstar=((C+s*(V+A))*S.M_post).tolist(),s=float(s),res=res,Daod=S.D_full(),Dtrue=float(S.D_full()+XP[-1]-XP[0]))
    print(f"{name}: d={S.d*1e3:.1f} AOI {G['aoi'].min():.1f}-{G['aoi'].max():.1f}; defl {G['defl'][0]:+.2f}/{G['defl'][-1]:+.2f}; sep min {sep.min()*1e3:.2f} (no kick {sep0.min()*1e3:.2f}); bmin {bmin} ({bmin0});"
          f" shift {XP[0]*1e6:+.1f}/{XP[-1]*1e6:+.1f} um; walk P {np.abs(C).max()*S.M_post*1e3:.1f} mm (ends {abs(C[0])*S.M_post*1e3:.1f}/{abs(C[-1])*S.M_post*1e3:.1f}); s {s*1e3:.1f} walk P* {mw[i]*S.M_post*1e3:.2f}; res {res}",flush=True)
json.dump(out,open(ROOT+'/simulations/sep912/sep912.json','w'))
