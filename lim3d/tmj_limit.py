"""Efficiency-limited move time and 3D-trap check when the RF trajectory is designed for a min-jerk TRUE trajectory.
Usage: python tmj_limit.py PLUTO|GAEA"""
import sys as _s; ARGS=list(_s.argv)
from truemj import *
SLMS=dict(PLUTO=dict(dX=10e-6,Tlo=380e-6,Thi=560e-6,nyq=np.pi/8e-6),GAEA=dict(dX=4e-6,Tlo=285e-6,Thi=352e-6,nyq=np.pi/3.74e-6),
          GAEAv=dict(dX=3.6e-6,Tlo=250e-6,Thi=310e-6,nyq=np.pi/3.74e-6))   # GAEAv: flyback from the vendor binary-grating fit (2026-12-18)
cfg=SLMS[ARGS[1]]
def design_tr(T,iters=6,NS=61):
    c,S,sim,B=getsim(KEY,False); lam=c[3]; Bf=S.B_eff(S.D_full()); taus=np.linspace(0,1,NS); f=Bf*(S_mj(tg)-0.5)
    _,sl0=holo_tilted(S,TabTraj(T,f,Bf),B,x)
    if np.abs(sl0).max()>680e3: c,S,sim,B=getsim(KEY,True)      # 2 um pupil grid: avoid aliasing of steep holograms
    for k in range(iters):
        tr=TabTraj(T,f,Bf); Xs,sl=true_x(S,sim,tr,B,lam,taus); fs=tr.fdev(taus*T)
        o=np.argsort(fs); fo,xo=fs[o],np.maximum.accumulate(Xs[o]); keep=np.concatenate([[True],np.diff(fo)>1e-3]); fo,xo=fo[keep],xo[keep]
        if np.any(np.diff(Xs)<-1e-9): print("  warning: true x not monotonic at T",T*1e6,flush=True)
        fnew=np.interp(Xs[0]+(Xs[-1]-Xs[0])*S_mj(tg),xo,fo); fnew=np.maximum.accumulate(fnew)
        f=0.5*f+0.5*fnew if k<2 else fnew; f[0],f[-1]=fs[0],fs[-1]
    tr=TabTraj(T,f,Bf); Xs,sl=true_x(S,sim,tr,B,lam,np.linspace(0,1,121))
    return tr,S,B,Xs,sl
def trap(tr,NS=160):
    c,S,sim,B=getsim(KEY,False); lam=c[3]; T=tr.T
    ph,sl=holo_tilted(S,tr,B,x); fine=float(np.abs(sl).max())>550e3; c,S,sim,B=getsim(KEY,fine); Xo=S.M_post*sim.xi; fn=holo_fn(x,ph)
    C=[];A=[];V=[]
    for tau in taus:
        t=tau*T; Ep=pupil_tilt(sim,tr,t,fn,B); I=abs(Ep)**2; F=abs(np.fft.fft(Ep))**2
        th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
        C.append((I*sim.xi).sum()/I.sum()); A.append(lam*(F*sim.u).sum()/F.sum()); V.append(vx)
    C,A,V=map(np.array,(C,A,V)); ss=np.linspace(0,S.d,526); s=float(ss[np.argmin([np.abs(C+q*(V+A)).max() for q in ss])]); walk=float(np.abs(C+s*(V+A)).max()*S.M_post)
    g=sim.gauss.astype(complex); mm=np.abs(g)>1e-7*np.abs(g).max()
    J0=(np.abs((np.exp(-1j*np.pi*Xo[mm][None,:]**2*(zg*S.zR)[:,None]/(lam*S.f_obj**2))*g[mm][None,:])@np.exp(-2j*np.pi*np.outer(Xo[mm],xg*S.w0)/(lam*S.f_obj)))**2*Iy[:,None]).max()
    rs=[];pk=[]
    for t in np.linspace(0,T,NS):
        Ep=pupil_tilt(sim,tr,t,fn,B); th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
        u0=vx/np.sqrt(1+vx**2)/lam; kz0=np.sqrt(1/lam**2-u0**2); kz=np.sqrt(np.maximum(1/lam**2-(sim.u+u0)**2,0))
        Es=np.fft.ifft(np.fft.fft(Ep)*np.exp(2j*np.pi*s*(kz-kz0+sim.u*vx)))*(np.abs((sim.xi+s*vx)*S.M_post)<=RAP)
        n0=(sim.NP-sim.N)//2; F=np.zeros(sim.NP,complex); F[n0:n0+sim.N]=Es; P=np.abs(np.fft.fftshift(np.fft.fft(np.fft.ifftshift(F))))**2; xc=(P*sim.xa).sum()/P.sum()
        m=np.abs(Es)>1e-7*np.abs(Es).max(); E=Es[m]; X=(Xo+S.M_post*s*vx)[m]
        J=np.abs((np.exp(-1j*np.pi*X[None,:]**2*(zg*S.zR)[:,None]/(lam*S.f_obj**2))*E[None,:])@np.exp(-2j*np.pi*np.outer(X,xc+xg*S.w0)/(lam*S.f_obj)))**2*Iy[:,None]
        rs.append(ratio(J)); pk.append(J.max()/J0)
    return dict(s=s*1e3,walk=walk*1e3,ratio=float(max(rs)),peak=float(min(pk)),slope=float(np.abs(sl).max()/1e3),fine=fine)
res=dict(slm=ARGS[1]); lo,hi=cfg["Tlo"],cfg["Thi"]
def emin(T):
    tr,S,B,Xs,sl=design_tr(T); e=eta_traj(S,tr,B,cfg["dX"],np.linspace(0,1,81)); return float(e.min()),tr,Xs,sl
elo=emin(lo)[0]; ehi=emin(hi)[0]; print(ARGS[1],"bracket",lo,elo,hi,ehi,flush=True)
for i in range(5 if ARGS[1].startswith("GAEA") else 7):
    mid=np.sqrt(lo*hi); e=emin(mid)[0]; print(" ",mid*1e6,e,flush=True)
    if e>=0.2: hi=mid
    else: lo=mid
T=hi; e,tr,Xs,sl=emin(T); D=(Xs[-1]-Xs[0]); res.update(Tlim=T*1e6,eta=e,Dtrue=D*1e6,v=D/T,slope=sl/1e3,nyq_ok=bool(sl<cfg["nyq"]))
print("limit",res,flush=True)
res["trap_at_limit"]=trap(tr); print("trap",res["trap_at_limit"],flush=True)
tr2,S,B,Xs2,sl2=design_tr(1.1*T); res["op"]=dict(T=1.1*T*1e6,Dtrue=(Xs2[-1]-Xs2[0])*1e6,eta=float(eta_traj(S,tr2,B,cfg["dX"],np.linspace(0,1,81)).min()),trap=trap(tr2))
print("op",res["op"],flush=True)
json.dump(res,open(f"tmj_limit_{ARGS[1]}.json","w"),indent=1)
