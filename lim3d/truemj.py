"""Design the RF trajectory f(t) so that the TRUE atom trajectory (AOD + hologram deflection) is min-jerk.
The static hologram is indexed by beam position (i.e. by f), and its curvature at each position is set by the chirp
rate alpha when the beam is there, so the true position is a static map x = G(f) that depends on the whole alpha(f)
profile. Fixed-point iteration: f_k(t) -> hologram_k -> G_k(f) (simulated: atom x = f_obj (V + <angle>) / M_post from the
pupil field) -> f_{k+1}(t) = G_k^{-1}(X_mj(t)), X_mj min-jerk between G_k(f_start) and G_k(f_end).
Usage: python truemj.py 596,387"""
import sys as _s; ARGS=list(_s.argv)
from split3d import *
from scipy.interpolate import CubicSpline
import effT
KEY="GH_912_2.0_b20"; NT=401; tg=np.linspace(0,1,NT)
S_mj=lambda u: 10*u**3-15*u**4+6*u**5
class TabTraj:
    """Arbitrary monotonic RF trajectory, tabulated on tau in [0,1]; held at the end values outside."""
    def __init__(self,T,fdev_tab,B):
        self.T=T; self.B=B; self.sp=CubicSpline(tg*T,fdev_tab); self.ad=self.sp.antiderivative(); self.f0=fdev_tab[0]; self.f1=fdev_tab[-1]; self.I1=float(self.ad(T))
    def fdev(self,t):
        t=np.asarray(t,float); return np.where(t<0,self.f0,np.where(t>self.T,self.f1,self.sp(np.clip(t,0,self.T))))
    def alpha(self,t,h=None):
        t=np.asarray(t,float); return np.where((t<0)|(t>self.T),0.0,self.sp(np.clip(t,0,self.T),1))
    def acc(self,t): return self.sp(np.clip(t,0,self.T),2)
    def Phi(self,s):
        s=np.asarray(s,float); inside=self.ad(np.clip(s,0,self.T))
        return 2*np.pi*np.where(s<0,self.f0*s,np.where(s>self.T,self.I1+self.f1*(s-self.T),inside))
def true_x(S,sim,tr,B,lam,taus):
    _,sl=holo_tilted(S,tr,B,x); ph,_=holo_tilted(S,tr,B,x); fn=holo_fn(x,ph); X=[]
    for tau in taus:
        t=tau*tr.T; Ep=pupil_tilt(sim,tr,t,fn,B); Fq=np.abs(np.fft.fft(Ep))**2
        th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
        X.append(S.f_obj*(vx+lam*(Fq*sim.u).sum()/Fq.sum())/S.M_post)
    return np.array(X), float(np.abs(sl).max())
def eta_traj(S,tr,B,dX0,taus):
    _,sl=holo_tilted(S,tr,B,effT.Sx); lam=aodsim.LAM; out=[]
    for tau in taus:
        t=tau*tr.T; thc=theta_P(S,tr.fdev(t)); u0=np.sin(thc)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
        xh,zh=hit(S.d,vx,B); Sh=xh/np.cos(B); wS=S.w_slm/np.cos(B+thc)*np.cos(thc); aoi=B+thc
        eta=np.clip(1-(dX0+effT.walk(aoi))*np.abs(sl)/(2*np.pi),0,1)**2
        wg=np.exp(-2*((effT.Sx-Sh)/wS)**2); out.append((eta*wg).sum()/wg.sum())
    return np.array(out)
def kin(t,xv):
    sp=CubicSpline(t,xv); v=sp(t,1); a=sp(t,2); return v,a
def design(Tus,mode="full",D200=None,iters=8,NS=121):
    T=Tus*1e-6; c,S,sim,B=getsim(KEY,False); lam=c[3]
    D=S.D_full() if mode=="full" else D200; Bf=S.B_eff(D); taus=np.linspace(0,1,NS)
    f0=Bf*(S_mj(tg)-0.5); tr=TabTraj(T,f0,Bf); X0,sl0=true_x(S,sim,tr,B,lam,taus); base=dict(f=f0.copy(),X=X0,slope=sl0)
    f=f0.copy(); hist=[]
    for k in range(iters):
        tr=TabTraj(T,f,Bf); Xs,slk=true_x(S,sim,tr,B,lam,taus); fs=tr.fdev(taus*T)
        D_true=Xs[-1]-Xs[0]; tgt=Xs[0]+D_true*S_mj(taus); dev=np.abs(Xs-tgt).max()
        hist.append(dict(k=k,D_true=D_true*1e6,maxdev_um=dev*1e6,slope=slk/1e3)); print(Tus,mode,hist[-1],flush=True)
        G=CubicSpline(fs,Xs)                              # x = G(f), monotonic
        ff=np.linspace(fs[0],fs[-1],4001); xx=G(ff)
        Xt=Xs[0]+D_true*S_mj(tg); fnew=np.interp(Xt,xx,ff)
        f=0.5*f+0.5*fnew if k<2 else fnew                # damped first steps
        f[0],f[-1]=fs[0],fs[-1]
        if dev<2e-9: break
    tr=TabTraj(T,f,Bf); X1,sl1=true_x(S,sim,tr,B,lam,taus)
    t=taus*T; v0,a0=kin(t,X0); v1,a1=kin(t,X1); D0=X0[-1]-X0[0]; D1=X1[-1]-X1[0]
    trb=TabTraj(T,f0,Bf); al0=trb.alpha(t); al1=tr.alpha(t)
    dX=10e-6 if Tus>500 else 4e-6
    e0=eta_traj(S,trb,B,dX,np.linspace(0,1,81)); e1=eta_traj(S,tr,B,dX,np.linspace(0,1,81))
    mj=lambda D: dict(vpk=1.875*D/T, apk=5.7735*D/T**2)
    r=dict(T=Tus,mode=mode,hist=hist,
        base=dict(D=D0*1e6,vpk_over_avg=float(v0.max()/(D0/T)),apk=float(np.abs(a0).max()),dev_from_mj_um=float(np.abs(X0-X0[0]-D0*S_mj(taus)).max()*1e6),alpha_pk=float(al0.max()/1e12),slope=sl0/1e3,eta_min=float(e0.min())),
        design=dict(D=D1*1e6,vpk_over_avg=float(v1.max()/(D1/T)),apk=float(np.abs(a1).max()),dev_from_mj_um=float(np.abs(X1-X1[0]-D1*S_mj(taus)).max()*1e6),alpha_pk=float(al1.max()/1e12),slope=sl1/1e3,eta_min=float(e1.min())),
        mj_ideal=dict(apk_base=mj(D0)["apk"],apk_design=mj(D1)["apk"]),
        curves=dict(tau=taus.tolist(),X0=(X0*1e6).tolist(),X1=(X1*1e6).tolist(),f0=(TabTraj(T,f0,Bf).fdev(t)/1e6).tolist(),f1=(tr.fdev(t)/1e6).tolist(),
                    al0=(al0/1e12).tolist(),al1=(al1/1e12).tolist(),v0=v0.tolist(),v1=v1.tolist(),a0=a0.tolist(),a1=a1.tolist(),e0=e0.tolist(),e1=e1.tolist()))
    return r,tr
if __name__=="__main__":
    out={}
    for Tus in [float(a) for a in ARGS[1].split(',')]:
        r,_=design(Tus); out[f"{Tus:g}"]=r
        print({k:v for k,v in r.items() if k in ("base","design","mj_ideal")},flush=True)
        json.dump(out,open(f"truemj_{ARGS[1].replace(',','_')}.json","w"))
