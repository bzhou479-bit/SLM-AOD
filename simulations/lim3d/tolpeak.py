"""Minimum 3D trap peak (x ideal) over the move vs the three setup errors (the depth floor of the 3D criterion is 0.2)."""
import sys as _s; ARGS=list(_s.argv)
from split3d import *
t=json.load(open('tol3d.json'))
def peakmin(key,mode,T,s0,ds=0.0,reg=0.0,dd=0.0,NS=80):
    c,S,sim,B=getsim(key,False); lam=c[3]; D=D_for(S,B,mode,T); tr=Trajectory(S.B_eff(D),T)
    ph,sl=holo_tilted(S,tr,B,x); fine=float(np.abs(sl).max())>550e3; c,S,sim,B=getsim(key,fine); Xo=S.M_post*sim.xi
    fn=(lambda q: np.interp(q-reg,x,ph)) if reg else holo_fn(x,ph); s=s0+ds; d0=S.d; S.d=d0+dd; pk=[]
    g=sim.gauss.astype(complex); m=np.abs(g)>1e-7*np.abs(g).max()
    J0=(np.abs((np.exp(-1j*np.pi*Xo[m][None,:]**2*(zg*S.zR)[:,None]/(lam*S.f_obj**2))*g[m][None,:])@np.exp(-2j*np.pi*np.outer(Xo[m],xg*S.w0)/(lam*S.f_obj)))**2*Iy[:,None]).max()
    try:
        for tt in np.linspace(0,T,NS):
            Ep=pupil_tilt(sim,tr,tt,fn,B); th=theta_P(S,tr.fdev(tt)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
            u0=vx/np.sqrt(1+vx**2)/lam; kz0=np.sqrt(1/lam**2-u0**2); kz=np.sqrt(np.maximum(1/lam**2-(sim.u+u0)**2,0))
            Es=np.fft.ifft(np.fft.fft(Ep)*np.exp(2j*np.pi*s*(kz-kz0+sim.u*vx)))*(np.abs((sim.xi+s*vx)*S.M_post)<=RAP)
            n0=(sim.NP-sim.N)//2; F=np.zeros(sim.NP,complex); F[n0:n0+sim.N]=Es; P=np.abs(np.fft.fftshift(np.fft.fft(np.fft.ifftshift(F))))**2; xc=(P*sim.xa).sum()/P.sum()
            mm=np.abs(Es)>1e-7*np.abs(Es).max(); E=Es[mm]; X=(Xo+S.M_post*s*vx)[mm]
            J=np.abs((np.exp(-1j*np.pi*X[None,:]**2*(zg*S.zR)[:,None]/(lam*S.f_obj**2))*E[None,:])@np.exp(-2j*np.pi*np.outer(X,xc+xg*S.w0)/(lam*S.f_obj)))**2*Iy[:,None]
            pk.append(J.max()/J0)
    finally: S.d=d0
    return float(min(pk))
case=ARGS[1]; key,mode=dict(full=("GH_912_2.0_b20","full"),m200=("GH_912_2.0_b20","200"))[case]; T=t[case]['T']; s0=t[case]['s0']
print(case,"nominal",round(peakmin(key,mode,T,s0),2),flush=True)
for par,vals in (("ds",[-8e-3,-4e-3,-2e-3,-1e-3,1e-3,2e-3,4e-3,8e-3]),("reg",[-200e-6,-100e-6,100e-6,200e-6]),("dd",[-4e-3,-2e-3,2e-3,4e-3])):
    for v in vals: print(f"{case} {par} {v*1e3 if par!='reg' else v*1e6:+g}: peak min {peakmin(key,mode,T,s0,**{par:v}):.2f}",flush=True)
