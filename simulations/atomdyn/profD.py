import os as _os; ROOT=_os.environ.get("SLMAOD_ROOT", _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))); HERE=_os.path.dirname(_os.path.abspath(__file__))
"""DESIGN=1: RF trajectory designed for a min-jerk atom (lim3d/results/tmj_f_T*.npz); otherwise min-jerk RF.
2D (x,z) trap intensity of the moving tweezer for the current hologram designed for move time T.
x is measured from the smooth frame xc(t) = power centroid of the focal spot (lateral position the RF+hologram deliver).
Across-move axis (static tone) factor 1/sqrt(1+z^2) is applied later."""
import os,sys,numpy as np,time
os.chdir(ROOT+'/core/audit'); sys.argv=['x']
exec(open('prac.py').read().split("out={}")[0])
S,sim,B=build(CFG["GH_912_2.0_b20"]); effT.B=B; D=S.D_full(); lam=aodsim.LAM
CLIP=os.environ.get('CLIP')=='1'
if CLIP:   # hard 15 mm AOD aperture, as in audit/clipchk3.py
    S.A=15e-3; S.clip=True; sim=Sim(S,N=4096,dx=4e-6,zspan=25,nz=201); sim.refine=True
Xo=S.M_post*sim.xi; WIDE=os.environ.get('WIDE')=='1'
zg=(np.linspace(-7,7,141) if WIDE else np.linspace(-5,5,101))*S.zR; xr=(np.linspace(-7,7,141) if WIDE else np.linspace(-4,4,81))*S.w0
from scipy.interpolate import CubicSpline
class TabTraj:
    def __init__(self,T,tau,f,B):
        self.T=T; self.B=B; self.sp=CubicSpline(tau*T,f); self.ad=self.sp.antiderivative(); self.f0=f[0]; self.f1=f[-1]; self.I1=float(self.ad(T))
    def fdev(self,t):
        t=np.asarray(t,float); return np.where(t<0,self.f0,np.where(t>self.T,self.f1,self.sp(np.clip(t,0,self.T))))
    def alpha(self,t,h=None):
        t=np.asarray(t,float); return np.where((t<0)|(t>self.T),0.0,self.sp(np.clip(t,0,self.T),1))
    def Phi(self,s):
        s=np.asarray(s,float); inside=self.ad(np.clip(s,0,self.T))
        return 2*np.pi*np.where(s<0,self.f0*s,np.where(s>self.T,self.I1+self.f1*(s-self.T),inside))
DESIGN=os.environ.get('DESIGN')=='1'
def make_traj(T):
    if not DESIGN: return Trajectory(S.B_eff(D),T)
    z=np.load(f"{ROOT}/simulations/lim3d/results/tmj_f_T{T*1e6:.0f}.npz"); return TabTraj(float(z["T"]),z["tau"],z["f"],float(z["B"]))
def run(T):
    tr=make_traj(T); ph,_=holo_tilted(S,tr,B,x); fn=holo_fn(x,ph)
    C=[];A=[];V=[]
    for tau in taus:
        t=tau*T; Ep=pupil_tilt(sim,tr,t,fn,B); I=abs(Ep)**2; F=abs(np.fft.fft(Ep))**2
        th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
        C.append((I*sim.xi).sum()/I.sum()); A.append(lam*(F*sim.u).sum()/F.sum()); V.append(vx)
    C,A,V=map(np.array,(C,A,V)); ss=np.linspace(0,S.d,226); s=float(ss[np.argmin([np.abs(C+q*(V+A)).max() for q in ss])])
    def pupil(t):
        Ep=pupil_tilt(sim,tr,t,fn,B); th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
        u0=vx/np.sqrt(1+vx**2)/lam; kz0=np.sqrt(1/lam**2-u0**2); kz=np.sqrt(np.maximum(1/lam**2-(sim.u+u0)**2,0))
        return np.fft.ifft(np.fft.fft(Ep)*np.exp(2j*np.pi*s*(kz-kz0+sim.u*vx)))*(np.abs((sim.xi+s*vx)*S.M_post)<=RAP), vx
    def centroid(Es):
        n0=(sim.NP-sim.N)//2; F=np.zeros(sim.NP,complex); F[n0:n0+sim.N]=Es
        P=np.abs(np.fft.fftshift(np.fft.fft(np.fft.ifftshift(F))))**2; return (P*sim.xa).sum()/P.sum()
    def I2(Es,xc,vx=0.0,sP=0.0):
        m=np.abs(Es)>1e-7*np.abs(Es).max(); E=Es[m]; X=(Xo+S.M_post*sP*vx)[m]   # lab pupil coordinate M_post*(xi+s*vx)
        P=np.exp(-1j*np.pi*X[None,:]**2*zg[:,None]/(lam*S.f_obj**2))*E[None,:]
        return np.abs(P@np.exp(-2j*np.pi*np.outer(X,xc+xr)/(lam*S.f_obj)))**2
    g=sim.gauss.astype(complex); NORM=I2(g,centroid(g)).max()
    st=max(1.5e-6,T/500); ts=np.arange(-20e-6,T+20e-6+st/2,st); I=np.zeros((len(ts),len(zg),len(xr)),np.float32); XC=np.zeros(len(ts))
    t0=time.time()
    for i,t in enumerate(ts):
        Es,vx=pupil(t); XC[i]=centroid(Es); I[i]=I2(Es,XC[i],vx,s)/NORM
    np.savez(f"{HERE}/{'d' if DESIGN else ''}{'w' if WIDE else ''}{'c' if CLIP else 'q'}_T{T*1e6:.0f}.npz",ts=ts,zg=zg,xr=xr,I=I,XC=XC,zR=S.zR,w0=S.w0,T=T,s=s)
    print(f"T={T*1e6:.0f} us s={s*1e3:.1f} mm samples={len(ts)} {time.time()-t0:.0f}s",flush=True)
for T in [float(a)*1e-6 for a in os.environ['TS'].split(',')]: run(T)
