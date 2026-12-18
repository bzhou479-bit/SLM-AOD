"""Tolerances of the setup (G&H 4085, 2 mm SLM beam, 20 deg) under the 3D no-split criterion.
Operating point: 10% slower than the practical limit for the GAEA SLM (full band: efficiency limit; 200 um: trap limit).
Hologram fixed to the nominal design; T2 at the nominal P* (s0). Errors: first T2 lens position (s), hologram registration
on the SLM, drift d. For each error and sign, steps grow until the trap splits; the last passing step is the tolerance."""
import sys as _s; ARGS=list(_s.argv)
from split3d import *
out_fn='tol3d.json'; res=json.load(open(out_fn)) if os.path.exists(out_fn) else {}
def run(key,mode,T,s0=None,ds=0.0,reg=0.0,dd=0.0,NS=120):
    c,S,sim,B=getsim(key,False); lam=c[3]; D=D_for(S,B,mode,T); tr=Trajectory(S.B_eff(D),T)
    ph,sl=holo_tilted(S,tr,B,x); fine=float(np.abs(sl).max())>550e3; c,S,sim,B=getsim(key,fine); Xo=S.M_post*sim.xi
    fn=(lambda q: np.interp(q-reg,x,ph)) if reg else holo_fn(x,ph)
    if s0 is None:
        C=[];A=[];V=[]
        for tau in taus:
            t=tau*T; Ep=pupil_tilt(sim,tr,t,fn,B); I=abs(Ep)**2; F=abs(np.fft.fft(Ep))**2
            th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
            C.append((I*sim.xi).sum()/I.sum()); A.append(lam*(F*sim.u).sum()/F.sum()); V.append(vx)
        C,A,V=map(np.array,(C,A,V)); ss=np.linspace(0,S.d,226); s0=float(ss[np.argmin([np.abs(C+q*(V+A)).max() for q in ss])])
    s=s0+ds; d0=S.d; S.d=d0+dd; rs=[]
    try:
        for t in np.linspace(0,T,NS):
            Ep=pupil_tilt(sim,tr,t,fn,B); th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
            u0=vx/np.sqrt(1+vx**2)/lam; kz0=np.sqrt(1/lam**2-u0**2); kz=np.sqrt(np.maximum(1/lam**2-(sim.u+u0)**2,0))
            Es=np.fft.ifft(np.fft.fft(Ep)*np.exp(2j*np.pi*s*(kz-kz0+sim.u*vx)))*(np.abs((sim.xi+s*vx)*S.M_post)<=RAP)
            n0=(sim.NP-sim.N)//2; F=np.zeros(sim.NP,complex); F[n0:n0+sim.N]=Es; P=np.abs(np.fft.fftshift(np.fft.fft(np.fft.ifftshift(F))))**2; xc=(P*sim.xa).sum()/P.sum()
            m=np.abs(Es)>1e-7*np.abs(Es).max(); E=Es[m]; X=(Xo+S.M_post*s*vx)[m]
            J=np.abs((np.exp(-1j*np.pi*X[None,:]**2*(zg*S.zR)[:,None]/(lam*S.f_obj**2))*E[None,:])@np.exp(-2j*np.pi*np.outer(X,xc+xg*S.w0)/(lam*S.f_obj)))**2*Iy[:,None]
            rs.append(ratio(J))
    finally: S.d=d0
    return s0, float(max(rs))
case=ARGS[1]; key,mode,T=dict(full=("GH_912_2.0_b20","full",1.1*352e-6),m200=("GH_912_2.0_b20","200",1.1*108e-6))[case]
R=res.get(case,{}); s0,r0=run(key,mode,T); R.update(T=T,s0=s0,nominal=r0); print(f"{case}: T={T*1e6:.0f} us s0={s0*1e3:.1f} mm nominal ratio {r0:.2f}",flush=True)
STEPS=dict(ds=[2e-3,4e-3,8e-3,16e-3],reg=[25e-6,50e-6,100e-6,200e-6],dd=[0.5e-3,1e-3,2e-3,4e-3])
for par,steps in STEPS.items():
    for sg in (-1,1):
        ok=0.0
        for v in steps:
            _,r=run(key,mode,T,s0=s0,**{par:sg*v}); print(f"  {case} {par} {sg*v*1e3 if par!='reg' else sg*v*1e6:+g} {'mm' if par!='reg' else 'um'}: ratio {r:.2f} -> {'SPLIT' if r>=0.5 else 'ok'}",flush=True)
            if r>=0.5: break
            ok=v
        R[f"{par}{'+' if sg>0 else '-'}"]=dict(ok=ok,first_fail=(v if r>=0.5 else None))
        res[case]=R; json.dump(res,open(out_fn,'w'),indent=1)
print("DONE",case,R,flush=True)
