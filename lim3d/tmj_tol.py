"""Tolerances with the RF designed for a min-jerk atom (setup, full band), 3D criterion: trap single (side lobe < 0.5) and
peak >= 0.2 of ideal. Hologram and RF fixed to the nominal design, T2 at the nominal P*. Errors: first T2 lens (ds),
hologram registration (reg), drift d (dd). Also reports the largest deviation of the atom path from min-jerk.
Usage: python tmj_tol.py 340   (needs results/tmj_f_T340.npz from tmj_save.py)"""
import sys as _s; ARGS=list(_s.argv)
from truemj import *
Tus=float(ARGS[1]); z=np.load(f"tmj_f_T{Tus:g}.npz"); T=float(z["T"])
def run(s0=None,ds=0.0,reg=0.0,dd=0.0,NS=120):
    c,S,sim,B=getsim(KEY,False); lam=c[3]; tr=TabTraj(T,z["f"],float(z["B"]))
    ph,sl=holo_tilted(S,tr,B,x); fine=float(np.abs(sl).max())>680e3; c,S,sim,B=getsim(KEY,fine); Xo=S.M_post*sim.xi
    fn=(lambda q: np.interp(q-reg,x,ph)) if reg else holo_fn(x,ph)
    if s0 is None:
        C=[];A=[];V=[]
        for tau in taus:
            t=tau*T; Ep=pupil_tilt(sim,tr,t,fn,B); I=abs(Ep)**2; F=abs(np.fft.fft(Ep))**2
            th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
            C.append((I*sim.xi).sum()/I.sum()); A.append(lam*(F*sim.u).sum()/F.sum()); V.append(vx)
        C,A,V=map(np.array,(C,A,V)); ss=np.linspace(0,S.d,526); s0=float(ss[np.argmin([np.abs(C+q*(V+A)).max() for q in ss])])
    s=s0+ds; d0=S.d; S.d=d0+dd; rs=[]; pk=[]; XA=[]; walk=0.0
    g=sim.gauss.astype(complex); mm=np.abs(g)>1e-7*np.abs(g).max()
    J0=(np.abs((np.exp(-1j*np.pi*Xo[mm][None,:]**2*(zg*S.zR)[:,None]/(lam*S.f_obj**2))*g[mm][None,:])@np.exp(-2j*np.pi*np.outer(Xo[mm],xg*S.w0)/(lam*S.f_obj)))**2*Iy[:,None]).max()
    tt=np.linspace(0,T,NS)
    try:
        for t in tt:
            Ep=pupil_tilt(sim,tr,t,fn,B); th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
            Fq=np.abs(np.fft.fft(Ep))**2; XA.append(S.f_obj*(vx+lam*(Fq*sim.u).sum()/Fq.sum())/S.M_post)
            u0=vx/np.sqrt(1+vx**2)/lam; kz0=np.sqrt(1/lam**2-u0**2); kz=np.sqrt(np.maximum(1/lam**2-(sim.u+u0)**2,0))
            Es=np.fft.ifft(np.fft.fft(Ep)*np.exp(2j*np.pi*s*(kz-kz0+sim.u*vx)))*(np.abs((sim.xi+s*vx)*S.M_post)<=RAP)
            Ie=np.abs(Es)**2; walk=max(walk,abs(((Ie*(sim.xi+s*vx)).sum()/Ie.sum())*S.M_post))
            n0=(sim.NP-sim.N)//2; F=np.zeros(sim.NP,complex); F[n0:n0+sim.N]=Es; P=np.abs(np.fft.fftshift(np.fft.fft(np.fft.ifftshift(F))))**2; xc=(P*sim.xa).sum()/P.sum()
            m=np.abs(Es)>1e-7*np.abs(Es).max(); E=Es[m]; X=(Xo+S.M_post*s*vx)[m]
            J=np.abs((np.exp(-1j*np.pi*X[None,:]**2*(zg*S.zR)[:,None]/(lam*S.f_obj**2))*E[None,:])@np.exp(-2j*np.pi*np.outer(X,xc+xg*S.w0)/(lam*S.f_obj)))**2*Iy[:,None]
            rs.append(ratio(J)); pk.append(J.max()/J0)
    finally: S.d=d0
    XA=np.array(XA); D=XA[-1]-XA[0]; dev=float(np.abs(XA-XA[0]-D*S_mj(tt/T)).max())
    return s0, dict(ratio=float(max(rs)),peak=float(min(pk)),walk_mm=walk*1e3,D_um=D*1e6,dev_um=dev*1e6,x0_um=XA[0]*1e6,x1_um=XA[-1]*1e6)
out_fn=f"tmj_tol_T{Tus:g}.json"; R=dict(T=Tus)
s0,r0=run(); R.update(s0=s0*1e3,nominal=r0); print(f"T={Tus:g} us s0={s0*1e3:.2f} mm nominal {r0}",flush=True)
STEPS=dict(ds=[2e-3,4e-3,8e-3,16e-3],reg=[25e-6,50e-6,100e-6,200e-6],dd=[0.5e-3,1e-3,2e-3,4e-3])
fail=lambda r: r["ratio"]>=0.5 or r["peak"]<0.2
for par,steps in STEPS.items():
    for sg in (-1,1):
        ok=0.0; rows=[]
        for v in steps:
            _,r=run(s0=s0,**{par:sg*v}); rows.append(dict(v=sg*v,**r))
            print(f"  {par} {sg*v*1e3 if par!='reg' else sg*v*1e6:+g} {'mm' if par!='reg' else 'um'}: {r} -> {'FAIL' if fail(r) else 'ok'}",flush=True)
            if fail(r): break
            ok=v
        R[f"{par}{'+' if sg>0 else '-'}"]=dict(ok=ok,first_fail=(v if fail(r) else None),rows=rows)
        json.dump(R,open(out_fn,'w'),indent=1)
print("DONE",flush=True)
