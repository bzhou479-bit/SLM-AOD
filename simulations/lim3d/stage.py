"""Motorized L3 (+ L4 following) for P* imaging, setup layout (G&H 4085, 2 mm SLM beam, 20 deg).
L3 at 47.5 mm + s from the SLM images plane s onto the T2 output focal plane for any L3-L4 spacing.
(a) L3 + L4 move together by Delta = s - s_home (T2 stays afocal): T2's output image plane moves Delta past the
    objective back focal plane, so the BFP is conjugate to s_eff = s - (s - s_home)/M_post^2 (longitudinal mag. 36).
(b) L3 alone: imaged plane exact, but spacing f3+f4+Delta -> common (both-axis) focal shift f_obj^2/f4^2 * Delta.
Per case: side-lobe ratio (split >= 0.5), min peak (x ideal), max beam-centroid walk on the objective (mm)."""
import sys as _s; ARGS=list(_s.argv)
from split3d import *
def run(key,mode,T,ds_eff=0.0,NS=120):
    c,S,sim,B=getsim(key,False); lam=c[3]; D=D_for(S,B,mode,T); tr=Trajectory(S.B_eff(D),T)
    ph,sl=holo_tilted(S,tr,B,x); fine=float(np.abs(sl).max())>550e3; c,S,sim,B=getsim(key,fine); Xo=S.M_post*sim.xi; fn=holo_fn(x,ph)
    C=[];A=[];V=[]
    for tau in taus:
        t=tau*T; Ep=pupil_tilt(sim,tr,t,fn,B); I=abs(Ep)**2; F=abs(np.fft.fft(Ep))**2
        th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
        C.append((I*sim.xi).sum()/I.sum()); A.append(lam*(F*sim.u).sum()/F.sum()); V.append(vx)
    C,A,V=map(np.array,(C,A,V)); ss=np.linspace(0,S.d,226); s0=float(ss[np.argmin([np.abs(C+q*(V+A)).max() for q in ss])])
    s=s0+ds_eff; walk=float(np.abs(C+s*(V+A)).max()*S.M_post); rs=[];pk=[]
    for t in np.linspace(0,T,NS):
        Ep=pupil_tilt(sim,tr,t,fn,B); th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
        u0=vx/np.sqrt(1+vx**2)/lam; kz0=np.sqrt(1/lam**2-u0**2); kz=np.sqrt(np.maximum(1/lam**2-(sim.u+u0)**2,0))
        Es=np.fft.ifft(np.fft.fft(Ep)*np.exp(2j*np.pi*s*(kz-kz0+sim.u*vx)))*(np.abs((sim.xi+s*vx)*S.M_post)<=RAP)
        n0=(sim.NP-sim.N)//2; F=np.zeros(sim.NP,complex); F[n0:n0+sim.N]=Es; P=np.abs(np.fft.fftshift(np.fft.fft(np.fft.ifftshift(F))))**2; xc=(P*sim.xa).sum()/P.sum()
        m=np.abs(Es)>1e-7*np.abs(Es).max(); E=Es[m]; X=(Xo+S.M_post*s*vx)[m]
        J=np.abs((np.exp(-1j*np.pi*X[None,:]**2*(zg*S.zR)[:,None]/(lam*S.f_obj**2))*E[None,:])@np.exp(-2j*np.pi*np.outer(X,xc+xg*S.w0)/(lam*S.f_obj)))**2*Iy[:,None]
        rs.append(ratio(J)); pk.append(J.max())
    if not hasattr(sim,'_J0'):
        g=sim.gauss.astype(complex); mm=np.abs(g)>1e-7*np.abs(g).max()
        sim._J0=(np.abs((np.exp(-1j*np.pi*Xo[mm][None,:]**2*(zg*S.zR)[:,None]/(lam*S.f_obj**2))*g[mm][None,:])@np.exp(-2j*np.pi*np.outer(Xo[mm],xg*S.w0)/(lam*S.f_obj)))**2*Iy[:,None]).max()
    return dict(s0=s0*1e3,s=s*1e3,ratio=float(max(rs)),peak=float(min(pk)/sim._J0),walk=walk*1e3)
K="GH_912_2.0_b20"; CASES=dict(gaea=(K,"full",1.1*352e-6),pluto=(K,"full",1.1*542e-6),test=(K,"full",763e-6),m200=(K,"200",1.1*108e-6))
M2=36.0; out_fn=f"stage_{ARGS[1]}.json"; res={}
for case in ARGS[1].split(','):
    key,mode,T=CASES[case]; r0=run(key,mode,T); s0=r0['s0']; res[case]=dict(T=T*1e6,nominal=r0)
    print(case,f"T={T*1e6:.0f}us",r0,flush=True)
    for home in (0.0,12.5,25.0):           # L4 aligned (T2 image exactly at the objective BFP) at this L3 position
        de=-(s0-home)/M2*1e-3
        r=run(key,mode,T,ds_eff=de); res[case][f"home{home:g}"]=dict(ds_eff_mm=de*1e3,**r); print(f"  home s={home:g} mm: ds_eff {de*1e3:+.2f} mm",r,flush=True)
        json.dump(res,open(out_fn,'w'),indent=1)
print("DONE",flush=True)
