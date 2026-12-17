"""Tolerances of every design on the 3D trap criterion (replaces the retired line-focus tolerances, 2026-12-17).
Pass = at every instant the 3D trap is single (second maximum < 50% behind a >= 1% dip) and present (peak >= 0.2 of ideal).
Hologram, RF and T2 (s0) fixed at the nominal design; one error at a time; steps grow until the move fails.
Errors:
  ds   first T2 lens (imaged plane) offset from s0                      [m]
  reg  hologram registration on the SLM (shift along the surface)       [m]
  dd   drift d, SLM placed as built (hologram placed by the nominal map) [m]
  ddm  drift d, hologram re-registered from the RF->column map measured in place [m]
  ps   phase scale (stroke calibration)                                  [fraction]
  xs   hologram x-scale (magnification error of the map)                 [fraction]
  dT   move duration (RF runs T(1+e), hologram built for T)              [fraction]
  db   SLM tilt angle, hologram computed for the nominal tilt, re-registered from the measured map [rad]
Usage: python tolall.py CASE [ERR ...]   CASE in CASES below; results/tolall_CASE.json"""
import sys as _s; ARGS=list(_s.argv)
from split3d import *
import time

CASES={  # key, mode, T (operating point = 1.1 x the GAEA-2.1 practical limit unless noted)
 'AA15_full':("AA_912_1.5","full",1.1*216e-6), 'AA15_200':("AA_912_1.5","200",1.1*42e-6),
 'AA20_full':("AA_912_2.0","full",1.1*161e-6), 'AA20_200':("AA_912_2.0","200",1.1*39e-6),
 'GH15_full':("GH_912_1.5","full",1.1*546e-6), 'GH15_200':("GH_912_1.5","200",1.1*80e-6),
 'SET_full':("GH_912_2.0_b20","full",1.1*352e-6), 'SET_200':("GH_912_2.0_b20","200",1.1*108e-6),
 'SET_full763':("GH_912_2.0_b20","full",763e-6), 'SET_200_449':("GH_912_2.0_b20","200",449e-6,0.0112),   # checklist test moves
}
STEPS=dict(ds=[1e-3,2e-3,4e-3,8e-3,16e-3], reg=[25e-6,50e-6,100e-6,200e-6,400e-6], dd=[0.5e-3,1e-3,2e-3,4e-3,8e-3],
           ddm=[1e-3,2e-3,4e-3,8e-3], ps=[0.02,0.05,0.1,0.2], xs=[0.005,0.01,0.02,0.04], dT=[0.02,0.05,0.1,0.2],
           db=np.deg2rad([0.5,1,2,4]).tolist())
def Smap(vx,d,b):
    xh=d*vx/(1-vx*np.tan(b)); return xh/np.cos(b)
def run(case,s0=None,NS=50,ds=0.0,reg=0.0,dd=0.0,ddm=0.0,ps=0.0,xs=0.0,dT=0.0,db=0.0):
    key,mode,T=CASES[case][:3]
    if s0 is None and len(CASES[case])>3: s0=CASES[case][3]
    c,S,sim,B=getsim(key,False); lam=c[3]; D=D_for(S,B,mode,T); tr=Trajectory(S.B_eff(D),T)
    ph,sl=holo_tilted(S,tr,B,x); fine=float(np.abs(sl).max())>550e3; c,S,sim,B=getsim(key,fine); Xo=S.M_post*sim.xi
    base=holo_fn(x,ph)
    def fn(q):
        q=np.asarray(q)
        if ddm or db:   # re-registered from the measured map: hologram value at the column the same RF frequency hits
            vg=np.linspace(-0.3,0.3,6001); Sn=Smap(vg,S.d,B); Sp=Smap(vg,S.d+dd+ddm,B+db)
            q=np.interp(q,Sp,Sn)
        q=(q-reg)/(1+xs)
        return (1+ps)*base(q)
    if s0 is None:
        C=[];A=[];V=[]
        for tau in taus:
            t=tau*T; Ep=pupil_tilt(sim,tr,t,base,B); I=abs(Ep)**2; F=abs(np.fft.fft(Ep))**2
            th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
            C.append((I*sim.xi).sum()/I.sum()); A.append(lam*(F*sim.u).sum()/F.sum()); V.append(vx)
        C,A,V=map(np.array,(C,A,V)); ss=np.linspace(0,S.d,451); s0=float(ss[np.argmin([np.abs(C+q*(V+A)).max() for q in ss])])
    trr=Trajectory(S.B_eff(D),T*(1+dT)) if dT else tr
    s=s0+ds; d0=S.d; S.d=d0+dd+ddm; rs=[]; pk=[]
    if not hasattr(sim,'_J0'):
        g=sim.gauss.astype(complex); m=np.abs(g)>1e-7*np.abs(g).max()
        sim._J0=(np.abs((np.exp(-1j*np.pi*Xo[m][None,:]**2*(zg*S.zR)[:,None]/(lam*S.f_obj**2))*g[m][None,:])@np.exp(-2j*np.pi*np.outer(Xo[m],xg*S.w0)/(lam*S.f_obj)))**2*Iy[:,None]).max()
    try:
        for t in np.linspace(0,trr.T,NS):
            Ep=pupil_tilt(sim,trr,t,fn,B+db); th=theta_P(S,trr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
            u0=vx/np.sqrt(1+vx**2)/lam; kz0=np.sqrt(1/lam**2-u0**2); kz=np.sqrt(np.maximum(1/lam**2-(sim.u+u0)**2,0))
            Es=np.fft.ifft(np.fft.fft(Ep)*np.exp(2j*np.pi*s*(kz-kz0+sim.u*vx)))*(np.abs((sim.xi+s*vx)*S.M_post)<=RAP)
            n0=(sim.NP-sim.N)//2; F=np.zeros(sim.NP,complex); F[n0:n0+sim.N]=Es; P=np.abs(np.fft.fftshift(np.fft.fft(np.fft.ifftshift(F))))**2; xc=(P*sim.xa).sum()/P.sum()
            m=np.abs(Es)>1e-7*np.abs(Es).max(); E=Es[m]; X=(Xo+S.M_post*s*vx)[m]
            J=np.abs((np.exp(-1j*np.pi*X[None,:]**2*(zg*S.zR)[:,None]/(lam*S.f_obj**2))*E[None,:])@np.exp(-2j*np.pi*np.outer(X,xc+xg*S.w0)/(lam*S.f_obj)))**2*Iy[:,None]
            rs.append(ratio(J)); pk.append(J.max()/sim._J0)
    finally: S.d=d0
    return s0,float(max(rs)),float(min(pk))
if __name__=="__main__":
    case=ARGS[1]; errs=ARGS[2:] or list(STEPS); OUT=f'tolall_{case}.json'
    res=json.load(open(OUT)) if os.path.exists(OUT) else {}
    R=res.get(case,{})
    if 's0' not in R:
        t0=time.time(); s0,r0,p0=run(case); R.update(T=CASES[case][2],s0=s0,ratio=r0,peak=p0)
        print(f"{case}: T={CASES[case][2]*1e6:.0f} us s0={s0*1e3:.1f} mm nominal side lobe {r0:.2f} peak {p0:.2f} ({time.time()-t0:.0f} s)",flush=True)
        res=json.load(open(OUT)) if os.path.exists(OUT) else {}; res[case]=R; json.dump(res,open(OUT,'w'),indent=1)
    for par in errs:
        for sg in (-1,1):
            k=f"{par}{'+' if sg>0 else '-'}"
            if k in R: continue
            ok=0.0; fail=None; pts=[]; L=STEPS[par]; i=len(L)//2 if par not in('reg',) else 2; seen={}
            def ev(j):
                if j not in seen:
                    _,r,p=run(case,s0=R['s0'],**{par:sg*L[j]}); seen[j]=(r,p); pts.append([sg*L[j],r,p])
                    print(f"  {case} {k} {sg*L[j]:+.4g}: side lobe {r:.2f} peak {p:.2f} -> {'FAIL' if (r>=0.5 or p<0.2) else 'ok'}",flush=True)
                r,p=seen[j]; return not (r>=0.5 or p<0.2)
            if ev(i):
                ok=L[i]
                while i+1<len(L) and ev(i+1): i+=1; ok=L[i]
                fail=L[i+1] if i+1<len(L) else None
            else:
                fail=L[i]
                while i-1>=0 and not ev(i-1): i-=1; fail=L[i]
                ok=L[i-1] if i-1>=0 else 0.0
            R[k]=dict(ok=ok,first_fail=fail,points=pts)
            res=json.load(open(OUT)) if os.path.exists(OUT) else {}; res[case]=R; json.dump(res,open(OUT,'w'),indent=1)
    print("DONE",case,flush=True)
