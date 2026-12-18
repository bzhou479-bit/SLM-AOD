"""SLM clocking tolerance on the 3D trap criterion (2026-12-17).
A rotation gamma of the SLM about its normal turns the hologram phi(S) into phi(S cos g + eta sin g) ~ phi(S + g*eta):
each horizontal slice of the beam (height eta on the SLM) sees the hologram shifted by g*eta. Each slice is run through
the 1D pipeline (tilted SLM, drift, P*, 20 mm aperture) and the slices are recombined into a 2D pupil field
E(X, Y = M_post eta), focused in 3D. Pass = single (3D saddle test) and peak >= 0.2 of ideal at every instant.
The atom also leaves the move line by y = g * (hologram x-shift) (path error, reported separately).
Usage: python clock.py CASE ; results/clock_CASE.json"""
import sys as _s; ARGS=list(_s.argv)
from tolall import *
from scipy import ndimage
NE=21; NS=30
zz=np.linspace(-6,6,61); xx=np.linspace(-6,6,61); yy=np.linspace(-3,3,31)
def ratio3(J,BC=0.01):
    mx=(J==ndimage.maximum_filter(J,size=3,mode='constant'))&(J>0.05*J.max())
    for ax in range(3):
        idx=[slice(None)]*3; idx[ax]=[0,-1]; mx[tuple(idx)]=False
    pk=np.argwhere(mx); v=J[mx]; o=np.argsort(v)[::-1]; pk=pk[o]; v=v[o]; best=0.0
    for k in range(1,min(len(v),6)):
        lo_,hi_=0.0,v[k]
        for _ in range(25):
            cc=0.5*(lo_+hi_); L,_=ndimage.label(J>=cc,structure=np.ones((3,3,3)))
            if L[tuple(pk[0])]==L[tuple(pk[k])]: lo_=cc
            else: hi_=cc
        if (v[k]-lo_)/v[0]>=BC: best=max(best,v[k]/v[0])
    return best
def run_clock(case,g,s0):
    key,mode,T=CASES[case][:3]; c,S,sim,B=getsim(key,False); lam=c[3]; D=D_for(S,B,mode,T); tr=Trajectory(S.B_eff(D),T)
    ph,sl=holo_tilted(S,tr,B,x); fine=float(np.abs(sl).max())>550e3; c,S,sim,B=getsim(key,fine); Xo=S.M_post*sim.xi
    w=S.w_slm; eta=np.linspace(-2.5*w,2.5*w,NE); G=np.exp(-(eta/w)**2); Y=S.M_post*eta; f=S.f_obj
    Ky=np.exp(-1j*np.pi*np.outer(zz*S.zR,Y**2)/(lam*f**2))*G[None,:]
    def focus(fields,xc,yc):
        Py=np.exp(-2j*np.pi*np.outer(Y,yc+yy*S.w0)/(lam*f))
        U=np.zeros((len(zz),len(yy),len(xx)),complex)
        for j,(E,X) in enumerate(fields):
            Ux=(np.exp(-1j*np.pi*X[None,:]**2*(zz*S.zR)[:,None]/(lam*f**2))*E[None,:])@np.exp(-2j*np.pi*np.outer(X,xc+xx*S.w0)/(lam*f))
            U+=Ky[:,j][:,None,None]*Py[j][None,:,None]*Ux[:,None,:]
        return np.abs(U)**2
    g0=sim.gauss.astype(complex); m=np.abs(g0)>1e-7*np.abs(g0).max()
    J0=focus([(g0[m],Xo[m])]*NE,0.0,0.0).max()
    rs=[];pk=[];ys=[]
    for t in np.linspace(0,T,NS):
        th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
        u0b=vx/np.sqrt(1+vx**2)/lam; kz0=np.sqrt(1/lam**2-u0b**2); kz=np.sqrt(np.maximum(1/lam**2-(sim.u+u0b)**2,0)); H=np.exp(2j*np.pi*s0*(kz-kz0+sim.u*vx))
        fields=[]; xcs=[]
        for e in eta:
            fn=(lambda q,e=e: np.interp(q-g*e,x,ph))
            Ep=pupil_tilt(sim,tr,t,fn,B); Es=np.fft.ifft(np.fft.fft(Ep)*H)*(np.abs((sim.xi+s0*vx)*S.M_post)<=RAP)
            mm=np.abs(Es)>1e-7*np.abs(Es).max(); fields.append((Es[mm],(Xo+S.M_post*s0*vx)[mm]))
            if abs(e)<1e-12:
                n0=(sim.NP-sim.N)//2; F=np.zeros(sim.NP,complex); F[n0:n0+sim.N]=Es; P=np.abs(np.fft.fftshift(np.fft.fft(np.fft.ifftshift(F))))**2; xc=(P*sim.xa).sum()/P.sum()
        Sh=hit(S.d,vx,B)[0]/np.cos(B); xsh=float(np.interp(Sh,x,sl))*lam*f/(2*np.pi*S.M_post); yc=-g*xsh   # y offset of the trap (sign checked against a wide y grid)
        J=focus(fields,xc,yc); rs.append(ratio3(J)); pk.append(J.max()/J0); ys.append(yc)
    return float(max(rs)),float(min(pk)),float(np.abs(ys).max())
if __name__=="__main__":
    case=ARGS[1]; OUTc=f'clock_{case}.json'; R=json.load(open(OUTc)) if os.path.exists(OUTc) else {}
    s0=CASES[case][3] if len(CASES[case])>3 else json.load(open(f'tolall_{case}.json'))[case]['s0'] if os.path.exists(f'tolall_{case}.json') else run(case)[0]
    R['s0']=s0
    for gd in (0.0,1.0,2.0,4.0,8.0):
        if str(gd) in R: continue
        r,p,y=run_clock(case,np.deg2rad(gd),s0); R[str(gd)]=dict(ratio=r,peak=p,ymax_um=y*1e6); json.dump(R,open(OUTc,'w'),indent=1)
        print(f"{case} clock {gd} deg: side lobe {r:.2f} peak {p:.2f} y offset {y*1e6:.2f} um -> {'FAIL' if (r>=0.5 or p<0.2) else 'ok'}",flush=True)
        if r>=0.5 or p<0.2: break
    print("DONE",flush=True)
