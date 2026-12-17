"""Parallel transport of a static line of tweezers along Y (Y AOD multi-tone, 10 um spacing) moved together by the X AOD.
Per row y0 the Y beam leaves the Y-AOD pivot (imaged 1.67 mm from P toward the SLM) at theta_y = y0 M_post / f_obj; T2 images
P* (s from P), so on the objective back aperture the row is offset by Dy = (s - 1.67 mm) theta_y M_post (static during the move).
3D trap per row from the 2D pupil field E_x(X, t) * Gaussian_y(eta - Dy) inside the circular 20 mm aperture
(X = lab x pupil coordinate incl. the X walk). Metrics per row: worst 3D side-lobe ratio, min peak (x ideal), trap-bottom path vs row 0.
Usage: python rows.py 556|340|763mj"""
import sys as _s; ARGS=list(_s.argv)
from truemj import *
from scipy import ndimage
case=ARGS[1]; KEYc="GH_912_2.0_b20"
c,S,sim,B=getsim(KEYc,False); lam=c[3]
if case.endswith("mj"):
    T=float(case[:-2])*1e-6; tr=Trajectory(S.B_eff(S.D_full()),T)
else:
    z=np.load(f"tmj_f_T{case}.npz"); T=float(z["T"]); tr=TabTraj(T,z["f"],float(z["B"]))
ph,sl=holo_tilted(S,tr,B,x); fine=float(np.abs(sl).max())>680e3; c,S,sim,B=getsim(KEYc,fine); fn=holo_fn(x,ph); Xo=S.M_post*sim.xi
C=[];A=[];V=[]
for tau in taus:
    t=tau*T; Ep=pupil_tilt(sim,tr,t,fn,B); I=abs(Ep)**2; F=abs(np.fft.fft(Ep))**2
    th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
    C.append((I*sim.xi).sum()/I.sum()); A.append(lam*(F*sim.u).sum()/F.sum()); V.append(vx)
C,A,V=map(np.array,(C,A,V)); ss=np.linspace(0,S.d,526); s=float(ss[np.argmin([np.abs(C+q*(V+A)).max() for q in ss])])
SY=1.67e-3; R=RAP; f=S.f_obj; wP=S.w_slm*S.M_post                       # 6 mm 1/e^2 radius at the pupil
zz=np.linspace(-6,6,61)*S.zR; xx=np.linspace(-5,5,51)*S.w0; yy=np.linspace(-5,5,51)*S.w0
eta=np.linspace(-R,R,161); deta=eta[1]-eta[0]
EB=np.arange(0,R+0.25e-3,0.25e-3)                                       # |X| bins for the circular truncation
def trap3d(EX,X,xc,Dy):
    """3D intensity on (z,y,x) for x-pupil field EX(X) and Gaussian y-pupil centered at Dy, circular aperture R."""
    m=np.abs(EX)>1e-7*np.abs(EX).max(); EXm=EX[m]; Xm=X[m]; Xa=np.abs(Xm)
    Kz=np.exp(-1j*np.pi*np.outer(zz,Xm**2)/(lam*f**2))                  # (nz, nX)
    Kx=np.exp(-2j*np.pi*np.outer(Xm,xc+xx)/(lam*f))                    # (nX, nx)
    b=np.digitize(Xa,EB)                                               # bin index 1..len(EB)
    Fb=np.zeros((len(EB)+1,len(zz),len(xx)),complex)
    for k in np.unique(b):
        sel=b==k; Fb[k]=(Kz[:,sel]*EXm[sel])@Kx[sel]
    Fc=np.cumsum(Fb,axis=0)                                            # field from |X| < EB[k]
    rmax=np.sqrt(np.maximum(R**2-eta**2,0)); kb=np.clip(np.searchsorted(EB,rmax,side='right'),0,len(EB))
    Ey=np.exp(-((eta-Dy)/wP)**2)*(np.abs(eta)<R)
    Ky=np.exp(-1j*np.pi*np.outer(zz,eta**2)/(lam*f**2))*Ey[None,:]*deta  # (nz, neta)
    Py=np.exp(-2j*np.pi*np.outer(eta,yy)/(lam*f))                       # (neta, ny)
    # U(z,y,x) = sum_eta Ky(z,eta) Py(eta,y) Fc[kb(eta)](z,x)
    U=np.einsum('ze,ey,ezx->zyx',Ky,Py,Fc[kb],optimize=True)
    return np.abs(U)**2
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
def bottom(J):
    iz,iy,ix=np.unravel_index(J.argmax(),J.shape); out=[]
    for ax,(i,g) in enumerate(((iz,zz),(iy,yy),(ix,xx))):
        i=min(max(i,1),len(g)-2); sl_=[iz,iy,ix]; sl_[ax]=slice(i-1,i+2); a,b_,c_=J[tuple(sl_)]
        den=a-2*b_+c_; out.append(g[i]+(0.5*(a-c_)/den if den!=0 else 0)*(g[1]-g[0]))
    return np.array(out)
# ideal trap: Gaussian 6 mm both axes, centered, circular aperture
Xg=Xo; EXg=sim.gauss.astype(complex); J0=trap3d(EXg,Xg,0.0,0.0).max()
ROWS=np.arange(0,201e-6,20e-6); TT=np.linspace(0,1,61)*T; res=dict(case=case,T=T*1e6,s=s*1e3,rows={})
for y0 in ROWS:
    thy=y0*S.M_post/f; Dy=(s-SY)*thy*S.M_post; rr=[];pk=[];bt=[]
    for t in TT:
        Ep=pupil_tilt(sim,tr,t,fn,B); th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
        u0=vx/np.sqrt(1+vx**2)/lam; kz0=np.sqrt(1/lam**2-u0**2); kz=np.sqrt(np.maximum(1/lam**2-(sim.u+u0)**2,0))
        Es=np.fft.ifft(np.fft.fft(Ep)*np.exp(2j*np.pi*s*(kz-kz0+sim.u*vx)))
        Em=Es*(np.abs((sim.xi+s*vx)*S.M_post)<=R); n0=(sim.NP-sim.N)//2; F=np.zeros(sim.NP,complex); F[n0:n0+sim.N]=Em
        P=np.abs(np.fft.fftshift(np.fft.fft(np.fft.ifftshift(F))))**2; xc=(P*sim.xa).sum()/P.sum()   # common x frame (row-independent)
        J=trap3d(Es,Xo+S.M_post*s*vx,xc,Dy)
        rr.append(ratio3(J)); pk.append(J.max()/J0); b=bottom(J); bt.append([b[0]/S.zR,b[1]*1e6,(xc+b[2])*1e6])
    bt=np.array(bt)
    res["rows"][f"{y0*1e6:.0f}"]=dict(Dy_mm=Dy*1e3,theta_y_mrad=thy*1e3,y_on_SLM_mm=(S.d-SY)*thy*1e3,ratio=float(max(rr)),peak=float(min(pk)),
        peak_wait=float(pk[0]),zb=bt[:,0].tolist(),yb_um=bt[:,1].tolist(),xb_um=bt[:,2].tolist(),ratio_t=rr,peak_t=pk)
    r0=res["rows"]["0"]; dx=float(np.abs(bt[:,2]-np.array(r0["xb_um"])).max())
    print(f"{case} y0={y0*1e6:4.0f} um: Dy={Dy*1e3:5.2f} mm, side lobe {max(rr):.2f}, min peak {min(pk):.2f} (waiting {pk[0]:.2f}), "
          f"bottom z {bt[:,0].min():+.2f}..{bt[:,0].max():+.2f} zR, y-y0 {bt[:,1].min():+.3f}..{bt[:,1].max():+.3f} um, x path vs row 0 max {dx:.3f} um",flush=True)
    json.dump(res,open(f"rows_{case}.json","w"))
print("DONE",flush=True)
