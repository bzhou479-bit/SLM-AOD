"""Background-page worked example on the current model (2026-12-17): AA DTSX-400, 1.5 mm SLM beam, SLM at 10 deg, 912 nm,
200 um AOD sweep in T = 200 us. 3D trap (separable, lab pupil coordinate, 20 mm aperture, T2 at the walk-free P*) for
no hologram, the curvature-matched hologram (cancels the lens at P) and the drift/tilt-corrected hologram (current).
Also the 4100 (Model 3) 3D side lobe / peak at T = 140 / 70 / 50 us."""
import sys,os,json; ARGS=list(sys.argv); DHERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(DHERE,'..','..','simulations','lim3d'))
from split3d import *
def holo_variant(S,traj,beta,Sx,drift=True,ntau=4001):
    LAM=aodsim.LAM; t=np.linspace(0,traj.T,ntau); th=theta_P(S,traj.fdev(t)); u0=np.sin(th)/LAM
    vx=u0/np.sqrt(1/LAM**2-u0**2); xh,zh=hit(S.d,vx,beta); al=traj.alpha(t)
    with np.errstate(divide="ignore"): FP=S.M_pre**2*S.va**2/(LAM*np.maximum(al,1e-30))
    a=np.cos(beta)-np.sin(beta)*vx
    c=np.where(al<=1e-30,0,(2*np.pi/LAM)/((FP-zh) if drift else FP))*a**2
    Sh=xh/np.cos(beta); o=np.argsort(Sh); cS=np.interp(Sx,Sh[o],c[o],left=0,right=0)
    dx=Sx[1]-Sx[0]; i0=np.argmin(abs(Sx))
    sl=np.concatenate([[0],np.cumsum(.5*(cS[1:]+cS[:-1])*dx)]); sl-=sl[i0]
    ph=np.concatenate([[0],np.cumsum(.5*(sl[1:]+sl[:-1])*dx)]); ph-=ph[i0]; return ph,sl
def evaluate(key,T,D,fn,NS=81,s=None):
    c,S,sim,B=getsim(key,False); lam=c[3]; tr=Trajectory(S.B_eff(D),T); Xo=S.M_post*sim.xi
    if s is None:
        C=[];A=[];V=[]
        for tau in taus:
            t=tau*T; Ep=pupil_tilt(sim,tr,t,fn,B); I=abs(Ep)**2; F=abs(np.fft.fft(Ep))**2
            th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
            C.append((I*sim.xi).sum()/I.sum()); A.append(lam*(F*sim.u).sum()/F.sum()); V.append(vx)
        C,A,V=map(np.array,(C,A,V)); ss=np.linspace(0,S.d,451); s=float(ss[np.argmin([np.abs(C+q*(V+A)).max() for q in ss])])
    g=sim.gauss.astype(complex); m=np.abs(g)>1e-7*np.abs(g).max()
    J0=(np.abs((np.exp(-1j*np.pi*Xo[m][None,:]**2*(zg*S.zR)[:,None]/(lam*S.f_obj**2))*g[m][None,:])@np.exp(-2j*np.pi*np.outer(Xo[m],xg*S.w0)/(lam*S.f_obj)))**2*Iy[:,None]).max()
    rs=[];pk=[];zb=[];xs=[]
    for t in np.linspace(0,T,NS):
        Ep=pupil_tilt(sim,tr,t,fn,B); th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
        u0=vx/np.sqrt(1+vx**2)/lam; kz0=np.sqrt(1/lam**2-u0**2); kz=np.sqrt(np.maximum(1/lam**2-(sim.u+u0)**2,0))
        Es=np.fft.ifft(np.fft.fft(Ep)*np.exp(2j*np.pi*s*(kz-kz0+sim.u*vx)))*(np.abs((sim.xi+s*vx)*S.M_post)<=RAP)
        n0=(sim.NP-sim.N)//2; F=np.zeros(sim.NP,complex); F[n0:n0+sim.N]=Es; P=np.abs(np.fft.fftshift(np.fft.fft(np.fft.ifftshift(F))))**2; xc=(P*sim.xa).sum()/P.sum()
        mm=np.abs(Es)>1e-7*np.abs(Es).max(); E=Es[mm]; X=(Xo+S.M_post*s*vx)[mm]
        J=np.abs((np.exp(-1j*np.pi*X[None,:]**2*(zg*S.zR)[:,None]/(lam*S.f_obj**2))*E[None,:])@np.exp(-2j*np.pi*np.outer(X,xc+xg*S.w0)/(lam*S.f_obj)))**2*Iy[:,None]
        rs.append(ratio(J)); pk.append(J.max()/J0); iz,ix=np.unravel_index(J.argmax(),J.shape); zb.append(zg[iz]); xs.append(xc)
    i=NS//2
    return dict(s=s,rmax=float(max(rs)),peak_min=float(min(pk)),mid_ratio=float(rs[i]),mid_peak=float(pk[i]),mid_zb=float(zb[i]),
                zb_maxabs=float(np.abs(zb).max()),shift=[float(xs[0]-0),float(xs[-1])],ratio=rs,peak=pk,zb=zb)
out={}
if 'bg' in ARGS:
    key="AA_912_1.5"; c,S,sim,B=getsim(key,False); T=200e-6; D=200e-6; tr=Trajectory(S.B_eff(D),T); lam=c[3]
    al=tr.alpha(T/2); FP=S.M_pre**2*S.va**2/(lam*al)
    out['params']=dict(Beff=S.B_eff(D),alpha=al,FP=FP,cap=1-S.d/FP,dz_plain_zR=S.f_obj**2/(S.M_post**2*FP)/S.zR)
    for lab,fn in (('plain',lambda q:0*q),('curv_matched',holo_fn(x,holo_variant(S,tr,B,x,drift=False)[0])),('tilt_corrected',holo_fn(x,holo_tilted(S,tr,B,x)[0]))):
        r=evaluate(key,T,D,fn,s=(0.0 if lab=='plain' else None)); out[lab]=r
        print(lab,{k:(round(v,3) if isinstance(v,float) else v) for k,v in r.items() if k not in('ratio','peak','zb')},flush=True)
    print(out['params'])
    json.dump(out,open(os.path.join(DHERE,'bg_example.json'),'w'))
if '4100' in ARGS:
    o={}
    for T in (140e-6,70e-6,50e-6):
        r=split_test("GH4100","full",T,NS=160); o[f"{T*1e6:.0f}"]=r; print(r,flush=True)
    json.dump(o,open(os.path.join(DHERE,'gh4100_3d.json'),'w'))
