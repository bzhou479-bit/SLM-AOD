import os as _os; ROOT=_os.environ.get("SLMAOD_ROOT", _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))); HERE=_os.path.dirname(_os.path.abspath(__file__))
import os,sys,numpy as np
os.chdir(ROOT+'/core/audit'); sys.argv=['x']
exec(open('prac.py').read().split("out={}")[0])
S,sim,B=build(CFG["GH_912_2.0_b20"]); D=S.D_full(); T=763e-6; lam=aodsim.LAM; tr=Trajectory(S.B_eff(D),T); s=11.1998e-3
ph,_=holo_tilted(S,tr,B,x); fn=holo_fn(x,ph); Xo=S.M_post*sim.xi; zg=np.linspace(-5,5,101)*S.zR
def pupil(t):
    Ep=pupil_tilt(sim,tr,t,fn,B); th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
    u0=vx/np.sqrt(1+vx**2)/lam; kz0=np.sqrt(1/lam**2-u0**2); kz=np.sqrt(np.maximum(1/lam**2-(sim.u+u0)**2,0))
    return np.fft.ifft(np.fft.fft(Ep)*np.exp(2j*np.pi*s*(kz-kz0+sim.u*vx)))*(np.abs((sim.xi+s*vx)*S.M_post)<=RAP)
def I2(Es,xc,half=4):
    m=np.abs(Es)>1e-7*np.abs(Es).max(); E=Es[m]; X=Xo[m]; xf=xc+np.linspace(-half,half,161)*S.w0
    P=np.exp(-1j*np.pi*X[None,:]**2*zg[:,None]/(lam*S.f_obj**2))*E[None,:]
    return np.abs(P@np.exp(-2j*np.pi*np.outer(X,xf)/(lam*S.f_obj)))**2, xf
Ig,_=I2(sim.gauss.astype(complex),0.0); NORM=Ig.max()
for t in (124e-6,125e-6,126e-6,127e-6,128e-6,649e-6,650e-6,651e-6,652e-6):
    Es=pupil(t); Ip,zp,xp,_=sim._focus(Es); I,xf=I2(Es,xp,6); I/=NORM
    iz,ix=np.unravel_index(I.argmax(),I.shape)
    # lateral lobes at the brightest z
    row=I[iz]; pk=[(xf[k]-xp)/S.w0 for k in range(1,len(row)-1) if row[k]>row[k-1] and row[k]>row[k+1] and row[k]>0.2*row.max()]
    print(f"t={t*1e6:.0f}us xp(_focus)={xp*1e6:.3f}um  brightest at z={zg[iz]/S.zR:+.2f} x-xp={(xf[ix]-xp)/S.w0:+.2f}w0 I={I.max():.2f}; lobes at x-xp(w0)={['%.2f'%q for q in pk]}")
