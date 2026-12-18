import os as _os; ROOT=_os.environ.get("SLMAOD_ROOT", _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))); HERE=_os.path.dirname(_os.path.abspath(__file__))
import os,sys,numpy as np
os.chdir(ROOT+'/core/audit'); sys.argv=['x']
exec(open('prac.py').read().split("out={}")[0])
S,sim,B=build(CFG["GH_912_2.0_b20"]); effT.B=B
D=S.D_full(); T=763e-6
lam=aodsim.LAM; tr=Trajectory(S.B_eff(D),T); ph,sl=holo_tilted(S,tr,B,x); fn=holo_fn(x,ph)
m=met(S,sim,B,D,T); s=m['s']; print("s",s*1e3,"z",m['z'])
def zat(t):
    Ep=pupil_tilt(sim,tr,t,fn,B); th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
    u0=vx/np.sqrt(1+vx**2)/lam; kz0=np.sqrt(1/lam**2-u0**2); kz=np.sqrt(np.maximum(1/lam**2-(sim.u+u0)**2,0))
    Es=np.fft.ifft(np.fft.fft(Ep)*np.exp(2j*np.pi*s*(kz-kz0+sim.u*vx)))*(np.abs((sim.xi+s*vx)*S.M_post)<=RAP)
    Ip,zp,xp,_=sim._focus(Es); return zp/S.zR, Ip/sim.I_ideal
for t in [-60e-6,-30e-6,-15e-6,-10.6e-6,-5e-6,0,10e-6,20e-6,40e-6,T/2,T-40e-6,T-20e-6,T-10e-6,T,T+10.6e-6,T+30e-6,T+60e-6]:
    z,I=zat(t); print(f"t={t*1e6:8.1f} us  z={z:+.3f} zR  I={I:.3f}",flush=True)
