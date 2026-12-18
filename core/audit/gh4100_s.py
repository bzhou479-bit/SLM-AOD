import os as _os; ROOT=_os.environ.get('SLMAOD_ROOT', _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
exec(open(ROOT+'/core/audit/gh4100.py').read().split("# plain AOD")[0])
for T in (40e-6,34e-6,33e-6,32e-6,31e-6,28e-6):
    tr=Trajectory(S.B_eff(Df),T); ph,sl=holo_tilted(S,tr,B,x); fn=holo_fn(x,ph); C=[];A=[];V=[]
    for tau in taus:
        t=tau*T; Ep=pupil_tilt(sim,tr,t,fn,B); I=abs(Ep)**2; F=abs(np.fft.fft(Ep))**2
        th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/aodsim.LAM; vx=u0/np.sqrt(1/aodsim.LAM**2-u0**2)
        C.append((I*sim.xi).sum()/I.sum()); A.append(aodsim.LAM*(F*sim.u).sum()/F.sum()); V.append(vx)
    C,A,V=map(np.array,(C,A,V)); ss=np.linspace(-3*S.d,4*S.d,4001)
    w=np.array([np.abs(C+q*(V+A)).max() for q in ss])*S.M_post; i=w.argmin()
    wr=np.array([np.abs(C+q*(V+A)).max() for q in np.linspace(0,S.d,226)])*S.M_post
    ang=(V+A); print(f"T={T*1e6:.0f}: best s={ss[i]*1e3:.0f} mm walk={w[i]*1e3:.2f} mm | within [0,d]: {wr.min()*1e3:.2f} mm | angle range {ang.min()*1e3:.2f}..{ang.max()*1e3:.2f} mrad, monotonic={bool(np.all(np.diff(ang)>0) or np.all(np.diff(ang)<0))}",flush=True)
