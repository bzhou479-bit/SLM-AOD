exec(open('focus_vs_time.py').read().split("for t in")[0])
def zat2(t,dz):
    Ep=pupil_tilt(sim,tr,t,fn,B); th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
    u0=vx/np.sqrt(1+vx**2)/lam; kz0=np.sqrt(1/lam**2-u0**2); kz=np.sqrt(np.maximum(1/lam**2-(sim.u+u0)**2,0))
    Es=np.fft.ifft(np.fft.fft(Ep)*np.exp(2j*np.pi*s*(kz-kz0+sim.u*vx)))*(np.abs((sim.xi+s*vx)*S.M_post)<=RAP)
    if dz: X=(sim.xi+s*vx)*S.M_post; R=S.f_obj**2/dz; Es=Es*np.exp(-1j*np.pi*X**2/(lam*R))
    Ip,zp,xp,_=sim._focus(Es); return zp/S.zR, Ip/sim.I_ideal
dzt=(1.515+1.219)/2*S.zR
for tau in [0,0.1,0.13,0.15,0.17,0.5,0.85,0.9,1]:
    a=zat2(tau*T,0); b=zat2(tau*T,dzt); print(f"tau={tau:.2f} z={a[0]:+.2f} I={a[1]:.2f} | trimmed z={b[0]:+.2f} I={b[1]:.2f}",flush=True)
print("trim dz um",dzt*1e6, "spacing mm",abs(dzt)/(0.57e-6/1e-3))
