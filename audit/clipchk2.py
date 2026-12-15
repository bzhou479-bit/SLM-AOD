import sys; sys.argv=['x']
exec(open('prac.py').read().split("out={}")[0])
c=CFG["GH_912_2.0_b20"]; T=763.1e-6; out={}
for clip in (False,True):
    S,sim,B=build(c); effT.B=B
    if clip: S.A=15e-3; S.clip=True; sim=Sim(S,N=4096,dx=4e-6,zspan=25,nz=201); sim.refine=True
    print("static focus z (zR):",round(sim._focus(sim.gauss)[1]/S.zR,4))
    Df=S.D_full(); tr=Trajectory(S.B_eff(Df),T); ph,sl=holo_tilted(S,tr,B,x); fn=holo_fn(x,ph); s=11.2e-3; lam=aodsim.LAM
    zz=[];II=[]
    for tau in taus:
        t=tau*T; Ep=pupil_tilt(sim,tr,t,fn,B); th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
        kz0=np.sqrt(1/lam**2-u0**2); kz=np.sqrt(np.maximum(1/lam**2-(sim.u+u0)**2,0))
        Es=np.fft.ifft(np.fft.fft(Ep)*np.exp(2j*np.pi*s*(kz-kz0+sim.u*vx)))*(np.abs((sim.xi+s*vx)*S.M_post)<=RAP)
        Ip,zp,xp,_=sim._focus(Es); zz.append(zp/S.zR); II.append(Ip/sim.I_ideal)
    out[clip]=(np.array(zz),np.array(II))
zn,In=out[False]; zc,Ic=out[True]
for i in range(0,41,4): print(f"tau={taus[i]:.2f}  z noclip {zn[i]:+.2f} clip {zc[i]:+.2f} | I noclip {In[i]:.2f} clip {Ic[i]:.2f}")
print("argmax |z| clip at tau",taus[np.argmax(abs(zc))], zc[np.argmax(abs(zc))])
