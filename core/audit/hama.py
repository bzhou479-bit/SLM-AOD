import sys; sys.argv=['x']
exec(open('etaAA.py').read().split("Tg=np.geomspace")[0])
Tg=np.geomspace(100e-6,3e-3,60)
for p in (12.5e-6,):
    S,B=build("AA",1.5e-3,0.912e-6); Df=S.D_full()
    slp=np.array([np.abs(holo_tilted(S,Trajectory(S.B_eff(Df),T),B,x)[1]).max() for T in Tg]); lim=np.pi/p; ok=slp<=lim; j=len(Tg)-1
    while j>0 and ok[j-1]: j-=1
    Tc=float(np.exp(np.interp(-lim,[-slp[j-1],-slp[j]],[np.log(Tg[j-1]),np.log(Tg[j])]))); Dt=Df+shift(S,B,Df,Tc); print("hama AA full 912 1.5mm v=%.2f D=%.0f"%(Dt/Tc,Dt*1e6))
