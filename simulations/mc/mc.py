"""Classical Monte Carlo of Cs atoms in an AOD tweezer with chirp-induced cylindrical lensing.
Potential from Manetsch thesis Eq. 4.2-4.3: U = -U0 * Ux * Uy, focus of the scan axis shifted by z_s = (f/V) * xdot."""
import numpy as np
kB=1.380649e-23; m=132.905*1.66054e-27
def run(D, T, U0_mK, w0=1.17e-6, lam=1.055e-6, f=7.97e-3/(2/3), V=705.0, Tat=10e-6, diag=False,
        N=400, dt=0.1e-6, hold=100e-6, seed=1, zs_scale=1.0, traj="cj"):
    rng=np.random.default_rng(seed)
    U0=U0_mK*1e-3*kB; zR=np.pi*w0**2/lam
    wr=np.sqrt(4*U0/(m*w0**2)); wz=np.sqrt(2*U0/(m*zR**2))
    sx=np.sqrt(kB*Tat/(m*wr**2)); sz=np.sqrt(kB*Tat/(m*wz**2)); sv=np.sqrt(kB*Tat/m)
    r=np.stack([rng.normal(0,sx,N),rng.normal(0,sx,N),rng.normal(0,sz,N)])
    v=rng.normal(0,sv,(3,N))
    if diag: ex,ey=1/np.sqrt(2),1/np.sqrt(2)
    else: ex,ey=1.0,0.0
    def pos_vel(t):
        s=np.clip(t/T,0,1)
        if traj=="cj":  # constant jerk, x = D(3s^2-2s^3)
            p=D*(3*s**2-2*s**3); vel=6*D/T*(s-s**2) if 0<t<T else 0.0
        else:  # adiabatic sine on [0,1]: x = D(s - sin(2 pi s)/(2 pi))
            p=D*(s-np.sin(2*np.pi*s)/(2*np.pi)); vel=D/T*(1-np.cos(2*np.pi*s)) if 0<t<T else 0.0
        return p,vel
    def force(r,t):
        p,vel=pos_vel(t)
        x0,y0=p*ex,p*ey
        zsx=zs_scale*f/V*vel*ex; zsy=zs_scale*f/V*vel*ey   # each AOD lenses its own axis
        X=r[0]-x0; Y=r[1]-y0; Z=r[2]
        qx=1+((Z-zsx)/zR)**2; qy=1+((Z-zsy)/zR)**2
        P=np.exp(-2*X**2/(w0**2*qx)-2*Y**2/(w0**2*qy))/np.sqrt(qx*qy)
        dqx=2*(Z-zsx)/zR**2; dqy=2*(Z-zsy)/zR**2
        dlnz=-0.5*dqx/qx-0.5*dqy/qy+2*X**2*dqx/(w0**2*qx**2)+2*Y**2*dqy/(w0**2*qy**2)
        F=np.stack([U0*P*(-4*X/(w0**2*qx)), U0*P*(-4*Y/(w0**2*qy)), U0*P*dlnz])
        return F, -U0*P
    t=0.0; F,_=force(r,t); nsteps=int((T+hold)/dt)
    for i in range(nsteps):
        v+=0.5*dt*F/m; r+=dt*v; t+=dt; F,Upot=force(r,t); v+=0.5*dt*F/m
    E=0.5*m*(v**2).sum(0)+Upot
    return float(np.mean(E<0))
def T50(D,U0,Ts,**kw):
    S=np.array([run(D,T,U0,**kw) for T in Ts])
    i=np.where(S>=0.5)[0]
    if len(i)==0: return None,S
    j=i[0]
    if j==0: return Ts[0],S
    return Ts[j-1]+(0.5-S[j-1])/(S[j]-S[j-1])*(Ts[j]-Ts[j-1]),S
if __name__=="__main__":
    import time; t0=time.time()
    print(run(200e-6,0.6e-3,0.28), time.time()-t0)
