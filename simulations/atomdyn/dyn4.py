"""Same physics as dyn3 (2D x-z classical motion, frame on the RF sweep + hologram centroid, static-tone across-move axis,
RF power restoring the waiting depth), but with bicubic-spline potentials so the energy bookkeeping has no grid floor."""
import numpy as np, glob, json, sys
from scipy.interpolate import CubicSpline, RectBivariateSpline
from scipy.optimize import minimize
from dyn3 import load, waiting_freqs, DNOM
kB=1.380649e-23; m=132.905*1.66054e-27
def simulate(f,Uw_mK,thold=150e-6,dt=2e-8,static=False):
    ts,zr,xr,J,w0,zR,T,xc,s=load(f)
    if static: J=np.repeat(J[:1],len(ts),0)
    Uw=np.asarray(Uw_mK)*1e-3*kB; n=len(ts); dts=ts[1]-ts[0]; Kz=Uw/(m*zR**2); Kx=Uw/(m*w0**2); axc=xc.derivative(2)
    import os as _o; base=_o.path.basename(f); fpp=None
    if base.startswith('d'):     # RF designed for a min-jerk atom: AOD-sweep acceleration from the designed f(t), x_AOD = DNOM f_dev / B
        root=_o.path.dirname(_o.path.dirname(_o.path.dirname(_o.path.abspath(__file__)))); zf=np.load(f"{root}/simulations/lim3d/results/tmj_f_T{T*1e6:.0f}.npz")
        fpp=CubicSpline(zf["tau"]*float(zf["T"]),zf["f"]).derivative(2); Bd=float(zf["B"])
    SP=[RectBivariateSpline(zr,xr,J[i]) for i in range(n)]
    def grad(i,zq,xq): return SP[i].ev(zq,xq,dx=1), SP[i].ev(zq,xq,dy=1)
    def acc(zq,xq,t):
        k=min(max((t-ts[0])/dts,0),n-1.000001); i=int(k); a=k-i; j=min(i+1,n-1)
        gz1,gx1=grad(i,zq,xq); gz2,gx2=grad(j,zq,xq); gz=(1-a)*gz1+a*gz2; gx=(1-a)*gx1+a*gx2
        tau=t/T
        if fpp is None: anom=DNOM/T**2*(60*tau-180*tau**2+120*tau**3) if (0<=tau<=1 and not static) else 0.0
        else: anom=DNOM*float(fpp(t))/Bd if (0<=tau<=1 and not static) else 0.0
        fr=-((axc(min(max(t,ts[0]),ts[-1])) if not static else 0.0)+anom)/w0
        return Kz*gz, Kx*gx+fr
    def bottom(i):
        iz,ix=np.unravel_index(J[i].argmax(),J[i].shape)
        r=minimize(lambda p:-SP[i].ev(p[0],p[1]),[zr[iz],xr[ix]],jac=lambda p:-np.array([SP[i].ev(p[0],p[1],dx=1),SP[i].ev(p[0],p[1],dy=1)]),method='BFGS',options=dict(gtol=1e-10))
        return r.x, -r.fun
    (z0,x0),_=bottom(0); zq=np.full(len(Uw),z0); xq=np.full(len(Uw),x0); vz=np.zeros(len(Uw)); vx=np.zeros(len(Uw))
    t=ts[0]; tend=ts[-1]+thold; lost=np.zeros(len(Uw),bool)
    while t<tend:
        a1=acc(zq,xq,t); a2=acc(zq+.5*dt*vz,xq+.5*dt*vx,t+.5*dt)
        a3=acc(zq+.5*dt*(vz+.5*dt*a1[0]),xq+.5*dt*(vx+.5*dt*a1[1]),t+.5*dt)
        a4=acc(zq+dt*(vz+.5*dt*a2[0]),xq+dt*(vx+.5*dt*a2[1]),t+dt)
        zq,xq,vz,vx=(zq+dt*(vz+dt/6*(a1[0]+a2[0]+a3[0])), xq+dt*(vx+dt/6*(a1[1]+a2[1]+a3[1])),
                     vz+dt/6*(a1[0]+2*a2[0]+2*a3[0]+a4[0]), vx+dt/6*(a1[1]+2*a2[1]+2*a3[1]+a4[1]))
        t+=dt; lost|=(np.abs(zq)>zr.max()-0.2)|(np.abs(xq)>xr.max()-0.2)
    _,Jm=bottom(n-1)
    Ez=0.5*m*(vz*zR)**2; Ex=0.5*m*(vx*w0)**2; Ep=Uw*(Jm-SP[n-1].ev(zq,xq))
    E=(Ez+Ex+Ep)/kB*1e6
    return dict(T=T,s=s,E=E,lost=lost)
if __name__=="__main__":
    Uw=np.round(np.arange(0.3,3.01,0.1),2); res={}
    pat=sys.argv[1] if len(sys.argv)>1 else "q_T*.npz"; static=len(sys.argv)>2
    files=sorted(glob.glob(pat),key=lambda s:int(s.split('T')[-1][:-4]))
    for f in files:
        r=simulate(f,Uw,static=static); E=r['E']; L=r['lost']; wz,wx,_=waiting_freqs(f)
        res[int(round(r['T']*1e6))]=dict(Uw=Uw.tolist(),E=E.tolist(),lost=L.tolist(),wz=wz,wx=wx,s=r['s'])
        b=lambda lo,hi: E[(Uw>=lo-1e-9)&(Uw<=hi+1e-9)&~L]
        print(f"T={r['T']*1e6:5.0f} us (s={r['s']*1e3:.1f} mm){' STATIC TEST' if static else ''}: waiting soft/stiff mode {wz:.2f}/{wx:.2f} | E after move (uK) at 0.5/1/2 mK: "
              f"{np.interp(0.5,Uw,E):.1f}/{np.interp(1,Uw,E):.1f}/{np.interp(2,Uw,E):.1f}; worst 0.5-1 mK {b(0.5,1).max() if b(0.5,1).size else float('nan'):.1f}, "
              f"1-2 mK {b(1,2).max() if b(1,2).size else float('nan'):.1f}; lost at {Uw[L].tolist()} mK",flush=True)
    if not static: json.dump(res,open("dyn4.json","w"))
