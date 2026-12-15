"""Classical 2D (x,z) atom motion in the moving tweezer: V = -Uw * I(x,z,t) * Iy(z) / (waiting peak), frame moving with the spot centroid.
Uw = depth of the waiting trap (RF power set to restore it). Atom starts at rest at the bottom of the waiting trap."""
import numpy as np, glob, json, sys
from scipy.interpolate import CubicSpline
DNOM=0.912e-6*30e6*14.36e-3/705.0   # full AOD sweep at the atoms, lambda B f_obj/(va M_pre M_post)
kB=1.380649e-23; m=132.905*1.66054e-27; hbar=1.054571817e-34
def load(f):
    d=np.load(f); ts=d['ts']; zr=d['zg']/float(d['zR']); xr=d['xr']/float(d['w0']); w0=float(d['w0']); zR=float(d['zR']); T=float(d['T'])
    J=d['I'].astype(np.float64)*(1/np.sqrt(1+zr**2))[None,:,None]; J/=J[0].max()
    xc=CubicSpline(ts,d['XC']); return ts,zr,xr,J,w0,zR,T,xc,float(d['s'])
def bil(F,zq,xq,z0,dz,x0,dx):
    fz=np.clip((zq-z0)/dz,0,F.shape[0]-1.0001); fx=np.clip((xq-x0)/dx,0,F.shape[1]-1.0001)
    i=fz.astype(int); j=fx.astype(int); a=fz-i; b=fx-j
    return (1-a)*(1-b)*F[i,j]+a*(1-b)*F[i+1,j]+(1-a)*b*F[i,j+1]+a*b*F[i+1,j+1]
def simulate(f,Uw_mK,thold=150e-6,dt=2e-8):
    ts,zr,xr,J,w0,zR,T,xc,s=load(f); Uw=np.asarray(Uw_mK)*1e-3*kB; n=len(ts); dts=ts[1]-ts[0]
    Gz=np.gradient(J,zr,axis=1); Gx=np.gradient(J,xr,axis=2); z0,dz,x0,dx=zr[0],zr[1]-zr[0],xr[0],xr[1]-xr[0]
    Kz=Uw/(m*zR**2); Kx=Uw/(m*w0**2); axc=xc.derivative(2)
    def acc(zq,xq,t):
        k=min(max((t-ts[0])/dts,0),n-1.000001); i=int(k); a=k-i; j=min(i+1,n-1)
        gz=(1-a)*bil(Gz[i],zq,xq,z0,dz,x0,dx)+a*bil(Gz[j],zq,xq,z0,dz,x0,dx)
        gx=(1-a)*bil(Gx[i],zq,xq,z0,dz,x0,dx)+a*bil(Gx[j],zq,xq,z0,dz,x0,dx)
        tau=t/T; anom=DNOM/T**2*(60*tau-180*tau**2+120*tau**3) if 0<=tau<=1 else 0.0   # min-jerk RF sweep (lab frame of the carrier)
        fr=-(axc(min(max(t,ts[0]),ts[-1]))+anom)/w0 if ts[0]<=t<=ts[-1] else -anom/w0
        return Kz*gz, Kx*gx+fr
    # start: relax to the bottom of the waiting trap (damped, static potential at ts[0])
    iz,ix=np.unravel_index(J[0].argmax(),J[0].shape); zq=np.full(len(Uw),zr[iz]); xq=np.full(len(Uw),xr[ix]); vz=np.zeros(len(Uw)); vx=np.zeros(len(Uw))
    for _ in range(40000):
        az,ax=acc(zq,xq,ts[0]-1); vz=0.995*(vz+az*1e-8); vx=0.995*(vx+ax*1e-8); zq=zq+vz*1e-8; xq=xq+vx*1e-8
    vz[:]=0; vx[:]=0; t=ts[0]; tend=ts[-1]+thold; lost=np.zeros(len(Uw),bool); zmax=np.zeros(len(Uw)); xmax=np.zeros(len(Uw))
    zs0=zq.copy(); xs0=xq.copy()
    while t<tend:
        a1=acc(zq,xq,t); a2=acc(zq+.5*dt*vz,xq+.5*dt*vx,t+.5*dt)
        a3=acc(zq+.5*dt*(vz+.5*dt*a1[0]),xq+.5*dt*(vx+.5*dt*a1[1]),t+.5*dt)
        a4=acc(zq+dt*(vz+.5*dt*a2[0]),xq+dt*(vx+.5*dt*a2[1]),t+dt)
        zq,xq,vz,vx=(zq+dt*(vz+dt/6*(a1[0]+a2[0]+a3[0])), xq+dt*(vx+dt/6*(a1[1]+a2[1]+a3[1])),
                     vz+dt/6*(a1[0]+2*a2[0]+2*a3[0]+a4[0]), vx+dt/6*(a1[1]+2*a2[1]+2*a3[1]+a4[1]))
        t+=dt; lost|=(np.abs(zq)>4.8)|(np.abs(xq)>3.8)
    Jf=J[-1]; E=(0.5*m*((vz*zR)**2+(vx*w0)**2)+Uw*(Jf.max()-bil(Jf,zq,xq,z0,dz,x0,dx)))/kB*1e6
    Ez=0.5*m*(vz*zR)**2/kB*1e6; 
    return dict(T=T,s=s,E=E,lost=lost,start=(float(zs0[0]),float(xs0[0])))
def waiting_freqs(f,i=0):
    """Normal-mode frequencies of the trap at sample i from the 2D Hessian, relative to an ideal Gaussian trap of the same depth:
    returns (soft mode / ideal axial, stiff mode / ideal radial, tilt of the soft mode from the z axis in degrees)."""
    ts,zr,xr,J,w0,zR,T,xc,s=load(f); J0=J[i]/J[i].max(); iz,ix=np.unravel_index(J0.argmax(),J0.shape); hz=zr[1]-zr[0]; hx=xr[1]-xr[0]
    Jzz=(J0[iz+1,ix]-2*J0[iz,ix]+J0[iz-1,ix])/hz**2; Jxx=(J0[iz,ix+1]-2*J0[iz,ix]+J0[iz,ix-1])/hx**2
    Jxz=(J0[iz+1,ix+1]-J0[iz+1,ix-1]-J0[iz-1,ix+1]+J0[iz-1,ix-1])/(4*hz*hx)
    H=-np.array([[Jzz/zR**2,Jxz/(zR*w0)],[Jxz/(zR*w0),Jxx/w0**2]]); ev,V=np.linalg.eigh(H)
    return np.sqrt(max(ev[0],0)/(2/zR**2)), np.sqrt(max(ev[1],0)/(4/w0**2)), np.degrees(np.arctan2(abs(V[1,0])*zR/w0*0+abs(V[1,0]),abs(V[0,0])))
if __name__=="__main__":
    Uw=np.round(np.arange(0.3,3.01,0.1),2); res={}
    files=sorted(glob.glob(sys.argv[1] if len(sys.argv)>1 else "q_T*.npz"),key=lambda s:int(s.split('T')[-1][:-4]))
    for f in files:
        r=simulate(f,Uw); E=r['E']; L=r['lost']; wz,wx,ang=waiting_freqs(f)
        res[int(round(r['T']*1e6))]=dict(Uw=Uw.tolist(),E=E.tolist(),lost=L.tolist(),wz=wz,wx=wx,s=r['s'])
        b=lambda lo,hi: E[(Uw>=lo-1e-9)&(Uw<=hi+1e-9)]
        print(f"T={r['T']*1e6:5.0f} us (s={r['s']*1e3:.1f} mm): waiting trap soft/stiff mode vs ideal axial/radial {wz:.2f}/{wx:.2f} | energy after move (uK) at 0.5/1/2 mK: "
              f"{np.interp(0.5,Uw,E):.0f}/{np.interp(1,Uw,E):.0f}/{np.interp(2,Uw,E):.0f}; worst 0.5-1 mK {b(0.5,1).max():.0f}, 1-2 mK {b(1,2).max():.0f}, "
              f"median 0.5-2 mK {np.median(b(0.5,2)):.0f}; lost at {Uw[L].tolist()} mK",flush=True)
    json.dump(res,open("dyn3.json" if len(sys.argv)<2 else "dyn3_one.json","w"))
