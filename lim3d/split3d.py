"""3D no-split test for any design row (lab pupil coordinate, 8-neighbour saddle, 0.05 zR x 0.05 w0 grid, +-6 zR/w0).
Split = a second local maximum >= 50% of the main behind a dip >= 1% of the peak, at any of NS instants."""
from common import *
from scipy import ndimage
zg=np.linspace(-6,6,241); xg=np.linspace(-6,6,241); Iy=1/np.sqrt(1+zg**2)
_cache={}
def getsim(key,fine):
    k=(key,fine)
    if k not in _cache:
        c,S,sim,B=setup(key)
        if fine: sim=Sim(S,N=8192,dx=2e-6,zspan=25,nz=201); sim.refine=True
        _cache[k]=(c,S,sim,B)
    c,S,sim,B=_cache[k]; aodsim.LAM=c[3]; effT.B=B; return c,S,sim,B
def ratio(J,BC=0.01):
    mx=(J==ndimage.maximum_filter(J,size=3,mode='constant'))&(J>0.05*J.max()); mx[[0,-1],:]=False; mx[:,[0,-1]]=False
    pk=np.argwhere(mx); v=J[mx]; o=np.argsort(v)[::-1]; pk=pk[o]; v=v[o]; best=0.0
    for k in range(1,min(len(v),6)):
        lo_,hi_=0.0,v[k]
        for _ in range(30):
            c=0.5*(lo_+hi_); L,_=ndimage.label(J>=c,structure=np.ones((3,3)))
            if L[tuple(pk[0])]==L[tuple(pk[k])]: lo_=c
            else: hi_=c
        if (v[k]-lo_)/v[0]>=BC: best=max(best,v[k]/v[0])
    return best
def split_test(key,mode,T,NS=160,plain=False):
    c,S,sim,B=getsim(key,False); D=D_for(S,B,mode,T) if not plain else S.D_full(); lam=c[3]
    tr=Trajectory(S.B_eff(D),T)
    if plain: fn=lambda q: np.zeros_like(q); sl=np.zeros(1); s=0.0
    else:
        ph,sl=holo_tilted(S,tr,B,x); fn=holo_fn(x,ph)
    slp=float(np.abs(sl).max()); fine=slp>550e3
    c,S,sim,B=getsim(key,fine); Xo=S.M_post*sim.xi
    if not plain:
        C=[];A=[];V=[]
        for tau in taus:
            t=tau*T; Ep=pupil_tilt(sim,tr,t,fn,B); I=abs(Ep)**2; F=abs(np.fft.fft(Ep))**2
            th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
            C.append((I*sim.xi).sum()/I.sum()); A.append(lam*(F*sim.u).sum()/F.sum()); V.append(vx)
        C,A,V=map(np.array,(C,A,V)); ss=np.linspace(0,S.d,226); s=float(ss[np.argmin([np.abs(C+q*(V+A)).max() for q in ss])])
    rs=[];pk=[];xs=[]
    for t in np.linspace(0,T,NS):
        Ep=pupil_tilt(sim,tr,t,fn,B); th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
        u0=vx/np.sqrt(1+vx**2)/lam; kz0=np.sqrt(1/lam**2-u0**2); kz=np.sqrt(np.maximum(1/lam**2-(sim.u+u0)**2,0))
        Es=np.fft.ifft(np.fft.fft(Ep)*np.exp(2j*np.pi*s*(kz-kz0+sim.u*vx)))*(np.abs((sim.xi+s*vx)*S.M_post)<=RAP)
        n0=(sim.NP-sim.N)//2; F=np.zeros(sim.NP,complex); F[n0:n0+sim.N]=Es; P=np.abs(np.fft.fftshift(np.fft.fft(np.fft.ifftshift(F))))**2; xc=(P*sim.xa).sum()/P.sum()
        m=np.abs(Es)>1e-7*np.abs(Es).max(); E=Es[m]; X=(Xo+S.M_post*s*vx)[m]
        J=np.abs((np.exp(-1j*np.pi*X[None,:]**2*(zg*S.zR)[:,None]/(lam*S.f_obj**2))*E[None,:])@np.exp(-2j*np.pi*np.outer(X,xc+xg*S.w0)/(lam*S.f_obj)))**2*Iy[:,None]
        rs.append(ratio(J)); pk.append(J.max()); xs.append(xc)
    if not hasattr(sim,'_J0'):
        g=sim.gauss.astype(complex); m=np.abs(g)>1e-7*np.abs(g).max()
        sim._J0=(np.abs((np.exp(-1j*np.pi*Xo[m][None,:]**2*(zg*S.zR)[:,None]/(lam*S.f_obj**2))*g[m][None,:])@np.exp(-2j*np.pi*np.outer(Xo[m],xg*S.w0)/(lam*S.f_obj)))**2*Iy[:,None]).max()
    pk=np.array(pk)/sim._J0
    Dtrue=D+(xs[-1]-xs[0]) if not plain else D
    return dict(key=key,mode=mode,T=T,D=D,Dtrue=float(Dtrue),s=s,slope=slp/1e3,fine=fine,rmax=float(max(rs)),split=bool(max(rs)>=0.5),
                tau_worst=float(np.argmax(rs)/(NS-1)),peak_min=float(pk.min()),peak_end=[float(pk[0]),float(pk[-1])])
