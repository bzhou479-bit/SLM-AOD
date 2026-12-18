import os as _os; ROOT=_os.environ.get("SLMAOD_ROOT", _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))); HERE=_os.path.dirname(_os.path.abspath(__file__))
import os,sys,time,numpy as np
os.chdir(ROOT+'/core/audit'); sys.argv=['x']
exec(open('prac.py').read().split("out={}")[0])
os.chdir(HERE)
S,sim,B=build(CFG["GH_912_2.0_b20"]); effT.B=B
D=S.D_full(); T=float(os.environ.get('TMOVE','763e-6'))
lam=aodsim.LAM; tr=Trajectory(S.B_eff(D),T); ph0,sl0=holo_tilted(S,tr,B,x)
class Ev:
    """Cached propagation for one time t: field on SLM before hologram, then back-transform + P* shift + aperture."""
    def __init__(s_,t,s,wide=129,thr=1e-6):
        N=sim.N; fd=tr.fdev(t); X=sim.xi/S.M_pre
        phi=-(tr.Phi(t-X/S.va)-tr.Phi(t))-2*np.pi*fd*X/S.va
        E=sim.gauss*np.exp(1j*phi); th=theta_P(S,fd)
        k0=1/lam; u0=np.sin(th)/lam; kz0=np.sqrt(k0**2-u0**2); vx=u0/kz0
        u=sim.u; kz=np.sqrt(np.maximum(k0**2-(u+u0)**2,0)); xh,zh=hit(S.d,vx,B)
        H=np.exp(2j*np.pi*zh*(kz-kz0+u*vx)); sgn=np.exp(-2j*np.pi*u*sim.xi[0])
        A=np.fft.fft(E)*H*sgn; cb,sb=np.cos(B),np.sin(B)
        q=(u+u0)*cb+kz*sb-(u0*cb+kz0*sb); a=cb-sb*vx; dq=cb-(u+u0)/np.maximum(kz,1e-30)*sb; sgrid=sim.xi/a
        kA=np.nonzero(np.abs(A)>1e-10*np.abs(A).max())[0]; Ez=np.fft.ifft(A*np.conj(sgn))
        jE=np.nonzero(np.convolve((np.abs(Ez)>thr*np.abs(Ez).max()).astype(float),np.ones(201),'same')>0)[0]
        El=(np.exp(2j*np.pi*np.outer(sgrid[jE],q[kA]))@A[kA])/N
        Sq=xh/cb+sgrid[jE]
        El1=El*np.exp(1j*np.interp(Sq,x,ph0)); F0=np.zeros(N); F0[jE]=0
        Ft=np.zeros(N,complex); Ft[jE]=El1; F0=np.abs(np.fft.fft(Ft))
        kM=np.nonzero(np.convolve((F0>thr*F0.max()).astype(float),np.ones(wide),'same')>0)[0]
        s_.M2=((dq[kM]/a)[:,None]*np.exp(-2j*np.pi*np.outer(q[kM],sgrid[jE]))).astype(np.complex64)
        uu=vx/np.sqrt(1+vx**2)/lam; kz0b=np.sqrt(1/lam**2-uu**2); kzb=np.sqrt(np.maximum(1/lam**2-(sim.u+uu)**2,0))
        s_.post=np.conj(sgn)*np.conj(H)*np.exp(2j*np.pi*s*(kzb-kz0b+sim.u*vx))
        s_.ap=(np.abs((sim.xi+s*vx)*S.M_post)<=RAP); s_.El=El.astype(np.complex64); s_.Sq=Sq; s_.kM=kM
    def field(s_,ph):
        A2=np.zeros(sim.N,complex); A2[s_.kM]=s_.M2@(s_.El*np.exp(1j*np.interp(s_.Sq,x,ph)))
        return np.fft.ifft(A2*s_.post)*s_.ap
    def zI(s_,ph):
        Ip,zp,xp,_=sim._focus(s_.field(ph)); return zp/S.zR,Ip/sim.I_ideal,xp

# ---- fast focus (validated against sim._focus) ----
Xo=S.M_post*sim.xi
def ffocus(Es,zr=4.0):
    zc=np.linspace(-zr,zr,17)*S.zR; n0=(sim.NP-sim.N)//2
    Fc=np.zeros((len(zc),sim.NP),complex)
    Fc[:,n0:n0+sim.N]=Es[None,:]*np.exp(-1j*np.pi*Xo[None,:]**2*zc[:,None]/(lam*S.f_obj**2))
    I=np.abs(np.fft.fftshift(np.fft.fft(np.fft.ifftshift(Fc,axes=1),axis=1),axes=1))**2
    iz,ix=np.unravel_index(np.argmax(I),I.shape); xp=sim.xa[ix]
    zf=np.linspace(zc[max(iz-1,0)],zc[min(iz+1,len(zc)-1)],33); xf=xp+np.linspace(-0.6,0.6,41)*S.w0
    m=np.abs(Es)>1e-7*np.abs(Es).max(); Ex=Es[m]; X=Xo[m]
    P=np.exp(-1j*np.pi*X[None,:]**2*zf[:,None]/(lam*S.f_obj**2))*Ex[None,:]
    If=np.abs(P@np.exp(-2j*np.pi*np.outer(X,xf)/(lam*S.f_obj)))**2
    a,b=np.unravel_index(np.argmax(If),If.shape); zp=zf[a]; R=If.max(1)
    if 0<a<len(zf)-1:
        y0,y1,y2=R[a-1],R[a],R[a+1]; den=y0-2*y1+y2
        if den!=0: d_=0.5*(y0-y2)/den; zp=zf[a]+d_*(zf[1]-zf[0]); y1=y1-0.25*(y0-y2)*d_
    else: y1=If[a,b]
    return zp/S.zR, y1, xf[b]
_e=Ev(0.0,11.1998e-3); _E=_e.field(ph0); ISCALE=(sim._focus(_E)[0]/sim.I_ideal)/ffocus(_E)[1]
def fzI(ev,ph):
    z,I,xp=ffocus(ev.field(ph)); return z,I*ISCALE,xp
def Sidle(tau):
    fd=tr.fdev(tau*T); th=theta_P(S,fd); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2); xh,zh=hit(S.d,vx,B); return xh/np.cos(B)
def corr_phase(p,Sc,side,sig=0.4e-3,step=0.4e-3):
    """curvature correction: Gaussian bumps around Sc, zero net integral (no tilt change across the sweep);
    integrated from the outer side so the phase inside the sweep beyond the region is unchanged (up to piston)."""
    K=len(p); cen=Sc+side*(np.arange(K)-(K-1)/2)*step
    G=np.exp(-0.5*((x[None,:]-cen[:,None])/sig)**2); dx=x[1]-x[0]
    cI=G.sum(1)*dx; p=np.asarray(p)-cI*(cI@p)/(cI@cI)
    dc=p@G
    if side<0:  # left end: integrate from the left
        sl=np.concatenate([[0],np.cumsum(.5*(dc[1:]+dc[:-1])*dx)]); ph=np.concatenate([[0],np.cumsum(.5*(sl[1:]+sl[:-1])*dx)])
        ph-=ph[-1]
    else:
        r=dc[::-1]; sl=np.concatenate([[0],np.cumsum(.5*(r[1:]+r[:-1])*dx)]); ph=np.concatenate([[0],np.cumsum(.5*(sl[1:]+sl[:-1])*dx)])
        ph=ph[::-1]; ph-=ph[0]
    return ph, dc
