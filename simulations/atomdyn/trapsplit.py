import os as _os; ROOT=_os.environ.get("SLMAOD_ROOT", _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))); HERE=_os.path.dirname(_os.path.abspath(__file__))
"""Trap-limited speed: Caltech's no-split criterion applied to the real 3D trap.
Usage (from atomdyn/): MODE=holo TS=350,400 python trapsplit.py   [CLIP=1: hard 15 mm AOD aperture; FINE=1: 2 um pupil grid,
needed when the hologram slope exceeds ~700 rad/mm, i.e. T < ~340 us; MODE=plain: no hologram, calibration]
Writes results/scan3[f]_<mode>[_clip][SUF].json: per time sample, every secondary maximum as (ratio, dip, dz/zR, dx/w0).
3D intensity = scan-axis I(x,z) from the full model x static-tone factor 1/sqrt(1+(z/zR)^2).
Split ratio r(t) = (2nd highest local maximum)/(highest), grid x +-8 w0, z +-8 zR. Split when r >= RC (0.5).
MODE=holo: tilt-corrected hologram designed for T, P* re-optimized; MODE=plain: no hologram, T2 images P (s=0)."""
import os,sys,numpy as np,time
from scipy import ndimage
os.chdir(ROOT+'/core/audit'); sys.argv=['x']
exec(open('prac.py').read().split("out={}")[0])
S,sim,B=build(CFG["GH_912_2.0_b20"]); effT.B=B; D=S.D_full(); lam=aodsim.LAM
CLIP=os.environ.get('CLIP')=='1'; MODE=os.environ.get('MODE','holo'); RC=float(os.environ.get('RC',0.5)); BC=float(os.environ.get('BC',0.1))
if CLIP: S.A=15e-3; S.clip=True; sim=Sim(S,N=4096,dx=4e-6,zspan=25,nz=201); sim.refine=True
if os.environ.get('FINE')=='1': sim=Sim(S,N=8192,dx=2e-6,zspan=25,nz=201); sim.refine=True   # 2 um pupil grid: twice the hologram-slope range
Xo=S.M_post*sim.xi; zg=np.linspace(-6,6,241); xg=np.linspace(-6,6,241); Iy=1/np.sqrt(1+zg**2)
def evalT(T,ns=200):
    tr=Trajectory(S.B_eff(D),T)
    if MODE=='holo':
        ph,sl=holo_tilted(S,tr,B,x); fn=holo_fn(x,ph); slope=float(np.abs(sl).max())
        C=[];A=[];V=[]
        for tau in taus:
            t=tau*T; Ep=pupil_tilt(sim,tr,t,fn,B); I=abs(Ep)**2; F=abs(np.fft.fft(Ep))**2
            th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
            C.append((I*sim.xi).sum()/I.sum()); A.append(lam*(F*sim.u).sum()/F.sum()); V.append(vx)
        C,A,V=map(np.array,(C,A,V)); ss=np.linspace(0,S.d,226); s=float(ss[np.argmin([np.abs(C+q*(V+A)).max() for q in ss])])
    else:
        fn=lambda q: np.zeros_like(q); s=0.0; slope=0.0
    def pupil(t):
        Ep=pupil_tilt(sim,tr,t,fn,B); th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
        u0=vx/np.sqrt(1+vx**2)/lam; kz0=np.sqrt(1/lam**2-u0**2); kz=np.sqrt(np.maximum(1/lam**2-(sim.u+u0)**2,0))
        return np.fft.ifft(np.fft.fft(Ep)*np.exp(2j*np.pi*s*(kz-kz0+sim.u*vx)))*(np.abs((sim.xi+s*vx)*S.M_post)<=RAP), vx
    def J3(Es,vx):
        n0=(sim.NP-sim.N)//2; F=np.zeros(sim.NP,complex); F[n0:n0+sim.N]=Es
        P=np.abs(np.fft.fftshift(np.fft.fft(np.fft.ifftshift(F))))**2; xc=(P*sim.xa).sum()/P.sum()
        m=np.abs(Es)>1e-7*np.abs(Es).max(); E=Es[m]; X=(Xo+S.M_post*s*vx)[m]   # lab pupil coordinate M_post*(xi+s*vx)
        Pz=np.exp(-1j*np.pi*X[None,:]**2*(zg*S.zR)[:,None]/(lam*S.f_obj**2))*E[None,:]
        I=np.abs(Pz@np.exp(-2j*np.pi*np.outer(X,xc+xg*S.w0)/(lam*S.f_obj)))**2
        return I*Iy[:,None]
    def ratio(J):
        """r = 2nd/1st local maximum; b = barrier between them (lower peak - saddle) / main peak. Split: r>=RC and b>=BC."""
        mx=(J==ndimage.maximum_filter(J,size=3,mode='constant'))&(J>0.05*J.max()); mx[[0,-1],:]=False; mx[:,[0,-1]]=False
        pk=np.argwhere(mx); v=J[mx]; o=np.argsort(v)[::-1]; pk=pk[o]; v=v[o]
        out=[]
        for k in range(1,min(len(v),6)):
            lo_,hi_=0.0,v[k]
            for _ in range(40):
                c=0.5*(lo_+hi_); L,_=ndimage.label(J>=c,structure=np.ones((3,3)))
                if L[tuple(pk[0])]==L[tuple(pk[k])]: lo_=c
                else: hi_=c
            out.append((float(v[k]/v[0]),float((v[k]-lo_)/v[0]),float(zg[pk[k][0]]-zg[pk[0][0]]),float(xg[pk[k][1]]-xg[pk[0][1]])))
        return out
    ts=np.linspace(0,T,ns); lob=[ratio(J3(*pupil(t))) for t in ts]
    return dict(T=T,s=s,slope=slope,ts=ts.tolist(),lobes=lob)
import json
out={}
fn=HERE+f"/results/scan3{'f' if os.environ.get('FINE')=='1' else ''}_{MODE}{'_clip' if CLIP else ''}{os.environ.get('SUF','')}.json"
if os.path.exists(fn): out=json.load(open(fn))
for T in [float(a)*1e-6 for a in os.environ["TS"].split(",") if a not in out]:
    d=evalT(T); out[f"{T*1e6:.0f}"]=d; json.dump(out,open(fn,'w'))
    for BC in (0.005,0.01,0.02):
        sp=[max([e[0] for e in L if e[1]>=BC],default=0) for L in d['lobes']]
        print(f"{MODE}{' clip' if CLIP else ''} T={T*1e6:.0f} us BC={BC}: max ratio {max(sp):.2f}, split fraction (r>=0.5) {np.mean(np.array(sp)>=0.5)*100:.1f}%",flush=True)
