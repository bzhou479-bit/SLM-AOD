"""3D trap test with the real T2 lenses (review, 2026-12-17).
Adds to split3d's ideal-T2 model, per instant, from review/t2lens.npz (ray-traced L3 = AC508-100-B, L4 = same form f=600):
  - beam landing shift on the objective BFP from the lenses' pupil aberration (function of the chief-ray angle at P*),
  - field curvature + astigmatism: x (tangential) and y (sagittal) focus shifts at the atoms.
s (L3 position) is re-optimized with the lens walk included. Configs:
  ideal    paraxial T2 (as all published results)
  built    L3 curved side toward the SLM (catalog orientation)
  flipped  L3 flat side toward the SLM
  fixed    flipped + hologram x-curvature that moves the x focus onto the y focus (x-y astigmatism removed)
Usage: python realt2.py CASE CONFIG  -> results/realt2_CASE_CONFIG.json"""
import sys as _s; ARGS=list(_s.argv)
from split3d import *
from truemj import TabTraj
LT=np.load(os.path.join(ROOT,'checks','review','t2lens.npz'))
KEY="GH_912_2.0_b20"
CASES={'GAEA387':('full',387.2e-6,None),'GAEA340d':('full',340e-6,'tmj_f_T340.npz'),
       'PLUTO596':('full',596e-6,None),'PLUTO556d':('full',556e-6,'tmj_f_T556.npz'),
       'TEST763':('full',763e-6,None),'T200_119':('200',118.8e-6,None)}
def lens(theta,cfg,fobj,f4):
    if cfg=='ideal': return 0.0,0.0,0.0
    nm='flipped' if cfg in('flipped','fixed') else 'built'; a=abs(theta); sg=np.sign(theta)
    w=sg*np.interp(a,LT['theta'],LT[nm+'_walk'])*1e-3
    m=(fobj/(LT['f4']*1e-3))**2
    dzx=np.interp(a,LT['theta'],LT[nm+'_dzt'])*1e-3*m; dzy=np.interp(a,LT['theta'],LT[nm+'_dzs'])*1e-3*m
    if cfg=='fixed': dzx=dzy
    return -w,dzx,dzy          # BFP shift in the simulator's (non-inverted) frame, x and y focus shifts [m]
def run(case,cfg,NS=100):
    mode,T,npz=CASES[case]; c,S,sim,B=getsim(KEY,False); lam=c[3]
    if npz: z=np.load(npz); tr=TabTraj(float(z['T']),z['f'],float(z['B'])); D=None
    else: D=D_for(S,B,mode,T); tr=Trajectory(S.B_eff(D),T)
    ph,sl=holo_tilted(S,tr,B,x); fn=holo_fn(x,ph); slp=float(np.abs(sl).max()); fine=slp>550e3
    c,S,sim,B=getsim(KEY,fine); Xo=S.M_post*sim.xi
    ts=np.linspace(0,tr.T,NS); C=[];A=[];V=[];EP=[]
    for t in ts:
        Ep=pupil_tilt(sim,tr,t,fn,B); I=abs(Ep)**2; F=abs(np.fft.fft(Ep))**2
        th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
        C.append((I*sim.xi).sum()/I.sum()); A.append(lam*(F*sim.u).sum()/F.sum()); V.append(vx); EP.append(Ep)
    C,A,V=map(np.array,(C,A,V)); TH=np.arctan(V)+A
    LW=np.array([lens(t_,cfg,S.f_obj,0)[0] for t_ in TH])/S.M_post      # lens BFP shift referred to the P* plane
    ss=np.linspace(0,S.d,526); s=float(ss[np.argmin([np.abs(C+q*(V+A)+LW).max() for q in ss])])
    walk=(C+s*(V+A)+LW)*S.M_post
    if not hasattr(sim,'_J0'):
        g=sim.gauss.astype(complex); m=np.abs(g)>1e-7*np.abs(g).max()
        sim._J0=(np.abs((np.exp(-1j*np.pi*Xo[m][None,:]**2*(zg*S.zR)[:,None]/(lam*S.f_obj**2))*g[m][None,:])@np.exp(-2j*np.pi*np.outer(Xo[m],xg*S.w0)/(lam*S.f_obj)))**2*Iy[:,None]).max()
    rs=[];pk=[];xs=[];zb=[]
    for i,t in enumerate(ts):
        Ep=EP[i]; vx=V[i]; dX,dzx,dzy=lens(TH[i],cfg,S.f_obj,0)
        u0=vx/np.sqrt(1+vx**2)/lam; kz0=np.sqrt(1/lam**2-u0**2); kz=np.sqrt(np.maximum(1/lam**2-(sim.u+u0)**2,0))
        Xl=(sim.xi+s*vx)*S.M_post+dX
        Es=np.fft.ifft(np.fft.fft(Ep)*np.exp(2j*np.pi*s*(kz-kz0+sim.u*vx)))*(np.abs(Xl)<=RAP)
        n0=(sim.NP-sim.N)//2; F=np.zeros(sim.NP,complex); F[n0:n0+sim.N]=Es; P=np.abs(np.fft.fftshift(np.fft.fft(np.fft.ifftshift(F))))**2; xc=(P*sim.xa).sum()/P.sum()
        m=np.abs(Es)>1e-7*np.abs(Es).max(); E=Es[m]*np.exp(1j*np.pi*Xl[m]**2*dzx/(lam*S.f_obj**2)); X=Xl[m]
        Iyz=1/np.sqrt(1+(zg-dzy/S.zR)**2)
        J=np.abs((np.exp(-1j*np.pi*X[None,:]**2*(zg*S.zR)[:,None]/(lam*S.f_obj**2))*E[None,:])@np.exp(-2j*np.pi*np.outer(X,xc+xg*S.w0)/(lam*S.f_obj)))**2*Iyz[:,None]
        rs.append(ratio(J)); pk.append(J.max()); xs.append(xc); iz,ix=np.unravel_index(np.argmax(J),J.shape); zb.append(zg[iz])
    pk=np.array(pk)/sim._J0; rs=np.array(rs)
    return dict(case=case,cfg=cfg,T=tr.T,s=s,walk_max=float(np.abs(walk).max()),walk_ends=[float(walk[0]),float(walk[-1])],
                tilt_ends_deg=[float(np.degrees(np.arctan(w/S.f_obj))) for w in (walk[0],walk[-1])],
                theta_end_mrad=[float(TH[0]*1e3),float(TH[-1]*1e3)],
                rmax=float(rs.max()),split=bool(rs.max()>=0.5),peak_min=float(pk.min()),present=bool(pk.min()>=0.2),
                tau_worst=float(np.argmax(rs)/(NS-1)),bottom_z_ends_zR=[float(zb[0]),float(zb[-1])],
                dz_lens_ends_zR=[[float(lens(TH[k],cfg,S.f_obj,0)[1]/S.zR),float(lens(TH[k],cfg,S.f_obj,0)[2]/S.zR)] for k in (0,-1)])
if __name__=="__main__":
    case,cfg=ARGS[1],ARGS[2]; import time; t0=time.time(); r=run(case,cfg); r['sec']=time.time()-t0
    json.dump(r,open(f"realt2_{case}_{cfg}.json","w"),indent=1); print(json.dumps(r))
