"""Data for the 912 nm setup animations on the 3D trap model (G&H 4085, 2 mm SLM beam, 20 deg, full band).
Per move: tilt-corrected hologram on a 0.1 mm grid, beam geometry per tau, P* offset s0, and the 3D trap
(scan-axis x-z field from the full model x ideal static-tone axis, lab pupil coordinate, 20 mm aperture) at 41 tau,
hologram on (T2 at P*) and plain AOD (no hologram, T2 imaging P). Maps: x, z in +-6 w0, +-6 zR, 61 x 61, normalized
to their own peak (peak stored separately, in units of the ideal trap). Usage: python animdata.py 763,596,387"""
import os, sys, json, base64
AHERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(os.path.dirname(os.path.dirname(AHERE)),"simulations","lim3d"))
ARGS=list(sys.argv)
from split3d import *
from tiltsim import hit
KEY="GH_912_2.0_b20"; TT=np.linspace(0,1,41); SUB=slice(0,241,4)   # 61 x 61 display grid
SLM=dict(PLUTO=dict(name="PLUTO-2.1",p=8.0,W=15.36,H=8.64,n=1920),GAEA=dict(name="GAEA-2.1",p=3.74,W=15.56,H=9.22,n=4160))
def fields(S,sim,tr,fn,B,lam,s,T,Xo,J0):
    out=[]
    for tau in TT:
        t=tau*T; Ep=pupil_tilt(sim,tr,t,fn,B); th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
        u0=vx/np.sqrt(1+vx**2)/lam; kz0=np.sqrt(1/lam**2-u0**2); kz=np.sqrt(np.maximum(1/lam**2-(sim.u+u0)**2,0))
        Es=np.fft.ifft(np.fft.fft(Ep)*np.exp(2j*np.pi*s*(kz-kz0+sim.u*vx)))*(np.abs((sim.xi+s*vx)*S.M_post)<=RAP)
        n0=(sim.NP-sim.N)//2; F=np.zeros(sim.NP,complex); F[n0:n0+sim.N]=Es; P=np.abs(np.fft.fftshift(np.fft.fft(np.fft.ifftshift(F))))**2; xc=(P*sim.xa).sum()/P.sum()
        m=np.abs(Es)>1e-7*np.abs(Es).max(); E=Es[m]; X=(Xo+S.M_post*s*vx)[m]
        J=np.abs((np.exp(-1j*np.pi*X[None,:]**2*(zg*S.zR)[:,None]/(lam*S.f_obj**2))*E[None,:])@np.exp(-2j*np.pi*np.outer(X,xc+xg*S.w0)/(lam*S.f_obj)))**2*Iy[:,None]
        Ip,zp,_,_=sim._focus(Es)            # scan-axis line focus (reference only)
        walk=abs(np.sum(np.abs(Es)**2*(sim.xi+s*vx))/np.sum(np.abs(Es)**2))*S.M_post
        iz,ix=np.unravel_index(np.argmax(J),J.shape)
        mp=J[SUB,SUB]; mp=np.clip(np.round(255*mp/mp.max()),0,255).astype(np.uint8)
        out.append(dict(ratio=ratio(J),peak=float(J.max()/J0),zb=float(zg[iz]),xb=float(xg[ix]),zline=float(zp/S.zR),walk=float(walk*1e3),xc=float(xc*1e6),
                        map=base64.b64encode(mp.tobytes()).decode()))
    return out
res={}
for Tus in [float(a) for a in ARGS[1].split(',')]:
    T=Tus*1e-6; slm="GAEA" if Tus<500 else "PLUTO"
    c,S,sim,B=getsim(KEY,False); lam=c[3]; D=S.D_full(); tr=Trajectory(S.B_eff(D),T)
    ph,sl=holo_tilted(S,tr,B,x); fn=holo_fn(x,ph); slp=float(np.abs(sl).max()); c,S,sim,B=getsim(KEY,slp>550e3); Xo=S.M_post*sim.xi
    C=[];A=[];Vv=[]
    for tau in taus:
        t=tau*T; Ep=pupil_tilt(sim,tr,t,fn,B); I=abs(Ep)**2; Fq=abs(np.fft.fft(Ep))**2
        th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
        C.append((I*sim.xi).sum()/I.sum()); A.append(lam*(Fq*sim.u).sum()/Fq.sum()); Vv.append(vx)
    C,A,Vv=map(np.array,(C,A,Vv)); ss=np.linspace(0,S.d,1051); s0=float(ss[np.argmin([np.abs(C+q*(Vv+A)).max() for q in ss])])
    g=sim.gauss.astype(complex); mm=np.abs(g)>1e-7*np.abs(g).max()
    J0=(np.abs((np.exp(-1j*np.pi*Xo[mm][None,:]**2*(zg*S.zR)[:,None]/(lam*S.f_obj**2))*g[mm][None,:])@np.exp(-2j*np.pi*np.outer(Xo[mm],xg*S.w0)/(lam*S.f_obj)))**2*Iy[:,None]).max()
    rows=[]
    for tau in TT:
        t=tau*T; fd=tr.fdev(t); th=theta_P(S,fd); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
        xh,zh=hit(S.d,vx,B); a=np.cos(B)-np.sin(B)*vx; al=tr.alpha(t); FP=S.M_pre**2*S.va**2/(lam*al) if al>1e-9 else np.inf
        rows.append([float(tau),float(fd/1e6),float(xh/np.cos(B)*1e3),float(a),float(0 if np.isinf(FP) else 1/FP),float(0 if np.isinf(FP) else 1/(FP-zh))])
    on=fields(S,sim,tr,fn,B,lam,s0,T,Xo,J0); off=fields(S,sim,tr,lambda q:0*q,B,lam,0.0,T,Xo,J0)
    g0=-9e-3; G=np.arange(g0,9e-3+1e-9,1e-4); phg=np.interp(G,x,ph); slg=np.interp(G,x,sl); curv=np.gradient(sl,x); Pg=np.interp(G,x,curv)*lam/(2*np.pi)/np.interp(G*1e3,[r[2] for r in rows],[r[3] for r in rows])**2   # power across the beam (a^2 projection)
    ill=np.nonzero(np.abs(np.gradient(sl))>0)[0]
    # illuminated span on the panel: beam-center hits +- beam half-width along the panel (1/e^2 radius / a)
    fmin=rows[0][2]-1.0/rows[0][3]; fmax=rows[-1][2]+1.0/rows[-1][3]
    xa=[r['xc'] for r in on]; Dtrue=D*1e6+(xa[-1]-xa[0])
    res[f"{Tus:g}"]=dict(T=Tus,slm=SLM[slm],s0=s0*1e3,D=D*1e6,Dtrue=Dtrue,slope=slp/1e3,
        g0=g0*1e3,dg=0.1,ph=[round(v,3) for v in phg],sl=[round(v/1e3,4) for v in slg],Ph=[round(max(v,0),3) for v in Pg],fmin=fmin,fmax=fmax,
        rows=[[round(v,5) for v in r] for r in rows],on=on,off=off,grid=dict(n=61,x=6,z=6))
    print(f"T={Tus:g} us {slm}: s0={s0*1e3:.2f} mm Dtrue={Dtrue:.0f} um slope={slp/1e3:.0f} rad/mm max side lobe {max(o['ratio'] for o in on):.2f} "
          f"min peak {min(o['peak'] for o in on):.2f}; plain line focus {min(o['zline'] for o in off):.1f} zR",flush=True)
    json.dump(res,open(os.path.join(AHERE,f"anim_{ARGS[1].replace(',','_')}.json"),'w'))
