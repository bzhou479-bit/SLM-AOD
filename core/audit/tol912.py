"""Tolerance scan at 912 nm, current model: 20 mm aperture, T2 fixed at the nominal P* position, hologram fixed to the nominal design.
Operating point 10% slower than the practical limit. Errors: registration, drift, phase scale, x-scale, move time, SLM tilt."""
import sys,json; args=sys.argv[1:]; sys.argv=['x']
exec(open('prac.py').read().split("out={}")[0])
def ev(S,sim,B,tr,fn,s):
    lam=aodsim.LAM; zz=[];II=[]
    for tau in taus:
        t=tau*tr.T; Ep=pupil_tilt(sim,tr,t,fn,B); th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
        u0=vx/np.sqrt(1+vx**2)/lam; kz0=np.sqrt(1/lam**2-u0**2); kz=np.sqrt(np.maximum(1/lam**2-(sim.u+u0)**2,0))
        Es=np.fft.ifft(np.fft.fft(Ep)*np.exp(2j*np.pi*s*(kz-kz0+sim.u*vx)))*(np.abs((sim.xi+s*vx)*S.M_post)<=RAP)
        Ip,zp,_,_=sim._focus(Es); zz.append(zp/S.zR); II.append(Ip/sim.I_ideal)
    return dict(z=float(np.abs(zz).max()),Imin=float(min(II)))
CASES={"AA_full":("AA_912_1.5","full",314e-6,None),"AA_200":("AA_912_1.5","200",144e-6,None),
       "GH20_full":("GH_912_2.0_b20","full",694e-6,None),"GH20_200":("GH_912_2.0_b20","200",408e-6,"GH20_full")}
SC={}; out={}
for name in args:
    key,mv,Tp,sref=CASES[name]; c=CFG[key]; S,sim,B=build(c); effT.B=B; T=1.1*Tp; d0=S.d
    if mv=="full": D=S.D_full(); m0=met(S,sim,B,D,T)
    else:
        m0=solve200(S,sim,B,T,None); D=m0["Daod"]
        if sref: s_ref=json.load(open(f"tol912_{sref}.json"))[sref]["s0"]; m0=met(S,sim,B,D,T,s_ref)
    s0=m0["s"]; tr=Trajectory(S.B_eff(D),T); ph,_=holo_tilted(S,tr,B,x); fn=holo_fn(x,ph)
    nom=ev(S,sim,B,tr,fn,s0); R=dict(T=T,D=D,s0=s0,nominal=nom); print(name,"T=%.0f D=%.0f s0=%.1f nominal z=%.2f Imin=%.2f"%(T*1e6,D*1e6,s0*1e3,nom['z'],nom['Imin']),flush=True)
    def rec(tag,v,r): R.setdefault(tag,{})[v]=r; print(f"  {name} {tag} {v:+g}: z={r['z']:.2f} Imin={r['Imin']:.2f}",flush=True)
    for v in (-200,-150,-100,-50,-25,25,50,100,150,200): rec("reg_um",v,ev(S,sim,B,tr,lambda q,v=v:np.interp(q-v*1e-6,x,ph),s0))
    for v in (-4,-2,-1,-0.5,0.5,1,2,4):
        S.d=d0+v*1e-3; rec("drift_mm",v,ev(S,sim,B,tr,fn,s0)); S.d=d0
    for v in (-20,-10,-5,-2,2,5,10,20): rec("phase_pct",v,ev(S,sim,B,tr,holo_fn(x,ph*(1+v/100)),s0))
    for v in (-4,-2,-1,-0.5,0.5,1,2,4): rec("xscale_pct",v,ev(S,sim,B,tr,lambda q,v=v:np.interp(q/(1+v/100),x,ph),s0))
    for v in (-15,-8,-4,-2,2,4,8,15): rec("T_pct",v,ev(S,sim,B,Trajectory(S.B_eff(D),T*(1+v/100)),fn,s0))
    for v in (-4,-2,-1,-0.5,0.5,1,2,4): rec("tilt_deg",v,ev(S,sim,B+np.deg2rad(v),tr,fn,s0))
    out[name]=R; json.dump(out,open(f"tol912_{name}.json","w"),indent=1)
