"""Tolerance scan at 912 nm (2026-12-12): registration, drift, phase scale, x-scale, move time, SLM tilt.
Uses prac.py from audit_2026-12-11.py. Output summarized below (worst focus |z|/zR / min depth per error value)."""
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

# ----- summary: interpolated windows (worst focus <= 2 zR) -----
# AA_full | nom 1.35 | reg_um: -1.5e+02 / beyond +200 | drift_mm: -1.5 / +2.9 | phase_pct: -11 / +11 | xscale_pct: beyond -4 / +2.3 | T_pct: -5.9 / +6.8 | tilt_deg: beyond -4 / beyond +4
# AA_200 | nom 1.73 | reg_um: -37 / +40 | drift_mm: -3.1 / +0.92 | phase_pct: -11 / +12 | xscale_pct: -1.4 / beyond +4 | T_pct: -4.6 / +7.9 | tilt_deg: beyond -4 / +3.3
# GH20_full | nom 1.69 | reg_um: -19 / +50 | drift_mm: -0.97 / +0.22 | phase_pct: -6.1 / +7.8 | xscale_pct: -0.34 / +2.1 | T_pct: -4.5 / +7.1 | tilt_deg: -3.9 / +0.34
# GH20_200 | nom 1.65 | reg_um: -53 / +50 | drift_mm: -2.2 / +1.5 | phase_pct: -12 / beyond +20 | xscale_pct: -2.8 / beyond +4 | T_pct: -7 / beyond +15 | tilt_deg: beyond -4 / +3.6
# ----- raw scan -----
# AA_full: T=345 us, D_AOD=302 um, s0=25.2 mm, nominal z=1.35, Imin=0.59
#   reg_um: -200:2.25/0.59 -150:2.00/0.59 -100:1.75/0.59 -50:1.55/0.59 -25:1.43/0.59 +25:1.25/0.59 +50:1.32/0.59 +100:1.52/0.59 +150:1.72/0.59 +200:1.92/0.59
#   drift_mm: -4:3.60/0.60 -2:2.27/0.60 -1:1.78/0.59 -0.5:1.55/0.59 +0.5:1.18/0.59 +1:1.23/0.59 +2:1.65/0.58 +4:2.40/0.58
#   phase_pct: -20:3.40/0.64 -10:1.79/0.62 -5:1.47/0.60 -2:1.38/0.60 +2:1.30/0.58 +5:1.27/0.58 +10:1.87/0.56 +20:3.97/0.54
#   xscale_pct: -4:2.00/0.57 -2:1.35/0.58 -1:1.12/0.58 -0.5:1.22/0.59 +0.5:1.47/0.59 +1:1.60/0.60 +2:1.90/0.60 +4:2.52/0.61
#   T_pct: -15:5.45/0.60 -8:2.72/0.59 -4:1.35/0.59 -2:1.35/0.59 +2:1.35/0.59 +4:1.35/0.59 +8:2.27/0.59 +15:4.04/0.58
#   tilt_deg: -4:1.55/0.60 -2:1.37/0.59 -1:1.38/0.59 -0.5:1.38/0.59 +0.5:1.33/0.59 +1:1.30/0.59 +2:1.27/0.59 +4:1.43/0.58
# AA_200: T=158 us, D_AOD=136 um, s0=24.6 mm, nominal z=1.73, Imin=0.54
#   reg_um: -200:3.35/0.52 -150:3.00/0.53 -100:2.57/0.54 -50:2.07/0.54 -25:1.93/0.55 +25:1.84/0.54 +50:2.10/0.54 +100:2.62/0.53 +150:2.97/0.53 +200:3.32/0.52
#   drift_mm: -4:2.24/0.52 -2:1.72/0.54 -1:1.52/0.54 -0.5:1.53/0.54 +0.5:1.85/0.55 +1:2.03/0.55 +2:2.25/0.55 +4:2.93/0.56
#   phase_pct: -20:3.34/0.59 -10:1.83/0.57 -5:1.70/0.55 -2:1.72/0.55 +2:1.68/0.54 +5:1.65/0.53 +10:1.68/0.52 +20:3.67/0.50
#   xscale_pct: -4:2.63/0.53 -2:2.13/0.54 -1:1.90/0.54 -0.5:1.80/0.54 +0.5:1.60/0.54 +1:1.48/0.55 +2:1.57/0.55 +4:1.88/0.55
#   T_pct: -15:5.18/0.54 -8:2.64/0.54 -4:1.90/0.54 -2:1.80/0.54 +2:1.65/0.54 +4:1.56/0.54 +8:2.01/0.54 +15:3.66/0.54
#   tilt_deg: -4:1.53/0.55 -2:1.57/0.55 -1:1.62/0.54 -0.5:1.64/0.54 +0.5:1.78/0.54 +1:1.78/0.54 +2:1.88/0.54 +4:2.07/0.54
# GH20_full: T=763 us, D_AOD=557 um, s0=11.2 mm, nominal z=1.69, Imin=0.55
#   reg_um: -200:3.05/0.56 -150:2.85/0.56 -100:2.65/0.55 -50:2.30/0.55 -25:2.10/0.55 +25:1.84/0.55 +50:2.00/0.55 +100:2.42/0.54 +150:2.81/0.54 +200:3.15/0.54
#   drift_mm: -4:6.08/0.52 -2:2.70/0.53 -1:2.02/0.54 -0.5:1.73/0.54 +0.5:2.40/0.55 +1:2.72/0.56 +2:3.35/0.56 +4:4.82/0.58
#   phase_pct: -20:4.34/0.60 -10:2.27/0.58 -5:1.92/0.56 -2:1.93/0.55 +2:1.71/0.55 +5:1.74/0.54 +10:2.20/0.53 +20:4.62/0.50
#   xscale_pct: -4:3.48/0.54 -2:2.80/0.54 -1:2.37/0.55 -0.5:2.14/0.55 +0.5:1.61/0.55 +1:1.73/0.55 +2:1.98/0.55 +4:2.59/0.56
#   T_pct: -15:5.39/0.55 -8:2.71/0.55 -4:1.91/0.55 -2:1.80/0.55 +2:1.60/0.55 +4:1.51/0.55 +8:2.13/0.55 +15:3.83/0.55
#   tilt_deg: -4:2.02/0.56 -2:1.66/0.55 -1:1.59/0.55 -0.5:1.60/0.55 +0.5:2.15/0.55 +1:2.35/0.55 +2:2.73/0.54 +4:3.27/0.54
# GH20_200: T=449 us, D_AOD=179 um, s0=11.2 mm, nominal z=1.65, Imin=0.57
#   reg_um: -200:2.99/0.56 -150:2.67/0.56 -100:2.35/0.57 -50:1.98/0.57 -25:1.78/0.57 +25:1.80/0.57 +50:2.00/0.56 +100:2.36/0.56 +150:2.68/0.56 +200:3.03/0.55
#   drift_mm: -4:2.35/0.56 -2:1.96/0.56 -1:1.80/0.57 -0.5:1.73/0.57 +0.5:1.73/0.57 +1:1.86/0.57 +2:2.12/0.57 +4:2.59/0.58
#   phase_pct: -20:2.44/0.63 -10:1.87/0.60 -5:1.74/0.58 -2:1.66/0.57 +2:1.64/0.56 +5:1.63/0.56 +10:1.62/0.55 +20:1.94/0.52
#   xscale_pct: -4:2.15/0.55 -2:1.90/0.55 -1:1.74/0.56 -0.5:1.67/0.56 +0.5:1.69/0.57 +1:1.73/0.57 +2:1.80/0.58 +4:1.93/0.59
#   T_pct: -15:2.63/0.57 -8:2.06/0.57 -4:1.83/0.57 -2:1.71/0.57 +2:1.65/0.57 +4:1.65/0.57 +8:1.65/0.57 +15:1.65/0.57
#   tilt_deg: -4:1.81/0.58 -2:1.73/0.58 -1:1.69/0.57 -0.5:1.67/0.57 +0.5:1.66/0.56 +1:1.71/0.56 +2:1.81/0.56 +4:2.04/0.55
