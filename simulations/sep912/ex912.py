import os as _os; ROOT=_os.environ.get('SLMAOD_ROOT', _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
import sys,numpy as np
sys.path.insert(0,ROOT+'/core/tilt2'); import aodsim
for lam in (1.06e-6,0.912e-6):
    aodsim.LAM=lam
    from aodsim import System,Trajectory,Sim,make_hologram,holo_fn
    import tiltsim
    th=lam*30e6/(2*650*0.25); S=System("AA",va=650,A=7.5e-3,B_full=30e6,M_pre=0.25,M_post=8,d=6.14e-3/np.tan(th))
    T=150e-6; D=200e-6; tr=Trajectory(S.B_eff(D),T); x=np.arange(-9e-3,9e-3,2e-6)
    sim=Sim(S,zspan=25,nz=201); sim.refine=True; taus=np.array([0,0.5,1.0])
    al=tr.alpha(T/2); FP=S.M_pre**2*S.va**2/(lam*al)
    r0=sim.run(tr,lambda q:0*q,"P",taus); 
    pA=make_hologram(S,tr,x,"A")[0]; rA=sim.run(tr,holo_fn(x,pA),"P",taus)
    pP=make_hologram(S,tr,x,"Aprop")[0]; rP=sim.run(tr,holo_fn(x,pP),"P",np.linspace(0,1,41))
    ph,sl=tiltsim.holo_tilted(S,tr,np.deg2rad(10),x); rt=tiltsim.run_tilt(sim,tr,holo_fn(x,ph),np.deg2rad(10),np.array([0.,1.]))
    print(f"lam {lam*1e9:.0f}: d={S.d*1e3:.1f} Beff={S.B_eff(D)/1e6:.2f}MHz alpha={al/1e12:.3f}MHz/us FP={FP*1e3:.1f}mm cap={1-S.d/FP:.3f} zR={S.zR*1e6:.3f} w0={S.w0*1e6:.3f}"
          f" | uncorr mid {r0[1,1]:.2f} | A mid {rA[1,1]:.2f} | Aprop mid {rP[20,1]:.2f} minI {rP[:,2].min():.3f} | tilt endshift {rt[0,3]*1e6:.1f}/{rt[1,3]*1e6:.1f} um, true D {(D+rt[1,3]-rt[0,3])*1e6:.0f}",flush=True)
