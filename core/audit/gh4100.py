"""G&H AODF 4100 (TeO2 longitudinal, 4.20 mm/us, 1064 nm, 102.5 MHz, 55 MHz BW, 10 mm aperture), 80% fill (8 mm).
Full band only. Same downstream as the 912 setup: 2 mm on the SLM, 20 deg tilt, 12 mm at the objective (f=14.36 mm), 20 mm pupil, T2 imaging P*.
Same practical-limit criteria as prac.py (|z|<=2 zR, eta_min>=0.2, slope<=pi/8um)."""
import os as _os; ROOT=_os.environ.get('SLMAOD_ROOT', _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
import sys; sys.argv=['x']
exec(open(ROOT+'/core/audit/prac.py').read().split("out={}")[0])
import json, os
def build2(va,fill,dslm,lam,bdeg,BW):
    aodsim.LAM=lam; Mp=dslm/fill; th=lam*BW/(2*va*Mp)
    S=System("x",va=va,A=1,B_full=BW,M_pre=Mp,M_post=12e-3/dslm,d=6.14e-3/np.tan(th),w_slm=dslm/2)
    sim=Sim(S,N=4096,dx=4e-6,zspan=25,nz=201); sim.refine=True; return S,sim,np.deg2rad(bdeg)
cfg=dict(GH4100=(4200,8e-3,2.0e-3,1.064e-6,20,55e6), GH4085_912=(705,12e-3,2.0e-3,0.912e-6,20,30e6))
key=sys_key=__import__('os').environ.get('K','GH4100')
S,sim,B=build2(*cfg[key]); effT.B=B; Df=S.D_full()
v_pl=2*S.zR*S.M_pre*S.M_post*S.va/(1.875*S.f_obj)
print(key,f"d={S.d*1e3:.1f} mm Mpre={S.M_pre:.3f} Mpost={S.M_post:.1f} w0={S.w0*1e6:.3f} zR={S.zR*1e6:.3f} um Dfull={Df*1e6:.1f} um  v_plain(2zR, closed form)={v_pl:.3f} m/s -> T={Df/v_pl*1e6:.1f} us",flush=True)
# plain AOD, sim check at the closed-form limit
tr=Trajectory(S.B_eff(Df),Df/v_pl); r=run_tilt(sim,tr,lambda q:0*q,B,np.linspace(0,1,21))
print("plain sim at closed-form T: max|z|=%.2f zR, Imin=%.2f"%(np.abs(r[:,1]).max(),r[:,2].min()),flush=True)
res=limit(lambda T: met(S,sim,B,Df,T),float(os.environ.get('T0','20e-6')) if False else 20e-6)
o=res["ok"]; fl=res.get("fail")
print(f"corrected full: v={o['Dtrue']/o['T']:.3f} m/s over {o['Dtrue']*1e6:.0f} um T={o['T']*1e6:.2f} us z={o['z']:.2f} Imin={o['Imin']:.2f} eta={o['eta']:.2f} slope={o['slope']:.0f}/mm s={o['s']*1e3:.1f} mm walk={o['walk']*1e3:.2f} mm | binding {fl['fails'] if fl else res.get('note')}",flush=True)
json.dump(dict(d=S.d,Df=Df,zR=S.zR,v_plain=v_pl,res=res),open(f"gh4100_{key}.json","w"),indent=1,default=float)
