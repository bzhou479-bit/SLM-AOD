"""Practical limits with the 3D criterion: trap must stay single (no 2nd maximum >= 50% behind a >= 1% dip) and exist
(peak >= 0.2 of the ideal trap, i.e. <= 5x power to restore the depth, the same budget as the efficiency rule);
plus SLM endpoint efficiency >= 0.2 and slope <= pi/p, for PLUTO (8 um, dX 10 um) and GAEA (3.74 um, dX 4 um)."""
from common import *
lim=json.load(open('slmlim.json')); R={}
for f in ('resA.json','resB.json','resC.json','resD.json'):
    for k,v in json.load(open(f)).items():
        R.setdefault(k,{"tests":[]}); R[k]["tests"]+=v["tests"]
r3=json.load(open('res3.json'))
vpl={"GH":r3['plain_GH_limit']['v'],"AA":r3['plain_AA_pred']['v']}
out={}
for key,mode in ROWS:
    nm=f"{key}:{mode}"; tests=sorted({round(d['T']*1e9):d for d in R[nm]['tests']}.values(),key=lambda d:d['T'])
    Ts=np.array([d['T'] for d in tests]); spl=np.array([d['split'] for d in tests]); pk=np.array([d['peak_min'] for d in tests])
    bad=spl|(pk<0.2)
    # trap/existence limit: smallest tested T above which nothing fails; refine the depth floor by log interpolation
    okT=[T for T,b in zip(Ts,bad) if not b and not bad[Ts>T].any()]
    T_trap=min(okT) if okT else float('inf')
    i=np.searchsorted(Ts,T_trap)
    if i>0 and not spl[i-1] and pk[i-1]<0.2:     # failing neighbour fails by depth only: interpolate peak=0.2
        T_trap=float(np.exp(np.interp(np.log(0.2),np.log([pk[i-1],pk[i]]),np.log([Ts[i-1],Ts[i]]))))
        why="trap depth < 0.2"
    else: why="trap splits" if i>0 else "not reached"
    c,S,sim,B=setup(key)
    row={}
    for sn in ("PLUTO","GAEA"):
        Te=lim[nm][sn]['T_eff']; Tn=lim[nm][sn]['T_nyq']; cand=[(T_trap,why),(Te,"SLM efficiency"),(Tn,"SLM Nyquist")]
        T,b=max(cand,key=lambda t:t[0]); D=D_for(S,B,mode,T); Dt=D+ashift(S,B,D,T) if mode=="full" else 200e-6
        pkT=float(np.exp(np.interp(np.log(T),np.log(Ts),np.log(np.maximum(pk,1e-3))))) if Ts.min()<=T<=Ts.max() else (pk[-1] if T>Ts.max() else float('nan'))
        eta=eta_min(S,D,T,SLMS[sn]['dX']); v=Dt/T; vp=2*S.zR*S.M_pre*S.M_post*S.va/(1.875*S.f_obj)*r3['plain_GH_limit']['delta_c']/2   # plain AOD, same 3D test (delta_c from the G&H calibration)
        row[sn]=dict(T=T,binding=b,Dtrue=Dt,v=v,peak=pkT,eta=eta,gain=v/vp,v_plain=vp,acc=5.77*Dt/T**2,s=float(np.interp(T,Ts,[d['s'] for d in tests])) if Ts.min()<=T<=Ts.max() else float('nan'))
    out[nm]=dict(T_trap=T_trap,why=why,**row)
    p,g=row["PLUTO"],row["GAEA"]
    print(f"{key:15s} {mode:4s} | trap/depth limit {T_trap*1e6:6.0f} us ({why}) | PLUTO {p['T']*1e6:5.0f} us {p['v']:.2f} m/s over {p['Dtrue']*1e6:.0f} um [{p['binding']}] depth {p['peak']:.2f} eta {p['eta']:.2f} gain {p['gain']:.1f}x"
          f" | GAEA {g['T']*1e6:5.0f} us {g['v']:.2f} m/s over {g['Dtrue']*1e6:.0f} um [{g['binding']}] depth {g['peak']:.2f} eta {g['eta']:.2f} gain {g['gain']:.1f}x | plain {p['v_plain']:.3f} m/s")
json.dump(dict(rows=out,plain=dict(GH=vpl["GH"],AA=vpl["AA"],GH_T=r3['plain_GH_limit']['T_ok'],AA_T=r3['plain_AA_pred']['T_pred'],delta_c=r3['plain_GH_limit']['delta_c'])),open('summary.json','w'),indent=1,default=float)
