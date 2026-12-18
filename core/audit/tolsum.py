import json,glob
for f in sorted(glob.glob('tol912_*.json')):
    d=json.load(open(f))
    for name,R in d.items():
        print(f"== {name}: T={R['T']*1e6:.0f}us D={R['D']*1e6:.0f}um s0={R['s0']*1e3:.1f}mm nominal z={R['nominal']['z']:.2f} Imin={R['nominal']['Imin']:.2f}")
        for tag in ("reg_um","drift_mm","phase_pct","xscale_pct","T_pct","tilt_deg"):
            items=sorted(((float(k),v) for k,v in R[tag].items()))
            neg=[v for v in items if v[0]<0][::-1]; pos=[v for v in items if v[0]>0]
            def edge(lst):
                last=0
                for k,v in lst:
                    if v['z']<=2.0: last=k
                    else: return last,True
                return last,False
            ln,_=edge(neg); lp,_=edge(pos)
            print(f"  {tag:10s} window {ln:+g} / {lp:+g}   "+"  ".join(f"{k:+g}:{v['z']:.2f}/{v['Imin']:.2f}" for k,v in items))
