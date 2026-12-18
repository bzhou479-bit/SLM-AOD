import json,glob
d={}
for f in glob.glob('tol912_*.json'): d.update(json.load(open(f)))
def cross(lst):  # lst: [(k,z)] from 0 outward, starting with (0,nom)
    for (k0,z0),(k1,z1) in zip(lst,lst[1:]):
        if z1>2.0:
            if z0>2.0: return 0.0,True
            return k0+(2.0-z0)/(z1-z0)*(k1-k0),True
    return lst[-1][0],False
for name in ("AA_full","AA_200","GH20_full","GH20_200"):
    R=d[name]; z0=R['nominal']['z']; row=[name,f"nom {z0:.2f}"]
    for tag in ("reg_um","drift_mm","phase_pct","xscale_pct","T_pct","tilt_deg"):
        it={float(k):v['z'] for k,v in R[tag].items()}
        neg=[(0,z0)]+sorted(((k,z) for k,z in it.items() if k<0),reverse=True); pos=[(0,z0)]+sorted((k,z) for k,z in it.items() if k>0)
        (a,fa),(b,fb)=cross(neg),cross(pos)
        f=lambda v,fl: (f"{v:+.2g}" if fl else f"beyond {v:+g}")
        row.append(f"{tag}: {f(a,fa)} / {f(b,fb)}")
    print(" | ".join(row))
print()
for name in ("GH20_200",):
    R=d[name]; print(name,R['T'],R['D'],R['s0'],R['nominal'])
    for tag in ("reg_um","drift_mm","phase_pct","xscale_pct","T_pct","tilt_deg"):
        print(" ",tag," ".join(f"{float(k):+g}:{v['z']:.2f}/{v['Imin']:.2f}" for k,v in sorted(R[tag].items(),key=lambda q:float(q[0]))))
