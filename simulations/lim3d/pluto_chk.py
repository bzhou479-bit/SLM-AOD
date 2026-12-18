import sys as _s; ARGS=list(_s.argv)
from split3d import *
lim=json.load(open('slmlim.json')); out={}
for nm in ARGS[1:]:
    key,mode=nm.split(':'); TP=max(lim[nm]['PLUTO']['T_eff'],lim[nm]['PLUTO']['T_nyq'])
    d=split_test(key,mode,TP,NS=120); out[nm]=d
    print(f"{nm} PLUTO limit {TP*1e6:.0f} us: {'SPLIT' if d['split'] else 'single'} ratio {d['rmax']:.2f} peak min {d['peak_min']:.2f} Dtrue {d['Dtrue']*1e6:.0f} s {d['s']*1e3:.1f}",flush=True)
    json.dump(out,open(f"pluto_{ARGS[1].split(':')[0]}.json",'w'),indent=1)
