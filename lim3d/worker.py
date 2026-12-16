import sys as _s; ARGS=list(_s.argv)
"""Practical limits with the 3D no-split criterion. Full band: test the trap at each SLM's efficiency/Nyquist limit and bisect
the trap limit only if it splits there. 200 um moves (SLM never binds): scan T down from the old line-focus limit until split, bisect."""
from split3d import *
import time
lim=json.load(open('slmlim.json')); out_fn=ARGS[1]; rows=[r.split(":") for r in ARGS[2:]]
res=json.load(open(out_fn)) if os.path.exists(out_fn) else {}
def log(d,tag=""): print(f"  {tag}{d['key']} {d['mode']} T={d['T']*1e6:.0f} us: {'SPLIT' if d['split'] else 'single'} (max ratio {d['rmax']:.2f} at tau {d['tau_worst']:.2f}), Dtrue {d['Dtrue']*1e6:.0f} um, {d['Dtrue']/d['T']:.2f} m/s, slope {d['slope']:.0f} rad/mm{' FINE' if d['fine'] else ''}, s {d['s']*1e3:.1f} mm, peak min {d['peak_min']:.2f}",flush=True)
for key,mode in rows:
    nm=f"{key}:{mode}"; c=CFG[key]; Th=c[5] if mode=="full" else c[6]; R=res.get(nm,{"tests":[]}); t0=time.time()
    def test(T):
        for d in R["tests"]:
            if abs(d['T']-T)/T<1e-3: return d
        d=split_test(key,mode,T); R["tests"].append(d); res[nm]=R; json.dump(res,open(out_fn,'w'),indent=1); log(d); return d
    if mode=="full":
        TG=max(lim[nm]['GAEA']['T_eff'],lim[nm]['GAEA']['T_nyq']); TP=max(lim[nm]['PLUTO']['T_eff'],lim[nm]['PLUTO']['T_nyq'])
        dG=test(TG)
        if not dG['split']:
            R['trap']=dict(note=f"no split down to the GAEA SLM limit {TG*1e6:.0f} us")
        else:
            dP=test(TP); hi=TP if not dP['split'] else None
            if hi is None:
                T=TP
                while True:
                    T*=1.4; d=test(T)
                    if not d['split']: hi=T; break
            lo=TG if hi==TP else hi/1.4
            for _ in range(4):
                m=np.sqrt(lo*hi); d=test(m)
                if d['split']: lo=m
                else: hi=m
            R['trap']=dict(T_ok=hi,T_split=lo)
    else:
        T=Th; prev=None
        while True:
            d=test(T)
            if d['split'] or T<Th/12: break
            prev=T; T/=1.5
        if d['split'] and prev:
            lo,hi=T,prev
            for _ in range(4):
                m=np.sqrt(lo*hi); d=test(m)
                if d['split']: lo=m
                else: hi=m
            R['trap']=dict(T_ok=hi,T_split=lo)
        elif d['split']: R['trap']=dict(note="splits at the old line-focus limit already",T_split=T)
        else: R['trap']=dict(note=f"no split down to {T*1e6:.0f} us",T_ok=T)
    res[nm]=R; json.dump(res,open(out_fn,'w'),indent=1); print(f"DONE {nm}: {R['trap']} ({(time.time()-t0)/60:.0f} min)",flush=True)
