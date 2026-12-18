"""Plain-AOD calibration of the 3D test (G&H 4085, AA DTSX-400) and the G&H 4100 (Model 3)."""
import sys as _s; ARGS=list(_s.argv)
from split3d import *

out_fn='res3.json'; res=json.load(open(out_fn)) if os.path.exists(out_fn) else {}
def save(k,d): res.setdefault(k,[]).append(d); json.dump(res,open(out_fn,'w'),indent=1)
def P(d,lab): print(f"{lab} T={d['T']*1e6:.1f} us: {'SPLIT' if d['split'] else 'single'} (ratio {d['rmax']:.2f}), v={d['Dtrue']/d['T']:.3f} m/s over {d['Dtrue']*1e6:.0f} um, slope {d['slope']:.0f}, s {d['s']*1e3:.1f}",flush=True)
# 1) G&H plain: bracket 4.5 (split) / 5.0 ms (single); bisect 3 steps
lo,hi=4.5e-3,5.0e-3
for _ in range(3):
    m=np.sqrt(lo*hi); d=split_test("GH_912_2.0_b20","full",m,plain=True); save("plain_GH",d); P(d,"plain G&H")
    if d['split']: lo=m
    else: hi=m
c,S,sim,B=setup("GH_912_2.0_b20"); v2=2*S.zR*S.M_pre*S.M_post*S.va/(1.875*S.f_obj); T2=S.D_full()/v2
dc=2*T2/hi; print(f"G&H plain: 2 zR closed form at {T2*1e3:.2f} ms; 3D test passes from {hi*1e3:.2f} ms -> line-focus offset at the limit {dc:.2f} zR (fails at {2*T2/lo:.2f})",flush=True)
res['plain_GH_limit']=dict(T_ok=hi,T_split=lo,T2zR=T2,delta_c=dc,v=S.D_full()/hi); json.dump(res,open(out_fn,'w'),indent=1)
# 2) AA plain: predicted from delta_c; check at 0.97x and 1.03x of the predicted T
c,S,sim,B=setup("AA_912_2.0"); v2=2*S.zR*S.M_pre*S.M_post*S.va/(1.875*S.f_obj); T2=S.D_full()/v2; Tp=2*T2/dc
for f in (0.95,1.05):
    d=split_test("AA_912_2.0","full",Tp*f,plain=True); save("plain_AA",d); P(d,"plain AA")
res['plain_AA_pred']=dict(T2zR=T2,T_pred=Tp,v=S.D_full()/Tp); json.dump(res,open(out_fn,'w'),indent=1)
# 3) 4100 plain: same check
c,S,sim,B=setup("GH4100"); v2=2*S.zR*S.M_pre*S.M_post*S.va/(1.875*S.f_obj); T2=S.D_full()/v2; Tp=2*T2/dc
for f in (0.95,1.05):
    d=split_test("GH4100","full",Tp*f,plain=True); save("plain_4100",d); P(d,"plain 4100")
res['plain_4100_pred']=dict(T2zR=T2,T_pred=Tp,v=S.D_full()/Tp); json.dump(res,open(out_fn,'w'),indent=1)
# 4) 4100 with hologram: SLM limits, then scan T down from 80 us until split; bisect
D=S.D_full()
def sl_ok(T,p): return slope(S,B,D,T)<=np.pi/p
def ef_ok(T,dX): return eta_min(S,D,T,dX)>=0.2
for nm,sp in SLMS.items():
    T=200e-6; prev=None
    while T>5e-6 and sl_ok(T,sp['p']) and ef_ok(T,sp['dX']): prev=T; T*=0.95
    res.setdefault('4100_slm',{})[nm]=prev; print(f"4100 {nm}: SLM limit (eff/Nyquist) at {prev*1e6:.1f} us",flush=True)
T=80e-6; prev=None
while True:
    d=split_test("GH4100","full",T); save("holo_4100",d); P(d,"4100 hologram")
    if d['split'] or T<8e-6: break
    prev=T; T/=1.3
if d['split'] and prev:
    lo,hi=T,prev
    for _ in range(4):
        m=np.sqrt(lo*hi); d=split_test("GH4100","full",m); save("holo_4100",d); P(d,"4100 hologram")
        if d['split']: lo=m
        else: hi=m
    res['4100_trap']=dict(T_ok=hi,T_split=lo)
else: res['4100_trap']=dict(note="split at 80 us" if d['split'] else f"no split down to {T*1e6:.1f} us")
json.dump(res,open(out_fn,'w'),indent=1); print("DONE",res['4100_trap'],flush=True)
