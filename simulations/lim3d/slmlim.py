"""Cheap SLM limits per row: shortest T with eta_min >= 0.2 (flyback dX + LC walk-off) and with hologram slope <= pi/p."""
from common import *
def bis(ok,Tlo,Thi,n=40):   # ok(Thi) True, ok(Tlo) False; returns smallest ok T
    for _ in range(n):
        Tm=np.sqrt(Tlo*Thi)
        if ok(Tm): Thi=Tm
        else: Tlo=Tm
    return Thi
def scan(ok,Th):
    T=Th*3; prev=None
    while T>Th/8:
        if not ok(T):
            return bis(ok,T,prev,25) if prev else float('inf')
        prev=T; T*=0.9
    return 0.0   # never fails down to Th/8
out=json.load(open('slmlim.json')) if os.path.exists('slmlim.json') else {}
for key,mode in ROWS:
    if f"{key}:{mode}" in out: continue
    c,S,sim,B=setup(key); Th=c[5] if mode=="full" else c[6]; r={}
    for nm,sp in SLMS.items():
        fe=lambda T: eta_min(S,D_for(S,B,mode,T),T,sp['dX'])>=0.2
        fn=lambda T: slope(S,B,D_for(S,B,mode,T),T)<=np.pi/sp['p']
        Te=scan(fe,Th); Tn=scan(fn,Th)
        r[nm]=dict(T_eff=Te,T_nyq=Tn)
    out[f"{key}:{mode}"]=r
    D=lambda T: D_for(S,B,mode,T)
    f_=lambda v: 'none>T/8' if v==0 else f'{v*1e6:6.0f} us'
    print(f"{key:15s} {mode:4s} | PLUTO: eff {f_(r['PLUTO']['T_eff'])}, Nyq {f_(r['PLUTO']['T_nyq'])} | GAEA: eff {f_(r['GAEA']['T_eff'])}, Nyq {f_(r['GAEA']['T_nyq'])} | old line-focus limit {Th*1e6:.0f} us; slope at old {slope(S,B,D_for(S,B,mode,Th),Th)/1e3:.0f} rad/mm",flush=True)
json.dump(out,open('slmlim.json','w'),indent=1)
