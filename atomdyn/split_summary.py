"""Trap-limited verdict from results/scan3*.json (written by trapsplit.py) and scan2_plain.json.
Split at an instant: a second local maximum of the 3D trap intensity >= 50% of the main peak, separated from it by a dip
>= 1% of the peak (saddle by 8-neighbour connectivity, 0.05 zR x 0.05 w0 grid). A move passes if no instant splits."""
import json, os, glob, numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); RC=0.5
def verdict(L,BC): return max([e[0] for e in L if e[1]>=BC],default=0.0)
for p in sorted(glob.glob(os.path.join(HERE,"results","scan*.json"))):
    d=json.load(open(p)); print("==",os.path.basename(p))
    for T,r in sorted(d.items(),key=lambda kv:int(kv[0])):
        cells=[]
        for BC in (0.005,0.01,0.02):
            n=sum(verdict(L,BC)>=RC for L in r['lobes']); cells.append(f"dip>={BC*100:.1f}%: {'SPLIT ('+str(n)+' of '+str(len(r['lobes']))+' samples)' if n else 'single'}")
        side=max([max([e[0] for e in L if e[1]>=0.01],default=0.0) for L in r['lobes']])
        print(f"  T={int(T):5d} us | "+" | ".join(cells)+f" | largest secondary max behind a >=1% dip: {side:.2f} of the main | hologram slope {r['slope']/1e3:.0f} rad/mm")
