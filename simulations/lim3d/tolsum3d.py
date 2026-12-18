"""Summarize results/tolall_*.json (and the setup ds/reg/dd windows from tol3d.json) into the 8.5 table."""
import json,glob,os
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)),'results'))
U=dict(ds=('mm',1e3),reg=('µm',1e6),dd=('mm',1e3),ddm=('mm',1e3),ps=('%',100),xs=('%',100),dT=('%',100),db=('°',57.29578))
def win(R,p):
    out=[]
    for sg in '-+':
        e=R.get(p+sg)
        if not e: out.append('?'); continue
        u,f=U[p]; ok=e['ok']*f; ff=e['first_fail']
        s=f"{'−' if sg=='-' else '+'}{ok:g}" if ok else ('<'+f"{'−' if sg=='-' else '+'}"+f"{min(abs(v[0]) for v in e['points'])*f:g}")
        if ff is None and ok: s=('≥ ' if True else '')+s
        out.append(s)
    return ' / '.join(out)+' '+U[p][0]
T=json.load(open('tol3d.json'))
res={}
for f in sorted(glob.glob('tolall_*.json')):
    d=json.load(open(f)); c=list(d)[0]; R=d[c]
    if c in ('SET_full','SET_200'):
        k={'SET_full':'full','SET_200':'m200'}[c]
        for p in ('ds','reg','dd'):
            for sg in '-+': R.setdefault(p+sg,dict(ok=T[k][p+sg]['ok'],first_fail=T[k][p+sg]['first_fail'],points=[[1e-9,0,0]]))
    res[c]=R
    print(f"{c:12s} T={R['T']*1e6:.0f}us s0={R['s0']*1e3:.1f}mm nominal {R['ratio']:.2f}/{R['peak']:.2f}")
    for p in U:
        if any(p+sg in R for sg in '-+'): print(f"   {p:4s} {win(R,p)}")
