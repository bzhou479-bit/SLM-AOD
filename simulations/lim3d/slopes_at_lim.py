import json
from common import *
s=json.load(open('summary.json'))['rows']
out={}
for k,v in s.items():
    key,mode=k.split(':')
    S,_sim,B=build(CFG[key])
    for sl in ('PLUTO','GAEA'):
        T=v[sl]['T']; D=D_for(S,B,mode,T)
        out[f'{k}:{sl}']=dict(T=T*1e6,D=D*1e6,Dtrue=v[sl]['Dtrue']*1e6,shift=(v[sl]['Dtrue']-D)/2*1e6,slope=slope(S,B,D,T)/1e3)
        print(k,sl,{a:round(b,1) for a,b in out[f'{k}:{sl}'].items()},flush=True)
json.dump(out,open('slopes_at_lim.json','w'),indent=1)
