import numpy as np, itertools, json
from mc import T50
exp={('s',200,0.92):0.44,('s',200,0.16):0.67,('s',510,0.92):0.93,('s',510,0.16):1.41,('s',510,0.28):1.27,('d',610,0.28):0.78}
res={}
for zs,Tat in itertools.product((1.3,1.6,2.0),(10e-6,30e-6)):
    out={}
    for (mode,D,U),Te in exp.items():
        t,_=T50(D*1e-6,U,np.linspace(0.2e-3,2.2e-3,41),diag=(mode=='d'),zs_scale=zs,Tat=Tat,N=250)
        out[f'{mode}{D}_{U}']=(None if t is None else round(t*1e3,3),Te)
    r=[o[0]/o[1] for o in out.values() if o[0]]
    print('zs',zs,'T',Tat*1e6,'uK', out, ' ratio mean %.2f sd %.2f'%(np.mean(r),np.std(r)),flush=True)
