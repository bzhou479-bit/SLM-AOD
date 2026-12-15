import numpy as np, sys
from mc import T50
exp={('s',200,0.92):0.44,('s',200,0.16):0.67,('s',510,0.92):0.93,('s',510,0.16):1.41,('s',510,0.28):1.27,('d',610,0.28):0.78}
kw=dict(N=300)
for zs in (1.0,0.0):
  print('=== zs_scale',zs)
  for (mode,D,U),Te in exp.items():
    Ts=np.linspace(0.2e-3,2.0e-3,37)
    t,S=T50(D*1e-6,U,Ts,diag=(mode=='d'),zs_scale=zs,**kw)
    print(mode,D,'um',U,'mK  sim T50 %s ms   exp %.2f ms'%('none' if t is None else '%.3f'%(t*1e3),Te),flush=True)
