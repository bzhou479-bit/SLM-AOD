import os
END=int(os.environ['END'])
exec(open('cache.py').read())
from scipy.optimize import least_squares
s=11.1998e-3; side=-1 if END==0 else 1
if Sidle(1)<Sidle(0): side=-side
Sc=Sidle(float(END)); K=15
taus_m=np.round(np.arange(0.01,0.401,0.01),3) if END==0 else np.round(np.arange(0.60,0.991,0.01),3)
tau_idle=float(END)
evs=[Ev(tau_idle*T,s)]+[Ev(t*T,s) for t in taus_m]
# curvature scale from base hologram
c0=np.abs(np.gradient(sl0,x)); SC=float(np.percentile(c0[c0>0],90))
print("END",END,"side",side,"Sc mm",Sc*1e3,"curv scale",SC,flush=True)
def evalp(p):
    ph=ph0+corr_phase(p*SC,Sc,side)[0]
    return [fzI(e,ph) for e in evs]
def resid(p):
    r=evalp(p); zi,Ii,_=r[0]; out=[30*zi,8*(1-Ii)]
    for z,I,_ in r[1:]: out+= [0.5*z+5*max(0,abs(z)-1.5), 1.0*(1-I)]
    return np.array(out)
p0=np.load(f"results/p_end{END}.npy") if os.environ.get("WARM") else np.zeros(K); r=evalp(p0)
print("base idle z=%.3f I=%.3f | move max|z|=%.3f minI=%.3f"%(r[0][0],r[0][1],max(abs(q[0]) for q in r[1:]),min(q[1] for q in r[1:])),flush=True)
it=[0]
def cb_res(p):
    rr=resid(p); it[0]+=1
    return rr
sol=least_squares(cb_res,p0,diff_step=1e-2,max_nfev=80,verbose=1,x_scale=0.3)
p=sol.x; r=evalp(p)
print("opt idle z=%.3f I=%.3f | move max|z|=%.3f minI=%.3f"%(r[0][0],r[0][1],max(abs(q[0]) for q in r[1:]),min(q[1] for q in r[1:])),flush=True)
for t,q in zip(taus_m,r[1:]): print(f"  tau={t:.2f} z={q[0]:+.2f} I={q[1]:.2f}")
np.save(f"results/p2_end{END}.npy",p)
