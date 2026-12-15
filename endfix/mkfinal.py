exec(open('cache.py').read())
c0=np.abs(np.gradient(sl0,x)); SC=float(np.percentile(c0[c0>0],90))
sL=-1 if Sidle(1)>Sidle(0) else 1
ph1=ph0+corr_phase(np.load("results/p_end0.npy")*SC,Sidle(0.),sL)[0]+corr_phase(np.array([0.0196*SC,0.]),Sidle(0.),sL,sig=1e-3,step=2e-3)[0]
ph1+=corr_phase(np.load("results/p2_end1.npy")*SC,Sidle(1.),-sL)[0]
np.save("results/ph_final.npy",ph1)
s=11.1998e-3
for t in (0.,1.):
    e=Ev(t*T,s); print(t, e.zI(ph1)[:2])
