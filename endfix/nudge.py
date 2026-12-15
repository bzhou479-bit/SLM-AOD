exec(open('cache.py').read())
s=11.1998e-3; END=0; side=-1 if Sidle(1)>Sidle(0) else 1
c0=np.abs(np.gradient(sl0,x)); SC=float(np.percentile(c0[c0>0],90)); Sc=Sidle(0.)
taus_m=np.round(np.arange(0.01,0.401,0.01),3)
evs=[Ev(0.,s)]+[Ev(t*T,s) for t in taus_m]
phA=ph0+corr_phase(np.load("results/p_end0.npy")*SC,Sc,side)[0]
for sig in (0.6e-3,1.0e-3):
  for a in (-0.1,-0.05,0.05,0.1):
    ph=phA+corr_phase(np.array([a*SC,0.]),Sc,side,sig=sig,step=2*sig)[0] if a else phA
    r=[fzI(e,ph) for e in evs]
    print(f"sig={sig*1e3:.1f}mm a={a:+.2f}: idle z={r[0][0]:+.3f} I={r[0][1]:.3f} | move max|z|={max(abs(q[0]) for q in r[1:]):.2f} minI={min(q[1] for q in r[1:]):.3f}",flush=True)
