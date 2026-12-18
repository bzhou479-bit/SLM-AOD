import sys; sys.argv=['x']
exec(open('prac.py').read().split("out={}")[0])
for key,T in (("GH_912_2.0",696e-6),("AA_912_2.0",221e-6),("GH_1060_2.0",696e-6),("AA_1060_2.0",221e-6)):
    c=CFG[key]; S,sim,B=build(c); effT.B=B
    m=met(S,sim,B,S.D_full(),T); print(key,"T=%.0f z=%.2f Imin=%.2f s=%.1f walk=%.2f Dtrue=%.0f"%(T*1e6,m['z'],m['Imin'],m['s']*1e3,m['walk']*1e3,m['Dtrue']*1e6),flush=True)
