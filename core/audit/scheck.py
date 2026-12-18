import sys; sys.argv=['x']
exec(open('prac.py').read().split("out={}")[0])
for key,s,Ts in (("AA_912_1.5",27.8e-3,(144e-6,160e-6,190e-6)),("AA_912_2.0",38.4e-3,(167e-6,190e-6))):
    c=CFG[key]; S,sim,B=build(c); effT.B=B
    for T in Ts:
        m=solve200(S,sim,B,T,s); m0=solve200(S,sim,B,T,None)
        print(key,"T=%.0f fixed s=%.1f: z=%.2f walk=%.2f Imin=%.2f | own s=%.1f z=%.2f walk=%.2f"%(T*1e6,s*1e3,m['z'],m['walk']*1e3,m['Imin'],m0['s']*1e3,m0['z'],m0['walk']*1e3),flush=True)
c=CFG["GH_912_2.0"]; S,sim,B=build(c); effT.B=B
for T in (715e-6,1000e-6,1500e-6):
    m=met(S,sim,B,S.D_full(),T); print("GH2 full T=%.0f s_opt=%.1f walk=%.2f z=%.2f"%(T*1e6,m['s']*1e3,m['walk']*1e3,m['z']),flush=True)
