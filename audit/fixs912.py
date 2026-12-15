import sys; args=sys.argv[1:]; sys.argv=['x']
exec(open('prac.py').read().split("out={}")[0])
for key,s in (("GH_912_2.0",11.9e-3),("AA_912_1.5",27.8e-3),("AA_912_2.0",38.4e-3),("GH_912_1.5",9.6e-3)):
    c=CFG[key]; S,sim,B=build(c); effT.B=B
    r=limit(lambda T: solve200(S,sim,B,T,s),c[6]*1.3)
    o=r.get("ok") or r["fail"]; print(key,"200 fixed s=%.1f mm: v=%.3f T=%.0f z=%.2f walk=%.2f Imin=%.2f binding %s note %s"%(s*1e3,o['Dtrue']/o['T'],o['T']*1e6,o['z'],o['walk']*1e3,o['Imin'],(r.get('fail') or {}).get('fails'),r.get('note')),flush=True)
