import sys; sys.argv=['x']
exec(open('prac.py').read().split("out={}")[0])
c=CFG["GH_912_2.0_b20"]; S,sim,B=build(c); effT.B=B
S.A=15e-3; S.clip=True; sim=Sim(S,N=4096,dx=4e-6,zspan=25,nz=201); sim.refine=True
r=limit(lambda T: met(S,sim,B,S.D_full(),T),715e-6)
o=r['ok'];f=r.get('fail')
print(f"clipped 15 mm aperture, full band, 20 deg: limit T={o['T']*1e6:.0f} us v={o['Dtrue']/o['T']:.3f} m/s over {o['Dtrue']*1e6:.0f} um z={o['z']:.2f} Imin={o['Imin']:.2f} Iend={o['Iend']} s={o['s']*1e3:.1f} | fail {f['fails'] if f else r.get('note')} at {f['T']*1e6 if f else 0:.0f} us",flush=True)
