import sys; sys.argv=['x']
exec(open('prac.py').read().split("out={}")[0])
c=CFG["GH_912_2.0_b20"]; T=763.1e-6
for clip in (False,True):
    S,sim,B=build(c); effT.B=B
    if clip:
        S.A=15e-3; S.clip=True; sim=Sim(S,N=4096,dx=4e-6,zspan=25,nz=201); sim.refine=True
    m=met(S,sim,B,S.D_full(),T,s=11.2e-3)
    print(f"clip={clip}: worst z={m['z']:.3f} zR  Imin={m['Imin']:.3f}  Iend={m['Iend'][0]:.3f}/{m['Iend'][1]:.3f}  Dtrue={m['Dtrue']*1e6:.1f} um  walk={m['walk']*1e3:.2f} mm",flush=True)
