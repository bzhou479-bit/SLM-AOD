import os as _os; ROOT=_os.environ.get('SLMAOD_ROOT', _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
exec(open(ROOT+'/core/audit/gh4100.py').read().split("# plain AOD")[0])
for T in [float(a)*1e-6 for a in os.environ['TS'].split(',')]:
    m=met(S,sim,B,Df,T); print(f"T={T*1e6:.0f} us v={m['Dtrue']/T:.2f} z={m['z']:.2f} Imin={m['Imin']:.2f} eta={m['eta']:.2f} slope={m['slope']:.0f}/mm s={m['s']*1e3:.1f} walk={m['walk']*1e3:.2f} fails={m['fails']}",flush=True)
