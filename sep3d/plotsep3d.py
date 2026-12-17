import json,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
D=json.load(open('sep3d.json')); d={v['design']:v for k,v in D.items() if v['slm']=='GAEA' and '20°' not in v['design']}
C={'AA':'#257de0','G&H':'#f47230'}; T2='#666666'
plt.rcParams.update({'font.size':8.5,'axes.spines.top':False,'axes.spines.right':False,'axes.grid':True,'grid.color':'#e6e6e6','grid.linewidth':0.6,'lines.linewidth':1.6})
sty=lambda n:dict(c=C[n.split()[0]],ls='-' if '1.5' in n else '--')
lab=lambda n:f"{n} ({'10' if n.startswith('AA') else '15'}°, T = {d[n]['T']*1e6:.0f} µs)"
f,ax=plt.subplots(2,2,figsize=(8.6,6.4))
a=ax[0,0]
for n,v in d.items(): a.plot(v['taus'],np.array(v['xp'])*1e6,**sty(n),label=lab(n))
a.axhline(0,c=T2,lw=.6); a.set(title='Trap lateral shift at the atoms (from the hologram)',xlabel='τ = t/T',ylabel='µm'); a.legend(frameon=False,fontsize=7,loc='upper left')
a=ax[0,1]
for n,v in d.items(): a.plot(v['tau'],v['defl'],**sty(n))
a.axhline(0,c=T2,lw=.6); a.set(title='Hologram deflection at the SLM (chief ray)',xlabel='τ',ylabel='degrees')
a=ax[1,0]
for n,v in d.items():
    a.plot(v['taus'],np.array(v['walk'])*1e3,**sty(n)); a.plot(v['taus'],np.array(v['walkcurve_Pstar'])*1e3,c=sty(n)['c'],ls=sty(n)['ls'],lw=.9)
a.axhspan(-4,4,color='#f2f2f2',lw=0,zorder=0); a.text(0.02,0.04,'thick: T2 images P (no fix)\nthin: T2 images P* (design); shaded ±4 mm pupil margin',transform=a.transAxes,fontsize=7,color=T2)
a.axhline(0,c=T2,lw=.6); a.set(title='Beam walk on the objective back aperture',xlabel='τ',ylabel='mm')
a=ax[1,1]
for n,v in d.items():
    a.plot(v['bs'],np.array(v['ms'])*1e3,**sty(n)); a.plot(v['bs'],np.array(v['ms0'])*1e3,c=sty(n)['c'],ls=sty(n)['ls'],lw=.8,alpha=.45)
a.axhline(2.25,c=T2,lw=.7,ls=':'); a.axhline(3.0,c=T2,lw=.7,ls=':'); a.text(29.5,2.0,'3w, 1.5 mm',ha='right',va='top',color=T2,fontsize=7); a.text(29.5,3.25,'3w, 2 mm',ha='right',color=T2,fontsize=7)
a.set(title='Min. incident–reflected separation at P vs SLM tilt',xlabel='SLM tilt β (°)',ylabel='mm',ylim=(0,25),xlim=(4,30))
a.text(0.02,0.97,'thick: with hologram deflection\nthin: without',transform=a.transAxes,va='top',fontsize=7,color=T2)
f.suptitle('Hologram deflection, full band at the GAEA-2.1 practical limit (3D criterion, 912 nm). Blue AA, orange G&H; solid 1.5 mm, dashed 2 mm SLM beam',x=0.01,ha='left',fontsize=9)
f.tight_layout(); f.savefig('fig_hologram_deflection_3d_912.png',dpi=150)
