import numpy as np, json, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import fitbin as F
p=[json.load(open('fitbin.json'))[k] for k in ('sigma_px','q','scale','a1','a2','a3')]
fig,ax=plt.subplots(1,2,figsize=(11,4.2))
cols={'4':'#1f77b4','6':'#ff7f0e','8':'#2ca02c','16':'#d62728','32':'#9467bd'}
g=np.linspace(0,255,256)
for k,v in F.D.items():
    ax[0].plot(v['g'],v['eta'],'.',ms=2,color=cols[k],alpha=0.5)
    ax[0].plot(g,100*F.model(p,int(k),g),'-',color=cols[k],lw=1.5,label=f'{k} px')
ax[0].set_xlabel('grey value g (grating 0 / g)'); ax[0].set_ylabel('zeroth-order efficiency (%)')
ax[0].set_title('Vendor data (dots) vs pixel-crosstalk fit (lines)\nkernel σ = %.2f px, unmodulated light %.1f %%, rms 1.3 %%'%(p[0],100*p[1]),fontsize=10)
ax[0].legend(fontsize=8,frameon=False)
dx=json.load(open('dx.json'))
from dx import eta
for nm,pp,c in (("PLUTO-2.1",8.0,'#d62728'),("GAEA-2.1",3.74,'#1f77b4')):
    L=np.linspace(2*pp,60,60); ax[1].plot(L,[eta(l,p[0]*pp,pp) for l in L],color=c,label=f'{nm} if this is its data (ΔX ≈ {dx[nm]["dX_um"]:.1f}–{ {"PLUTO-2.1":7.7,"GAEA-2.1":3.6}[nm]} µm)')
    dXa={"PLUTO-2.1":10,"GAEA-2.1":4}[nm]; ax[1].plot(L,(1-dXa/L)**2,'--',color=c,lw=1,label=f'{nm}, assumed so far (ΔX = {dXa} µm)')
ax[1].axhline(0.2,color='k',lw=0.6); ax[1].text(8,0.165,'η = 0.2 floor',fontsize=8)
ax[1].set_xlabel('blazed-grating period on the SLM (µm)'); ax[1].set_ylabel('first-order efficiency'); ax[1].set_ylim(0,1)
ax[1].set_title('Blazed efficiency implied by the fit',fontsize=10); ax[1].legend(fontsize=7,frameon=False,loc='center right')
for a in ax: a.spines[['top','right']].set_visible(False)
plt.tight_layout(); plt.savefig('vendor_binary_fit.png',dpi=150)
