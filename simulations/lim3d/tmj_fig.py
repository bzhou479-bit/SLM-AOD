import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size":9,"axes.spines.top":False,"axes.spines.right":False,"savefig.bbox":"tight","axes.grid":True,"grid.color":"#e6e6e6","grid.linewidth":0.6,"lines.linewidth":1.8,"legend.frameon":False})
import os; R=os.path.join(os.path.dirname(os.path.abspath(__file__)),'results')+'/'; d=json.load(open(R+'truemj_387.json'))['387']; c=d['curves']; tau=np.array(c['tau']); T=387e-6
S=lambda u:10*u**3-15*u**4+6*u**5
fig,axs=plt.subplots(2,2,figsize=(7.4,5.4),gridspec_kw=dict(hspace=0.45,wspace=0.32)); K0,K1="#888888","#1D9E75"
ax=axs[0,0]; ax.plot(tau,c['al0'],color=K0,label="min-jerk RF (now)"); ax.plot(tau,c['al1'],color=K1,label="RF designed for min-jerk atom")
ax.set_ylabel("chirp rate α (MHz/µs)"); ax.set_title("RF chirp rate",fontsize=9); ax.legend(fontsize=7,loc="lower center")
ax=axs[0,1]; X0=np.array(c['X0']); X1=np.array(c['X1']); D0=X0[-1]-X0[0]; D1=X1[-1]-X1[0]
ax.plot(tau,X0-X0[0]-D0*S(tau),color=K0,label=f"now ({D0:.0f} µm)"); ax.plot(tau,X1-X1[0]-D1*S(tau),color=K1,label=f"designed ({D1:.0f} µm)")
ax.set_ylabel("atom position − min-jerk (µm)"); ax.set_title("deviation of the true atom trajectory",fontsize=9); ax.legend(fontsize=7)
ax=axs[1,0]; ax.plot(tau,np.array(c['v0'])/(D0*1e-6/T),color=K0); ax.plot(tau,np.array(c['v1'])/(D1*1e-6/T),color=K1); ax.axhline(1.875,color="#bbb",ls=":",lw=1)
ax.set_ylabel("atom speed / average"); ax.set_xlabel("move progress τ"); ax.set_title("true atom speed (dotted: min-jerk peak 1.875)",fontsize=9)
ax=axs[1,1]; ax.plot(tau,np.array(c['a0'])/1e4,color=K0); ax.plot(tau,np.array(c['a1'])/1e4,color=K1); ax.set_ylabel("atom acceleration (10⁴ m/s²)"); ax.set_xlabel("move progress τ"); ax.set_title("true atom acceleration",fontsize=9)
fig.suptitle("Setup, full band in 387 µs (GAEA-2.1 operating point): RF designed so the atom moves min-jerk",fontsize=9.5,y=1.0)
fig.savefig(os.path.join(os.path.dirname(os.path.abspath(__file__)),'figures','true_minjerk_387us.png'),dpi=160); print(D0,D1)
