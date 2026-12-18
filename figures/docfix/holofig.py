"""Hologram figures (Simulation code fig3, Background sample hologram): setup test move, 912 nm, 763 us, current model."""
import sys,os; DHERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(DHERE,'..','..','simulations','lim3d'))
from split3d import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
OUT=os.path.join(DHERE,'figs')
plt.rcParams.update({'font.size':8.5,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#999999','xtick.color':'#666666',
    'ytick.color':'#666666','axes.grid':True,'grid.color':'#e6e6e6','grid.linewidth':0.6,'lines.linewidth':1.6})
BL,OR='#257de0','#f47230'
c,S,sim,B=getsim("GH_912_2.0_b20",False); tr=Trajectory(S.B_eff(S.D_full()),763e-6); ph,sl=holo_tilted(S,tr,B,x); cv=np.gradient(sl,x)
f,ax=plt.subplots(1,3,figsize=(9,2.6))
ax[0].plot(x*1e3,cv/1e6,c=BL); ax[0].set(title="curvature φ'' (rad/mm²)",xlabel='SLM surface coordinate S (mm)')
ax[1].plot(x*1e3,sl/1e3,c=BL); [ax[1].axhline(v,c='#999999',ls=':',lw=1) for v in (np.pi/8e-6/1e3,-np.pi/8e-6/1e3)]
ax[1].set(title="slope φ' (rad/mm); dotted: 8 µm Nyquist",xlabel='S (mm)')
ax[2].plot(x*1e3,ph,c=OR); ax[2].set(title='phase φ (rad, unwrapped)',xlabel='S (mm)')
for a in ax: a.set_xlim(-8,8)
f.suptitle('Tilt-corrected static hologram, setup test move (912 nm, full band in 763 µs, SLM at 20°, d = 52.5 mm)',x=0.01,ha='left',fontsize=9)
f.tight_layout(); f.savefig(f'{OUT}/fig3_hologram_912.png',dpi=150); plt.close(f)
f,ax=plt.subplots(1,3,figsize=(9,2.6),gridspec_kw=dict(width_ratios=[1.6,1,1]))
ax[0].plot(x*1e3,ph,c=OR); ax[0].set(title='unwrapped φ (rad), PLUTO-2.1 width',xlabel='S (mm)',xlim=(-7.68,7.68))
for a,(lo,hi),lab in ((ax[1],(-0.5,0.5),'center'),(ax[2],(6.5,6.7),'sweep end')):
    m=(x>=lo*1e-3)&(x<=hi*1e-3); Sp=np.arange(lo*1e-3,hi*1e-3,8e-6)
    a.step(Sp*1e3,np.mod(np.interp(Sp,x,ph),2*np.pi),where='mid',c=BL,lw=1); a.set(title=f'wrapped (8 µm px), {lab}',xlabel='S (mm)',ylim=(0,2*np.pi))
f.suptitle('Sample hologram: setup test move (912 nm, G&H 4085, 2 mm SLM beam, full band in 763 µs)',x=0.01,ha='left',fontsize=9)
f.tight_layout(); f.savefig(f'{OUT}/sample_hologram_912.png',dpi=150); plt.close(f)
print('ok',sl.max()/1e3,cv.max()/1e6)
