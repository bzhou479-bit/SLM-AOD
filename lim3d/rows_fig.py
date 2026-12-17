import json,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from rows_lens import load,SY,f
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#666666',
    'xtick.color':'#666666','ytick.color':'#666666','axes.labelcolor':'#191919'})
C=[('340','GAEA 340 µs (s=23.2 mm)','#257de0'),('556','PLUTO 556 µs (s=14.5 mm)','#f47230'),('763mj','763 µs min-jerk (s=11.2 mm)','#00b894')]
fig,ax=plt.subplots(1,2,figsize=(10,3.9))
yy=np.arange(0,201,5.0)
for c,lab,col in C:
    s,Dy,M=load(c); 
    for sd,ls,lw in [(SY,'-',2),(18.85,'--',1.5)]:
        k=36*abs(s-sd)/f/1e3; ok=k*yy<=Dy.max()+1e-9
        ax[0].plot(yy[ok],np.interp(k*yy[ok],Dy,M['peak']),ls,color=col,lw=lw)
        ax[1].plot(yy,np.degrees(np.arcsin(np.minimum(k*yy/f,1))),ls,color=col,lw=lw)
    ax[0].text(203,np.interp(36*abs(s-SY)/f/1e3*200,Dy,M['peak']),lab.split(' (')[0],color='#191919',va='center',fontsize=8)
for a in ax:
    a.axvline(157,color='#999999',lw=1,ls=':'); a.axvline(170,color='#999999',lw=1,ls=':'); a.set_xlabel('row position $y_0$ (µm)'); a.set_xlim(0,240)
    a.grid(axis='y',color='#e6e6e6',lw=0.8)
ax[0].axhline(0.2,color='#191919',lw=1); ax[0].text(3,0.21,'trap-present floor 0.2',fontsize=8,color='#191919')
ax[0].text(155,0.63,'panel edge\nPLUTO | GAEA',fontsize=7,color='#666666',ha='center')
ax[0].set_ylabel('min depth during move (× ideal)'); ax[0].set_ylim(0,0.65)
ax[1].text(205,8.7,'340 & 556\nwith lens\n(overlap)',fontsize=7,color='#666666',va='center')
ax[1].axhline(10,color='#191919',lw=1); ax[1].text(3,11,'10°',fontsize=8)
ax[1].set_ylabel('trap-axis tilt asin(Dy/f_obj) (deg)'); ax[1].set_ylim(0,40)
from matplotlib.lines import Line2D
h=[Line2D([],[],color=col,lw=2,label=lab) for c,lab,col in C]+[Line2D([],[],color='#666666',lw=2,ls='-',label='no field lens'),
   Line2D([],[],color='#666666',lw=1.5,ls='--',label='Y field lens, $s_d$=18.85 mm')]
ax[1].legend(handles=h,fontsize=7.5,frameon=False,loc='upper left',bbox_to_anchor=(0.0,0.93))
fig.suptitle('Static Y line (10 µm pitch) transported by the X AOD — per-row 3D trap, 912 nm',fontsize=10)
fig.tight_layout(); fig.savefig('figures/yline_rows_912nm.png',dpi=160)
