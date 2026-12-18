"""Plain-AOD trap at mid-move vs move time (full band), production 3D model, wide x window to show the real extent."""
import sys
__file__=__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'paraxial.py')
src=open(__file__).read(); exec(src.split('MODELS = ')[0]); exec('def setup_move'+src.split('def setup_move')[1].split('def run_move')[0])
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
Ts=[4.93e-3,2e-3,1e-3,387.2e-6]
fig,ax=plt.subplots(1,4,figsize=(15,4.6),constrained_layout=True)
g=sim.gauss.astype(complex); Xo=S.M_post*sim.xi; g=g*(np.abs(Xo)<=RAP); I0=prod_map(g,Xo,0.0).max()
for a,T in zip(ax,Ts):
    off=1.875*S.f_obj*(S.D_full()/T)/(S.M_pre*S.M_post*S.va)/S.zR
    zz=np.linspace(-off-6,6,301)*S.zR; xx=np.linspace(-40,40,321)*S.w0
    field,s=setup_move(T,plain=True); Es,X,xc=field(0.5*T)
    m=np.abs(Es)>1e-7*np.abs(Es).max(); E=Es[m]; Xm=X[m]
    J=np.abs((np.exp(-1j*np.pi*Xm[None,:]**2*zz[:,None]/(lam*f**2))*E[None,:])@np.exp(-2j*np.pi*np.outer(Xm,xc+xx)/(lam*f)))**2
    J=J/np.sqrt(1+(zz/S.zR)**2)[:,None]/I0
    im=a.imshow(J,origin='lower',aspect='auto',extent=[xx[0]*1e6,xx[-1]*1e6,zz[0]*1e6,zz[-1]*1e6],cmap='magma',vmin=0,vmax=J.max())
    a.set_title(f'{T*1e3:.2f} ms  ({S.D_full()/T:.2f} m/s)\nx focus {off:.1f} z_R = {off*S.zR*1e6:.0f} µm before y focus',fontsize=10)
    a.set_xlabel('x, move direction (µm)'); a.text(0.03,0.95,f'peak {J.max():.2f}',transform=a.transAxes,color='w',va='top')
ax[0].set_ylabel('z, beam axis (µm)')
fig.suptitle('Plain AOD, mid-move, full band: the x focus walks away from the y focus as the move gets faster (each panel its own color scale)',fontsize=11)
fig.savefig('/home/claude/slm-aod/docfix/figs/plain_progression.png',dpi=130)
print('ok')
