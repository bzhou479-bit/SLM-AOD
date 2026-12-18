"""Figures for the Simulation code page, 912 nm setup test move (G&H 4085, 2 mm SLM beam, 20 deg, full band, 763 us), current model."""
import sys,os,json; ARGS=list(sys.argv); DHERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(DHERE,'..','..','simulations','lim3d'))
from split3d import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
OUT=os.path.join(DHERE,'figs'); os.makedirs(OUT,exist_ok=True)
plt.rcParams.update({'font.size':8.5,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#999999','xtick.color':'#666666',
    'ytick.color':'#666666','axes.grid':True,'grid.color':'#e6e6e6','grid.linewidth':0.6,'lines.linewidth':1.6})
BL,OR,AQ='#257de0','#f47230','#00b894'
key="GH_912_2.0_b20"; T=763e-6; c,S,sim,B=getsim(key,False); lam=c[3]; D=S.D_full(); tr=Trajectory(S.B_eff(D),T)
tt=np.linspace(0,T,801); tau=tt/T
# fig1 min-jerk
al=np.array([tr.alpha(t) for t in tt]); FP=S.M_pre**2*S.va**2/(lam*np.maximum(al,1e-30))
f,ax=plt.subplots(1,3,figsize=(9,2.6))
ax[0].plot(tau,tr.fdev(tt)/1e6,c=BL); ax[0].set(title='RF detuning f − f_c (MHz)',xlabel='τ')
ax[1].plot(tau,al/1e12,c=BL); ax[1].set(title='chirp rate α (MHz/µs)',xlabel='τ')
ax[2].plot(tau,1/FP,c=OR); ax[2].set(title='AOD lens power at P, 1/F_P (D)',xlabel='τ')
f.suptitle(f'Min-jerk sweep, setup test move: 912 nm, G&H 4085, full 30 MHz band in 763 µs (peak α {al.max()/1e12:.3f} MHz/µs, F_P,min {FP.min()*1e3:.0f} mm)',x=0.01,ha='left',fontsize=9)
f.tight_layout(); f.savefig(f'{OUT}/fig1_minjerk_912.png',dpi=150); plt.close(f)
# fig2 AOD phase across the crystal at three instants
X=np.linspace(-6e-3,6e-3,401); f,a=plt.subplots(figsize=(5,2.8))
for tq,col in ((0.21,BL),(0.5,OR),(0.79,AQ)):
    t=tq*T; fd=tr.fdev(t); ph=-(tr.Phi(t-X/S.va)-tr.Phi(t))-2*np.pi*fd*X/S.va
    a.plot(X*1e3,(ph-ph[200])/(2*np.pi),c=col,label=f'τ = {tq}')
a.set(xlabel='X in the crystal (mm, beam center = 0)',ylabel='phase (waves)',title='Exact AOD phase, commanded tilt removed')
a.legend(frameon=False); f.tight_layout(); f.savefig(f'{OUT}/fig2_aodphase_912.png',dpi=150); plt.close(f)
# fig3 hologram
ph,sl=holo_tilted(S,tr,B,x); cv=np.gradient(sl,x)
f,ax=plt.subplots(1,3,figsize=(9,2.6))
ax[0].plot(x*1e3,cv/1e6,c=BL); ax[0].set(title="curvature φ'' (rad/mm²)",xlabel='SLM surface coordinate S (mm)')
ax[1].plot(x*1e3,sl/1e3,c=BL); ax[1].axhline(np.pi/8e-6/1e3,c='#999999',ls=':',lw=1); ax[1].axhline(-np.pi/8e-6/1e3,c='#999999',ls=':',lw=1)
ax[1].set(title="slope φ' (rad/mm); dotted: 8 µm Nyquist",xlabel='S (mm)')
ax[2].plot(x*1e3,np.mod(ph,2*np.pi),c=OR,lw=0.5); ax[2].set(title='wrapped phase φ mod 2π',xlabel='S (mm)',xlim=(-8,8))
for a in ax[:2]: a.set_xlim(-8,8)
f.suptitle('Tilt-corrected static hologram for the same move (holo_tilted, SLM at 20°, d = 52.5 mm)',x=0.01,ha='left',fontsize=9)
f.tight_layout(); f.savefig(f'{OUT}/fig3_hologram_912.png',dpi=150); plt.close(f)
# fig4 tilted geometry
th=theta_P(S,tr.fdev(tt)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2); xh,zh=hit(S.d,vx,B); aa=np.cos(B)-np.sin(B)*vx
f,ax=plt.subplots(1,3,figsize=(9,2.6))
ax[0].plot(th*1e3,xh/np.cos(B)*1e3,c=BL); ax[0].set(title='hit point along the surface S_h (mm)',xlabel='scan angle at P (mrad)')
ax[1].plot(th*1e3,zh*1e3,c=BL); ax[1].set(title='local drift z_h (mm)',xlabel='scan angle at P (mrad)')
ax[2].plot(th*1e3,aa,c=BL); ax[2].set(title='footprint factor a = cosβ − sinβ tanθ',xlabel='scan angle at P (mrad)')
f.suptitle('Tilted-SLM geometry from hit(): β = 20°, d = 52.5 mm, ±116 mrad full-band scan at P (912 nm)',x=0.01,ha='left',fontsize=9)
f.tight_layout(); f.savefig(f'{OUT}/fig4_tiltgeom_912.png',dpi=150); plt.close(f)
# fig5 3D trap with / without hologram
def trace(fn,s,NS=81,keep=(0.12,0.5)):
    Xo=S.M_post*sim.xi; g=sim.gauss.astype(complex); m=np.abs(g)>1e-7*np.abs(g).max()
    J0=(np.abs((np.exp(-1j*np.pi*Xo[m][None,:]**2*(zg*S.zR)[:,None]/(lam*S.f_obj**2))*g[m][None,:])@np.exp(-2j*np.pi*np.outer(Xo[m],xg*S.w0)/(lam*S.f_obj)))**2*Iy[:,None]).max()
    rs=[];pk=[];maps={}
    ts=np.linspace(0,T,NS)
    for t in ts:
        Ep=pupil_tilt(sim,tr,t,fn,B); th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
        u0=vx/np.sqrt(1+vx**2)/lam; kz0=np.sqrt(1/lam**2-u0**2); kz=np.sqrt(np.maximum(1/lam**2-(sim.u+u0)**2,0))
        Es=np.fft.ifft(np.fft.fft(Ep)*np.exp(2j*np.pi*s*(kz-kz0+sim.u*vx)))*(np.abs((sim.xi+s*vx)*S.M_post)<=RAP)
        n0=(sim.NP-sim.N)//2; F=np.zeros(sim.NP,complex); F[n0:n0+sim.N]=Es; P=np.abs(np.fft.fftshift(np.fft.fft(np.fft.ifftshift(F))))**2; xc=(P*sim.xa).sum()/P.sum()
        mm=np.abs(Es)>1e-7*np.abs(Es).max(); E=Es[mm]; Xp=(Xo+S.M_post*s*vx)[mm]
        zz=np.linspace(-25,25,201) if s==0 else zg
        J=np.abs((np.exp(-1j*np.pi*Xp[None,:]**2*(zz*S.zR)[:,None]/(lam*S.f_obj**2))*E[None,:])@np.exp(-2j*np.pi*np.outer(Xp,xc+xg*S.w0)/(lam*S.f_obj)))**2/np.sqrt(1+zz**2)[:,None]
        rs.append(ratio(J)); pk.append(J.max()/J0)
        for k in keep:
            if abs(t/T-k)<0.5/(NS-1): maps[k]=(zz,J/J0)
    return ts/T,np.array(rs),np.array(pk),maps
th_,r1,p1,m1=trace(holo_fn(x,ph),11.2e-3); _,r0,p0,m0=trace(lambda q:0*q,0.0)
f=plt.figure(figsize=(9.5,5.2)); gs=f.add_gridspec(2,3)
a=f.add_subplot(gs[0,0]); a.plot(th_,r1,c=BL,label='hologram, T2 at P* (s = 11.2 mm)'); a.plot(th_,r0,c=OR,label='plain AOD')
a.axhline(0.5,c='#191919',lw=1); a.set(title='largest secondary maximum / main',xlabel='τ',ylim=(0,1.05)); a.legend(frameon=False,fontsize=7)
a=f.add_subplot(gs[1,0]); a.plot(th_,p1,c=BL); a.plot(th_,p0,c=OR); a.axhline(0.2,c='#191919',lw=1); a.set(title='3D trap peak (× ideal)',xlabel='τ')
for j,(lab,mp) in enumerate((('hologram',m1),('plain AOD',m0))):
    for i,k in enumerate((0.12,0.5)):
        a=f.add_subplot(gs[i,1+j]); zz,J=mp[k]; a.pcolormesh(xg,zz,J,shading='auto',cmap='magma'); a.grid(False)
        a.set(title=f'{lab}, τ = {k}: x–z (y = 0)',xlabel='x (w₀)',ylabel='z (z_R)')
f.suptitle(f'3D trap over the setup test move (912 nm, 763 µs, full band). Hologram: single throughout, side lobe ≤ {r1.max():.2f}, peak ≥ {p1.min():.2f}. Plain AOD: splits along z (side lobe up to {r0.max():.2f})',x=0.01,ha='left',fontsize=8.5)
f.tight_layout(); f.savefig(f'{OUT}/fig5_trap3d_912.png',dpi=150); plt.close(f)
json.dump(dict(r_holo=float(r1.max()),p_holo=float(p1.min()),r_plain=float(r0.max()),p_plain=float(p0.min()),FPmin=float(FP.min()),almax=float(al.max())),open(f'{OUT}/fig_numbers.json','w'))
print('done',r1.max(),p1.min(),r0.max(),p0.min(),FP.min(),al.max())
