"""Story figures for the hub page (2026-12-18): principle, before/after trap, speed comparison.
Setup: G&H 4085, 912 nm, 2 mm SLM beam, SLM at 20 deg, full band."""
import sys,os,json; ARGS=list(sys.argv); DHERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(DHERE,'..','lim3d'))
from split3d import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch
OUT=os.path.join(DHERE,'figs')
TXT,TX2,GR='#191919','#666666','#bdbdbd'; BL,OR,AQ='#257de0','#f47230','#00b894'
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#999999','xtick.color':TX2,
    'ytick.color':TX2,'axes.labelcolor':TXT,'text.color':TXT,'axes.titlesize':9.5,'axes.titleweight':'bold','axes.titlelocation':'left'})
key="GH_912_2.0_b20"; c,S,sim,B=getsim(key,False); lam=c[3]; D=S.D_full()
which=ARGS[1] if len(ARGS)>1 else 'all'
# ---------- A: principle (test move, 763 us) ----------
if which in('all','A'):
    T=763e-6; tr=Trajectory(S.B_eff(D),T); tt=np.linspace(0,T,601); tau=tt/T
    al=np.array([tr.alpha(t) for t in tt]); P_D=lam*al/(S.M_pre**2*S.va**2)            # AOD lens power at P (1/m = D)
    th=theta_P(S,np.array([tr.fdev(t) for t in tt])); xh,zh=(lambda v:(S.d*v/(1-v*np.tan(B)),0))(np.tan(th)); Sh=xh/np.cos(B)
    ph,sl=holo_tilted(S,tr,B,x); curv=np.gradient(sl,x)                                  # hologram curvature along the panel (rad/m^2)
    Phol=curv*lam/(2*np.pi)                                                              # as lens power (D)
    marks=[0.15,0.5,0.85]; mc=['#9cc3ef','#257de0','#0f4a8a']
    f,ax=plt.subplots(1,3,figsize=(11.5,3.3),gridspec_kw=dict(width_ratios=[1,1.05,1]))
    a=ax[0]; a.plot(tau,P_D,c=OR,lw=2); a.set(xlabel='time in the move, t / T',ylabel='AOD lens power at P (diopters)',ylim=(0,7.6))
    for m,cc in zip(marks,mc): i=np.argmin(abs(tau-m)); a.plot(tau[i],P_D[i],'o',ms=8,mfc=cc,mec='white',mew=1.5)
    a.set_title('1 · The chirp is a lens ∝ speed'); a.text(0.5,7.1,'strongest at mid-move, zero at the ends',ha='center',color=TX2,fontsize=8.5)
    a=ax[1]; a.set_xlim(-8,60); a.set_ylim(-9,9); a.axis('off')
    a.plot([0,0],[-1.5,1.5],c=TXT,lw=1); a.text(0,-2.6,'pivot P\n(image of the AOD)',ha='center',va='top',fontsize=8,color=TX2)
    # SLM drawn unfolded as a screen at z = d, tilted by beta
    zz=np.linspace(-7.5,7.5,2); a.plot(S.d*1e3+zz*np.tan(B),zz,c=TXT,lw=3); a.text(S.d*1e3+8.5*np.tan(B)+1,8.2,'SLM (static hologram)',fontsize=8,color=TX2)
    for m,cc in zip(marks,mc):
        i=np.argmin(abs(tau-m)); X=xh[i]*1e3; Z=S.d*1e3+X*np.tan(B)
        a.plot([0,Z],[0,X],c=cc,lw=2); a.plot(Z,X,'o',ms=8,mfc=cc,mec='white',mew=1.5)
        a.text(Z+2.5,X,f't/T = {m:.2f}',va='center',fontsize=8,color=TXT)
    a.annotate('',xy=(S.d*1e3-3,0),xytext=(3,0),arrowprops=dict(arrowstyle='<->',color=GR,lw=1)); a.text(S.d*1e3/2,0.6,f'drift d = {S.d*1e3:.1f} mm',ha='center',fontsize=8,color=TX2)
    a.set_title('2 · Position on the SLM = time')
    a=ax[2]; o=np.argsort(Sh); a.plot(x*1e3,np.abs(Phol),c=BL,lw=2); a.set(xlabel='position on the SLM (mm)',ylabel='hologram lens power (diopters)',xlim=(-8,8),ylim=(0,7.6))
    for m,cc in zip(marks,mc):
        i=np.argmin(abs(tau-m)); j=np.argmin(abs(x-Sh[i])); a.plot(x[j]*1e3,abs(Phol[j]),'o',ms=8,mfc=cc,mec='white',mew=1.5)
    a.set_title('3 · One fixed pattern cancels it'); a.text(0,7.1,'opposite lens, column by column',ha='center',color=TX2,fontsize=8.5)
    f.text(0.01,0.005,'Setup test move: G&H AODF 4085, 912 nm, full 30 MHz band in 763 µs, 2 mm beam on the SLM at 20°.\nThe hologram lens has the opposite sign; it is a little stronger than the AOD lens because it also corrects the drift d and the SLM tilt.',fontsize=7.5,color=TX2)
    f.tight_layout(rect=(0,0.08,1,1)); f.savefig(f'{OUT}/story_principle.png',dpi=160); plt.close(f); print('A done')
# ---------- B: before / after (GAEA-2.1 operating point, 387 us) ----------
if which in('all','B'):
    T=387.2e-6; tr=Trajectory(S.B_eff(D),T); ph,sl=holo_tilted(S,tr,B,x); fine=np.abs(sl).max()>550e3
    c,S2,sim2,B2=getsim(key,fine); Xo=S2.M_post*sim2.xi
    def tmap(fn,s,t,zz):
        Ep=pupil_tilt(sim2,tr,t,fn,B2); th=theta_P(S2,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
        u0=vx/np.sqrt(1+vx**2)/lam; kz0=np.sqrt(1/lam**2-u0**2); kz=np.sqrt(np.maximum(1/lam**2-(sim2.u+u0)**2,0))
        Es=np.fft.ifft(np.fft.fft(Ep)*np.exp(2j*np.pi*s*(kz-kz0+sim2.u*vx)))*(np.abs((sim2.xi+s*vx)*S2.M_post)<=RAP)
        n0=(sim2.NP-sim2.N)//2; F=np.zeros(sim2.NP,complex); F[n0:n0+sim2.N]=Es; P=np.abs(np.fft.fftshift(np.fft.fft(np.fft.ifftshift(F))))**2; xc=(P*sim2.xa).sum()/P.sum()
        mm=np.abs(Es)>1e-7*np.abs(Es).max(); E=Es[mm]; Xp=(Xo+S2.M_post*s*vx)[mm]
        return np.abs((np.exp(-1j*np.pi*Xp[None,:]**2*(zz*S2.zR)[:,None]/(lam*S2.f_obj**2))*E[None,:])@np.exp(-2j*np.pi*np.outer(Xp,xc+xg*S2.w0)/(lam*S2.f_obj)))**2/np.sqrt(1+zz**2)[:,None]
    g=sim2.gauss.astype(complex); m=np.abs(g)>1e-7*np.abs(g).max(); zn=np.linspace(-5,5,201); zw=np.linspace(-50,50,501)
    J0=np.abs((np.exp(-1j*np.pi*Xo[m][None,:]**2*(zn*S2.zR)[:,None]/(lam*S2.f_obj**2))*g[m][None,:])@np.exp(-2j*np.pi*np.outer(Xo[m],xg*S2.w0)/(lam*S2.f_obj)))**2/np.sqrt(1+zn**2)[:,None]
    I0=J0.max()
    Jp=tmap(lambda q:0*q,0.0,0.5*T,zw); Jh=tmap(holo_fn(x,ph),22.8e-3,0.5*T,zn); Jw=tmap(holo_fn(x,ph),22.8e-3,0.12*T,zn)
    f,ax=plt.subplots(1,4,figsize=(11.5,3.4),gridspec_kw=dict(width_ratios=[1,1.25,1,1]))
    panels=[(J0,zn,'Ideal static trap','reference'),(Jp,zw,'Plain AOD, mid-move','trap split along z; peak %.2f'),(Jh,zn,'With the hologram, mid-move','single; peak %.2f'),(Jw,zn,'With the hologram, worst instant','single; peak %.2f')]
    for a,(J,zz,ti,sub) in zip(ax,panels):
        sc=1.0 if J.max()/I0>0.2 else 1/(J.max()/I0)
        im_=a.pcolormesh(xg,zz,J/I0*sc,shading='auto',cmap='magma',vmin=0,vmax=1); a.set_title(ti)
        if sc==1.0: im=im_
        else: a.text(0.03,0.12,'color scale ×%.0f'%sc,transform=a.transAxes,color='white',fontsize=8)
        a.set(xlabel='x, move direction (w₀)'); a.text(0.03,0.97,(sub%(J.max()/I0)) if '%' in sub else sub,transform=a.transAxes,va='top',color='white',fontsize=8.5)
        a.spines[:].set_visible(False)
    ax[0].set_ylabel('z, beam axis (z_R)')
    ax[1].text(0.03,0.04,'note: z range ±50 z_R',transform=ax[1].transAxes,color='white',fontsize=7.5)
    cb=f.colorbar(im,ax=ax,fraction=0.015,pad=0.01); cb.set_label('intensity / ideal peak')
    f.text(0.01,-0.06,'Setup at the GAEA-2.1 operating point: full band (937 µm true distance) in 387 µs, 3D trap = scan-axis x–z intensity × static y factor, same laser power in all panels.',fontsize=7.5,color=TX2)
    f.savefig(f'{OUT}/story_before_after.png',dpi=160,bbox_inches='tight'); plt.close(f); print('B done',Jp.max()/I0,Jh.max()/I0,Jw.max()/I0,'xfocus',zw[np.argmax((Jp*np.sqrt(1+zw**2)[:,None]).max(1))])
# ---------- C: speed ----------
if which in('all','C'):
    rows=[("Plain AOD (any distance ≤ 557 µm)",0.113,"4.9 ms for the 557 µm band",GR),
          ("SLM, PLUTO-2.1",1.42,"542 µs for 772 µm",BL),("SLM, PLUTO-2.1, RF shaped for the atom",1.55,"505 µs for 781 µm",BL),
          ("SLM, GAEA-2.1",2.84,"352 µs for 998 µm",BL),("SLM, GAEA-2.1, RF shaped for the atom",3.30,"309 µs for 1022 µm",BL)]
    rows2=[("Plain AOD",0.113,"1.8 ms",GR),("SLM, either panel",1.85,"108 µs",BL)]
    f,ax=plt.subplots(1,2,figsize=(11.5,2.9),gridspec_kw=dict(width_ratios=[1.6,1]))
    for a,R,ti in ((ax[0],rows,'Full-band move (whole RF band; the SLM moves the atom farther)'),(ax[1],rows2,'True 200 µm move')):
        y=np.arange(len(R))[::-1]
        for yi,(lab,v,note,cc) in zip(y,R):
            a.barh(yi,v,height=0.62,color=cc); a.text(v+0.05,yi,f'{v:.2f} m/s · {note}',va='center',fontsize=8.5,color=TXT)
        a.set_yticks(y); a.set_yticklabels([r[0] for r in R]); a.set_xlim(0,4.6); a.set_xlabel('average atom speed (m/s)')
        a.tick_params(axis='y',length=0); a.spines['left'].set_visible(False); a.set_title(ti); a.grid(axis='x',color='#eeeeee'); a.set_axisbelow(True)
    f.text(0.01,0.005,'Speed limits on the 3D trap criterion (trap single and ≥ 0.2 of ideal at every instant), SLM endpoint efficiency ≥ 0.2, pixel Nyquist. Setup: G&H 4085, 912 nm, 2 mm SLM beam, 20°. GAEA-2.1 at the 4 µm design flyback width.',fontsize=7.5,color=TX2)
    f.tight_layout(rect=(0,0.05,1,1)); f.savefig(f'{OUT}/story_speed.png',dpi=160); plt.close(f); print('C done')
