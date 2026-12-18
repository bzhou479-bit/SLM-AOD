"""Remaining checks on the current model (2026-12-17):
 fig  : SLM page 8.2/8.3 figure, AA 1.5 mm, 200 um AOD sweep in 200 us: true trap position vs time and the 3D trap bottom (x, z)
 flat : a flat-SLM hologram (computed for beta = 0) displayed on the tilted setup SLM, at the setup operating points
 coma : AOD phase cut to tilt + lens (no cubic and higher), setup full band 387 us and true 200 um 119 us
 zero : 8.6 'zero-slope point at the start' efficiency check, AA 1.5 mm true 200 um at its limit (42 us), Efron footprint average
 lens : 8.7 AOD-lens angle table at the current limits"""
import sys,os,json; ARGS=list(sys.argv); DHERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(DHERE,'..','..','simulations','lim3d'))
from split3d import *
from bg_example import evaluate, holo_variant
OUTJ=os.path.join(DHERE,'misc3d.json'); res=json.load(open(OUTJ)) if os.path.exists(OUTJ) else {}
def save(): json.dump(res,open(OUTJ,'w'),indent=1)
class QuadTraj:
    """trajectory whose AOD phase at instant t0 keeps only tilt + lens (Phi expanded to 2nd order about t0)"""
    def __init__(s,tr,t0): s.tr=tr; s.t0=t0; s.T=tr.T
    def fdev(s,t): return s.tr.fdev(t)
    def alpha(s,t): return s.tr.alpha(t)
    def Phi(s,u):
        t0=s.t0; return s.tr.Phi(t0)+2*np.pi*s.tr.fdev(t0)*(u-t0)+np.pi*s.tr.alpha(t0)*(u-t0)**2
if 'coma' in ARGS or 'flat' in ARGS:
    import tiltsim
    _pt=pupil_tilt
    for job in [a for a in ARGS if a in('coma','flat')]:
        for case,(mode,T) in {'full387':('full',1.1*352e-6),'m200_119':('200',1.1*108e-6),'full763':('full',763e-6)}.items():
            key="GH_912_2.0_b20"; c,S,sim,B=getsim(key,False); D=D_for(S,B,mode,T); tr=Trajectory(S.B_eff(D),T)
            if job=='flat':
                ph,_=holo_tilted(S,tr,0.0,x); fn=holo_fn(x,ph); r=evaluate(key,T,D,fn)
            else:
                ph,sl=holo_tilted(S,tr,B,x); fn=holo_fn(x,ph)
                import split3d as M
                M_pt=M.pupil_tilt
                def pq(sim_,tr_,t,fn_,B_,**k): return M_pt(sim_,QuadTraj(tr_,t),t,fn_,B_,**k)
                import bg_example as BG; BG.pupil_tilt=pq
                r=evaluate(key,T,D,fn); BG.pupil_tilt=M_pt
            res[f'{job}_{case}']={k:v for k,v in r.items() if k not in('ratio','peak','zb')}; save()
            print(job,case,round(r['rmax'],3),round(r['peak_min'],3),round(r['s']*1e3,1),flush=True)
if 'fig' in ARGS:
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    key="AA_912_1.5"; c,S,sim,B=getsim(key,False); T=200e-6; D=200e-6; tr=Trajectory(S.B_eff(D),T); lam=c[3]
    ph,_=holo_tilted(S,tr,B,x); r=evaluate(key,T,D,holo_fn(x,ph),NS=101)
    tau=np.linspace(0,1,101); xa=(S_mj(tau)-0.5)*D
    # true position: AOD position + simulated centroid shift; recompute centroid track
    xs=[]; s=r['s']
    for t in tau*T:
        Ep=pupil_tilt(sim,tr,t,holo_fn(x,ph),B); th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
        u0=vx/np.sqrt(1+vx**2)/lam; kz0=np.sqrt(1/lam**2-u0**2); kz=np.sqrt(np.maximum(1/lam**2-(sim.u+u0)**2,0))
        Es=np.fft.ifft(np.fft.fft(Ep)*np.exp(2j*np.pi*s*(kz-kz0+sim.u*vx)))*(np.abs((sim.xi+s*vx)*S.M_post)<=RAP)
        n0=(sim.NP-sim.N)//2; F=np.zeros(sim.NP,complex); F[n0:n0+sim.N]=Es; P=np.abs(np.fft.fftshift(np.fft.fft(np.fft.ifftshift(F))))**2; xs.append((P*sim.xa).sum()/P.sum())
    xt=xa+np.array(xs); al=np.array([tr.alpha(t) for t in tau*T]); FP=S.M_pre**2*S.va**2/(lam*np.maximum(al,1e-30)); zplain=-S.f_obj**2/(S.M_post**2*FP)
    plt.rcParams.update({'font.size':8.5,'axes.spines.top':False,'axes.spines.right':False,'axes.grid':True,'grid.color':'#e6e6e6'})
    f,ax=plt.subplots(1,2,figsize=(9.4,3.0),gridspec_kw=dict(width_ratios=[1,1.6]))
    ax[0].plot(tau*T*1e6,(xa+D/2)*1e6,c='#666666',label='plain AOD'); ax[0].plot(tau*T*1e6,(xt-xt[0])*1e6,c='#257de0',label='with the hologram')
    ax[0].set(xlabel='t (µs)',ylabel='trap position x (µm)',title='Lateral trap position'); ax[0].legend(frameon=False)
    ax[1].plot((xa+D/2)*1e6,zplain*1e6,c='#666666',ls='--',label='plain AOD: x line focus (its 3D trap splits)')
    ax[1].plot((xt-xt[0])*1e6,np.array(r['zb'])*S.zR*1e6,c='#257de0',label='with the hologram: 3D trap bottom')
    ax[1].axhspan(-S.zR*1e6,S.zR*1e6,color='#e8f3e8',lw=0,zorder=0)
    ax[1].set(xlabel='x (µm)',ylabel='z (µm)',title='Trap path in the x–z plane (shaded: ±z_R)'); ax[1].legend(frameon=False,fontsize=7.5,loc='lower center')
    f.suptitle(f'AA DTSX-400, 1.5 mm SLM beam, SLM at 10°, 912 nm: 200 µm AOD sweep in 200 µs → {(xt[-1]-xt[0])*1e6:.0f} µm true distance (3D trap: side lobe ≤ {r["rmax"]:.2f}, peak ≥ {r["peak_min"]:.2f})',x=0.01,ha='left',fontsize=8.5)
    f.tight_layout(); f.savefig(os.path.join(DHERE,'figs','shift_AA200_912.png'),dpi=150)
    res['fig_AA200']=dict(Dtrue=float(xt[-1]-xt[0]),zb_max=float(np.abs(r['zb']).max()),zplain_max=float(np.abs(zplain).max()/S.zR)); save(); print(res['fig_AA200'])
if 'zero' in ARGS:
    import effT
    out={}
    for key,T in (("AA_912_1.5",42e-6),):
        c,S,sim,B=getsim(key,False); D=D_for(S,B,"200",T); tr=Trajectory(S.B_eff(D),T); ph,sl=holo_tilted(S,tr,B,x)
        t=np.array([0,T]); th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/c[3]; vx=u0/np.sqrt(1/c[3]**2-u0**2); xh,_=hit(S.d,vx,B); Sh=xh/np.cos(B)
        def eta(slope,Sc,dX=10e-6):
            g=np.exp(-2*((x-Sc)/S.w_slm)**2); L=2*np.pi/np.maximum(np.abs(slope),1e-9); e=np.clip(1-dX/L,0,1)**2; return float((g*e).sum()/g.sum())
        sym=[eta(sl,Sc) for Sc in Sh]; sh=sl-np.interp(Sh[0],x,sl); zero=[eta(sh,Sc) for Sc in Sh]
        out[key]=dict(T=T,sym=sym,zero_at_start=zero,slope_end=float(np.interp(Sh[1],x,sl)))
    res['zero']=out; save(); print(out)
if 'lens' in ARGS:
    out={}
    for lab,key,mode,T in (("AA 1.5 mm, true 200 µm, 42 µs","AA_912_1.5","200",42e-6),("AA 1.5 mm, full band, 314 µs (PLUTO)","AA_912_1.5","full",314e-6),
                           ("AA 1.5 mm, full band, 216 µs (GAEA)","AA_912_1.5","full",216e-6),("G&H 1.5 mm, full band, 896 µs (PLUTO)","GH_912_1.5","full",896e-6),
                           ("G&H 1.5 mm, full band, 546 µs (GAEA)","GH_912_1.5","full",546e-6),("G&H setup 2 mm, full band, 352 µs (GAEA)","GH_912_2.0_b20","full",352e-6)):
        c,S,sim,B=getsim(key,False); D=D_for(S,B,mode,T); tr=Trajectory(S.B_eff(D),T); tt=np.linspace(0,T,2001)
        al=max(tr.alpha(t) for t in tt); FP=S.M_pre**2*S.va**2/(c[3]*al); ang=np.degrees(S.w_slm/FP)
        k=0.4 if key.startswith('AA') else 0.63   # stroke change per degree at the local angle of incidence (8.7 table), %/deg
        out[lab]=dict(FPmin_mm=FP*1e3,edge_angle_deg=ang,stroke_pct=k*ang)
        print(lab,round(FP*1e3,1),round(ang,2),round(k*ang,2),flush=True)
    res['lens']=out; save()
if 'lam' in ARGS:   # wavelength-scaling check on the 3D model: same move time at 1060 and 912 nm
    out={}
    for k1,k2,T in (("GH_1060_2.0_b20","GH_912_2.0_b20",387e-6),("AA_1060_2.0","AA_912_2.0",177e-6)):
        for k in (k1,k2):
            r=split_test(k,"full",T,NS=120); out[f"{k}@{T*1e6:.0f}"]=r; print(k,T,round(r['rmax'],3),round(r['peak_min'],3),round(r['s']*1e3,1),round(r['Dtrue']*1e6),flush=True)
    res['lam']=out; save()
if 'mask' in ARGS:   # 8.7: efficiency taper across the footprint (amplitude sqrt(eta(S))) with RF power renormalized per instant
    out={}
    for lab,key,T,dX,p in (("setup full band 542 us, PLUTO",  "GH_912_2.0_b20",542e-6,10e-6,8e-6),("setup full band 352 us, GAEA","GH_912_2.0_b20",352e-6,4e-6,3.74e-6),
                           ("AA 1.5 mm full band 314 us, PLUTO","AA_912_1.5",314e-6,10e-6,8e-6)):
        c,S,sim,B=getsim(key,False); lam=c[3]; D=S.D_full(); tr=Trajectory(S.B_eff(D),T); ph,sl=holo_tilted(S,tr,B,x)
        if float(np.abs(sl).max())>550e3: c,S,sim,B=getsim(key,True)
        L=2*np.pi/np.maximum(np.abs(sl),1e-9); eta=np.clip(1-dX/L,0,1)**2
        fa=holo_fn(x,ph); fm=lambda q: np.interp(q,x,ph)-0.5j*np.log(np.maximum(np.interp(q,x,eta),1e-12))
        res_={}
        for nm,fn in (("plain_phase",fa),("masked",fm)):
            Xo=S.M_post*sim.xi; s=None
            C=[];A=[];V=[]
            for tau in taus:
                t=tau*T; Ep=pupil_tilt(sim,tr,t,fa,B); I=abs(Ep)**2; F=abs(np.fft.fft(Ep))**2
                th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
                C.append((I*sim.xi).sum()/I.sum()); A.append(lam*(F*sim.u).sum()/F.sum()); V.append(vx)
            C,A,V=map(np.array,(C,A,V)); ss=np.linspace(0,S.d,451); s=float(ss[np.argmin([np.abs(C+q*(V+A)).max() for q in ss])])
            g=sim.gauss.astype(complex); m=np.abs(g)>1e-7*np.abs(g).max()
            J0=(np.abs((np.exp(-1j*np.pi*Xo[m][None,:]**2*(zg*S.zR)[:,None]/(lam*S.f_obj**2))*g[m][None,:])@np.exp(-2j*np.pi*np.outer(Xo[m],xg*S.w0)/(lam*S.f_obj)))**2*Iy[:,None]).max()
            rs=[];pk=[];xc_=[]
            for t in np.linspace(0,T,81):
                Ep=pupil_tilt(sim,tr,t,fn,B); th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
                Ep=Ep*np.sqrt((abs(g)**2).sum()/(abs(Ep)**2).sum())       # RF feedforward: same power per instant
                u0=vx/np.sqrt(1+vx**2)/lam; kz0=np.sqrt(1/lam**2-u0**2); kz=np.sqrt(np.maximum(1/lam**2-(sim.u+u0)**2,0))
                Es=np.fft.ifft(np.fft.fft(Ep)*np.exp(2j*np.pi*s*(kz-kz0+sim.u*vx)))*(np.abs((sim.xi+s*vx)*S.M_post)<=RAP)
                n0=(sim.NP-sim.N)//2; F=np.zeros(sim.NP,complex); F[n0:n0+sim.N]=Es; P=np.abs(np.fft.fftshift(np.fft.fft(np.fft.ifftshift(F))))**2; xc=(P*sim.xa).sum()/P.sum()
                mm=np.abs(Es)>1e-7*np.abs(Es).max(); E=Es[mm]; X=(Xo+S.M_post*s*vx)[mm]
                J=np.abs((np.exp(-1j*np.pi*X[None,:]**2*(zg*S.zR)[:,None]/(lam*S.f_obj**2))*E[None,:])@np.exp(-2j*np.pi*np.outer(X,xc+xg*S.w0)/(lam*S.f_obj)))**2*Iy[:,None]
                rs.append(ratio(J)); pk.append(J.max()/J0); xc_.append(xc)
            res_[nm]=dict(rmax=float(max(rs)),peak_min=float(min(pk)),xc=xc_)
        dx=float(np.abs(np.array(res_['masked']['xc'])-np.array(res_['plain_phase']['xc'])).max())
        out[lab]={k:{kk:vv for kk,vv in v.items() if kk!='xc'} for k,v in res_.items()}; out[lab]['dx_um']=dx*1e6
        print(lab,out[lab],flush=True)
    res['mask']=out; save()
