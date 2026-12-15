import os
exec(open('cache.py').read())
s=11.1998e-3; tag=os.environ.get('TAG','p2')
def side_of(END):
    sd=-1 if END==0 else 1
    return -sd if Sidle(1)<Sidle(0) else sd
c0=np.abs(np.gradient(sl0,x)); SC=float(np.percentile(c0[c0>0],90))
ph1=np.load("results/ph_final.npy")
fn0=holo_fn(x,ph0); fn1=holo_fn(x,ph1)
def prop(t,fn):
    Ep=pupil_tilt(sim,tr,t,fn,B); th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
    u0=vx/np.sqrt(1+vx**2)/lam; kz0=np.sqrt(1/lam**2-u0**2); kz=np.sqrt(np.maximum(1/lam**2-(sim.u+u0)**2,0))
    Es=np.fft.ifft(np.fft.fft(Ep)*np.exp(2j*np.pi*s*(kz-kz0+sim.u*vx)))*(np.abs((sim.xi+s*vx)*S.M_post)<=RAP)
    Ip,zp,xp,_=sim._focus(Es); return zp/S.zR, Ip/sim.I_ideal, xp
taus=np.round(np.arange(0,1.0001,0.01),3); R={}
for nm,fn in (("base",fn0),("corr",fn1)):
    R[nm]=np.array([prop(t*T,fn) for t in taus]); print(nm,"done",flush=True)
# efficiency (Efron, dX0 = 10 um + LC walk-off, as in effT) and phase slope
import effT as E_
def eta_min(ph):
    sl=np.gradient(ph,x); slS=np.interp(E_.Sx,x,sl); th,aoi=E_.geom(S); dX=10e-6+E_.walk(aoi)
    eta=np.clip(1-dX*np.abs(slS)/(2*np.pi),0,1)**2; out=[]
    for tau in taus:
        thc=theta_P(S,tr.fdev(tau*T)); u0=np.sin(thc)/lam; vx=u0/np.sqrt(1/lam**2-u0**2); xh,zh=hit(S.d,vx,B)
        Sh=xh/np.cos(B); wS=S.w_slm/np.cos(B+thc)*np.cos(thc); wg=np.exp(-2*((E_.Sx-Sh)/wS)**2); out.append((eta*wg).sum()/wg.sum())
    return min(out), np.abs(sl).max()
E_.B=B
for nm,ph in (("base",ph0),("corr",ph1)):
    r=R[nm]; em,sm=eta_min(ph)
    print(f"{nm}: idle z start/end {r[0,0]:+.3f}/{r[-1,0]:+.3f} zR, idle depth {r[0,1]:.3f}/{r[-1,1]:.3f}, "
          f"max|z| {abs(r[:,0]).max():.2f} zR, min depth {r[:,1].min():.3f}, swing from idle start {abs(r[:,0]-r[0,0]).max():.2f} / end {abs(r[:,0]-r[-1,0]).max():.2f} zR, "
          f"Dtrue {(D+r[-1,2]-r[0,2])*1e6:.2f} um, eta_min {em:.3f}, max slope {sm/1e3:.0f} rad/mm (limit {NYQ/1e3:.0f})")
print("idle x shift (corr-base) start/end um:",(R['corr'][0,2]-R['base'][0,2])*1e6,(R['corr'][-1,2]-R['base'][-1,2])*1e6)
np.savez(f"results/val_{tag}.npz",taus=taus,base=R['base'],corr=R['corr'],ph0=ph0,ph1=ph1,x=x)
