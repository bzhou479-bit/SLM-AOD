import os as _os; ROOT=_os.environ.get('SLMAOD_ROOT', _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
import sys, json; sys.argv=['x']
exec(open(ROOT+'/core/audit/prac.py').read().split("out={}")[0])
from tiltsim import hit, run_tilt
c=CFG["GH_912_2.0_b20"]; S,sim,B=build(c); effT.B=B
lam=aodsim.LAM; T=763.07e-6; s0=json.load(open(ROOT+'/core/audit/tol912_GH20_full.json'))['GH20_full']['s0']
D=S.D_full(); tr=Trajectory(S.B_eff(D),T)
ph,sl=holo_tilted(S,tr,B,x); fn=holo_fn(x,ph)
tt=np.linspace(0,1,41)
out=dict(T=T,s0=s0,d=S.d,beta=float(np.rad2deg(B)),Mpre=S.M_pre,Mpost=S.M_post,va=S.va,lam=lam,w_slm=S.w_slm,zR=S.zR,w0=S.w0,f_obj=S.f_obj,D=D)
# hologram on 8 um pixels
Sx=np.arange(-9e-3,9e-3,8e-6); out['Sx0']=float(Sx[0]); out['pix']=8e-6
out['ph']=np.interp(Sx,x,ph).tolist()
rows=[]
for tau in tt:
    t=tau*T; fd=tr.fdev(t); th=theta_P(S,fd); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
    xh,zh=hit(S.d,vx,B); a=np.cos(B)-np.sin(B)*vx; al=tr.alpha(t)
    FP=S.M_pre**2*S.va**2/(lam*al) if al>1e-9 else np.inf
    Sh=xh/np.cos(B)
    # hologram local curvature at hit (rad/m^2 along panel) -> focal length along beam
    i=np.argmin(abs(x-Sh)); curv=(sl[min(i+1,len(x)-1)]-sl[max(i-1,0)])/(x[min(i+1,len(x)-1)]-x[max(i-1,0)])
    Fh=(2*np.pi/lam)/(curv/a**2) if abs(curv)>1e-6 else np.inf
    rows.append(dict(tau=float(tau),f_MHz=float((70e6+fd/1)/1e6) if False else float(fd/1e6),theta=float(th),Sh=float(Sh),a=float(a),
        FP=float(FP),Fh=float(Fh),zh=float(zh)))
out['rows']=rows
# focus with hologram (T2 at s0) and plain (hologram off, same T2)
def focus(fnh,s):
    zz=[];II=[];xx=[]
    for tau in tt:
        t=tau*T; Ep=pupil_tilt(sim,tr,t,fnh,B); th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
        u0=vx/np.sqrt(1+vx**2)/lam; kz0=np.sqrt(1/lam**2-u0**2); kz=np.sqrt(np.maximum(1/lam**2-(sim.u+u0)**2,0))
        Es=np.fft.ifft(np.fft.fft(Ep)*np.exp(2j*np.pi*s*(kz-kz0+sim.u*vx)))*(np.abs((sim.xi+s*vx)*S.M_post)<=RAP)
        Ip,zp,xp,_=sim._focus(Es); zz.append(zp/S.zR); II.append(Ip/sim.I_ideal); xx.append(xp)
    return zz,II,xx
z1,I1,x1=focus(fn,s0); z0,I0,x0=focus(lambda q:0*q,s0)
for r,a1,b1,c1,a0,b0 in zip(rows,z1,I1,x1,z0,I0): r.update(z_on=float(a1),I_on=float(b1),x_on=float(c1),z_off=float(a0),I_off=float(b0))
json.dump(out,open(ROOT+'/figures/viz/vizdata.json','w'))
print('s0',s0,'d',S.d,'Sh range',rows[0]['Sh'],rows[-1]['Sh'],'max z on',max(map(abs,z1)),'min I',min(I1),'z off',min(z0),max(z0))
nz=np.nonzero(np.abs(np.gradient(sl))>0)[0]; print('holo nonzero curvature extent', x[nz[0]],x[nz[-1]])
