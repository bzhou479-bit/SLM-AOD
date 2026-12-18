import os as _os; ROOT=_os.environ.get('SLMAOD_ROOT', _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
import sys, json; sys.argv=['x']
exec(open(ROOT+'/core/audit/prac.py').read().split("out={}")[0])
import numpy as np
P=8e-6
def eta_min(S,B,D,T,pix):
    effT.B=B
    tr=Trajectory(S.B_eff(D),T); Sx=effT.Sx; _,sl=holo_tilted(S,tr,B,Sx)
    th=np.arctan(Sx*np.cos(B)/(S.d+Sx*np.cos(B)*np.tan(B))); aoi=B+th
    dX=10e-6+effT.walk(aoi)
    eta=np.clip(1-dX*np.abs(sl)/(2*np.pi),0,1)**2
    if pix: eta=eta*np.sinc(P*np.abs(sl)/(2*np.pi))**2
    LAM=aodsim.LAM; out=[]
    for tau in np.linspace(0,1,41):
        t=tau*T; thc=theta_P(S,tr.fdev(t)); u0=np.sin(thc)/LAM; vx=u0/np.sqrt(1/LAM**2-u0**2)
        xh,zh=hit(S.d,vx,B); Sh=xh/np.cos(B); wS=S.w_slm/np.cos(B+thc)*np.cos(thc)
        wg=np.exp(-2*((Sx-Sh)/wS)**2); out.append((eta*wg).sum()/wg.sum())
    return min(out), np.abs(sl).max()
rec={"GH_912_2.0_b20":693.7,"GH_912_2.0":714.5,"AA_912_2.0":226.9,"GH_912_1.5":896.5,"AA_912_1.5":314.5,"GH9_912_1.5":542.7,"GH6_912_1.5":277.8,"GH_912_1.0":1882.1,"AA_912_1.0":621.4}
res={}
for k,T0 in rec.items():
    S,sim,B=build(CFG[k]); D=S.D_full(); T0*=1e-6
    e0,sl0=eta_min(S,B,D,T0,False); e1,_=eta_min(S,B,D,T0,True)
    Tn=T0
    if e1<0.2:
        lo,hi=T0,T0*3
        while eta_min(S,B,D,hi,True)[0]<0.2: hi*=2
        for _ in range(30):
            mid=np.sqrt(lo*hi)
            if eta_min(S,B,D,mid,True)[0]>=0.2: hi=mid
            else: lo=mid
            if hi/lo<1.002: break
        Tn=hi
    res[k]=dict(T_old_us=T0*1e6,eta_old=e0,eta_pix=e1,period_px=2*np.pi/sl0/P,sinc2_end=float(np.sinc(P*sl0/(2*np.pi))**2),T_new_us=Tn*1e6,slowdown=Tn/T0)
    print(k,{a:round(b,3) for a,b in res[k].items()},flush=True)
json.dump(res,open(ROOT+'/simulations/pix/pixlim.json','w'),indent=1)
