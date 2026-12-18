import os as _os; ROOT=_os.environ.get('SLMAOD_ROOT', _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
import sys, json; sys.argv=['x']
exec(open(ROOT+'/core/audit/prac.py').read().split("out={}")[0])
c=CFG["GH_912_2.0_b20"]; S,sim,B=build(c); effT.B=B; lam=aodsim.LAM; Df=S.D_full()
Ts=[352,387,420,460,500,542,596,650,694,763,850,1000,1250,1600,2150,3000]
out=dict(d=S.d*1e3,beta=20,Mpost=S.M_post,fobj=S.f_obj*1e3,lam=lam*1e9,Mpre=S.M_pre,taus=list(taus),Ts=Ts,rows=[])
for T in Ts:
    T_=T*1e-6; tr=Trajectory(S.B_eff(Df),T_); ph,sl=holo_tilted(S,tr,B,x); fn=holo_fn(x,ph)
    C=[];A=[];V=[];XH=[];ZH=[];DEL=[]
    for tau in taus:
        t=tau*T_; Ep=pupil_tilt(sim,tr,t,fn,B); I=abs(Ep)**2; Fq=abs(np.fft.fft(Ep))**2
        th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
        C.append((I*sim.xi).sum()/I.sum()); A.append(lam*(Fq*sim.u).sum()/Fq.sum()); V.append(vx)
        xh,zh=hit(S.d,vx,B); XH.append(xh); ZH.append(zh)
        Sh=xh/np.cos(B); DEL.append(lam*np.interp(Sh,x,sl)/(2*np.pi))
    C,A,V=map(np.array,(C,A,V))
    ss=np.linspace(0,S.d,1051); w=[np.abs(C+q*(V+A)).max() for q in ss]; s=float(ss[int(np.argmin(w))])
    shift=A*S.f_obj/S.M_post   # lateral shift at the atoms from the hologram deflection
    r=dict(T=T,s=s*1e3,C=list(C*1e3),A=list(A),V=list(V),xh=list(np.array(XH)*1e3),zh=list(np.array(ZH)*1e3),dl=list(DEL),
           Dtrue=float((Df+shift[-1]-shift[0])*1e6),walk=float(min(w)*S.M_post*1e3),walkP=float(np.abs(C).max()*S.M_post*1e3))
    out['rows'].append(r)
    print(T,"s=%.2f mm walk(P*)=%.2f walk(P)=%.2f Dtrue=%.0f  check x(zh) vs xh at end: %.3f / %.3f"%(s*1e3,r['walk'],r['walkP'],r['Dtrue'],(C[-1]+ZH[-1]*(V[-1]+A[-1]))*1e3,XH[-1]*1e3),flush=True)
json.dump(out,open(ROOT+'/figures/pstar2/pdata.json','w'))
