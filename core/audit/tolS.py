"""Tolerance of the first T2 lens position: worst focus, depth and walk vs s - s_opt (912 nm, 20 mm pupil)."""
import sys,json; args=sys.argv[1:]; sys.argv=['x']
exec(open('prac.py').read().split("out={}")[0])
ROWS={"AA_912_1.5":(314e-6,144e-6),"AA_912_2.0":(227e-6,167e-6),"GH_912_1.5":(897e-6,371e-6),"GH_912_2.0":(715e-6,412e-6)}
DS=np.arange(-10,10.01,1.0)*1e-3
def fields(S,sim,B,D,T):
    lam=aodsim.LAM; tr=Trajectory(S.B_eff(D),T); ph,sl=holo_tilted(S,tr,B,x); fn=holo_fn(x,ph); E=[];C=[];A=[];V=[]
    for tau in taus:
        t=tau*T; Ep=pupil_tilt(sim,tr,t,fn,B); I=abs(Ep)**2; F=abs(np.fft.fft(Ep))**2
        th=theta_P(S,tr.fdev(t)); u0=np.sin(th)/lam; vx=u0/np.sqrt(1/lam**2-u0**2)
        E.append(Ep);C.append((I*sim.xi).sum()/I.sum());A.append(lam*(F*sim.u).sum()/F.sum());V.append(vx)
    return E,np.array(C),np.array(A),np.array(V)
def at_s(S,sim,E,C,A,V,s):
    lam=aodsim.LAM; zz=[];II=[];xx=[]
    for Ep,vx in zip(E,V):
        u0=vx/np.sqrt(1+vx**2)/lam; kz0=np.sqrt(1/lam**2-u0**2); kz=np.sqrt(np.maximum(1/lam**2-(sim.u+u0)**2,0))
        Es=np.fft.ifft(np.fft.fft(Ep)*np.exp(2j*np.pi*s*(kz-kz0+sim.u*vx)))*(np.abs((sim.xi+s*vx)*S.M_post)<=RAP)
        Ip,zp,xp,_=sim._focus(Es); zz.append(zp/S.zR); II.append(Ip/sim.I_ideal); xx.append(xp)
    w=(C+s*(V+A))*S.M_post
    return dict(z=float(np.abs(zz).max()),Imin=float(min(II)),Iend=[float(II[0]),float(II[-1])],walk=float(np.abs(w).max()),walk_end=[float(w[0]),float(w[-1])],xend=[float(xx[0]),float(xx[-1])])
out={}
for key in args:
    c=CFG[key]; S,sim,B=build(c); effT.B=B; Tf,T2=ROWS[key]; out[key]={}
    for mv,T0 in (("full",Tf),("200",T2)):
        for fac in (1.0,1.1):
            T=T0*fac
            D=S.D_full() if mv=="full" else solve200(S,sim,B,T,None)["Daod"]
            E,C,A,V=fields(S,sim,B,D,T)
            ss=np.linspace(-0.2*S.d,S.d,601); s0=float(ss[np.argmin([np.abs(C+q*(V+A)).max() for q in ss])])
            rows=[]
            for ds in DS:
                r=at_s(S,sim,E,C,A,V,s0+ds); r["ds"]=float(ds); rows.append(r)
                print(f"{key} {mv} T={T*1e6:.0f} s0={s0*1e3:.1f} ds={ds*1e3:+.0f}: z={r['z']:.2f} Imin={r['Imin']:.2f} Iend={r['Iend'][0]:.2f}/{r['Iend'][1]:.2f} walk={r['walk']*1e3:.2f} xend={r['xend'][0]*1e6:+.1f}/{r['xend'][1]*1e6:+.1f}",flush=True)
            out[key][f"{mv}_{fac}"]=dict(T=T,D=D,s0=s0,rows=rows)
    json.dump(out,open(f"tolS_{'_'.join(args)}.json","w"),indent=1)
