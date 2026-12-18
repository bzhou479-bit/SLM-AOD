import os as _os; ROOT=_os.environ.get('SLMAOD_ROOT', _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
import json, numpy as np
s=open(ROOT+'/figures/viz/vd.js').read(); V=json.loads(s[s.index('{'):s.rindex('}')+1])
g0,dg=V['g0'],V['dg']; PH=np.array(V['ph']); SL=np.array(V['sl'])  # rad, rad/mm on 0.1 mm knots
def phi(S):  # S in mm, cubic Hermite
    u=(S-g0)/dg; i=np.clip(np.floor(u).astype(int),0,len(PH)-2); t=u-i; h=dg
    p0,p1,m0,m1=PH[i],PH[i+1],SL[i]*h,SL[i+1]*h; t2=t*t; t3=t2*t
    return (2*t3-3*t2+1)*p0+(t3-2*t2+t)*m0+(-2*t3+3*t2)*p1+(t3-t2)*m1
lam=0.912e-3; p=8e-3; d,s0=52.5,V['s0']; Mpost=6; fobj=14.36; zR=V['zR']*1e-3  # mm
rows=V['rows']
dx=p/32; L=16.0; x=np.arange(-L/2,L/2,dx); N=len(x)   # S coordinate relative to hit point
nu=np.fft.fftfreq(N,dx)                                 # cycles/mm along S
out=[]
for r in rows:
    tau,Sh,a=r[0],r[2],r[3]
    w=1.0/a                                             # 1/e^2 radius along S, mm
    E=np.exp(-(x/w)**2)
    S=Sh+x
    pc=phi(S)
    # incoming curvature = minus local hologram curvature (perfect cancellation by the continuous hologram)
    i0=np.argmin(abs(x)); curv=np.gradient(np.gradient(pc,dx),dx)[i0]; slope0=np.gradient(pc,dx)[i0]
    Ein=E*np.exp(-1j*(pc-pc[i0]-slope0*x))               # AOD-lens wavefront relative to the local tilt
    for kind in ('cont','pix'):
        if kind=='cont': ph=pc
        else:
            k=np.floor(S/p); ph=phi((k+0.5)*p)          # piecewise constant on the fixed 8 um pixel grid
        Eo=Ein*np.exp(1j*(ph-pc[i0]))
        A=np.fft.fft(Eo); P=np.abs(A)**2; Ptot=P.sum()
        nu0=slope0/(2*np.pi)                            # main order carrier frequency
        main=np.abs(nu-nu0)<0.5/p
        gh=[]
        for m in (-1,1):
            sel=np.abs(nu-(nu0+m/p))<0.5/p; gh.append(P[sel].sum()/Ptot)
        Am=np.where(main,A,0); Em=np.fft.ifft(Am)
        I=np.abs(Em)**2; wgt=I/I.sum()
        phm=np.unwrap(np.angle(Em*np.exp(-2j*np.pi*nu0*x)))
        sel=wgt>1e-3*wgt.max(); c=np.polyfit(x[sel],phm[sel],2,w=np.sqrt(wgt[sel]))
        Pw=c[0]*lam/np.pi                               # lens power in 1/mm along S (phase = pi x^2 P / lam)
        Pw_t=Pw/a**2                                     # transverse
        dz=fobj**2/Mpost**2*Pw_t/zR                      # focal shift at atoms in zR (thin-lens, small)
        if kind=='cont': base=(P[main].sum()/Ptot,dz)
        else: res=(P[main].sum()/Ptot,gh,dz)
    nup=abs(slope0)/(2*np.pi)*p
    out.append(dict(tau=tau,Sh=Sh,period_px=(1/nup if nup>0 else None),eta_cont=base[0],eta_pix=res[0],sinc2=np.sinc(nup)**2,
        ghost_m1=res[1][0],ghost_p1=res[1][1],dz_cont=base[1],dz_pix=res[2],ddz=res[2]-base[1]))
json.dump(out,open('pix.json','w'),indent=1)
for o in out[::4]+[out[-1]]: print({k:(round(v,4) if isinstance(v,float) else v) for k,v in o.items()})
print('max |ddz| zR',max(abs(o['ddz']) for o in out),' min eta_pix',min(o['eta_pix'] for o in out))
# ghost displacement at pupil & atoms
dth=lam/p; print('ghost angle at SLM mrad',dth*1e3,' pupil offset mm',Mpost*(d-s0)*dth,' atom offset um',fobj*dth/Mpost*1e3)
