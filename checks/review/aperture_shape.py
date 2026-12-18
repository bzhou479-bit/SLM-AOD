"""Why does the round aperture move the plain-AOD split? Paraxial focusing, same pupil fields; only the aperture shape changes:
  prod   : production (x clipped at |X| <= 10 mm, y = untruncated Gaussian factor 1/sqrt(1+(z/zR)^2))
  square : 2D pupil, |X|, |Y| <= 10 mm   (separable, y truncated too)
  round  : 2D pupil, X^2 + Y^2 <= (10 mm)^2
  round_big : round aperture of radius 14 mm (beam less clipped)"""
import sys, json
__file__=__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'paraxial.py')
src=open(__file__).read(); exec(src.split('MODELS = ')[0]); exec('def setup_move'+src.split('def setup_move')[1].split('def run_move')[0])
def map2(Es, X, xc, shape, Rap=RAP):
    m=np.abs(Es)>1e-7*np.abs(Es).max(); E=Es[m]; Xm=X[m]; Yg2=np.linspace(-Rap,Rap,161)
    XX,YY=np.meshgrid(Xm,Yg2,indexing='ij')
    ins=(XX**2+YY**2<=Rap**2) if shape=='round' else np.ones_like(XX,bool)
    P=E[:,None]*np.exp(-(YY/wP)**2)*ins
    # paraxial: separable phases; y-sum then x matrix
    out=np.zeros((len(zgm),len(xgm)))
    Kx=np.exp(-1j*k*np.outer(Xm,xc+xgm)/f)
    for j0 in range(0,len(zgm),16):
        zz=zgm[j0:j0+16]
        Ph=np.exp(-1j*k*zz[:,None,None]*(XX**2+YY**2)[None]/(2*f**2))
        G=(Ph*P[None]).sum(-1); out[j0:j0+16]=np.abs(G@Kx)**2
    return out
def axial(v): ix=np.argmax(v.max(0)); return v[:,ix]/v.max()
g=sim.gauss.astype(complex); Xo=S.M_post*sim.xi; g=g*(np.abs(Xo)<=RAP)
cases={'prod':lambda E,X,xc: prod_map(E,X,xc),'square':lambda E,X,xc: map2(E,X,xc,'square'),
       'round':lambda E,X,xc: map2(E,X,xc,'round'),'round_big':lambda E,X,xc: map2(E*1,X,xc,'round',14e-3)}
# ideal trap: axial FWHM and the y-only axial profile
NORM={}
for nm,fn in cases.items():
    v=fn(g,Xo,0.0); NORM[nm]=v.max(); print('ideal',nm,'axial FWHM %.2f zR, lateral FWHM %.2f w0'%(fwhm(axial(v),zg),fwhm(v[np.argmax(v.max(1))],xg)),flush=True)
for T in (4.6e-3,4.4e-3):
    field,s=setup_move(T,plain=True); Es,X,xc=field(0.5*T)
    for nm,fn in cases.items():
        v=fn(Es,X,xc); a=axial(v); pk=[round(zg[i],2) for i in range(1,240) if a[i]>a[i-1] and a[i]>=a[i+1] and a[i]>0.05]
        i0,i1=[np.argmin(abs(zg-p)) for p in (pk[0],pk[-1])] if len(pk)>1 else (0,0)
        dip=(min(a[i0],a[i1])-a[i0:i1+1].min()) if len(pk)>1 else 0
        print(f'plain {T*1e3:.1f} ms {nm:9s} split ratio {ratio(v):.2f}  axial maxima at z = {pk} zR, dip below the lower maximum {dip*100:.1f}% of peak',flush=True)
