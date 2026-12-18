import numpy as np, sys
from dyn3 import load
from scipy.interpolate import CubicSpline
def bottom_path(f):
    ts,zr,xr,J,w0,zR,T,xc,s=load(f); xb=[]; zb=[]
    for i in range(len(ts)):
        iz,ix=np.unravel_index(J[i].argmax(),J[i].shape); ix=min(max(ix,1),len(xr)-2); iz=min(max(iz,1),len(zr)-2)
        a,b,c=J[i][iz,ix-1:ix+2]; dx=0.5*(a-c)/(a-2*b+c) if (a-2*b+c)!=0 else 0
        a2,b2,c2=J[i][iz-1:iz+2,ix]; dz=0.5*(a2-c2)/(a2-2*b2+c2) if (a2-2*b2+c2)!=0 else 0
        xb.append(xr[ix]+dx*(xr[1]-xr[0])); zb.append(zr[iz]+dz*(zr[1]-zr[0]))
    import os
    from dyn3 import DNOM
    base=os.path.basename(f)
    if base.startswith('d'):
        zf=np.load(f"{os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))}/lim3d/results/tmj_f_T{T*1e6:.0f}.npz"); fsp=CubicSpline(zf["tau"]*float(zf["T"]),zf["f"]); Bd=float(zf["B"])
        xa=np.array([DNOM*float(fsp(min(max(t,0),T)))/Bd for t in ts])
    else:
        tt=np.clip(ts/T,0,1); xa=DNOM*(10*tt**3-15*tt**4+6*tt**5-0.5)
    xb=np.array(xb)*w0; X=xa+xc(ts)+xb; m=(ts>=0)&(ts<=T)
    from scipy.interpolate import UnivariateSpline
    us=UnivariateSpline(ts,xb,s=len(ts)*(0.01e-6)**2,k=5); ab=us.derivative(2)(ts)    # bottom offset, smoothed to ~10 nm noise
    sp=CubicSpline(ts,X); a=sp(ts,2); Xc=xa+xc(ts); ac=CubicSpline(ts,Xc)(ts,2)
    D=X[m][-1]-X[m][0]; tau=(ts[m]-0)/T; mj=X[m][0]+D*(10*tau**3-15*tau**4+6*tau**5); Dc=Xc[m][-1]-Xc[m][0]; devc=float(np.abs(Xc[m]-Xc[m][0]-Dc*(10*tau**3-15*tau**4+6*tau**5)).max()*1e6)
    return dict(T=T*1e6,D=D*1e6,dev_centroid_um=devc,apk_mj=5.7735*D/T**2,dev_bottom_from_mj_um=float(np.abs(X[m]-mj).max()*1e6),offset_start_um=float(xb[0]*1e6),offset_end_um=float(xb[-1]*1e6),
                apk_bottom=float(np.abs(a[m]).max()),apk_bottom_offset_smoothed=float(np.abs(ab[m]).max()),apk_centroid=float(np.abs(ac[m]).max()),zb_range=(float(min(zb)),float(max(zb))))
for f in sys.argv[1:]: print(f,{k:(round(v,3) if isinstance(v,float) else v) for k,v in bottom_path(f).items()})
