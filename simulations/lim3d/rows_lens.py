"""Y-line with a cylindrical (Y-only) field lens at an intermediate focus.
The per-row trap depends only on the pupil offset Dy (rows.py), so a lens that moves the Y pivot image from SY=1.67 mm to s_d
leaves a residual Dy = 36 (s - s_d) y0 / f_obj; metrics are interpolated from rows_{case}.json in Dy.
T2 lens (L3-L4 focus): F = f4^2/(36 (s_d - SY)) = 1e4 mm^2/(s_d - SY).  T1 lens (L1-L2 focus): F = f2^2/(s_d - SY), f2 = 50 mm.
With the T1 lens the Y pivot in SLM space moves to s_d, so the row footprint on the SLM shrinks to (d - s_d) theta_SLM."""
import json,numpy as np
SY=1.67; f=14.36; d=52.5; thS=10e-3*6/f          # rad per 10 um row on the SLM
HALF=dict(PLUTO=4.32-1.0,GAEA=4.608-1.0)           # usable half-height (mm) minus 1 mm beam radius
cases=dict(c340=('340','GAEA'),c556=('556','PLUTO'),c763=('763mj','PLUTO'))
def load(c):
    D=json.load(open(f'results/rows_{c}.json')); R=D['rows']; ks=sorted(R,key=float)
    Dy=np.array([R[k]['Dy_mm'] for k in ks]); g=lambda q:np.array([R[k][q] for k in ks])
    x0=np.array(R['0']['xb_um']); dx=np.array([np.abs(np.array(R[k]['xb_um'])-x0).max() for k in ks])
    dy=np.array([np.abs(np.array(R[k]['yb_um'])).max() for k in ks])
    return D['s'],Dy,dict(peak=g('peak'),wait=g('peak_wait'),side=g('ratio'),dx=dx,dy=dy)
def count(yy,ok): # symmetric rows on 10 um grid with every |y0|<=y ok
    n=0
    for y in yy:
        if ok(y): n=int(y/10)
        else: break
    return 2*n+1
out={}
for name,(c,slm) in cases.items():
    s,Dy,M=load(c); out[name]=dict(s=s,slm=slm,designs={})
    for lab,sd in [('none',SY),('sd=23.2',23.2),('sd=18.85',18.85),('sd=14.5',14.5),('matched',s)]:
        k=36*abs(s-sd)/f/1e3                       # mm of Dy per um of y0
        yy=np.arange(0,301,10.0); DY=k*yy
        if DY.max()>Dy.max(): DY=np.minimum(DY,Dy.max()+1e-9); 
        I={q:np.interp(k*yy,Dy,M[q],right=np.nan) for q in M}
        tilt=np.degrees(np.arcsin(np.minimum(k*yy/f,1)))
        for tag,pivot in [('T2',SY),('T1',sd)]:
            if lab in('none',) and tag=='T1': continue
            ypan=HALF[slm]/((d-pivot)*thS)*10     # um of y0 that still fits on the panel
            r=dict(F_T2=None if lab=='none' else 1e4/(sd-SY), F_T1=None if lab=='none' else 2500/(sd-SY),
                   Dy_per_um=k*1e3, panel_um=ypan,
                   n_depth=count(yy,lambda y: y<=ypan and y<=278 and np.interp(k*y,Dy,M['peak'],right=0)>=0.2),
                   n_unif=count(yy,lambda y: y<=ypan and y<=278 and np.interp(k*y,Dy,M['peak'],right=0)>=0.9*M['peak'][0]),
                   n_tilt=count(yy,lambda y: y<=ypan and y<=278 and np.degrees(np.arcsin(min(k*y/f,1)))<=10),
                   at_edge=dict(y=float(min(ypan,278)),peak=float(np.interp(k*min(ypan,278),Dy,M['peak'],right=np.nan)),
                                tilt=float(np.degrees(np.arcsin(min(k*min(ypan,278)/f,1))))))
            out[name]['designs'][f'{lab}/{tag}']=r
json.dump(out,open('results/rows_lens.json','w'),indent=1)
for n,v in out.items():
    print(n,'s=%.1f'%v['s'],v['slm'])
    for k,r in v['designs'].items():
        print(f"  {k:14s} F_T2={r['F_T2'] or 0:6.0f} F_T1={r['F_T1'] or 0:5.0f} Dy/um={r['Dy_per_um']:5.1f} um  panel ±{r['panel_um']:4.0f}  N(depth)={r['n_depth']:2d} N(90%)={r['n_unif']:2d} N(tilt10)={r['n_tilt']:2d}  edge {r['at_edge']}")
