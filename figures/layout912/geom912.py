"""To-scale plan-view layout of the AOD -> T1 -> SLM -> T2 -> objective path (G&H AODF 4085, 2 mm on SLM).
Units: mm. Thin-lens ray trace of centre / edge rays for the centre and full-band scan angles."""
import os as _os; ROOT=_os.environ.get('SLMAOD_ROOT', _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
import numpy as np, json, sys
from shapely.geometry import Polygon, LineString
from shapely.affinity import rotate, translate
lam=0.912e-3; va=705e3; fc=70e6; B=30e6
th_c=lam*1e-3*fc/(va*1e-3)        # 0->1 order angle, rad  (lam in mm, va in mm/s)
th_c=0.912e-6*fc/705.0
th_a=0.912e-6*B/(2*705.0)          # half-band scan at AOD
w_in=6.0                          # 1/e^2 radius at AOD (12 mm)
f1,f2=300.0,50.0                  # T1: AC508-300-B, AC254-050-B
f3,f4=100.0,600.0                 # T2: AC508-100-B (flat side toward the SLM), f=600 achromat, 3" needed for GAEA-2.1 moves
Mpre=f2/f1; th_h=th_a/Mpre; d=6.14/np.tan(th_h)
beta=np.deg2rad(float(sys.argv[1]) if len(sys.argv)>1 else 20.0)
s1=float(sys.argv[2]) if len(sys.argv)>2 else 60.0   # L3 -> M1
s2=float(sys.argv[3]) if len(sys.argv)>3 else 300.0    # L4 -> M2
SLM_shift=float(sys.argv[4]) if len(sys.argv)>4 else 0.0
KICK=int(sys.argv[5]) if len(sys.argv)>5 else 1
import json as _j
_h=_j.load(open(ROOT+'/figures/layout912/holo_setup_912.json'))[str(round(float(sys.argv[1]) if len(sys.argv)>1 else 20.0))]
_hx=np.array(_h['x'])*1e3; _hs=np.array(_h['sl'])/1e3   # mm, rad/mm
def rot(v,a): c,s=np.cos(a),np.sin(a); return np.array([c*v[0]-s*v[1],s*v[0]+c*v[1]])
ex=np.array([1.0,0.0])
# ---------- element definitions (SLM at origin, incident axis along +x) ----------
E={}
xL1=-(d+f2+f1+f2)
bMb=35.0; Yfold=60.0                      # Mb 40 mm before L1; AOD row 70 mm below the T1 axis
xMab=xL1-bMb
xAOD=xMab+(f1-bMb-Yfold)                  # AOD -> Ma path = f1 - b - Y
u_out=np.array([-1.0,0.0])
E['P']=dict(pos=np.array([-d,0.0]))
E['L2']=dict(kind='lens',pos=np.array([-(d+f2),0.0]),axis=ex,f=f2,D=25.4,OD=30.5,L=12.0,name='AC254-050-B-ML')
E['L1']=dict(kind='lens',pos=np.array([-(d+f2+f1+f2),0.0]),axis=ex,f=f1,D=50.8,OD=55.9,L=20.3,name='AC508-300-B-ML')
E['AODX']=dict(pos=np.array([xAOD,-Yfold]))
E['Ma']=dict(kind='mirror',pos=np.array([xMab,-Yfold]),n=np.array([1.0,1.0])/np.sqrt(2),D=50.8)
E['Mb']=dict(kind='mirror',pos=np.array([xMab,0.0]),n=np.array([1.0,-1.0])/np.sqrt(2),D=50.8)
n_slm=rot(-ex,beta)               # SLM normal (facing the incoming beam)
r_dir=rot(-ex,-2*beta)*np.array([1,-1]) # placeholder
r_dir=np.array([-np.cos(2*beta),np.sin(2*beta)])
# mirror normal for reflection of +x into r_dir: n ∝ r_dir - ex
n_slm=(r_dir-ex)/np.linalg.norm(r_dir-ex)
E['SLM']=dict(kind='mirror',pos=np.array([0.0,0.0]),n=n_slm)
S_PS=float(__import__("os").environ.get("SPS","12.4")); a3=f3-(d-S_PS)
E['L3']=dict(kind='lens',pos=a3*r_dir,axis=r_dir,f=f3,D=50.8,OD=55.9,L=20.3,name='AC508-100-B-ML')
pM1=(a3+s1)*r_dir; dM1out=ex.copy()
nM1=(dM1out-r_dir)/np.linalg.norm(dM1out-r_dir)
E['M1']=dict(kind='mirror',pos=pM1,n=nM1,D=50.8)
pL4=pM1+(f3+f4-s1)*dM1out
E['L4']=dict(kind='lens',pos=pL4,axis=dM1out,f=f4,D=50.8,OD=55.9,L=20.3,name='f=600 mm, Ø2" NIR achromat')
pM2=pL4+s2*dM1out; dM2out=np.array([0.0,1.0])
nM2=(dM2out-dM1out)/np.linalg.norm(dM2out-dM1out)
E['M2']=dict(kind='mirror',pos=pM2,n=nM2,D=50.8)
pBFP=pM2+(f4-s2)*dM2out
E['BFP']=dict(pos=pBFP,axis=dM2out)
# ---------- ray trace ----------
seq=['Ma','Mb','L1','L2','SLM','L3','M1','L4','M2']
def hit_plane(p,u,c,n):
    t=np.dot(c-p,n)/np.dot(u,n); return p+t*u,t
def trace(p,u):
    pts=[p.copy()]
    for k in seq:
        e=E[k]
        if e['kind']=='lens':
            q,t=hit_plane(p,u,e['pos'],e['axis']); a=e['axis']; tv=rot(a,np.pi/2)
            h=np.dot(q-e['pos'],tv); ua=np.dot(u,a); ut=np.dot(u,tv); s=ut/ua - h/e['f']
            u=a+s*tv; u/=np.linalg.norm(u); p=q
        else:
            q,t=hit_plane(p,u,e['pos'],e['n']); u=u-2*np.dot(u,e['n'])*e['n']; p=q
            if k=='SLM' and KICK:
                sv=rot(e['n'],np.pi/2); Sg=np.dot(q-e['pos'],sv)
                g=SGN*np.interp(SGN*Sg,_hx,_hs)*1e3      # slope along sv, rad/m
                ut=np.dot(u,sv)+0.912e-6*g/(2*np.pi); un=np.dot(u,e['n']); un=np.sign(un)*np.sqrt(1-ut**2); u=ut*sv+un*e['n']
        pts.append(p.copy())
    q,t=hit_plane(p,u,E['BFP']['pos'],E['BFP']['axis']); pts.append(q)
    return np.array(pts)
SGN=1.0
rays={}
for th in (-th_a,0.0,th_a):
    u=rot(u_out,th)
    rays[th]=[trace(E['AODX']['pos']+s*w_in*rot(u_out,np.pi/2), u) for s in (-1,0,1)]
# ---------- checks ----------
def report():
    out={}
    # beam at BFP: chief rays should all hit BFP centre
    for th,R in rays.items():
        c=R[1][-1]; e1,e2=R[0][-1],R[2][-1]
        out[f'BFP th={th:+.4f}']=dict(chief_off=float(np.linalg.norm(c-pBFP)),dia=float(np.linalg.norm(e1-e2)))
    # aperture use at each lens / mirror
    for k in ['Ma','Mb','L1','L2','L3','L4','M1','M2']:
        e=E[k]; idx=seq.index(k)+1
        ax=e['axis'] if e['kind']=='lens' else rot(e['n'],np.pi/2)
        hs=[abs(np.dot(R[j][idx]-e['pos'],rot(e['axis'],np.pi/2) if e['kind']=='lens' else ax)) for R in rays.values() for j in range(3)]
        out[f'{k} max |h|']=round(max(hs),2)
    # SLM footprint along surface
    sv=rot(n_slm,np.pi/2); iS=seq.index('SLM')+1; S=[float(np.dot(R[j][iS]-E['SLM']['pos'],sv)) for R in rays.values() for j in (1,)]
    out['SLM chief S (mm)']=[round(x,2) for x in S]
    aoi=[float(np.degrees(np.arccos(abs(np.dot(rot(ex,th),n_slm))))) for th in (-th_h,0,th_h)]
    Se=[float(np.dot(R[j][iS]-E['SLM']['pos'],sv)) for R in rays.values() for j in (0,2)]
    out['SLM edge-ray S range (mm)']=[round(min(Se),2),round(max(Se),2)]
    out['AOI deg (in P frame)']=[round(a,2) for a in aoi]
    # clearance polygons: beams between L2 and SLM and SLM->L3->M1
    beams=[]
    for R in rays.values():
        for seg in ((iS-1,iS),(iS,iS+1),(iS+1,iS+2)):   # L2->SLM, SLM->L3, L3->M1
            beams.append(LineString([R[0][seg[0]],R[0][seg[1]]]).union(LineString([R[2][seg[0]],R[2][seg[1]]])).convex_hull)
    inc=[b for i,b in enumerate(beams) if i%3==0]; ref=[b for i,b in enumerate(beams) if i%3!=0]
    from shapely.ops import unary_union
    INC=unary_union(inc); REF=unary_union(ref)
    def mount(k):
        e=E[k]; a=e['axis']; t=rot(a,np.pi/2); c=e['pos']; h=e['OD']/2; l=e['L']/2
        return Polygon([c+a*l+t*h,c-a*l+t*h,c-a*l-t*h,c+a*l-t*h])
    out['gap L2 mount <-> reflected beams (mm)']=round(mount('L2').distance(REF),2)
    out['gap L3 mount <-> incident beams (mm)']=round(mount('L3').distance(INC),2)
    out['gap L2 mount <-> L3 mount (mm)']=round(mount('L2').distance(mount('L3')),2)
    return out
if __name__=='__main__':
    print(f"AOD at ({xAOD:.1f},{-Yfold}), Ma/Mb x={xMab:.1f}"); print(f"beta={np.degrees(beta):.1f}  d={d:.2f}  th_h={th_h:.4f}  th_c={th_c:.4f}  xAOD={xAOD:.1f}")
    for k,v in report().items(): print(' ',k,v)
    print('  M1',pM1.round(1),' L4',pL4.round(1),' M2',pM2.round(1),' BFP',pBFP.round(1))
