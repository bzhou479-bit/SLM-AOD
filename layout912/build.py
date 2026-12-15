import numpy as np, json, sys
import os; os.environ['SPS']='12.4'
sys.argv=['geom912.py','20','60','300']
exec(open('geom912.py').read().split("if __name__=='__main__':")[0])
P=[]   # primitives in mm (table frame)
def poly(pts,fill=None,line=None,lw=0.75,dash=None,tr=0,name=''):
    P.append(dict(t='poly',pts=[list(map(float,p)) for p in pts],fill=fill,line=line,lw=lw,dash=dash,tr=tr,name=name))
def path(pts,line='404040',lw=0.75,dash=None,name='',arrow=False):
    P.append(dict(t='path',pts=[list(map(float,p)) for p in pts],line=line,lw=lw,dash=dash,name=name,arrow=arrow))
def text(p,s,size=9,color='202020',bold=False,align='l',w=60,h=6,name='',italic=False):
    P.append(dict(t='text',p=list(map(float,p)),s=s,size=size,color=color,bold=bold,align=align,w=w,h=h,name=name,italic=italic))
def rect(c,a,L,W,**kw):   # centre, axis dir, length along axis, width across
    a=np.array(a,float); a/=np.linalg.norm(a); t=rot(a,np.pi/2); c=np.array(c,float)
    poly([c+a*L/2+t*W/2,c-a*L/2+t*W/2,c-a*L/2-t*W/2,c+a*L/2-t*W/2],**kw)
def lens(c,a,D,tc,name,**kw):
    a=np.array(a,float); a/=np.linalg.norm(a); t=rot(a,np.pi/2); c=np.array(c,float)
    ys=np.linspace(-D/2,D/2,15); r=tc/2
    front=[c+t*y+a*(0.25*tc+r*(1-(2*y/D)**2)*0.75) for y in ys]
    back=[c+t*y-a*(0.25*tc+r*(1-(2*y/D)**2)*0.75) for y in ys[::-1]]
    poly(front+back,fill='D6E6F5',line='2F5D8A',lw=0.75,name=name)
COL=dict(beam='E8402A',fan='F59E8B',mount='7F7F7F')
# ---------- beams ----------
def seg_poly(a0,a1,b0,b1,fill,tr,name):
    # edge rays a (one side) and b (other side) from surface i to i+1; split if they cross
    da=a1-a0; db=b1-b0; M=np.array([da,-db]).T
    try:
        s,u=np.linalg.solve(M,b0-a0)
        if 0<s<1 and 0<u<1:
            X=a0+s*da; poly([a0,X,b0],fill=fill,tr=tr,name=name); poly([X,a1,b1],fill=fill,tr=tr,name=name); return
    except np.linalg.LinAlgError: pass
    poly([a0,a1,b1,b0],fill=fill,tr=tr,name=name)
for th,R in rays.items():
    centre=(th==0.0)
    for i in range(len(R[0])-1):
        seg_poly(R[0][i],R[0][i+1],R[2][i],R[2][i+1],COL['beam'] if centre else COL['fan'],35 if centre else 70,
                 'beam centre' if centre else 'beam full-band edge')
# input beam (before AOD X), along input axis
u_in=rot(u_out,-th_c); t_in=rot(u_in,np.pi/2); pA=E['AODX']['pos']
s_col=-230.0; s_fib=s_col-60.0
poly([pA+u_in*s_col+t_in*w_in,pA+t_in*w_in,pA-t_in*w_in,pA+u_in*s_col-t_in*w_in],fill=COL['beam'],tr=35,name='beam input')
poly([pA+u_in*s_fib,pA+u_in*s_col+t_in*w_in,pA+u_in*s_col-t_in*w_in],fill=COL['beam'],tr=35,name='beam fiber output cone')
# zero order of AOD X
s_blk=185.0
poly([pA+t_in*w_in,pA+u_in*s_blk+t_in*w_in,pA+u_in*s_blk-t_in*w_in,pA-t_in*w_in],fill='BFBFBF',tr=40,name='0th order X')
rect(pA+u_in*(s_blk+3),u_in,6,22,fill='262626',line=None,name='beam block 0th order')
# ---------- components ----------
lab=[]   # (anchor point, text lines, label position offset)
# fiber + collimator
path([pA+u_in*(s_fib-50)+t_in*(-12),pA+u_in*(s_fib-25)+t_in*(-3),pA+u_in*s_fib],line='F2B705',lw=2,name='PM fiber')
rect(pA+u_in*(s_fib-4),u_in,14,18,fill='595959',line=None,name='FC/APC connector')
rect(pA+u_in*(s_col-30),u_in,80,30.5,fill=None,line=COL['mount'],dash='dash',name='SM1 tube')
lens(pA+u_in*s_col,u_in,25.4,6.0,'AC254-060-B collimator')
lab.append((pA+u_in*(s_col-30)+t_in*(16),['Input: PM780-HP fiber + AC254-060-B (≈12 mm beam)','→ λ/2 → PBS 620–1000 nm (+ dump) → λ/2'],(-40,-40)))
for s,nm in ((-160,'λ/2'),(-60,'λ/2')):
    rect(pA+u_in*s,u_in,3,25.4,fill='C9B6E4',line='6A4C93',name='half-wave plate')
    rect(pA+u_in*s,u_in,10,30.5,fill=None,line=COL['mount'],dash='dash',name='HWP mount')
c=pA+u_in*(-110); rect(c,u_in,25.4,25.4,fill='E3F1EA',line='2E7D5B',name='PBS cube')
path([c+u_in*12.7*0-t_in*0+rot(u_in,np.pi/4)*0, c],line='2E7D5B',lw=0)
path([c-t_in*0+u_in*(-12.7)*0+ (rot(u_in,-np.pi/4)*0)],line='2E7D5B',lw=0)
poly([c+u_in*12.7+t_in*12.7,c-u_in*12.7-t_in*12.7],line='2E7D5B',lw=0.75,name='PBS diagonal')
rect(c+t_in*45,t_in,10,20,fill='262626',line=None,name='beam dump')
path([c,c+t_in*40],line=COL['beam'],lw=1,dash='dash')
# AODs (envelope approx 50 x 60)
for k,(cc,ax) in enumerate(((pA,rot(u_out,-th_c/2)),(pA+u_out*60,u_out))):
    rect(cc,ax,40,58,fill='F4C7A1',line='B5651D',name='AOD housing (approx.)')
    rect(cc,ax,26,15,fill='FBE3CF',line='B5651D',lw=0.5,name='TeO2 crystal aperture 15 mm')
lab.append((pA+np.array([0,-30]),['AOD X  G&H AODF 4085-X','in-plane scan; 0th order blocked'],(-60,-62)))
lab.append((pA+u_out*60+np.array([0,-30]),['AOD Y  4085-Y','scans ⟂ table'],(40,-62)))
# T1
for k,lbl in (('L1',['L1  AC508-300-B  (f = 300 mm)']),('L2',['L2  AC254-050-B  (f = 50 mm)'])):
    e=E[k]; lens(e['pos'],e['axis'],e['D'],8 if e['D']>30 else 5,k)
    rect(e['pos'],e['axis'],e['L'],e['OD'],fill=None,line=COL['mount'],dash='dash',name=k+' mount')
pF=E['L1']['pos']+ex*f1
rect(pF,ex,3,30,fill=None,line='404040',lw=0.75,name='iris at T1 Fourier plane')
lab.append((E['L1']['pos']+np.array([0,29]),['L1  AC508-300-B, f = 300','iris at its focus (order filter)'],(0,40)))
lab.append((E['L2']['pos']+np.array([0,17]),['L2  AC254-050-B, f = 50'],(0,60)))
# P marker
pp=E['P']['pos']; path([pp+np.array([0,-14]),pp+np.array([0,14])],line='1F4E79',lw=0.75,dash='sysDash',name='pivot plane P')
lab.append((pp+np.array([0,14]),['P  pivot plane'],(0,55)))
ps=pp+np.array([12.4,0]); path([ps+np.array([0,-11]),ps+np.array([0,11])],line='C00000',lw=0.75,dash='sysDash',name='virtual pivot P* (imaged by T2)')
# SLM: panel along surface, head box behind
sv=rot(n_slm,np.pi/2); cP=np.array([0,0])+sv*(-0.375)*0
poly([cP+sv*(-0.375-7.68),cP+sv*(-0.375+7.68)],line='1D3C78',lw=2.5,name='SLM active area 15.36 mm')
rect(-n_slm*12,n_slm,22,60,fill='9DB4D9',line='1D3C78',name='SLM head (approx.)')
lab.append((-n_slm*24,['SLM  HOLOEYE PLUTO-2.1 NIR-118','8 µm, 15.36 × 8.64 mm; tilt β = 20°','panel decentred 0.3 mm'],(15,-60)))
# T2
for k in ('L3','L4'):
    e=E[k]; lens(e['pos'],e['axis'],e['D'],8,k)
    rect(e['pos'],e['axis'],e['L'],e['OD'],fill=None,line=COL['mount'],dash='dash',name=k+' mount')
lab.append((E['L3']['pos']+np.array([-28,10]),['L3  AC508-100-B, f = 100','on a translation stage (P* imaging)'],(-95,45)))
lab.append((E['L4']['pos']+np.array([0,30]),['L4  Ø2" NIR achromat, f = 600','(no Thorlabs -B stock; e.g. Edmund)'],(-60,45)))
for k,lbl in (('Ma',''),('Mb',''),('M1','M1  Ø2" mirror (BB2-E03)'),('M2','M2  Ø2" mirror (BB2-E03)')):
    e=E[k]; mv=rot(e['n'],np.pi/2)
    rect(e['pos']-e['n']*4.75,e['n'],9.5,50.8,fill='C0C0C0',line='404040',name=k)
    rect(e['pos']-e['n']*(9.5+12.5),e['n'],25,64,fill=None,line=COL['mount'],dash='dash',name=k+' mount (KS2, approx.)')
lab.append((E['Ma']['pos']+np.array([-12,-18]),['Ma, Mb  Ø2" BB2-E03 mirrors','fold AOD → L1 (300 mm path)'],(0,-40)))
lab.append((E['Mb']['pos']+np.array([-12,18]),['Mb'],(0,40)))
lab.append((E['M1']['pos']+np.array([-20,22]),['M1  Ø2" BB2-E03 mirror'],(-70,35)))
lab.append((E['M2']['pos']+np.array([25,-20]),['M2  Ø2" BB2-E03 mirror'],(10,-40)))
# objective
pb=E['BFP']['pos']; ax=E['BFP']['axis']
rect(pb+ax*30,ax,60,40,fill='808080',line='404040',name='objective (approx. envelope)')
path([pb-rot(ax,np.pi/2)*10,pb+rot(ax,np.pi/2)*10],line='FFFFFF',lw=1.5,name='back aperture 20 mm')
lab.append((pb+ax*60+np.array([20,-10]),['Objective, f = 14.36 mm','back aperture Ø20 mm, beam 12 mm','(envelope approx.)'],(30,-10)))
# dimension-like annotations
json.dump(dict(prims=P,labels=[dict(a=list(map(float,a)),lines=l,off=list(o)) for a,l,o in lab],
               bbox=None),open('prims.json','w'))
allp=np.array([q for pr in P if pr['t']!='text' for q in pr['pts']])
print(allp.min(0),allp.max(0),len(P))
