import json, numpy as np
from shapely.geometry import Polygon, LineString, box
D=json.load(open('prims.json'))
def view(xmin,xmax,ymin,ymax,S,X0,Y0,labels=True,lab_scale=1.0,gstep=100):
    win=box(xmin,ymin,xmax,ymax); out=[]
    T=lambda p:[X0+(p[0]-xmin)/S, Y0+(ymax-p[1])/S]
    for pr in D['prims']:
        if pr['t']=='poly':
            g=Polygon(pr['pts']) if len(pr['pts'])>2 else LineString(pr['pts'])
            if not g.is_valid: g=g.buffer(0)
            g=g.intersection(win)
            if g.is_empty: continue
            geoms=getattr(g,'geoms',[g])
            for gg in geoms:
                if gg.geom_type=='Polygon':
                    q=dict(pr); q['pts']=[T(p) for p in list(gg.exterior.coords)[:-1]]; q['closed']=True; out.append(q)
                elif gg.geom_type=='LineString':
                    q=dict(pr); q['pts']=[T(p) for p in gg.coords]; q['closed']=False; out.append(q)
        elif pr['t']=='path':
            if pr['lw']==0: continue
            g=LineString(pr['pts']).intersection(win)
            if g.is_empty: continue
            for gg in getattr(g,'geoms',[g]):
                if gg.geom_type=='LineString':
                    q=dict(pr); q['pts']=[T(p) for p in gg.coords]; q['closed']=False; out.append(q)
    L=[]
    if labels:
        for lb in D['labels']:
            a=np.array(lb['a']); o=np.array(lb['off'])*lab_scale; b=a+o
            if not (xmin<=a[0]<=xmax and ymin<=a[1]<=ymax): continue
            L.append(dict(a=T(a),b=T(b),lines=lb['lines'],right=bool(o[0]<0),up=bool(o[1]>0)))
    grid=[]
    for gx in np.arange(np.ceil(xmin/gstep)*gstep,xmax+1e-9,gstep): grid.append([T((gx,ymin)),T((gx,ymax))])
    for gy in np.arange(np.ceil(ymin/gstep)*gstep,ymax+1e-9,gstep): grid.append([T((xmin,gy)),T((xmax,gy))])
    return dict(shapes=out,labels=L,grid=grid,S=S,box=[T((xmin,ymax)),T((xmax,ymin))],gstep=gstep)
FULL=view(-540,910,-135,440,135,0.6,1.2)
json.dump(dict(full=FULL,
               zoom=view(-126,40,-30,92,22.5,0.6,1.3,labels=False,gstep=10)),open('views.json','w'))

def place(full,size=10):
    M={'Input':[5.3,5.35,'l'],'AOD X':[2.45,5.75,'l'],'AOD Y':[2.05,6.25,'l'],'Ma,':[0.6,5.75,'l'],'Mb':[0.62,4.0,'l'],
       'L1':[1.2,3.35,'l'],'M1':[3.3,2.85,'l'],'L2':[3.55,3.95,'r'],'P ':[4.7,3.3,'l'],'L3':[4.75,2.85,'l'],'SLM':[5.3,4.65,'l'],
       'L4':[7.9,2.9,'l'],'M2':[10.1,4.5,'l'],'Objective':[10.7,1.3,'r']}
    for l in full['labels']:
        for k,o in M.items():
            if l['lines'][0].startswith(k): l['ovr']=o; break
        else: print('unplaced',l['lines'][0])
place(FULL)
json.dump(dict(full=FULL,zoom=json.load(open('views.json'))['zoom']),open('views.json','w'))
print('ok')
# ---- zoom-view labels (mm anchors) ----
import sys
import os; os.environ['SPS']='12.4'
sys.argv=['geom912.py','20','60','300']
g={}; exec(open('geom912.py').read().split("if __name__=='__main__':")[0],g)
from shapely.ops import nearest_points, unary_union
E=g['E']; rot=g['rot']; rays=g['rays']
def mount(k):
    e=E[k]; a=e['axis']; t=rot(a,np.pi/2); c=e['pos']; h=e['OD']/2; l=e['L']/2
    return Polygon([c+a*l+t*h,c-a*l+t*h,c-a*l-t*h,c+a*l-t*h])
iS=g['seq'].index('SLM')+1
inc=unary_union([LineString([R[0][iS-1],R[0][iS]]).union(LineString([R[2][iS-1],R[2][iS]])).convex_hull for R in rays.values()])
p1,p2=nearest_points(mount('L3'),inc)
zl=[((-102.5,-16),['L2  AC254-050-B','mount Ø30.5 mm'],(-5,-12)),
    ((-52.5,-3),['P: pivot plane','d = 52.5 mm to SLM'],(0,-22)),
    ((-40.1,3),['P*: virtual pivot','s = 12.4 mm from P'],(0,14)),
    ((3,-8),['SLM  PLUTO-2.1, β = 20°','beam footprint 15.16 mm','of the 15.36 mm panel'],(0,-14)),
    (tuple(E['L3']['pos']+np.array([18,10])),['L3  AC508-100-B','59.9 mm from SLM (= f₃ − d + s)','mount Ø55.9 mm'],(30,12)),
    (tuple((np.array(p1.coords[0])+np.array(p2.coords[0]))/2),['%.1f mm clearance'%p1.distance(p2),'L3 mount ↔ incident beams'],(28,-6)),
    (tuple(E['M1']['pos']+np.array([4,6])),['M1  Ø2" (beam focus 40 mm after M1)'],(25,8))]
v=json.load(open('views.json'))
xmin,xmax,ymin,ymax,S,X0,Y0=-126,40,-30,92,22.5,0.6,1.3
T=lambda p:[X0+(p[0]-xmin)/S, Y0+(ymax-p[1])/S]
v['zoom']['labels']=[dict(a=T(a),b=T(np.array(a)+np.array(o)),lines=l,right=bool(o[0]<0),up=bool(o[1]>0)) for a,l,o in zl]
v['zoom']['gap']=[T(p1.coords[0]),T(p2.coords[0])]
json.dump(v,open('views.json','w'))
print('gap',p1.distance(p2))
