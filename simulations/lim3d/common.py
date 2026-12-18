"""Shared setup for the 3D-criterion practical limits (all 912 nm designs)."""
import os,sys,json,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.environ.get('SLMAOD_ROOT', os.path.dirname(os.path.dirname(HERE)))
__file__=os.path.join(ROOT,'core','audit','prac.py')   # prac.py locates tilt2/ from its own path
os.chdir(os.path.join(ROOT,'core','audit')); sys.argv=['x']
exec(open(__file__).read().split("out={}")[0])
__file__=os.path.join(HERE,'common.py')
RES=os.path.join(HERE,'results'); os.makedirs(RES,exist_ok=True); os.chdir(RES)   # all json in/out lives in results/
SLMS={"PLUTO":dict(p=8e-6,dX=10e-6),"GAEA":dict(p=3.74e-6,dX=4e-6)}
ROWS=[("AA_912_1.5","full"),("AA_912_1.5","200"),("AA_912_2.0","full"),("AA_912_2.0","200"),
      ("GH_912_1.5","full"),("GH_912_1.5","200"),("GH_912_2.0","full"),("GH_912_2.0","200"),
      ("GH_912_2.0_b20","full"),("GH_912_2.0_b20","200"),
      ("GH_912_1.0","full"),("GH_912_1.0","200"),("GH9_912_1.5","full"),("GH9_912_1.5","200"),("GH6_912_1.5","full"),("GH6_912_1.5","200"),("AA_912_1.0","full"),("AA_912_1.0","200")]
CFG["GH4100"]=(4200,8e-3,2.0e-3,1.064e-6,20,33e-6,20e-6)   # longitudinal TeO2, 55 MHz band (Model 3)
def build4100():
    va,fill,dslm,lam,bdeg=CFG["GH4100"][:5]; BW=55e6; aodsim.LAM=lam; Mp=dslm/fill; th=lam*BW/(2*va*Mp)
    S=System("x",va=va,A=1,B_full=BW,M_pre=Mp,M_post=12e-3/dslm,d=6.14e-3/np.tan(th),w_slm=dslm/2)
    sim=Sim(S,N=4096,dx=4e-6,zspan=25,nz=201); sim.refine=True; return S,sim,np.deg2rad(bdeg)
def setup(key):
    c=CFG[key]; S,sim,B=(build4100() if key=="GH4100" else build(c)); import effT as E_; E_.B=B; effT.B=B; return c,S,sim,B
def D_for(S,B,mode,T):
    if mode=="full": return S.D_full()
    lo,hi=5e-6,200e-6
    for _ in range(30):
        m_=0.5*(lo+hi)
        if m_+ashift(S,B,m_,T)>200e-6: hi=m_
        else: lo=m_
    return 0.5*(lo+hi)
def slope(S,B,D,T): return float(np.abs(holo_tilted(S,Trajectory(S.B_eff(D),T),B,x)[1]).max())
def eta_min(S,D,T,dX): return float(effT.eta_curve(S,D,T,dX,taus)[0].min())
