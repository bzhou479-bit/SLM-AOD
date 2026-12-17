"""Nominal check of a saved design (smoothed): python tmj_nom.py 340"""
import sys as _s, os; A=list(_s.argv)
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"tmj_tol.py")).read().split('out_fn=f"tmj_tol_T')[0]
_s.argv=["x",A[1]]; exec(src)
s0,r=run(); tr=TabTraj(T,z["f"],float(z["B"])); c,S,sim,B=getsim(KEY,False)
e=float(eta_traj(S,tr,B,(4e-6 if T<450e-6 else 10e-6),np.linspace(0,1,81)).min())
print(A[1],"s0",round(s0*1e3,2),{k:round(float(v),3) for k,v in r.items()},"eta_min",round(e,3),flush=True)
