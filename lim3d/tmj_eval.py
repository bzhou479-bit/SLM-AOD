"""Helper for tmj_limit: python tmj_eval.py GAEA eta 295,305  |  python tmj_eval.py GAEA trap 309"""
import sys as _s; A=list(_s.argv); _s.argv=["x",A[1]]
import os; src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"tmj_limit.py")).read().split("res=dict(slm=ARGS[1])")[0]
exec(src)
out={}
for Tus in [float(v) for v in A[3].split(",")]:
    tr,S,B,Xs,sl=design_tr(Tus*1e-6); e=float(eta_traj(S,tr,B,cfg["dX"],np.linspace(0,1,81)).min())
    r=dict(T=Tus,eta=e,Dtrue=float((Xs[-1]-Xs[0])*1e6),slope=float(sl/1e3))
    if A[2]=="trap": r["trap"]=trap(tr)
    out[f"{Tus:g}"]=r; print(r,flush=True)
json.dump(out,open(f"tmj_eval_{A[1]}_{A[2]}_{A[3].replace(',','_')}.json","w"),indent=1)
