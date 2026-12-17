"""Save the RF trajectory designed for a min-jerk atom: python tmj_save.py 556,340 -> results/tmj_f_T{T}.npz (tau grid, f(tau) in Hz, B_eff, T)"""
import sys as _s, os; A=list(_s.argv); _s.argv=["x","GAEA"]
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"tmj_limit.py")).read().split("res=dict(slm=ARGS[1])")[0])
for Tus in [float(v) for v in A[1].split(",")]:
    tr,S,B,Xs,sl=design_tr(Tus*1e-6,iters=7,NS=81)
    np.savez(f"tmj_f_T{Tus:g}.npz",tau=tg,f=tr.fdev(tg*tr.T),B=tr.B,T=tr.T)
    print(Tus,"saved; D_true",(Xs[-1]-Xs[0])*1e6,"slope",sl/1e3,flush=True)
