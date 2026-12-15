import sys; sys.argv=['x']
exec(open('prac.py').read().split("out={}")[0])
for key in ("GH_912_2.0","AA_912_1.5"):
    c=CFG[key]; S,sim,B=build(c)
    for T in (650e-6,2000e-6):
        D=S.D_full(); tr=Trajectory(S.B_eff(D),T)
        r=run_tilt(sim,tr,lambda q:0*q,B,np.linspace(0,1,41))
        v=D/T; dz=1.875*S.f_obj*v/(S.M_pre*S.M_post*S.va)
        print(key,"T=%.0f plain: sim mid z=%.2f zR, closed form %.2f zR; v_plain(2zR)=%.4f"%(T*1e6,r[20,1],-dz/S.zR,2*S.zR*S.M_pre*S.M_post*S.va/(1.875*S.f_obj)),flush=True)
