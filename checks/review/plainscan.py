"""Plain-AOD split threshold (mid-move, tau = 0.5) for each focusing model of paraxial.py."""
import sys, json; ARG=sys.argv[1]
__file__=__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'paraxial.py')
src=open(__file__).read(); exec(src.split('MODELS = ')[0]); exec('def setup_move'+src.split('def setup_move')[1].split('def run_move')[0])
g = sim.gauss.astype(complex); Xo = S.M_post*sim.xi; g = g*(np.abs(Xo) <= RAP)
M0 = maps(g, Xo, 0.0, ['par2D','scal','vecX','vecY']); M0['prod'] = prod_map(g, Xo, 0.0); NORM = {k_: v.max() for k_, v in M0.items()}
out={}
for T in [float(a)*1e-3 for a in ARG.split(',')]:
    field,s=setup_move(T,plain=True); Es,X,xc=field(0.5*T); M=maps(Es,X,xc,['par2D','scal','vecX','vecY']); M['prod']=prod_map(Es,X,xc)
    r={k_:(round(ratio(v),3),round(v.max()/NORM[k_],3)) for k_,v in M.items()}
    # line-focus offset of the x axis alone at this T (closed form, production calibration: 2.59 zR at 4.93 ms)
    out[f'{T*1e6:.0f}']=r; print(f'T={T*1e3:.2f} ms  offset {2.59*4.93e-3/T:.2f} zR', r, flush=True)
json.dump(out,open('plainscan_%s.json'%ARG.replace(',','_'),'w'),indent=1)
