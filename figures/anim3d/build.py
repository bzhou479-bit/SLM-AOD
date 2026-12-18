"""Assemble the two pages from the anim_*.json data: the interactive hologram widget (all moves) and the
beam-sweep animation (one move, default 387 us). Usage: python build.py [sweep_T_us]"""
import os, sys, json, glob
H=os.path.dirname(os.path.abspath(__file__)); A={}
for f in sorted(glob.glob(os.path.join(H,'anim_*.json'))): A.update(json.load(open(f)))
HEAD='''<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>SLM hologram and 3D trap for the 912 nm setup move</title>
<style>:root{--text-primary:#1a1a1a;--text-secondary:#666;--bg-neutral:#f2f2f0;--radius:8px}
@media (prefers-color-scheme:dark){:root{--text-primary:#efefef;--text-secondary:#9c9c9c;--bg-neutral:#262624}body{background:#191919}}
body{font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Helvetica,Arial,sans-serif;margin:14px;color:var(--text-primary);max-width:820px}
.sr-only{position:absolute;left:-9999px}input[type=range]{accent-color:#1D9E75}
.card{background:var(--bg-neutral);border-radius:var(--radius);padding:8px 12px}.cl{font-size:12px;color:var(--text-secondary)}.cv{font-size:17px;font-weight:500}
.cap{font-size:12px;color:var(--text-secondary);margin:0 0 4px}.sub{font-size:12px;color:var(--text-secondary);margin:4px 0 0}.lg{display:flex;align-items:center;gap:4px}
#mv button{font:inherit;font-size:13px;padding:6px 10px;border-radius:6px;border:1px solid #c2c2c2;background:transparent;color:var(--text-primary);cursor:pointer}
#mv button[aria-pressed=true]{background:#1D9E75;border-color:#1D9E75;color:#fff}</style></head><body>
'''
body=open(os.path.join(H,'holo_body.html')).read().replace('__DATA__','const A='+json.dumps(A,separators=(',',':'))+';')
open(os.path.join(H,'hologram_3d_trap_912nm.html'),'w').write(HEAD+body+'</body></html>')
k=sys.argv[1] if len(sys.argv)>1 else '387'; V=A[k]
js=open(os.path.join(H,'sweep_body.js')).read()
pre='<!DOCTYPE html><html><head><meta charset="utf-8"><title>AOD beam sweep on SLM (912 nm setup)</title><style>html,body{margin:0;background:#fff}canvas{display:block;width:100%;height:auto}</style></head><body><canvas id="c" width="1920" height="1080"></canvas><script>\nconst V='+json.dumps(V,separators=(',',':'))+';\n'
open(os.path.join(H,'stage.html'),'w').write(pre+js+'\nrender(0);\n</script></body></html>')
loop="(function(){let t0=null;function loop(ts){if(t0===null)t0=ts;const t=((ts-t0)/1000)%(T_TOTAL+1.5);render(Math.min(t,T_TOTAL));requestAnimationFrame(loop);}requestAnimationFrame(loop);})();"
open(os.path.join(H,'AOD_beam_sweep_on_SLM_912nm.html'),'w').write(pre+js+'\nrender(0);\n'+loop+'\n</script></body></html>')
print('built',list(A),'sweep',k)
