import os as _os; ROOT=_os.environ.get('SLMAOD_ROOT', _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
s=open(ROOT+'/aodphase/body.js').read()
html='<!DOCTYPE html><html><head><meta charset="utf-8"><title>AOD chirp phase during the move (912 nm setup)</title><style>html,body{margin:0;background:#fff}canvas{display:block;width:100%;height:auto}</style></head><body><canvas id="c" width="1920" height="1080"></canvas><script>\n'+s+'\nrender(0);\n(function(){let t0=null;function loop(ts){if(t0===null)t0=ts;const t=((ts-t0)/1000)%(T_TOTAL+1.5);render(Math.min(t,T_TOTAL));requestAnimationFrame(loop);}requestAnimationFrame(loop);})();\n</script></body></html>'
open(ROOT+'/aodphase/AOD_chirp_phase_912nm.html','w').write(html)
open(ROOT+'/aodphase/stage.html','w').write('<!DOCTYPE html><html><head><meta charset="utf-8"><style>html,body{margin:0;background:#fff}</style></head><body><canvas id="c" width="1920" height="1080"></canvas><script>\n'+s+'\n</script></body></html>')
