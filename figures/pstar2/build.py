import os, json
H=os.path.dirname(os.path.abspath(__file__))
p=json.load(open(os.path.join(H,'pdata.json')))
PD=dict(d=round(p['d'],3),beta=p['beta'],M=p['Mpost'],taus=[round(t,4) for t in p['taus']],rows=[])
for r in p['rows']:
    PD['rows'].append(dict(T=r['T'],s=round(r['s'],2),C=[round(v,5) for v in r['C']],P=[round(a+b,6) for a,b in zip(r['V'],r['A'])],V=[round(v,6) for v in r['V']],
        xh=[round(v,4) for v in r['xh']],zh=[round(v,4) for v in r['zh']],dl=[round(v,6) for v in r['dl']],D=round(r['Dtrue'],1),w=round(r['walk'],3),wP=round(r['walkP'],3)))
open(os.path.join(H,'pd.js'),'w').write('const PD='+json.dumps(PD,separators=(',',':'))+';')
body=open(os.path.join(H,'body.html')).read().replace('__PD__',open(os.path.join(H,'pd.js')).read())
html='<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Virtual pivot P* vs move time (912 nm setup)</title></head><body>'+body+'</body></html>'
open(os.path.join(H,'pstar_vs_T_912nm.html'),'w').write(html); print('ok',len(html))
