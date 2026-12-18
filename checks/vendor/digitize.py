import numpy as np, json
from PIL import Image
im=np.array(Image.open('binary0.png').convert('RGB')).astype(float)
cols={'4':(31,119,180),'6':(255,127,14),'8':(44,160,44),'16':(214,39,40),'32':(148,103,189)}
gx=lambda c:(c-103)/(442/250); yv=lambda r:100-(r-84)/(293/80)
out={}
for k,rgb in cols.items():
    d=np.sqrt(((im-np.array(rgb))**2).sum(2)); m=d<60
    m[:,:82]=False; m[:,575:]=False; m[:60,:]=False; m[426:,:]=False
    m[300:425,82:200]=False   # legend box
    G=[];Y=[]
    for c in range(82,575):
        r=np.nonzero(m[:,c])[0]
        if len(r): G.append(gx(c)); Y.append(yv(r.mean()))
    G=np.array(G);Y=np.array(Y); ok=(G>=-0.5)&(G<=255.5)
    out[k]=dict(g=G[ok].tolist(),eta=Y[ok].tolist())
    gi=np.arange(0,256,5); yi=np.interp(gi,G[ok],Y[ok])
    print(k,'px: n=%d, min %.1f%% at g=%.0f, max(g>150) %.1f%% at g=%.0f'%(ok.sum(),Y[ok].min(),G[ok][np.argmin(Y[ok])],Y[ok][G[ok]>150].max(),G[ok][G[ok]>150][np.argmax(Y[ok][G[ok]>150])]))
json.dump(out,open('binary0_digitized.json','w'))
