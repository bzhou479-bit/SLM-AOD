import numpy as np
def nice_ticks(lo,hi,n=5):
    span=hi-lo; step=10**np.floor(np.log10(span/n)); 
    for m in (1,2,2.5,5,10):
        if span/(m*step)<=n: step*=m; break
    t=np.arange(np.ceil(lo/step)*step, hi+1e-9, step); return t
def fmt(v): 
    s=('%.2f'%v).rstrip('0').rstrip('.'); return '0' if s in('-0','') else s
def fig(panels, legend, title, W=820, H=330):
    np_=len(panels); pw=(W-40)/np_; out=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="Helvetica,Arial,sans-serif" font-size="11"><rect width="{W}" height="{H}" fill="#fff"/>',
        f'<text x="{W/2}" y="18" text-anchor="middle" font-size="13" fill="#222">{title}</text>']
    for i,p in enumerate(panels):
        x0=20+i*pw+52; x1=20+(i+1)*pw-14; y0=46; y1=H-92
        (xa,xb),(ya,yb)=p['xlim'],p['ylim']
        X=lambda v:x0+(v-xa)/(xb-xa)*(x1-x0); Y=lambda v:y1-(v-ya)/(yb-ya)*(y1-y0)
        out.append(f'<text x="{(x0+x1)/2}" y="38" text-anchor="middle" fill="#222">{p["title"]}</text>')
        for t in nice_ticks(ya,yb):
            out.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(t):.1f}" y2="{Y(t):.1f}" stroke="#e7e7e7"/><text x="{x0-5}" y="{Y(t)+4:.1f}" text-anchor="end" fill="#555">{fmt(t)}</text>')
        for t in nice_ticks(xa,xb):
            out.append(f'<line x1="{X(t):.1f}" x2="{X(t):.1f}" y1="{y1}" y2="{y1+4}" stroke="#c2c2c2"/><text x="{X(t):.1f}" y="{y1+16}" text-anchor="middle" fill="#555">{fmt(t)}</text>')
        out.append(f'<line x1="{x0}" x2="{x1}" y1="{y1}" y2="{y1}" stroke="#c2c2c2"/><line x1="{x0}" x2="{x0}" y1="{y0}" y2="{y1}" stroke="#c2c2c2"/>')
        out.append(f'<text x="{(x0+x1)/2}" y="{y1+32}" text-anchor="middle" fill="#333">{p["xlabel"]}</text>')
        out.append(f'<text transform="translate({x0-38},{(y0+y1)/2}) rotate(-90)" text-anchor="middle" fill="#333">{p["ylabel"]}</text>')
        for hl in p.get('hlines',[]):
            h,c=hl[0],hl[1]
            if not (ya<=h<=yb): continue
            out.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(h):.1f}" y2="{Y(h):.1f}" stroke="{c}" stroke-dasharray="4 3"/>')
            if len(hl)>2: out.append(f'<text x="{x1-3}" y="{Y(h)-4:.1f}" text-anchor="end" font-size="10" fill="#444">{hl[2]}</text>')
        for vl in p.get('vlines',[]):
            v,c=vl[0],vl[1]
            out.append(f'<line x1="{X(v):.1f}" x2="{X(v):.1f}" y1="{y0}" y2="{y1}" stroke="{c}" stroke-width="1.2" stroke-dasharray="2 3"/>')
        for s in p['series']:
            xs,ys=np.asarray(s['x'],float),np.asarray(s['y'],float)
            k=(xs>=xa)&(xs<=xb); xs,ys=xs[k],ys[k]
            over=np.where(ys>yb)[0]
            if len(over): xs,ys=xs[:over[0]+1],ys[:over[0]+1]
            ys=np.clip(ys,ya,yb)
            pts=' '.join(f'{X(a):.1f},{Y(b):.1f}' for a,b in zip(xs,ys))
            dash=' stroke-dasharray="5 3"' if s.get('dash') else ''
            out.append(f'<polyline points="{pts}" fill="none" stroke="{s["c"]}" stroke-width="2"{dash}/>')
            if s.get('mk'):
                for a,b in zip(xs[::s.get('every',1)],ys[::s.get('every',1)]):
                    out.append(f'<circle cx="{X(a):.1f}" cy="{Y(b):.1f}" r="3" fill="{s["c"]}" stroke="#fff" stroke-width="1"/>')
    # legend
    lx=40; ly=H-30
    for lab,c,dash in legend:
        d=' stroke-dasharray="5 3"' if dash else ''
        out.append(f'<line x1="{lx}" x2="{lx+22}" y1="{ly}" y2="{ly}" stroke="{c}" stroke-width="2.5"{d}/><text x="{lx+28}" y="{ly+4}" fill="#333">{lab}</text>')
        lx+=34+6.2*len(lab)
        if lx>W-180: lx=40; ly+=18
    out.append('</svg>'); return '\n'.join(out)
