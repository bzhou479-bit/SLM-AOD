"""Fitting helpers for the alignment guide (Notion: "Alignment guide"). Each function takes measured arrays and
returns the quantity to set. Run `python tools.py` for a self-test on synthetic data with realistic noise.
Units: mm, rad, MHz unless noted."""
import numpy as np
from scipy.optimize import curve_fit
from scipy.special import erfc

# A. pivot plane P: beam centroid x(z) at several camera planes for several RF tones; P is where x does not depend on RF
def pivot_plane(z, f, xc):
    """z[nz] camera positions (mm), f[nf] RF (MHz), xc[nz,nf] centroids (mm). Returns z_P (mm) and its 1-sigma."""
    slope=[np.polyfit(f, xc[i], 1)[0] for i in range(len(z))]     # walk per MHz at each plane
    p,cov=np.polyfit(z, slope, 1, cov=True); zP=-p[1]/p[0]
    J=np.array([p[1]/p[0]**2,-1/p[0]]); return zP, float(np.sqrt(J@cov@J))

# B. SLM knife edge: blazed grating on S > S0, flat below; deflected-spot power vs RF for each edge column S0
def knife(f, P):
    """f[n] RF (MHz), P[n] deflected power. Returns f50 (MHz) where the beam centre sits on the edge, and the width."""
    def m(f_,a,b,f0,s): return a+b*0.5*erfc(-(f_-f0)/s)
    p0=[P.min(),P.max()-P.min(),f[np.argmin(abs(P-0.5*(P.min()+P.max())))],0.1*(f.max()-f.min())]
    p,cov=curve_fit(m,f,P,p0=p0); return p[2], p[3], float(np.sqrt(cov[2,2]))
def rf_to_column(S0, f50, lam=912e-6, va=705e3, Mpre=1/6, fc=70.0):
    """Fit the RF->SLM-column map S(f) = S_off + d*tan(th)/(1-tan(th)*tan(b))/cos(b), th = lam*(f-fc)/(va*Mpre).
    Returns dict(d, beta_deg, S_off) and the residual RMS (um). Use the fitted map to build the hologram."""
    def m(f,d,b,S_off):
        th=lam*(f-fc)*1e6/(va*Mpre); t=np.tan(th)
        return S_off+d*t/(1-t*np.tan(b))/np.cos(b)
    p,cov=curve_fit(m,f50,S0,p0=[52.5,np.radians(20),0.3]); r=S0-m(f50,*p)
    return dict(d=p[0],beta_deg=np.degrees(p[1]),S_off=p[2],sig=np.sqrt(np.diag(cov)),rms_um=float(np.std(r)*1e3))

# C. clocking from the same knife edge seen by two Y rows (separated by dy on the SLM)
def clocking(f50_row1, f50_row2, dSdf, dy):
    """f50 of one edge column for rows 1 and 2 (MHz), local map slope dS/df (mm/MHz), row separation on the SLM (mm).
    Returns the SLM clocking (deg); compensate by writing the hologram rotated by the opposite angle."""
    return float(np.degrees(np.arctan((f50_row2-f50_row1)*dSdf/dy)))

# D. phase scale: zeroth-order power of a 0/g binary grating vs gray level g; null = pi
def pi_gray(g, P0):
    """Fit P0 = a*cos^2(pi*g/(2*g_pi)) + c around the null. Returns g_pi (gray level that gives pi)."""
    def m(g_,a,gp,c): return a*np.cos(np.pi*g_/(2*gp))**2+c
    p,_=curve_fit(m,g,P0,p0=[P0.max(),g[np.argmin(P0)],P0.min()]); return p[1]

# F. L3 position: zeroth-order (hologram off) walk on the BFP camera vs RF gives s directly: walk = Mpost*s*theta
def s_from_zeroth(f, xbfp, lam=912e-6, va=705e3, Mpre=1/6, Mpost=6.0):
    th_per_MHz=lam*1e6/(va*Mpre); return float(np.polyfit(f,xbfp,1)[0]/(Mpost*th_per_MHz))

# G. focus of each axis from a z stack: w^2(z) = w0^2 (1 + ((z-z0)/zR)^2)
def focus(z, w):
    def m(z_,w0,z0,zR): return w0**2*(1+((z_-z0)/zR)**2)
    p,cov=curve_fit(m,z,w**2,p0=[w.min(),z[np.argmin(w)],0.3*(z.max()-z.min())]); return p[1], float(np.sqrt(cov[1,1]))

# window centring: find both edges of a pass/fail window and set the middle
def window_centre(x, metric, thr):
    ok=x[metric>=thr]; return float(0.5*(ok.min()+ok.max())), float(ok.min()), float(ok.max())

if __name__=="__main__":
    rng=np.random.default_rng(1)
    # A
    z=np.linspace(-20,20,5); f=np.linspace(55,85,7); th=912e-6*(f-70)*1e6/(705e3/6); zP=0.8
    xc=(z[:,None]-zP)*np.tan(th)[None,:]+rng.normal(0,2e-3,(5,7)); print("A pivot: true 0.80, fit %.3f +- %.3f mm"%pivot_plane(z,f,xc))
    # B
    fg=np.linspace(55,85,301); lam=912e-6; d=52.5; b=np.radians(20); off=0.3
    th=lam*(fg-70)*1e6/(705e3/6); t=np.tan(th); S=off+d*t/(1-t*np.tan(b))/np.cos(b)
    cols=np.linspace(-6,6.5,15); f50=[]
    for c in cols:
        P=0.02+0.5*0.5*erfc(-(S-c)/(1.1/np.sqrt(2)))+rng.normal(0,1e-3,S.size); f50.append(knife(fg,P)[0])
    r=rf_to_column(cols,np.array(f50)); print("B map: d %.2f mm (52.50), beta %.2f deg (20.00), offset %.3f mm (0.300), residual %.2f um"%(r['d'],r['beta_deg'],r['S_off'],r['rms_um']))
    # C
    dSdf=np.gradient(S,fg)[150]; g=0.05; dy=6.8
    print("C clocking: true %.3f deg, fit %.3f deg"%(g,clocking(70.0,70.0+np.tan(np.radians(g))*dy/dSdf+rng.normal(0,0.0005),dSdf,dy)))
    # D
    gg=np.arange(100,180); P0=np.cos(np.pi*gg/(2*142.0))**2+0.002+rng.normal(0,1e-3,gg.size); print("D pi gray level: true 142, fit %.1f"%pi_gray(gg,P0))
    # F
    fz=np.linspace(55,85,7); th=912e-6*(fz-70)*1e6/(705e3/6); print("F s from zeroth order: true 11.20, fit %.2f mm"%s_from_zeroth(fz,6*11.2*th+rng.normal(0,0.005,7)))
    # G
    zz=np.linspace(-200,200,31); wz=4.8*np.sqrt(1+((zz-12)/81)**2)*(1+rng.normal(0,0.01,31)); print("G focus: true 12, fit %.1f +- %.1f um (bench scale)"%focus(zz,wz))
