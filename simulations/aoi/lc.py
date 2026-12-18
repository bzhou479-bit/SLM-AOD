import numpy as np
# Uniaxial PA-LC, uniform tilt psi (from substrate plane) -- double pass reflective cell.
no,ne=1.50,1.70
def kz_e(kx,ky,nd,down=True):
    # e-wave kz from k.eps.k = no^2 ne^2 (k0=1), eps = no^2 I + (ne^2-no^2) n n
    eps=no**2*np.eye(3)+(ne**2-no**2)*np.outer(nd,nd)
    a=eps[2,2]; b=2*(kx*eps[0,2]+ky*eps[1,2]); c=kx*kx*eps[0,0]+2*kx*ky*eps[0,1]+ky*ky*eps[1,1]-no**2*ne**2
    r=np.roots([a,b,c]); r=np.real(r)
    return r.max() if down else r.min()
def phase(thx,thy,psi,director="x",pretilt=np.deg2rad(2)):
    # incidence direction in air; transverse k preserved
    kx,ky=np.sin(thx),np.sin(thy)
    if director=="x": nd=np.array([np.cos(psi),0,np.sin(psi)])
    else: nd=np.array([0,np.cos(psi),np.sin(psi)])
    kd=kz_e(kx,ky,nd,True)
    ku=kz_e(kx,ky,nd,False)   # reflected: same transverse k (specular), kz negative
    return kd-ku   # optical path per unit thickness (both passes), in units of k0
def stroke(thx,thy,director,psimin=np.deg2rad(2),psimax=np.deg2rad(80)):
    return phase(thx,thy,psimin,director)-phase(thx,thy,psimax,director)
def pol_rot(thx,thy,psi,director):
    # angle between e-mode transverse D and director's transverse direction (inside LC, small-angle refraction)
    n_avg=1.6; k=np.array([np.sin(thx)/n_avg,np.sin(thy)/n_avg,0]); k[2]=np.sqrt(1-k[0]**2-k[1]**2)
    nd=np.array([np.cos(psi),0,np.sin(psi)]) if director=="x" else np.array([0,np.cos(psi),np.sin(psi)])
    D=nd-np.dot(nd,k)*k; Dt=D[:2]/np.linalg.norm(D[:2]); ref=np.array([1,0]) if director=="x" else np.array([0,1])
    return np.arccos(min(1,abs(Dt@ref)))
