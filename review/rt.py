"""Real 3D ray trace of a cemented doublet with the stop at its front focal plane
(T2 L3: collimated 2 mm beam at angle theta through the virtual pivot P*).
Finds tangential (x, scan plane) and sagittal (y) best foci vs field angle."""
import numpy as np
def sell(B,C,lam):
    l2=lam**2; return np.sqrt(1+sum(b*l2/(l2-c) for b,c in zip(B,C)))
LAM=0.912
NLAK22=sell([1.14229781,0.535138441,1.04088385],[0.00585778594,0.0198546147,100.834017],LAM)
NSF6HT=sell([1.77931763,0.338149866,2.08734474],[0.0133714182,0.0617533621,174.01759],LAM)
def doublet(R1,R2,R3,t1,t2,n1,n2,scale=1.0):
    return [(0.0,R1*scale,n1),(t1*scale,R2*scale,n2),((t1+t2)*scale,R3*scale,1.0)]
def trace(surfs,P,D):
    n0=1.0
    for zv,R,n1 in surfs:
        c=np.array([0,0,zv+R])          # sphere center
        oc=P-c; b=np.sum(D*oc,1); cc=np.sum(oc*oc,1)-R*R
        disc=b*b-cc; t=-b-np.sign(R)*np.sqrt(disc)
        P=P+t[:,None]*D
        N=(P-c)/R; N=N*np.sign(-N[:,2:3]+1e-30)*-1 if False else N
        N=N/np.linalg.norm(N,axis=1)[:,None]
        N=np.where((np.sum(N*D,1)<0)[:,None],N,-N)   # normal facing incoming ray
        mu=n0/n1; ci=-np.sum(N*D,1); k=1-mu**2*(1-ci**2)
        D=mu*D+(mu*ci-np.sqrt(k))[:,None]*N; D/=np.linalg.norm(D,axis=1)[:,None]; n0=n1
    return P,D
def efl(surfs):
    h=1e-3; P=np.array([[0,h,-10.0]]); D=np.array([[0,0,1.0]])
    P,D=trace(surfs,P,D); return -h/D[0,1]*1.0, P,D
def foci(surfs,zstop,theta,r=1.0,n=41):
    """collimated beam radius r (mm) at angle theta (rad) whose chief ray passes x=0 at z=zstop.
    returns tangential and sagittal focus positions along z (mm) and the chief-ray height there."""
    d=np.array([np.sin(theta),0,np.cos(theta)])
    out={}
    for fan,ax in (('t',0),('s',1)):
        u=np.linspace(-r,r,n); P0=np.zeros((n,3)); P0[:,ax]=u
        # offset perpendicular to the ray in the stop plane (beam cross-section)
        if ax==0: P0[:,0]=u*np.cos(theta); P0[:,2]=-u*np.sin(theta)
        P0[:,2]+=zstop; D0=np.tile(d,(n,1))
        P0=P0-D0*2.0  # start a bit before
        P,D=trace(surfs,P0,D0)
        # chief ray = middle; transverse coordinate across the fan relative to chief ray
        zs=np.linspace(P[:,2].max()+20,P[:,2].max()+200,20001)
        best=None
        for zz in [zs]:
            t=(zz[:,None]-P[None,:,2])/D[None,:,2]
            X=P[None,:,ax]+t*D[None,:,ax]
            if ax==0:
                Xc=X[:,n//2:n//2+1]; spread=np.std(X-Xc,axis=1)
            else:
                spread=np.std(X,axis=1)
            i=np.argmin(spread); best=zz[i]
        out[fan]=best
    # chief ray height at the tangential focus
    P,D=trace(surfs,np.array([[0,0,zstop]])-2*d,d[None,:])
    t=(out['t']-P[0,2])/D[0,2]; out['h']=P[0,0]+t*D[0,0]
    return out
if __name__=="__main__":
    print("n(912): N-LAK22 %.4f N-SF6HT %.4f"%(NLAK22,NSF6HT))
    for t2 in (2.0,3.0,4.0):
        L=doublet(65.8,-56.0,-280.6,13.0,t2,NLAK22,NSF6HT)
        f,P,D=efl(L); print("tc2=%.1f EFL=%.2f"%(t2,f))
