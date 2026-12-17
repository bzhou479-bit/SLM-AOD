import numpy as np
c=2.99792458e8; hb=1.054571817e-34; kB=1.380649e-23
lam=912e-9; w=2*np.pi*c/lam
lines=[(894.593e-9,2*np.pi*4.575e6,1/3),(852.347e-9,2*np.pi*5.234e6,2/3)]
def U_per_I(): 
    return sum(-wt*3*np.pi*c**2/(2*(2*np.pi*c/l0)**3)*(G/(2*np.pi*c/l0-w)+G/(2*np.pi*c/l0+w)) for l0,G,wt in lines)
def sc_per_I():
    return sum(wt*3*np.pi*c**2/(2*hb*(2*np.pi*c/l0)**3)*(w/(2*np.pi*c/l0))**3*(G/(2*np.pi*c/l0-w)+G/(2*np.pi*c/l0+w))**2 for l0,G,wt in lines)
w0=0.70e-6
a=U_per_I(); s=sc_per_I()
for UmK in (1.0,1.7,3.0):
    U=UmK*1e-3*kB; I=U/abs(a); P=I*np.pi*w0**2/2
    print("depth %.1f mK: power per trap at the atoms %.2f mW, peak I %.2e W/cm2, scattering %.0f /s"%(UmK,P*1e3,I*1e-4,s*I))
# light delivered to the SLM for N traps: objective transmission 0.8, relay 0.9, SLM eta_min 0.2 at the ends feedforward, ideal-depth fraction
for N,UmK,depthfrac,eta in ((1,1.7,0.30,0.20),(33,1.7,0.30,0.20),(33,1.0,0.45,0.27)):
    U=UmK*1e-3*kB; P=U/abs(a)*np.pi*w0**2/2
    Patoms=N*P/depthfrac     # power to keep the depth at the weakest instant
    Pslm=Patoms/0.8/0.9/eta  # light that must hit the SLM
    area=np.pi*(1e-3)**2/2   # 2 mm 1/e^2 diameter, peak intensity
    print("N=%d, %.1f mK, trap fraction %.2f, eta %.2f: %.0f mW at atoms, %.2f W on SLM, peak %.0f W/cm2 parked"%(N,UmK,depthfrac,eta,Patoms*1e3,Pslm,Pslm/area*1e-4))
