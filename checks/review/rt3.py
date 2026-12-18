import numpy as np
from rt import *
from rt2 import L3,zst
f4=600.0
print(" theta_P*(mrad)  chief exit angle after L3 (mrad)  BFP shift = f4*angle (mm)")
for th in [0.02,0.05,0.10,0.145,0.18,0.207]:
    d=np.array([np.sin(th),0,np.cos(th)])
    P,D=trace(L3,np.array([[0,0,zst]])-2*d,d[None,:])
    print("   %5.0f            %+7.3f                         %+6.2f"%(th*1e3,D[0,0]*1e3,f4*D[0,0]))
