import numpy as np
from scipy.integrate import solve_ivp
ue,ve=np.sqrt(2),4*np.sqrt(2)
for r in [1e-4,1e-3,1e-2,0.05,0.1,0.3,1,3]:
    f=lambda t,z: [-(2*z[0]**2-z[0]*z[1]+4), -r*(3*z[0]**2-z[0]*z[1]+2)]
    ev=lambda t,z: min(z[0],z[1])-1e-6; ev.terminal=True
    big=lambda t,z: max(z[0],z[1])-1e6; big.terminal=True
    res=[]
    for eps in (1e-4,1e-3,1e-2,0.1):
        s=solve_ivp(f,[0,2e4/ max(r,1e-2)],[ue*(1+eps),ve],rtol=1e-11,atol=1e-14,events=[ev,big],method='LSODA')
        res.append((s.status, s.t[-1].round(2), s.y[0,-1].round(3), s.y[1,-1].round(3)))
    print(r,res,flush=True)
