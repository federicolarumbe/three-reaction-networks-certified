import numpy as np
from scipy.integrate import solve_ivp
def F(t,z,c,s):
    u,v=z
    return [s*(u*u-u*v+v), s*c*(2*u*u-u*v)]
for c in [0.01,0.05,0.1,0.2,0.3,0.5,0.7,0.9,0.99]:
    res=[]
    for r in [0.01,0.1,0.5,1.0,1.9]:
        z0=[2+r,4]
        ev=lambda t,z,c,s: min(z[0],z[1])-1e-9
        ev.terminal=True
        sol=solve_ivp(F,[0,2000],z0,args=(c,-1),rtol=1e-10,atol=1e-12,events=ev,max_step=1)
        u,v=sol.y
        res.append(f"r={r}: t_end={sol.t[-1]:.1f} end=({u[-1]:.3g},{v[-1]:.3g}) status={sol.status}")
    print('c=',c); print('  '+'\n  '.join(res))
