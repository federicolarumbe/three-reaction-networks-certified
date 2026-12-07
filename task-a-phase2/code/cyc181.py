import json, numpy as np, sympy as sp
from scipy.integrate import solve_ivp
left=[{'case':c,'N':N} for c,N in json.load(open('left_8.json'))]
U,V=sp.symbols('u v',positive=True)
out=[]
for n in left:
    (c1,c2,c3),(d1,d2,d3)=n['N']; case=n['case']
    flagged=[]
    for r in np.logspace(-3,3,13):
        s=(lambda u,v: v) if case=='9' else (lambda u,v:1.0)
        f=lambda t,z: [-(c1*z[0]**2+c2*z[0]*z[1]+c3*s(*z)), -r*(d1*z[0]**2+d2*z[0]*z[1]+d3*s(*z))]
        # equilibrium
        sol=sp.solve([c1*U**2+c2*U*V+c3*(V if case=='9' else 1), d1*U**2+d2*U*V+d3*(V if case=='9' else 1)],[U,V],dict=True)
        eqs=[(float(e[U]),float(e[V])) for e in sol if e[U].is_positive and e[V].is_positive]
        if len(eqs)!=1: flagged.append(('eq',r,len(eqs))); continue
        ue,ve=eqs[0]
        ev=lambda t,z: min(z[0],z[1])-1e-9*ue; ev.terminal=True
        big=lambda t,z: max(z[0]/ue,z[1]/ve)-1e8; big.terminal=True
        for eps in (1e-3,1e-2,1e-1,0.5):
            s0=solve_ivp(f,[0,2e4],[ue*(1+eps),ve],rtol=1e-10,atol=1e-14,events=[ev,big],method='LSODA')
            if s0.status==0:   # ran full time without leaving: candidate cycle
                flagged.append(('stay',r,eps))
    out.append((case,n['N'],flagged))
    print(case,n['N'],flagged[:5],flush=True)
json.dump(out,open('cyc181.json','w')); print('flagged',sum(1 for o in out if o[2]))
