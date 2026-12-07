import json, numpy as np
from scipy.optimize import minimize
left=json.load(open('left910.json'))
th=np.linspace(0.002,np.pi/2-0.002,300); rs=np.logspace(-5,5,300)
T,R=np.meshgrid(th,rs); U=R*np.cos(T); V=R*np.sin(T)
def Pfun(par,n,r):
    a,b,p,q=par
    (c1,c2,c3),(d1,d2,d3)=n['N']
    if n['case']=='9':
        terms={(0,2):a*c3,(1,1):d3*r*(b+1),(1,2):-a+c3*p+d3*q*r-1,(2,1):a*c1+b*d2*r+2*c1+d2*r,(2,2):d2*q*r-p,(3,0):b*d1*r,(3,1):c1*p+d1*q*r}
    else:
        terms={(0,1):a*c3,(1,0):b*d3*r,(1,1):c3*p+d3*q*r,(1,2):-a-1,(2,1):a*c1+b*d2*r+2*c1+d2*r,(2,2):d2*q*r-p,(3,0):b*d1*r,(3,1):c1*p+d1*q*r}
    P=sum(cf*U**i*V**j for (i,j),cf in terms.items())
    scale=sum(U**i*V**j for (i,j) in terms)
    return np.max(P/scale)
import sys
sel=[int(s) for s in sys.argv[1:]]
for k in sel:
    n=left[k]
    row=[]
    for r in [1e-3,1e-2,0.1,0.5,1,2,5,10,100,1000]:
        best=min((minimize(Pfun,np.random.default_rng(s).normal(size=4),args=(n,r),method='Nelder-Mead',options={'maxiter':3000}) for s in range(12)),key=lambda z:z.fun)
        row.append('%g:%s'%(r,'ok' if best.fun<0 else 'X%.1e'%best.fun))
    print(n['case'],n['N'],' '.join(row),flush=True)
