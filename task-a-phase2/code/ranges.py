import json, cvxpy as cp, numpy as np, sys
from age import terms
def age_set(n,r,objective):
    th=[cp.Variable() for _ in range(4)]
    T=terms(n,r,*th); mons=sorted(T); f={m:-T[m] for m in mons}
    cons=[]; alloc={}
    for b in mons:
        c={a:cp.Variable(nonneg=True) for a in mons if a!=b}; nu={a:cp.Variable(nonneg=True) for a in mons if a!=b}; cb=cp.Variable()
        alloc[b]=(c,nu,cb)
        cons+=[sum(nu[a]*(a[0]-b[0]) for a in c)==0, sum(nu[a]*(a[1]-b[1]) for a in c)==0,
               cp.sum([cp.rel_entr(nu[a],c[a]) for a in c])-sum(nu[a] for a in c)<=cb]
    for m in mons: cons.append(f[m]>=sum(alloc[b][0][m] for b in mons if b!=m)+alloc[m][2])
    cons+=[cp.abs(t)<=50 for t in th]
    pr=cp.Problem(objective(th),cons); pr.solve(solver='CLARABEL')
    return pr.status,[float(t.value) for t in th] if th[0].value is not None else None
for case,N in [(sys.argv[1],json.loads(sys.argv[2]))]:
    n={'case':case,'N':N}
    for i,name in enumerate(['a','Bt','p','Qt']):
        lo=age_set(n,0,lambda th:cp.Minimize(th[i])); hi=age_set(n,0,lambda th:cp.Maximize(th[i]))
        print(name,lo[0],lo[1] and round(lo[1][i],4),hi[1] and round(hi[1][i],4))
