import json, numpy as np, cvxpy as cp, sys, itertools
from fractions import Fraction as F
left=json.load(open('left910.json'))
def terms(n,r,a,Bt,p,Qt):
    (c1,c2,c3),(d1,d2,d3)=n['N']
    if n['case']=='9':
        return {(0,2):a*c3,(1,1):d3*(Bt+r),(1,2):-a+c3*p+d3*Qt-1,(2,1):a*c1+d2*(Bt+r)+2*c1,(2,2):d2*Qt-p,(3,0):d1*Bt,(3,1):c1*p+d1*Qt}
    return {(0,1):a*c3,(1,0):d3*Bt,(1,1):c3*p+d3*Qt,(1,2):-a-1,(2,1):a*c1+d2*(Bt+r)+2*c1,(2,2):d2*Qt-p,(3,0):d1*Bt,(3,1):c1*p+d1*Qt}
def age_solve(n,r,fix=None):
    th=[cp.Variable() for _ in range(4)]
    T=terms(n,r,*th); mons=sorted(T)
    f={m:-T[m] for m in mons}   # want f>=0
    cons=[]; obj=0
    alloc={}
    for b in mons:
        c={a:cp.Variable(nonneg=True) for a in mons if a!=b}
        nu={a:cp.Variable(nonneg=True) for a in mons if a!=b}
        cb=cp.Variable()
        alloc[b]=(c,nu,cb)
        cons.append(sum(nu[a]*(a[0]-b[0]) for a in c)==0)
        cons.append(sum(nu[a]*(a[1]-b[1]) for a in c)==0)
        cons.append(cp.sum([cp.rel_entr(nu[a],c[a]) for a in c])-sum(nu[a] for a in c)<=cb)
    slack={m:cp.Variable(nonneg=True) for m in mons}
    for m in mons:
        cons.append(f[m]==sum(alloc[b][0][m] for b in mons if b!=m)+alloc[m][2]+slack[m])
    eps=cp.Variable()
    # strictness proxy: total slack on vertex monomials
    cons+= [eps<=sum(slack.values()), eps<=1]+[cp.abs(t)<=50 for t in th]
    if fix: cons+=[th[i]==fix[i] for i in range(4)]
    pr=cp.Problem(cp.Maximize(eps),cons)
    try: pr.solve(solver='CLARABEL')
    except Exception as e: return None
    if th[0].value is None: return None
    return float(eps.value),[float(t.value) for t in th]
if __name__=='__main__':
    for k in [int(x) for x in sys.argv[1:]]:
        n=left[k]; row=[]
        for r in [0,0.001,1,1000]:
            s=age_solve(n,r); row.append('%g:%s'%(r,('ok%.1e'%s[0] if s[0]>-1e-7 else 'X') if s else 'X'))
        print(k,n['case'],n['N'],' '.join(row),flush=True)
