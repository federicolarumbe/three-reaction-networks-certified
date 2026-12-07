import sympy as sp, json, sys, itertools, random
from fractions import Fraction as Fr
from l1 import l1_planar
S=sp.symbols('X Y Z',positive=True)
def canon(R):
    best=None
    for p in itertools.permutations(range(3)):
        key=tuple(sorted(tuple(tuple(c[p[i]] for i in range(3)) for c in r) for r in R))
        if best is None or key<best: best=key
    return best
def analyze(o, tries=4, seed=1):
    R=o['R']; v=o['v']; w=o['w']
    Ysrc=[r[0] for r in R]; G=[[r[1][i]-r[0][i] for i in range(3)] for r in R]
    M=[[sum(G[k][i]*v[k]*Ysrc[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
    d=[M[i][i] for i in range(3)]
    rnd=random.Random(seed); res=[]
    s=max(i for i in range(3) if w[i]!=0); keep=[i for i in range(3) if i!=s]
    for _ in range(40):
        if len(res)>=tries: break
        # pick h>0 with d.h=0 : choose two coords, solve third (one with d!=0)
        j=next(i for i in range(3) if d[i]!=0)
        h=[Fr(rnd.randint(1,30),rnd.randint(1,30)) for _ in range(3)]
        h[j]=Fr(0); h[j]=-sum(d[i]*h[i] for i in range(3))/d[j]
        if h[j]<=0: continue
        x0=[1/hh for hh in h]
        k=[Fr(v[r])/sp.prod([x0[i]**Ysrc[r][i] for i in range(3)]) for r in range(3)]
        rates=[sp.Rational(k[r].numerator,k[r].denominator)*sp.prod([S[i]**Ysrc[r][i] for i in range(3)]) for r in range(3)]
        F=[sum(G[r][i]*rates[r] for r in range(3)) for i in range(3)]
        C=sum(w[i]*sp.Rational(x0[i].numerator,x0[i].denominator) for i in range(3))
        sub={S[s]:(C-sum(w[i]*S[i] for i in keep))/w[s]}
        F2=[sp.expand(F[i].subs(sub)) for i in keep]
        eq={S[keep[0]]:sp.Rational(x0[keep[0]].numerator,x0[keep[0]].denominator),S[keep[1]]:sp.Rational(x0[keep[1]].numerator,x0[keep[1]].denominator)}
        J=sp.Matrix(F2).jacobian([S[i] for i in keep]).subs(eq)
        if J.det()<=0: continue
        A,om=l1_planar(F2,(S[keep[0]],S[keep[1]]),eq)
        res.append((float(A),[str(x) for x in x0]))
    return res
if __name__=='__main__':
    data=json.load(open(sys.argv[1])); onlynon=len(sys.argv)>2
    seen=set()
    for o in data:
        if onlynon and o['inherited_from_deleting']: continue
        c=canon(o['R'])
        if c in seen: continue
        seen.add(c)
        r=analyze(o)
        print(o['R'],'inh',o['inherited_from_deleting'],'l1 samples',[f'{a:.3g}' for a,_ in r],flush=True)
