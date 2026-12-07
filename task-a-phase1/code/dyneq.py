import itertools, pickle
from fractions import Fraction
from math import gcd
import sympy as sp
def norm(v):
    g=0
    for a in v: g=gcd(g,abs(a))
    return tuple(a//g for a in v)
def in_cone(u,S):
    if all(a==0 for a in u): return True
    for r in range(1,min(3,len(S))+1):
        for T in itertools.combinations(S,r):
            A=sp.Matrix([list(t) for t in T]).T
            if A.rank()<r: continue
            sol=None
            try:
                c,params=A.gauss_jordan_solve(sp.Matrix(u))
                if params.shape[0]==0 and all(ci>=0 for ci in c): return True
            except ValueError: pass
    return False
def cone_canon(vs):
    S=sorted(set(norm(v) for v in vs))
    changed=True
    while changed:
        changed=False
        for s in S:
            rest=[t for t in S if t!=s]
            if rest and in_cone(s,rest):
                S=rest; changed=True; break
    return tuple(sorted(S))
perms=list(itertools.permutations(range(3)))
def permc(c,p):
    out=[0]*3
    for i in range(3): out[p[i]]=c[i]
    return tuple(out)
cache={}
def dyn_canon(net):
    best=None
    for p in perms:
        bys={}
        for a,b in net:
            a2,b2=permc(a,p),permc(b,p)
            bys.setdefault(a2,[]).append(tuple(b2[i]-a2[i] for i in range(3)))
        key=[]
        for s in sorted(bys):
            vs=tuple(sorted(bys[s]))
            if vs not in cache: cache[vs]=cone_canon(vs)
            key.append((s,cache[vs]))
        key=tuple(key)
        if best is None or key<best: best=key
    return best
if __name__=='__main__':
    import numpy as np
    from hopf_lib import Mmat
    nets=pickle.load(open('nets343.pkl','rb'))
    allc=set(); nd=set()
    for n in nets:
        c=dyn_canon(n); allc.add(c)
        M,k=Mmat(n)
        if round(np.linalg.det(M))!=0: nd.add(c)
    print('classes all',len(allc),'nondegenerate',len(nd))
