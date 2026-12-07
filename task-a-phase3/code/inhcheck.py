"""For candidates marked inherited: is the Hopf of some planar deletion nondegenerate? If every planar deletion with AH
has l1 identically 0 (sampled), the (3,3,2) network's Hopf is not truly inherited; then check its own l1."""
import sympy as sp, json, sys, random
from fractions import Fraction as Fr
from l1 import l1_planar
from l1check import canon, analyze
P=sp.symbols('p q',positive=True)
def planar_l1(R,v,keep,tries=3,seed=2):
    Y=[[r[0][i] for i in keep] for r in R]; G=[[r[1][i]-r[0][i] for i in keep] for r in R]
    M=[[sum(G[k][i]*v[k]*Y[k][j] for k in range(3)) for j in range(2)] for i in range(2)]
    rnd=random.Random(seed); out=[]
    for _ in range(30):
        if len(out)>=tries: break
        h1=Fr(rnd.randint(1,20),rnd.randint(1,20)); h2=-M[0][0]*h1/M[1][1]
        if h2<=0: continue
        x0=[1/h1,1/h2]
        rates=[sp.Rational(v[k])/sp.prod([sp.Rational(x0[i].numerator,x0[i].denominator)**Y[k][i] for i in range(2)])*sp.prod([P[i]**Y[k][i] for i in range(2)]) for k in range(3)]
        F=[sum(G[k][i]*rates[k] for k in range(3)) for i in range(2)]
        eq={P[i]:sp.Rational(x0[i].numerator,x0[i].denominator) for i in range(2)}
        A,_=l1_planar(F,P,eq); out.append(float(A))
    return out
data=json.load(open(sys.argv[1])); seen=set(); found=[]
for o in data:
    if not o['inherited_from_deleting']: continue
    c=canon(o['R'])
    if c in seen: continue
    seen.add(c)
    nondeg=False
    for s in o['inherited_from_deleting']:
        keep=[i for i in range(3) if i!=s]
        l=planar_l1(o['R'],o['v'],keep)
        if any(abs(x)>1e-12 for x in l): nondeg=True; break
    if not nondeg:
        own=analyze(o,tries=3)
        print('ONLY-DEGENERATE-PARENT',o['R'],'own l1',[f'{a:.3g}' for a,_ in own],flush=True)
        found.append((o,own))
print('classes checked',len(seen),'with only degenerate parents',len(found))
