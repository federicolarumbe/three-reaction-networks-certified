import json, pickle, numpy as np, sympy as sp
from fractions import Fraction as F
from hopf_lib import Mmat, polys
from gen_cert import G_poly, H
from lyap import hopf_points, l1_at
nets=pickle.load(open('nets343.pkl','rb'))
todo={6557:'sub',6562:'sub',6568:'sub',7178:'sub',7296:'sub'}
out={}
for i,want in todo.items():
    net=nets[i]; M,k=Mmat(net); G,a2=G_poly(M)
    _,a2n,_,Gn=polys(M)
    pts=hopf_points(Gn,a2n)
    best=None
    for pt in pts:
        l,_=l1_at(net,k,pt)
        if l is None: continue
        if (want=='sub' and l>0) or (want=='super' and l<0):
            if best is None or abs(l)>abs(best[1]): best=(pt,l)
    pt,l=best
    hnum=[pt[0],pt[1],1.0]
    # fix h2=1 and h0 rational near, solve for h1 exactly
    for var,oth in ((1,0),(0,1)):
        t=sp.Rational(str(F(hnum[oth]).limit_denominator(50)))
        P=sp.Poly(G.subs({H[2]:1,H[oth]:t}),H[var])
        cands=[r for r in sp.roots(P).keys() if r.is_real and r>0]
        cands.sort(key=lambda r:abs(float(r)-hnum[var]))
        if cands:
            r=sp.radsimp(cands[0]); hh=[None]*3; hh[2]=sp.Integer(1); hh[oth]=t; hh[var]=r
            if a2.subs(dict(zip(H,hh)))>0:
                out[i]={'want':want,'h':[str(z) for z in hh],'numeric_l1':l}; break
    print(i,out.get(i),flush=True)
json.dump(out,open('alg_certs.json','w'),indent=1)
