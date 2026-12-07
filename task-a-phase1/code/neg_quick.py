import pickle, sympy as sp, numpy as np, json
from hopf_lib import Mmat
nets=pickle.load(open('nets343.pkl','rb'))
hopf=set(pickle.load(open('h2_nets.pkl','rb')))   # 138 incl. Lotka pair
H=sp.symbols('h0:3')
res={}; stats={}
for i,net in enumerate(nets):
    M,k=Mmat(net)
    Ms=sp.Matrix(M.tolist())
    if Ms.det()==0 or i in hopf: continue
    J=Ms*sp.diag(*H)
    a1=sp.Poly(-J.trace(),*H); a2=sp.Poly(sum(J.extract([p,q],[p,q]).det() for p,q in [(0,1),(0,2),(1,2)]),*H)
    a3=sp.Poly(-J.det(),*H); G=a1*a2-a3
    c2=a2.coeffs() if not a2.is_zero else []
    cG=G.coeffs() if not G.is_zero else []
    if a2.is_zero or all(c<=0 for c in c2): r='C1: a2 <= 0 (no positive coefficients)'
    elif G.is_zero: r='C3: G identically 0 (no transversal crossing)'
    elif all(c>=0 for c in cG) or all(c<=0 for c in cG): r='C2: G has one-signed coefficients'
    else: r=None
    res[i]=r
    stats[r]=stats.get(r,0)+1
print(len(res),stats)
pickle.dump(res,open('neg_quick.pkl','wb'))
