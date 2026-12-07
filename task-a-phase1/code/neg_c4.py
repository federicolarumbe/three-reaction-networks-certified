import pickle, sympy as sp, itertools
from fractions import Fraction as F
from hopf_lib import Mmat
nets=pickle.load(open('nets343.pkl','rb'))
quick=pickle.load(open('neg_quick.pkl','rb'))
H=sp.symbols('h0:3')
def polys(net):
    M,k=Mmat(net); J=sp.Matrix(M.tolist())*sp.diag(*H)
    a1=sp.Poly(-J.trace(),*H); a2=sp.Poly(sum(J.extract([p,q],[p,q]).det() for p,q in [(0,1),(0,2),(1,2)]),*H); a3=sp.Poly(-J.det(),*H)
    return a1,a2,a3,a1*a2-a3
def lp_cert(G,a2,mults):
    # find nonneg lam over multiplier monomials m: G - a2*sum lam_m m has all coeffs >=0
    # constraints: for each monomial mu: c_G[mu] - sum lam_m c_{a2*m}[mu] >= 0 ; lam >= 0
    prods=[(a2*sp.Poly(m,*H)) for m in mults]
    mons=set(G.monoms())
    for p in prods: mons|=set(p.monoms())
    mons=sorted(mons)
    rows=[]  # a.lam <= b
    for mu in mons:
        b=F(int(G.coeff_monomial(mu))); a=[F(int(p.coeff_monomial(mu))) for p in prods]
        rows.append((a,b))
    n=len(mults)
    for j in range(n):
        e=[F(0)]*n; e[j]=F(-1); rows.append((e,F(0)))
    # vertex enumeration
    for T in itertools.combinations(range(len(rows)),n):
        A=sp.Matrix([[x for x in rows[t][0]] for t in T]); b=sp.Matrix([rows[t][1] for t in T])
        if A.det()==0: continue
        lam=[F(str(v)) for v in A.LUsolve(b)]
        if all(sum(a[j]*lam[j] for j in range(n))<=bb for a,bb in rows):
            return lam
    return None
out={}
todo=[i for i,r in quick.items() if r is None]
for i in todo:
    a1,a2,a3,G=polys(nets[i])
    cert=None
    for sgn in (1,-1):
        lam=lp_cert(sgn*G,a2,list(H))
        if lam is not None: cert=(sgn,[str(l) for l in lam]); break
    out[i]=cert
print(len(todo),'certified by C4:',sum(1 for v in out.values() if v))
pickle.dump(out,open('neg_c4.pkl','wb'))
