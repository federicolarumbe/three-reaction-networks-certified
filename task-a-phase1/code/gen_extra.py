import json, pickle, sympy as sp
from fractions import Fraction as F
from math import isqrt, gcd
from hopf_lib import Mmat
from gen_cert import G_poly, exact_l1, H, is_sq, sqrtF
nets=pickle.load(open('nets343.pkl','rb'))
certs=json.load(open('certs.json'))
byi={c['index']:c for c in certs}
todo={6557:'sub',6562:'sub',6568:'sub',8972:'sub',7178:'sub',7296:'sub'}
for i,want in todo.items():
    net=nets[i]; M,k=Mmat(net); G,a2=G_poly(M)
    found=None
    for (fix,var,other) in [(2,1,0),(2,0,1),(0,1,2),(0,2,1),(1,0,2),(1,2,0)]:
        P=sp.Poly(G.subs(H[fix],1),H[var])   # coefficients in H[other]
        cs=P.all_coeffs()
        if len(cs)!=3: continue
        fa,fb,fc=[sp.lambdify(H[other],c) for c in cs]
        for q in range(1,120):
            for p in range(1,600):
                if gcd(p,q)!=1: continue
                t=F(p,q)
                A,B,C=F(sp.Rational(cs[0].subs(H[other],sp.Rational(p,q)))),F(sp.Rational(cs[1].subs(H[other],sp.Rational(p,q)))),F(sp.Rational(cs[2].subs(H[other],sp.Rational(p,q)))) if False else (None,None,None)
                A=F(str(sp.Rational(cs[0].subs(H[other],sp.Rational(p,q)))));B=F(str(sp.Rational(cs[1].subs(H[other],sp.Rational(p,q)))));C=F(str(sp.Rational(cs[2].subs(H[other],sp.Rational(p,q)))))
                if A==0: continue
                D=B*B-4*A*C
                if D<0 or not is_sq(D): continue
                for sgn in (1,-1):
                    r=(-B+sgn*sqrtF(D))/(2*A)
                    if r<=0: continue
                    hh=[None]*3; hh[fix]=F(1); hh[var]=r; hh[other]=t
                    sub={H[j]:sp.Rational(hh[j].numerator,hh[j].denominator) for j in range(3)}
                    if not a2.subs(sub)>0: continue
                    grad=[sp.diff(G,v).subs(sub) for v in H]
                    if all(g==0 for g in grad): continue
                    sg,kap,xx=exact_l1(net,k,hh)
                    if {-1:'super',1:'sub'}.get(sg)==want:
                        found={'h':[str(v) for v in hh],'x':[str(v) for v in xx],'kappa':[str(v) for v in kap],'grad_G_h':[str(g) for g in grad],'l1_sign':sg}
                        break
                if found: break
            if found: break
        if found: break
    print(i,want,'found' if found else 'NOT found', found['h'] if found else '',flush=True)
    if found: byi[i]['certs'][want]=found
json.dump(certs,open('certs.json','w'),indent=1)
