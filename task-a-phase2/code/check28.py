import json, sympy as sp
u,v,r=sp.symbols('u v r',positive=True)
p='cases9_10_targets_le5.json'
nets=json.load(open(p))
done=0
for n in nets:
    if not n['status'].startswith('open') and 'exponential Dulac' not in n['status'] and 'Dulac family' not in n['status']: continue
    (c1,c2,c3),(d1,d2,d3)=n['N']; case=n['case']; s=v if case=='9' else 1
    F1=c1*u**2+c2*u*v+c3*s; F2=r*(d1*u**2+d2*u*v+d3*s)
    if (c1,c2,d1,d2)==(1,-1,2,-1) and d3>=0 and (case=='10' or d3<=1):
        B=v**((-2-d3*r)/r) if case=='9' else v**(-2/r); fam='A'
    elif case=='9' and c2==-1 and d2==0 and d3==-1 and c3*d1>=c1:
        S=sp.Rational(c3)+sp.Rational(c1,d1); B=u**-2*sp.exp(u/S-c1*v/(S*d1*r)); fam='B'
    else: raise SystemExit('unmatched %s'%n['N'])
    E=sp.factor(sp.simplify((sp.diff(B*F1,u)+sp.diff(B*F2,v))/B*u*v))
    # negativity: E = -(sum of terms that are nonneg) ; verify -E has a representation: check -E*(denominator) as polynomial in u,v,r with u,v,r>0 is a sum of nonneg terms after completing (2u-v)^2 or the quadratic in u
    negE=sp.expand(-E)
    if fam=='A':
        rest=sp.expand(negE - u*(2*u-v)**2)
        ok=all(cf>0 for cf in sp.Poly(rest,u,v,r).coeffs())
    else:
        S=sp.Rational(c3)+sp.Rational(c1,d1)
        rest=sp.expand(negE - r*u*v)
        quad=sp.expand(rest/v**2)
        disc=4-8*sp.Rational(c3)/S
        ok=sp.simplify(quad-(2*c3-2*u+u**2/S))==0 and disc<=0
    n['status']=('no periodic orbits: Dulac family %s (r-dependent exponents), verified'%fam) if ok else 'CHECK FAILED'
    n['dulac']=str(B); done+=1
    print(case,n['N'],fam,ok)
json.dump(nets,open('cases9_10_targets_le5.rechecked.json','w'),indent=0)
from collections import Counter
print(done, Counter(n['status'][:30] for n in nets))
