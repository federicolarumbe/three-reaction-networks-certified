import json, itertools, sympy as sp
from fractions import Fraction as F
u,v,r=sp.symbols('u v r',positive=True)
a,b=sp.symbols('a b')
nets=json.load(open('nets910.json'))
todo=[n for n in nets if n['class'] in ('stable','unstable','trace0')]
grid=[F(i,2) for i in range(-8,5)]
res={}
for idx,n in enumerate(todo):
    (c1,c2,c3),(d1,d2,d3)=n['N']
    s=v if n['case']=='9' else 1
    F1=c1*u**2+c2*u*v+c3*s; F2=r*(d1*u**2+d2*u*v+d3*s)
    P=sp.expand(a*v*F1+b*u*F2+u*v*(sp.diff(F1,u)+sp.diff(F2,v)))
    Pp=sp.Poly(P,u,v,r)
    found=None
    for av,bv in itertools.product(grid,grid):
        Q=Pp.subs({a:sp.Rational(av.numerator,av.denominator),b:sp.Rational(bv.numerator,bv.denominator)}) if False else sp.Poly(P.subs({a:sp.Rational(str(av)),b:sp.Rational(str(bv))}),u,v,r)
        cs=Q.coeffs() if not Q.is_zero else []
        if cs and (all(x<=0 for x in cs) or all(x>=0 for x in cs)):
            found=(str(av),str(bv)); break
    res[idx]=found
print(len(todo),'settled by monomial Dulac:',sum(1 for x in res.values() if x))
left=[todo[i] for i,x in res.items() if not x]
json.dump(left,open('left910.json','w'))
json.dump({str(i):x for i,x in res.items()},open('mono910.json','w'))
from collections import Counter
print(Counter((n['case'],n['class']) for n in left))
for n in left[:8]: print(n['case'],n['targets'],n['N'])
