"""Exact check that a bivariate polynomial f(u,v) with rational coefficients is <= 0 on the open quadrant.
Cylindrical decomposition: f has constant sign on each 2-D cell, so one rational sample per cell suffices."""
import sympy as sp
from fractions import Fraction as F
u,v=sp.symbols('u v')
def pos_roots_rational_samples(poly, var):
    P=sp.Poly(poly,var)
    if P.degree()<=0: return [sp.Rational(1)]
    ivs=sorted((sp.Rational(a),sp.Rational(b)) for (a,b),m in P.sqf_part().intervals(eps=sp.Rational(1,10**12)))
    ivs=[(a,b) for a,b in ivs if b>0]
    samples=[]; prev=sp.Rational(0)
    for a,b in ivs:
        lo=max(a,sp.Rational(0))
        s=(prev+lo)/2
        if s>0 and s<lo or (s>0 and lo==prev and P.eval(s)!=0): samples.append(s)
        elif lo>prev: samples.append((prev+lo)/2)
        prev=b
    samples.append(prev+1)
    out=[]
    for s in samples:
        k=0
        while P.eval(s)==0 and k<50: s=s+sp.Rational(1,10**(14+k)); k+=1
        if s>0: out.append(s)
    return out
def nonpos_on_quadrant(f):
    f=sp.expand(f)
    if f==0: return True
    fs=sp.sqf_part(f)
    Pv=sp.Poly(fs,v)
    proj=[sp.Poly(Pv.LC(),u)]
    if Pv.degree()>=2: proj.append(sp.Poly(sp.discriminant(fs,v),u))
    proj=[p for p in proj if not p.is_zero]
    prod=sp.Mul(*[p.as_expr() for p in proj]) if proj else sp.Integer(1)
    prod=sp.Poly(sp.expand(prod*u),u)   # include u=0
    us=pos_roots_rational_samples(prod.as_expr(),u)
    for us_ in us:
        g=sp.expand(f.subs(u,us_))
        if g==0: continue
        vs=pos_roots_rational_samples(g,v) if sp.Poly(g,v).degree()>0 else [sp.Rational(1)]
        for vs_ in vs:
            if g.subs(v,vs_)>0: return False
    return True
if __name__=='__main__':
    print(nonpos_on_quadrant(-(u-v)**2), nonpos_on_quadrant(-(u-v)**2+sp.Rational(1,100)*u*v), nonpos_on_quadrant(-u*(2*u-v)**2-u*v))
