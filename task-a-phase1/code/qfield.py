# Exact arithmetic in Q(w, i) with w^2 = r (r positive rational), i^2 = -1.
from fractions import Fraction as F
class E:
    __slots__=('a','b','c','d')  # a + b w + i(c + d w)
    r=None
    def __init__(s,a=0,b=0,c=0,d=0): s.a,s.b,s.c,s.d=F(a),F(b),F(c),F(d)
    def __add__(s,o): o=E.lift(o); return E(s.a+o.a,s.b+o.b,s.c+o.c,s.d+o.d)
    __radd__=__add__
    def __neg__(s): return E(-s.a,-s.b,-s.c,-s.d)
    def __sub__(s,o): return s+(-E.lift(o))
    def __rsub__(s,o): return E.lift(o)-s
    @staticmethod
    def lift(o): return o if isinstance(o,E) else E(o)
    def __mul__(s,o):
        o=E.lift(o); r=E.r
        # (u1 + i v1)(u2 + i v2), u=a+bw, v=c+dw
        def m(p,q,x,y): return (p*x+q*y*r, p*y+q*x)
        u1u2=m(s.a,s.b,o.a,o.b); v1v2=m(s.c,s.d,o.c,o.d); u1v2=m(s.a,s.b,o.c,o.d); v1u2=m(s.c,s.d,o.a,o.b)
        return E(u1u2[0]-v1v2[0],u1u2[1]-v1v2[1],u1v2[0]+v1u2[0],u1v2[1]+v1u2[1])
    __rmul__=__mul__
    def conj(s): return E(s.a,s.b,-s.c,-s.d)
    def inv(s):
        n=s*s.conj()   # = p + q w, real
        p,q=n.a,n.b
        den=p*p-q*q*E.r
        if den==0: raise ZeroDivisionError
        inv_n=E(p/den,-q/den)
        return s.conj()*inv_n
    def __truediv__(s,o): return s*E.lift(o).inv()
    def iszero(s): return s.a==0 and s.b==0 and s.c==0 and s.d==0
    def real(s): return E(s.a,s.b)
    def __repr__(s): return f'({s.a}+{s.b}w)+i({s.c}+{s.d}w)'
def sign_real(a,b,r):
    # exact sign of a + b*sqrt(r)
    def sg(x): return (x>0)-(x<0)
    if b==0: return sg(a)
    if a==0: return sg(b)
    if sg(a)==sg(b): return sg(a)
    return sg(a) if a*a>b*b*r else (-sg(a) if a*a<b*b*r else 0)
