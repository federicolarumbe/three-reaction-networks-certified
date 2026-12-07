"""Exact first Lyapunov coefficients for every planar case 9 and case 10 network with an AH point (c2=d2=-1 etc.), parametrized by the equilibrium. Sign arguments in task-a-phase3/README.md."""
from l1_case9_10 import *
# case 9(a): c2=d2=-1, equilibrium u*=s, d1 eliminated
D1=c1+c1*(c3-d3)/(s-c3); V=c1*s**2/(s-c3)
F=[c1*u**2-u*v+c3*v, r*(D1*u**2-u*v+d3*v)]
J=sp.Matrix(F).jacobian([u,v]).subs({u:s,v:V})
rstar=sp.solve(J.trace(),r)[0]; print('r* =',sp.factor(rstar))
A=run('case 9(a)',F,{u:s,v:V},rstar,None)
dd=sp.Symbol('delta',positive=True); a=sp.Symbol('a',positive=True)
# 9(b): c2=-1,d2=0,d3=-1: equilibrium u*=c3+c1/d1, v*=d1 u*^2 ; param by s=u*: d1=c1/(s-c3)
D1=c1/(s-c3); V=D1*s**2
F=[c1*u**2-u*v+c3*v, r*(D1*u**2-v)]
J=sp.Matrix(F).jacobian([u,v]).subs({u:s,v:V}); rs=sp.solve(J.trace(),r)[0]; print('9(b) r* =',sp.factor(rs))
run('case 9(b)',F,{u:s,v:V},rs,None)
# 9(c): c3=0, c2=-1, d2=delta>=1, d3=-1: u* = c1/(d1+c1 delta), v*=c1 u*; param by s=u*: d1 = c1/s - c1 delta
D1=c1/s-c1*dd; V=c1*s
F=[c1*u**2-u*v, r*(D1*u**2+dd*u*v-v)]
J=sp.Matrix(F).jacobian([u,v]).subs({u:s,v:V}); rs=sp.solve(J.trace(),r)[0]; print('9(c) r* =',sp.factor(rs))
run('case 9(c)',F,{u:s,v:V},rs,None)
# case 10: c2=d2=-1, equilibrium u*=a, d3 = c3-(d1-c1)a^2, v*=(c1 a^2+c3)/a
D3=c3-(d1-c1)*a**2; V=(c1*a**2+c3)/a
F=[c1*u**2-u*v+c3, r*(d1*u**2-u*v+D3)]
J=sp.Matrix(F).jacobian([u,v]).subs({u:a,v:V}); rs=sp.solve(J.trace(),r)[0]; print('10 r* =',sp.factor(rs))
F2=[f.subs(u,u) for f in F]
A,w=l1_planar([f.subs(r,rs) for f in F],(u,v),{u:a,v:V}); print('== case 10 l1 =',sp.factor(sp.simplify(A)))
