import sympy as sp
from l1 import l1_planar
x,y=sp.symbols('x y',positive=True)
p1,p2,p3,q1,q2,q3=sp.symbols('p1 p2 p3 q1 q2 q3',real=True)
v1,v2,v3,x0,y0=sp.symbols('v1 v2 v3 x0 y0',positive=True)
# kernel: v1 p1 + v2 p2 + v3 p3 = 0, v1 q1 + v2 q2 + v3 q3 = 0 ; eliminate p2, q3? keep general: eliminate p2 and q2
P2=-(v1*p1+v3*p3)/v2; Q2=-(v1*q1+v3*q3)/v2
k1,k2,k3=v1/x0**2, v2/x0, v3/y0
F=[p1*k1*x**2+P2*k2*x+p3*k3*y, q1*k1*x**2+Q2*k2*x+q3*k3*y]
J=sp.Matrix(F).jacobian([x,y]).subs({x:x0,y:y0})
tr=sp.factor(J.trace()); print('trace',tr); print('det',sp.factor(J.det()))
