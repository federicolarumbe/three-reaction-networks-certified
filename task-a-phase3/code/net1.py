import sympy as sp
from l1 import l1_planar
X,Z=sp.symbols('X Z',positive=True)
x0,y0,z0=sp.symbols('x0 y0 z0',positive=True)
k1,k2,k3=1/z0**2,1/(y0*z0),1/(x0*y0)
Y=X+(y0-x0)
FX=k2*Y*Z-k3*X*Y; FZ=k1*Z**2-k2*Y*Z
J=sp.Matrix([FX,FZ]).jacobian([X,Z]).subs({X:x0,Z:z0})
print('trace',sp.factor(J.trace()),' det',sp.factor(J.det()))
A,w=l1_planar([FX,FZ],(X,Z),{X:x0,Z:z0})
A=sp.factor(sp.simplify(A.subs(z0,x0)))
print('l1 on Hopf set (z0=x0):',A)
