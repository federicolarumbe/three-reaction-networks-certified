import sympy as sp
a2,a3,b1,b2,c1,c2,c3,b3=sp.symbols('a2 a3 b1 b2 c1 c2 c3 b3')
v1,v2,v3,hX,hY,hZ=sp.symbols('v1 v2 v3 hX hY hZ',positive=True)
G=sp.Matrix([[0,a2,a3],[b1,b2,-1],[c1,c2,c3]]); S=sp.Matrix([[0,0,2],[1,0,1],[1,1,0]])
M=(G*sp.diag(v1,v2,v3)*S)
ker={b2:(v3-v1*b1)/v2, a2:-v3*a3/v2, c2:-(v1*c1+v3*c3)/v2}
M=M.subs(ker)
J=M*sp.diag(hX,hY,hZ)
tr=sp.expand(J.trace()); s2=sum(J.extract([i,j],[i,j]).det() for i,j in [(0,1),(0,2),(1,2)])
print('dX=',sp.simplify(M[0,0]))
hYs=sp.solve(tr,hY)[0]
s2r=sp.factor(sp.simplify(s2.subs(hY,hYs)))
print('sigma2 on trace=0:',s2r)
dZ=sp.simplify(M[2,2])
print('claimed part:', sp.factor(sp.simplify(s2r - (M.extract([1,2],[1,2]).det())*hYs*hZ)))
# LV check in subcase a3=-1,c3=0,c2=-1,a1=0
x,y,z,k1,k2,k3=sp.symbols('x y z k1 k2 k3',positive=True)
A2=sp.Symbol('A2',positive=True)
f=sp.Matrix([0,b1,c1])*k1*z**2+sp.Matrix([A2,b2,-1])*k2*x*z+sp.Matrix([-1,-1,0])*k3*x*y
print('xdot/x =',sp.simplify(f[0]/x),' zdot/z =',sp.simplify(f[2]/z))
