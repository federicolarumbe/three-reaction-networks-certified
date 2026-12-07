"""Lemma for sources {2Z, X+Z, X+Y}: symbolic checks of the identities used in the proof."""
import sympy as sp
a1,b1,c1,a2,b2,c2,a3,b3,c3=sp.symbols('a1 b1 c1 a2 b2 c2 a3 b3 c3',real=True)
v1,v2,v3=sp.symbols('v1 v2 v3',positive=True)
G=sp.Matrix([[a1,a2,a3],[b1,b2,b3],[c1,c2,c3]]); S=sp.Matrix([[0,0,2],[1,0,1],[1,1,0]])
M=G*sp.diag(v1,v2,v3)*S
kx=v1*a1+v2*a2+v3*a3; ky=v1*b1+v2*b2+v3*b3; kz=v1*c1+v2*c2+v3*c3   # kernel equations (=0)
ok=lambda e: sp.simplify(e)==0
# eliminate a2,b2,c2 using the kernel equations (v2>0)
sub={a2:-(v1*a1+v3*a3)/v2, b2:-(v1*b1+v3*b3)/v2, c2:-(v1*c1+v3*c3)/v2}
Ms=M.subs(sub)
print('rows of M sum to zero:', all(ok(sum(Ms.row(i))) for i in range(3)))
print('d_X = -v1 a1:', ok(Ms[0,0]+v1*a1), '| d_Y = v3 b3:', ok(Ms[1,1]-v3*b3), '| d_Z = v1 c1 - v3 c3:', ok(Ms[2,2]-(v1*c1-v3*c3)))
mX=Ms.extract([1,2],[1,2]).det(); mY=Ms.extract([0,2],[0,2]).det(); mZ=Ms.extract([0,1],[0,1]).det()
print('m_X = v1 v3 (b3 c1 - b1 c3):', ok(mX-v1*v3*(b3*c1-b1*c3)))
print('m_Y = v1 v3 (a1 c3 - a3 c1):', ok(mY-v1*v3*(a1*c3-a3*c1)))
print('m_Z = -v1 v3 (a1 b3 - a3 b1):', ok(mZ+v1*v3*(a1*b3-a3*b1)))
# Case d_X<0, d_Y<0 (a1>0, b3=-1): Hopf needs Q > 2 sqrt(...), with Q as below
Q=b1*(a3*v1*c1-a3*v3*c3-v1*a1*c3)-v3*a3*c1
lhs=(mZ*Ms[2,2]).subs(b3,-1)/(v1*v3)
rest=(v1*a1*(c1+b1*c3)+v3*(a3*c1-a1*c3))
print('m_Z d_Z/(v1 v3) - [ |m_X d_X| + |m_Y d_Y| ]/(v1 v3) == Q:', ok(sp.expand(lhs-rest-Q)))
print('Q + b1 v1 a1 c3 + a3 c1 (v3 - v1 b1) + b1 a3 v3 c3 == 0:', ok(sp.expand(Q + b1*v1*a1*c3 + a3*c1*(v3-v1*b1) + b1*a3*v3*c3)))
