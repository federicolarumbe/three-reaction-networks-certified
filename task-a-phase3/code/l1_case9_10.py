import sympy as sp
from l1 import l1_planar
u,v=sp.symbols('u v',positive=True)
c1,c3,d1,d3,s,r=sp.symbols('c1 c3 d1 d3 s r',real=True)
def run(name,F,eq,rstar,assume):
    F=[f.subs(r,rstar) for f in F]
    J=sp.Matrix(F).jacobian([u,v]).subs(eq)
    print('==',name,' trace at r*:',sp.simplify(J.trace()),' det:',sp.factor(sp.simplify(J.det())))
    A,w=l1_planar(F,(u,v),eq)
    A=sp.factor(sp.simplify(A))
    print(' l1 =',A); return A
