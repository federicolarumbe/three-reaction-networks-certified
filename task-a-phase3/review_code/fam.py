import sympy as sp
a1,b1,c1,a3,c3,b2=sp.symbols('a1 b1 c1 a3 c3 b2',nonnegative=True)
v1,v2=sp.symbols('v1 v2',positive=True)
b3=-1; v3=v1*b1+v2*b2              # Y kernel row with b3=-1
a2=-(v1*a1+v3*a3)/v2; c2=-(v1*c1+v3*c3)/v2
G=sp.Matrix([[a1,a2,a3],[b1,b2,b3],[c1,c2,c3]])  # species x reactions; r0=2Z, r1=X+Z, r2=X+Y
S=sp.Matrix([[0,0,2],[1,0,1],[1,1,0]])
M=G*sp.diag(v1,v2,v3)*S
d=[sp.simplify(M[i,i]) for i in range(3)]
m=[sp.simplify(M.extract([j for j in range(3) if j!=s],[j for j in range(3) if j!=s]).det()) for s in range(3)]
print('d',[sp.factor(x) for x in d]); print('m',[sp.factor(x) for x in m])
# case dX<0,dY<0, c1>0 so mX<0; hypothesis a3>=0 (from mY<=0). F = mZ dZ - mX dX - mY dY (all of mX dX, mY dY >=0 terms -> |.|)
F=sp.expand(sp.together(m[2]*d[2]-m[0]*d[0]-m[1]*d[1]))
num,den=sp.fraction(sp.together(F)); print('den',sp.factor(den))
P=sp.Poly(sp.expand(num),a1,b1,c1,a3,c3,b2,v1,v2)
print('all coeffs of F numerator <=0 :',all(c<=0 for c in P.coeffs()), ' #terms',len(P.coeffs()))
# does the hypothesis mY<=0 imply a3>=0 ? mY sign:
print('mY =',sp.factor(m[1]))
