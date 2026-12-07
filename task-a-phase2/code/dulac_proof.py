import sympy as sp
u,v,c,k1,k2,k3,x,y,t=sp.symbols('u v c kappa1 kappa2 kappa3 x y t',positive=True)
# 1. scaling: x = alpha u, y = beta v, time scaled by gamma
al=k3/k2; be=k1*k3/k2**2; ga=k2/(k1*k3)
fx=k1*x**2-k2*x*y+k3*y; fy=2*k1*x**2-k2*x*y
Fu=sp.simplify((fx/al*ga).subs({x:al*u,y:be*v})); Fv=sp.simplify((fy/be*ga).subs({x:al*u,y:be*v}))
cc=k2/k1
print('scaled u\'=',sp.expand(Fu),'  v\'=',sp.factor(Fv),' with c=kappa2/kappa1 =',cc)
assert sp.simplify(Fu-(u**2-u*v+v))==0 and sp.simplify(Fv-cc*(2*u**2-u*v))==0
F1=u**2-u*v+v; F2=c*(2*u**2-u*v)
def divB(B): return sp.simplify((sp.diff(B*F1,u)+sp.diff(B*F2,v))/B*u*v)
# 2a. Dulac for 0<c<4/3
K0=sp.Rational(4,3)-c
B1=u**sp.Rational(-2,3)*v**(-K0/c)*sp.exp(u/3-v/(6*c))
E1=sp.expand(divB(B1))
target=-sp.Rational(1,6)*u**2*v**2-2*K0*u**3+2*K0*u**2*v-sp.Rational(2,3)*v**2
print('E (0<c<4/3) =',sp.factor(E1)); assert sp.simplify(E1-target)==0
# E<0: weighted AM-GM. Show -E - eps*(...) is >= 0 via explicit inequality:
# 2K0 u^2 v <= (1/6)u^2v^2 + 2K0 u^3 + (2/3)v^2  when 0<K0<=4/3.
# Write with s=sqrt: let P=u^2v^2/6, Q=2K0 u^3, R=2v^2/3. AM-GM weights (1/4,1/2,1/4): P^(1/4)Q^(1/2)R^(1/4)*4^(1/4)*2^(1/2)*4^(1/4)... check numerically & symbolically:
lhs=(2*K0*u**2*v)**4; rhs=(4*sp.Rational(1,6)*u**2*v**2)*(2*2*K0*u**3)**2*(4*sp.Rational(2,3)*v**2)
print('AM-GM bound ratio rhs/lhs =',sp.simplify(rhs/lhs),' (>=1 iff K0<=4/3)')
# 2b. Dulac for c>=4/3: b=0
B2=u**sp.Rational(-2,3)*sp.exp(u/3-v/(6*c))
E2=sp.expand(divB(B2)); print('E (c>=4/3) =',sp.collect(E2,[u,v]))
