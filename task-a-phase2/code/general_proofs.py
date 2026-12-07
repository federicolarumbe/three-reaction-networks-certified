"""Pattern-wide Dulac arguments for planar networks with c2 = d2 = -1 (all coefficients real).
Case 10: u' = c1 u^2 - u v + c3,   v' = r (d1 u^2 - u v + d3)
Case 9 : u' = c1 u^2 - u v + c3 v, v' = r (d1 u^2 - u v + d3 v)
Each identity below is checked symbolically for symbolic c1, c3, d1, d3, r."""
import sympy as sp
u,v,r=sp.symbols('u v r',positive=True)
c1,c3,d1,d3,a,us=sp.symbols('c1 c3 d1 d3 a ustar',real=True)
def div_over_B(F,logB):
    return sp.simplify(sp.diff(F[0],u)+sp.diff(F[1],v)+sp.diff(logB,u)*F[0]+sp.diff(logB,v)*F[1])
print('=== Case 10 ===')
# equilibrium u* = a with a^2 = (c3-d3)/(d1-c1); eliminate d3 = c3 - (d1-c1) a^2
D3=c3-(d1-c1)*a**2
F=[c1*u**2-u*v+c3, r*(d1*u**2-u*v+D3)]
m=c1-r
K=-m/((d1-c1)*a)                       # B = exp(K (v - r u)/r)/u
logB=-sp.log(u)+K*(v-r*u)/r
D=div_over_B(F,logB)
claim=(-(m/a)*u**3+m*u**2+m*a*u-c3)/u
print('div(BF)/B == g(u)/u with g = -(m/a)u^3 + m u^2 + m a u - c3:', sp.simplify(D-claim)==0)
g=-(m/a)*u**3+m*u**2+m*a*u-c3
print('g\'(u) factors as', sp.factor(sp.diff(g,u)), ' -> max on u>0 at u=a when m>0; g(a) =', sp.simplify(g.subs(u,a)))
# r >= c1: B = 1/u
D0=div_over_B(F,-sp.log(u)); print('B=1/u: div(BF)/B =',sp.factor(D0))
print('=== Case 9 ===')
# equilibrium u* = us = c3 + c1 (c3-d3)/(d1-c1); eliminate d1 = c1 + c1 (c3-d3)/(us-c3)
D1=c1+c1*(c3-d3)/(us-c3)
F=[c1*u**2-u*v+c3*v, r*(D1*u**2-u*v+d3*v)]
K=-c1/((D1-c1)*us)
logB=(K*(d3-c3)-1)*sp.log(u-c3)+K*(v-r*u)/r   # valid on u > c3
D=div_over_B(F,logB)
N=-(c1/us)*u*((u-us)**2+us*(2*c3-us)) - r*(u-c3)*(u-d3)
print('div(BF)/B == N(u)/(u-c3) with N = -(c1/u*) u [(u-u*)^2 + u*(2c3-u*)] - r (u-c3)(u-d3):', sp.simplify(D-N/(u-c3))==0)
print('=== Rules R1 and R2 (any coefficients) ===')
C1,C2,C3,E1,E2,E3=sp.symbols('c1 c2 c3 d1 d2 d3',real=True)
for case,s in (('9',v),('10',1)):
    F=[C1*u**2+C2*u*v+C3*s, r*(E1*u**2+E2*u*v+E3*s)]
    print('case',case,'B=1/(uv):    div(BF)/B * B =',sp.expand(sp.simplify(div_over_B(F,-sp.log(u)-sp.log(v))/(u*v))))
    print('case',case,'B=1/(u^2 v): div(BF)/B * B =',sp.expand(sp.simplify(div_over_B(F,-2*sp.log(u)-sp.log(v))/(u**2*v))))
print('=== Case 9 with c2=d2=-1: Jacobian at the equilibrium (r factored out of row 2) ===')
uu=sp.Symbol('u')
V=c1*uu**2/(uu-c3); Dd1=c1+c1*(c3-d3)/(uu-c3)
J=sp.Matrix([[2*c1*uu-V, -uu+c3],[2*Dd1*uu-V, d3-uu]])
print('det =',sp.factor(sp.simplify(J.det())),'  J11 =',sp.factor(sp.simplify(J[0,0])),'  J22/r =',J[1,1])
print('=== Case 9 with c2=-1, d3=-1, d2>=1, c3=0: equilibrium and diagonal ===')
D2=sp.Symbol('d2',positive=True)
ue=c1/(d1+c1*D2); ve=c1*ue
print('J11 =',sp.simplify(2*c1*ue-ve),'  J22/r =',sp.factor(sp.simplify(D2*ue-1)))
