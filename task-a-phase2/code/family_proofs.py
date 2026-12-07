import sympy as sp, json
u,v,r=sp.symbols('u v r',positive=True)
c1,c3,d1,d3=sp.symbols('c1 c3 d1 d3',positive=True)
def E(F1,F2,B):
    return sp.simplify((sp.diff(B*F1,u)+sp.diff(B*F2,v))/B*u*v)
print('=== Family A: c=(1,-1,c3), d=(2,-1,d3) ===')
for case in ('9','10'):
    for dd3 in ([0,1] if case=='9' else [0,d3]):
        s=v if case=='9' else 1
        F1=u**2-u*v+c3*s; F2=r*(2*u**2-u*v+dd3*s)
        b=(-2-dd3*r)/r if case=='9' else -2/r
        e=sp.factor(sp.expand(E(F1,F2,v**b)))
        print(' case',case,'d3=',dd3,' B=v^(%s)'%b,'  u v div(BF)/B =',e)
print('=== Family B: c=(c1,-1,c3), d=(d1,0,-1), case 9, assume c3 >= c1/d1 ===')
S=c3+c1/d1; p=1/S; q=-c1/(S*d1*r)
F1=c1*u**2-u*v+c3*v; F2=r*(d1*u**2-v)
e=sp.expand(E(F1,F2,u**-2*sp.exp(p*u+q*v)))
print(' u v div(BF)/B =',sp.factor(e))
# claim: e = -v^2 (2 c3 - 2u + u^2/S) * (something) - r u v
claim=-v**2*(2*c3-2*u+u**2/S)-r*u*v
print(' matches -v^2(2c3-2u+u^2/S) - r u v :',sp.simplify(e-claim)==0)
print(' discriminant of 2c3-2u+u^2/S in u: 4-8c3/S =',sp.simplify(4-8*c3/S),' <=0 iff c3 >= c1/d1')
