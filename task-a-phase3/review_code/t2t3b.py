from sym import *
S=[[0,0,1],[0,2,0],[1,1,0]]
G,v,M,d,m,sub=setup(S,[2,1,0]); fx={G[1][2]:-1}
F=sp.expand((m[1]*d[1]-m[0]*d[0]-m[2]*d[2]).subs(fx)); mZ=m[2].subs(fx)
lam=sp.Rational(3,2)*G[2][2]*v[2]
R=sp.factor(F-lam*mZ); print('T2 F - lam*mZ =',R)
print(signcheck(sp.expand(R),G,S,v,fx)[2])
S=[[2,0,0],[0,1,1],[0,0,2]]
G,v,M,d,m,sub=setup(S,[0,1,2]); fx={G[2][1]:-1}
F=sp.expand((m[2]*d[2]-m[0]*d[0]-m[1]*d[1]).subs(fx)); mX=m[0].subs(fx)
lam=sp.Rational(3,2)*G[0][1]*v[1]*2
R=sp.factor(F-lam*mX); print('T3 F - lam*mX =',R)
print(signcheck(sp.expand(R),G,S,v,fx)[2])
