"""Symbolic checks for the remaining source sets of quadratic (3,3,2) networks (BBH open question 2)."""
import sympy as sp, itertools
from triples import analyze
ok=lambda e: sp.simplify(e)==0
print('=== Source-set census (up to relabeling species) ===')
names={(0,0,0):'0',(1,0,0):'X',(0,1,0):'Y',(0,0,1):'Z',(2,0,0):'2X',(0,2,0):'2Y',(0,0,2):'2Z',(1,1,0):'XY',(1,0,1):'XZ',(0,1,1):'YZ'}
def canon(tr):
    return min(tuple(sorted(tuple(y[p[i]] for i in range(3)) for y in tr)) for p in itertools.permutations(range(3)))
classes=sorted({canon(t) for t in itertools.combinations_with_replacement(list(names),3)})
left=[]
for c in classes:
    if any(all(y[i]==0 for y in c) for i in range(3)): continue          # L2: species absent from all sources
    if any(all(y[i]>0 for y in c) for i in range(3)): continue           # L1: species in every source
    # L3: some species must appear with multiplicity 2 in one source and 1 in another
    if not any({y[i] for y in c if y[i]>0}=={1,2} for i in range(3)): continue
    left.append(' '.join(names[y] for y in c))
print(len(classes),'classes; left after L1-L3:',left)

print('=== T2 {Z, 2Y, X+Y} ===')
G,v,Ms,_=analyze('T2',[[0,0,1],[0,2,0],[1,1,0]],[2,1,0]); g=list(G); v1,v2,v3=v
d=[Ms[i,i] for i in range(3)]; m=[Ms.extract([j for j in range(3) if j!=s],[j for j in range(3) if j!=s]).det() for s in range(3)]
F=sp.expand((m[1]*d[1]-m[0]*d[0]-m[2]*d[2]).subs(g[5],-1)); mZ=sp.expand(m[2].subs(g[5],-1))
# F/(v1 v3) = 3 g9 * [mZ/(2 v1)] - 2 g1 g8 v2 - 2 g2 g4 g9 v2
print('F == v1 v3 (3 g9 mZ/(2 v1) - 2 g1 g8 v2 - 2 g2 g4 g9 v2):', ok(F - v1*v3*(3*g[8]*mZ/(2*v1) - 2*g[0]*g[7]*v2 - 2*g[1]*g[3]*g[8]*v2)))
print('=== T3 {2X, Y+Z, 2Z} ===')
G,v,Ms,_=analyze('T3',[[2,0,0],[0,1,1],[0,0,2]],[0,1,2]); g=list(G); v1,v2,v3=v
d=[Ms[i,i] for i in range(3)]; m=[Ms.extract([j for j in range(3) if j!=s],[j for j in range(3) if j!=s]).det() for s in range(3)]
F=sp.expand((m[2]*d[2]-m[0]*d[0]-m[1]*d[1]).subs(g[7],-1)); mX=sp.expand(m[0].subs(g[7],-1))
print('F == 2 v1 v2 (3 g2 mX/(2 v1) - 2 g2 g6 g7 v3 - 2 g3 g4 v3):', ok(F - 2*v1*v2*(3*g[1]*mX/(2*v1) - 2*g[1]*g[5]*g[6]*v3 - 2*g[2]*g[3]*v3)))
print('=== Planar parents with sources {2X, X, Y} and {2Y, Y, 2X}: no Andronov-Hopf ===')
x,y=sp.symbols('x y',positive=True); p1,p2,p3,q1,q2,q3=sp.symbols('p1 p2 p3 q1 q2 q3',real=True)
w1,w2,w3,x0,y0=sp.symbols('w1 w2 w3 x0 y0',positive=True)
P2=-(w1*p1+w3*p3)/w2; Q2=-(w1*q1+w3*q3)/w2
F=[p1*w1/x0**2*x**2+P2*w2/x0*x+p3*w3/y0*y, q1*w1/x0**2*x**2+Q2*w2/x0*x+q3*w3/y0*y]
J=sp.Matrix(F).jacobian([x,y]).subs({x:x0,y:y0})
print('{2X,X,Y}: trace*x0*y0 =',sp.factor(J.trace()*x0*y0),' det*x0*y0 =',sp.factor(J.det()*x0*y0))
F=[p1*w1/y0**2*y**2+P2*w2/y0*y+p3*w3/x0**2*x**2, q1*w1/y0**2*y**2+Q2*w2/y0*y+q3*w3/x0**2*x**2]
J=sp.Matrix(F).jacobian([x,y]).subs({x:x0,y:y0})
print('{2Y,Y,2X}: trace*x0*y0 =',sp.factor(J.trace()*x0*y0),' det*x0*y0 =',sp.factor(J.det()*x0*y0))
print('=== T1 {Z, 2Z, X+Y} ===')
G,v,Ms,_=analyze('T1',[[0,0,1],[0,0,2],[1,1,0]],[2,2,0])
print('m_Z == 0:', ok(Ms.extract([0,1],[0,1]).det()))
