"""Enumerate quadratic (3,3,2) networks (3 species X,Y,Z, 3 reactions, rank 2, sources of molecularity <=2),
targets of molecularity <= T. Screen for Andronov-Hopf: exists h>0 with tr J = 0 and sigma2(J) > 0,
J = Gamma diag(v) Y^T diag(h). Then test inheritance: delete each species s with w_s != 0 (keeps rank 2),
and test whether the planar network has AH (J11 J22 < 0 and det > 0)."""
import itertools, sys, json
from fractions import Fraction as Fr
import numpy as np
T=int(sys.argv[1])
def comps(m): return [c for c in itertools.product(range(m+1),repeat=3) if sum(c)<=m]
S=comps(2); Tg=comps(T)
def cross(a,b): return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])
def dot(a,b): return sum(x*y for x,y in zip(a,b))
reacs=[(s,t) for s in S for t in Tg if s!=t]
def ah_planar(G2,Y2,v):
    # G2: 2x3, Y2: 3x2 sources; M = G2 diag(v) Y2
    M=[[sum(G2[i][k]*v[k]*Y2[k][j] for k in range(3)) for j in range(2)] for i in range(2)]
    det=M[0][0]*M[1][1]-M[0][1]*M[1][0]
    return det>0 and M[0][0]*M[1][1]<0
def hopf3(M):
    d=[M[i][i] for i in range(3)]
    if all(x>=0 for x in d) or all(x<=0 for x in d): return None
    # sigma2(h)= sum_{i<j} (M_ii M_jj - M_ij M_ji) h_i h_j
    Q=[[0]*3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            if i!=j: Q[i][j]=Fr(M[i][i]*M[j][j]-M[i][j]*M[j][i],2)
    # segment: simplex ∩ {d.h=0}; endpoints on edges
    pts=[]
    for i,j in itertools.combinations(range(3),2):
        if d[i]*d[j]<0:
            h=[Fr(0)]*3; h[i]=Fr(-d[j],d[i]-d[j]); h[j]=Fr(d[i],d[i]-d[j]); pts.append(h)
        elif d[i]==0 and d[j]==0: pass
    for i in range(3):
        if d[i]==0:
            h=[Fr(0)]*3; h[i]=Fr(1); pts.append(h)
    pts=[list(p) for p in {tuple(p) for p in pts}]
    if len(pts)<2: return None
    A,B=pts[0],pts[1]
    q=lambda h: sum(Q[i][j]*h[i]*h[j] for i in range(3) for j in range(3))
    # q(A+t(B-A)) quadratic in t on (0,1)
    q0=q(A); q1=q(B); qm=q([(a+b)/2 for a,b in zip(A,B)])
    c2=2*q0+2*q1-4*qm; c1=q1-q0-c2; 
    cands=[Fr(1,2),Fr(1,1000),Fr(999,1000)]
    if c2!=0:
        tc=-c1/(2*c2)
        if 0<tc<1: cands.append(tc)
    best=max((q([a+t*(b-a) for a,b in zip(A,B)]),t) for t in cands)
    # need interior point with h>0: A,B lie on edges, interior of segment is positive iff segment not on an edge
    mid=[(a+b)/2 for a,b in zip(A,B)]
    if min(mid)<=0: return None
    if best[0]>0: return [a+best[1]*(b-a) for a,b in zip(A,B)]
    return None
out=[]; n=0; nh=0
for R in itertools.combinations(reacs,3):
    G=[tuple(t[i]-s[i] for i in range(3)) for s,t in R]   # reaction vectors
    v=cross(cross(G[0],G[1]),cross(G[1],G[2])) if False else None
    # rank 2 check: columns G0,G1,G2 in R^3, rank 2 iff det=0 and not rank<=1
    det=dot(G[0],cross(G[1],G[2]))
    if det!=0: continue
    cs=[cross(G[0],G[1]),cross(G[0],G[2]),cross(G[1],G[2])]
    if all(c==(0,0,0) for c in cs): continue
    # kernel vector v of Gamma (3x3, columns G): v = cofactor approach: find v with sum v_k G_k = 0
    Gm=sp=None
    Mx=np.array(G,dtype=object).T
    # solve via cross of two rows of Gamma (rows are species)
    rows=[tuple(Mx[i]) for i in range(3)]
    v=None
    for a,b in itertools.combinations(rows,2):
        c=cross(a,b)
        if c!=(0,0,0): v=c; break
    if v is None: continue
    if all(x>0 for x in v): pass
    elif all(x<0 for x in v): v=tuple(-x for x in v)
    else: continue
    n+=1
    Y=[s for s,t in R]
    M=[[sum(G[k][i]*v[k]*Y[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
    h=hopf3(M)
    if h is None: continue
    nh+=1
    # conservation law w: cross of two independent columns
    w=next(cross(G[a],G[b]) for a,b in [(0,1),(0,2),(1,2)] if cross(G[a],G[b])!=(0,0,0))
    inh=[]
    for sdel in range(3):
        if w[sdel]==0: continue
        keep=[i for i in range(3) if i!=sdel]
        G2=[[G[k][i] for k in range(3)] for i in keep]
        Y2=[[Y[k][i] for i in keep] for k in range(3)]
        if ah_planar(G2,Y2,v): inh.append(sdel)
    out.append({'R':[[list(s),list(t)] for s,t in R],'v':list(v),'w':list(w),'h':[str(x) for x in h],'inherited_from_deleting':inh})
print('T',T,'rank2 with positive kernel',n,'trace-zero with sigma2>0',nh,'non-inherited',sum(1 for o in out if not o['inherited_from_deleting']))
json.dump(out,open('hopf332_T%d.json'%T,'w'))
