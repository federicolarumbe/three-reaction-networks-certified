# Independent re-enumeration: builds complexes as strings, kernel test via sympy, canonical form by string sorting.
import itertools, json, sympy as sp
sp_names='XYZ'
cpx=[c for c in itertools.product(range(3),repeat=3) if sum(c)<=2]
rx=[(a,b) for a in cpx for b in cpx if a!=b]
vecs={r:sp.Matrix([r[1][i]-r[0][i] for i in range(3)]) for r in rx}
def key(net,p):
    f=lambda c: tuple(c[p.index(i)] for i in range(3))
    return tuple(sorted((f(a),f(b)) for a,b in net))
found=set(); count=0
import numpy as np
V=np.array([[r[1][i]-r[0][i] for i in range(3)] for r in rx])
for idx in itertools.combinations(range(len(rx)),4):
    A=V[list(idx)].T
    if np.linalg.matrix_rank(A)!=3: continue
    k=np.array([(-1)**j*round(np.linalg.det(np.delete(A,j,axis=1))) for j in range(4)])
    if (k>0).all() or (k<0).all():
        net=[rx[i] for i in idx]
        found.add(min(key(net,list(p)) for p in itertools.permutations(range(3))))
pos=json.load(open('hopf_certificates.json'))
neg=json.load(open('no_hopf_certificates.json'))
def canon(R): return min(key([(tuple(a),tuple(b)) for a,b in R],list(p)) for p in itertools.permutations(range(3)))
cert=set(canon(e['reactions']) for e in pos)|set(canon(e['reactions']) for e in neg)
print('re-enumerated',len(found),'certified',len(cert),'pos',len(pos),'neg',len(neg),'equal sets',found==cert)
