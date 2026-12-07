import itertools, sympy as sp, json
MAXT=5
targets=[(i,j) for i in range(MAXT+1) for j in range(MAXT+1) if i+j<=MAXT]
out=[]
for case,srcs in (('9',[(2,0),(1,1),(0,1)]),('10',[(2,0),(1,1),(0,0)])):
    cnt=0
    for tg in itertools.product(targets,repeat=3):
        if any(t==s for t,s in zip(tg,srcs)): continue
        N=sp.Matrix([[t[i]-s[i] for t,s in zip(tg,srcs)] for i in range(2)])
        if N.rank()<2: continue
        k=sp.Matrix([N[0,1]*N[1,2]-N[0,2]*N[1,1], N[0,2]*N[1,0]-N[0,0]*N[1,2], N[0,0]*N[1,1]-N[0,1]*N[1,0]])
        if all(z>0 for z in k): pass
        elif all(z<0 for z in k): k=-k
        else: continue
        Y=sp.Matrix(srcs)
        M=N*sp.diag(*k)*Y
        detM=M.det(); m11,m22=M[0,0],M[1,1]
        cnt+=1
        hopf_possible = detM>0 and m11*m22<0
        out.append({'case':case,'targets':tg,'N':[[int(z) for z in row] for row in N.tolist()],'k':[int(z) for z in k],'detM':int(detM),'m11':int(m11),'m22':int(m22),
                    'class':'saddle' if detM<0 else ('degenerate' if detM==0 else ('AH-candidate' if m11*m22<0 else ('trace0' if m11==0 and m22==0 else ('stable' if m11+m22<0 else 'unstable'))))})
    print(case,cnt)
from collections import Counter
print(Counter((o['case'],o['class']) for o in out))
json.dump(out,open('nets910.json','w'))
