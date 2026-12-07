import sys, numpy as np, collections, json
from core import *
from census import cls as surv
T=int(sys.argv[1]); idx=int(sys.argv[2])
S=[list(y) for y in surv[idx]]
tg=np.array([(a,b,c) for a in range(T+1) for b in range(T+1) for c in range(T+1) if a+b+c<=T])
R=[tg-np.array(s) for s in S]
R=[r[np.any(r!=0,axis=1)] for r in R]
st=collections.Counter(); bad=[]
for i0,g0 in enumerate(R[0]):
    n=np.cross(g0,R[1])                       # normals for all g1
    ok=np.any(n!=0,axis=1)
    dots=n@R[2].T                              # (#g1, #g2)
    ii,jj=np.nonzero((dots==0)&ok[:,None])
    for a,b in zip(ii,jj):
        G=[[int(x) for x in g0],[int(x) for x in R[1][a]],[int(x) for x in R[2][b]]]
        v,w=kernel(G)
        if v is None: continue
        st['valid']+=1
        M=Mmat(G,v,S); h=ah_candidate(M)
        if h is None: continue
        if h=='zero': st['zero']+=1; continue
        st['cand']+=1
        if inherited(M,w): st['inh']+=1; continue
        st['noninh']+=1
        if len(bad)<2000: bad.append({'G':G,'v':v,'w':list(map(int,w)),'h':[str(x) for x in h]})
print('T',T,'S',S,dict(st))
json.dump({'S':S,'ex':bad},open(f'exhall_T{T}_{idx}.json','w'))
