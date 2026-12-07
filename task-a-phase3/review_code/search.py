import sys, random, collections, json
from core import *
from census import C, canon, surv
random.seed(int(sys.argv[2]) if len(sys.argv)>2 else 1)
T=int(sys.argv[1]); N=int(sys.argv[3]) if len(sys.argv)>3 else 200000
def rtarget(T):
    m=random.randint(0,T); a=random.randint(0,m); b=random.randint(0,m-a); t=[a,b,m-a-b]; random.shuffle(t); return t
stats=collections.Counter(); noninh=collections.Counter(); examples={}
for it in range(N):
    if random.random()<0.6: S=[list(y) for y in random.choice(surv)]; random.shuffle(S); perm=random.sample(range(3),3); S=[[y[p] for p in perm] for y in S]
    else: S=[list(random.choice(C)) for _ in range(3)]
    v0=[int(round(2**random.uniform(0,6))) for _ in range(3)]; U=random.randint(1,T)
    G=[[0]*3 for _ in range(3)]; bad=False
    for i in range(3):
        done=False
        for tries in range(20):
            a,b,c=random.sample(range(3),3); row=[0,0,0]
            for k in (a,b):
                lb=-S[k][i]; row[k]=lb if (lb<0 and random.random()<0.5) else random.randint(lb,U)
            num=-(v0[a]*row[a]+v0[b]*row[b])
            if num%v0[c]==0 and num//v0[c]>=-S[c][i]:
                row[c]=num//v0[c]; done=True; break
        if not done: bad=True; break
        for k in range(3): G[k][i]=row[k]
    if bad: continue
    if any(sum(g+s for g,s in zip(G[k],S[k]))>T for k in range(3)): continue
    if any(G[k]==[0,0,0] for k in range(3)): continue
    v,w=kernel(G)
    if v is None: continue
    stats['valid']+=1
    M=Mmat(G,v,S); h=ah_candidate(M)
    if h is None: continue
    if h=='zero': stats['trace_identically_zero']+=1; continue
    stats['candidate']+=1
    inh=inherited(M,w)
    if inh: stats['inherited']+=1; continue
    key=' '.join(sorted('+'.join(f"{'' if k==1 else k}{s}" for k,s in zip(y,'XYZ') if k) or '0' for y in canon(S)))
    L1=any(all(y[i]>0 for y in S) for i in range(3)); L2=any(all(y[i]==0 for y in S) for i in range(3))
    noninh[(key,L1,L2)]+=1
    examples.setdefault((key,L1,L2),[]).append({'S':S,'G':G,'v':v,'w':w,'h':[str(x) for x in h]})
print('T',T,dict(stats))
for k,c in noninh.most_common(): print(c,k)
json.dump({str(k):v[:20] for k,v in examples.items()},open(f'noninh_T{T}_s{sys.argv[2] if len(sys.argv)>2 else 1}.json','w'))
