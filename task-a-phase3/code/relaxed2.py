"""Relaxation that keeps integrality where it matters: negative entries of a reaction vector are integers in
{-y_i..-1}; zero entries exact; positive entries real >= 1 (integer targets are a subset). Rank 2 is imposed by
solving det(G)=0 for one positive entry. Reports non-inherited Hopf candidates per source triple."""
import numpy as np, itertools, collections, sys, json
rng=np.random.default_rng(int(sys.argv[2])); N=int(sys.argv[1])
srcs=[c for c in itertools.product(range(3),repeat=3) if sum(c)<=2]
triples=list(itertools.combinations_with_replacement(range(len(srcs)),3))
def pattern(y):
    g=np.zeros(3); pos=[]
    for i in range(3):
        r=rng.random()
        if r<0.3: g[i]=0
        elif y[i]>0 and r<0.6: g[i]=-rng.integers(1,y[i]+1)
        else: g[i]=np.exp(rng.uniform(0,4)); pos.append(i)
    return g,pos
def hopf3(M):
    d=np.diag(M).copy(); d[np.abs(d)<1e-9*np.abs(M).max()]=0
    if (d>=0).all() or (d<=0).all(): return None
    pts=[]
    for i,j in itertools.combinations(range(3),2):
        if d[i]*d[j]<0:
            h=np.zeros(3); h[i]=-d[j]/(d[i]-d[j]); h[j]=d[i]/(d[i]-d[j]); pts.append(h)
    for i in range(3):
        if d[i]==0: h=np.zeros(3); h[i]=1; pts.append(h)
    if len(pts)<2: return None
    A,B=pts[0],pts[1]; best=(-1,None)
    if min((A+B)/2)<=1e-9: return None
    for t in np.linspace(0.01,0.99,99):
        h=A+t*(B-A); J=M*h[None,:]
        s2=J[0,0]*J[1,1]-J[0,1]*J[1,0]+J[0,0]*J[2,2]-J[0,2]*J[2,0]+J[1,1]*J[2,2]-J[1,2]*J[2,1]
        s2/= (np.abs(J).max()**2+1e-300)
        if s2>best[0]: best=(s2,h)
    return best[1] if best[0]>1e-9 else None
hits=collections.Counter(); hopfc=collections.Counter(); ex=collections.defaultdict(list)
for it in range(N):
    t=triples[rng.integers(len(triples))]; Y=np.array([srcs[i] for i in t],dtype=float)
    pats=[pattern(Y[k]) for k in range(3)]
    G=np.array([p[0] for p in pats]).T   # columns = reactions
    free=[(k,i) for k in range(3) for i in pats[k][1]]
    if not free: continue
    k,i=free[rng.integers(len(free))]
    # det linear in G[i,k]
    G0=G.copy(); G0[i,k]=0; d0=np.linalg.det(G0); G1=G.copy(); G1[i,k]=1; d1=np.linalg.det(G1)
    if abs(d1-d0)<1e-12: continue
    val=-d0/(d1-d0)
    if val<1: continue
    G[i,k]=val
    U,s,Vt=np.linalg.svd(G)
    if s[1]<1e-9*s[0]: continue
    v=Vt[-1]
    if (v>0).all(): pass
    elif (v<0).all(): v=-v
    else: continue
    M=G@np.diag(v)@Y
    h=hopf3(M)
    if h is None: continue
    hopfc[t]+=1
    w=U[:,-1]
    inh=False
    for sd in range(3):
        if abs(w[sd])<1e-9: continue
        kk=[j for j in range(3) if j!=sd]; Mp=M[np.ix_(kk,kk)]
        sc=np.abs(Mp).max()
        if np.linalg.det(Mp)>1e-9*sc**2 and Mp[0,0]*Mp[1,1]<-1e-9*sc**2: inh=True;break
    if not inh:
        hits[t]+=1
        if len(ex[t])<3: ex[t].append({'Y':Y.tolist(),'G':G.T.tolist(),'v':v.tolist(),'h':h.tolist(),'diag':np.diag(M).tolist()})
name=lambda t: '{'+','.join(''.join(str(x) for x in srcs[i]) for i in t)+'}'
print('hopf',sum(hopfc.values()),'noninh',sum(hits.values()))
for t,n in hits.most_common(): print(name(t),n,'of',hopfc[t])
json.dump({name(t):ex[t] for t in ex},open('relaxed2_ex_%s.json'%sys.argv[2],'w'))
