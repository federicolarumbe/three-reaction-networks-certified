import itertools, pickle
S=3
cpx=[(0,0,0)]
for i in range(S):
    e=[0]*S; e[i]=1; cpx.append(tuple(e))
for i in range(S):
    e=[0]*S; e[i]=2; cpx.append(tuple(e))
for i,j in itertools.combinations(range(S),2):
    e=[0]*S; e[i]=1; e[j]=1; cpx.append(tuple(e))
rxns=[(a,b) for a in cpx for b in cpx if a!=b]
perms=list(itertools.permutations(range(S)))
def permc(c,p):
    out=[0]*S
    for i in range(S): out[p[i]]=c[i]
    return tuple(out)
def canon(net):
    return min(tuple(sorted((permc(a,p),permc(b,p)) for a,b in net)) for p in perms)
def det3(a,b,c):
    return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
vec=[tuple(b[i]-a[i] for i in range(S)) for a,b in rxns]
seen=set()
for idx in itertools.combinations(range(len(rxns)),4):
    v=[vec[i] for i in idx]
    # kernel of [v0 v1 v2 v3] (columns): k_j = (-1)^j det(others)
    k=[det3(v[1],v[2],v[3]), -det3(v[0],v[2],v[3]), det3(v[0],v[1],v[3]), -det3(v[0],v[1],v[2])]
    if all(x>0 for x in k) or all(x<0 for x in k):
        seen.add(canon([rxns[i] for i in idx]))
print(len(seen))
pickle.dump(sorted(seen),open('nets343.pkl','wb'))
