from fractions import Fraction as Fr
import itertools, random
def Mmat(G,v,S):  # G[k] reaction vectors, S[k] sources
    return [[sum(G[k][i]*v[k]*S[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
def minor(M,s):
    a,b=[j for j in range(3) if j!=s]; return M[a][a]*M[b][b]-M[a][b]*M[b][a]
def sigma2(M,h): return sum(minor(M,s)*h[(s+1)%3]*h[(s+2)%3] for s in range(3))
def ah_candidate(M):
    """exists h>0 with sum d_i h_i=0 and sigma2>0 ? returns witness h or None. 'zero' if trace identically 0"""
    d=[M[i][i] for i in range(3)]
    if all(x==0 for x in d): return 'zero'
    gens=[]
    for i in range(3):
        if d[i]==0: e=[0,0,0]; e[i]=1; gens.append(e)
    for i in range(3):
        for j in range(3):
            if d[i]<0<d[j]:
                e=[Fr(0)]*3; e[i]=Fr(1,-d[i]); e[j]=Fr(1,d[j]); gens.append(e)
    # cone spanned by gens; need strictly positive interior point. cone dim <=2 here.
    if len(gens)<2: return None
    # pick two extreme generators: generators lie in 2D plane; the cone = conv of extreme two.
    # with at most 3 coords and d.h=0 the cone is 2-dim; find extreme gens by checking all pairs covering support
    best=None
    for r1,r2 in itertools.combinations(gens,2):
        if any(r1[i]+r2[i]==0 for i in range(3)): continue  # interior of this subcone not strictly positive
        A=sigma2(M,r1); C=sigma2(M,r2); B=sigma2(M,[r1[i]+r2[i] for i in range(3)])-A-C
        # f(u)=A u^2+B u + C, u>0
        ok = A>0 or C>0 or (B>0 and B*B>4*A*C)
        if ok:
            if A>0: u=Fr(10**6)
            elif C>0: u=Fr(1,10**6)
            else: u=Fr(-B,2*A) if A!=0 else Fr(10**6)
            h=[u*r1[i]+r2[i] for i in range(3)]
            # refine witness if needed
            if sigma2(M,h)<=0:
                for uu in [Fr(k,8) for k in range(1,400)]:
                    h=[uu*r1[i]+r2[i] for i in range(3)]
                    if sigma2(M,h)>0: break
            return h
    return None
def kernel(G):
    a,b,c=G
    cr=lambda x,y:[x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0]]
    n=cr(a,b)
    if not any(n): n=cr(a,c)
    if not any(n): return None,None
    dot=lambda x,y:sum(i*j for i,j in zip(x,y))
    if dot(n,c)!=0: return None,None  # rank 3
    v=[dot(cr(b,c),n),-dot(cr(a,c),n),dot(cr(a,b),n)]
    if all(x>0 for x in v): return v,n
    if all(x<0 for x in v): return [-x for x in v],n
    return None,n
def inherited(M,w):
    out=[]
    for s in range(3):
        if w[s]==0: continue
        a,b=[j for j in range(3) if j!=s]
        if minor(M,s)>0 and M[a][a]*M[b][b]<0: out.append(s)
    return out
