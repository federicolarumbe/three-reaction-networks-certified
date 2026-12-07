import itertools, json, sys
from fractions import Fraction as F
MAXT=int(sys.argv[1])
targets=[(i,j) for i in range(MAXT+1) for j in range(MAXT+1) if i+j<=MAXT]
grid=[F(i,2) for i in range(-8,5)]
def det2(a,b,c,d): return a*d-b*c
stats={}; leftovers=[]
for case,srcs in (('9',[(2,0),(1,1),(0,1)]),('10',[(2,0),(1,1),(0,0)])):
    for tg in itertools.product(targets,repeat=3):
        if any(t==s for t,s in zip(tg,srcs)): continue
        N=[[t[i]-s[i] for t,s in zip(tg,srcs)] for i in range(2)]
        (c1,c2,c3),(d1,d2,d3)=N
        k=[c2*d3-c3*d2, c3*d1-c1*d3, c1*d2-c2*d1]
        if all(z>0 for z in k): pass
        elif all(z<0 for z in k): k=[-z for z in k]
        else: continue
        # M = N diag(k) Y^T
        Y=srcs
        M=[[sum(N[i][j]*k[j]*Y[j][l] for j in range(3)) for l in range(2)] for i in range(2)]
        detM=det2(M[0][0],M[0][1],M[1][0],M[1][1]); m11,m22=M[0][0],M[1][1]
        if detM<0: cls='saddle'
        elif detM==0: cls='degenerate'
        elif m11*m22<0: cls='AH'
        else: cls='other'
        if cls!='other': stats[cls]=stats.get(cls,0)+1; continue
        # family A
        if c1==1 and c2==-1 and d1==2 and d2==-1 and d3>=0 and (case=='10' or d3<=1):
            stats['famA']=stats.get('famA',0)+1; continue
        if case=='9' and c2==-1 and d2==0 and d3==-1 and c1>0 and d1>0 and c3*d1>=c1:
            stats['famB']=stats.get('famB',0)+1; continue
        # monomial fixed (a,b): P coefficients as polys in r: coefficient pairs (const, r-coef)
        ok=False
        for a in grid:
            for b in grid:
                if case=='9':
                    T=[(a*c3,0),(0,d3*(b+1)),(-a+0-1+0,0),(a*c1+2*c1,d2*(b+1)),(0,0),(0,b*d1),(0,0)]
                    T[2]=(c2*(a+1),0)  # uv^2: from general formula with p=q=0: c2(a+1)
                else:
                    T=[(a*c3,0),(0,b*d3),(0,0),(c2*(a+1),0),(a*c1+2*c1,d2*(b+1)),(0,0),(0,b*d1),(0,0)]
                vals=[x for t in T for x in t if x!=0]
                if vals and (all(x<=0 for x in vals) or all(x>=0 for x in vals)): ok=True;break
            if ok: break
        if ok: stats['mono']=stats.get('mono',0)+1
        else: stats['LEFT']=stats.get('LEFT',0)+1; leftovers.append((case,N))
print(MAXT,stats)
print(leftovers[:20])
