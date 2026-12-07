"""Check that five structural rules cover every case 9/10 network that has a positive equilibrium, is not a saddle and cannot have an Andronov-Hopf bifurcation (m11*m22 >= 0).
R1: {-c3, c1, -d1 (, -d3 in case 10)} one-signed -> B = 1/(uv).  R2: {-2c3, -c2, -d1 (, -d3)} one-signed -> B = 1/(u^2 v).  FB: case 9, c2=-1, d2=0, d3=-1, c3 d1 >= c1 (family B).
T10: case 10, c2=d2=-1, a^2=(c3-d3)/(d1-c1)>0, c1 a^2 <= c3.  T9: case 9, c2=d2=-1, c1>0, u*>c3, u*<=2c3, d3<=c3."""
import itertools, sys, collections
from fractions import Fraction as F
MAXT=int(sys.argv[1])
targets=[(i,j) for i in range(MAXT+1) for j in range(MAXT+1) if i+j<=MAXT]
def T10(c1,c2,c3,d1,d2,d3):
    if (c2,d2)!=(-1,-1) or d1==c1: return False
    a2=F(c3-d3,d1-c1); return a2>0 and c1*a2<=c3
def T9(c1,c2,c3,d1,d2,d3):
    if (c2,d2)!=(-1,-1) or d1==c1 or c1<=0: return False
    us=c3+F(c1*(c3-d3),d1-c1); return us>c3 and us<=2*c3 and d3<=c3
st=collections.Counter(); bad=[]
for case,srcs in (('9',[(2,0),(1,1),(0,1)]),('10',[(2,0),(1,1),(0,0)])):
    for tg in itertools.product(targets,repeat=3):
        if any(t==s for t,s in zip(tg,srcs)): continue
        N=[[t[i]-s[i] for t,s in zip(tg,srcs)] for i in range(2)]
        (c1,c2,c3),(d1,d2,d3)=N
        k=[c2*d3-c3*d2, c3*d1-c1*d3, c1*d2-c2*d1]
        if all(z>0 for z in k): pass
        elif all(z<0 for z in k): k=[-z for z in k]
        else: continue
        M=[[sum(N[i][j]*k[j]*srcs[j][l] for j in range(3)) for l in range(2)] for i in range(2)]
        detM=M[0][0]*M[1][1]-M[0][1]*M[1][0]; m11,m22=M[0][0],M[1][1]
        cls='saddle' if detM<0 else ('Hopf' if m11*m22<0 and detM>0 else ('degenerate' if detM==0 else 'other'))
        x=(c1,c2,c3,d1,d2,d3)
        t1=[-c3,c1,-d1]+([-d3] if case=='10' else []); t2=[-2*c3,-c2,-d1]+([-d3] if case=='10' else [])
        os=lambda t: any(t) and (all(z<=0 for z in t) or all(z>=0 for z in t))
        rule=('R1' if os(t1) else 'R2' if os(t2) else 'FB' if case=='9' and c2==-1 and d2==0 and d3==-1 and c3*d1>=c1
              else 'T10' if case=='10' and T10(*x) else 'T9' if case=='9' and T9(*x) else None)
        st[(cls,rule)]+=1
        if cls in('other','degenerate') and rule is None: bad.append((case,N,cls))
print(MAXT); [print(' ',k,v) for k,v in sorted(st.items(),key=str)]
print('uncovered other/degenerate:',len(bad),bad[:10])
