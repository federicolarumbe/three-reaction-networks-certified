import random, sys, sympy as sp, mpmath as mp
from lyap import l1_field
random.seed(int(sys.argv[1])); T=int(sys.argv[2]); N=int(sys.argv[3])
cases={'case9':[[2,0],[1,1],[0,1]],'case10':[[2,0],[1,1],[0,0]]}
x,y=sp.symbols('x y')
res={}
for name,S in cases.items():
    found=0; signs=[]
    for it in range(N):
        v=[int(round(2**random.uniform(0,6))) for _ in range(3)]
        G=[[0,0] for _ in range(3)]; bad=False
        for i in range(2):
            ok=False
            for t in range(20):
                a,b,c=random.sample(range(3),3); row=[0,0,0]
                for k in (a,b):
                    lb=-S[k][i]; row[k]=lb if (lb<0 and random.random()<0.5) else random.randint(lb,T)
                num=-(v[a]*row[a]+v[b]*row[b])
                if num%v[c]==0 and num//v[c]>=-S[c][i]: row[c]=num//v[c]; ok=True; break
            if not ok: bad=True; break
            for k in range(3): G[k][i]=row[k]
        if bad or any(sum(g+s for g,s in zip(G[k],S[k]))>T for k in range(3)): continue
        if G[0][0]*G[1][1]-G[0][1]*G[1][0]==0: continue
        M=[[sum(G[k][i]*v[k]*S[k][j] for k in range(3)) for j in range(2)] for i in range(2)]
        det=M[0][0]*M[1][1]-M[0][1]*M[1][0]
        if not(det>0 and M[0][0]*M[1][1]<0): continue
        # h with M00 h0 + M11 h1 = 0: h0 = |M11|, h1=|M00|
        h=[abs(M[1][1]),abs(M[0][0])]; x0=[sp.Rational(1,h[0]),sp.Rational(1,h[1])]
        k=[sp.Rational(v[r])/(x0[0]**S[r][0]*x0[1]**S[r][1]) for r in range(3)]
        F=[sum(k[r]*(x0[0]+x)**S[r][0]*(x0[1]+y)**S[r][1]*G[r][i] for r in range(3)) for i in range(2)]
        d,l1=l1_field([sp.expand(f) for f in F],[x,y],[0,0])
        signs.append(float(l1)); found+=1
    print(name,'Hopf points',found,'max l1',max(signs) if signs else None,'min',min(signs) if signs else None, 'num>=0:',sum(1 for s in signs if s>=0))
