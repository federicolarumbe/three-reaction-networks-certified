import json, sympy as sp, itertools, numpy as np
from fractions import Fraction as F
from age import age_solve
from cadcheck import nonpos_on_quadrant, u, v
L=json.load(open('left_8.json'))
G2=[(c,N) for c,N in L if N[0][0]==2 and N[1][0]==3]
def P0(case,N,th):
    a,Bt,p,Qt=[sp.Rational(str(x)) for x in th]; r=0
    (c1,c2,c3),(d1,d2,d3)=N
    if case=='9':
        T={(0,2):a*c3,(1,1):d3*(Bt+r),(1,2):-a+c3*p+d3*Qt-1,(2,1):a*c1+d2*(Bt+r)+2*c1,(2,2):d2*Qt-p,(3,0):d1*Bt,(3,1):c1*p+d1*Qt}
    else:
        T={(0,1):a*c3,(1,0):d3*Bt,(1,1):c3*p+d3*Qt,(1,2):-a-1,(2,1):a*c1+d2*(Bt+r)+2*c1,(2,2):d2*Qt-p,(3,0):d1*Bt,(3,1):c1*p+d1*Qt}
    return sum(cf*u**i*v**j for (i,j),cf in T.items())
res={}
for case,N in G2:
    s=age_solve({'case':case,'N':N},0)
    th=s[1]; found=None
    for den in (2,3,4,6,8,12,16,24,30,48,60,100,200,500,1000):
        cand=[F(x).limit_denominator(den) for x in th]
        f=P0(case,N,cand)
        if f!=0 and nonpos_on_quadrant(f): found=[str(x) for x in cand]; break
    res[str((case,N))]=found
    print(case,N,found,flush=True)
json.dump(res,open('g2_certs.json','w'))
