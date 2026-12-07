import pickle, sympy as sp, sys, numpy as np
from hopf_lib import Mmat
from hopf_lib import polys
nets=pickle.load(open('nets343.pkl','rb'))
names='XYZ'
def cs(c):
    t=[]
    for i,n in enumerate(c):
        if n==1:t.append(names[i])
        elif n==2:t.append('2'+names[i])
    return '+'.join(t) or '0'
for i in map(int,sys.argv[1:]):
    net=nets[i]; M,k=Mmat(net)
    a1,a2,a3,G=polys(M)
    print(i,', '.join(cs(a)+'->'+cs(b) for a,b in net),'flux',k)
    print('  M=',M.tolist()); print('  a2=',a2); print('  G=',sp.factor(G))
