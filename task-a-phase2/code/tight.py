import sympy as sp, itertools, sys, json
from cadcheck import nonpos_on_quadrant, u, v
from age import terms
R=sp.Rational
nets=[{'case':'9','N':[[2,-1,2],[3,-1,1]]},{'case':'9','N':[[2,-1,4],[3,-1,2]]},{'case':'10','N':[[2,-1,4],[3,-1,2]]}]
def P(n,th):
    T=terms(n,0,*th); return sp.expand(sum(c*u**i*v**j for (i,j),c in T.items()))
import numpy as np
def numok(f):
    fl=sp.lambdify((u,v),f,'numpy')
    U,V=np.meshgrid(np.logspace(-3,3,120),np.logspace(-3,3,120))
    return np.max(fl(U,V))<=1e-12
if __name__=="__main__":
 for n in nets:
     found=None
     grid_a=[R(-k,6) for k in range(0,13)]
     for a in grid_a:
       for Bt in [R(-k,6) for k in range(0,40)]:
         for p in [R(k,12) for k in range(1,12)]:
           for Qt in [R(-k,12) for k in range(0,13)]:
             f=P(n,(a,Bt,p,Qt))
             if numok(f) and nonpos_on_quadrant(f):
                 found=(a,Bt,p,Qt); break
           if found: break
         if found: break
       if found: break
     print(n,found,flush=True)
 