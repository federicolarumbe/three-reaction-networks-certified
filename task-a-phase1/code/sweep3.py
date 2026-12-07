import pickle, numpy as np, sympy as sp, sys
from hopf_lib import Mmat, polys, x, y
nets=pickle.load(open('nets343.pkl','rb'))
lo,hi=int(sys.argv[1]),int(sys.argv[2])
ts=np.logspace(-9.03,9.07,3001)
def batch_roots(C):  # C: (T, d+1) highest first; returns list of (t_index, root)
    out=[]
    T,D=C.shape
    for deg in range(D-1,0,-1):
        lead=C[:,D-1-deg]
        mask=(lead!=0)&np.all(C[:,:D-1-deg]==0,axis=1) if D-1-deg>0 else (lead!=0)
        if not mask.any(): continue
        sub=C[mask][:,D-1-deg:]/lead[mask][:,None]
        n=sub.shape[0]
        comp=np.zeros((n,deg,deg))
        comp[:,0,:]=-sub[:,1:]
        for i in range(1,deg): comp[:,i,i-1]=1
        ev=np.linalg.eigvals(comp)
        ti=np.nonzero(mask)[0]
        for j in range(deg):
            r=ev[:,j]
            good=(np.abs(r.imag)<1e-9*np.maximum(1,np.abs(r)))&(r.real>0)
            out += list(zip(ti[good], r.real[good]))
    return out
res={}
for idx in range(lo,min(hi,len(nets))):
    M,k=Mmat(nets[idx])
    if round(np.linalg.det(M))==0: continue
    a1,a2,a3,G=polys(M)
    fa2=sp.lambdify((x,y),a2,'numpy'); gx=sp.lambdify((x,y),sp.diff(G,x),'numpy'); gy=sp.lambdify((x,y),sp.diff(G,y),'numpy')
    found=None
    for var,other in ((y,x),(x,y)):
        P=sp.Poly(G,var); cf=[sp.lambdify(other,c,'numpy') for c in P.all_coeffs()]
        C=np.stack([np.broadcast_to(np.asarray(f(ts),dtype=float),ts.shape) for f in cf],axis=1)
        for ti,r in batch_roots(C):
            t=ts[ti]; pt=(t,r) if var==y else (r,t)
            if fa2(*pt)>0 and abs(gx(*pt))+abs(gy(*pt))>1e-9*max(1,pt[0],pt[1])**2:
                found=(float(pt[0]),float(pt[1]));break
        if found:break
    res[idx]=found
pickle.dump(res,open(f'sw3_{lo}.pkl','wb'))
print(lo,'done',sum(1 for v in res.values() if v))
