import pickle, numpy as np, sympy as sp, sys
from hopf_lib import Mmat, polys, x, y
nets=pickle.load(open('nets343.pkl','rb'))
ids=pickle.load(open('h2_nets.pkl','rb'))
X=sp.symbols('X0:3')
def hopf_points(G,a2,n=60):
    pts=[]
    ts=np.logspace(-4.03,4.07,4001)
    fa2=sp.lambdify((x,y),a2,'numpy'); gx=sp.lambdify((x,y),sp.diff(G,x)); gy=sp.lambdify((x,y),sp.diff(G,y))
    for var,other in ((y,x),(x,y)):
        P=sp.Poly(G,var); cf=P.all_coeffs()
        for t in ts[::20]:
            c=[float(cc.subs(other,t)) for cc in cf]
            while c and c[0]==0: c=c[1:]
            if len(c)<2: continue
            for r in np.roots(c):
                if abs(r.imag)<1e-10 and r.real>1e-3 and r.real<1e3:
                    pt=(t,r.real) if var==y else (r.real,t)
                    if fa2(*pt)>1e-9 and abs(gx(*pt))+abs(gy(*pt))>1e-6: pts.append(pt)
    return pts
def l1_at(net,k,h):
    xs=[1/h[0],1/h[1],1.0]
    f=[0,0,0]
    for (a,b),v in zip(net,k):
        mon=1
        for i in range(3): mon*=X[i]**a[i]
        kap=v/np.prod([xs[i]**a[i] for i in range(3)])
        for i in range(3): f[i]+= (b[i]-a[i])*kap*mon
    sub={X[i]:xs[i] for i in range(3)}
    A=np.array([[float(sp.diff(f[i],X[j]).subs(sub)) for j in range(3)] for i in range(3)])
    Bt=np.array([[[float(sp.diff(f[i],X[j],X[l]).subs(sub)) for l in range(3)] for j in range(3)] for i in range(3)])
    Ct=np.array([[[[float(sp.diff(f[i],X[j],X[l],X[m]).subs(sub)) for m in range(3)] for l in range(3)] for j in range(3)] for i in range(3)])
    ev,V=np.linalg.eig(A)
    j=np.argmax(ev.imag); w=ev[j].imag
    if w<=1e-9 or abs(ev[j].real)>1e-6*max(1,abs(w)): return None, ev
    q=V[:,j]
    evT,W=np.linalg.eig(A.T); jj=np.argmin(np.abs(evT-(-1j*w))); p=W[:,jj]
    p=p/np.conj(np.conj(p)@q)  # want conj(p).q =1
    B=lambda u,v: np.einsum('ijl,j,l->i',Bt,u,v)
    C=lambda u,v,z: np.einsum('ijlm,j,l,m->i',Ct,u,v,z)
    ip=lambda a,b: np.conj(a)@b
    qb=np.conj(q)
    val=ip(p,C(q,q,qb)) - 2*ip(p,B(q,np.linalg.solve(A,B(q,qb)))) + ip(p,B(qb,np.linalg.solve(2j*w*np.eye(3)-A,B(q,q))))
    return val.real/(2*w), ev
if __name__=="__main__":
    out={}
    for idx in ids:
        net=nets[idx]; M,k=Mmat(net); a1,a2,a3,G=polys(M)
        pts=hopf_points(G,a2)
        vals=[]
        for h in pts:
            l,ev=l1_at(net,k,h)
            if l is not None:
                # scale-free: normalise by w-ish magnitude
                vals.append(l)
        out[idx]=(len(pts),vals)
        vs=np.array(vals)
        print(idx,len(pts),'min %.3g max %.3g'%(vs.min(),vs.max()) if len(vs) else 'none', flush=True)
    pickle.dump(out,open('lyap.pkl','wb'))
