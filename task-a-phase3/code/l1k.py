import sympy as sp, numpy as np
def l1_kuznetsov(F, xs, x0):
    """First Lyapunov coefficient (Kuznetsov) for planar F at x0; uses A with its trace removed."""
    n=2; sub=dict(zip(xs,x0))
    A=np.array([[float(sp.diff(F[i],xs[j]).subs(sub)) for j in range(n)] for i in range(n)])
    tr=np.trace(A); A=A-tr/2*np.eye(2)
    B=[[[float(sp.diff(F[i],xs[j],xs[k]).subs(sub)) for k in range(n)] for j in range(n)] for i in range(n)]
    C=[[[[float(sp.diff(F[i],xs[j],xs[k],xs[l]).subs(sub)) for l in range(n)] for k in range(n)] for j in range(n)] for i in range(n)]
    B=np.array(B); C=np.array(C)
    ev,V=np.linalg.eig(A); idx=np.argmax(ev.imag); om=ev[idx].imag
    if om<=0: return None
    q=V[:,idx]; evT,W=np.linalg.eig(A.T); j=np.argmin(np.abs(evT+1j*om)); p=W[:,j]
    p=p/np.conj(np.vdot(p,q))  # <p,q> = conj(p).q = 1
    Bf=lambda x,y: np.einsum('ijk,j,k->i',B,x,y); Cf=lambda x,y,z: np.einsum('ijkl,j,k,l->i',C,x,y,z)
    ip=lambda a,b: np.vdot(a,b)
    t1=ip(p,Cf(q,q,np.conj(q)))
    t2=-2*ip(p,Bf(q,np.linalg.solve(A,Bf(q,np.conj(q)))))
    t3=ip(p,Bf(np.conj(q),np.linalg.solve(2j*om*np.eye(2)-A,Bf(q,q))))
    return float(np.real(t1+t2+t3)/(2*om)), om, tr
if __name__=='__main__':
    x,y=sp.symbols('x y')
    print(l1_kuznetsov([-y+x*(x**2+y**2), x+y*(x**2+y**2)],(x,y),(0,0)))
