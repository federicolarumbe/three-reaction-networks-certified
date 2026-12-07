"""Independent checker for Hopf certificates of mass-action networks.
Uses only SymPy exact arithmetic; shares no code with the search scripts.
A certificate gives reactions, an equilibrium x* (exact, possibly with square roots),
and claims a sign for the first Lyapunov coefficient. Rate constants are rebuilt as
kappa_j = v_j / x*^{y_j}, with v the positive kernel vector of the stoichiometric matrix,
so x* is an equilibrium by construction; the checker still verifies f(x*) = 0 exactly."""
import json, sys, sympy as sp
X=sp.symbols('x0:3'); s=sp.symbols('s')
def build(reactions, xs, hdir=None):
    N=sp.Matrix([[b[i]-a[i] for a,b in reactions] for i in range(3)])
    ker=N.nullspace(); assert len(ker)==1
    v=ker[0]; v=v if v[0]>0 else -v
    assert all(c>0 for c in v), 'kernel not positive'
    return N, v
def mon(a,xx): return sp.Mul(*[xx[i]**a[i] for i in range(3)])
def check(cert):
    R=[(tuple(a),tuple(b)) for a,b in cert['reactions']]
    N,v=build(R,None)
    h=[sp.sympify(t) for t in cert['h']]
    assert all(sp.N(t,50)>0 for t in h)
    xs=[1/t for t in h]
    kap=[sp.nsimplify(v[j])/mon(R[j][0],xs) for j in range(4)]
    f=[sum((R[j][1][i]-R[j][0][i])*kap[j]*mon(R[j][0],X) for j in range(4)) for i in range(3)]
    sub=dict(zip(X,xs))
    assert all(sp.simplify(fi.subs(sub))==0 for fi in f), 'not an equilibrium'
    J=sp.Matrix(3,3,lambda i,j: sp.diff(f[i],X[j]).subs(sub)).applyfunc(sp.radsimp)
    a1=-J.trace(); a2=sp.radsimp(sum(J.extract([p,q],[p,q]).det() for p,q in [(0,1),(0,2),(1,2)])); a3=-J.det()
    G=sp.radsimp(sp.expand(a1*a2-a3))
    assert sp.simplify(G)==0, 'not on Hopf set'
    assert sp.N(a2,60)>0 and sp.simplify(a3)!=0
    # transversality along family h(s)=h+s*e_k: kappa(s) chosen so x(s)=1/h(s) stays an equilibrium;
    # Jacobian then equals J(s)=N diag(v) Y^T diag(h(s)) (scaled), and dRe(lambda)/ds = -G'(0)/(2(a1^2+a2)).
    Y=sp.Matrix([list(a) for a,b in R])
    Mm=N*sp.diag(*v)*Y
    trans=False
    for k in range(3):
        hs=[h[i]+(s if i==k else 0) for i in range(3)]
        Js=Mm*sp.diag(*hs)
        b1=-Js.trace(); b2=sum(Js.extract([p,q],[p,q]).det() for p,q in [(0,1),(0,2),(1,2)]); b3=-Js.det()
        # sanity: Js at s=0 equals J
        if k==0: assert all(sp.simplify(z)==0 for z in (Js.subs(s,0)-J))
        dG=sp.diff(b1*b2-b3,s).subs(s,0)
        if sp.simplify(dG)!=0: trans=True; break
    assert trans, 'no transversal direction'
    # first Lyapunov coefficient (Kuznetsov), exact then 100-digit sign
    w=sp.sqrt(a2); I=sp.I
    A=J
    q=(A-I*w*sp.eye(3)).nullspace(simplify=True)
    assert len(q)==1; q=q[0]
    p=(A.T+I*w*sp.eye(3)).nullspace(simplify=True)[0]
    nq=(p.conjugate().T*q)[0]; p=p/sp.conjugate(nq)
    def B(u,z): return sp.Matrix([sum(sp.diff(f[i],X[j],X[l]).subs(sub)*u[j]*z[l] for j in range(3) for l in range(3)) for i in range(3)])
    def C(u,z,t): return sp.Matrix([sum(sp.diff(f[i],X[j],X[l],X[m]).subs(sub)*u[j]*z[l]*t[m] for j in range(3) for l in range(3) for m in range(3)) for i in range(3)])
    qb=q.conjugate()
    ip=lambda u,z:(u.conjugate().T*z)[0]
    val=ip(p,C(q,q,qb))-2*ip(p,B(q,A.LUsolve(B(q,qb))))+ip(p,B(qb,(2*I*w*sp.eye(3)-A).LUsolve(B(q,q))))
    l1=sp.re(val)/(2*w)
    l1c=sp.N(l1,100)
    assert abs(sp.im(l1c))<sp.Float('1e-80',100), 'l1 not real'
    l1n=sp.re(l1c)
    sg=1 if l1n>sp.Float('1e-60',100) else (-1 if l1n<-sp.Float('1e-60',100) else 0)
    return sg, float(l1n)
if __name__=='__main__':
    certs=json.load(open(sys.argv[1]))
    lo,hi=int(sys.argv[2]),int(sys.argv[3])
    res=[]
    for c in certs[lo:hi]:
        for typ,ce in c['certs'].items():
            sg,val=check({'reactions':c['reactions'],'h':ce['h']})
            ok=(sg==ce['l1_sign'])
            res.append((c['index'],typ,ok,sg,val))
            print(c['index'],typ,'OK' if ok else 'FAIL',sg,'%.3e'%val,flush=True)
    json.dump(res,open(f'check_{lo}.json','w'))
