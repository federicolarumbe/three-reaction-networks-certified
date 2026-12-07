import pickle, sympy as sp, sys
from hopf_lib import Mmat
nets=pickle.load(open('nets343.pkl','rb'))
t=sp.symbols('t',positive=True); W=sp.symbols('W',positive=True)
X=sp.symbols('x0:3')
for i in map(int,sys.argv[1:]):
    net=nets[i]; M,k=Mmat(net)
    h=[t, t/(t+1), sp.Integer(1)]
    xs=[1/z for z in h]
    kap=[sp.Integer(v)/sp.Mul(*[xs[j]**a[j] for j in range(3)]) for (a,b),v in zip(net,k)]
    f=[sum((b[r]-a[r])*kp*sp.Mul(*[X[j]**a[j] for j in range(3)]) for (a,b),kp in zip(net,kap)) for r in range(3)]
    sub=dict(zip(X,xs))
    assert all(sp.simplify(fi.subs(sub))==0 for fi in f)
    A=sp.Matrix(3,3,lambda r,c: sp.simplify(sp.diff(f[r],X[c]).subs(sub)))
    a1=-A.trace(); a2=sp.simplify(sum(A.extract([p,q],[p,q]).det() for p,q in [(0,1),(0,2),(1,2)])); a3=-A.det()
    print(i,'G=',sp.simplify(a1*a2-a3),'a2=',sp.factor(a2))
    w2=sp.factor(a2)
    red=lambda e: sp.cancel(sp.expand(e).subs(W**2,w2)) 
    def rd(e):
        e=sp.expand(e)
        p=sp.Poly(e,W)
        out=0
        for (d,),c in zip(p.monoms(),p.coeffs()):
            out+=c*w2**(d//2)*W**(d%2)
        return sp.expand(sp.together(out))
    I=sp.I
    Bm=lambda r: A - r*sp.eye(3)
    def kern(Mx):
        for r1,r2 in [(0,1),(0,2),(1,2)]:
            v=Mx[r1,:].cross(Mx[r2,:]).T
            v=v.applyfunc(rd)
            if any(sp.simplify(z)!=0 for z in v): return v
    q=kern(A-I*W*sp.eye(3)); p=kern(A.T+I*W*sp.eye(3))
    # check eigen relation
    chk=(A*q-I*W*q).applyfunc(rd).applyfunc(sp.simplify); assert all(z==0 for z in chk), chk
    nq=rd((p.conjugate().T*q)[0])
    Bt=lambda u,v: sp.Matrix([sum(sp.diff(f[r],X[a],X[b]).subs(sub)*u[a]*v[b] for a in range(3) for b in range(3)) for r in range(3)])
    Ct=lambda u,v,z: sp.Matrix([sum(sp.diff(f[r],X[a],X[b],X[c]).subs(sub)*u[a]*v[b]*z[c] for a in range(3) for b in range(3) for c in range(3)) for r in range(3)])
    qb=q.conjugate()
    ipu=lambda u,v: (u.conjugate().T*v)[0]
    s1=Bt(q,qb).applyfunc(rd); y1=A.LUsolve(s1).applyfunc(rd)
    s2=Bt(q,q).applyfunc(rd); M2=(2*I*W*sp.eye(3)-A)
    y2=M2.adjugate()*s2; d2=rd(M2.det())
    num=rd(ipu(p,Ct(q,q,qb)))*rd(d2) - 2*rd(ipu(p,Bt(q,y1)))*rd(d2) + rd(ipu(p,Bt(qb,y2)))
    # true value = num/(d2*conj(nq)) ; take real part after rationalising
    den=rd(d2*nq)
    full=rd(num*sp.conjugate(den))
    dd=rd(den*sp.conjugate(den))
    re_full=rd(sp.re(sp.expand(full)))
    print(i,'Re numerator of l1 (should be 0):',sp.simplify(re_full),' denominator:',sp.factor(dd))
