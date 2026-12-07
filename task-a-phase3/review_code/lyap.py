import sympy as sp, mpmath as mp
mp.mp.dps=40
def l1_field(F, z, z0):
    """F: list of 2 sympy exprs in z=(z1,z2), equilibrium z0. returns (omega^2, l1)"""
    sub=dict(zip(z,z0))
    A=sp.Matrix(F).jacobian(z).subs(sub)
    tr=A.trace(); det=A.det()
    assert sp.simplify(tr)==0, tr
    if det<=0: return det,None
    om=mp.sqrt(mp.mpf(sp.Rational(det).p)/sp.Rational(det).q)
    An=mp.matrix([[mp.mpf(sp.Rational(A[i,j]).p)/sp.Rational(A[i,j]).q for j in range(2)] for i in range(2)])
    # q: A q = i om q
    a,b=An[0,0],An[0,1]
    q=mp.matrix([b, 1j*om-a]) if abs(b)>1e-30 else mp.matrix([1j*om-An[1,1], An[1,0]])
    AT=An.T
    p=mp.matrix([AT[0,1], -1j*om-AT[0,0]]) if abs(AT[0,1])>1e-30 else mp.matrix([-1j*om-AT[1,1],AT[1,0]])
    # normalize <p,q> = conj(p).q = 1
    s=sum(mp.conj(p[i])*q[i] for i in range(2)); p=p*(1/mp.conj(s))
    D2=[[[mp.mpf(0)]*2 for _ in range(2)] for _ in range(2)]
    D3=[[[[mp.mpf(0)]*2 for _ in range(2)] for _ in range(2)] for _ in range(2)]
    for i in range(2):
        for j in range(2):
            for k in range(2):
                e=sp.Rational(sp.diff(F[i],z[j],z[k]).subs(sub)); D2[i][j][k]=mp.mpf(e.p)/e.q
                for l in range(2):
                    e=sp.Rational(sp.diff(F[i],z[j],z[k],z[l]).subs(sub)); D3[i][j][k][l]=mp.mpf(e.p)/e.q
    B=lambda x,y: mp.matrix([sum(D2[i][j][k]*x[j]*y[k] for j in range(2) for k in range(2)) for i in range(2)])
    Cc=lambda x,y,w: mp.matrix([sum(D3[i][j][k][l]*x[j]*y[k]*w[l] for j in range(2) for k in range(2) for l in range(2)) for i in range(2)])
    qb=mp.matrix([mp.conj(q[0]),mp.conj(q[1])])
    ip=lambda x,y: sum(mp.conj(x[i])*y[i] for i in range(2))
    t1=ip(p,Cc(q,q,qb))
    t2=ip(p,B(q, mp.lu_solve(An,B(q,qb))))
    t3=ip(p,B(qb, mp.lu_solve(2j*om*mp.eye(2)-An, B(q,q))))
    return det, mp.re(t1-2*t2+t3)/(2*om)
def l1_network(S,G,v,h):
    """3-species network with rank 2. equilibrium x=1/h, rates k=v/x^S."""
    x0=[1/sp.Rational(hi) for hi in h]
    k=[sp.Rational(v[r])/sp.prod([x0[i]**S[r][i] for i in range(3)]) for r in range(3)]
    z1,z2=sp.symbols('z1 z2')
    # basis of stoich subspace: pick two independent reaction vectors
    import itertools
    for a,b in itertools.combinations(range(3),2):
        U=sp.Matrix([G[a],G[b]]).T
        if U.rank()==2: break
    X=sp.Matrix(x0)+U*sp.Matrix([z1,z2])
    f=sp.zeros(3,1)
    for r in range(3):
        f+=k[r]*sp.prod([X[i]**S[r][i] for i in range(3)])*sp.Matrix(G[r])
    Fz=(U.T*U).inv()*U.T*f
    return l1_field([sp.expand(Fz[0]),sp.expand(Fz[1])],[z1,z2],[0,0])
if __name__=='__main__':
    # sanity: Selkov-like / brusselator-like planar check via a known supercritical example would go here
    pass
