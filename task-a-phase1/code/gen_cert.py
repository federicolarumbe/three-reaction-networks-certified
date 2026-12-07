import pickle, itertools, json, sys
import numpy as np, sympy as sp
from fractions import Fraction as F
from math import isqrt
from hopf_lib import Mmat
from qfield import E, sign_real
nets=pickle.load(open('nets343.pkl','rb'))
cls=pickle.load(open('classes.pkl','rb'))
L=pickle.load(open('lyap.pkl','rb'))
H=sp.symbols('h0:3')
def is_sq(q):
    q=F(q)
    if q<0: return False
    n,d=q.numerator,q.denominator
    return isqrt(n)**2==n and isqrt(d)**2==d
def sqrtF(q): return F(isqrt(q.numerator),isqrt(q.denominator))
def exact_l1(net,k,h):
    # returns (a,b,r) with l1*(positive factor) = a + b sqrt(r); sign is what matters
    x=[1/hi for hi in h]
    kap=[F(v)*np.prod([1]) for v in k]
    kap=[]
    for (a,b),v in zip(net,k):
        m=F(1)
        for i in range(3): m*=x[i]**a[i]
        kap.append(F(v)/m)
    # derivatives of f at x: f_i = sum_j (b-a)_i kap_j x^a_j
    def dmon(a,idx):
        # derivative of x^a w.r.t. variables in idx (tuple), evaluated at x
        e=list(a); c=F(1)
        for t in idx:
            if e[t]==0: return F(0)
            c*=e[t]; e[t]-=1
        for i in range(3): c*=x[i]**e[i]
        return c
    A=[[sum((b[i]-a[i])*kp*dmon(a,(j,)) for (a,b),kp in zip(net,kap)) for j in range(3)] for i in range(3)]
    Bt=[[[sum((b[i]-a[i])*kp*dmon(a,(j,l)) for (a,b),kp in zip(net,kap)) for l in range(3)] for j in range(3)] for i in range(3)]
    Ct=[[[[sum((b[i]-a[i])*kp*dmon(a,(j,l,m)) for (a,b),kp in zip(net,kap)) for m in range(3)] for l in range(3)] for j in range(3)] for i in range(3)]
    tr=A[0][0]+A[1][1]+A[2][2]
    a2=sum(A[p][p]*A[q][q]-A[p][q]*A[q][p] for p,q in [(0,1),(0,2),(1,2)])
    det=(A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])-A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])+A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0]))
    a1=-tr; a3=-det
    assert a2>0 and a1*a2==a3 and a3!=0, (a1,a2,a3)
    E.r=a2
    if is_sq(a2):
        w=E(sqrtF(a2)); E.r=F(1)  # representation unused for w
    else: w=E(0,1)
    iw=w*E(0,0,1)
    def cross(u,v): return [u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0]]
    def kernel(Mx):
        for r1,r2 in [(0,1),(0,2),(1,2)]:
            q=cross(Mx[r1],Mx[r2])
            if not all(z.iszero() for z in q): return q
        raise ValueError
    AmI=[[E(A[i][j])-(iw if i==j else 0) for j in range(3)] for i in range(3)]
    q=kernel(AmI)
    ATp=[[E(A[j][i])+(iw if i==j else 0) for j in range(3)] for i in range(3)]
    p=kernel(ATp)
    # check
    for i in range(3):
        assert (sum((E(A[i][j])*q[j] for j in range(3)),E())-iw*q[i]).iszero()
    ip=lambda u,v: sum((u[i].conj()*v[i] for i in range(3)),E())
    s=ip(p,q); p=[pi/(s.conj()) for pi in p]   # make conj(p).q = 1: scale p by 1/conj(s)
    assert (ip(p,q)-1).iszero()
    def B(u,v): return [sum((u[j]*v[l]*Bt[i][j][l] for j in range(3) for l in range(3)),E()) for i in range(3)]
    def C(u,v,z): return [sum((u[j]*v[l]*z[m]*Ct[i][j][l][m] for j in range(3) for l in range(3) for m in range(3)),E()) for i in range(3)]
    def solve(Mx,b):
        Mx=[row[:]+[b[i]] for i,row in enumerate(Mx)]
        n=3
        for c in range(n):
            piv=next(r for r in range(c,n) if not Mx[r][c].iszero())
            Mx[c],Mx[piv]=Mx[piv],Mx[c]
            inv=Mx[c][c].inv()
            Mx[c]=[z*inv for z in Mx[c]]
            for r in range(n):
                if r!=c and not Mx[r][c].iszero():
                    f=Mx[r][c]; Mx[r]=[Mx[r][t]-f*Mx[c][t] for t in range(n+1)]
        return [Mx[i][n] for i in range(n)]
    Ae=[[E(A[i][j]) for j in range(3)] for i in range(3)]
    qb=[z.conj() for z in q]
    t1=ip(p,C(q,q,qb))
    t2=ip(p,B(q,solve(Ae,B(q,qb))))
    M2=[[(2*iw if i==j else E(0))-Ae[i][j] for j in range(3)] for i in range(3)]
    t3=ip(p,B(qb,solve(M2,B(q,q))))
    val=(t1-2*t2+t3).real()   # l1 = val/(2 omega), omega>0, so sign(l1)=sign(val)
    if is_sq(a2): return int(sign_real(val.a,0,F(1))), kap, x
    return int(sign_real(val.a,val.b,a2)), kap, x
def G_poly(M):
    J=sp.Matrix(3,3,lambda a,b:int(M[a,b])*H[b])
    a1=-J.trace(); a2=sum(J.extract([p,q],[p,q]).det() for p,q in [(0,1),(0,2),(1,2)]); a3=-J.det()
    return sp.expand(a1*a2-a3), sp.expand(a2)
def rational_points(net,M,G,a2,numpts):
    # numpts: numerical (x,y) with h=(x,y,1). Yield exact rational h on G=0 with a2>0, grad != 0
    gradG=[sp.diff(G,v) for v in H]
    for (xv,yv) in numpts:
        hnum=[xv,yv,1.0]
        for var in range(3):
            others=[i for i in range(3) if i!=var]
            for den in (1,2,3,4,5,6,8,10,12,16,20,25,50,100,1000):
                vals={H[i]:F(hnum[i]).limit_denominator(den) for i in others}
                if any(v<=0 for v in vals.values()): continue
                P=sp.Poly(G.subs({k:sp.Rational(v.numerator,v.denominator) for k,v in vals.items()}),H[var])
                if P.degree()<1: continue
                for rt in sp.roots(P,filter='Q').keys() if P.degree()>2 else sp.roots(P).keys():
                    if not rt.is_Rational or rt<=0: continue
                    hh=[None]*3
                    for i in others: hh[i]=vals[H[i]]
                    hh[var]=F(int(rt.p),int(rt.q))
                    sub={H[i]:sp.Rational(hh[i].numerator,hh[i].denominator) for i in range(3)}
                    if a2.subs(sub)>0 and any(g.subs(sub)!=0 for g in gradG):
                        yield hh, [int(g.subs(sub)) if g.subs(sub).is_Integer else str(g.subs(sub)) for g in gradG]
if __name__=='__main__':
    import numpy.random as npr
    from lyap import hopf_points  # numerical guide only
    out=[]
    for members in cls.values():
        for (i,s,_,_) in members:
            if 'zero' in s: continue
            net=nets[i]; M,k=Mmat(net); G,a2=G_poly(M)
            from hopf_lib import polys, x, y
            _,a2n,_,Gn=polys(M)
            pts=hopf_points(Gn,a2n)
            npr.default_rng(i).shuffle(pts)
            need=set(s); got={}
            for hh,grad in rational_points(net,M,G,a2,pts[:80]):
                sg,kap,xx=exact_l1(net,k,hh)
                key={-1:'super',1:'sub',0:'zero'}[sg]
                if key in need and key not in got:
                    got[key]={'h':[str(v) for v in hh],'x':[str(v) for v in xx],'kappa':[str(v) for v in kap],'grad_G_h':grad,'l1_sign':sg}
                if set(got)>=need: break
            out.append({'index':i,'reactions':[[list(a),list(b)] for a,b in net],'numerical_types':sorted(s),'certs':got})
            print(i,sorted(s),sorted(got),flush=True)
    json.dump(out,open('certs.json','w'),indent=1)
