"""Independent checker for 'no nondegenerate Hopf bifurcation' certificates.
Rebuilds each network's mass-action Jacobian at a general positive equilibrium symbolically,
using only SymPy, and verifies the claimed certificate type."""
import json, sys, sympy as sp
h=sp.symbols('h0:3', positive=True); X=sp.symbols('x0:3', positive=True)
def char_coeffs(R):
    N=sp.Matrix([[b[i]-a[i] for a,b in R] for i in range(3)])
    ker=N.nullspace()
    assert len(ker)==1, 'kernel not 1-dim'
    v=ker[0]; v=v*sp.sign(v[0])
    # normalise to the primitive integer vector
    den=sp.ilcm(*[sp.fraction(c)[1] for c in v]); v=v*den; g=sp.igcd(*[int(c) for c in v]); v=v/g
    assert all(c>0 for c in v), 'kernel not positive'
    # every positive equilibrium x has flux lambda*v, so kappa_j = lambda v_j / x^{y_j}; lambda only rescales time.
    xs=[1/z for z in h]
    kap=[v[j]/sp.Mul(*[xs[i]**R[j][0][i] for i in range(3)]) for j in range(4)]
    f=[sum(N[i,j]*kap[j]*sp.Mul(*[X[m]**R[j][0][m] for m in range(3)]) for j in range(4)) for i in range(3)]
    sub=dict(zip(X,xs))
    J=sp.Matrix(3,3,lambda i,k: sp.simplify(sp.diff(f[i],X[k]).subs(sub)))
    a1=sp.expand(-J.trace()); a2=sp.expand(sum(J.extract([p,q],[p,q]).det() for p,q in [(0,1),(0,2),(1,2)])); a3=sp.expand(-J.det())
    return a1,a2,a3
def coeffs(e):
    return [] if e==0 else sp.Poly(e,*h).coeffs()
def positive_form(S):
    # every additive term is a positive constant times products of h's and even powers
    S=sp.sympify(S, locals={str(z):z for z in h})
    def ok(term):
        c,fs=term.as_coeff_mul()
        if c<=0: return False
        for f in fs:
            if f.is_Symbol and f in h: continue
            if f.is_Pow and f.base in h: continue
            if f.is_Pow and f.exp.is_even: continue
            if f.is_Add and positive_form_expr(f): continue
            return False
        return True
    def positive_form_expr(E): return all(ok(t) for t in sp.Add.make_args(E))
    return S, positive_form_expr(S)
def check(e):
    R=[(tuple(a),tuple(b)) for a,b in e['reactions']]
    a1,a2,a3=char_coeffs(R); G=sp.expand(a1*a2-a3)
    t=e['type'][:2]
    if t=='D:': return a3==0
    assert a3!=0
    if t=='C1': c=coeffs(a2); return all(x<=0 for x in c)
    if t=='C3': return G==0
    if t=='C2': c=coeffs(G); return G!=0 and (all(x>=0 for x in c) or all(x<=0 for x in c))
    if t=='C4':
        L=sum(sp.Rational(l)*z for l,z in zip(e['L'],h))
        Q=sp.expand(e['sign']*G - a2*L)
        return all(sp.Rational(l)>=0 for l in e['L']) and all(x>=0 for x in coeffs(Q)) and (L!=0 or Q!=0)
    if t=='C5':
        S,pos=positive_form(e['S'])
        return pos and sp.expand(G-S)==0
    if t=='L:':
        return G!=0 and all(sp.simplify(G.subs({h[0]:tt*h[2],h[1]:tt/(tt+1)*h[2]}))==0 for tt in [sp.Symbol('t',positive=True)])
    return False
if __name__=='__main__':
    certs=json.load(open(sys.argv[1])); lo,hi=int(sys.argv[2]),int(sys.argv[3])
    bad=[]; n=0
    for e in certs[lo:hi]:
        n+=1
        if not check(e): bad.append(e['index'])
    print(lo,hi,'checked',n,'failed',bad,flush=True)
