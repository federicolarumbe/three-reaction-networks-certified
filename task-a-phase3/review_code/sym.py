import sympy as sp
def setup(S, elim):
    # S: list of 3 sources (species X,Y,Z). G[i][k] change of species i in reaction k.
    v=sp.symbols('v0:3',positive=True)
    G=[[sp.Symbol(f'G{i}{k}') for k in range(3)] for i in range(3)]
    sub={}
    for i,k in enumerate(elim):
        sub[G[i][k]]=sp.solve(sum(v[kk]*G[i][kk] for kk in range(3)),G[i][k])[0]
    Gm=sp.Matrix(3,3,lambda i,k:G[i][k]).subs(sub)
    M=Gm*sp.diag(*v)*sp.Matrix(S)
    d=[sp.expand(M[i,i]) for i in range(3)]
    m=[sp.expand(M.extract([j for j in range(3) if j!=s],[j for j in range(3) if j!=s]).det()) for s in range(3)]
    return G,v,M,d,m,sub
def signcheck(expr, G, S, v, fixed):
    """substitute G[i][k] = lb + u (u>=0) where lb = -S[k][i]; fixed: dict of exact values. Return coefficient signs."""
    rep={}; us=[]
    for i in range(3):
        for k in range(3):
            g=G[i][k]
            if g in fixed: rep[g]=fixed[g]; continue
            if expr.has(g):
                u=sp.Symbol(f'u{i}{k}',nonnegative=True); us.append(u); rep[g]=-S[k][i]+u
    e=sp.expand(sp.together(expr.subs(rep)))
    num,den=sp.fraction(sp.together(e))
    P=sp.Poly(sp.expand(num),*(us+list(v)))
    coeffs=P.coeffs()
    return num,den,(all(c<=0 for c in coeffs),all(c>=0 for c in coeffs))
