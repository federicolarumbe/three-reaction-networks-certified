import json, numpy as np, cvxpy as cp, sys
left=json.load(open('left910.json'))
def terms(n,r,a,Bt,p,Qt):
    # Bt = b*r, Qt = q*r
    (c1,c2,c3),(d1,d2,d3)=n['N']
    if n['case']=='9':
        return {(0,2):a*c3,(1,1):d3*(Bt+r),(1,2):-a+c3*p+d3*Qt-1,(2,1):a*c1+d2*(Bt+r)+2*c1,(2,2):d2*Qt-p,(3,0):d1*Bt,(3,1):c1*p+d1*Qt}
    return {(0,1):a*c3,(1,0):d3*Bt,(1,1):c3*p+d3*Qt,(1,2):-a-1,(2,1):a*c1+d2*(Bt+r)+2*c1,(2,2):d2*Qt-p,(3,0):d1*Bt,(3,1):c1*p+d1*Qt}
def basis_for(support):
    from itertools import product
    pts=np.array(support)
    # lattice points in convex hull (2D) via half-plane test
    from scipy.spatial import ConvexHull
    hull=ConvexHull(pts)
    out=[]
    for i,j in product(range(5),range(5)):
        if all(np.dot(eq[:2],[i,j])+eq[2]<=1e-9 for eq in hull.equations): out.append((i,j))
    return out
def solve(n,r):
    a,Bt,p,Qt=[cp.Variable() for _ in range(4)]
    T=terms(n,r,a,Bt,p,Qt)
    basis=basis_for(list(T.keys()))
    k=len(basis); Q=cp.Variable((k,k),symmetric=True); eps=cp.Variable()
    gram={}
    for x,(i1,j1) in enumerate(basis):
        for y,(i2,j2) in enumerate(basis):
            gram.setdefault((i1+i2,j1+j2),[]).append(Q[x,y])
    # identity in (u,v) after s^2=u: -P(u,v) = sum over Gram where exponents (i1+i2, j1+j2) refer to sqrt powers -> use doubled
    # Use variables s,t with basis s^i t^j ; product s^(i1+i2) t^(j1+j2); -P(s^2,t^2) has only even powers
    cons=[Q-eps*np.eye(k)>>0, eps<=1]
    mons=set(gram)|{(2*i,2*j) for (i,j) in T}
    # but basis indices here are for u,v monomials... adjust: basis in s,t space = lattice points of hull of support (u,v exps) -> s^i t^j with (i,j) in hull of T-support
    for m in mons:
        tgt=-T[(m[0]//2,m[1]//2)] if (m[0]%2==0 and m[1]%2==0 and (m[0]//2,m[1]//2) in T) else 0
        cons.append(sum(gram.get(m,[]))==tgt)
    cons+=[cp.abs(v)<=100 for v in (a,Bt,p,Qt)]
    pr=cp.Problem(cp.Maximize(eps),cons)
    pr.solve(solver='CLARABEL')
    return pr.status, eps.value, [float(z.value) for z in (a,Bt,p,Qt)] if eps.value is not None else None, basis
if __name__=='__main__':
    for k in [int(x) for x in sys.argv[1:]]:
        n=left[k]; row=[]
        for r in [0,1e-3,0.1,1,10,100,1e4]:
            st,e,th,_=solve(n,r)
            row.append('%g:%s'%(r,'ok%.1e'%e if e is not None and e>1e-7 else 'X'))
        print(k,n['case'],n['N'],' '.join(row),flush=True)
