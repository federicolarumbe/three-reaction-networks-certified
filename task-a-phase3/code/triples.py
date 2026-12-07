import sympy as sp
def analyze(name,S,elim_rows):
    g=sp.symbols('g1:10',real=True); v=sp.symbols('v1:4',positive=True)
    G=sp.Matrix(3,3,g)  # G[i,k]: species i, reaction k
    S=sp.Matrix(S)
    M=G*sp.diag(*v)*S
    # kernel: sum_k v_k G[i,k]=0 -> eliminate G[i,k_i] for given k_i per species
    sub={}
    for i,k in enumerate(elim_rows):
        sub[G[i,k]]=sp.solve(sum(v[kk]*G[i,kk] for kk in range(3)),G[i,k])[0]
    Ms=sp.simplify(M.subs(sub))
    print('==',name,'  sources rows',S.tolist())
    print(' G =',G.tolist(),' eliminated',[G[i,k] for i,k in enumerate(elim_rows)])
    for i,s in enumerate('XYZ'): print(' d_%s ='%s, sp.factor(Ms[i,i]))
    for s in range(3):
        k=[j for j in range(3) if j!=s]
        print(' m_%s ='%'XYZ'[s], sp.factor(Ms.extract(k,k).det()))
    return G,v,Ms,sub
if __name__=='__main__':
    # T2: reactions k=0: Z, k=1: 2Y, k=2: X+Y
    analyze('T2 {Z,2Y,X+Y}',[[0,0,1],[0,2,0],[1,1,0]],[2,1,0])
    # T3: k=0: 2X, k=1: Y+Z, k=2: 2Z
    analyze('T3 {2X,Y+Z,2Z}',[[2,0,0],[0,1,1],[0,0,2]],[0,1,2])
