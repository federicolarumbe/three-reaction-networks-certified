import sympy as sp
# planar network, species A,B; sources s_k; changes (p_k,q_k); kernel w>0. J = M diag(1/x)
def planar(S):
    w=sp.symbols('w0:3',positive=True); p=sp.symbols('p0:3'); q=sp.symbols('q0:3')
    return w,p,q
w=sp.symbols('w0:3',positive=True); p=list(sp.symbols('p0:3')); q=list(sp.symbols('q0:3'))
def M_of(S,elim):
    P=p[:];Q=q[:]
    P[elim[0]]=sp.solve(sum(w[k]*p[k] for k in range(3)),p[elim[0]])[0]
    Q[elim[1]]=sp.solve(sum(w[k]*q[k] for k in range(3)),q[elim[1]])[0]
    Gm=sp.Matrix([P,Q]); return sp.expand(Gm*sp.diag(*w)*sp.Matrix(S))
# {2Y, Y, 2X}: r0 2Y, r1 Y, r2 2X ; species order (X,Y)
S=[[0,2],[0,1],[2,0]]
M=M_of(S,(1,1)); print('{2Y,Y,2X} M=',M, ' det=',sp.factor(M.det()))
# constraints: p0,p1>=0 (X not in sources 0,1), q2>=0 ; p2>=-2, q0>=-2
# X kernel: w0 p0 + w1 p1 + w2 p2 = 0 -> p2<=0
# test claim 'if p2<0, det>0 impossible' : find example
ex={p[0]:0,p[2]:-1,q[0]:-1,q[2]:0,w[0]:1,w[1]:1,w[2]:1}
print('example p2=-1,q0=-1,p0=0,q2=0: det=',M.det().subs(ex),' diag=',[M[0,0].subs(ex),M[1,1].subs(ex)])
