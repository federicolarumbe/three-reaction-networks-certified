import sympy as sp
def l1_planar(F, vars_, eq):
    """Guckenheimer-Holmes first Lyapunov quantity a for planar F at equilibrium eq with tr J = 0, det J > 0."""
    x,y=vars_
    J=sp.Matrix(F).jacobian([x,y]).subs(eq)
    a,b,c,d=J[0,0],J[0,1],J[1,0],J[1,1]
    assert sp.simplify(a+d)==0
    w=sp.sqrt(sp.simplify(a*d-b*c))
    # change: (x,y) = eq + P (s,t) with P^{-1} J P = [[0,-w],[w,0]]; take P = [[b, 0],[ -a... ]]
    # Use P columns: p1 = (b, -a)?? choose standard: P = [[-b, 0],[a, w]]? verify numerically below
    s,t=sp.symbols('s t')
    for P in (sp.Matrix([[b,0],[-a,-w]]), sp.Matrix([[b,0],[-a,w]]), sp.Matrix([[-b,0],[a,w]]), sp.Matrix([[w,a],[0,c]]),sp.Matrix([[w,-a],[0,-c]])):
        if P.det()==0: continue
        Jn=sp.simplify(P.inv()*J*P)
        if sp.simplify(Jn-sp.Matrix([[0,-w],[w,0]]))==sp.zeros(2,2): break
    else: raise Exception('no P')
    X=sp.Matrix([eq[x],eq[y]])+P*sp.Matrix([s,t])
    Fn=P.inv()*sp.Matrix([Fi.subs({x:X[0],y:X[1]},simultaneous=True) for Fi in F])
    f,g=Fn[0],Fn[1]
    D=lambda h,*vs: sp.diff(h,*vs).subs({s:0,t:0})
    A=(D(f,s,s,s)+D(f,s,t,t)+D(g,s,s,t)+D(g,t,t,t))/16+(D(f,s,t)*(D(f,s,s)+D(f,t,t))-D(g,s,t)*(D(g,s,s)+D(g,t,t))-D(f,s,s)*D(g,s,s)+D(f,t,t)*D(g,t,t))/(16*w)
    return sp.simplify(A), w
if __name__=='__main__':
    # sanity: Hopf normal form x'=-y+x(x^2+y^2), y'=x+y(x^2+y^2) has a = 1
    x,y=sp.symbols('x y')
    print(l1_planar([-y+x*(x**2+y**2), x+y*(x**2+y**2)],(x,y),{x:0,y:0}))
