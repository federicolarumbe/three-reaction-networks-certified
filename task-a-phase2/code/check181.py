"""Independent check: every one of the 181 leftover networks (targets up to 8 molecules) has a Dulac certificate
B = u^a v^b exp(p u + q v), with Bt=b*r, Qt=q*r, such that P(u,v,r) = u v div(B F)/B <= 0 on the open quadrant for all r>0.
P is affine in r once theta(r) is affine in r, so it suffices that P|_{r-coefficient 0} <= 0 and the r-coefficient <= 0 (exact CAD check).
The one network without a rational certificate (case 10, c=(2,-1,4), d=(3,-1,2)) is checked separately (Lienard certificate)."""
import json, sympy as sp
from cadcheck import nonpos_on_quadrant, u, v
R=sp.Rational; r=sp.Symbol('r',positive=True)
def P(case,N,a,Bt,p,Qt):
    (c1,c2,c3),(d1,d2,d3)=N
    s = v if case=='9' else 1
    # direct definition, not the age.py term table: B=u^a v^(Bt/r) e^(p u + Qt v / r)
    b=Bt/r; q=Qt/r
    F1=c1*u**2+c2*u*v+c3*s; F2=r*(d1*u**2+d2*u*v+d3*s)
    logB_u=a/u+p; logB_v=b/v+q
    div=sp.diff(F1,u)+sp.diff(F2,v)+logB_u*F1+logB_v*F2
    return sp.expand(sp.cancel(u*v*div))
g2={('9',((2,-1,2),(3,-1,1))):(0,-4,R(1,4),R(-1,4)),('9',((2,-1,3),(3,-1,2))):(R(-4,3),-2,R(2,3),R(-1,2)),
    ('9',((2,-1,4),(3,-1,2))):(R(-1,3),R(-8,3),R(1,6),R(-1,6)),('9',((2,-1,4),(3,-1,3))):(R(-3,2),R(-7,3),R(2,3),R(-1,2)),
    ('10',((2,-1,2),(3,-1,1))):(R(-7,9),R(-7,3),R(16,9),R(-17,12)),('10',((2,-1,3),(3,-1,2))):(R(-2,3),-2,R(8,3),R(-5,2)),
    ('10',((2,-1,4),(3,-1,3))):(-1,-2,R(7,2),-3),('10',((2,-1,5),(3,-1,3))):(R(-2,3),R(-3,2),R(3,2),R(-3,2))}
def candidates(case,N):
    (c1,c2,c3),(d1,d2,d3)=N
    shift = r if (case=='9' and d3>0) else 0
    key=(case,tuple(map(tuple,N)))
    if key in g2:
        a,Bt,p,Qt=g2[key]; yield 'G2',(a,Bt-shift,p,Qt)
    yield 'A',(0,-2*c1-shift,0,0)
    S=c3+R(c1,d1); yield "B'",(-2,0,1/S,-R(c1,d1)/S)
def ok(f):
    f0=sp.expand(f.subs(r,0)); f1=sp.expand(sp.diff(f,r))
    assert sp.expand(f-f0-r*f1)==0
    return f!=0 and nonpos_on_quadrant(f0) and nonpos_on_quadrant(f1)
def lienard_check():
    # case 10, u'=2u^2-uv+4, v'=r(3u^2-uv+2); B=e^{k(v-ru)}/u, k=-(2-r)/(sqrt2 r) for r<2, B=1/u for r>=2
    rr=sp.Symbol('rr',positive=True); s2=sp.sqrt(2)
    F=[2*u**2-u*v+4, rr*(3*u**2-u*v+2)]
    out=[]
    for k in [-(2-rr)/(s2*rr), 0]:
        B=sp.exp(k*(v-rr*u))/u
        out.append(sp.factor(sp.simplify((sp.diff(B*F[0],u)+sp.diff(B*F[1],v))/B*u)))
    h=-u**3+s2*u**2+2*u
    e1=sp.simplify(out[0]-(s2*(2-rr)*h-8)/2)   # identity
    hmax=sp.simplify(h.subs(u,s2)); crit=sp.solve(sp.diff(h,u),u)
    return e1==0 and hmax==2*s2 and set(crit)=={s2,-s2/3} and sp.expand(out[1]-((2-rr)*u**2-4))==0
res={}; fails=[]
for case,N in json.load(open('left_8.json')):
    key=(case,tuple(map(tuple,N)))
    if key==('10',((2,-1,4),(3,-1,2))):
        res[str(key)]=('Lienard', lienard_check()); print(key,res[str(key)],flush=True); continue
    got=None
    for name,th in candidates(case,N):
        if ok(P(case,N,*th)): got=(name,[str(t) for t in th]); break
    res[str(key)]=got
    if got is None: fails.append(key)
    print(key,got,flush=True)
print('verified',sum(1 for x in res.values() if x and x[0]!='Lienard')+sum(1 for x in res.values() if x and x[0]=='Lienard' and x[1]),'of',len(res),'fails',fails)
json.dump(res,open('cert181.json','w'),indent=0)
