import itertools, sys, json, numpy as np
from fractions import Fraction as Fr
exec(open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'enum332.py')).read().split("out=[]; n=0")[0].replace("T=int(sys.argv[1])","T=int(sys.argv[1])"))
src=np.array([s for s,t in reacs]); tgt=np.array([t for s,t in reacs]); Gv=tgt-src
NR=len(reacs); print('reactions',NR,flush=True)
out=[]; n=0; nh=0
for a in range(NR):
    for b in range(a+1,NR):
        nrm=np.cross(Gv[a],Gv[b])
        if not nrm.any():
            continue
        cand=np.nonzero(Gv[b+1:]@nrm==0)[0]+b+1
        for c in cand:
            R=(reacs[a],reacs[b],reacs[c]); G=[tuple(int(x) for x in Gv[i]) for i in (a,b,c)]
            # kernel: v_k = coefficients with sum v_k G_k = 0; G0,G1 independent -> solve
            # use cross products: v = (|G1 G2|, -|G0 G2|, |G0 G1|) projected on normal direction
            n0=tuple(int(x) for x in nrm)
            v=(dot(cross(G[1],G[2]),n0), -dot(cross(G[0],G[2]),n0), dot(cross(G[0],G[1]),n0))
            if all(x>0 for x in v): pass
            elif all(x<0 for x in v): v=tuple(-x for x in v)
            else: continue
            n+=1
            Y=[s for s,t in R]
            M=[[sum(G[k][i]*v[k]*Y[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
            h=hopf3(M)
            if h is None: continue
            nh+=1
            w=n0
            inh=[]
            for sdel in range(3):
                if w[sdel]==0: continue
                keep=[i for i in range(3) if i!=sdel]
                G2=[[G[k][i] for k in range(3)] for i in keep]
                Y2=[[Y[k][i] for i in keep] for k in range(3)]
                if ah_planar(G2,Y2,v): inh.append(sdel)
            out.append({'R':[[list(s),list(t)] for s,t in R],'v':list(v),'w':list(w),'h':[str(x) for x in h],'inherited_from_deleting':inh})
print('T',T,'rank2 with positive kernel',n,'trace-zero with sigma2>0',nh,'non-inherited',sum(1 for o in out if not o['inherited_from_deleting']))
json.dump(out,open('hopf332_T%d.json'%T,'w'))
