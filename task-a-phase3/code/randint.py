"""Random integer search with large targets: random sources, random g1,g2 (entries >= -y, positives up to T),
all integer g3 in the box solving w.g3=0. Exact rational Hopf/inheritance tests from enum332.py."""
import itertools, sys, json, random
T=int(sys.argv[1]); N=int(sys.argv[2]); rnd=random.Random(int(sys.argv[3]))
src=open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'enum332.py')).read().split("out=[]; n=0")[0].replace("T=int(sys.argv[1])","T=%d"%T)
src=src.replace("reacs=[(s,t) for s in S for t in Tg if s!=t]","reacs=[]")
exec(src)
S2=comps(2)
def rg(y):
    while True:
        g=[]
        for i in range(3):
            r=rnd.random()
            if r<0.3: g.append(0)
            elif y[i]>0 and r<0.55: g.append(-rnd.randint(1,y[i]))
            else: g.append(rnd.randint(1,T))
        if any(g) and sum(y)+sum(g)<=T+2: return tuple(g)
out=[]; seen=set(); cnt=0
for it in range(N):
    Y=[rnd.choice(S2) for _ in range(3)]
    g1=rg(Y[0]); g2=rg(Y[1]); w=cross(g1,g2)
    if w==(0,0,0): continue
    y3=Y[2]
    rng=[range(-y3[i],T+1) for i in range(3)]
    # solve w.g3=0
    nz=[i for i in range(3) if w[i]!=0]; k=nz[-1]; oth=[i for i in range(3) if i!=k]
    for a in rng[oth[0]]:
        for b in rng[oth[1]]:
            num=-(w[oth[0]]*a+w[oth[1]]*b)
            if num%w[k]: continue
            c=num//w[k]
            if c< -y3[k] or c>T: continue
            g3=[0,0,0]; g3[oth[0]]=a; g3[oth[1]]=b; g3[k]=c; g3=tuple(g3)
            if g3==(0,0,0): continue
            G=[g1,g2,g3]
            v=(dot(cross(G[1],G[2]),w), -dot(cross(G[0],G[2]),w), dot(cross(G[0],G[1]),w))
            if all(x>0 for x in v): pass
            elif all(x<0 for x in v): v=tuple(-x for x in v)
            else: continue
            cnt+=1
            M=[[sum(G[kk][i]*v[kk]*Y[kk][j] for kk in range(3)) for j in range(3)] for i in range(3)]
            h=hopf3(M)
            if h is None: continue
            inh=[]
            for sdel in range(3):
                if w[sdel]==0: continue
                keep=[i for i in range(3) if i!=sdel]
                G2=[[G[kk][i] for kk in range(3)] for i in keep]; Y2=[[Y[kk][i] for i in keep] for kk in range(3)]
                if ah_planar(G2,Y2,v): inh.append(sdel)
            R=[[list(Y[kk]),[Y[kk][i]+G[kk][i] for i in range(3)]] for kk in range(3)]
            key=json.dumps(R)
            if key in seen: continue
            seen.add(key)
            out.append({'R':R,'v':list(v),'w':list(w),'h':[str(x) for x in h],'inherited_from_deleting':inh})
print('networks',cnt,'hopf',len(out),'noninh',sum(1 for o in out if not o['inherited_from_deleting']))
json.dump(out,open('rand_T%d_%s.json'%(T,sys.argv[3]),'w'))
