"""T2 with g4=0 and T3 with g7=0: case 10 parent degenerate (c3=0). Find 3D Hopf candidates and their l1."""
import json, sys, itertools
from fractions import Fraction as Fr
exec(open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'enum332.py')).read().split("out=[]; n=0")[0].replace("T=int(sys.argv[1])","T=int(sys.argv[1])"))
from l1check import analyze
fams={'T2':([(0,0,1),(0,2,0),(1,1,0)],(1,0)),  # reaction 0 (source Z) has Y-entry 0
      'T3':([(2,0,0),(0,1,1),(0,0,2)],(2,0))}  # reaction 0 (source 2X) has Z-entry 0
for name,(srcs,(sp_i,rk)) in fams.items():
    cnt=0; hop=0; res=[]
    tg=[t for t in Tg]
    for t0 in tg:
        for t1 in tg:
            for t2 in tg:
                R=list(zip(srcs,(t0,t1,t2)))
                if any(s==t for s,t in R): continue
                G=[tuple(t[i]-s[i] for i in range(3)) for s,t in R]
                if G[rk][sp_i]!=0: continue
                if dot(G[0],cross(G[1],G[2]))!=0: continue
                w=next((cross(G[a],G[b]) for a,b in [(0,1),(0,2),(1,2)] if cross(G[a],G[b])!=(0,0,0)),None)
                if w is None: continue
                v=(dot(cross(G[1],G[2]),w),-dot(cross(G[0],G[2]),w),dot(cross(G[0],G[1]),w))
                if all(x>0 for x in v): pass
                elif all(x<0 for x in v): v=tuple(-x for x in v)
                else: continue
                cnt+=1
                Y=srcs
                M=[[sum(G[k][i]*v[k]*Y[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
                h=hopf3(M)
                if h is None: continue
                hop+=1
                o={'R':[[list(s),list(t)] for s,t in R],'v':list(v),'w':list(w)}
                if hop<=8: res.append((o['R'],[f'{a:.3g}' for a,_ in analyze(o,tries=2)]))
    print(name,'networks',cnt,'hopf candidates',hop)
    for r in res: print('  ',r)
