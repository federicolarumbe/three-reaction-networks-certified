import json,sys
from lyap import *
d=json.load(open(sys.argv[1])); S=d['S']; nl=int(sys.argv[2]) if len(sys.argv)>2 else 10
assert S==[[0,0,2],[0,1,1],[1,1,0]]
lv=0; other=[]
for e in d['ex']:
    G=e['G']
    if G[2]==[-1,-1,0] and G[1][2]==-1 and G[0][1]==0: lv+=1
    else: other.append(e)
print('noninh',len(d['ex']),'LV-subfamily',lv,'other',len(other))
for e in (other+d['ex'])[:nl]:
    det,l1=l1_network(S,e['G'],e['v'],[sp.Rational(x) for x in e['h']]); print(e['G'],'l1=',mp.nstr(l1,3))
