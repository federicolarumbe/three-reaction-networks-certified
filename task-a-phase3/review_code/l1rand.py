import json,sys,glob
from lyap import *
mx=0;n=0
for f in sorted(glob.glob('noninh_T*_s7.json')):
    d=json.load(open(f))
    for key,exs in d.items():
        for e in exs:
            det,l1=l1_network(e['S'],e['G'],e['v'],[sp.Rational(x) for x in e['h']])
            # normalize by omega and scale: report |l1|
            n+=1; mx=max(mx,abs(float(l1)))
print('checked',n,'max |l1|',mx)
