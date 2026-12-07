import pickle, json
nets=pickle.load(open('nets343.pkl','rb'))
quick=pickle.load(open('neg_quick.pkl','rb')); c4=pickle.load(open('neg_c4.pkl','rb'))
hopf=set(pickle.load(open('h2_nets.pkl','rb')))
sos={5405:'h0*(h1-h2)**2 + h1**2*h2 + h1*h2**2',
 7821:'18*h0**2*h1 + 24*h0*h1**2 + h2*(6*(h0-13*h1/12)**2 + 119*h1**2/24)',
 7835:'2*h0**2*h1 + 4*h0*h1**2 + h2*(2*(h0-h1/4)**2 + 15*h1**2/8)',
 7894:'2*(9*h0**2*h1 + 6*h0*h1**2 + h2*(3*(h0-h1/6)**2 + 71*h1**2/12))',
 7932:'54*(3*h0**2*h1 + 3*h0*h1**2 + h2*((h0-h1/2)**2 + 3*h1**2/4))'}
lotka={1311,2844}
out=[]
from math import gcd
from fractions import Fraction as Fr
from hopf_lib import Mmat
def gfac(net):
    M,k=Mmat(net); g=0
    for x in k: g=gcd(g,abs(int(x)))
    return g
for i,net in enumerate(nets):
    if i in hopf and i not in lotka: continue
    e={'index':i,'reactions':[[list(a),list(b)] for a,b in net]}
    if i in lotka: e['type']='L: Hopf set h=(t,t/(t+1),1) up to scaling; first Lyapunov coefficient identically 0 (lotka_sym.py)'
    elif i not in quick: e['type']='D: degenerate, det=0 so a3 identically 0'
    elif quick[i]: e['type']=quick[i][:2]
    elif c4.get(i): e['type']='C4'; e['sign']=c4[i][0]; g=gfac(net); e['L']=[str(Fr(l)/g) for l in c4[i][1]]
    else: e['type']='C5'; g=gfac(net); e['S']='('+sos[i]+')/'+str(g**3)
    out.append(e)
from collections import Counter
print(len(out),Counter(e['type'][:2] for e in out))
json.dump(out,open('neg_certs.json','w'))
