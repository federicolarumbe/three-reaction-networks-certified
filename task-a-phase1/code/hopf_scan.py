import pickle, numpy as np, itertools
nets=pickle.load(open('nets343.pkl','rb'))
def det3(a,b,c):
    return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
def Mmat(net):
    vec=[tuple(b[i]-a[i] for i in range(3)) for a,b in net]
    k=[det3(vec[1],vec[2],vec[3]), -det3(vec[0],vec[2],vec[3]), det3(vec[0],vec[1],vec[3]), -det3(vec[0],vec[1],vec[2])]
    if k[0]<0: k=[-x for x in k]
    G=np.array(vec).T  # 3x4
    Y=np.array([a for a,b in net])  # 4x3 sources
    return G@np.diag(k)@Y, k
import sys
L=np.logspace(-float(sys.argv[1]),float(sys.argv[1]),int(sys.argv[2]))
H1,H2=np.meshgrid(L,L,indexing='ij')
nondeg=0; cands=[]
for idx,net in enumerate(nets):
    M,k=Mmat(net)
    if round(np.linalg.det(M))==0: continue
    nondeg+=1
    h=[H1,H2,np.ones_like(H1)]
    J=[[M[i,j]*h[j] for j in range(3)] for i in range(3)]
    a1=-(J[0][0]+J[1][1]+J[2][2])
    a2=(J[0][0]*J[1][1]-J[0][1]*J[1][0])+(J[0][0]*J[2][2]-J[0][2]*J[2][0])+(J[1][1]*J[2][2]-J[1][2]*J[2][1])
    a3=-(J[0][0]*(J[1][1]*J[2][2]-J[1][2]*J[2][1])-J[0][1]*(J[1][0]*J[2][2]-J[1][2]*J[2][0])+J[0][2]*(J[1][0]*J[2][1]-J[1][1]*J[2][0]))
    Gf=a1*a2-a3
    ok=a2>0
    s=np.sign(Gf)
    hit=False
    for ax in (0,1):
        if ax==0: o=ok[1:,:]&ok[:-1,:]; sc=(s[1:,:]*s[:-1,:])<0
        else: o=ok[:,1:]&ok[:,:-1]; sc=(s[:,1:]*s[:,:-1])<0
        if np.any(o&sc): hit=True
    if hit: cands.append(idx)
print('nondegenerate',nondeg,'H2 candidates',len(cands))
pickle.dump(cands,open('cands.pkl','wb'))
