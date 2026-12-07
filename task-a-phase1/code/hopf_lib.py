import numpy as np
def det3(a,b,c):
    return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
def Mmat(net):
    vec=[tuple(b[i]-a[i] for i in range(3)) for a,b in net]
    k=[det3(vec[1],vec[2],vec[3]), -det3(vec[0],vec[2],vec[3]), det3(vec[0],vec[1],vec[3]), -det3(vec[0],vec[1],vec[2])]
    if k[0]<0: k=[-x for x in k]
    G=np.array(vec).T
    Y=np.array([a for a,b in net])
    return G@np.diag(k)@Y, k
def coeffs(M,h):
    J=[[M[i,j]*h[j] for j in range(3)] for i in range(3)]
    a1=-(J[0][0]+J[1][1]+J[2][2])
    a2=(J[0][0]*J[1][1]-J[0][1]*J[1][0])+(J[0][0]*J[2][2]-J[0][2]*J[2][0])+(J[1][1]*J[2][2]-J[1][2]*J[2][1])
    a3=-(J[0][0]*(J[1][1]*J[2][2]-J[1][2]*J[2][1])-J[0][1]*(J[1][0]*J[2][2]-J[1][2]*J[2][0])+J[0][2]*(J[1][0]*J[2][1]-J[1][1]*J[2][0]))
    return a1,a2,a3
import sympy as sp
x,y=sp.symbols('x y')
def polys(M):
    h=[x,y,1]
    J=sp.Matrix(3,3,lambda i,j:int(M[i,j])*h[j])
    a1=-J.trace()
    a2=sum(J.extract([i,j],[i,j]).det() for i,j in [(0,1),(0,2),(1,2)])
    a3=-J.det()
    return sp.expand(a1),sp.expand(a2),sp.expand(a3),sp.expand(a1*a2-a3)
