# SPDX-License-Identifier: Apache-2.0
import numpy as np
from itertools import product
from scipy.special import gamma,rgamma
from math import factorial,prod
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import example as e
s=e.s
def mon(d,n=4):
    if n==1:
        yield (d,)
    else:
        for i in range(d+1):
            for v in mon(d-i,n-1):
                yield (i,)+v
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def dec(a,i):return tuple(x-(i==j) for j,x in enumerate(a))
def norm(x):return np.max(abs(x))
def weight(a):return (factorial(sum(a))/prod(map(factorial,a)))**.5
def mult(f,d):
    a=list(mon(d))
    b={r:i for i,r in enumerate(mon(d+4))}
    M=np.zeros((len(a),len(b)),complex)
    for i,u in enumerate(a):
        for v,c in f.items():
            w=add(u,v)
            M[i,b[w]]=complex(c)*weight(u)/weight(w)
    return M
def Mac(f,d):
    a=list(mon(d-3))
    b={r:i for i,r in enumerate(mon(d))}
    h={r:i for i,r in enumerate(mon(d-4))}
    M=np.zeros((4*len(a),len(b)),complex)
    R=np.zeros((4*len(a),len(h)),complex)
    for i,(j,u) in enumerate(product(range(4),a)):
        for v,c in f.items():
            if v[j]:
                w=add(u,dec(v,j))
                M[i,b[w]]=complex(c)*v[j]*weight(u)/weight(w)
        if u[j]:R[i,h[dec(u,j)]]=u[j]*weight(u)/weight(dec(u,j))
    return M,R
ids=[0,1,2,4,5,6,8,9,10,16,17,18,20,21,22,24,25,26,32,33,34]
labels=np.array([(j//16,(j//4)%4,j%4) for j in ids])
def pairing():
    B=labels[:,None]-labels[None,:]
    def half(d):
        return -np.prod(np.array([1,-1,0,0])[d%4],axis=2)
    C=half(B)+half(-B)
    z=np.linalg.eigvalsh(C)
    assert (z>0).sum()==2 and abs(z).min()>1e-4
    return np.linalg.inv(C)
def initial(degree,normalized=True):
    V=[]
    k=degree//4
    for a in mon(degree):
        t=(np.array(a)+1)/4
        c=prod(gamma(t[:3]))*rgamma(1-t[3])/(64*factorial(k))
        freq=np.array(a[:3])+1
        row=1j**((labels@freq)%4)
        V.append(c*row*prod(1-1j**(freq%4))*(weight(a) if normalized else 1))
    return np.array(V)
def inputs():
    X=e.X
    G=sum(x**4 for x in X[:3])-X[3]**4
    if hasattr(e,'nodes'):
        F=e.F.subs(X[3],X[3]/4)/4
        J=1/128
    else:
        F=4*e.Fw
        J=4.
    return s.Poly(G,*X).as_dict(),s.Poly(F-G,*X).as_dict(),J
from scipy.linalg import qr,solve_triangular
def march(p=24,step=.23,bend=1.,offset=.0015,ns=10,alternate=False):
    G,P,J=inputs()
    A,R=Mac(G,12)
    B,_=Mac(P,12)
    R=R/3.
    if alternate:
        wt=np.linspace(.6,1.4,len(A))[:,None]
        A=A*wt; B=B*wt; R=R*wt
    D=[-m*mult(P,4*(m-1)) for m in (1,2,3)]
    X=[initial(4*i) for i in range(3)]
    I=pairing()
    corner=.5+.5j*bend
    nodes=[corner,1.]
    singular=hasattr(e,'nodes')
    if singular:
        nodes=[corner]+[1-(1-1j*bend)*(offset*j)**2 for j in range(ns,0,-1)]
    z=0.
    count=0
    res=[]
    for z1 in nodes:
        while z!=z1:
            count+=1
            if count>600:raise ArithmeticError
            H=A+z*B
            Q,T=qr(H,mode='economic',check_finite=False)
            L=solve_triangular(T,Q.conj().T,check_finite=False)
            V=L@R
            W=L@B
            # Local fixed left inverse, with Taylor division by the linear pencil
            b=X[:]
            coef=[]
            for j in range(p+1):
                Z=V@b[2] if j==0 else V@b[2]-W@Z
                b=[m@f/(j+1) for m,f in zip(D,[b[1],b[2],Z])]
                coef.append(b)
            radius=min((norm(X[2])/max(norm(l[2]),1.e-200))**(1/(i+1)) for i,l in enumerate(coef) if i>=p-4)
            dist=abs(z1-z)
            dz=z1-z if dist<step*radius else step*radius*(z1-z)/dist
            for v in range(3):
                q=coef[-1][v]
                for a in reversed(coef[:-1]):q=a[v]+dz*q
                X[v]=X[v]+dz*q
            z=z1 if dist<step*radius else z+dz

        res.append(X[0][0]*J)
    if singular:
        from math import comb
        w=np.stack(res[1:][::-1])
        pp=np.array([sum((-1)**(j-1)*comb(m,j)*w[j-1] for j in range(1,m+1)) for m in range(2,ns+1)])
        assert norm(pp[-1]-pp[-2])<5.e-9
        print('resolutions in square-root coordinate',ns,'terminal extrapolation increment < 5e-9')
        result=pp[-1]
    else:result=res[-1]
    bilinear=result@I@result
    real=result@I@result.conj()
    assert real.real>0 and abs(bilinear)<real.real*1.e-10
    print('degree',p+1,'positive pairing %.9g'%real.real,'isotropic to relative 1e-10')
    return result
if __name__=='__main__':
    print(march())
