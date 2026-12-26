# SPDX-License-Identifier: Apache-2.0
import numpy as np
from scipy.special import expit
from scipy.optimize import brentq
import itertools
rs=3.23
kf=(9*np.pi/4)**(1/3)/rs
n=kf**3/(3*np.pi**2)
T=kf*kf/2
Cx=4/(9*np.pi*kf)
def GL(n):
    t,w=np.polynomial.legendre.leggauss(n)
    return (t+1)/2,w/2
def kernels(S,p=30,N=112):
    x,w=GL(N)
    x=x*8
    w=w*x*x*24
    mu=brentq(lambda m:np.sum(w*expit(m-x*x))-1,-3.,3.)
    t,u=GL(p)
    Y=t[:,None]
    Z=(1-Y)*t
    X=1-Y-Z
    f=expit(mu-S[:,None,None]*t[:,None]*(1-t[:,None])-x*x)
    L=-np.sum(u*((f*(1-f)) @ w),axis=1)
    def quad(a,b,c):
        f=expit(mu-(X*Y*a+Y*Z*b+Z*X*c)[:,:,None]-x*x)
        return np.sum(((f*(1-f)*(1-2*f)) @ w)*u[:,None]*u*(1-Y))
    return mu,L,quad(*S)
def cell(N,u,v,p=24,B=14):
    m=N//2
    d=(2*np.pi/(3*np.pi**2*N)**(1/3))**2
    l=np.arange(1,m+1)
    q=np.arange(-B,B+1)
    theta=np.exp(-d*l[:,None]*q**2).sum(axis=1)**3
    Z=np.ones(m+1)
    for j in range(1,m+1):
        Z[j]=np.dot(((-1)**(l[:j]-1))*theta[:j],Z[j-1::-1])/j
    A=(-1)**(l-1)*Z[m-l]/(m*Z[m])
    t,w=GL(p)
    def resp(legs,X,W):
        x=X @ legs
        e=X @ (legs**2).sum(axis=1)-(x*x).sum(axis=1)
        def integ(h):
            t=np.exp(-h*d*(x[:,:,None]+q)**2).sum(axis=2).prod(axis=1)
            return np.dot(W,np.exp(-d*h*e)*t)
        return np.dot(A*(-l)**(len(legs)-1),[integ(h) for h in l])
    z=0*u
    L=np.array([resp(np.array([z,a]),np.column_stack((1-t,t)),w) for a in (u,v,u+v)])
    Y=t[:,None]+0*t
    R=(1-Y)*t
    X=np.stack((1-Y-R,Y,R),axis=2).reshape(-1,3)
    W=(w[:,None]*w*(1-Y)).ravel()
    Q=resp(np.array([z,u,u+v]),X,W)
    return np.r_[L,Q]
def evaluate(N,a,g):
    i,*k,y,s=a
    u,v=np.array(k,int).reshape(2,3)
    idx=np.array([b @ b for b in (u,v,u+v)])-1
    S=(idx+1)*(2*np.pi/(3*np.pi**2*N)**(1/3))**2
    mu,L,Q=kernels(S)
    _,L1,Q1=kernels(S,p=20,N=86)
    assert np.max(abs(L-L1))<1e-9 and abs(Q-Q1)<1e-9
    c=cell(N,u,v)
    c1=cell(N,u,v,p=32,B=16)
    assert np.max(abs(c-c1))<1e-8
    V=4*np.pi*n/(T*kf*kf*S)
    def predictions(sigma):
        G=g[idx,1]+sigma*g[idx,2]
        eps=1-L*V*(1-G)
        assert eps.min()>0
        lprod=(L/eps).prod()
        B=Q/eps.prod()
        X=B+.5*Cx*lprod
        A=c[-1]*lprod/c[:3].prod()
        return np.array([B,X,A,A+.5*Cx*lprod])
    mid=predictions(0)
    lo,hi=predictions(-3.5),predictions(3.5)
    assert np.all(0<lo) and np.all(hi>=mid) and np.all(mid>=lo)
    # sign of |B-y|-|X-y| using midpoint, exact shared G
    stable=(lo[0]+lo[1])/2>y+3.5*s
    print('%3d'%i,*list(idx+1),'%.7f %.7f  '%(y,s),*('%.7f'%m for m in mid),'%.7f'%max(hi-mid),int(stable))
    Y=y+3.5*s
    worst=np.clip(Y,lo[0],hi[0])
    advantage=abs(worst-Y)-abs(worst*(mid[1]/mid[0])-Y)
    return np.r_[abs(mid-y),stable,advantage]
def main():
    print('row shells y sigma baseline exchange canonical0 canonicalX max+3.5s robust')
    it=iter(open('subset.dat'))
    for line in it:
        print(line.strip())
        N=int(line.split()[0])
        g=np.array([[float(x) for x in next(it).split()] for _ in range(4)])
        a=np.array([evaluate(N,list(map(float,next(it).split())),g) for _ in range(int(next(it)))])
        print('MAE',' '.join('%.7f'%x for x in a.mean(axis=0)[:4]),'improved',int((a[:,0]>a[:,1]).sum()),'robust',int(a[:,-2].sum()),'MAE improvement lower bound %.8f'%a[:,-1].mean())
        if N==14:
            assert a[:,1].mean()<.35*a[:,0].mean()
            assert a[:,-2].sum()>=4
if __name__=='__main__':
    main()
