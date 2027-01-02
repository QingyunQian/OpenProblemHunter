"""Sensitivity of the discarded thin-sheet law to momentum-space enrichment.
Keep the original dimensionless drag and its coupling to the first surface harmonic.
"""
import numpy as np
from scipy.optimize import root
from numpy.linalg import solve
from mantle import drag
pi=np.pi

def matrices(N=10,M=16):
    r,h=np.polynomial.legendre.leggauss(3*max(N,M)+10)
    X,Z=[t.ravel()[:,None]*(pi/2)+pi/2 for t in np.meshgrid(r,r)]
    weights=(np.outer(h,h)/4).ravel()
    i,j=[t.ravel() for t in np.meshgrid(np.arange(N+1),np.arange(1,M+1))]
    norm=np.where(i==0,np.sqrt(2.),2.)
    f=norm*np.cos(X*i)*np.sin(Z*j)
    dx=-pi*i*norm*np.sin(X*i)*np.sin(Z*j)
    dz=pi*j*norm*np.cos(X*i)*np.cos(Z*j)
    q=f.T*weights
    L=np.diag(pi*pi*(i*i+j*j))
    A=[];F=[];b=[];K=[];v=[];ids=[]
    for n in range(1,7):
        for m in range(1,13):
            w=n*np.cos(n*X)*np.sin(m*Z)
            u=-m*np.sin(n*X)*np.cos(m*Z)
            A.append(q@(w*dz+u*dx))
            F.append((q@w).ravel())
            b.append((q@(w*(Z/pi-.5))).ravel())
            K.append(pi*pi*(m*m+n*n)**2/4)
            v.append((-1)**(m+1)*m if n==1 else 0.)
            ids.append((n,m))
    A=np.array(A)
    assert np.max(abs(A+A.transpose(0,2,1)))<1.e-8
    return L,A,np.array(F),np.array(b),np.array(K),np.array(v),ids

def test():
    L,AA,FF,bb,KK,vv,ids=matrices()
    print("H Ra Y  q12 D*U12  q48 D*U48  q612 D*U612  (q12/q612-1)%")
    for H in (0.,1.):
        for Ra in (2300,4500,9000):
            for Y in (40,140,400):
                start={(1,1):np.sqrt(Ra/10),(1,2):2.}
                res=[]
                for nv,mv in [(1,2),(4,8),(6,12)]:
                    use=[i for i,(n,m) in enumerate(ids) if n<=nv and m<=mv]
                    A,F,b,K,v=[x[use] for x in (AA,FF,bb,KK,vv)]
                    b=F+H*b
                    factor=drag/(1+drag*(v@(v/K)))
                    def fun(g,detail=False):
                        t=solve(L+np.tensordot(g,A,axes=(0,0)),g@b)
                        B=Ra*(F@t)/K
                        R=np.clip(factor*(v@B),-Y,Y)
                        if detail:return g@(F@t),drag*(v@g)
                        return B-R*v/K-g
                    r=root(fun,[start.get(ids[i],0.) for i in use],tol=1.e-10)
                    assert np.linalg.norm(fun(r.x))<1.e-7 and r.x[0]>.1,(H,Ra,Y,nv,mv,r.message)
                    start=dict(zip([ids[i] for i in use],r.x))
                    res.extend(fun(r.x,True))
                print(int(H),Ra,Y,*['%.5f'%x for x in res],"%.3f"%(100*(res[0]/res[4]-1)))
if __name__=='__main__':test()
