import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import eigsh
from itertools import combinations
def lattice(L,N,a):
    sites=np.arange(L*L)
    x=sites%L-(L-1)/2
    y=sites//L-(L-1)/2
    cfg=np.array(list(combinations(sites,N)))
    loc={tuple(s):j for j,s in enumerate(cfg)}
    p=np.pi*a
    rot=np.array([loc[tuple(sorted((s%L)*L+L-1-s//L))] for s in cfg])
    I=[];J=[];V=[]
    for j,s in enumerate(cfg):
        for t in s:
            for q in [t+1,t+L]:
                if q>=len(x) or (q==t+1 and q%L==0) or q in s:continue
                z=s.copy()
                z[z==t]=q
                I.append(loc[tuple(sorted(z))]);J.append(j)
                V.append(-np.exp(1j*p*(x[t]*y[q]-x[q]*y[t])))
    H=coo_matrix((V,(I,J)),shape=(len(cfg),)*2).tocsr()
    H=H+H.getH()
    def pot(A,B):
        return np.exp(-((x-A)**2+(y-B)**2)/(2*.48**2))[cfg].sum(1)
    def path(r,steps,mid,amp=1.4):
        out=[];gap=10.;err=0
        rng=np.random.default_rng(768)
        for arg in np.arange(steps)*np.pi/(2*steps):
            mat=H+diags(amp*(pot(r*np.cos(arg),r*np.sin(arg))+mid*pot(0,0)))
            E,Q=eigsh(mat,k=2,which="SA",tol=1e-10,v0=rng.normal(size=len(cfg)))
            i,j=np.argsort(E)
            gap=min(gap,E[j]-E[i])
            u=Q[:,i]
            err=max(err,np.linalg.norm(mat@u-E[i]*u))
            out.append(u)
        def phase(l):
            T=out[::l]+[out[0][np.argsort(rot)]]
            v=np.array([np.vdot(x,y) for x,y in zip(T,T[1:])])
            return np.angle(np.prod(v)**4),min(abs(v))
        return np.array([phase(t)[0] for t in [1,2,4,8]]),gap,phase(1)[1],err,abs(out[0])**2
    for r,amp in [(1.85,3.5)]:
        A,B=[path(r,32,m,amp) for m in [0,1]]
        phi=np.angle(np.exp(1j*(B[0]-A[0])))/np.pi
        dq=[(A[-1]-B[-1])@((x*x+y*y<=R**2)[cfg].sum(1)) for R in [1.1,1.45,2.0]]
        if min(A[1],B[1])<1e-6 or min(A[2],B[2])<.8 or max(A[3],B[3])>1e-8:
            raise ValueError("resolution")
        print(L,N,a,r,amp,"phases/pi",round(A[0][0]/np.pi,5),round(B[0][0]/np.pi,5),
              "difference",np.round(phi,5),"gaps",round(A[1],4),round(B[1],4),
              "overlap",round(min(A[2],B[2]),3),"residual %.2g"%max(A[3],B[3]),
              "deficits",np.round(dq,4))

for side in [6,8]:
    print('L, flux quanta, density',side,(side-1)**2*.18,3/side**2)
    lattice(side,3,.18)
