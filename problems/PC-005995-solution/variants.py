# SPDX-License-Identifier: Apache-2.0
import numpy as np
from scipy.optimize import root,minimize
def run(seed,L,kind,trials=10,refine=False):
    rng=np.random.default_rng(seed)
    N=L*L
    j=np.arange(N).reshape(L,L)
    K=np.zeros((N,N))
    for axis in (0,1):
        K[j,np.roll(j,1,axis)]=rng.normal(0,.094,size=j.shape)
    K+=K.T
    np.fill_diagonal(K,rng.uniform(-1.05,-.15,N))
    c=np.where(np.diag(K)<-.60,2.,.5)
    if kind=="equal":
        c=np.ones_like(c)
    if kind=="swapped":
        c=1./c
    h=.14
    def E(x):
        return x @ (K @ x * .5 + c*x**3/24 - h)
    def grad(x):
        return K @ x + c*x**3/6 - h
    def H(x):
        return K + np.diag(c*x*x/2)
    def quench(x):
        r=minimize(E,x,jac=grad,method="BFGS",tol=1.e-5)
        t=root(grad,r.x,jac=H,tol=1.e-12)
        assert np.max(abs(grad(t.x)))<1.e-9 and np.linalg.eigvalsh(H(t.x))[0]>1.e-7
        return t.x
    initial=sorted([quench(rng.normal(size=N)) for _ in range(trials)],key=E)
    ret=[]
    for x in (initial[-1],initial[trials//2],initial[0]):
        A=H(x);C=np.linalg.inv(A)
        def norm(t):return np.linalg.norm(t,axis=0)
        Z=C/norm(C)
        for i in range(80):
            t=C @ ((c*x)[:,None]*Z**2)
            t/=norm(t)
            if max(norm(t-Z))<1.e-10:break
            Z=t
        old=[];accepted=[];routes=[];records=[]
        audit=np.zeros(8)
        for p in Z.T:
            pi=-p
            if any(np.dot(pi,q)>1.-1.e-7 for q in old):continue
            b2=pi @ A @ pi
            y=c*x*pi*pi
            b3=pi @ y
            b4=c @ (pi**4)
            if b3>=0 or norm(A @ pi - (b2/b3)*y)>1.e-8:continue
            D=A-2*(b2/b3)*np.diag(c*x*pi)+(b2/b3**2)*np.outer(y,y)
            if np.linalg.eigvalsh(D)[1]<1.e-6:continue
            old.append(pi)
            audit[0]+=1
            if 1/np.sum(pi**4)>5:continue
            audit[1]+=1
            if not 8./3<b3**2/(b2*b4)<3.:continue
            audit[2]+=1
            d=np.sqrt(9*b3*b3-24*b2*b4)
            t0,t1=(-3*b3-d)/(2*b4),(-3*b3+d)/(2*b4)
            Y=quench(x+pi*t1)
            if norm(Y-x)<1.e-4:continue
            audit[3]+=1
            S=root(grad,x+pi*t0,jac=H,tol=1.e-11).x
            if norm(grad(S))>1.e-8:continue
            vals,V=np.linalg.eigh(H(S))
            if vals[0]>-1.e-6 or vals[1]<1.e-6 or E(S)<=max(E(x),E(Y)):continue
            audit[4]+=1
            routes.append((Y,S,V[:,0],[np.sqrt(b2),E(S)-E(x),E(x+t0*pi)-E(x),b4,b3*b3/(b2*b4)]))
        if routes:
            targets,starts,vectors=map(np.array,list(zip(*routes))[:3])
            def linked(step,epsilon):
                z=np.r_[starts+epsilon*vectors,starts-epsilon*vectors]
                def energy(q):
                    return np.sum(q*(q @ K/2 + c*q**3/24-h),axis=1)
                value=energy(z)
                good=np.ones(z.shape[0],bool)
                for it in range(round(360/step)+1):
                    z-=step*(z @ K + c*z**3/6-h)
                    if it%8==0:
                        t=energy(z)
                        good&=t<=value+1.e-11
                        value=t
                        l,r=np.split(z,2)
                        err=np.minimum(norm((l-x).T)+norm((r-targets).T),norm((r-x).T)+norm((l-targets).T))
                        if np.all(err<1.e-5):break
                return (err<1.e-5)&np.logical_and(*np.split(good,2))
            ok=linked(.25,1.e-4)
            audit[5]=sum(ok)
            if refine:ok&=linked(.125,5.e-5)
            audit[6]=sum(ok)
            for success,(Y,S,v,stats) in zip(ok,routes):
                if success and not any(norm(Y-q)<1.e-5 for q in accepted):
                    accepted.append(Y)
                    audit[7]+=1
                    records.append(stats)
        ret.append((E(x)/N,audit,records))
    return ret


def block(L, M, start, kind):
    data=[]
    for seed in range(start, start+M):
        try:
            z=run(seed, L, kind, refine=True)
        except AssertionError:
            print('failed quench',seed,L,kind,flush=True)
            continue
        pair=[]
        for k in [0,2]:
            arr=np.array(z[k][2]).reshape(-1,5)
            pair.append([len(arr),sum(arr[:,0]),sum(arr[:,1])])
        data.append(pair)
    n=len(data)
    rng=np.random.default_rng(12345+L)
    weights=np.vstack((np.ones(n),rng.multinomial(n,np.ones(n)/n,size=10000)))
    count, w, d=(weights @ np.array(data).transpose(1,0,2)).T
    r=(d/count)/(w/count)**4
    contrast=r[:,1]/r[:,0]
    print(L,kind,start,n,contrast[0],np.quantile(contrast[1:],[.025,.975]),flush=True)
if __name__=='__main__':
    for L,M,start in [(5,180,7432100),(7,120,8634200)]:
        for kind in ['equal','swapped']:
            block(L,M,start,kind)
    for kind in ['equal','base','swapped']:
        block(5,40,9850200,kind)
