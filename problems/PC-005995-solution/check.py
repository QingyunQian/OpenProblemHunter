# SPDX-License-Identifier: Apache-2.0
import numpy as np
from scipy.optimize import root,minimize
def run(seed,L,trials=10,refine=False):
    rng=np.random.default_rng(seed)
    N=L*L
    j=np.arange(N).reshape(L,L)
    K=np.zeros((N,N))
    for axis in (0,1):
        K[j,np.roll(j,1,axis)]=rng.normal(0,.094,size=j.shape)
    K+=K.T
    np.fill_diagonal(K,rng.uniform(-1.05,-.15,N))
    c=np.where(np.diag(K)<-.60,2.,.5)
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

def experiment(L,M,offset):
    items=[run(seed+offset,L,refine=True) for seed in range(M)]
    print('L, realizations',L,M)
    blocks1=[]
    blocks2=[]
    for k in range(3):
        energies,stages,raw=zip(*(t[k] for t in items))
        print('preparation',k,'mean energy per site %.6f'%np.mean(energies),'counts',np.sum(stages,axis=0).astype(int))
        block=[]
        restricted=[]
        for r in raw:
            Y=np.array(r).reshape(-1,5)
            w,d,b,c,rho=Y.T
            block.append([len(w),sum(w),sum(d)])
            f=c>1.
            restricted.append([sum(f),sum(w[f]),sum(d[f])])
        blocks1.append(block)
        blocks2.append(restricted)
        Y=np.array(sum(raw,[]))
        w,d,b,c,rho=Y.T
        a=d/w**4
        print('frequency, barrier, fourth-power ratio, profile barrier, mean b4, mean ratio of derivatives')
        print(*(f'{x:.7f}' for x in [w.mean(),d.mean(),d.mean()/w.mean()**4,b.mean(),c.mean(),rho.mean()]))
        print('shape, weighted prefactor, high-b4 fraction, barrier/profile, accepted hosts')
        print(*(f'{x:.7f}' for x in [np.mean(w**4)/w.mean()**4,d.mean()/np.mean(w**4),np.mean(c>1),d.mean()/b.mean()]),sum(bool(t) for t in raw))
    rng=np.random.default_rng(12345+L)
    weights=np.vstack((np.ones(M),rng.multinomial(M,np.ones(M)/M,size=10000)))
    for name,t in [('all',blocks1),('b4 > 1',blocks2)]:
        number,freq,energy=(weights @ np.array(t)).T
        w=freq/number
        d=energy/number
        ratio=d/w**4
        for i,j in [(0,1),(0,2),(1,2)]:
            print(name,'compare',j,'to',i)
            for z in [w[:,j]/w[:,i],d[:,j]/d[:,i],ratio[:,j]/ratio[:,i]]:
                print(' '.join('%.6f'%a for a in [z[0],*np.quantile(z[1:],[.025,.975])]))
experiment(5,180,7432100)
experiment(7,120,8634200)
