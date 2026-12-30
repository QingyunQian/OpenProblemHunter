"""Quench and stationary-point checks in the interacting oscillator glass.
SPDX-License-Identifier: Apache-2.0
"""
import numpy as np
from scipy.optimize import minimize
from scipy.linalg import cho_factor,cho_solve,eigvalsh
from pathlib import Path
import sys

def quench(N,J,seed,temp=.01):
    rng=np.random.default_rng(seed)
    A=np.triu(rng.normal(size=(N,N)),1)*J/np.sqrt(N)
    A=A+A.T+np.diag(rng.random(N))
    def fg(x):
        t=A@x
        return np.dot(x,t)/2+np.sum(x**4)/24,t+x**3/6
    x=minimize(fg,rng.uniform(-.005,.005,N) if temp is None else rng.normal(size=N)*temp,method='L-BFGS-B',jac=True,
               options={'ftol':1e-15,'gtol':1e-11,'maxiter':3000}).x
    H=A+np.diag(.5*x*x)
    x-=cho_solve(cho_factor(H),fg(x)[1])
    H=A+np.diag(.5*x*x)
    G=cho_solve(cho_factor(H),np.eye(N))
    assert np.linalg.norm(fg(x)[1])<1e-8
    return A,x,H,G

def solve(x,H,G,idx,steps):
    z=G[:,idx].copy()
    z/=np.linalg.norm(z,axis=0)
    for i in range(steps):
        w=G@(x[:,None]*z*z)
        w/=np.linalg.norm(w,axis=0)
        if i>0:
            w=(w+z)*.5
            w/=np.linalg.norm(w,axis=0)
        z=w
    B2=np.sum(z*(H@z),axis=0)
    B3=np.sum(z**3*x[:,None],axis=0)
    B4=np.sum(z**4,axis=0)
    eta=B3**2/B2/B4
    res=np.linalg.norm(H@z-x[:,None]*z*z*(B2/B3),axis=0)
    return z,B2,B3,B4,eta,res

def witness(J,site):
    # Two explicit witnesses located in a search, using uniform starts.
    A,x,H,G=quench(1024,J,7312,None)
    idx=np.array([site])
    z,B2,B3,B4,r,res=solve(x,H,G,idx,120)
    j=np.argmin(r)
    v=z[:,j]
    rho=B3[j]/B2[j]
    T=np.diag(x*v)
    lam=eigvalsh(2*T/rho,H,subset_by_index=[1022,1023])
    h=eigvalsh(H,subset_by_index=[0,0])[0]
    L=H-2*T/rho
    g=H@v
    K=L+2*np.outer(g,g)/B2[j]
    gap=eigvalsh(K,subset_by_index=[0,0])[0]
    ds=eigvalsh(L,subset_by_index=[0,1])
    assert min(h,gap)>1e-6 and ds[0]<0<ds[1]
    u=v/rho
    err=np.linalg.norm(H@u-x*u*u)
    grad=np.linalg.norm(A@x+x**3/6)
    w=v*v/np.sqrt(B4[j])
    assert abs(r[j]-(w*x)@G@(w*x))<1e-7
    print('N 1024 J',J,'seed 7312 response site (zero based)',idx[j])
    print('b2 b3 b4 eta',*[round(t[j],8) for t in (B2,B3,B4,r)])
    print('participation count %.5f, frequency %.6f'%(1/B4[j],np.sqrt(B2[j])))
    print('equilibrium and mode residuals < 1e-8',max(err,grad)<1e-8)
    print('min eig(H), min eig(corrected Hessian), two lowest of L',np.round([h,gap,*ds],8))
    print('generalized angular eigenvalue, radial eigenvalue',np.round(lam,8))
    print('norm x, norm scaled mode',round(np.linalg.norm(x),6),round(np.linalg.norm(u),6))
    assert r[j]<.35 and max(err,grad)<1e-8 and lam[0]<.999 and abs(lam[1]-2)<1e-7
    print('mode and gradient residuals',format(err,'.2g'),format(grad,'.2g'))

def verify():
    witness(.2,778)
    witness(.5,441)
    for size in (1,4,8,20):
        print('complete sampling m',size,'median minimum %.7g P(min >= 0.4) %.7g'%
              (2*(1-2**(-1/size))**2,(1-np.sqrt(.2))**size))
    print('four competing directions, 35 recovered modes')
    print('predicted median min %.6f survival %.6f'%(2*(1-2**(-1/35))**.4,(1-.2**2.5)**35))
    rng=np.random.default_rng(3102)
    t=rng.uniform(-1,1,size=400000)
    keep=np.abs(t)>np.max(np.abs(rng.uniform(-1,1,size=(4,len(t)))),axis=0)
    a=2*t[keep]**2
    b=a[:35*(len(a)//35)].reshape(-1,35).min(1)
    print('measured capture fraction, median min, survival',np.round([keep.mean(),np.median(b),np.mean(b>=.4)],6))
    assert abs(keep.mean()-.2)<.005 and abs(np.median(b)-2*(1-2**(-1/35))**.4)<.035
    print('PASS')

def survey(path):
    with open(path,'w') as out:
        print('N,J,seed,initial_sd,converged,distinct,strict,min_eta,b2,inv_b4,tail_count,n_soft,n_soft_below,min_soft',file=out)
        for n in (128,256):
            for J in [.2,.5]:
                for temp in [.01,1.]:
                    for seed in range(7310,7318):
                        A,x,H,G=quench(n,J,seed,temp)
                        z,B2,B3,B4,r,res=solve(x,H,G,np.arange(n),100)
                        indices=np.where(res<1e-7)[0]
                        line=[]
                        for i in indices:
                            if not line or abs(z[:,line].T@z[:,i]).max()<1-1e-5:line.append(i)
                        modes=[]
                        for i in line:
                            g=H@z[:,i]
                            K=H-2*B2[i]/B3[i]*np.diag(x*z[:,i])+2*np.outer(g,g)/B2[i]
                            try:cho_factor(K-1e-7*np.eye(n))
                            except np.linalg.LinAlgError:continue
                            modes.append(i)
                        i=modes[np.argmin(r[modes])]
                        soft=np.array(modes)[B2[modes] < J*J]
                        print(n,J,seed,temp,len(indices),len(line),len(modes),round(r[i],7),
                              round(B2[i],7),round(1/B4[i],5),sum(r[modes]<.4),len(soft),sum(r[soft]<.4),
                              round(min(r[soft],default=np.nan),7),sep=',',file=out,flush=True)

def report(path):
    arr=np.loadtxt(path,delimiter=',',skiprows=1)
    assert arr.shape==(64,14)
    for n in [128,256]:
        for J in [.2,.5]:
            for s in [.01,1.]:
                a=arr[(arr[:,0]==n)&(arr[:,1]==J)&(arr[:,3]==s)]
                print('N J initial_sd',n,J,s,'strict, below 0.4',int(a[:,6].sum()),int(a[:,10].sum()),
                      'min median max of minima',np.round(np.quantile(a[:,7],[0,.5,1]),4))

                print('  b2 < J^2  count below min',int(a[:,11].sum()),int(a[:,12].sum()),
                      round(np.nanmin(a[:,13]),5))

if __name__=='__main__':
    if len(sys.argv)>1:survey(sys.argv[1])
    else:
        verify()
        report(Path(__file__).with_name('survey.csv'))
    for competitors in (2,4,8):
        print("assumed competitors",competitors,"median at 35",2*(1-2**(-1/35))**(2/(competitors+1)))
