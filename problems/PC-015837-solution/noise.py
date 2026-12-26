# SPDX-License-Identifier: Apache-2.0
"""Same stochastic momentum impulses in the quantum and classical systems."""
import sys
from pathlib import Path
import numpy as np
import waves
N,end,M,S=126,8192,128,192
periods=[256,16]
def draws(i):
    rng=np.random.default_rng([15837,126,4450,i])
    # Each nonzero probability numerator is divisible by 4.
    r=rng.integers(0,1024,end)
    action=np.array([[-1,0],[0,-1],[1,0],[0,1]],int)
    impulse=np.array([(r<1024//T)[:,None]*action[r%4] for T in periods])
    w=rng.normal(size=(4,M))/np.sqrt(4*np.pi*N)
    a=np.sqrt(10.)/.9
    u,v=a*w[0],.9*w[1]
    pu,pv=w[2]/a-v/20,w[3]/.9-u/20
    z=np.array([u+v,u-v,pu+pv,pu-pv])/np.sqrt(2.)
    return impulse,z
def classical(k,impulse,z):
    def wrap(x):return x-np.floor(x+.5)
    x,y,p,q=wrap(z[:,None,:])
    actions=np.zeros((end,3,2,1))
    actions[:,1:,:,0]=impulse.transpose(1,0,2)/N
    count=np.zeros(3,int)
    h=2*np.pi
    for i,j in enumerate(actions):
        x=wrap(x+p)
        y=wrap(y-q)
        t=.1*np.sin(h*(x+y))
        p=wrap(p+(t-k*np.sin(h*x))/h+j[:,0])
        q=wrap(q+(t-.1*np.sin(h*y))/h+j[:,1])
        if i+1>end//2:count+=((abs(x)>.25)&(abs(y)>.25)).sum(axis=1)
    return count
def quantum(k,impulse):
    psi,F,H,mask=waves.setup(N,k)
    kick=H*H
    angle=2j*np.pi*np.arange(N)/N
    shifts={(i,j):np.exp(angle[:,None]*i+angle[None,:]*j) for i,j in [(-1,0),(1,0),(0,-1),(0,1)]}
    val=0.
    for n,(i,j) in enumerate(impulse):
        psi=waves.advance(psi,F,kick)
        if i or j:psi*=shifts[i,j]
        if n+1>end//2:val+=np.sum(abs(psi[mask[0]])**2)
    assert abs(np.vdot(psi,psi)-1)<1e-9
    return val/(end//2)
def run(K,path):
    k=K/1000
    path=Path(path)
    if path.exists():
        n=len(path.read_text().splitlines())-1
    else:n=0
    with path.open('a') as f:
        if not path.stat().st_size:
            print('# K1000 i number256 number16 C0visits C256visits C16visits Q256 Q16',file=f,flush=True)
        for i in range(n,S):
            imp,z=draws(i)
            a=classical(k,imp,z)
            b=[quantum(k,x) for x in imp]
            print(K,i,*np.abs(imp).sum(axis=(1,2)),*a,*b,file=f,flush=True)

def test(q):
    print("Intervention | K T cleanC cleanQ noisyC noisyQ change SE logE passes400")
    for K in [280,290]:
        a=np.loadtxt('noise%d.dat'%K)
        assert a.shape==(S,9) and (a[:,0]==K).all() and (a[:,1]==np.arange(S)).all()
        for i in range(S):
            imp,z=draws(i)
            assert np.array_equal(a[i,2:4],abs(imp).sum(axis=(1,2)))
        assert np.array_equal(a[:,4:7],a[:,4:7].astype(int))
        cs=a[:,4:7]/(M*end//2)
        assert cs.min()>=0 and cs.max()<=1 and a[:,7:].min()>=0 and a[:,7:].max()<=1
        clean=q[K,N,0,end][15]
        for j,T in enumerate(periods):
            noisy=a[:,7+j]
            x=noisy-clean-(cs[:,1+j]-cs[:,0])
            loge=np.log1p(.9*x/(1+clean)).sum()
            print('%d %d %.6f %.6f %.6f %.6f %+.6f %.6f %.6f %d'%(K,T,cs[:,0].mean(),clean,
                cs[:,1+j].mean(),noisy.mean(),x.mean(),x.std(ddof=1)/S**.5,loge,loge>=np.log(400)))
if __name__=='__main__':
    run(int(sys.argv[1]),sys.argv[2])
