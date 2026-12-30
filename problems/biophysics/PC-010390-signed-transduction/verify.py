"""SPDX-License-Identifier: Apache-2.0
Signed steady transduction. Position increments are nm (K) or radians (S).
Rates and currents per second. Free energies expressed in kBT.
"""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

def solve(machine, k, load, scale=1., depth=1, m=16):
    if machine=='K':
        h=8./m
        steps=[m,-1]
        coeffs=[120.,scale*2.e6/h**2]
        force=[15./8,-load/4.1]
        L=depth*m*6
    else:
        h=np.pi/36.
        steps=[9,-8]
        coeffs=[scale*8000.,8000.]
        force=[8.3,-load]
        L=depth*36
    j=np.arange(-L,L+1)
    z=j*h
    V=.5*k*z*z
    stop=2*L+1
    rows=[];cols=[];values=[];edges=[]
    for d,c,f in zip(steps,coeffs,force):
        i=np.arange(max(0,-d),min(stop,stop-d))
        l=i+d
        du=V[l]-V[i]
        a=f*abs(d)*h-du
        if machine=='K' and d<0:
            rp=c*np.exp(.5*a);rm=c*np.exp(-.5*a)
        else:
            rp=c/(1+np.exp(-a));rm=c/(1+np.exp(a))
        rows.extend([i,l,i,l]);cols.extend([i,i,l,l]);values.extend([-rp,rp,rm,-rm])
        edges.append((i,l,rp,rm,du))
    G=coo_matrix((np.concatenate(values),(np.concatenate(rows),np.concatenate(cols))),shape=(stop,stop)).tolil()
    center=L
    G[center,:]=np.ones(stop)
    rhs=np.zeros(stop);rhs[center]=1.
    p=spsolve(G.tocsc(),rhs)
    assert p.min()>-1e-9 and abs(p.sum()-1)<1.e-7
    p=np.maximum(p,1.e-150)
    res=[]
    for d,f,(i,l,rp,rm,du) in zip(steps,force,edges):
        flux=p[i]*rp-p[l]*rm
        v=flux.sum()*abs(d)*h
        w=f*v
        info=flux@(np.log(p[l])-np.log(p[i]))
        energy=flux@du
        ep=flux@(np.log(p[i]*rp)-np.log(p[l]*rm))
        assert abs(w-energy-info-ep)<2e-5 and ep>=-1.e-7
        res.append([v,w,energy,info,ep])
    r=np.array(res)
    assert max(abs(r[0,0]-r[1,0]),abs(r[:,2].sum()),abs(r[:,3].sum()))<.003
    return r
def irregular(ratio=1., k=18., load=7.5, angles=(8,13,3), depth=1):
    # 5 degree ticks, offsets are taken counter to the hydrolysis direction.
    h=np.pi/36
    shifts=(0,angles[0],angles[0]+angles[1])
    L=36*depth
    states=[(j,s) for j in range(-L,L+1) for s in range(3)
            if (j+shifts[s])%3==0]
    ns=len(states)
    loc={p:i for i,p in enumerate(states)}
    G=np.zeros((ns,ns))
    edges=[]
    for i,(j,s) in enumerate(states):
        for b,(d,t,attempt,force) in enumerate([(9,s,8000*ratio,8.3),(-angles[s],(s+1)%3,8000,-load)]):
            if (j+d,t) not in loc:continue
            l=loc[j+d,t]
            du=.5*k*h*h*((j+d)**2-j*j)
            w=force*abs(d)*h
            rp=attempt/(1+np.exp(du-w))
            rm=attempt/(1+np.exp(w-du))
            G[l,i]+=rp;G[i,i]-=rp
            G[i,l]+=rm;G[l,l]-=rm
            edges.append((b,i,l,rp,rm,w,du,d))
    G[ns//2,:]=1.
    p=np.linalg.solve(G,np.eye(ns)[ns//2])
    assert min(p)>-1.e-10 and abs(sum(p)-1)<1.e-7
    p=np.maximum(p,1.e-150)
    r=np.zeros((2,5))
    for b,i,l,rp,rm,w,du,d in edges:
        flux=p[i]*rp-p[l]*rm
        r[b]+=flux*np.array([abs(d)*h,w,du,np.log(p[l]/p[i]),np.log((p[i]*rp)/(p[l]*rm))])
    assert max(abs(r[0,0]-r[1,0]),abs(r[:,2].sum()),abs(r[:,3].sum()))<1.e-5
    assert np.max(abs(r[:,1]-r[:,2:].sum(1)))<1.e-5
    return r

def test():
    print('K or S; speed, work, interaction power, information, entropy production')
    for l,k,f in [('K',.045,1),('S',18,7.5)]:
        a=solve(l,k,f)
        assert np.max(abs(a-solve(l,k,f,depth=2)))<.0001
        print(l,a)
        for r in (.3,.5,1.,2.,4.): print(l,'mobility', r,solve(l,k,f,r)[0])
        for b in (.6,1,1.5): print(l,'stiffness',b*k,solve(l,k*b,f)[0])
    for m in (8,16,32,64):print('K',m,solve('K',.045,1,m=m)[0])
    for k in (10.8,18.):
        for r in (.5,1.,2.,4.):
            u=irregular(r,k)
            assert np.max(abs(u-irregular(r,k,depth=2)))<1e-4
            assert np.max(abs(solve('S',k,7.5,r)-irregular(r,k,angles=(8,8,8))))<1e-4
            print('irregular',k,r,u[0])
if __name__=='__main__':test()

if __name__=='__main__':
    for k,load,scale in [(.045,1.,1.),(.045,2.,1.),(.075/4.1,2.,1.),(.075/4.1,2.,(4.1/3.09e-5)/2e6)]:
        X=solve('K',k,load,scale,depth=3,m=32)
        assert abs(X[0,3]+X[1,3])<1e-4
        print('transfer control k load D speed cargo-heat-out info-power',k,load,scale*2e6,X[0,0],4.1*(X[0,2]+X[1,1]),4.1*X[0,3])
