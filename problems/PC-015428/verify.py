"""One thread, real-symmetric eigensystem. Disorder is the bootstrap unit."""
import numpy as np
from itertools import combinations
rng=np.random.default_rng(15428)
times=np.r_[0.,np.geomspace(.15,240,208)]
def chain(L,trials):
    states=np.array([sum(1<<i for i in s) for s in combinations(range(L),L//2)])
    Z=2*((states[:,None]>>np.arange(L))&1)-1.
    pair=(Z*np.roll(Z,1,axis=1)).mean(1)
    H=np.zeros((len(Z),len(Z)))
    loc={s:i for i,s in enumerate(states)}
    for i,s in enumerate(states):
        for j in range(L):
            b=s^(1<<j)^(1<<((j+1)%L))
            if b in loc:H[i,loc[b]]=.5
    def samples():
        d=pair*L/4+Z@rng.uniform(-.5,.5,L)/2
        np.fill_diagonal(H,d)
        E,U=np.linalg.eigh(H)
        T=np.exp(-1j*E[:,None]*times)
        V=U**2
        for i in np.argsort(abs(d-d.mean()))[:3]:
            w=V[i]
            P=abs(U@(U[i,:,None]*T))**2
            z=P.T@Z
            A=np.column_stack([P[i],np.sum(P**2,0),z@Z[i]/L,
                       P.T@pair-(z*np.roll(z,1,axis=1)).mean(1)])
            # Infinite-time mean of the product of two probabilities
            f=V@w
            G=((U*w)@U.T)**2
            c=f@Z
            D=V.T@Z
            corr=np.mean(c*np.roll(c,1))
            corr+=np.sum((G@Z)*np.roll(Z,1,axis=1))/L
            corr-=np.sum(w**2*(D*np.roll(D,1,axis=1)).mean(1))
            I=np.array([f[i],2*f@f-np.sum(V**2@(w**2)),c@Z[i]/L,f@pair-corr])
            if max(abs(A[0]-[1,1,1,0]))>1e-9 or max(abs(P.sum(0)-1))>1e-9:
                raise ValueError("normalization")
            yield np.vstack((I,A))
    data=np.array([np.mean(list(samples()),0) for _ in range(trials)])
    def stats(avg):
        I=avg[0]
        B=avg[1:]-I
        # smooth on log time to reduce minimizer noise, preserve t=0
        B=np.vstack([B[:1],np.array([B[max(1,j-3):j+4].mean(0)
                         for j in range(1,len(B))])])
        late=(times>=20)
        m=B.min(0)
        jmin=times[B.argmin(0)]
        m[-1]=B[late,-1].min()
        jmin[-1]=times[late][B[late,-1].argmin()]
        depth=-m/I
        def first(x):
            j=np.argmax(x<=0,axis=0)
            u=np.arange(len(I))
            z=x[j-1,u]
            return np.where(j==0,np.nan,times[j-1]+
                    (times[j]-times[j-1])*z/(z-x[j,u]))
        # height above minimum held fixed, depth set to 10% of |plateau|
        return np.stack([I,first(B),depth,jmin,
                    first(B-m-.1*abs(I))])
    avg=stats(data.mean(0))
    boots=np.array([stats(data[rng.integers(trials,size=trials)].mean(0)) for _ in range(500)])
    print("L trials",L,trials,"mean crossing rel_depth tmin crossing_at_.1")
    print("matched spin/return ratio 10..90",np.nanpercentile(boots[:,4,2]/boots[:,4,0],[10,90]))
    for j,name in enumerate(("return","IPR","spin","connected")):
        print(name,*("%.5g"%x for x in avg[:,j]))
        print("10-90",*(("%.3g..%.3g"%tuple(np.nanpercentile(a,[10,90]))) for a in
              boots[:,:,j].T),"miss",np.sum(np.isnan(boots[:,1,j])))
for L,K in [(6,420),(8,300),(10,170),(12,1000)]:
    chain(L,K)
