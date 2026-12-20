if not __debug__:
    raise SystemExit("Enable assertions")
from math import exp,log,cos,atan2,hypot
from random import Random
from heapq import heappop,heappush,heapify
from statistics import mean,stdev
from bisect import bisect_left
def simulate(L,eta,R,rep,cut=2.25):
    rng=Random(2604+L)
    seeds=Random(20261220)
    adj=[]
    for dx in range(-int(cut),int(cut)+1):
        for dy in range(-int(cut),int(cut)+1):
            r=hypot(dx,dy)
            if 0<r<=cut:
                k=float(r==1)+eta*(cos(4*atan2(dy,dx))/r**2)**2
                if k>0:adj.append((dx,dy,k))
    graph=[[(((i//L+dx)%L)*L+(i+dy)%L,k)for dx,dy,k in adj]for i in range(L*L)]
    def march(queue,limit):
        heapify(queue)
        seen=bytearray(L*L)
        t=[]
        while queue:
            h,i=heappop(queue)
            if h>limit:break
            if seen[i]:continue
            seen[i]=1
            t.append(h)
            for j,k in graph[i]:
                if not seen[j]:
                    nxt=h+rng.expovariate(k)
                    if nxt<limit:heappush(queue,(nxt,j))
        return t
    def ball():
        t=march([(0,0)],8.)
        sums=[0.]
        for u in t:sums.append(sums[-1]+u)
        return t,sums
    balls=[ball() for _ in range(R)]
    def inv(A,P):
        rho=exp(P-A)
        def values(y):
            q=w=b=0.
            for t,s in balls:
                n=bisect_left(t,y)
                v=n*y-s[n]
                e=exp(-rho*v)
                q+=e
                w+=v*e
                b+=y*n*e
            return q/R,w/b if b else 0
        a,b=0.,8.
        assert values(b)[0]<exp(-1)
        for _ in range(29):
            y=(a+b)/2
            if values(y)[0]>exp(-1):a=y
            else:b=y
        return log(y)+P,values(y)[1],y
    print('L eta cut R',L,eta,cut,R)
    for x in [1.,1.5,2.,2.5]:
        u=x*x
        A,P=2*u,u
        lt,w,y=inv(A,P)
        # Same sampled geometry for a symmetric finite difference.
        fd=(inv(A+.0001,P)[0]-inv(A-.0001,P)[0])/.0002
        assert abs(fd-w)<.001
        print('x logtau seed elasticity seed share',x,'%.5f %.5f %.5f'%(lt,w,2*w/(1+w)))
        if rep:
            rho=exp(P-A)
            seen=[]
            for _ in range(rep):
                q=[(seeds.expovariate(rho),i)for i in range(L*L)]
                seen.append(1-len(march(q,y))/(L*L))
            print('forward survival / SE','%.5f %.5f'%(mean(seen),stdev(seen)/rep**.5))
            assert abs(mean(seen)-exp(-1))<.055
    # Exact symmetric decomposition on this ensemble.
    f=lambda a,b:inv(a,b)[0]
    # Off-diagonal counterfactual can exceed the finite ball horizon.
    # Use small cooling steps to avoid this.
    ds=dp=0.
    for i in range(42):
        if i in (0,12):
            ds=dp=0.
        a,b=2+i/4,1+i/8
        c,d=a+.25,b+.125
        ds+=(f(c,b)-f(a,b)+f(c,d)-f(a,d))/2
        dp+=(f(a,d)-f(a,b)+f(c,d)-f(c,b))/2
        if i in (11,41):print('log contributions %.5f %.5f'%(ds,dp))
simulate(32,.6,440,256)
simulate(48,.6,150,0)
simulate(32,0.,150,0)
simulate(32,.6,150,0,3.25)
