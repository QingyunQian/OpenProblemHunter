"""Finite algebra and small-order checks. Run with Python 3 on a remote CPU."""
import itertools
import math
from collections import Counter

def endpoint_paths(L, order):
    # Fixed ordered event times. The coefficient of each hop is recorded by
    # the choice of bond and the incoming/outgoing occupation on both copies.
    # There is no abs() or cancellation in this combinatorial comparison.
    start = tuple(i % 2 == 0 for i in range(L))
    def neighbors(x):
        return [(i,(i+1)%L) for i in range(L) if x[i]!=x[(i+1)%L]]
    def hop(x,ab):
        a,b=ab
        z=list(x)
        z[a],z[b]=z[b],z[a]
        return tuple(z)
    def histories(steps,x,y):
        if not steps:
            if sum(a!=b for a,b in zip(x,y))==2:
                yield [(x,y)]
            return
        for ab in neighbors(x):
            for h in histories(steps-1,hop(x,ab),y):
                yield [(x,y)]+h
        for ab in neighbors(y):
            for h in histories(steps-1,x,hop(y,ab)):
                yield [(x,y)]+h
    count=Counter()
    def inspect(h):
        events={}
        for t,((x,y),(a,b)) in enumerate(zip(h,h[1:]),1):
            sites=[i for i in range(L) if x[i]!=a[i] or y[i]!=b[i]]
            assert len(sites)==2
            legs=[]
            for u in sites:
                assert (x[u]!=y[u]) != (a[u]!=b[u])
                leg=(u,t,-1 if x[u]!=y[u] else 1)
                legs.append(leg)
            p,q=legs
            events[p]=q
            events[q]=p
        u,v=[i for i in range(L) if h[-1][0][i]!=h[-1][1][i]]
        pos,time,direction=u,order+1,-1
        visited=set()
        marks=set()
        sign=1 if h[-1][0][pos] else -1
        while True:
            nxt=time+direction
            while 0<nxt<=order and (pos,nxt,-direction) not in events:
                nxt+=direction
            assert nxt>0
            for a in range(min(time,nxt),max(time,nxt)):
                assert (pos,a) not in marks
                marks.add((pos,a))
                x,y=h[a]
                assert x[pos]-y[pos]==sign
            if nxt>order:
                assert pos==v
                break
            assert nxt not in visited
            visited.add(nxt)
            pos,time,d=events[pos,nxt,-direction]
            if d!=direction:
                sign=-sign
            direction=d
        for t in range(1,order+1):
            x,y=h[t-1]
            a,b=h[t]
            sites={i for i in range(L) if x[i]!=a[i] or y[i]!=b[i]}
            if t not in visited:
                assert all((i,t-1) not in marks and (i,t) not in marks for i in sites)
        return len(visited),order-len(visited)
    for h in histories(order,start,start):
        count[inspect(h)]+=1
    print('ring, order, counts (marked, unmarked)',L,order,sorted(count.items()))
    return count

def local_table():
    # The two-site hopping matrix without the common factor J.
    # Index 2*a+b represents occupations at two labelled sites.
    groups={}
    for x,y in itertools.product(range(4),repeat=2):
        for replica in [0,1]:
            if [x,y][replica] not in (1,2):
                continue
            a,b=(3-x,y) if replica==0 else (x,3-y)
            typ=(x^y,a^b,x&(x^y),a&(a^b))
            assert ((x^y)^(a^b))==3
            groups.setdefault(typ,[]).append((x,y,a,b,1-2*replica))
    assert len(groups)==8
    for (p,q,_,_),rows in groups.items():
        assert len(rows)==2
        assert {z[-1] for z in rows}=={-1,1}
        if p==0:
            assert {r[:2] for r in rows}=={(1,1),(2,2)}
        elif q==0:
            assert {r[2:4] for r in rows}=={(1,1),(2,2)}
        else:
            assert {(x&q!=0,a&p!=0) for x,y,a,b,c in rows}=={(False,False),(True,True)}
    print('grouped local hopping maps',len(groups))

def weighted_turns():
    # Bound obtained after extending all interior increments to half-lines.
    for k in range(1,16):
        total=0
        for steps in itertools.product((-1,1),repeat=k-1):
            seq=(-1,)+steps+(1,)
            turns=sum(x!=y for x,y in zip(seq,seq[1:]))
            assert turns%2==1
            total+=2**((turns-1)//2)
        expected=((1+math.sqrt(2))**k-(1-math.sqrt(2))**k)/(2*math.sqrt(2))
        assert abs(total-expected)<1e-8
        assert total <= (1+math.sqrt(2))**k
    print('turn counts and majorants pass through order 15')

def fourier():
    # Delta is the single-particle dispersion difference in units of J.
    err=0
    for L in range(4,102,2):
        for k in range(1,L):
            q=2*math.pi*k/L
            w=2*math.sin(q/2)
            val=[2*(math.cos(2*math.pi*j/L)-math.cos(2*math.pi*j/L+q)) for j in range(L)]
            assert max(map(abs,val))<=2*w+1e-13
            assert abs(sum(m*m for m in val)/L-2*w*w)<1e-12
        for d in range(1,L):
            odd=range(1,L,2)
            dist=sum((1-math.cos(2*math.pi*k*d/L))/(L*math.sin(math.pi*k/L)**2) for k in odd)
            err=max(err,abs(dist-min(d,L-d)))
    print('maximum distance reconstruction error',err)
    assert err<2e-11

if __name__=='__main__':
    assert __debug__
    local_table()
    counts=[endpoint_paths(L,k) for L in (4,6) for k in range(1,6)]
    assert any(r>0 for c in counts for k,r in c)
    weighted_turns()
    fourier()
