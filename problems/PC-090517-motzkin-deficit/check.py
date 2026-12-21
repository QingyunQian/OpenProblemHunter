"""Finite combinatorial tests for PC-90517. Uses only the standard library."""
from itertools import combinations,product
from collections import deque
from math import comb

def winding(n,d):
    # Occupied sites represent defects here.
    for initial in combinations(range(n),d):
        B=set(initial)
        a=next(x for x in B if (x+1)%n not in B)
        uses=[]
        def run(x,y):
            while x!=y:
                assert x%n in B and (x+1)%n not in B
                B.remove(x%n)
                B.add((x+1)%n)
                uses.append(x%n)
                x+=1
        r=sorted((x-a)%n for x in B)+[n]
        run(a,a+1)
        for k in reversed(range(1,d)):
            run(a+r[k],a+r[k+1])
        run(a+1,a+r[1])
        assert set(initial)==B and sorted(uses)==list(range(n))

def flatten(w):
    a=[i for i,t in enumerate(w) if t]
    bad=False
    while True:
        i=next((i for i,x in enumerate(a) if w[x]>0>w[a[(i+1)%len(a)]]),None)
        if i is None:
            break
        p,q=a[i],a[(i+1)%len(a)]
        bad |= w[p]!=-w[q]
        a.remove(p)
        a.remove(q)
    assert all(w[i]>0 for i in a)
    return tuple(w[i] if i in a else 0 for i in range(len(w))),bad

def moves(w,s):
    for i in range(len(w)):
        j=(i+1)%len(w)
        x,y=w[i],w[j]
        if x==y==0:
            choices=[(a,-a) for a in range(1,s+1)]
        elif x*y==0:
            choices=[(y,x)]
        elif x>0 and y==-x:
            choices=[(0,0)]
        else:
            continue
        for u,v in choices:
            z=list(w)
            z[i],z[j]=u,v
            yield tuple(z)

def check(n,d,s):
    winding(n,d)
    m=n-d
    start=tuple([2]+[1]*(m-1)+[0]*d)
    queue=deque([start])
    visited={start}
    principal=set()
    mod=n*m
    def angle(v):
        # index of the marked up in increasing position order
        r=[x for x in v if x].index(2)
        return (sum(i for i,x in enumerate(v) if not x)-n*r)%mod
    while queue:
        w=queue.popleft()
        v,bad=flatten(w)
        assert not bad and v.count(0)==d
        if w==v:
            principal.add(v)
        for z in moves(w,s):
            h,bad=flatten(z)
            assert not bad
            if h!=v:
                assert h in moves(v,s)
                assert (angle(h)-angle(v))%mod in {1,mod-1}
            if z not in visited:
                visited.add(z)
                queue.append(z)
    assert len(principal)==comb(n,d)*m
    print(n,d,s,len(principal),len(visited))

def bad_test(n,s):
    words={w for w in product(range(-s,s+1), repeat=n)
           if sum((x>0)-(x<0) for x in w)>0 and flatten(w)[1]}
    exposed={w for w in words if any(x>0>y and x!=-y for x,y in zip(w,w[1:]+w[:1]))}
    seen=exposed.copy()
    queue=deque(exposed)
    while queue:
        for z in moves(queue.popleft(),s):
            assert z in words
            if z not in seen:
                seen.add(z)
                queue.append(z)
    assert seen==words
    print('bad and immediately exposed',n,s,len(words),len(exposed))

if __name__=='__main__':
    print('N d s principal full')
    for n in (7,10):
        for d in (1,2,3,4):
            check(n,d,2)
    check(8,4,3)
    bad_test(6,2)
