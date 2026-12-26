"""Exact checks of the two nonlinear constructions and the coordinate table."""
from itertools import combinations, product
from math import comb
import random
from functools import lru_cache

def I(h,x,y,z=''):
    return h(x+z)+h(y+z)-h(z)-h(x+y+z)

def coordinates(h,order):
    a,b,c,d=order
    def i(x,y,z=''):
        return I(h,x,y,z)
    return (i(a,b,c)+i(a,b,d)+i(c,d)-i(a,b),
            i(a,b,c),i(a,c,b),i(b,c,a),i(a,b,d),i(a,d,b),i(b,d,a),
            i(c,d,a),i(c,d,b),i(c,d),i(a,b,c+d),
            *(h(order)-h(order.replace(k,'')) for k in order))

def vamos(X):
    return min(4,2*len(set(X))) - int(len(set(X))==2 and set(X)!=set('cd'))

table=[vamos]
for chars,r in [('abd',1),('ac',1),('bc',1),('abc',1),('ad',1),('bd',1),
                ('acd',2),('bcd',2),('abcd',1),('abcd',3),*((c,1) for c in 'abcd')]:
    table.append(lambda X,s=set(chars),m=r:min(m,len(s&set(X))))
for j,h in enumerate(table):
    assert coordinates(h,'abcd')==tuple((-1 if j==0 else 1)*int(k==j) for k in range(15))
print('four-variable coordinate axes verified')

# Values throughout are integers in units of 1/W.
def positive(x):
    return max(0,x)

def verify(case,n,x,y,r,s,u,v,W,large=False):
    if case==2:r=s=0
    C=x+y
    D=r+s
    Z=u+v
    A=W+x+r
    B=W+y+s
    assert 0<=u<=A and 0<=v<=B
    @lru_cache(None)
    def pascal(m,t):
        return sum(comb(i+j,i)*positive(W-t-i*C-j*D)
                   for i in range(m) for j in range(m-i))
    @lru_cache(None)
    def line(k,t):
        return sum(positive(W-t-i*C) for i in range(k,n))
    P=pascal(n,0) if case==1 else line(0,0)
    paired=frozenset({'c','d'})
    def residual(k,l,m,z):
        if case==1:
            if m:return (0,0,0)
            return (positive(A-k*x-l*r-z*u),positive(B-k*y-l*s-z*v),
                    pascal(n-k-l,k*C+l*D+z*Z))
        # k,l count isolated c,d. m counts complete pairs.
        return (0 if l+m else positive(A-k*x-z*u),
                0 if m else positive(B-k*y-z*v),
                line(k+l+m-int(l+m>0),z*Z))
    assert residual(0,0,0,0)==(A,B,P)
    pz=residual(0,0,0,1)[2]
    assert min(P-pz,pz)>=0
    def h(X):
        k,l,m=(int(set(X)&paired==t) for t in [{'c'},{'d'},paired])
        a,b,p=residual(k,l,m,0)
        return A+B+P+W*(k+l+m)-int('a' not in X)*a-int('b' not in X)*b-int(not set(X)&set('ab'))*p
    expected=[-W,residual(1,0,0,0)[2],x,y,residual(0,1,0,0)[2],r,s] if case==1 else [-W,x,P-W,y,0,0,0]
    assert coordinates(h,'abcd' if case==1 else 'acbd')==tuple(expected+[0]*8)
    if not large:
        # Enumerate actual subsets, independently of the proof's case analysis.
        def rank(t):
            a,b,z=t&1,(t>>1)&1,(t>>2)&1
            t>>=3
            ids=[(t>>(2*i))&3 for i in range(n)]
            k,l,m=(ids.count(i) for i in [1,2,3])
            f,g,p=residual(k,l,m,z)
            return A+B+P+W*(k+l+m)-(1-a)*f-(1-b)*g-(1-a)*(1-b)*p
        w=3+2*n
        size=1<<w
        ranks=[rank(i) for i in range(size)]
        assert ranks[0]==0 and ranks[4]==Z+P-pz
        assert ranks[-1]-ranks[3]==W*n
        for t in range(size):
            missing=[1<<j for j in range(w) if (t>>j)&1==0]
            assert all(ranks[t|a]>=ranks[t] for a in missing)
            for a,b in combinations(missing,2):
                assert ranks[t|a]+ranks[t|b]>=ranks[t]+ranks[t|a|b]
    else:
        # Check one representative for every elementary inequality for
        # the outside variables. Allowed increments at k,l,m,z are
        # a new block, filling a singleton, or adding z.
        steps=[(1,0,0,0),(0,1,0,0),(-1,0,1,0),(0,-1,1,0),(0,0,0,1)]
        def shift(t,s):
            return tuple(i+j for i,j in zip(t,s))
        def scores(t):
            f,g,p=residual(*t)
            assert min(f,g,p)>=0
            return (f,g,f+g+p,f+p,g+p)
        for k in range(n+1):
            for l in range(n-k+1):
                for m,z in product(range(n-k-l+1),range(2)):
                    t=(k,l,m,z)
                    unused=n-k-l-m
                    counts=[unused,unused,k,l,1-z]
                    base=scores(t)
                    for i,j in enumerate(steps):
                        if counts[i]==0:continue
                        t1=shift(t,j)
                        f1=scores(t1)
                        assert all(x>=y for x,y in zip(base,f1))
                        for a in range(i,len(steps)):
                            if counts[a]<=int(i==a or (i<=1 and a<=1)):continue
                            f2=scores(shift(t,steps[a]))
                            both=scores(shift(t1,steps[a]))
                            assert all(base[d]+both[d]>=f1[d]+f2[d] for d in range(3))
                    if unused:
                        left=scores(shift(t,steps[0]))
                        right=scores(shift(t,steps[1]))
                        both=scores(shift(t,(0,0,1,0)))
                        assert all(W+base[d]+both[d]>=left[d]+right[d] for d in range(3))

rng=random.Random(2316)
for case in [1,2]:
    total=0
    for n in [1,2,3,4,12,27]:
        for j in range(15 if n<=3 else 4):
            W=1000
            x,y,r,s=[rng.randrange(700) if j else 0 for _ in range(4)]
            if case==2:r=s=0
            A=W+x+r
            B=W+y+s
            u,v=(A,B) if j==1 else (rng.randrange(800),rng.randrange(800)) if j else (0,0)
            verify(case,n,x,y,r,s,u,v,W,large=n>=12)
            total+=1
    print('case',case,'passed',total,'parameter sets at n = 1,2,3,4,12,27')
print('all exact checks passed')
