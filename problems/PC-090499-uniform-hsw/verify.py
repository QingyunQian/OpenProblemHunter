"""Finite checks of the packing and compression lemmas. No sampling."""
from itertools import product, permutations, combinations
from collections import Counter
from fractions import Fraction as F
from math import prod, comb
import numpy as np


def mul(x,y):
    # GF(4), modulus z^2+z+1
    return ((y & 1)*x) ^ ((y >> 1)*((x << 1) ^ (7 if x & 2 else 0)))


def evaluate(f,x):
    a=0
    for c in f[::-1]:
        a=mul(a,x)^c
    return a


def test_packing():
    q=4
    a=range(q)
    assert all(sorted(mul(x,y) for y in a)==list(a) for x in range(1,q))
    # Arbitrary nonsymmetric subunit matrix with a deliberately uneven row.
    W=[[F(1) if x==y else F((11*x+3*y+5*x*y)%13+1,128) for y in a] for x in a]
    for K in (1,2,3,4):
        L=4
        words=[tuple(evaluate(f,x) for x in range(L)) for f in product(a,repeat=K)]
        assert len(set(words))==q**K
        B=max(sum(W[x][x^g] for x in a)/q for g in range(1,q))
        assert B*q<1
        direct=sum(prod(W[x][y] for x,y in zip(u,v))
                   for u in words for v in words if u!=v)/len(words)
        tot=F(0)
        upper=F(0)
        buckets=Counter()
        for g in words[1:]:
            t=sum(x!=0 for x in g)
            buckets[t]+=1
            assert t>=L-K+1
            positions=[i for i,d in enumerate(g) if d][:K]
            assert len({tuple(u[i] for i in positions) for u in words})==q**len(positions)
            mean=sum(prod(W[x][x^z] for x,z in zip(u,g)) for u in words)/len(words)
            assert mean<=B**min(t,K)
            tot+=mean
        for t in range(L-K+1,L+1):
            count=comb(L,t)*q**(K-L+t)
            assert buckets[t]<=count
            upper+=count*B**min(t,K)
        assert direct==tot<=upper
        print('GF4 K',K,'buckets',sorted(buckets.items()),'cross',tot,'support bound',upper)


def test_labels():
    # The greedy conditional-expectation method, with independent brute force.
    # Small q permits comparison with all permutations at every prefix.
    q,h=8,3
    V=range(q)
    W=[[0 if x==y else (x*11+y*5+x*y*7)%19 for y in V] for x in V]
    def score(p):
        return sum(sum(W[p[x]][p[x^s]] for x in V)**h for s in range(1,q))
    perms=list(permutations(V))
    exact={p:score(p) for p in perms}
    pref=()
    def avg(ps):
        return F(sum(exact[p] for p in ps),len(ps))
    init=prior=avg(perms)
    while len(pref)<q:
        options=[]
        for y in sorted(set(V)-set(pref)):
            t=pref+(y,)
            ps=[p for p in perms if p[:len(t)]==t]
            options.append((avg(ps),t,ps))
        val,pref,perms=min(options)
        assert val<=prior
        prior=val
    assert score(pref)==prior
    # For each offset separately all permutations yield a uniform matching.
    # Compare exact first three moments via repeated-edge partitions.
    edges=list(combinations(V,2))
    def moment(h):
        ans=F()
        for term in product(edges,repeat=h):
            support=set(term)
            j=len(support)
            if len(set(v for e in support for v in e))!=2*j:
                continue
            val=prod(W[x][y]+W[y][x] for x,y in term)
            ans+=F(val,prod(q-1-2*i for i in range(j)))
        return ans
    for r in (1,2,3):
        predicted=(q-1)*moment(r)
        actual=F(sum(sum(sum(W[p[x]][p[x^s]] for x in V)**r
                           for s in range(1,q)) for p in exact),len(exact))
        assert predicted==actual
        print('matching total moment',r,predicted)
    print('permutation potential',init,'->',prior,'labeling',pref)


def test_rates():
    count=0
    for i in range(1,20):
        for j in range(1,12):
            R=F(i,9)
            c=R+F(j,6)
            r=2*R*c/(R+c)
            alpha=R/r
            assert r<c and alpha>F(1,2)
            assert min(c*(1-alpha),(c-r)*alpha)==(c-R)/2
            for L in (2,3,7,23,67,100):
                K=int(alpha*L)
                for t in range(L-K+1,L+1):
                    exp=c*min(K,t)-r*(K-L+t)
                    assert exp>=min(c*(L-K),(c-r)*K)
                    count+=1
    print('exact rate and floor inequalities',count)


def kron(xs):
    m=np.ones((1,1))
    for t in xs:
        m=np.kron(m,t)
    return m


def projector(rho,b,lo,hi):
    w,v=np.linalg.eigh(rho)
    u=v[:,(w>=2.**(-b*hi))&(w<=2.**(-b*lo))]
    return u@u.T


def test_quantum():
    # Test the order of the two smoothing projections, their operator cap,
    # and domination by the average state with genuinely noncommuting outputs.
    A=np.diag([.9,.1])
    B=np.array([[.5,.4],[.4,.5]])
    assert np.linalg.norm(A@B-B@A)>.1
    avg=(A+B)/2
    b=5
    a=.30
    lower=.6
    words=[kron(t) for t in product((A,B),repeat=b)]
    tau=kron([avg]*b)
    P=projector(tau,b,lower,1.12)
    assert 0<round(np.trace(P))<len(tau)
    worst=0
    for rho in words:
        Q=projector(rho,b,a,.95)
        sigma=P@Q@rho@Q@P
        assert np.linalg.norm(P@Q-Q@P)>.01
        assert np.linalg.norm(P@sigma@P-sigma)<1.e-11
        w=[2**(a*b)*np.trace(sigma@y) for y in words]
        assert min(w)>=-1.e-11 and max(w)<=1+1.e-11
        assert np.isclose(np.mean(w),2**(a*b)*np.trace(sigma@tau))
        assert np.mean(w)<=2**((a-lower)*b)+1.e-11
        worst=max(worst,np.mean(w))
    print('noncommuting b=5 cap OK, mean at most %.8f, reference bound %.8f'%
          (worst,2**((a-lower)*b)))


if __name__=='__main__':
    test_rates()
    test_labels()
    test_packing()
    test_quantum()
