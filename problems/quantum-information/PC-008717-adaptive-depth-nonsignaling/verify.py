"""Exact cycle decompositions, simultaneous periods, carries and symmetrization."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import lcm
from random import Random

rng = Random(8717)


def sample_flow(size, d):
    # A sum of walks. Bob's alphabet is larger. Marginals can vary by vertex.
    flow = Counter()
    for _ in range(7):
        k = rng.randint(1, d)
        seq = [(j % size, rng.randrange(d if j % 2 == 0 else d+3))
               for j in range(size*k)]
        flow.update(zip(seq,seq[1:]+seq[:1]))
    den = sum(flow.values())//size
    return {e:Fraction(c,den) for e,c in flow.items()}


def lift(size,d):
    flow = sample_flow(size,d)
    orig = flow.copy()
    Q = lcm(*range(1,d+1))
    out = [Counter() for _ in range(size*Q)]
    mass = 0
    while flow:
        v = next(iter(flow))[0]
        seq = []
        while v not in seq:
            seq.append(v)
            v = next(y for x,y in flow if x==v)
        seq = seq[seq.index(v):]
        edges = list(zip(seq,seq[1:]+seq[:1]))
        k = len(seq)//size
        assert k*size==len(seq) and 1<=k<=d and Q%k==0
        w = min(flow[e] for e in edges)
        mass += k*w
        for e in edges:
            flow[e] -= w
            if not flow[e]:
                del flow[e]
        for i,x in enumerate(seq):
            if x[0]==0:
                for j in range(size*Q):
                    out[j][edges[(i+j)%len(seq)]] += w
    assert mass==1
    for i,c in enumerate(out):
        assert c=={e:z for e,z in orig.items() if e[0][0]==i%size}


def certify(d,mods,r):
    q = lcm(*range(1,d+1))
    assert q==__import__("math").prod(mods)
    crt = {tuple(i%h for h in mods):i for i in range(q)}
    assert len(crt)==q
    Q = q**r
    for x,y in product(range(2),repeat=2):
        diff = Counter()
        for s,t in product(range(2),repeat=2):
            X,Y = x^s,y^t
            a,b = 1-2*s,1-2*t
            for A in range(Q):
                B = 0
                u = X
                for j in range(r):
                    digit = (A//q**j)%q
                    B += q**j*crt[tuple((digit+u*Y)%h for h in mods)]
                    u *= int(digit==q-1)
                assert B==(A+X*Y)%Q
                diff[a*b*(B-A)-a*s*y-a*b*s*t-b*t*x-x*y]+=1
        for p in range(2,18):
            wrong = sum(count for k,count in diff.items() if k%p)
            assert wrong == int(Q%p!=0)


if __name__=='__main__':
    for size,d,i in product([4,8,12],[2,3,4,5],range(5)):
        lift(size,d)
    for d,mods in [(2,[2]),(3,[2,3]),(4,[4,3]),(5,[4,3,5])]:
        for r in range(3):
            certify(d,mods,r)
    print("PASS 60 circulation lifts, 12 digit schemes across 16 target moduli and all 4 settings")
