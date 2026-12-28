"""Finite checks of the score bookkeeping and pivot inversion. Python 3.10+."""
from collections import Counter
from itertools import product
from random import Random


def strings(bound=18):
    counts = Counter()
    for length in range(1, bound+1):
        for digits in product("12",repeat=length):
            w = "".join(digits)
            score = w.count("2")-w.count("1")
            if "222" in w and w!="222":
                continue
            # Necessary conditions at interior double runs.
            if ("21221" in w or "12212" in w) and w not in ("21221","12212"):
                continue
            if "12211221" in w:
                continue
            counts["possible"]+=1
            assert score<=3
            same=sum(a==b for a,b in zip(w,w[1:]))
            assert same <= 11+3*max(-score,0)
            if score==3:
                assert w=="222" or (w.startswith("22") and w.endswith("22") and
                                     all(a!=b for a,b in zip(w[1:-2],w[2:-1])))
                counts["equal"]+=1
    for length in range(2, bound+1):
        for digits in product("12",repeat=length):
            w="".join(digits)
            periodic=(w*5)[:length+7]
            if length>4 and "222" in periodic:
                continue
            if length>5 and ("21221" in periodic or "12212" in periodic):
                continue
            if length>6 and "12211221" in periodic:
                continue
            counts["cycles"]+=1
            score = w.count("2")-w.count("1")
            assert score<=4
            if score>0:
                assert length<=6 and w.count("1")<=2
                counts["positive"]+=1
    print("necessary string constraints through",bound,dict(counts))


def pieces():
    checked=0
    # l >= 6 has negative budget in (1). Enumerate all smaller totals,
    # even when no physical component realizes the totals.
    for l in range(1,6):
        for j in range(l-1,2*l+1):
            for u in range(4*l-2*j+1):
                for a in range(4*l-2*j-u+1):
                    for f in range(4*l-2*j-u-a+1):
                        for surplus in range(9):
                            # surplus is the sum of (multiplicity - 2).
                            if not j+u and surplus:
                                continue
                            if not u and a%2:
                                continue
                            if not a and not u and j==l-1 and surplus%2:
                                continue
                            value=2*f-3*(2*(j+u)+surplus)
                            checked+=1
                            assert value<=10-2*l-8*u-2*a
                            if value<=0:
                                continue
                            if a:
                                assert (l==1 and a==2 and j==u==0 and 1<=f<=2) or (
                                    l==2 and j==1 and a==2 and not u and f==4 and not surplus)
                            else:
                                assert j==l-1 and not u and l<=4 and not surplus
                                slack=4*l-2*j-f
                                assert slack<=4-l
    print("piece budgets",checked)


def forest():
    rng=Random(90155)
    total=0
    for n in (1,2,4,8,16,32,64):
        for _ in range(100):
            # Every parent precedes its children. A root has a singleton
            # pivot and other pivots join a vertex and its parent.
            parent=[rng.randrange(-1,v) for v in range(n)]
            level=[]
            for v,p in enumerate(parent):
                level.append(0 if p<0 else level[p]+1)
            demands=[rng.randrange(2) for v in range(n)]
            pivots=demands.copy()
            descendants=[1<<v for v in range(n)]
            for v in reversed(range(n)):
                p=parent[v]
                if p>=0:
                    pivots[p]^=pivots[v]
                    descendants[p]|=descendants[v]
            y=sum(bit<<v for v,bit in enumerate(demands))
            for v,bit in enumerate(pivots):
                assert bit==(y & descendants[v]).bit_count()%2
                assert bit^(sum(pivots[c] for c,p in enumerate(parent) if p==v)%2)==demands[v]
                total+=1
            for h in set(level):
                assert sum(pivots[i] for i in range(n) if level[i]==h)<=sum(demands)
    print("forest pivot identities",total)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    strings()
    pieces()
    forest()
    print("PASS")
