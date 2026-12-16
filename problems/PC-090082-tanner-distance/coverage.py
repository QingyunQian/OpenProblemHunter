"""Independent branch, elimination and witness checks for PC-90082."""
from collections import Counter
from itertools import combinations
from math import comb
from operator import xor
from functools import reduce
from pathlib import Path
import runpy
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")

ALL = range(18)
FREE = sorted(sum(1 << v for v in f) for f in combinations(ALL, 4))
assert len(FREE) == 3060


def profiles(n, budget=31, last=31):
    if not n:
        yield ()
        return
    for v in range(3, min(last, budget-3*(n-1))+1):
        for p in profiles(n-1, budget-v, v):
            yield (v,) + p


def schedules():
    for s in range(5,11):
        counts = []
        for p in profiles(s):
            d = p[4:]
            counts.append(d)
            if s==5:
                assert d[0]<=6
            if s==6:
                assert d[0]<=5
            if s==7:
                assert d[0]<=5 and d[1]<=4
            if s==8:
                assert d[0]<=4
            if s==9:
                assert d[0]==3
            if s==10:
                assert max(p)<=4 and p.count(4)<=1
        print("s",s,"profiles",len(counts),"componentwise outer maxima",list(map(max,zip(*counts))))
    # Check insertion order for sizes eight and ten independently.
    for k in (2,3):
        starts = [0] if k==2 else range(9)
        for start in starts:
            labels = range(start,14)
            prefixes = list(combinations(labels[:-k],k))
            suffixes = list(combinations(labels[k:],k))
            pairs = {a+b for a in prefixes for b in suffixes if a[-1]<b[0]}
            assert pairs == set(combinations(labels,2*k))
    for five in combinations(range(14),5):
        assert any(t[0]>=7 or t[2]<7 for t in combinations(five,3))
    ten_checks = 0
    for chosen in combinations(ALL,10):
        for special in (None,)+chosen:
            extra = special if special in chosen[3:] else chosen[3]
            f = chosen[:3] + (extra,)
            remaining = [i for i in chosen if i not in f]
            assert len(remaining)==6 and remaining[0]>f[2] and special not in remaining
            ten_checks += 1
    print("Five-sets",comb(14,5),"ten-set and exceptional-site cases",ten_checks)


def expected(mask):
    free = [v for v in ALL if mask>>v&1]
    suffix = [v for v in ALL if v>free[2] and v not in free]
    ten = comb(len(suffix)-3,3)*48**3 if len(suffix)>=6 else 0
    a, b, c, d = 48, 228, 948, 4668
    return [(0,0), (0,14*d), (14*c,14*c), (14*c,91*b*b),
            (66*b*b,66*b*b), (91*a*a,70*a**3), (ten,ten)]


def elimination(columns, f):
    # Low pivots on the whole 324-row matrix, with ten extra tag bits.
    basis = {}
    for site in f:
        for q, col in columns[site]:
            r = col
            while r:
                bit = r & -r
                assert bit < (1<<324), ("nonzero tag on a free kernel",f,q)
                if bit not in basis:
                    basis[bit] = r
                    break
                r ^= basis[bit]
    return 144-len(basis)


def positive(columns, source):
    witness = runpy.run_path(str(Path(__file__).with_name("instance.py")))["WITNESS"]
    support = set(witness)
    weights = Counter(source[q] for q in witness)
    order = sorted(weights,key=lambda i:(-weights[i],i))
    assert len(order)==7 and [weights[i] for i in order]==[6,6,5,4,4,4,3]
    f = order[:4]
    full = {q:c for site in columns for q,c in site}
    tag = reduce(xor,(full[q] for q in witness),0)
    assert 0<tag>>324<1024 and tag%(1<<324)==0
    for i in order[4:]:
        val = reduce(xor,(c for q,c in columns[i] if q in support),0)
        assert (val >> (9*i)) & 511 == 0
    basis = {}
    null = []
    for v in f:
        for q,c in columns[v]:
            r,vec = c,1<<q
            while r:
                bit = r&-r
                assert bit<1<<324
                if bit not in basis:
                    basis[bit] = (r,vec)
                    break
                a,b = basis[bit]
                r ^= a
                vec ^= b
            if not r:
                null.append(vec)
    outside = [q for q in witness if source[q] not in f]
    y = reduce(xor,(full[q] for q in outside),0)
    base = sum(1<<q for q in outside)
    while y%(1<<324):
        a,b = basis[y&-y]
        y ^= a
        base ^= b
    assert y==tag
    solutions = [base]
    for v in null:
        solutions += [x^v for x in solutions]
    want = sum(1<<q for q in witness)
    assert solutions.count(want)==1 and min(x.bit_count() for x in solutions)==32
    mask = sum(1<<i for i in f)
    print("Positive control, X free mask",mask,"dimension",len(null),
          "GH-146 recovered exactly once in this affine family")
    return mask


def check_graph(path):
    data = [list(map(int,l.split())) for l in Path(path).read_text().splitlines()]
    assert len(data)==1298 and data[:2]==[[18,10,1],list(ALL)]
    for sec,start in [("X",2),("Z",650)]:
        columns = [[] for _ in ALL]
        source = []
        for q,(i,j,a,b,t) in enumerate(data[start:start+648]):
            if sec=="Z":
                i,j,a,b = j,i,b,a
            col = a<<(9*i) | b<<(162+9*j) | t<<324
            columns[i].append((q,col))
            source.append(i)
        for i in ALL:
            assert len(columns[i])==36
            # Local syndrome enumerator with a degree cutoff.
            dp = [Counter({0:1})] + [Counter() for _ in range(6)]
            for q,c in columns[i]:
                label = (c>>(9*i))&511
                for k in range(6,0,-1):
                    for x,n in dp[k-1].items():
                        dp[k][x^label] += n
            assert [d[0] for d in dp]==[1,0,0,48,180,720,3720]
        dims = [elimination(columns,[v for v in ALL if m>>v&1]) for m in FREE]
        print(sec,"nullities",sorted(Counter(dims).items()),"nonzero free-kernel tags 0")
        witness = positive(columns,source) if sec=="X" else None
        yield sec, dims, witness


if __name__=="__main__":
    schedules()
    list(check_graph(sys.argv[1]))
