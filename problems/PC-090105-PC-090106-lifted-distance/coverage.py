"""Independent branch, elimination and witness checks for PC-90105/90106."""
from collections import Counter
from itertools import combinations
from math import comb
from pathlib import Path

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
    ten = comb(len(suffix)-3,3)*32**3 if len(suffix)>=6 else 0
    a, b, c, d = 32, 140, 812, 4620
    return [(0,0), (0,14*d), (14*c,14*c), (14*c,91*b*b),
            (66*b*b,66*b*b), (91*a*a,70*a**3), (ten,ten)]


def elimination(columns, f):
    # Low pivots on the whole 432-row matrix, with the tag bits appended.
    basis = {}
    for site in f:
        for q, col in columns[site]:
            r = col
            while r:
                bit = r & -r
                assert bit < (1<<432), ("nonzero tag on a free kernel",f,q)
                if bit not in basis:
                    basis[bit] = r
                    break
                r ^= basis[bit]
    return 192-len(basis)



def direct(d,case):
    # Construct each ROW of the two check matrices using the nonzero
    # columns of the Julia translation matrices. No edge extraction here.
    group = d["GROUP"]
    assert len(set(group))==len(group)==18
    def mul(a,b):
        return tuple(b[i-1] for i in a)
    index = {v:i for i,v in enumerate(group)}
    assert all(mul(a,b) in index for a in group for b in group)
    right_inv = [next(g for g in group if mul(g,b)==d["ID"]) for b in d["B"]]
    def part(code, side, row, col, g):
        value=0
        for i,a in enumerate(d["A"]):
            for j in range(6):
                x = mul(a,g) if side else g
                if (code=="X" and side) or (code=="Z" and not side):
                    x = mul(x,right_inv[j])
                if code=="X":
                    l=d["HA"][row][i]
                    r=d["GB"][col][d["P"][case][j] if side else j]
                else:
                    l=d["GA"][row][i]
                    r=d["HB"][col][j if side else d["P"][case][j]]
                if l==r=="1":
                    value |= 1<<(18*(6*i+j)+index[x])
        return value
    return [[part(c,s,r,t,g) for s in range(2) for g in group
             for r in range(4) for t in range(3)] for c in "XZ"]


def dimensions(path):
    records = [list(map(int,l.split())) for l in Path(path).read_text().splitlines()]
    assert len(records)==1730
    for sec,start in [("X",2),("Z",866)]:
        cols=[[] for _ in ALL]
        for q,(v,u,b,a,t) in enumerate(records[start:start+864]):
            cols[u].append((q,a<<(12*u) | b<<(216+12*v) | t<<432))
        kinds=set()
        for i in ALL:
            labels = tuple(sorted((x>>(12*i)) & 4095 for _,x in cols[i]))
            assert len(labels)==len(set(labels))==48 and labels[0]>0
            kinds.add(labels)
        for labels in kinds:
            dp=[Counter({0:1})]+[Counter() for _ in range(6)]
            for x in labels:
                for k in range(6,0,-1):
                    for y,n in dp[k-1].items():
                        dp[k][x^y] += n
            assert [d[0] for d in dp]==[1,0,0,32,108,672,3808]
        dims = [elimination(cols,[i for i in ALL if f>>i&1]) for f in FREE]
        print(sec,"free nullities",sorted(Counter(dims).items()),"all free tags zero",flush=True)
        yield sec,dims
