"""Independent branch, elimination and witness checks for PC-90101."""
from collections import Counter
from itertools import combinations
from math import comb
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions")

ALL = range(18)
FREE = sorted(sum(1 << v for v in f) for f in combinations(ALL, 4))
assert len(FREE) == 3060


def profiles(n, budget=32, last=32):
    if not n:
        yield ()
        return
    for v in range(3, min(last, budget-3*(n-1))+1):
        for p in profiles(n-1, budget-v, v):
            yield (v,) + p


def rotate(f):
    return sum(1<<((j+6)%18) for j in ALL if f>>j&1)

FREE=[f for f in FREE if f==min(f,rotate(f),rotate(rotate(f)))]
assert len(FREE)==1020 and len({g for f in FREE for g in (f,rotate(f),rotate(rotate(f)))})==3060

def schedules():
    for s in range(5,11):
        ds=[p[4:] for p in profiles(s)]
        bounds=[max(a) for a in zip(*ds)]
        assert bounds=={5:[6],6:[5,5],7:[5,4,4],8:[4]*4,9:[4]+[3]*4,10:[3]*6}[s]
        print("occupied",s,"exterior caps",*bounds)
    assert {(i,j,k,l) for i,j in combinations(range(14),2)
            for k,l in combinations(range(j+1,14),2)}==set(combinations(range(14),4))
    # For every four-set of degree-three positions one eligible triple is queried.
    for four in combinations(range(14),4):
        assert any(triple in TRIPLES for triple in combinations(four,3))
    for n in range(6,15):
        assert {(i,j,k,l,m,h) for i,j,k in combinations(range(n),3)
                for l,m,h in combinations(range(k+1,n),3)}==set(combinations(range(n),6))
    # It suffices to test two marked vertices. Pad a singleton or empty mark set.
    for occ in combinations(sorted(ALL,key=lambda x:x%6),10):
        for special in combinations(occ,2):
            free=set(occ[:2]+special)
            for x in occ:
                if len(free)==4:break
                free.add(x)
            limit=sorted(x%6 for x in free)[1]
            assert all(j%6>=limit for j in occ if j not in free)
    print("schedule audit passed")


def selected(triple):
    classes=[i%3 for i in triple]
    if len(set(classes))==1:return True
    if len(set(classes))==3:return False
    repeated=next(x for x in classes if classes.count(x)==2)
    return (repeated+1)%3 in classes


TRIPLES={t for t in combinations(range(14),3) if selected(t)}
assert len(TRIPLES)==144


def expected(f):
    v=sorted(j%6 for j in ALL if f>>j&1)
    n=sum(j%6>=v[1] and not (f>>j)&1 for j in ALL)
    a,b,c,d=32,140,812,4620
    ten=comb(n-3,3)*a**3 if n>=6 else 0
    return [(0,0),(0,14*d),(14*c,14*c),(14*c,91*b*b),(66*b*b,66*b*b),
            (91*(2*b-a)*a,len(TRIPLES)*a**3),(ten,ten)]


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
