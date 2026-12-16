"""Independent checks for the five-block proof of PC-90101."""
from collections import Counter
from hashlib import sha256
from itertools import combinations
from math import comb
from pathlib import Path
import runpy
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")
root = Path(__file__).resolve().parent
d = runpy.run_path(str(root/"instance.py"))
basis = d["basis"]
ALL = range(18)
GRAPH = "36b387a201f5fdb6423f9b9c254be5fd7c977537a0886e5f962baee7c5ad32e3"


def rotate(q, count=1):
    return q//18*18+(q+count*6)%18


def mask(f):
    return sum(1<<i for i in f)


def orbit(f):
    return [(mask(rotate(i,t) for i in f), t) for t in range(3)]


SETS = sorted({max(orbit(f))[0] for f in combinations(ALL,5)})
assert len(SETS)*3 == comb(18,5) == 8568


def direct():
    """Apply both translation matrices to rows instead of decoding edge endpoints."""
    group = d["GROUP"]
    assert len(set(group)) == len(group) == 18
    def mul(a,b):
        return tuple(b[i-1] for i in a)
    index = {v:i for i,v in enumerate(group)}
    assert all(mul(a,b) in index for a in group for b in group)
    generated = {d["ID"]}
    for _ in ALL:
        generated.update({mul(a,b) for a in generated for b in d["A"]+d["B"]})
    assert generated == set(group)
    right_inv = [next(g for g in group if mul(g,b)==d["ID"]) for b in d["B"]]
    def row(code,side,r,t,g):
        value = 0
        for i,a in enumerate(d["A"]):
            for j in range(6):
                x = mul(a,g) if side else g
                if (code=="X" and side) or (code=="Z" and not side):
                    x = mul(x,right_inv[j])
                if code=="X":
                    left = d["HA"][r][i]
                    right = d["GB"][t][d["P"][7][j] if side else j]
                else:
                    left = d["GA"][r][i]
                    right = d["HB"][t][j if side else d["P"][7][j]]
                if left == right == "1":
                    value |= 1<<(18*(6*i+j)+index[x])
        return value
    return [[row(c,s,r,t,g) for s in range(2) for g in group
             for r in range(4) for t in range(3)] for c in "XZ"]


def profiles(n, budget=36, last=36):
    if not n:
        yield ()
        return
    for v in range(3, min(last, budget-3*(n-1))+1):
        for p in profiles(n-1, budget-v, v):
            yield (v,)+p


def schedules():
    for s in range(6,13):
        caps = [(6,), (5,5), (5,4,4), (4,)*4, (4,3,3,3,3), (3,)*6, (3,)*7][s-6]
        count = 0
        for p in profiles(s):
            count += 1
            assert all(x<=y for x,y in zip(p[5:],caps))
            if s==10 and p[5]==4:
                assert p[:6]==(4,)*6
            if s>=11:
                assert p.count(3)>=s-(3 if s==11 else 0)
        print("Occupied",s,"profiles",count,"outside caps",*caps)
    triples = set()
    for T in combinations(range(13),3):
        c = Counter(i%3 for i in T)
        if len(c)==1 or any(c[j]==2 and c[(j+1)%3] for j in range(3)):
            triples.add(T)
    assert all(triples.intersection(combinations(f,3)) for f in combinations(range(13),4))
    print("Triples",len(triples),"cover all",comb(13,4),"four-sets")
    for count in range(6,14):
        for r in [3,4]:
            pairs = {a+b for a in combinations(range(count-r),3)
                     for b in combinations(range(3,count),r) if a[-1]<b[0]}
            assert pairs==set(combinations(range(count),3+r))
    # For eleven occupied sites, any <=3 exceptions can be extended to
    # three marked free sites in a highest-index tie break.
    tests=0
    for occupied in combinations(ALL,11):
        for exc in combinations(occupied,3):
            other = [u for u in occupied if u not in exc]
            f = sorted(exc+tuple(other[-2:]))
            assert other[-3]<f[3] and f[3]-3>=6
            tests+=1
    print("Eleven-site tie checks",tests,"orbit representatives",len(SETS))


def elimination(cols, f):
    """Low pivot first on the full checks. Return nullity and OR of attainable tags."""
    piv = {}
    tags = 0
    for i in ALL:
        if not (f>>i)&1:
            continue
        for col in cols[i]:
            x = col
            while x:
                bit = x & -x
                if bit >= (1<<432):
                    tags |= x>>432
                    break
                if bit not in piv:
                    piv[bit]=x
                    break
                x ^= piv[bit]
    return 240-len(piv),tags


def witness(sec,check,stab,edges):
    table = {line[0]:list(map(int,line[1:].split())) for line in
             (root/"witness.txt").read_text().splitlines()}
    w = table[sec]
    assert w==sorted(set(w)) and len(w)==38 and 0<=min(w)<=max(w)<864
    v = mask(w)
    assert all(not (v&h).bit_count()%2 for h in check)
    assert len(basis(stab+[v]))==429
    degrees = Counter(edges[q][1] for q in w)
    chosen = sorted(degrees,key=lambda i:(degrees[i],i))[-5:]
    largest,t = max(orbit(chosen))
    print(sec,"weight 38, syndrome zero, augmented rank 429. Degrees",sorted(degrees.values(),reverse=True))
    print(sec,"control",SETS.index(largest),"rotated support",*sorted(rotate(q,t) for q in w))


def validate(sec, rows, dims):
    assert len(rows)==len(SETS)
    totals = [0]*24
    for i,(line,m,dt) in enumerate(zip(rows,SETS,dims)):
        a = list(map(int,line.split()))
        assert a[:4]==[i,m,*dt] and len(a)==28
        for j in range(4,28,3):
            h,e,n = a[j:j+3]
            assert 0<=e<=h and n>=0 and (e or not n)
        assert a[4]==int(bool(dt[1]))
        for j,x in enumerate(a[4:]):
            totals[j]+=x
    for k in range(8):
        print(sec,"exterior",k,*totals[3*k:3*k+3])
    print(sec,"totals",*(sum(totals[j::3]) for j in range(3)))


def main(path, quick=False):
    edges = d["build"](7,path)
    assert sha256(path.read_bytes()).hexdigest()==GRAPH
    raw = direct()
    assert raw==list(map(d["rows"],edges))
    assert all(len(basis(h+[(1<<864)-1]))==428 for h in raw)
    for e in edges:
        for q,(a,b,x,y) in enumerate(e):
            assert e[rotate(q)]==(rotate(a),rotate(b),x,y)
    print("Direct row construction, cyclic symmetry and parity passed")
    rec = [list(map(int,l.split())) for l in path.read_text().splitlines()]
    assert len(rec)==1730
    for sec,start,h,s,e in [("X",2,raw[1],raw[0],edges[1]),("Z",866,raw[0],raw[1],edges[0])]:
        witness(sec,h,s,e)
        cols = [[] for _ in ALL]
        for q,(l,r,a,b,t) in enumerate(rec[start:start+864]):
            assert (l,r,a,b)==e[q] and 0<=t<256
            cols[r].append((a<<(12*l)) | (b<<(216+12*r)) | (t<<432))
        labels = {tuple(x>>(216+12*i)&4095 for x in cols[i]) for i in ALL}
        assert len(labels)==1
        labels = labels.pop()
        assert len(set(labels))==48 and 0 not in labels
        dp = [Counter({0:1})]+[Counter() for _ in range(6)]
        for a in labels:
            for k in range(6,0,-1):
                for y,n in dp[k-1].items():
                    dp[k][y^a]+=n
        assert [a[0] for a in dp]==[1,0,0,32,108,672,3808]
        dims = [elimination(cols,m) for m in SETS]
        print(sec,"free nullities",sorted(Counter(t[0] for t in dims).items()))
        print(sec,"nonzero kernel tags",[(i,v) for i,(u,v) in enumerate(dims) if v],flush=True)
        if not quick:
            validate(sec,(root/(sec+"36.txt")).read_text().splitlines(),dims)
    schedules()


if __name__=="__main__":
    assert len(sys.argv)==2 or sys.argv[2:]==["--input-only"]
    main(Path(sys.argv[1]),len(sys.argv)==3)
