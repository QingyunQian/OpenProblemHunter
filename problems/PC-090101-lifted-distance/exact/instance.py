"""Case 7. Adapted from PC-90082 and PC-90103. See NOTICE."""
from itertools import permutations, product
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions")
HA = ("10000111","01001011","00101101","00011110")
GA = ("01111000","10110100","11010010","11100001")
HB = ("100011","010101","001110")
GB = ("011100","101010","110001")
P = {7:(0,1,5,4,3,2),5:(0,1,3,4,2,5),6:(0,1,5,3,4,2)}
ID = (1,2,3,4,5,6)


def cycles(*parts):
    out = list(ID)
    for c in parts:
        for i,j in zip(c,c[1:]+c[:1]):
            out[i-1] = j
    return tuple(out)


def mul(x,y):
    return tuple(y[i-1] for i in x)


def inv(x):
    return tuple(x.index(i)+1 for i in ID)


F = cycles((5,6))
T = cycles((1,3,2),(4,5))
A = [ID,ID,F,F,cycles((1,3,2),(4,5,6)),T,T,cycles((1,3,2),(4,6,5))]
B = [ID,F,cycles((4,5,6)),T,cycles((1,2,3),(4,5)),cycles((1,3,2),(4,6))]
GROUP = sorted(x+y for x in [(1,2,3),(2,3,1),(3,1,2)] for y in permutations([4,5,6]))


def tensor(left,right,i,j):
    return sum(1<<(3*a+b) for a,h in enumerate(left) for b,k in enumerate(right)
               if h[i]==k[j]=="1")


def generate(case):
    hx,hz = [],[]
    p=P[case]
    for i,j,g in product(range(8),range(6),GROUP):
        l=mul(inv(A[i]),g)
        r=mul(g,B[j])
        hx.append((GROUP.index(g),GROUP.index(mul(l,B[j])),
                   tensor(HA,GB,i,j),tensor(HA,GB,i,p[j])))
        hz.append((GROUP.index(r),GROUP.index(l),
                   tensor(GA,HB,i,p[j]),tensor(GA,HB,i,j)))
    return hx,hz


def rows(edges):
    mat=[0]*432
    for q,(u,v,a,b) in enumerate(edges):
        for k in range(12):
            if a>>k&1: mat[12*u+k] |= 1<<q
            if b>>k&1: mat[216+12*v+k] |= 1<<q
    return mat

def reduce_row(x, pivots):
    while x and x.bit_length()-1 in pivots:
        x ^= pivots[x.bit_length()-1]
    return x


def basis(rows):
    pivots = {}
    for x in rows:
        r = reduce_row(x, pivots)
        if r:
            pivots[r.bit_length()-1] = r
    return pivots


def tests(n, check, stab):
    a, b = basis(check), basis(stab)
    out = []
    for i in range(n):
        if i not in b:
            v = 1 << i
            for j in sorted(b):
                v |= ((b[j] & v).bit_count() % 2) << j
            r = reduce_row(v, a)
            if r:
                a[r.bit_length()-1] = r
                out.append(r)
    assert len(a)+len(b) == n
    assert len(basis(check+out)) == len(basis(check)) + len(out) == n-len(b)
    assert all((h & s).bit_count() % 2 == 0 for s in stab for h in check+out)
    return out




def build(case,path):
    x,z=generate(case)
    hx,hz=map(rows,(x,z))
    k={5:8,6:16,7:8}[case]
    print("case",case,"ranks",len(basis(hx)),len(basis(hz)))
    assert len(basis(hx))+len(basis(hz))==864-k
    assert all((r&s).bit_count()%2==0 for r in hx for s in hz)
    assert all(r.bit_count()==12 for r in hx+hz)
    with path.open("w") as out:
        print(18,k,1,file=out)
        print(*range(18),file=out)
        for e,h,t in [(z,hz,hx),(x,hx,hz)]:
            tags=tests(864,h,t)
            assert len(tags)==k
            for i,(u,v,a,b) in enumerate(e):
                p=sum(((c>>i)&1)<<j for j,c in enumerate(tags))
                print(u,v,a,b,p,file=out)
    return x,z
