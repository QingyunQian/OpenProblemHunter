"""Check the three-check exclusion using exact integers. Python >=3.10."""
from itertools import product, combinations, combinations_with_replacement
from math import comb
from pathlib import Path
from functools import reduce
from operator import xor
import json

if not __debug__:
    raise SystemExit("Run without -O")

def dot(a,b):
    return (a & b).bit_count() % 2

def wt(a):
    return ((a | a>>1) & 0x1555).bit_count()

def sym(a,b):
    return dot(((a & 0x1555)<<1) | ((a & 0x2aaa)>>1), b)

def span(generators):
    r = [0]
    for x in generators:
        r += [y^x for y in r]
    return r

def k(n,r,i):
    return sum((-1)**j * 3**(r-j) * comb(i,j)*comb(n-i,r-j)
               for j in range(r+1))

def initial():
    # The two short physical enumerator certificates.
    for w in range(8):
        z = [3*k(7,r,w) for r in range(3)]
        val = sum(t*(z[r]-128*(r==w)) for r,t in enumerate([10,4,2]))
        val -= 4*(-1)**w * (z[0]+z[1])
        assert val == 128*[-1,5,1,3,0,0,0,0][w]
    c = []
    for i,j in product(range(3),range(6)):
        b = lambda r,s: 3*k(2,r,i)*k(5,s,j)
        val = sum(t*(b(r,s)-128*((r,s)==(i,j)))
                  for r,s,t in [(0,0,24),(0,1,10),(0,2,4),(1,0,7),(1,1,3),(2,0,2)])
        c.append(val-(-1)**(i+j)*(4*b(0,1)+6*b(1,0)))
    assert c == [-768,640,256,576,0,0,1216,576,672,96,0,0,896,768,192,0,0,0]

def parents():
    # Subspaces of F_2^3 with zero omitted.
    cells = sorted({tuple(sorted({a,b,a^b}-{0})) for a,b in product(range(8),repeat=2)})
    gl = [span(b) for b in product(range(1,8),repeat=3) if len(set(span(b)))==8]
    assert (len(cells),len(gl)) == (15,168)
    shifts = [[cells.index(tuple(sorted(p[x] for x in c))) for c in cells] for p in gl]
    def pair(c):
        return c[:2] if len(c)==3 else (0,c[0] if c else 0)
    def word(u,c):
        a,b = pair(c)
        return 2*dot(u,a)+dot(u,b)
    words = [[word(u,c) for c in cells] for u in range(1,8)]
    seen = set()
    for v in combinations_with_replacement(range(15),7):
        if v in seen:
            continue
        if any(sum(bool(row[i]) for i in v)<4 for row in words):
            continue
        S = [0]+[sum(row[x]<<(2*j) for j,x in enumerate(v)) for row in words]
        if any(sym(a,b) for a,b in combinations(S,2)):
            continue
        assert len(set(S))==8 and min(map(wt,S[1:]))>=4
        seen.update(tuple(sorted(p[i] for i in v)) for p in shifts)
        yield S

def data(S):
    R = [x for x in range(16384) if not any(sym(x,y) for y in (S[1],S[2],S[4]))
         and all(x < (x^y) for y in S[1:])]
    assert len(R)==256 and R[0]==0
    index = {x^y:i for i,x in enumerate(R) for y in S}
    assert len(index)==2048
    L = {i for i,x in enumerate(R) if any(wt(x^y)<=2 for y in S)}
    plus = lambda a,b: index[R[a]^R[b]]
    comm = lambda a,b: not sym(R[a],R[b])
    return R,L,plus,comm

def forbidden(L,plus,comm):
    for a,b,c in combinations(sorted(L-{0}),3):
        if not (comm(a,b) and comm(a,c) and comm(b,c)):
            continue
        ab = plus(a,b)
        if ab!=c and {ab,plus(a,c),plus(b,c),plus(ab,c)} <= L:
            return True
    return False

def grid(L,plus,comm):
    A,B = [13,67,78],[17,79,94]
    for x,y,z in (A,B):
        assert plus(x,y)==z
    assert all(comm(i,j) for i,j in combinations(A+B,2))
    cross = {plus(i,j) for i,j in product(A,B)}
    assert len(cross | set(A+B) | {0})==16 and cross <= L
    return [A,B]

def verify(cert,S,R,L,plus,comm):
    t = next(x for x in range(16384) if all(sym(x,s)==wt(s)%2 for s in S))
    q = [(-1)**(wt(x)+sym(x,t)) for x in R]
    assert all(q[i]==(-1)**(wt(x^s)+sym(x^s,t)) for i,x in enumerate(R) for s in S)
    total = [0]*256
    def add_b(i,c,shadow=False):
        assert 0<=i<256
        for j in range(256):
            total[j] += c * (3 if comm(i,j) else -3) * (q[j] if shadow else 1)
    for name,c in cert.items():
        assert type(c) is int and c!=0
        if name=='n':
            total[0] += 16*c
            add_b(0,-c)
        elif name[0] in ('s','b','l'):
            i = int(name[1:])
            if name[0]=='l':
                assert i in L
            else:
                assert c>0
            add_b(i,c,name[0]=='s')
            if name[0]!='s':
                total[i] -= 16*c
        else:
            assert name[0]=='t'
            a,b,g = map(int,name[1:].split(','))
            assert all(0<x<256 for x in (a,b,g))
            H = {0,a,b,plus(a,b)}
            assert len(H)==4 and H<=L and comm(a,b)
            assert g not in H and all(comm(g,h) for h in H)
            for h in H:
                j = plus(g,h)
                add_b(j,3*c)
                total[j] -= 144*c
                total[h] -= 32*c
    assert total[0]<0 and max(total)<=0
    return total[0]

def main():
    initial()
    certs = json.loads(Path(__file__).with_name("dual.json").read_text())
    count = direct = 0
    margins = []
    for i,S in enumerate(parents()):
        count += 1
        R,L,plus,comm = data(S)
        if forbidden(L,plus,comm):
            direct += 1
            continue
        cases = grid(L,plus,comm) if i==55 else [[]]
        for j,extra in enumerate(cases):
            tag = str(i)+(f"-{j}" if extra else "")
            margins.append(verify(certs.pop(tag),S,R,L|set(extra),plus,comm))
    assert (count,direct,len(margins),len(certs))==(63,33,31,0)
    print("Physical identities checked. 63 orbits with minimum weight at least four.")
    print("33 direct exclusions, 29 single duals, 1 grid with both branches excluded.")
    print("31 integer duals checked. Largest coefficient on a_0 =",max(margins))
    print("PASS: no ((7,3,3))_2 code stabilized by three independent Pauli checks.")
if __name__=="__main__":
    main()
