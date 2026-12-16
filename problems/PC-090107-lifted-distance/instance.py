"""PC-90107. Binary basis and tag construction adapted from PC-90105/90106.
See NOTICE. All indices except for permutation symbols start at zero."""
from itertools import product
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions")

HA = ("10000111","01001011","00101101","00011110")
GA = ("01111000","10110100","11010010","11100001")
GB = ("1011100","1110010","0111001")
P = (0,1,2,5,3,6,4)


def cycles(*parts):
    out = list(range(1,10))
    for c in parts:
        for i,j in zip(c,c[1:]+c[:1]):
            out[i-1] = j
    return tuple(out)


def mul(x,y):
    return tuple(y[i-1] for i in x)


def inv(x):
    return tuple(x.index(i)+1 for i in range(1,10))


F = cycles((5,9,8,7,6))
U = (1,4,3,2)
R = cycles(U,(6,9),(7,8))
S = cycles(U,(5,6),(7,9))
T = cycles(U,(5,7),(8,9))
V = cycles(U,(5,8),(6,7))
A = [cycles(),cycles(),F,F,R,S,T,V]
B = [cycles(),cycles(),F,F,R,R,S]
group = set(A)
while True:
    more = {mul(i,j) for i in A for j in group} - group
    if not more:
        break
    group.update(more)
G = sorted(group)
assert set(B)<=group and len(G)==20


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




# Select a basis of the orthogonal complement of GB. Any invertible
# change of basis within a check block preserves the row space.
HB = []
for t in range(1,128):
    if all((int(x,2)&t).bit_count()%2==0 for x in GB):
        if reduce_row(t,basis([int(x,2) for x in HB])):
            HB.append(f'{t:07b}')
assert len(HB)==4


def tensor(a,b,i,j):
    return sum(1<<(len(b)*x+y) for x,h in enumerate(a)
               for y,k in enumerate(b) if h[i]==k[j]=='1')


def edges():
    x,z = [],[]
    for i,j,g in product(range(8),range(7),G):
        l=mul(inv(A[i]),g)
        r=mul(g,B[j])
        x.append((G.index(g),G.index(mul(l,B[j])),tensor(HA,GB,i,j),tensor(HA,GB,i,P[j])))
        z.append((G.index(r),G.index(l),tensor(GA,HB,i,P[j]),tensor(GA,HB,i,j)))
    return x,z


def rows(edges,b):
    mat=[0]*(40*b)
    for q,(u,v,a,c) in enumerate(edges):
        for k in range(b):
            if a>>k&1: mat[b*u+k] |= 1<<q
            if c>>k&1: mat[(20+v)*b+k] |= 1<<q
    return mat


def forward(a,b,z=False):
    # Row-by-row reproduction of the two block-diagonal translations.
    for second,h,x,y in product(range(2),G,a,b):
        w=0
        for i,j in product(range(8),range(7)):
            jj=P[j] if second!=z else j
            if x[i]!=y[jj] or x[i]=='0':
                continue
            g=mul(A[i],h) if second else h
            if second!=z:
                g=mul(g,inv(B[j]))
            w |= 1<<(140*i+20*j+G.index(g))
        yield w


def pure_sector(x,tag):
    # Classify the kernel of H_X on each of the eight single-i slices.
    b=12
    for i in range(8):
        p={}
        ker=[]
        for j in range(140):
            q=140*i+j
            u,v,a,c=x[q]
            s=(a<<(u*b))^(c<<((20+v)*b))
            w,t=1<<j,tag[q]
            while s:
                d=s.bit_length()-1
                if d not in p:
                    p[d]=(s,w,t)
                    break
                r,m,l=p[d]
                s,w,t=s^r,w^m,t^l
            else:
                ker.append((w,t))
        assert len(ker)==20
        w=t=0
        best=141
        for k in range(1,1<<20):
            m,l=ker[(k&-k).bit_length()-1]
            w,t=w^m,t^l
            if t:
                best=min(best,w.bit_count())
        assert best==35
        print(f'i={i}  rank={len(p)}  nullity={len(ker)}  minimum_nonzero_tag={best}')


def build():
    x,z=edges()
    hx,hz=rows(x,12),rows(z,16)
    assert hx==list(forward(HA,GB))
    assert hz==list(forward(GA,HB,True))
    assert (len(basis(hx)),len(basis(hz)))==(480,636)
    assert not any((h&s).bit_count()%2 for h in hx for s in hz)
    print("n=1120 rank_X=480 rank_Z=636 k=4 orthogonal=True")
    witness=sum(1<<(20*j+t) for j in range(7) for t in range(5))
    assert witness.bit_count()==35
    assert not any((witness&h).bit_count()%2 for h in hx)
    assert len(basis(hz+[witness]))==637
    print("weight=35 sector=Z syndrome=0 augmented_rank_Z=637")
    with Path("gen8.txt").open("w") as f:
        for e,h,s,b in [(z,hz,hx,16),(x,hx,hz,12)]:
            tests4=tests(1120,h,s)
            assert len(tests4)==4
            print(20,b,56,4,file=f)
            tag=[]
            for i,(u,v,a,c) in enumerate(e):
                tag.append(sum(((t>>i)&1)<<j for j,t in enumerate(tests4)))
                print(u,v,a,c,tag[-1],file=f)
    pure_sector(x,tag)


if __name__=='__main__':
    build()
