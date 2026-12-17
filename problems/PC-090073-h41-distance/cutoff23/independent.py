"""Cross-check the 28 projections and rotations without using C++ tables."""
from itertools import combinations
from pathlib import Path
import runpy
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")

N=41
J=(1<<N)-1
IRRED=sum(1<<i for i in (20,19,17,16,14,11,10,9,6,4,3,1,0))


def multiply(a,b):
    v=0
    for i in range(N):
        if a>>i & 1:
            v ^= b << i
    return (v & J) ^ (v >> N)


def rem(v):
    while v.bit_length()>20:
        v ^= IRRED << (v.bit_length()-21)
    return v


def rank(rows):
    piv={}
    for r in rows:
        while r:
            k=r&-r
            if k not in piv:
                piv[k]=r
                break
            r ^= piv[k]
    return len(piv)


def orientation():
    assert rem(1<<N | 1)==0
    found=bytearray(1<<20)
    num=0
    for v in range(1,len(found)):
        if found[v]:
            continue
        num+=1
        for t in range(41):
            y=rem(v<<t)
            assert y and not found[y]
            found[y]=1
            assert rem(y<<((41-t)%41))==v
    assert num*41==len(found)-1
    print("Nonzero residue cycles",num,"all inverse shifts checked")


def projections(root):
    code=runpy.run_path(str(root/'instance.py'))['rebuild']()
    hx,hz=code['hx'],code['hz']
    for h in (hx,hz):
        assert len(h)==len({tuple(row) for row in h})==984
        assert sum(len(r)==20 for r in h)==369 and sum(len(r)==21 for r in h)==615
        assert all(any(v>=2624 for v in r) for r in h)
    print("Distinct stabilizer rows per sector, weight 20 and weight 21",369,615)
    H=[sum(1<<j for j,row in enumerate(hz[:123]) if i in row) for i in range(328)]
    def block(v,k):
        return (v>>(41*k)) & J
    for f,g in combinations(range(8),2):
        a,b=H[41*f],H[41*g]
        cof=[]
        for i in range(3):
            j,k=(i+1)%3,(i+2)%3
            cof.append(multiply(block(a,j),block(b,k))^multiply(block(a,k),block(b,j)))
        def det(v):
            x,y,z=[multiply(t,block(v,i)) for i,t in enumerate(cof)]
            return x^y^z
        def pair(v):
            return v in (f,g)
        def signature(v):
            t=det(v)
            low=(t^((t.bit_count()%2)*J))
            for j in range(3):
                if not pair(j):
                    low |= (block(v,j).bit_count()%2)<<(41+j)
            return low
        free=[v for j,v in enumerate(H) if pair(j//41)]
        assert all(det(v)==signature(v)==0 for v in free)
        assert all(det(v)==multiply(det(H[q//41*41]),1<<(q%41))
                   for q,v in enumerate(H))
        for j in range(8):
            if pair(j):
                continue
            columns=[det(v) for v in H[41*j:41*j+41]]
            assert rank(columns)>=40
            assert rank(columns)==41 or multiply(columns[0],J)==0
        dim=rank(free)
        assert dim==80+(f<3)+(g<3)
        assert rank(map(signature,H))==123-dim
        assert rank(H)==123
    print("All 28 pair images agree with determinant and parity kernels")
    print("All 168 exterior blocks injective on masks of weight below 21")


if __name__=='__main__':
    orientation()
    projections(Path(sys.argv[1]) if len(sys.argv)>1 else Path('../spectrum'))
