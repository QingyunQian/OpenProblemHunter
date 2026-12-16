"""Optional pinned-source check for PC-90107. This script does not run Julia.
Checks numeric inputs, then independently builds and verifies the witness using
right actions and row masks. Extracted data are read only, never executed.
"""
import ast, re, sys, hashlib
from pathlib import Path
if not __debug__:
    raise RuntimeError("Enable assertions")

HASHES = ["987fa879352a5872e96259d1a083a53cbcdc5d7bcba1ed7fd82a131edc1483be",
          "e42e10f6f3014cf020e95b53396a383199266ba568ba253ab40e77bf92cc744b"]
def read(path, index):
    b=Path(path).read_bytes()
    assert hashlib.sha256(b).hexdigest()==HASHES[index]
    return b.decode()

def span_bas(rows):
    out={}
    for r in rows:
        while r:
            b=r&-r
            if b not in out:
                out[b]=r
                break
            r^=out[b]
    return out
def vec(chars):return sum(int(x)<<i for i,x in enumerate(chars))
def tr(src):
    return [vec(t) for t in src]

def main(table,constructor):
    a=read(table,0)
    c=read(constructor,1)
    for literal in ['idx[a*g]', 'idx[g*b_inv]', 'H_B[:,p2]', 'G_B[:,p2]', 'I_G)*LA*RB']:
        assert literal in c
    case=a.split('cases = [',1)[1].split('name = ')[8].split('dz = ',1)[0]
    assert all(x in case for x in ('group = (20, 1)','ca = :c844','cb = :c734','p1 = 1:8','n = 1120,','k = 4,'))
    def parse(name):
        return ast.literal_eval(re.search(r'\b'+name+r'\s*=\s*(\[.*?\])',case,re.S).group(1))
    def bits(key):
        return tr([row.split() for row in a.split(key+' = [',1)[1].split(']',1)[0].strip().split(';')])
    # Rebuild permutations from the original disjoint cycles acting on the right.
    def perm(tup):
        f=list(range(9))
        for cycle in tup:
            for x,y in zip(cycle,cycle[1:]+cycle[:1]):
                f[x-1]=y-1
        return tuple(f)
    def times(*args):
        return tuple(apply(x,args) for x in range(9))
    def apply(x,args):
        for f in args:x=f[x]
        return x
    A=list(map(perm,parse("A")));B=list(map(perm,parse("B")))
    P=[x-1 for x in parse('p2')]
    assert P==[0,1,2,5,3,6,4]
    unit=tuple(range(9));S={unit};Q=[unit]
    for g in Q:
        for t in A+B:
            x=times(g,t)
            if x not in S:S.add(x);Q.append(x)
    assert len(S)==20
    G=sorted(S)
    HA,GA,GB=map(bits,('H844','G844','G734'))
    # Use every nonzero dual vector, including redundant rows.
    HB=[x for x in range(1,128) if not any((x&r).bit_count()%2 for r in GB)]
    assert len(HB)==15
    def construct(Z):
        for half in (0,1):
            for g in G:
                for aa in (GA if Z else HA):
                    for bb in (HB if Z else GB):
                        y=0
                        for i in range(8):
                            for j in range(7):
                                if not ((aa>>i)&(bb>>(P[j] if half!=Z else j))&1):continue
                                h=times(A[i],g) if half else g
                                if half!=Z:
                                    h=next(v for v in G if times(v,B[j])==h)
                                y |= 1 << (140*i+20*j+G.index(h))
                        yield y
    hx,hz=map(lambda z:list(construct(z)),(False,True))
    supp=[int(s) for s in Path(__file__).with_name('witness.txt').read_text().splitlines()[1].split()[2:]]
    assert len(set(supp))==len(supp) and all(0<=q<1120 for q in supp)
    v=sum(1<<q for q in supp)
    assert not any((u&v).bit_count()%2 for u in hx)
    ranks=tuple(len(span_bas(m))for m in (hx,hz,hz+[v]))
    assert ranks==(480,636,637) and v.bit_count()==31
    # Compare the entire spaces with the actual input consumed by C++.
    data=Path(__file__).with_name("gen8.txt").read_text().splitlines()
    assert len(data)==2242
    for b,start,ref,rk in [(16,0,hz,636),(12,1121,hx,480)]:
        assert list(map(int,data[start].split()))==[20,b,56,4]
        tagged_rows=[0]*(40*b)
        for q,line in enumerate(data[start+1:start+1121]):
            u,w,a,c,_=map(int,line.split())
            assert 0<=u<20 and 0<=w<20 and 0<a<1<<b and 0<c<1<<b
            x=(a<<(b*u))|(c<<(b*(w+20)))
            while x:
                l=x&-x
                tagged_rows[l.bit_length()-1]|=1<<q
                x^=l
        assert len(span_bas(tagged_rows))==len(span_bas(ref+tagged_rows))==rk
    print("Both reconstructed check row spaces equal the search input spaces.")
    print("Verified both pinned file hashes and construction inputs.")
    print("Group size",len(G),"rank X / Z / Z plus witness",*ranks)
    print("Z support weight",v.bit_count(),"X-check syndrome zero")
if __name__=='__main__':main(*sys.argv[1:])
