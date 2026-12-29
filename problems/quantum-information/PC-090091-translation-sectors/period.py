"""Invariant-sector search for PC-90091. Run only on a remote Linux CPU."""
import hashlib
if not __debug__:raise RuntimeError("Assertions required")
N=540
A=(450,13,14)
B=(23,270,510)
def add(u,v):
    return (u//30+v//30)%18*30+(u+v)%30
def neg(u):
    return -(u//30)%18*30+(-u)%30
def orbit(t):
    x=0
    while True:
        yield x
        x=add(x,t)
        if not x:break
def word(points):
    v=0
    for j in points:
        assert not v>>j&1
        v|=1<<j
    return v
def mat(A,B,sign):
    return [tuple(h+add(g,u if sign==1 else neg(u)) for S,h in [(A,0),(B,N)] for u in S) for g in range(N)]
def basis(rows):
    D={}
    for row in rows:
        while row:
            k=row.bit_length()-1
            if k not in D:
                D[k]=row
                break
            row^=D[k]
    return D
def null(rows,n):
    D=basis(rows)
    L=sorted(D)
    for j in range(n):
        if j not in D:
            u=1<<j
            for k in L:
                if (u&D[k]).bit_count()%2:u|=1<<k
            yield u
def dual(rowsX,rowsZ,n):
    b=basis(rowsZ)
    for v in null(rowsX,n):
        w=v
        while w:
            j=w.bit_length()-1
            if j not in b:
                b[j]=w
                yield v
                break
            w^=b[j]
    assert len(b)==n-len(basis(rowsX))
def check_digest(rows,expect):
    d=hashlib.sha256()
    for row in rows:
        d.update((" ".join(str(int(j in row)) for j in range(2*N))+"\n").encode())
    assert d.hexdigest()==expect
X,Z=mat(A,B,1),mat(B,A,-1)
check_digest(X,"07a8c382a2274214d734458812d4820aaa989eee43479bca47d9b22b493e21b2")
check_digest(Z,"d71244b60ae08179b5dfe6ad05baec8bf64aa232aaa87212abee8b3fdc62f88e")
HX,HZ=[list(map(word,M)) for M in [X,Z]]
checks=list(dual(HX,HZ,2*N))
assert len(checks)==4
assert len(basis(HX))==len(basis(HZ))==538
assert all(not (u&v).bit_count()%2 for u in HX for v in HZ)
def setup(t):
    H=list(orbit(t))
    roots=sorted(set(min(add(g,h) for h in H) for g in range(N)))
    m=len(roots)
    ix={add(g,h):i for i,g in enumerate(roots) for h in H}
    assert len(ix)==N and ix[0]==0
    def project(v):
        return sum(((v&word(add(g,h)+s*N for h in H)).bit_count()%2)<<(s*m+i)
                   for s in [0,1] for i,g in enumerate(roots))
    def transfer(v):
        return word(s*N+g for s in [0,1] for g in range(N) if v>>(s*m+ix[g])&1)
    def collapse(R):
        out=[tuple(ix[u%N]+(u//N)*m for u in R[g]) for g in roots]
        for i,L in enumerate(out):
            assert len(set(L))==6
            for h in H:assert tuple(ix[u%N]+(u//N)*m for u in R[add(roots[i],h)])==L
        return out
    x,z=collapse(X),collapse(Z)
    mx,mz=[list(map(word,M)) for M in [x,z]]
    assert all(transfer(v)==word(add(q%N,h)+N*(q//N) for q in X[roots[i]] for h in H)
               for i,v in enumerate(mx))
    assert not any((u&v).bit_count()%2 for u in mx for v in mz)
    D=[project(d) for d in checks]
    rank=len(basis(mz+D))-len(basis(mz))
    C=list(dual(mx,mz,2*m))
    K=list(null(HZ,2*N))
    rank2=len(basis([project(k) for k in K]+mx))-len(basis(mx))
    print("Shift",divmod(t,30),"order",len(H),"m",m,"k",len(C),"transfer",rank,"projection",rank2,flush=True)
    if not rank:
        assert not C
        return
    for M in [x,z]:
        for j in range(6):assert len(set(r[j] for r in M))==m
        for i,a in enumerate(M):assert all(len(set(a)&set(b))<=1 for b in M[:i])
    # Every V-only support lies in a direct sum of these component kernels.
    search=set(range(m))
    mind=m+1
    while search:
        bloc={next(iter(search))}
        while True:
            bigger=bloc|{q-m for r in z if any(q-m in bloc for q in r[3:]) for q in r[3:]}
            if bigger==bloc:break
            bloc=bigger
        search-=bloc
        Bidx=sorted(bloc)
        part=[word(Bidx.index(q-m) for q in r[3:]) for r in z if r[3]-m in bloc]
        ker=list(null(part,len(bloc)))
        allv=[0]
        for v in ker:allv.extend([w^v for w in allv])
        mind=min([mind]+[v.bit_count() for v in allv if v])
        print("V-only",len(bloc),len(ker),mind)
    # Independent BFS for the split order used by the checker.
    rem=set(range(m))
    cur={0}
    order=[]
    while rem:
        layer=sorted(r for r in rem if set(z[r])&cur)
        assert layer
        order=layer+order
        cur.update(q for i in layer for q in z[i])
        rem.difference_update(layer)
    print("input", t,"distance order complete", len(order), flush=True)
    det=[sum(((d>>j)&1)<<i for i,d in enumerate(D)) for j in range(2*m)]
    return m,x,z,order,det,mind,transfer
