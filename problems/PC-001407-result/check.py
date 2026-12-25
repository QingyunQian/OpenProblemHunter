def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product
from collections import defaultdict
def boundary_graph(b,c,l):
    k=(b-c)//2
    S={(0,0)}
    for i in range(l):
        S={(b*x+a,b*y+d) for x,y in S for a,d in product(range(b),repeat=2)
            if not (k<=a<k+c and k<=d<k+c)}
    edge=set()
    F={}
    for x,y in S:
        p=[(x,y),(x+1,y),(x+1,y+1),(x,y+1)]
        F[x,y]=[tuple(sorted((a,d))) for a,d in zip(p,p[1:]+p[:1])]
        edge.update(F[x,y])
    V={x for e in edge for x in e}
    return [sorted(V),sorted(edge),sorted(S)], [{v:[] for v in V},{e:list(e) for e in edge},F]
def dual(B):
    d=[{v:[] for v in m} for m in B]
    for j in (1,2):
        for y,L in B[j].items():
            for x in L:d[j-1][x].append(y)
    return d
def dims(b,c,l):
    cells,B=boundary_graph(b,c,l)
    D=dual(B)
    def basis(t):
        for i in range(3):
            j=i+2-t
            if 0<=j<=2:
                for x,y in product(cells[i],cells[j]):yield (i,x,j,y)
    def bd(a):
        i,x,j,y=a
        return [(i-1,k,j,y) for k in B[i][x]]+[(i,x,j+1,k)for k in D[j][y]]
    C=list(basis(2))
    X=defaultdict(set)
    for q in C:
        for t in bd(q):X[t].add(q)
    Z={z:set(bd(z)) for z in basis(3)}
    for z in Z.values():
        s=set()
        for q in z:s.symmetric_difference_update(bd(q))
        check(not s)
    V=cells[0]
    def lx(w):return {(0,v,0,w) for v in V}
    def lz(v):return {(0,v,0,w) for w in V}
    for v in V:
        s=set()
        for t in lz(v):s.symmetric_difference_update(bd(t))
        check(not s)
    for t in Z.values():
        s=set()
        for i,x,j,y in t:
            if i==0:s.symmetric_difference_update([y])
        check(not s)
    for e in cells[1]:
        u,v=e
        check(len(lz(u)^lz(v))==2*len(V))
        z=set()
        x=set()
        for w in V:
            z.symmetric_difference_update(Z[1,e,0,w])
            x.symmetric_difference_update(X[0,w,1,e])
        check(z==lz(u)^lz(v) and x==lx(u)^lx(v))
    check(len(lx(V[0])&lz(V[-1]))==1)
    print('carpet',b,c,l,'qubits',len(C),'X,Z checks',len(X),len(Z),'slice weight',len(V))
    if l>1 or b>4:return
    # All single errors on the Z side, with an arbitrary pivot recovery inside a box.
    def pos(key):
        def center(i,x):
            if i==0:return tuple(2*a for a in x)
            if i==2:return tuple(2*a+1 for a in x)
            return tuple(a+b for a,b in zip(*x))
        i,x,j,y=key
        return center(i,x)+center(j,y)
    sites={k:pos(k) for k in C+list(X)}
    buckets=defaultdict(list)
    for q in C:buckets[sites[q]].append(q)
    piv={}
    for q in C:
        rhs=set(bd(q))
        anchor=sites[min(rhs)]
        if anchor not in piv:
            table={}
            for off in product(range(-1,2),repeat=4):
                for t in buckets[tuple(a+b for a,b in zip(anchor,off))]:
                    s=set(bd(t))
                    L={t}
                    while s and min(s) in table:
                        u,v=table[min(s)]
                        s^=u
                        L^=v
                    if s:table[min(s)]=(s,L)
            piv[anchor]=table
        err={q}
        while rhs:
            u,v=piv[anchor][min(rhs)]
            rhs^=u
            err^=v
        check(len(err&lx(V[0]))%2==0)
    print('single Z errors recovered',len(C))
dims(3,1,1)
dims(3,1,2)
dims(16,14,1)
