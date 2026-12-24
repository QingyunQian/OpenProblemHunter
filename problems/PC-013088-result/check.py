# SPDX-License-Identifier: Apache-2.0
from itertools import product,combinations
def test(n):
    k=(n+1)//2
    path=[(0,1)]+[(j,0) for j in range(1,k)]+[(j,1) for j in range(k-1,0,-1)]
    events=[[(0,0)]*n]+[path[i:]+path[:i] for i in range(n)]
    assert all(sum(u==v and a!=b for (u,a),(v,b) in zip(x,y))==1
               for x,y in combinations(events,2))
    full=(1<<(n*k))-1
    def event(e):
        return (sum(1<<(i*k+j) for i,(j,b) in enumerate(e)),
                sum(b<<(i*k+j) for i,(j,b) in enumerate(e)))
    pairs=list(map(event,events))
    bad={x for x in range(full+1) if not any(x&m==v for m,v in pairs)}
    rows=[]
    parent={x:x for x in bad}
    def root(x):
        while x!=parent[x]:
            parent[x]=parent[parent[x]]
            x=parent[x]
        return x
    for i in range(n):
        for j,l in combinations(range(k),2):
            a,b=1<<(i*k+j),1<<(i*k+l)
            for x in range(full+1):
                if x&(a|b):continue
                q=[v for v in (x,x+a+b,x+a,x+b) if v in bad]
                assert len(q) in (0,2,4)
                if len(q)==2: parent[root(q[0])]=root(q[1])
                if len(q)==4:rows.append(q)
    nodes=set(root(x) for x in bad)
    print(n,"parties, holes",len(bad),"components",len(nodes))
    if n==3:assert len(nodes)==1
    if n==5:
        # Impose invariance under cyclic rotations (rows arranged cyclically).
        def canon(x):
            return min(root(((x>>r)|(x<<(n*k-r)))&full) for r in range(0,n*k,k))
        num={w:i for i,w in enumerate(sorted(set(map(canon,bad))))}
        index={x:num[canon(x)] for x in bad}
        piv={}
        for row in rows:
            v={}
            for x,b in zip(row,(1,1,-1,-1)):
                i=index[x]
                v[i]=v.get(i,0)+b
            v={i:b for i,b in v.items() if b}
            while v:
                i=max(v)
                if i not in piv:
                    from fractions import Fraction as F
                    piv[i]={j:F(t,v[i]) for j,t in v.items()}
                    break
                b=v[i]
                for j,t in piv[i].items():
                    v[j]=v.get(j,0)-b*t
                    if not v[j]:del v[j]
        free=sorted(set(num.values())-set(piv))
        print("cyclic free colors",len(free))
        assert len(free)>1
        w=[int(j==free[-1]) for j in range(len(num))]
        for i in sorted(piv):
            w[i]=-sum(t*w[j] for j,t in piv[i].items() if i!=j)
        col={x:w[index[x]] for x in bad}
        assert len(set(col.values()))>=2
        for i in range(n):
            for j,l in combinations(range(k),2):
                a,b=1<<(i*k+j),1<<(i*k+l)
                for x in range(full+1):
                    if x&(a|b):continue
                    assert col.get(x,0)+col.get(x+a+b,0)==col.get(x+a,0)+col.get(x+b,0)
        print("verified colors",sorted(set(col.values()))[:12])
test(3)
test(5)
# Check layer reduction for an outer binary site and two inner sites.
# Inner patterns here are test orthogonal lists, not assumed unextendible.
from fractions import Fraction as Q
def codim(covered):
    basis={}
    for row in covered:
        v=list(map(Q,row))
        for i in sorted(basis):
            v=[a-v[i]*b for a,b in zip(v,basis[i])]
        if any(v):
            j=next(k for k,a in enumerate(v) if a)
            basis[j]=[a/v[j] for a in v]
    return len(covered[0])-len(basis)
def vec(a,b):
    return [1,a,b,a*b]
full=[vec(a,b) for a,b in product([0,1],repeat=2)]
for m in (1,2,3):
    for t in (1,2,3,4):
        rows=[v+[x*c for c in v] for x,g in enumerate((full[:m],full[:t])) for v in g]
        assert codim(rows)==codim(full[:m])+codim(full[:t])
print("layer codimensions checked for 12 pairs of orthogonal test lists")
