"""Root cones and independent cycle counts in bipartite cubic graphs."""
from itertools import product,combinations,permutations
from collections import Counter
from functools import lru_cache
from gen5 import autos
def order(a):return tuple(sorted(tuple(sorted(e)) for e in a))
def standard(a):
    b=order(a)
    return b
def skeletons():
    # cross edges run between the left and right branch pair
    inter=[(i,j)for i in range(2)for j in range(2,4)]
    out=[]
    for cnt in range(5):
        for cr in combinations(inter,cnt):
            for p in autos():
                h=[p[2*i]//2 for i in range(4)]
                if order([(h[i],h[j])for i,j in cr])<cr:break
            else:
                out.append(cr)
    return out
def arrangements(cr):
    caps=[2-sum(i in s for s in cr)for i in range(4)]
    for l,r in product(range(min(caps[:2])+1),range(min(caps[2:])+1)):
        used=[l,l,r,r]
        single=[(i,) for i in range(4) for _ in range(caps[i]-used[i])]
        yield single+[(0,1)]*l+[(2,3)]*r
def connections(v):
    return [(w,*q)for w,lenq in ((1,2),(2,2),(2,3)) for q in combinations(range(len(v)),lenq)
            if len({v[i][0]//2 for i in q})==(2 if w==1 else 1)]
def automorphisms(cr,v,g):
    maps=set()
    for p in autos():
        h=[p[2*i]//2 for i in range(4)]
        if order([(h[i],h[j])for i,j in cr])!=cr:continue
        vt=[tuple(sorted(h[i] for i in e))for e in v]
        if sorted(vt)!=sorted(v):continue
        for a in product(*([i for i,e in enumerate(v)if e==x]for x in vt)):
            if len(set(a))!=len(v):continue
            maps.add(tuple(g.index((s[0],*sorted(a[i]for i in s[1:]))) for s in g))
    return sorted(maps)
def cones(v,g,ps):
    # repeated common neighbors allowed, direct edges simple
    def rec(s,caps,opts):
        yield s
        for n,x in enumerate(opts):
            ss=s+(x,)
            if any(tuple(sorted(p[t]for t in ss))<ss for p in ps[1:]):continue
            c=caps.copy()
            for i in g[x][1:]:c[i]-=1
            yield from rec(ss,c,[m for m in opts[n+(g[x][0]==1):] if all(c[i] for i in g[m][1:])])
    yield from rec((),[3-len(a)for a in v],list(range(len(g))))
def build(cr,v,g,s):
    adj=[set()for _ in range(30)]
    def link(i,j):
        assert i!=j and i not in adj[j]
        adj[i].add(j);adj[j].add(i)
    link(0,1)
    for i in range(4):link(i//2,i+2)
    for i,j in cr:link(i+2,j+2)
    for t,vs in enumerate(v):
        for i in vs:link(i+2,6+t)
    z=6+len(v)
    for i in s:
        w,*u=g[i]
        if w==1:link(u[0]+6,u[1]+6)
        else:
            for j in u:link(z,j+6)
            z+=1
    for i in range(6+len(v)):
        while len(adj[i])<3:link(i,z);z+=1
        assert len(adj[i])==3
    return adj[:z]
def counts(cr,v,g,s):
    adj=build(cr,v,g,s)
    # a4 on edge, b4 touching one endpoint, c4 on branch reached via external edge, a6,b6 analogous
    def cycles(first,second,ran,forbid=-1):
        def extend(y,k,seen):
            if k==0:return int(first in adj[y])
            return sum(extend(t,k-1,seen|{t})for t in adj[y] if t not in seen and t!=forbid)
        return extend(second,ran-2,{first,second})
    out=[]
    for n in [4,6]:
        a=cycles(0,1,n)
        b=sum(cycles(i,2+2*i,n,1-i) for i in (0,1))
        out.extend([a,b])
    touch=sum(cycles(i,min(adj[i]-{(i-2)//2}),4,(i-2)//2) for i in range(2,6))
    return (*out,touch)
if __name__=='__main__':
    for cr in skeletons():
        for v in arrangements(cr):
            g=connections(v)
            ps=automorphisms(cr,v,g)
            print(cr,''.join(str(len(x)) for x in v),len(ps),sum(1 for _ in cones(v,g,ps)),flush=True)
