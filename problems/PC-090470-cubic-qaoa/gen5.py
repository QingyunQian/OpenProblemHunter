from enumerate_cones import autos,D0
from itertools import combinations
from collections import Counter
def roots(k):
    edges= [(i,j) for i in range(4) for j in range(4,8)]
    for a in combinations(edges,k):
        if len({i for e in a for i in e})!=2*k:continue
        def image(p):
            return tuple(sorted(tuple(sorted((p[i],p[j]))) for i,j in a))
        v=[p for p in autos() if image(p)==a]
        if all(image(p)>=a for p in autos()):yield a,v
def graph(a,group):
    verts=[(i,) for i in range(8)if all(i not in e for e in a)]+list(a)
    n=len(verts)
    parents=[set(j//2 for j in s) for s in verts]
    groups=[(w,)+e for w,h in [(1,2),(2,2),(2,3)]for e in combinations(range(n),h)
            if all(parents[i].isdisjoint(parents[j])for i,j in combinations(e,2))]
    maps=[]
    for p in group:
        ep=[verts.index(tuple(sorted(p[i] for i in s)))for s in verts]
        maps.append(tuple(groups.index((w,*sorted(ep[i] for i in v)))for w,*v in groups))
    return verts,groups,maps
def go(v,g,maps):
    n=len(v)
    ds=[[0 if i==j else min(D0[x][y] for x in u for y in w) for j,w in enumerate(v)]for i,u in enumerate(v)]
    pairs=[list(combinations(s[1:],2))for s in g]
    def visit(s,caps,d,options):
        yield s
        for ind,x in enumerate(options):
            w=g[x][0]
            if any(d[i][j]+w<5 for i,j in pairs[x]):continue
            ss=s+(x,)
            if any(tuple(sorted(p[t] for t in ss))<ss for p in maps[1:]):continue
            new=caps.copy()
            for i in g[x][1:]:new[i]-=1
            rest=[y for y in options[ind+1:] if all(new[i] for i in g[y][1:])]
            a=[min(row[i] for i in g[x][1:]) for row in d]
            dd=[[min(x,a[i]+a[j]+w) for j,x in enumerate(row)] for i,row in enumerate(d)]
            yield from visit(ss,new,dd,rest)
    yield from visit((),[3-len(s)for s in v],ds,list(range(len(g))))
if __name__=='__main__':
    for k in reversed(range(5)):
        for a,maps in roots(k):
            v,g,p=graph(a,maps)
            ct=Counter()
            with open("g5-"+''.join(str(i)for e in a for i in e),"w") as f:
                for s in go(v,g,p):
                    ct[len(s)]+=1
                    print(*s,file=f)
            print(a,len(p),sum(ct.values()),ct,flush=True)
