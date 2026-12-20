"""Exhaust 6+-girth local structures with root edge. Only canonical representatives."""
from itertools import combinations
from collections import Counter
def autos():
    for k in range(128):
        yield tuple(i ^ (k>>(i//2)&1) ^ ((k>>(4+i//4)&1)<<1) ^ ((k>>6)<<2) for i in range(8))
def size(g):
    return len(g)
def as_pairs(g):
    return list(combinations(g,2))
# Each group is represented by a type followed by the incident leaf vertices, 0 direct 1 shared.
GROUPS=[(0,i,j) for i in range(4) for j in range(4,8)]
GROUPS += [(1,*a) for d in (2,3) for a in combinations(range(8),d) if len(set(i//2 for i in a))==d]
NG=len(GROUPS)
pp=[as_pairs(g[1:]) for g in GROUPS]
aa=[tuple(GROUPS.index((g[0],*sorted(p[i] for i in g[1:]))) for g in GROUPS) for p in autos()]
def canonical(s):
    for p in aa[1:]:
        if min(p[v] for v in s)>s[0]:continue
        if tuple(sorted(p[v] for v in s))<s:return False
    return True
D0=[[0 if a==b else 2 if a//2==b//2 else 4 if a//4==b//4 else 5 for a in range(8)] for b in range(8)]
def enumerate_all():
    def visit(s,caps,d,options):
        yield s
        for ind,x in enumerate(options):
            g=GROUPS[x]; w=g[0]+1
            if any(d[i][j]+w<6 for i,j in pp[x]):continue
            ss=s+(x,)
            if not canonical(ss):continue
            new=caps.copy()
            for i in g[1:]:new[i]-=1
            rest=[y for y in options[ind+1:] if all(new[i] for i in GROUPS[y][1:])]
            a=[min(row[i] for i in g[1:]) for row in d]
            dd=[[min(x,a[i]+a[j]+w) for j,x in enumerate(row)] for i,row in enumerate(d)]
            yield from visit(ss,new,dd,rest)
    yield from visit((),[2]*8,D0,list(range(NG)))
if __name__=="__main__":
    count=Counter()
    orbit=0
    with open("cones","w") as f:
        for s in enumerate_all():
            count[len(s)]+=1
            orbit+=len(set(tuple(sorted(p[i] for i in s)) for p in aa))
            print(*s,file=f)
    print("orbits",sum(count.values()),"labelled",orbit,"hist",count)
