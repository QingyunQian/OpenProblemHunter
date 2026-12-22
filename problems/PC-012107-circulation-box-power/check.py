"""Enumerate all undirected simple cycles in a pentagonal prism, one loop per face."""
from collections import Counter
E = set()
def edge(i, j):
    return (min(i,j),max(i,j))
for i in range(5):
    j = (i+1)%5
    E.update([edge(i,j),edge(5+i,5+j),edge(i,i+5)])
cycles=set()
def extend(path):
    a,b=path[0],path[-1]
    for v in range(a,10):
        if edge(b,v) not in E:
            continue
        if v==a and len(path)>=3:
            cycles.add(frozenset(edge(x,y) for x,y in zip(path,path[1:]+[a])))
        if v not in path:
            extend(path+[v])
for a in range(10):
    extend([a])
squares=[c for c in cycles if len(c)==4]
assert min(map(len,cycles))==4
assert set.union(*(set(c) for c in squares))==E
# Dual velocities: exterior zero, side i from the outer edge, center
# from the side plus or minus the flow across their common edge.
# Mod-two winding detects a nonzero central shift on a simple cycle.
tested=Counter()
for c in cycles:
    winding=[(int(edge(5+i,5+(i+1)%5) in c)+int(edge(i,(i+1)%5) in c))%2 for i in range(5)]
    assert len(set(winding))==1
    assert 2*len(c)-2*winding[0]>=8
    tested[(len(c),winding[0])]+=1
print(len(cycles),'cycles',len(E),'contractible edges covered by squares')
for key in sorted(tested):
    print(key,tested[key])
