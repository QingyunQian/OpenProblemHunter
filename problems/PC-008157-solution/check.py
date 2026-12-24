# SPDX-License-Identifier: Apache-2.0
from itertools import permutations
D=10**10
p=115*D//1000
dirs=((1,0),(0,1),(-1,0),(0,-1))
def rotate(order,d):
    return tuple((x+d)%4 for x in order)
def message(remaining,leaf,root,rel,u=(0,0),d=None,past=frozenset()):
    if remaining==0:return leaf
    # Only earlier available siblings are added when a step is taken.
    order=root if d is None or rel is None else rotate(rel,d)
    seen=set(past)
    seen.add(u)
    val=p
    for j in order:
        a,b=dirs[j]
        v=(u[0]+a,u[1]+b)
        if v in seen:continue
        y=message(remaining-1,leaf,root,rel,v,j,seen)
        if y>=D:return D
        val=val*D//(D-y)
        if val>=D:return D
        seen.add(v)
    return val
def ray(length,rel):
    past=set()
    for i in range(1,length+1):
        past.add((-i,0))
        if rel is not None:
            for j in rel:
                if j==0:break
                a,b=dirs[j]
                past.add((-i+a,b))
    return past
orders=[(root,rel) for root in permutations(range(4)) if root[0]==0
        for rel in [None,*permutations([0,1,3])]]
# Integer lower bounds for the restarted tree
assert len(orders)==42
for depth in range(1,9):
    times=[]
    for pr in orders:
        t=p
        for i in range(1,6):
            t=message(depth,t,*pr)
            if t==D:break
        assert t==D
        times.append(i)
    print("depth",depth,"max iterations to obstruction",max(times))
floor9=min(message(9,p,*pr) for pr in orders)
assert floor9==3476756033
print("depth-nine uniform root lower bound", floor9, "/", D)
for root,rel in orders:
    assert message(7,floor9,root,rel,d=0,past=ray(8,rel))==D
print("all 42 order cases obstructed by the last seven levels")

# Independent upper bounds on lattice messages by rounding up
def children(state, R, order):
    # translated to current site
    vis = set(state)
    vis.add((0,0))
    for x,y in order:
        if (x,y) in vis:continue
        yield tuple(sorted((a-x,b-y) for a,b in vis if abs(a-x)+abs(b-y)<=R))
        vis.add((x,y))
def states(R,order):
    s={():0}
    todo=[()]
    edges=[]
    for a in todo:
        out=[]
        for b in children(a,R,order):
            if b not in s:
                s[b]=len(todo);todo.append(b)
            out.append(s[b])
        edges.append(out)
    return edges
E=((1,0),(0,1),(-1,0),(0,-1))
P=10**12
edges=states(2,E)
assert len(edges)==23
def step(x):
    z=[]
    for row in edges:
        t=117*P//1000
        for i in row:
            t=(t*P+P-x[i]-1)//(P-x[i])
        assert t<P
        z.append(t)
    return z
x=[0]*len(edges)
for _ in range(400):
    x=step(x)
assert x==step(x)
print("lattice majorants at 117/1000 with denominator",P)
print(x)
