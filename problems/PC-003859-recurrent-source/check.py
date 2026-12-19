from collections import deque
for L in (2,3):
    edges=[]
    for y in range(L):
        for x in range(L):
            i=x+L*y
            for j,p in (((x+1)%L+L*y,int(x==L-1)),(x+L*((y+1)%L),2*int(y==L-1))):
                edges.append(((1<<i)|(1<<j),p))
    seen={(0,0)}
    q=deque(seen)
    while q:
        s,z=q.popleft()
        for k,(mask,p) in enumerate(edges):
            if k and (s&mask).bit_count()!=1:continue
            v=(s^mask,z^p)
            if v not in seen:seen.add(v);q.append(v)
    if len(seen)!=4*(2**(L*L-1)):raise ArithmeticError
    print(L,len(seen))

# Inspect the actual passage graph, periodic boundary included.
from fractions import Fraction as F
for L in range(12,45):
    R=L//4
    D={(x,y) for x in range(1,L) for y in range(1,L)}
    H={(0,0),(1,0)}
    nbr={(x,y):set() for x in range(L) for y in range(L)}
    def edge(a,b):
        nbr[a].add(b)
        nbr[b].add(a)
    for x,y in D:
        for v in ((x+1,y),(x,y+1)):
            if v in D:edge((x,y),v)
    if sum(map(len,nbr.values()))!=4*(L-1)*(L-2):raise ArithmeticError
    for j in range(L):
        edge((j,0),((j+1)%L,0))
        edge((0,j),(0,(j+1)%L))
    edge((1,0),(1,1))
    cut={(0,R),(0,L-R),(1+R,0),(L-R,0)}
    rays=[(a,b) for a in H for b in nbr[a]-D-H]
    if len(rays)!=4:raise ArithmeticError
    for a,b in rays:
        path=[a,b]
        while b not in cut:
            c,=nbr[b]-{a}
            path.append(c)
            a,b=b,c
        if len(path)!=R+1:raise ArithmeticError
        u={v:F(j,R) for j,v in enumerate(path)}
        for v in path[1:-1]:
            if 2*u[v]!=sum(u[x] for x in nbr[v]):raise ArithmeticError
    # Lift the safe component to Z^2. A winding cycle would conflict.
    lift={(1,1):(1,1)}
    todo=[(1,1)]
    for v in todo:
        for z in nbr[v]-cut:
            delta=tuple((a-b+1)%L-1 for a,b in zip(z,v))
            guess=tuple(x+d for x,d in zip(lift[v],delta))
            if z in lift and lift[z]!=guess:raise ArithmeticError
            if z not in lift:todo.append(z);lift[z]=guess
    if not D.union(H)<=lift.keys():raise ArithmeticError
print('33 passage graphs, harmonic probabilities and safe lifts passed')
