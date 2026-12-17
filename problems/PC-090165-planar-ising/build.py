"""Reconstruct the periodic graph exactly. Run from the material directory."""
import json
from fractions import Fraction as Q
from pathlib import Path

vertices, edges = [], []


def point(x, y):
    i, j = int(x // 1), int(y // 1)
    vertices.append([str(x-i), str(y-j)])
    return (len(vertices)-1, i, j, x, y)


def bond(a, b):
    edges.append(dict(u=a[0], v=b[0], shift=[b[1]-a[1], b[2]-a[2]]))


def blend(a, b, c, k=1):
    return point(*((k*(a[i]+b[i])+c[i])/(2*k+1) for i in (3, 4)))


def star(a, b, c):
    t = blend(a,b,c)
    for v in (a,b,c):
        bond(t,v)
    return t


def cycle(t):
    a,b,c=t
    return [(a,b,c),(b,c,a),(c,a,b)]


def ring(t):
    new = []
    for a,b,c in cycle(t):
        u=blend(a,b,c,4)
        new.append(u)
        bond(u,a)
        bond(u,b)
    for a,b,c in cycle(new):
        bond(a,b)
    return new


def patch18(t):
    u=ring(t)
    v=ring(u)
    for (a,b,c),w in zip(cycle(u),v):
        p=star(a,b,w)
        r=star(w,a,p)
        star(p,w,r)
    ring(v)


def patch58(t):
    u=ring(t)
    w=star(*u)
    for a,b,c in cycle(u):
        patch18((a,b,w))


def lattice(i,j):
    x,y=Q(2*i+j,3),Q(j-i,3)
    return ((i+2*j)%3,int(x//1),int(y//1),x,y)


for i in range(3):
    point(*lattice(i,0)[3:])
for i in range(3):
    t=lattice(i,0),lattice(i+1,0),lattice(i,1)
    for a,b,c in cycle(t):
        bond(a,b)
    if i==0:
        patch58(t)
    elif i==1:
        star(*t)

out = Path("submission/network.json")
out.parent.mkdir(exist_ok=True)
out.write_text(json.dumps(dict(schema=1,q_budget=9,vertices=vertices,edges=edges,precision_bits=80),
                          separators=(",",":"))+"\n")
print("vertices",len(vertices),"edges",len(edges))
