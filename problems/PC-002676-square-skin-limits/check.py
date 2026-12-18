"""Assemble truncated rectangular blocks and check their exact product and orbits."""
from fractions import Fraction as Q
from collections import defaultdict
g,t=16,Q(1,4)


def test(n):
    A,B,U=({} for _ in range(3))
    def put(mat,i,j,w):
        mat[i,j]=mat.get((i,j),0)+w
    def edge(i,j,w):
        put(U,j,i,w)
        put(U,i,j,t/w)
    for x in range(n):
        for f in range(2):
            i=2*x+f
            put(A,i,i,1)
            put(B,i,i,100)
            put(U,i,i,100)
            for s,wt in [(1,1),(-1,t)]:
                y=x+s*(1-2*f)*3
                if 0<=y<n:
                    put(B,2*y+f,i,wt)
            if 0<=x+(1-2*f)*3<n:
                edge(i,i+(1-2*f)*6,1)
            for k,shift in [(1,2),(2,-2)]:
                if 0<=x+shift<n:
                    put(A,2*(x+shift)+f,i+2*n*k,1)
                w=(g if f else t/g) if k==1 else (1 if not f else t)
                put(B,i+(1-2*f),i,w)
                if 0<=x-shift<n:
                    put(B,2*(x-shift)+1-f+2*n*k,i,-w)
        if x<2:
            edge(2*x+1,2*x,g)
        if x>=n-2:
            edge(2*x,2*x+1,1)
    cols=defaultdict(list)
    for (k,j),w in B.items():
        cols[k].append((j,w))
    R={}
    for (i,k),w in A.items():
        for j,r in cols[k]:
            put(R,i,j,w*r)
    if {key:v for key,v in R.items() if v}!=U:
        raise ArithmeticError("product")
    graph=defaultdict(set)
    for i,j in U:
        if i!=j:
            graph[j].add(i)
    todo=set(range(2*n))
    sizes=[]
    while todo:
        stack=[todo.pop()]
        comp=set(stack)
        while stack:
            i=stack.pop()
            for j in graph[i]&todo:
                todo.remove(j)
                stack.append(j)
                comp.add(j)
        if all(len(graph[j])==2 for j in comp):
            sizes.append(len(comp))
    if len(sizes)!=(2 if n%3==2 else 1):
        raise ArithmeticError("cycle count")
    return sizes


for n in range(9,76):
    sizes=test(n)
    if n in (9,10,11,30,32,72,73,74):
        frac=Q(2*sum(s-2 for s in sizes),8*n)
        print("L",n,"cycle sizes",sizes,"nonreal fraction",frac,"decimal",float(frac))
        if n==30 and (sizes!=[20] or frac!=Q(3,20)):
            raise ArithmeticError("L=30 fraction")
        if n==32 and (sizes!=[22,22] or frac!=Q(5,16)):
            raise ArithmeticError("L=32 fraction")
print("67 exact open block products and graph decompositions passed")
