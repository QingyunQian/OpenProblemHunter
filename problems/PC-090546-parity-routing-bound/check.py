"""Construct and simulate literal meetings of a small subcubic forest on a full grid."""
from itertools import permutations,product
from random import Random
from collections import defaultdict
def length(x,y):return sum(abs(a-b)for a,b in zip(x,y))
def box(p):return sum(max(t)-min(t)for t in zip(*p))
def tour(p,stops):
    return min((sum(length(a,b)for a,b in zip([p]+list(z),list(z)+[p])),z)
               for z in permutations(stops))
def path(x,y):
    a,b=x;c,d=y
    while a!=c:
        a+=1 if a<c else -1
        yield (a,b)
    while b!=d:
        b+=1 if b<d else -1
        yield (a,b)
def trial(r):
    b=32
    sites=list(product(range(3*b),repeat=2))
    def hub(x):return tuple(i//b*b for i in x)
    def slot(x,j):
        a,c=hub(x)
        assert j<b
        return a+j,c+1
    def filler(x):return x[0]%b==0 or x[1]%b<=1
    home=r.sample([z for z in sites if not filler(z)],9)
    # Random tree, cap degree at three.
    edge=[]
    inc=defaultdict(list)
    for v in range(1,len(home)):
        u=r.choice([j for j in range(v) if len(inc[j])<3])
        inc[u].append(v);inc[v].append(v);edge.append((u,v))
    def contact(i,j):
        return tuple(r.randint(min(x,y),max(x,y)) for x,y in zip(home[i],home[j]))
    pt=[contact(i,j) for i,j in edge]
    # The global cut cover identity for these assigned positions.
    B=sum(box([x]+[pt[k]for k,e in enumerate(edge)if i in e])for i,x in enumerate(home))
    cost=0
    for axis in range(2):
        for c in range(3*b-1):
            crossed=set()
            for k,(u,v)in enumerate(edge):
                if (home[u][axis]<=c)!=(home[v][axis]<=c):
                    crossed.add(u if (pt[k][axis]<=c)!=(home[u][axis]<=c) else v)
            cost+=len(crossed)
    assert cost==B
    tok={z:z for z in sites}
    swaps=0
    def swap(x,y):
        nonlocal swaps
        assert length(x,y)==1
        tok[x],tok[y]=tok[y],tok[x]
        swaps+=1
    def transpose(x,y):
        p=[x]+list(path(x,y))
        for i in range(len(p)-1):swap(p[i],p[i+1])
        for i in reversed(range(len(p)-2)):swap(p[i],p[i+1])
    def move(x,y):
        a=(x[0],x[1]-1);c=(y[0],y[1]-1)
        p=[x,a]+list(path(a,hub(a)))+list(path(hub(a),hub(c)))+list(path(hub(c),c))+[y]
        for l,t in zip(p,p[1:]):
            assert filler(tok[t])
            swap(l,t)
    pos=[slot(x,1+i)for i,x in enumerate(home)]
    base=pos[:]
    for x,y in zip(home,base):transpose(x,y)
    order=[]
    for i,x in enumerate(home):
        js=[k for k,e in enumerate(edge)if i in e]
        stops=[pt[k]for k in js]
        n,z=tour(x,stops)
        assert n==2*box([x]+stops)
        order.append(list(min(permutations(js),key=lambda v:sum(length(a,c)for a,c in zip(
            [x]+[pt[k]for k in v],[pt[k]for k in v]+[x])))))
    marked=set()
    while len(marked)<len(edge):
        k=next(k for k,(u,v) in enumerate(edge)if order[u] and order[v] and order[u][0]==order[v][0]==k)
        for l,i in enumerate(edge[k]):
            order[i].pop(0)
            y=slot(pt[k],10+2*k+l)
            move(pos[i],y);pos[i]=y
            assert tok[y]==home[i]
        i,j=edge[k]
        assert length(pos[i],pos[j])==1
        # Two-CNOT expose and restore, hence no change of permutation.
        marked.add(k)
    for x,y in zip(pos,base):move(x,y)
    for x,y in zip(home,base):transpose(x,y)
    assert all(tok[x]==x for x in sites if not filler(x))
    assert swaps<=2*B+100*b*len(home)
    return swaps,len(edge)
if __name__=='__main__':
    # All four-point tours with repetitions on a 3 by 3 grid.
    grid=list(product(range(3),repeat=2))
    for p in product(grid,repeat=4):assert tour(p[0],p[1:])[0]==2*box(p)
    r=Random(546)
    counts=list(zip(*(trial(r) for _ in range(120))))
    print('6561 ordered quadruples, 120 tree trials, total swaps and marked edges:',*[sum(c) for c in counts])
