def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product
def entropy(L,labels):
    n=6*L+5
    V=list(product(range(n),repeat=3))
    def selected(x,y,z):
        if x>=3*L or y>=3*L or z>=L:return False
        return ('B' if y//L!=1 else 'AXC'[x//L]) in labels
    f=[dict(zip(V,V)) for _ in range(2)]
    count=[n**3,n**3]
    def root(F,u):
        while F[u]!=u:
            F[u]=F[F[u]]
            u=F[u]
        return u
    for v in V:
        i=int(selected(*v));F=f[i]
        for j in range(3):
            u=list(v);u[j]=(u[j]+1)%n
            x,y=root(F,v),root(F,tuple(u))
            if x!=y:F[x]=y;count[i]-=1
    return n**3+1-sum(count)
for L in [2,3,4]:
    a,b,c,d=[entropy(L,x) for x in ['AB','BC','ABC','B']]
    check(a+b-c-d==1)
    print(L,a,b,c,d,a+b-c-d)
