# Direct uncompressed symplectic test, including double hull sites.
from itertools import product
for q,A,k in ((2,0,2),(2,1,2),(3,0,2),(3,1,2)):
    C=A+k
    T=[(1,)*C,(1,)+(0,)*(C-1)]
    order=[0,1,0]
    def vec(n):
        return product(range(q),repeat=n)
    def dot(x,y):
        return sum(a*b for a,b in zip(x,y))%q
    def ext(y):
        return y[::2],tuple((-z if i<A else z)%q for i,z in enumerate(y[1::2]))
    def pairs(y,r):
        d,e=ext(y)
        return (list(zip(y[:2*A:2],y[1:2*A:2]))+
                [(r[i],-dot(T[g],e)%q) for i,g in enumerate(order)]+
                [((d[j]+sum(T[g][j]*r[i] for i,g in enumerate(order)))%q,e[j]) for j in range(C)])
    def bracket(f,g):
        return sum(x*b-z*a for (x,z),(a,b) in zip(f,g))%q
    rows=[]
    for i in range(2*C+len(order)):
        v=[int(i==j) for j in range(2*C+len(order))]
        rows.append(pairs(v[:2*C],v[2*C:]))
    for i,x in enumerate(rows):
        for j,y in enumerate(rows):
            a=0
            if 2*A<=i<2*C and i//2==j//2:
                a=j-i
            assert bracket(x,y)==a%q
    for y in vec(2*C):
        if not any(y[2*A:]):
            continue
        d,e=ext(y)
        raw=max(pairs(y,r).count((0,0)) for r in vec(len(order)))
        def compressed(t):
            return (sum(y[2*i:2*i+2]==(0,0) for i in range(A))
                    +sum(order.count(i)-int(t[i]!=0) for i,l in enumerate(T) if dot(l,e)==0)
                    +sum(e[j]==0 and (d[j]+sum(l[j]*b for l,b in zip(T,t)))%q==0
                         for j in range(C)))
        assert raw==max(map(compressed,vec(len(T))))
    print('Gram and all logical words passed for q,A,k',q,A,k)
