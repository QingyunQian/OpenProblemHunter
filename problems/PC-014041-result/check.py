def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import combinations
from math import comb, factorial, prod
for m in range(2,9):
    basis={sum(1<<i for i in z) for z in combinations(range(2*m),m)}
    def walls(k): return (k^(k>>1)) & ((1<<(2*m-1))-1)
    a=(1<<m)-1
    b=a<<m
    check({k for k in basis if walls(k).bit_count()==1}=={a,b})
    dist={a:0}
    paths={a:1}
    queue=[a]
    for k in queue:
        moves=[k^(3<<i) for i in range(2*m-1) if walls(k)&(1<<i)]
        check(len(moves)==walls(k).bit_count())
        for w in moves:
            check(w in basis)
            if w not in dist:
                dist[w]=1+dist[k]
                queue.append(w)
                paths[w]=0
            if dist[w]==dist[k]+1: paths[w]+=paths[k]
    check(len(dist)==comb(2*m,m))
    check(dist[b]==m*m)
    hooks=prod(i+j+1 for i in range(m) for j in range(m))
    check(paths[b]*hooks==factorial(m*m))
    print(m,len(dist),dist[b],paths[b])
# U numerator I+iX, input numerator a+i b; common denominator 2
left=1/2
right=1j*1j/2
check(left*right.conjugate()==-.25 and left+right==0)
print("dark history off-diagonal", (left*right.conjugate()).real)
