def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product
from collections import deque
for n in range(2,10):
    for k in range(n+1):
        initial=tuple([1]*k+[0]*(n-k))
        dist={initial:0}
        q=deque([initial])
        while q:
            x=q.popleft()
            for j in range(n-1):
                y=x[:j]+(x[j+1],x[j])+x[j+2:]
                if y not in dist:
                    dist[y]=dist[x]+1
                    q.append(y)
        check(set(dist)=={x for x in product([0,1],repeat=n) if sum(x)==k})
        check(max(dist.values())<=n*n)
print("Exchange connectivity and diameter verified on paths through nine sites")
