"""Separately count the one-generator cases and balance bins by a heap."""
import heapq
def ball(n):
    return 1+3*n+9*n*(n-1)//2
def count(m,w):
    singles=[3]*(m-w)+[1]*w
    return 1+sum(singles)+sum(a*b+(3-a)*(3-b)
            for i,a in enumerate(singles) for b in singles[:i])
for n,t,r in [(245,0,19),(252,1,21)]:
    if n==245:
        assert count(n,4)-3>2**18
    for j in range(1,r+1):
        limit=3 if n==245 and j==1 else (4+t)*j
        assert 4**t*ball(n-t-limit)>2**(r-j)
    out=[]
    for j in range(1,11):
        bins=[0]*(2**j-1)
        z=3*(n-t)
        extra=0
        for s in range(n-t+1):
            if 4**t*(1+z*(z-1)//2+extra)<=2**(r-j):
                out.append(s)
                break
            for _ in range(2 if j==1 else 3):
                x=heapq.heappop(bins)
                extra+=x
                z-=1
                assert z>=x
                heapq.heappush(bins,x+1)
    if n==245: assert out==[6,81,136,172,196,211,221,227,232,235]
    if n==252: assert out==[15,88,143,179,202,218,227,234,238,241]
    print(n,out)
