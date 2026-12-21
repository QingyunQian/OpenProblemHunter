"""Checks of the two-block construction. Only standard Python."""
from math import isqrt
from functools import lru_cache

def bounds(x):
    # Rational enclosures of x^(2/3), in units of 10^(-12).
    a=0;b=(x+1)*10**12
    while b-a>1:
        k=(a+b)//2
        if k**3<=x*x*10**36:a=k
        else:b=k
    return a,b
bounds=lru_cache(None)(bounds)

def check(n):
    r=isqrt(n-1)
    s=r+1 if r*(r+1)<=n-1 else r
    m=n-s
    assert m>=1 and m+r<=n and m+s==n and r*s+1<=n
    low=bounds(m)[0]+bounds(r*s)[0]
    high=bounds(m)[1]+bounds(r*s)[1]
    if n>=4:
        assert low>max(10**12+bounds(n-1)[1],10**12*isqrt(3*n-2))
    assert high<=n*10**12
    if n<=16 or n in (25,50,100,1000,10000):
        print(n,m,r,s,low,high)
    if n<=35:
        # Derivative onto normal corner, and exact leading support.
        target={(i,j) for i in range(r) for j in range(s)}
        derivatives=[(a//s,a%s) for a in range(r*s)]
        assert set(derivatives)==target and len(derivatives)==len(target)
        terms=[(0,i,i)for i in range(m)]
        terms.extend((a+1,m+i,m+j)for a,(i,j) in enumerate(derivatives))
        lead=[]
        for a in range(1+r*s):
            for i in range(m+r):
                for j in range(m+s):
                    # All entries outside the normalized pivot slice and
                    # transformed corner may be nonzero.
                    if a==0 and not (i==j<m):continue
                    if a and i>=m and j>=m and derivatives[a-1]!=(i-m,j-m):continue
                    w=-2*(a==0)+(i<m)+(j<m)
                    assert w>=0
                    if w==0:lead.append((a,i,j))
        assert set(terms)==set(lead)

print("n m r s lower/upper in units of 1e-12")
for n in range(3,10001):check(n)
print('all comparisons for 4 through 10000 passed')
