# SPDX-License-Identifier: Apache-2.0
from math import prod,comb
def m(k):return prod(range(1,k,2)) if k%2==0 else 0
def val(k,p,b,c,v):
    return sum(comb(p,j)*comb(p-j,l)*b**j*c**l*m(k*p+j)*m(p+l)*
               sum(comb(i,a)*v**(i-a)*m(a)for a in range(i+1))
               for j in range(p+1) for l in range(p+1-j)for i in [p-j-l])
for k in range(1,10,2):
    for b,c,v in [(1,-3,2),(-3,1,-1),(2,3,-2),(-1,-2,1)]:
        if val(k,1,b,c,v) or val(k,3,b,c,v)!=18*v*b*c*m(3*k+1):raise ArithmeticError
        for p in range(3,16,2):
            if val(k,p,b,c,v)*v*b*c<=0:raise ArithmeticError
    print('k',k,'third moment / vbc',18*m(3*k+1),'odd orders through 15 passed')
