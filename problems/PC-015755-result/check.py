def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as Q
from itertools import product
from math import gcd

def shell(p,a,m,b):
    u=m-1
    # time = 2^(u*b), heights = 2^(-a*j)
    v=sum(Q(1,2**(2*a*p*j+max(0,u*(b-j)))) for j in range(b+1))
    v+=Q(1,2**(2*a*p*b)*(2**(2*a*p)-1))
    approx=Q(b if u==2*a*p else 1,2**(b*min(u,2*a*p)))
    check(1<=v/approx<=4)
    return float(v/approx)

for p in [1,2,3]:
    for a in [2,4,6]:
        for m in [2,2*a*p,2*a*p+1,2*a*p+2]:
            ratios=[shell(p,a,m,b) for b in (2,6,18)]
            print('p,a,m',p,a,m,'scaled sums',*(round(x,6) for x in ratios))
        for y in product(range(-2,3),repeat=p):
            h=max(map(abs,y))
            if not h:
                continue
            depth=Q(h,128)
            delta=(p-1)*depth**a
            check((1-depth)**a + delta + depth/4 < 1)
            check(1-(1-depth)**a<=a*depth)

for R in [3,5,8]:
    # Positive first two coordinates give one sign per primitive line.
    K=[k for k in product(range(1,R+1),repeat=4)
       if gcd(k[0],k[1])==1 and R*R<=sum(i*i for i in k)<=4*R*R]
    check(len(K)>R**4//10)
    for k in K[::max(1,len(K)//8)]:
        for l in K:
            if l==k:
                continue
            dot=sum(i*j for i,j in zip(k,l))
            area2=sum(i*i for i in k)*sum(i*i for i in l)-dot*dot
            check(area2==sum((k[i]*l[j]-k[j]*l[i])**2
                             for i in range(4) for j in range(i)))
            check(area2>=1)
    print('lattice shell',R,len(K))
