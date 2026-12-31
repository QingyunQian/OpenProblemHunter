"""Exact annulus certificate at the second Landau level. No quadrature."""
from fractions import Fraction as F
from math import factorial

a,b=F(1,2),F(33,4)
M=48
def exp_upper(t):
    assert 0<t<M+1
    return sum(t**k/factorial(k) for k in range(M))+t**M/factorial(M)/(1-t/(M+1))

ea,eb=map(exp_upper,(a,b))
count=0
for p in range(1,int(b)+1):
    assert a<p<b
    D=F(0)
    for k in range(M):
        j=k+1-p
        if j:
            D+=(b**j-a**j)/(j*factorial(k))
    U=b**(1-p)*eb/(b-p)+a**(1-p)*ea/(p-a)
    assert 1000*D>1018*U>0
    print("p",p,"floor of 10^6 times relative margin",(10**6*(D-U))//U)
    count+=1
assert count==8 and b-a==F(31,4) and count>b-a
print("strict count",count,"proposed bound",b-a,"excess",count-(b-a))
