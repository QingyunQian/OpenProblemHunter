def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from math import comb
for n in range(1,51):
    b=(n+1)*(F(6,n+3)-F(6,n+2)+F(1,n+1))
    check(b==F(n*(n-1),(n+2)*(n+3)))
    if n in (1,4,20):print("twice spin",n,"coefficient",b*F(2,7))
def integral(p):
    return sum(F(comb(p,j)*3**j*(-1)**(p-j),2**p*(2*j+1)) for j in range(p+1))
check(integral(3)/integral(2)==F(2,7))

from fractions import Fraction as Q
from math import comb
for n in range(1,25):
    j=Q(n,2)
    vals=[]
    for k in range(n+1):
        m=k-j
        # Expand t^k(1-t)^(n-k) and integrate the Legendre moment directly
        val=(n+1)*comb(n,k)*sum((-1)**a*comb(n-k,a)*(6*Q(1,a+k+3)-6*Q(1,a+k+2)+Q(1,a+k+1)) for a in range(n-k+1))
        check(val==(3*m*m-j*(j+1))/((j+1)*(2*j+3)))
        vals.append(val)
    check(max(vals)==j*(2*j-1)/((j+1)*(2*j+3)))
    check(min(vals)==vals[n//2] and sum(vals)==0)
    if n<=6:print('j',j,'transfer range',min(vals),max(vals))
