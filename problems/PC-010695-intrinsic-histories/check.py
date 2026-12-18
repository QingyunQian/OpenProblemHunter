from fractions import Fraction as F
from itertools import product
def require(b):
    if not b: raise ArithmeticError()
for m in [6,12,18,30]:
    for r in [3,7,31]:
        for j,t in product(range(m),range(m+1)):
            reads=[(j+t)%m]*r
            require(all((a-t)%m==j for a in reads))
    for k in range(m+1):
        x=[int(j<k) for j in range(m)]
        p=F(k,m)
        # V x has constant real and centered imaginary components.
        v=[(p,y-p) for y in x]
        require(sum(a*a+b*b for a,b in v)/m==p)
        require(sum(y*b for y,(a,b) in zip(x,v))/m==p-p*p)
        cross=sum(y*(2*p-y) for y in x)/m
        if k==m//3: require(cross==F(-1,9))
print('Four clock sizes and three record multiplicities. Balanced imaginary and negative real overlaps passed')
