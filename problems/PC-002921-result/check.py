def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from math import comb
N=2
eta=F(9,10)
b=F(1,500)
w=F(2,5)
p=(1+b)**(-2*N)
r=1-4*eta**N*w*(1-w)
U=p*r+4*(1-p)
L=(1-eta/2)**N
check(r==F(2224,10000) and U<F(253,1000) and L==F(3025,10000))
check(L==sum(comb(N,k)*eta**k*(1-eta)**(N-k)*F(1,2)**k for k in range(N+1)))
print("all-trial upper",U,"independent lower",L)
for n in range(2,30):
    for j in range(1,30):
        t=F(j,j+1)
        check(0<=1-(1-t**(n+1))**(2*n)<=2*n*t**(n+1))
print("812 finite environment tail inequalities passed")
