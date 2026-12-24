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
from fractions import Fraction as Rat
def exact_block(n,eta,b,w):
    t=(1-eta)*b
    G=1+t
    l=eta/G
    A=(l+(1-l)*t)/G**3
    B=(1-l)*t/G**3
    C=l/G**3
    check(A-B==C and 0<=B<=A and A+B<=1)
    S=A**n+B**n
    return 1-4*w*(1-w)*C**(2*n)/S if S else Rat(1)
for n in (2,3,5):
    for eta0 in (Rat(0),Rat(1,3),Rat(9,10),Rat(1)):
        for b0 in (Rat(0),Rat(1,500),Rat(1,3),Rat(10)):
            a0=exact_block(n,eta0,b0,Rat(1,2))
            a1=exact_block(n,eta0,b0,Rat(2,5))
            check(0<=a0<=a1<=1)
            if b0==0:check(a0==1-eta0**n)
v0=exact_block(2,Rat(9,10),Rat(1,500),Rat(1,2))
check(v0<Rat(1,5))
print("balanced two-rail risk",float(v0),"and 48 thermal comparisons")
