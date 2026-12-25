def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from itertools import combinations
from math import prod
delta=F(1,4096)
for n in range(6,23):
    m,e=divmod(n,2)
    r=(m-e)//2
    b=m-r
    A={F(i*i) for i in range(1,r+1)}
    B={delta/(j*j) for j in range(1,b+1)}
    X=A|B
    def w(S):return prod(x/(x-y) for x in S for y in X-S)
    def P(x):return prod(1+(j+1)*x for j in range(r))
    mass=total=constant=0
    for tup in combinations(sorted(X),r):
        S=set(tup)
        I,J=A-S,B&S
        l=len(I)
        u=w(S)
        check(abs(u)<=w(A)*prod(2/x for x in I)*prod(2*y*delta**(l-1) for y in J))
        total+=u*prod(P(y) for y in X-S)
        constant+=u
        mass+=abs(u)
    check(total==constant==1 and mass<F(102,100) and 2*r+e<=n//2)
    print(n,r,"mass %.8f"%mass,"interpolation OK")
