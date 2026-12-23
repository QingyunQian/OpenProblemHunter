def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
# Exact Laurent-polynomial ODE checks by interpolation after clearing powers.
for u in map(F,range(1,50)):
    x=1/u
    y=(2*x+x**4)/3
    z=8*x/15+x**4/3-x**6/5+x**7/3
    v=2*(1-6*x**5+5*x**6)/15
    check(-(2*x**2+4*x**5)/3==2*(x*x-2*x*y))
    check(-8*x*x/15-4*x**5/3+6*x**7/5-7*x**8/3==3*(2*x*y-2*x*z-y*y))
    check(4*(x**6-x**7)==-4*x*v+4*(y-z))
    if u==1: check((x,y,z,v)==(1,1,1,0))
# Index contractions on matrix units, testing both diagonal laws.
from itertools import product
for n in range(1,7):
    for eta in (0,1):
        for i,j,k,l in product(range(n),repeat=4):
            # A_ik times A_lj, conjugating first or not
            inv=(i==j and k==l)
            direct=(i==l and k==j)
            extra=eta*(i==k and l==j and i!=j)
            if i==k and l==j:
                neg=conj=int(i==j or eta)
            elif i!=k:
                neg=int((l,j)==(k,i))
                conj=int((l,j)==(i,k))
            else: neg=conj=0
            check(neg==inv+extra and conj==direct+extra)
            sym=(sorted([i,k])==sorted([l,j]))*((2-eta) if i==k else 1)
            check(sym==inv+direct-eta*(i==k==j==l))
print("49 ODE evaluations and both covariance tensors through N=6 passed")
