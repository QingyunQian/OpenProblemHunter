"""Discrete integration by parts and exact Gaussian exponent checks."""
from fractions import Fraction as F
from itertools import product
def require(b):
    if not b: raise ArithmeticError()
for phi in product(range(-2,3),repeat=4):
    f=(0,)+phi+(0,)
    lap=[f[i+1]+f[i-1]-2*f[i] for i in range(1,5)]
    require(sum((x-y)**2 for x,y in zip(f,f[1:]))==-sum(x*y for x,y in zip(phi,lap)))
for u,v in product(range(-7,8),repeat=2):
    D=F((u-v)**2,2)
    require(F((u+v)**2,2)-u*u-v*v==-D)
    require(4*u*(u-v)-2*(u*u-v*v)==4*D)
    require((2*(u-v))**2==8*D)
print('625 Dirichlet tests, 225 Gaussian exponent and posterior identities passed')
