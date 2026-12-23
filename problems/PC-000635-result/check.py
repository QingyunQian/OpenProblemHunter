def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from itertools import product
from math import exp,prod
for p in [F(1,5),F(1,2),F(9,10)]:
 vals=[F(1,3),F(5,4),F(6,5),F(8,3)]
 check(prod(1-p+p*x for x in vals)==sum(prod(p*x if i else 1-p for x,i in zip(vals,mask))for mask in product((0,1),repeat=4)))
for x,y in product(range(-4,5),repeat=2):
 # Second derivative of minus the rotated bond scalar product
 check(x*x+y*y-2*x*y==(x-y)**2)
for i in range(1,101):
 t=F(i,100)
 check(1-t<=1-t*t)
print("Finite thinning identity, bond Hessian and longitudinal estimate passed")
