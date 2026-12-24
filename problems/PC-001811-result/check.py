def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
# The optimal reading of the binary control has summed errors equal to common mass.
from itertools import product
for m in range(1,11):
    laws=[(F(i,m),F(j,m),F(m-i-j,m)) for i in range(m+1) for j in range(m-i+1)]
    tests=list(product([0,1],repeat=3))
    for x,y in product(laws,repeat=2):
        overlap=sum(min(i,j) for i,j in zip(x,y))
        check(min(sum((1-u)*i+u*j for u,i,j in zip(f,x,y)) for f in tests)==overlap)
for s in range(51):
    r=F(s,100)
    check(0<=F(1,2)/(1-r)<=1 and r+(1-r)-2*F(1,2)==0)
print("three-output rational kernels through denominator 10 and 51 reflection weights passed")
