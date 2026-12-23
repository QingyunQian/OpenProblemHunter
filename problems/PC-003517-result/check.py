def check(value):
    if not value: raise ArithmeticError("test failed")

from math import exp
for j in range(2,22):
    delta=2.**(-j)
    for i in range(0,34):
        s=2.**(-i)
        total=sum(min(1/k,k*delta**2)*exp(-k*max(0,s-delta)) for k in (2.**l for l in range(1,60)))
        check(total*s/delta**2<12)
print("Dyadic kernel majorant checked at 680 scale pairs")
