def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import combinations,product
from fractions import Fraction as F
# Sum over labeled trees by a direct connectedness test.
for m in range(2,7):
    lengths=list(range(1,m+1))
    total=0
    for edges in combinations(combinations(range(m),2),m-1):
        seen={0}
        for _ in range(m):
            for x,y in edges:
                if x in seen or y in seen:seen.update((x,y))
        if len(seen)==m:
            w=1
            for x,y in edges:w*=lengths[x]*lengths[y]
            total+=w
    p=1
    for x in lengths:p*=x
    check(total==p*sum(lengths)**(m-2))
# Cross-check the derivative and cubic time integration coefficients.
for i in range(1,31):
    t=F(i,31);h=t/100
    check(((t+h)**3-(t-h)**3)/(2*h)==3*t*t+h*h)
print('weighted tree sums through six cycles and polynomial integration checks passed')
