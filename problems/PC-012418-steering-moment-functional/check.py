from fractions import Fraction as F
from itertools import product
def check(z):
    if not z:raise ArithmeticError()
# Qubit tuples in the XZ plane. Compare finite string bound to separate sign choices.
for s in range(1,9):
    for nx in range(s+1):
        a=max(sum(w[:nx])**2+sum(w[nx:])**2 for w in product([-1,1],repeat=s))
        check(a==nx**2+(s-nx)**2)
        if nx*2==s: check(F(a,s*s)==F(1,2))
# Mixed product on the commuting subalgebra. The choice of Alice's row
# maximizes the conditional test score. The string maximum is at least its average.
tests=list(product([-1,0,1],repeat=4))
for x,y in product(tests,repeat=2):
    hs=[max(x[:2])+max(y[:2]),max(x[2:])+max(y[2:])]
    for p in [F(0),F(1,5),F(1,2),F(1)]:
        check(p*hs[0]+(1-p)*hs[1]<=max(hs))
print('Pauli string optimizations through length eight and 26244 commuting comparisons passed')
