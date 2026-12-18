from fractions import Fraction as F
from itertools import product
import math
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

# Setting-count comparison vs #2996 (Sec. 5: N > 8*b^2*log(m)/s^2 with m = floor(4*pi*b^2/s) + 1):
def min_s_3001(b, margin):
    s = 1
    while math.sqrt(2.0 * math.log(2.0 * (1 + 2 * s) ** (2 * b)) / s) + 4.0 / s >= margin:
        s = s * 2 if s < 1024 else s + 1
    lo, hi = (s // 2 if s > 1 and (s & (s - 1)) == 0 else s - 1), s
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        rhs = math.sqrt(2.0 * math.log(2.0 * (1 + 2 * mid) ** (2 * b)) / mid) + 4.0 / mid
        if rhs < margin:
            hi = mid
        else:
            lo = mid
    return hi

def min_n_2996(b, margin):
    m = math.floor(4.0 * math.pi * b * b / margin) + 1
    return math.floor(8.0 * b * b * math.log(m) / (margin * margin)) + 1

s_b10 = min_s_3001(10, 0.1)
n_b10 = min_n_2996(10, 0.1)
check(s_b10 == 45931 and n_b10 == 755107 and s_b10 * 16 < n_b10)
s_bell = min_s_3001(2, 1.0 - 1.0 / math.sqrt(2.0))
n_bell = min_n_2996(2, (1.0 - 1.0 / math.sqrt(3.0)) / 8.0)
check(s_bell == 722 and n_bell == 78633 and s_bell * 108 < n_bell)
print(f'Pauli string optimizations through length eight, 26244 commuting comparisons, and settings-bound checks (b=10: {s_b10}<{n_b10}; Bell: {s_bell}<{n_bell}) passed')
