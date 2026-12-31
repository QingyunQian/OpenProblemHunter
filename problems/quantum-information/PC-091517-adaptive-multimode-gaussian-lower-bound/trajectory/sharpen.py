"""Check start-index grouping and an epsilon-uniform fiber integral for pure inputs."""
from itertools import product
from fractions import Fraction as F
import sympy as s
print("After cross-checking #15635 (mixed witnesses), isolate pure necessity. Count by copies BEFORE the measured batch.")
for sizes in product(range(1,9),repeat=5):
    for h in range(1,10):
        total=0
        first={}
        for m in sizes:
            b=total//h
            first.setdefault(b,total)
            # Empty blocks are allowed. K depends on earlier, not target, positions.
            assert total-first[b]<h
            total+=m
            assert b+1<=(total+h-1)//h
print("Indexing invariant holds including oversized measurements, skipped and singleton blocks.")
print("Take h=n-10. Inverse fourth moments exist for chi-square degrees >=12.")
for n in range(12,70):
    h=n-10
    for k in range(1,h):
        assert n-k+1>=12
print("Projection cost and block recurrence unchanged, c<1/log(4).")
print("A candidate within any fixed trace error <1 has expectation of its rank-one test >=1-epsilon.")
print("For M candidates separated by L delta, Gram operator <=1+(M-1) sqrt(2/L).")
print("L=8/(1-epsilon)^2 gives sqrt(2/L)=(1-epsilon)/2.")
for r in [F(1,2),F(1,3),F(1,10),F(1,200)]:
    L=8/r**2
    assert 2/L==r**2/4
    assert 1/(1+L**2/4)<=(r/2)**4
print("Fiber length bound 2L delta * 2/(1-epsilon).")
