cat > check.py <<'PY'
"""Pauli-axis attenuation and shell entropy checks."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb,log2
for l in range(1,9):
    # Single-site probabilities (1+-1/sqrt(3))/2 have product 1/6.
    assert F(1,6)**l * 2**(2*l)==F(2,3)**l
for m in range(2,8):
    w=m*9//10
    S=list(combinations(range(m),w))
    # All-outcome Walsh calculation versus its sum of squares.
    h=[(-1)**j*(j+1) for j in range(len(S))]
    total=0
    for x in product((-1,1),repeat=m):
        from math import prod
        total+=sum(c*prod(x[i] for i in t) for c,t in zip(h,S))**2
    assert total==2**m*sum(c*c for c in h)
    assert sum(comb(m,j)*9**j for j in range(m+1))==10**m
print("exact attenuation, Walsh and shell checks passed")
for a in (.6,.7,.75,.8,.9):
    prev=max(1+2*a,a*log2(10))
    new=a*log2(10)+(1-a)*log2(1.5)
    assert new>prev
    print(a,round(prev,8),round(new,8))
print("crossover",(1-log2(1.5))/(log2(10)-2-log2(1.5)))
PY
python3 -IB check.py
