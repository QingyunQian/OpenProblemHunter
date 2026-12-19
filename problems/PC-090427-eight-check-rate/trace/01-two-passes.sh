cat > check.py <<'PY'
"""Local certificate for both passes over rows of weight at most eight."""
from fractions import Fraction as F
from itertools import product
count=0
for a,b,c in product(range(6),repeat=3):
    d=a+b+c
    if sum(v>0 for v in (a,b,c))<2 or d>5:continue
    weights=(b+c,a+c,a+b)
    x=min(2,sum(v<=2 for v in weights))
    y=sum(v==1 for v in weights)
    assert y<=2 and 2*d>=10-2*x-y
    count+=1
for d in range(1,12):
    assert 2*d>=5-2*(d<=2)-(d==1)
print(count,"two-axis patterns and all one-axis breakpoints passed")
# Coefficients in order n,m,r,u,h with o(n) suppressed.
# u >= 5n -8.5m +5.5r, h<=2m-u, 9.5h>=5n-2.5u-m-.5r
rows=[(-10,17,-11,2,0),(0,2,0,-1,-1),(-10,2,1,5,19)]
out=tuple(sum(c*r[i] for c,r in zip((7,19,1),rows)) for i in range(5))
assert out==(-80,159,-76,0,0)
print("combined nonnegative linear form",out)
print("asymptotic rate <=",1-F(80,159))

PY
python3 -IB check.py
