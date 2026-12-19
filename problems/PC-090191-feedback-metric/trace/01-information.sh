cat > check.py <<'PY'
"""Rational checks of the universal improvement and the new weight cutoff."""
from fractions import Fraction as F
for j in range(1000):
    r=F(j,1000);s=r+F(1,1000)
    assert (7+2*s)/9*(1-r*r/9)<F(9,10)
def old(p):
    k=1-3*p/2
    return (1-p)**2*(3-2*k*k)/p/(1-k*k)**2
for p in (F(5,9),F(4,7),F(3,5),F(2,3)):
    print('p',p,'old weight',old(p),'new',old(p)*F(9,10))
    assert old(p)*F(9,10)<1
# Check transformed scalar identity on a rational mesh.
for x in (F(1,4),F(2,3),F(3,5)):
    for y in (F(2,5),F(5,6),F(1,3)):
        for s in (F(-1),F(-1,3),F(0),F(1,2),F(1)):
            assert (y*x*x/(1+x*s)+x*y*y/(1-y*s))/(x+y)==1/(((1/x+1/y)/2)**2-(s+(1/x-1/y)/2)**2)
print("All inequalities and scalar spot checks passed")

PY
python3 -IB check.py
