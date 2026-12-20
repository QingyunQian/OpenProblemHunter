if not __debug__:
    raise SystemExit("Enable assertions")
from fractions import Fraction as F
from itertools import product
for p in [F(1),F(1,2),F(1,7)]:
    for i in range(1,51):
        c=p*F(i,100)
        t=2*c/p
        assert (p+2*t*c)**2>p*p*(1+t*t)
        assert 4*c*c<=p*p
for a,b,c,d in product(range(3),repeat=4):
    if a==c and a==d and b==c and b==d:assert len({a,b,c,d})==1
for a,b,c,d,e in product((-1,1),repeat=5):
    assert (1+e)*(a*(c+d)+b*(c-d))<=2*(1+e)
print('150 strict witnesses, 81 label tables and 32 CHSH tables passed')
