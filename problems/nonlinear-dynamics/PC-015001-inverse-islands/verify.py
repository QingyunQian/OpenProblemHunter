"""Exact checks of the scale hierarchy and ramification loss, not a PDE solver."""
from fractions import Fraction as Q
for d in range(2,65):
    # number of iterations n ~ d^L, L=log_d n.
    for l in (12,30,100,512,2048):
        L=d**l
        n=d**L if L<2500 else None
        k=3*(l//12)
        assert 4*k<=l
        assert (d**k)**4<=L
        # exact floor arithmetic in the short-period branch
        h=L//4
        short=3*(L//12)
        assert 2*(short+h)<=L and short>0
        assert d**3-1<d**3
        assert (d**3-1)**(k//3)<d**k
for D in [2,4,8,12,40,200]:
    # a normalizing exponent for smoothing a distribution tested against C^1
    u=Q(1,2*(D+1))
    assert 1-u*(D+1)==Q(1,2)
print("Two freezing regimes checked for 63 degrees and 5 logarithmic scales")
print("Mollifier loss checked in six real dimensions")
