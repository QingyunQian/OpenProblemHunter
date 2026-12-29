"""Exact finite checks of two diagnostic conditions in the proof."""
from fractions import Fraction as F

rows = 0
for d in range(3, 40):
    xi = F(d-2, 4*(d-1))
    # Trace of the improved free stress on the free equation of motion.
    assert 1-F(d,2)+2*(d-1)*xi == 0
    # Timelike mixed spectral tensor A eta + B p p.
    # Conservation gives A+B s=0, trace gives d A + s B=0.
    for s in range(1, 6):
        assert s*(1-d) != 0
        assert 2*xi*s != 0
        # Two phases, distinct bounded expectations.
        a, b, p = F(s,d+s), F(-1,s), F(1,d)
        mean = p*a + (1-p)*b
        excess = p*a*a+(1-p)*b*b-mean*mean
        assert excess == p*(1-p)*(a-b)**2 > 0
        rows += 1
print("PASS: trace, mixed tensor rank and mixture obstruction", rows)
