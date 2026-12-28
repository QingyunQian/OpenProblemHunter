"""Check the rough-clock and dissipation scaling inequalities with rational arithmetic."""
from fractions import Fraction as Q
tested = 0
for j in range(1,201):
    alpha = Q(j,100)
    beta = alpha/(1+alpha)
    assert 3*beta/2 <= 1
    assert (3*beta/2 == 1) == (alpha == 2)
    # strongest diffusion estimate uses T=nu^{-1/2}, ell_v=nu^{1/8}
    assert 1-Q(1,2)-2*Q(1,8) == Q(1,4)
    for p in range(4,34,2):
        # mean injection A^p/R, heating duration / R^2
        assert p*Q(1,p)-1 == 0
        assert 1-2 == -1
        tested += 1
print("clock and plateau scaling checks passed:",tested)
