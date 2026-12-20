if not __debug__:
    raise SystemExit("Enable assertions")
from fractions import Fraction as Q
for d in list(range(3,101))+[1000,10000]:
 for m in range(1,12):
    L=8*d*d*2**m
    b=Q(2*d,L*L)
    alpha=b/(1-b)
    s=1/(1+d*alpha)
    assert Q(d,2*L*L)==b/4
    assert 0<b/(4-d*b)<=alpha
    assert s*b/(4-d*b)<=(1-s)/d
    assert 1-s*s<=Q(1,2**m)
print('1100 rational radius and contraction tests passed')
