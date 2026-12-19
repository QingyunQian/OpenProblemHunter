cat > check.py <<'PY'
"""Verify the conditional covariance map and the vacuum bound with exact arithmetic."""
from fractions import Fraction as F
count=0
for t in (F(1,10),F(1,2),F(4,5),F(9,10),F(999,1000)):
    def update(x):
        a=t*x+1-t
        b=(1-t)*x+t
        return a-t*(1-t)*(x-1)**2/(b+1)
    for x in [F(1,10**8),F(1,500),F(3,4),F(99,100),F(1),F(7),F(10**8)]:
        y=update(x)
        assert (1-y)/(1+y)==t*(1-x)/(1+x)
        assert y<(1+t)/(1-t)
        if x>=1:continue
        for a in (1,10,10**8):
            for b in (1,100,10**8):
                assert F(16,(1+y)**2*(1+update(a))*(1+update(b))) >= ((1-t)*(1+t*(1-x)/(1+x)))**2
                count+=1
print(count,"exact spectral checks passed")

PY
python3 -IB check.py
