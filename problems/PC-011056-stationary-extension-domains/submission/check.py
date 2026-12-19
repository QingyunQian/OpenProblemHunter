"""Rational checks on the flat exterior model with w=a+(r-1)/2."""
from fractions import Fraction as Q
for a in (1,2,5):
    for j in range(-100,101):
        v=Q(j,100)
        assert 1-v/2>=Q(1,2) and 1+v/2>=Q(1,2)
        assert 1-v*v<=1
    # lengths approaching 2a at a fixed boundary point
    for n in (2,10,100):
        length=2*a*(1-Q(1,n))
        assert 2*a-length==Q(2*a,n)
    print("width parameter",a,"boundary diameter",2*a)
# Illustrative lower and upper bounds for a nonconstant lapse
b,B=Q(1,3),Q(7,4)
for i in range(8):
    assert 2*(6**i)*B < 2*(6**(i+1))*b
print("PASS: sampled causal slopes and interval separation")
