"""Exact bounds on the enclosure saving and round-tail scalar identity."""
from fractions import Fraction as Q

D=Q(5,2)
# Saving = 2*(100-1)*pi - 2*D*(100+2), using pi>3.
saving_lower=2*99*3-2*D*102
assert D>2 and saving_lower>0
print("area saving >",saving_lower)
for j in range(101):
    t=Q(j,100)
    eta=Q(1,1000)
    a=1+eta*(3*t-t*t)
    v=eta*(3-2*t)
    vdot=-2*eta
    assert 2*v/a>0 and -4*vdot/a-2*(v/a)**2>0
    q=a
    mq=(1-v*v-2*q*vdot)/2
    assert 4*mq/q**2 == 2/q**2-4*vdot/q-2*(v/q)**2
print("101 strict collar samples and round scalar identities passed")
