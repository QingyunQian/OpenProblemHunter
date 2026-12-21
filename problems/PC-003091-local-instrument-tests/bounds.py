"""Check the rational margins in the two-diamond proof. No field discretization."""
from fractions import Fraction as Q
r=Q(1,16)
assert 1-2*r>2*r
assert 1-Q(1,6)-r>Q(1,6)+r
assert 6-Q(1,6)-r>1+Q(1,6)+r
z=(1+2*r)**2/4
assert z<1 and (1-z)/2>Q(1,4)
a=(2*r)**2/20
assert a==Q(1,1280)
margin=Q(1,4)-a*a/(2*(1-a*a))
assert margin>Q(249,1000)
print('Advanced kernel lower bound',(1-z)/2,'operator upper bound',a,'u/F lower bound',margin)
