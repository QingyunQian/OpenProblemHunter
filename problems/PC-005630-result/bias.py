from math import sqrt
from fractions import Fraction as F
a=F(sum([750,609,636,663,673,645,605,586,589,735,631,669,676,676,646,651,612,599]),1800)
g=4*a/F(13,10)**2
print("per d squared, per epsilon_xy squared",float(g),float(4*g))
print("ratio limits if same units, if d=2 epsilon_xy",sqrt(.06/float(g)),sqrt(.06/float(4*g)))
assert 4*g>60 and a>6
