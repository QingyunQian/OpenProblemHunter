from fractions import Fraction as F
from itertools import product
for a,b,u,phi in product([-1,0,1],[-1,0,1],[2,5],[(1,0),(0,1),(-1,0)]):
    c,s=phi
    delta=a*(1-c)-b*s
    if phi==(1,0):assert delta==0
    if phi==(-1,0):assert delta==2*a
for R,D in product([1,5,12],[F(1,2),3,7]):
    for slope in [F(0),F(-1,2),F(3,4)]:
        assert (-1)*(1-slope**2)-slope**2==-1
        for x in [0,F(R,3)]:
            assert (R-x)*D-R*D==-x*D
print("Generator stabilizer, strip Gram determinant and cutoff subtraction passed.")
