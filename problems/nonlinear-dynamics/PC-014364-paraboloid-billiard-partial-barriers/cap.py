from fractions import Fraction as F
a,b=F(2,5),F(7,4)
for j in range(20):
    # gap W=A^j, then delta L=(1-j) W
    I=(b**(j+1)-a**(j+1))/(j+1)
    side=(1-j)*I/2
    cap=(b**(j+1)-a**(j+1))/2
    assert side+cap==I
print("20 monomials, nonzero end caps")
