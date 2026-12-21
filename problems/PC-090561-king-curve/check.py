"""Power counting and slope identities over the rationals."""
from fractions import Fraction as F
p=F(3,4)
for q in [F(1,10),F(1,4),F(1),F(7,3)]:
    # chi = delta^q; kappa = delta^(4/3) chi^(2/3) times smooth factor
    k=F(4,3)+F(2,3)*q
    length=-k/4-q/2
    assert 3*length+F(3,2)*k+q==1
    assert length+k==1
    assert p*k-q/2==1
    # B = M^(-4/3) beta
    # derivative in log mass using beta' = -3/4 Ec' - beta M'/M
    assert -1-F(4,3)==-F(7,3)
    assert p*F(4,3)==1
print('Depth, radius, mass and binding powers passed')
