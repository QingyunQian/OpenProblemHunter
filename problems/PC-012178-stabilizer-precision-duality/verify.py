if not __debug__:
    raise SystemExit("Enable assertions")
from fractions import Fraction as F
from itertools import product
# Squared norms are r*z^2. The three vectors are deliberately collinear.
terms=[(1,F(1),1),(4,F(1,4),-1),(1,F(1,16),1)]
for t in (F(1,2),F(1),F(2)):
    ps=[min(F(1),z/t) for r,z,s in terms]
    cost=err=mass=F(0)
    for bits in product(range(2),repeat=3):
        prob=F(1)
        rc=0
        diff=F(0)
        for bit,(r,z,s),p in zip(bits,terms,ps):
            prob*=p if bit else 1-p
            rc+=bit*r
            diff+=s*(2 if r==4 else 1)*z*(bit/p-1)
        mass+=prob
        cost+=prob*rc
        err+=prob*diff**2
    assert mass==1
    assert err==sum(r*z*z*(1/p-1) for (r,z,s),p in zip(terms,ps))
    C=sum(r*z for r,z,s in terms)
    assert cost<=C/t and err<=C*t
    for num,den in [(1,3),(1,2),(2,3),(1,1)]:
        for (r,z,s),p in zip(terms,ps):
            assert p**den<=(z/t)**num
            assert (z*z*(1/p-1))**den<=t**(2*den-num)*z**num
    print(t,cost,err)
