"""Rational checks of calibration, including a merger with slack branches."""
from fractions import Fraction as F
from itertools import product

def d2(x,y):
    return sum(((a-b)**2 for a,b in zip(x,y)), F(0))

def check(P,c,w):
    radius2=max(d2(p,c) for p in P)
    assert sum(w)==1 and min(w)>=0
    assert all(sum(a*p[j] for a,p in zip(w,P))==c[j] for j in range(2))
    assert all(a==0 or d2(c,p)==radius2 for a,p in zip(w,P))
    for i,j in product(range(-12,13),repeat=2):
        v=F(i,3),F(j,3)
        max2=max(d2(v,p) for p in P)
        assert max2>=radius2+d2(v,c)
        slope=min(sum(a*b for a,b in zip(v,p))-d2(p,(0,0))/2 for p in P)
        assert d2(v,(0,0))/2-slope==max2/2
        for p in P:
            if d2(v,p)==max2:
                assert sum((a-b)*(z-b) for a,b,z in zip(v,c,p))<=0
    print("PASS: center", c, "R^2", radius2)

check([(1,2)], (1,2), [1])
check([(-1,0),(3,0),(0,1)], (1,0), [F(1,2),F(1,2),0])
check([(5,0),(-3,4),(-3,-4),(1,0)], (0,0), [F(3,8),F(5,16),F(5,16),0])
# On the line u=-|x|-t/2, a label a>=0 runs left until reaching the shock.
# Kinetic 1/2 before impact, subtraction 1/2 afterwards. Test endpoint identity.
for i,j in product(range(20),repeat=2):
    a,t=F(i,7),F(j,7)
    kinetic=min(t,a)/2
    action=kinetic-max(t-a,F(0))/2
    assert action-a+max(a-t,0)+t/2==0
print("PASS: 400 one-dimensional collision endpoint identities")
