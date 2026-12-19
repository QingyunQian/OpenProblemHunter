cat > check.py <<'PY'
"""Exact dimension thresholds and the restricted Hessian trace on a balanced frame."""
from fractions import Fraction as F
from math import ceil
from itertools import product
for r,p in ((4,7),(4,6),(3,5),(3,4),(3,3)):
    b=F(r,3*r-2)
    new=(2*r*(r-b)+2*p*(1-b/r))/b
    old=(3*r*(r-b)+2*p*(1-b/r))/b
    print("r,p",r,p,"threshold",new,"sufficient",ceil(new),"previous",ceil(old))
# X consists of nonunit weighted standard basis vectors, shifts as encodings.
# The trace over real pairs D,iD equals (2/3)||W_X W_D^*||_F^2.
for r in (3,4):
    d=8*r
    vals=list(range(1,r+1))
    Xrows=[2*k for k in range(r)]
    shifts=(0,1,2)
    trace=F()
    for i,j in product(Xrows,range(r)):
        P={}
        for l in shifts:
            v=((Xrows[j]+l)%d,(i+l)%d)
            P[v]=P.get(v,0)+vals[j]
        trace+=F(2,3)*sum(a*a for a in P.values())
    assert trace==2*r*sum(z*z for z in vals)
    print("restricted real trace",trace)

PY
python3 -IB check.py
