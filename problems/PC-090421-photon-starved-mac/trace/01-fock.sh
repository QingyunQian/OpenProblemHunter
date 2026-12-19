cat > check.py <<'PY'
"""Beam-splitter event and Gaussian entropy identity checks."""
from fractions import Fraction as F
from math import comb,log,log1p
def h(x):
    return -x*log(x)-(1-x)*log1p(-x)
def g(x):
    return (1+x)*log1p(x)-x*log(x)
for eta in (F(1,10),F(1,4),F(1,3),F(49,100)):
    for m in range(1,10):
        # Output C photon number l, input 1,m. Two interfering terms.
        probs=[]
        for l in range(m+2):
            a=comb(m,l-1) if l else 0
            b=comb(m,l)
            v=(a*eta-b*(1-eta))**2*(1-eta)**(l-1)*eta**(m-l)
            probs.append(v*F(m+1,comb(m+1,l)))
        assert sum(probs)==1
        assert probs[-1]==(m+1)*eta*(1-eta)**m
        if m==1:assert probs[-1]>eta
    print("eta",eta,"single-photon event",2*eta*(1-eta))
for v in (1.01,1.1,2,10):
    a=.5*((v+1)*log(v+1)-(v-1)*log(v-1)-2)
    assert abs(a+1-log(2)-g((v-1)/2))<1e-12
for e in (1e-4,1e-8,1e-16):
    c=.375
    print("eta=1/4, signal",e,"Fock lower / E log(1/E)",(h(e*c)-e*h(c))/(e*log(1/e)))
PY
python3 -IB check.py
