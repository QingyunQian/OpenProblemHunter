cat > check.py <<'PY'
"""Input norm costs and the typical-mask truncation in a two-register channel."""
from fractions import Fraction as F
from itertools import product
from math import comb
branches=[(F(1,4),1),(F(1,4),2),(F(1,4),4),(F(1,4),8)]
for n in range(1,7):
    kept=loss=F()
    for pat in product(branches,repeat=n):
        p=d=1
        for r,b in pat:p*=r;d*=b
        if d*d<=2**(3*n+2):
            kept+=p*d
        else:loss+=p
    assert kept*kept<=2**(3*n+2)*(1-loss)**2
    print('registers',n,'truncated cost',kept,'lost mass',loss)
for n in (20,60,120,240):
    cutoff=n*3//5
    f=sum(comb(n,k) for k in range(cutoff+1,n+1))
    mass=sum(comb(n,k)*2**k for k in range(cutoff+1))
    assert mass<=2**cutoff*(2**n-f)
    print('half erasure',n,'tail',float(F(f,2**n)))

PY
python3 -IB check.py
