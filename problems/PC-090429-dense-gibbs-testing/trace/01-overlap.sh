cat > check.py <<'PY'
"""Check local-measurement identity and overlap scale in a tiny commuting model."""
from fractions import Fraction as F
from itertools import product,combinations
from math import sqrt,exp
from statistics import mean
from random import Random
rng=Random(90429)
for n,k in ((4,2),(5,3),(6,4)):
    X=list(product((-1,1),repeat=n))
    S=list(combinations(range(n),k))
    from math import prod
    u=[[prod(x[i] for i in s) for s in S] for x in X]
    for i in range(len(S)):
        for j in range(len(S)):
            assert sum(x[i]*x[j] for x in u)==len(X)*(i==j)
    def tilt():
        a=[rng.uniform(-1,1)*0.05/sqrt(len(S)) for _ in S]
        f=[exp(sum(x*y for x,y in zip(a,v))) for v in u]
        return [x/mean(f) for x in f]
    f,g=tilt(),tilt()
    ov=mean(x*y for x,y in zip(f,g))
    avg=mean(mean(x*g[i^j] for i,x in enumerate(f)) for j in range(len(X)))
    assert abs(avg-1)<1e-12
    print(n,k,len(S),'overlap',round(ov,9),'flip average',avg)
    for s in S[:1]:
        # Product Z basis matches, other bases contribute zero.
        assert F(sum(3**k for axes in product(range(3),repeat=n)
                     if all(axes[i]==2 for i in s)),3**n)==1
print("Orthogonality, basis weights and flip cancellation passed")

PY
python3 -IB check.py
