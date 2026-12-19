cat > check.py <<'PY'
"""Exact checks of the polarization chart and a Bell-polytope vertex case."""
from fractions import Fraction as F
from itertools import product,combinations
from math import isqrt
def solve(rows):
    a=[list(map(F,r)) + [F(1)] for r in rows]
    for j in range(4):
        h=next((h for h in range(j,4) if a[h][j]),None)
        if h is None:return
        a[h],a[j]=a[j],a[h]
        a[j]=[x/a[j][j] for x in a[j]]
        for l in range(4):
            if j!=l:a[l]=[x-a[l][j]*y for x,y in zip(a[l],a[j])]
    return tuple(r[-1] for r in a)
rows=set((a*b,a*c,d*b,d*c) for a,b,c,d in product((-1,1),repeat=4))
V=set()
for I in combinations(rows,4):
    v=solve(I)
    if v and all(sum(x*y for x,y in zip(v,r))<=1 for r in rows):
        V.add(v)
assert len(V)==16
# X,Z on each side. The square of the operator norm is ||M||_F^2+2|det M|.
assert max(sum(x*x for x in v)+2*abs(v[0]*v[3]-v[1]*v[2]) for v in V)==2
print("two settings X,Z on each side:",len(V),"vertices, threshold squared 1/2")
for m in (2,4,8,16):
    for a,b in product(range(-m,m+1),repeat=2):
        s=m*m+a*a+b*b
        x,y,z=F(2*a*m,s),F(2*b*m,s),F(m*m-a*a-b*b,s)
        assert x*x+y*y+z*z==1
    # CHSH has reciprocal norm 1/sqrt(2), rounded upward.
    j=isqrt(m**4//2)+1
    assert (j-1)**2*2<=m**4<=j*j*2
    print("m",m,"chart points",(2*m+1)**2,"two-setting upper rounding",F(j,m*m))

PY
python3 -IB check.py
