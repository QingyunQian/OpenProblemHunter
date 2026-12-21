"""Fermion signs on a bond and Dicke-state coefficients."""
from fractions import Fraction as F
def hopping(s):
    for a,b in [(0,2),(2,0),(1,3),(3,1)]:
        if s>>a&1 and not s>>b&1:
            t=s^(1<<a)
            r=t^(1<<b)
            y=(s & ((1<<a)-1)).bit_count()+(t & ((1<<b)-1)).bit_count()
            yield r,-(-1)**y
for s in (0,3,12,15):
    vals={t:0 for t in (0,3,12,15)}
    for u,x in hopping(s):
        for t,y in hopping(u):
            vals[t]+=x*y
    print(s,vals)
    for t,w in vals.items():
        assert w==(2 if s in (3,12) and t in (3,12) else 0)
for L in range(4,100,2):
    V=L**3
    p=F(V,4)
    ell=p*(V-p)/(V*(V-1))
    assert 3*8*ell>=F(9,2)
    assert (F(9,2)-3)/12==F(1,8)
print('Fermionic pair signs and finite-volume coefficients passed.')
