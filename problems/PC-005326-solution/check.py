# SPDX-License-Identifier: Apache-2.0
"""Exact checks of the normalization, dispersion columns and sharp staircase."""
import sympy as s
from itertools import combinations

x,y,t,z=s.symbols("x y t z")
def F(X,levels):
    return X*s.prod(1-X/a for a in levels)
def verify(levels):
    def A(X,Y):
        return -F(X+Y,levels)/(F(X,levels)*F(Y,levels))
    assert s.cancel(A(x,y+z)*A(y,z)-A(x,y)*A(x+y,z))==0
    coeff=[]
    for u in levels:
        r=s.cancel(F(u+y,levels)/(s.diff(F(x,levels),x).subs(x,u)*F(y,levels)))
        assert r.subs(y,0)==1
        coeff.append(r.series(y,0,8).removeO())
    def b(p,q):
        return sum(c.coeff(y,q)/u**(p+1) for c,u in zip(coeff,levels))
    assert all(b(p,q)==b(q,p) for p in range(1,8) for q in range(1,8))
    assert all(c.coeff(y,q)>=0 for c in coeff for q in range(8))
    assert all(b(1,q)<=b(1,1) for q in range(1,8))
    a=b(1,0)
    assert (5*b(3,0)-2*b(2,1))/a==a
    print("levels",levels,"X,Y",b(2,0)/a,a)
    return a
for levels in [(s.S(1),), (s.S(1),s.S(2)), (s.S(1),s.S(2),s.Rational(7,2))]:
    verify(levels)
bad=(s.S(1),s.Rational(7,4))
assert F(1+(bad[1]-1),bad)==0 and F(bad[1]-1,bad)!=0
# Weak majorization compared on every prefix of several hundred discrete spectra.
count=0
for n in range(1,6):
    for levels in combinations([s.Rational(i,2) for i in range(2,17)],n):
        if any(b-a<1 for a,b in zip(levels,levels[1:])):
            continue
        count+=1
        Y=sum(a**-2 for a in levels)
        rem=Y
        for i,a in enumerate(levels):
            rem=max(s.S.Zero,rem-s.Rational(1,(i+1)**2))
            assert sum(b**-2 for b in levels[:i+1])<=Y-rem
print("prefix comparisons passed for",count,"spectra")
