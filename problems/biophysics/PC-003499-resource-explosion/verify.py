"""Exact power margins and polynomial barrier signs, independent of any simulation."""
from fractions import Fraction as Q
a, h, m, z, u, r, t = (Q(n,100) for n in [49,210,110,37,113,115,40])
margins = [a*h-1, 2*m-h, m-1, h-m, u-3*z, 3*z-m, u-z-t, r-t-2*z, 2-(2*r-t), r-u]
assert all(x>0 for x in margins)
print('strict power margins', *margins)
# z >= 100, e<=1/4, M <= z^3/10, z*tau>=1, divide x by z^3 and y by z^3/tau
b=Q(1,100)
x=(4-Q(21,4)*b**2)*(1-b/4)-Q(3,2)*b*(1+b/4)**2-(1+b/4)**3-Q(4,10)-b**3-Q(1,4)
y=(4-b*b/4)*(1-b/4)-2
assert min(x,y)>0
print('normalized barrier slack at least',x,y)
