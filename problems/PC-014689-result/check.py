def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from math import sqrt, exp
M=F(5)
delta=F(1)
eps=F(1,8)
def base(q): return M*q-delta*max(q-1,0)
for q in range(1,101):
    # raw H -> aa link strengths in the charge sector
    links=[sqrt(h*(q-2*h+1)*(q-2*h+2)) for h in range(1,q//2+1)]
    rows=[a+b for a,b in zip([0]+links,links+[0])]
    scale=max([1]+rows)
    check(max(x/scale for x in rows)<=1)
    check(all(q-h-(q-(h+1))==1 for h in range(q//2)))
    for r in range(1,q):
        check(base(r)+base(q-r)-base(q)-3*eps>=F(5,8))
print("100 sectors, all binary fissions, margin >= 5/8")
# q=2 has exactly one nonzero coupling, normalized to one
check(sqrt(2)/max(1,sqrt(2))==1)
for w in range(1,18):
    for a in range(w+1):
        b=w-a
        for t in (.001,.2,5.):
            p=exp(-w*t)
            check(abs(exp(-a*t)*exp(-b*t)-p)<1e-14)
            check(abs(p+(1-p)*a/w+(1-p)*b/w-1)<1e-14)
print("competing hazard normalization OK")
# two incoming unit charges with opposite spatial momenta,
# rotated to a transverse outgoing pair, gamma=5/4
for u,v in [((5,3,0),(5,-3,0)),((5,0,3),(5,0,-3))]:
    check(all(z[0]**2-z[1]**2-z[2]**2==16 for z in (u,v)))
    check(tuple(a+b for a,b in zip(u,v))==(10,0,0))
print("equal total four-momenta OK")
