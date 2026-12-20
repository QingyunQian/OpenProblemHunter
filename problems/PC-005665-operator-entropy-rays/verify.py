if not __debug__:
    raise SystemExit("Enable assertions")
from itertools import product
for t in range(1,6):
    words=list(product((0,1), repeat=t))
    rows=[]
    for b in words:
        row=[]
        for c in words:
            def history(a):
                return (-1)**sum(a*b[j]*c[j]+b[j]*c[(j+1)%t] for j in range(t))
            row.append(history(1)*history(0))
        rows.append(row)
    # j=0 has both partners on one side. Restrict it to zero
    # since the on-site diagonal is a local unitary on operator space.
    h=2**(t-1)
    assert all(sum(x*y for x,y in zip(rows[i][:h],rows[j][:h]))==h*(i==j)
               for i in range(h) for j in range(h))
    print(t,'periods, cross-cut Schmidt rank',h)
from fractions import Fraction as F
for L in range(1,20):
    mass=sum(F(1,2**(l+r+2)) for l in range(L) for r in range(L))
    assert mass==(1-F(1,2**L))**2 and 1-mass<=F(2,2**L)
print('19 barrier tail tests passed')
