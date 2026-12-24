def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from itertools import product
for m in (2,5,11,23):
    h=F(3,m+1)
    rows=[[max(0,1-abs(i-j)*h*F(2,3)) for j in range(m)] for i in range(m)]
    H=[[x/sum(r) for x in r] for r in rows]
    check(all(sum(r)==1 for r in H))
    print(m,"nonzeros",sum(bool(x) for r in H for x in r))
    if m==2: check(H[0]==[F(3,4),F(1,4)])
for a,b in product([-1,1],repeat=2):
    u,v=F(a+b,2),F(a-b,4)
    check((1+u/2)*F(1,64)-(v/4)**2>=0)
    for r in [v,2*v]:
        s=2/(2+u-r*r/(4+u))
        t=-s*r/(4+u)
        x,y=s+t,s-t
        check((3+u+r)*x-y==2 and (3+u-r)*y-x==2)
        value=t*t/(t*t+s*s)
        check(value==(0 if a==b else F(1,65 if r==v else 17)))
        print(a,b,r,value)
