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

# A primal Gram witness at the upper bound of the basic relaxation.
def dot(x,y):
    return x[0]*y[0]+x[1]*y[1]/F(60)
def transform(k,v):
    x,y=v
    return x*F(1,4)-k*y*F(1,8),-k*x*F(15,2)-y*F(1,4)
e,f=(1,0),(0,1)
for k in (-1,1):
    for x,y in product([e,f], repeat=2):
        check(transform(k,transform(k,x))==x)
        check(dot(x,transform(k,y))==dot(transform(k,x),y))
for parity,expected in enumerate([(F(3,16),0),(0,-4)]):
    rows=[transform(k,[(F(1,2),F(k,4)),(F(k,4),F(1,2))][parity]) for k in (-1,1)]
    check(tuple(map(sum,zip(*rows)))==expected)
check(F(9,256)+F(16,60)<=1+F(1,60))
check(dot(f,f)/(dot(e,e)+dot(f,f))==F(1,61))
s,t=F(32,31),-F(4,31)
check(2*s+t/2==2 and 4*t+s/2==0 and t*t/(s*s+t*t)==F(1,65))
print('basic optimum 1/61, vertex optimum 1/65, s,t',s,t)
