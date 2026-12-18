from fractions import Fraction as F


def mul(p,q):
    c=[0]*(len(p)+len(q)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(q):
            c[i+j]+=a*b
    return c


tau=F(1,10)
for R in (F(399,400),F(1,4),F(1)):
    p=mul([4,1-tau*R,tau],[1/(1+R),1+tau,tau])
    for i,x in enumerate(mul([1,tau],[1,tau])):
        p[i]+=R*x
    e,d,c,b,a=p
    h2=b*c-a*d
    h3=h2*d-b*b*e
    print("R",R,"quartic ascending",*p,"Hurwitz",h2,h3)
    if min(*p,h2,h3)<=0:
        raise ArithmeticError
R=F(399,400)
C=1-R
qa=(8+R)/2
qb=1/(2*R)
if not (F(2,3)*qa<4 and (qa+qb)/(2*C)<32**2 and F(1,2)<1):
    raise ArithmeticError
upper=(35*C/(1-F(1,1024)))**2
lower=F(1,4)*F(3,4)**2
print("near upper",upper,"far lower",lower)
if not (upper<F(1,125) and lower>F(14,100) and 16*upper<lower):
    raise ArithmeticError
