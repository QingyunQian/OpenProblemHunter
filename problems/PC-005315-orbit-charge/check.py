from fractions import Fraction as F
for p in (F(1,2),F(1,5),F(9,10)):
    for a,b in ((0,1),(-1,1),(-3,2)):
        mean=p*a+(1-p)*b
        risk=p*(a-mean)**2+(1-p)*(b-mean)**2
        if risk!=p*(1-p)*(a-b)**2:raise ArithmeticError
        if risk<min(p,1-p)*(a-b)**2/2:raise ArithmeticError
    print(p,"unit-charge residual",p*(1-p))

from fractions import Fraction as Fr
from itertools import product
n=0
for weights in product(range(4),repeat=4):
    if not sum(weights):continue
    p=[Fr(w,sum(weights)) for w in weights]
    charge=(-2,0,1,3)
    R=1-max(p)
    D=sum(a*b*(x-y)**2 for a,x in zip(p,charge) for b,y in zip(p,charge))/2
    tail=sum(w*max(abs(x)-1,0)**2 for w,x in zip(p,charge))
    if not D/25<=R<=2*D:raise ArithmeticError
    if float(D)**.5>2*float(R)**.5+float(tail)**.5+1e-12:raise ArithmeticError
    n+=1
print("posterior risk and clipped-tail bounds verified",n)
