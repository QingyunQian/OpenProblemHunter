from fractions import Fraction as F
for p in (F(1,2),F(1,5),F(9,10)):
    for a,b in ((0,1),(-1,1),(-3,2)):
        mean=p*a+(1-p)*b
        risk=p*(a-mean)**2+(1-p)*(b-mean)**2
        if risk!=p*(1-p)*(a-b)**2:raise ArithmeticError
        if risk<min(p,1-p)*(a-b)**2/2:raise ArithmeticError
    print(p,"unit-charge residual",p*(1-p))
