def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
# Exact stress with spatially directed gradient. Check causality and
# the budget using rational Lorentz boosts with rapidity log L.
for a in range(-4,5):
    for b in range(-4,5):
        for c in range(3):
            E=F(a*a+b*b+c*c,2)
            p=F(a*b)
            check(E>=abs(p))
            for L in (1,10,10**4,10**12):
                g=(F(L)+F(1,L))/2
                h=(F(L)-F(1,L))/2
                cost=g*E-h*p
                check(g*g-h*h==1 and cost>=0)
                for v in (F(1,4),F(1,2),F(5)):
                    check(0<=v*cost/(1+v*cost)<1)
print("rational timelike and null flux inequalities, four boosts and three variances")
for L in (1,100,10**6):
    raw=(F(L)+F(1,L))/2
    print("exp(rapidity)",L,"raw",raw,"calibrated",raw/(1+raw))
