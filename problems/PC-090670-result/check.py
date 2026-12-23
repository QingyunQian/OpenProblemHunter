def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
# Parameterize s=r*sqrt(a), so all probability tests are rational.
for j in range(2,70):
    h=F(1,2**j)
    p=1-h
    a=(1+p)/4
    b=h/4
    for r in (0,h*h/10,h*h):
        w=r+b/a/(1-r)
        u=1+b/a/(1-r)
        check((1-r)*(w-r)==b/a)
        check(u+r==1+w)
        check(4*a*a*(1-w*w)>=p*p)
        probs=[a*u*u,a*(1-w*w),a*r*r]
        check(sum(probs)==1 and min(probs)>=0)
        if r==0: check(probs[0]==1/(1+p))
# Maximum of (1/sqrt(2))*s - 4*s^2.
check(F(1,2)/(4*4)==F(1,32))
print("204 rational purification parameter tests and optimized coefficient passed")
