def check(value):
    if not value: raise ArithmeticError("test failed")

# Independent finite checks of comparison, overlapping branches and balancing.
from fractions import Fraction as F
from itertools import product
for a,b,e in product(range(-5,6),range(-5,6),range(1,8)):
    z=F((a-b)**2,e*e)
    check(5*z/(z+4)>=min(1,z))
for k in range(2,48):
    alpha2=F(9,25)  # alpha=0.6, above 1/2
    eta2=(alpha2/2)**k
    check(4**k*eta2==alpha2**(2*k)/eta2==(2*alpha2)**k)
for old in [(0,0,2),(1,3,4),(0,10,50)]:
    for h in [F(i,40) for i in range(-20,21)]:
        eta=F(1,7)
        def chi(x):return max(0,1-min(abs(x-u-h) for u in old)/eta)
        def f(x):return (1+abs(x))**-1
        for u,s in product(old,(-1,1)):
            x=u+s*h
            val=chi(x)*f(x-h)+(1-chi(x))*f(x+h)
            check(0<=val<=1)
            if s==1 or min(abs(u-v-2*h) for v in old)>=eta:check(val==f(F(u)))
print("cutoff comparison, balance at alpha=0.6, and branch transport with degeneracies passed")
