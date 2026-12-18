"""Rational certificates for beta=1, X=Z, J(w)=w on (0,1)."""
from fractions import Fraction as F
from math import factorial as fac

def check(test):
    if not test:
        raise ArithmeticError()

def partial(x,start):
    return sum(x**k/fac(k) for k in range(start,14,2))

def err(x):
    return x**14/fac(14)/(1-x/15)

h=F(1,2)
v=F(3,20)
s=partial(v,1)+err(v)
c=partial(v,0)+err(v)
ex=s+c
check((partial(h,1)+err(h))*F(19,10)<1)
check((partial(h,0)+err(h))<F(11,5)*partial(h,1))
check(s/2 < F(76,1000) and v/(2*c)>F(74,1000))
slope=(v*F(38,60)/c-s*(c-1)*F(11,10))/2
check(slope>F(9,200))
g=F(5,2)
z=g*F(44,60)
check((partial(z,0)+partial(z,1)+err(z))*c*F(1,100)<v/2)
check((1+F(19,8)+F(19,8)**2/2+F(19,8)**3/6+F(19,8)**4/24)>9)
check((v*(1-F(8,9)*F(2,3))+(s-v))/2<F(32,1000))
check(F(76,1000)-g*slope<0)
# For weak coupling compare to the extrapolated tangent in the scalar qubit example.
# |f(g)-f(0)-g f'(0)| <= g^2/4 times the bound for the second derivative of b/a.
second=s+3*s*(c-1)+2*s*(c-1)**2
check(second*F(1,5)**2/4 < F(2,1000))
check(F(1,5)*slope-F(2,1000)>F(7,1000))
check((ex-1)*F(1,100)<F(7,1000))
check(2*v*ex/(F(19,10)*30)<F(7,1000))
print('Kernel [1.9,2.2], |initial slope| > .045')
print('g=.01 bare, .2 weak, 2.5 intermediate, 30 ultrastrong at tolerance .007')
print('Intermediate distance from pinched Gibbs in (.010,.032), bare distance > .042')
