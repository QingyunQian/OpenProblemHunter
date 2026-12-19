from math import exp,pi,log
m=20000
def integ(f):
    return sum(f((j+.5)/m) for j in range(m))/m
r=integ(lambda x:5*(1-x)**4*x**3)
if abs(56*r-1)>1e-9:raise ArithmeticError
if -log(.71)>=.375:raise ArithmeticError
c=8*pi/105
for t in (1,2,4,8):
    I=integ(lambda x:(4*pi/3)*2*t**2.5*x**4*(2*t**.5*(1-x))**3)
    if abs(I-c*t**4)>1e-8:raise ArithmeticError
    f=exp(-I)
    a=.6*integ(lambda x:4*I*x**3*exp(-I*x**4-t*(1-x)))
    b=.4*(1-f)
    z=.6*integ(lambda x:4*I*x**3*exp(-I*x**4)*(1-exp(-t*(1-x))))
    if abs(f+a+b+z-1)>1e-7 or a>.6*(exp(-t/2)+exp(-I/16)):raise ArithmeticError
    print("time, false, A, B, C",t,f,a,b,z)
print("third radius moment",r)

# Direct quadrature of the Poisson void exponent with nonconstant
# rates, using time rather than the radius-law integration variable.
for q,beta in ((1/3,4/3),(.6,.2),(.4,-.1)):
    alpha=(1+3*q+beta)/(1-q)
    for t in (.4,1.,2.):
        eta=t**(4+beta)/((1+3*q+beta)*(1-q)**3)
        direct=(4*pi/3)*t*integ(lambda u:(u*t)**(beta+3*q)*
                   ((t**(1-q)-(t*u)**(1-q))/(1-q))**3)
        theory=8*pi*eta/((alpha+1)*(alpha+2)*(alpha+3))
        if abs(direct/theory-1)>1e-7:raise ArithmeticError
        if q==1/3 and abs(alpha-5)>1e-13:raise ArithmeticError
print("9 time-domain integrals with evolving rates verified")
