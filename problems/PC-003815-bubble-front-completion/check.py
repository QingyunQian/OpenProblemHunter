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
