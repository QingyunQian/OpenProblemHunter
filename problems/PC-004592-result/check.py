def check(value):
    if not value: raise ArithmeticError("test failed")

from math import asinh,log,sqrt
for p in [.1,.3,.7,.9]:
    a=sqrt(p*(1-p))
    for j in [-.3,-.01,.001,.2]:
        x=(sqrt(j*j+4*a*a)+j)/2
        y=x-j
        def I(z):
            s=asinh(z/(2*a))-.5*log(x/y)
            return s*z-sqrt(z*z+4*a*a)+x+y
        check(abs(I(-j)-I(j)-2*j*asinh(j/(2*a)))<1e-13)
    print(p,round(2*asinh(.001/(2*a))/.001,7),round(1/a,7))
