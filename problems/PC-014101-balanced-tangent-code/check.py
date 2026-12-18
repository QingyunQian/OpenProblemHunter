from math import pi,cos,sin,log,sqrt
def entropy(u,D):
    p=sin(u)**2
    return -p*log(p/D)-(1-p)*log(1-p)
u=.32
c=sin(2*u)*log((cos(u)/sin(u))**2)
for D in (8,2**40,2**100):
    b=log(D)
    A=b/sqrt(b*b+c*c)
    B=c/sqrt(b*b+c*c)
    def total(t):return entropy(u+A*t,1)+entropy(pi/4-B*t,D)
    if abs((total(1e-5)-total(-1e-5))/2e-5)>1e-7:raise ArithmeticError
    print(D,A*c,B*b)
for angle in (0,.22,.71):
    x=sum(abs(cos(j*pi/4096-angle)) for j in range(4096))/4096
    if abs(x-2/pi)>1e-6:raise ArithmeticError
print("angular quadrature passed")
