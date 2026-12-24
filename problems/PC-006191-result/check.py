def check(value):
    if not value: raise ArithmeticError("test failed")

from math import pi,sin,cos
for n in (1,2,3,9,31):
    x=n*pi
    def f(u):return 2*(u*cos(x*u)-sin(x*u)/x)**2
    N=10000
    a=(f(0)+f(1)+sum((2+2*(i%2))*f(i/N) for i in range(1,N)))/(3*N)
    check(abs(a-1/3-2.5/x**2)<1e-9)
    check(abs(-a/5+1/15+.5/x**2)<1e-9)
    print(n,'D/(M R)^2 %.8f'%(-a/5))
